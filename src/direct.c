/*
direct.c

光源から壁パッチ / 測定点への直接放射照度。

■ 配光
放射束 Φ の光源の放射強度は
    I(θ) = Φ (m+1)/(2π) cos^m θ      (θ = 配光軸からの角度、上半空間のみ)
m = 1 が Lambert 配光 I = (Φ/π) cosθ、m = 0 が半球一様、m < 0 は等方
    I = Φ/(4π)
を表す。∫I dΩ = Φ は m によらず満たされる。

実測配光ファイル (IES LM-63 / EULUMDAT) を与えた場合は
    I(γ, C) = Φ Î(γ, C)          ∫ Î dΩ = 1
の Î を photometry.c から引く。こちらも放射束は厳密に保存される。

■ 面光源
寸法 w × h の平面 Lambert 光源は nu × nv 個の点光源に分割し、各々に
Φ/(nu·nv) を与える。分割数 → ∞ で軸上放射照度は解析解
    E = Φ F_{dA→A_s} / A_s
に収束する (data/sample/panel.ppfd の検証ケース)。

■ 群落
光源から受光点までの線分が群落スラブを横切る長さ s を求め、分光透過率
exp(-G a s sqrt(1-ω_λ)) を掛ける (geometry.c)。

■ 遮蔽物
光源と受光点を結ぶ線分が遮蔽物 (棚板等) に当たればその寄与を落とす。
直接光の遮蔽は 2 値なので近似は入らない。
*/

#include "ppfd.h"

/*
■ 鏡面反射 (鏡像法)
チャンバは軸並行の直方体なので、鏡面反射する壁は「光源の鏡像」と等価に
なる。壁 f の鏡面反射率を rho_s とすると、f に対する鏡像光源は放射束
rho_s * Phi を持ち、その直線が折り返し経路をそのまま表す。直接光に
ついてはこれで厳密 (近似は段数の打ち切りだけ)。

鏡像は幅優先で作る。直前に折り返した面へは戻らない (直方体では同じ面で
2 回続けて折り返すと元に戻るため)。段数は specbounce で決め、打ち切りで
捨てた放射束をログに出す。

壁の吸収は (1 - rho_diffuse - rho_specular) * Einc になる。鏡面成分は
鏡像が運ぶので、収支はこれで閉じる。

鏡像は「折り返した面の並び」ではなく軸ごとの展開指数で数える。直交する
面の鏡映は可換なので、並びで数えると同じ像を何度も数えてしまう
(xmax→zmax と zmax→xmax は同じ点)。

鏡像からの直線は折り返した経路を表すので、遮蔽判定も折り返して行う
(occ_blocked_img : 通りうるチャンバの複製それぞれにある棚板の鏡像と照合)。
群落の経路長も canopy_path が折り返して測る。
*/

/* 軸 a の展開指数 n に対応する重み (交差する面の Π ρs)。0 なら経路なし */
static double axis_weight(const double *rs, int a, int n)
{
	const int fmin = 2 * a, fmax = (2 * a) + 1;
	const int m = (n < 0) ? -n : n;
	double w = 1.0;
	int    j;

	/* n > 0 は max 面から、n < 0 は min 面から交互に折り返す */
	for (j = 1; j <= m; j++) {
		const int odd = (j % 2) != 0;
		w *= rs[(n > 0) ? (odd ? fmax : fmin) : (odd ? fmin : fmax)];
		if (w <= 0.0) return 0.0;
	}
	return w;
}

/*
鏡面反射の変換を列挙する。

軸ごとの展開指数 (n0, n1, n2) を |n0|+|n1|+|n2| = 1..maxord の範囲で
すべて回す。直交する鏡映が可換なせいで起きる二重計上は、この数え方
では原理的に起こらない (1 つの鏡像 = 1 つの (n0,n1,n2))。
戻り値 = 変換の数 (maxn で打ち切り)。
*/
static int enum_transforms(const ppfd_t *p, strans_t *tr, int maxn, int maxord)
{
	double rs[6];
	int    f, n0, n1, n2, n = 0;

	for (f = 0; f < 6; f++) rs[f] = p->mat[p->wallmat[f]].rhos;
	if (maxord < 1) return 0;

	for (n0 = -maxord; n0 <= maxord; n0++) {
		const double w0 = axis_weight(rs, 0, n0);
		const int    m0 = (n0 < 0) ? -n0 : n0;
		if (w0 <= 0.0) continue;
		for (n1 = -(maxord - m0); n1 <= (maxord - m0); n1++) {
			const double w1 = w0 * axis_weight(rs, 1, n1);
			const int    m1 = m0 + ((n1 < 0) ? -n1 : n1);
			if (w1 <= 0.0) continue;
			for (n2 = -(maxord - m1); n2 <= (maxord - m1); n2++) {
				const double w2 = w1 * axis_weight(rs, 2, n2);
				const int    m2 = m1 + ((n2 < 0) ? -n2 : n2);
				if ((m2 < 1) || (w2 <= 0.0)) continue;
				if (tr == NULL) { n++; continue; }   /* 数えるだけ */
				if (n >= maxn) return n;
				tr[n].n[0] = n0;
				tr[n].n[1] = n1;
				tr[n].n[2] = n2;
				tr[n].nmir = m2;
				tr[n].w = w2;
				n++;
			}
		}
	}
	return n;
}

/*
specbounce を変換の上限 MAXSPECT に収める。列挙が途中で打ち切られると、
ある段の鏡像の一部だけが残り (鏡像の集合が対称でなくなる)、打ち切り放射束
(order = specbounce+1 の重みの総和) も嘘になる。そこで「specbounce+1 段まで
の変換が全部入る」最大の段数へ下げ、下げたことをログに出す (精度を落とす
変更を黙って行わない)。必要な変換の数は鏡面の軸の数で大きく違う
(鏡面 1 面なら段数によらず 1 個、同じ軸の 2 面なら 2N 個、3 軸なら N³ 程度)
ので、段数そのものに固定の上限は置かない。
*/
void spec_fit_order(ppfd_t *p)
{
	const int req = p->specbounce;

	while ((p->specbounce > 0) && (enum_transforms(p, NULL, 0, p->specbounce + 1) > MAXSPECT)) {
		p->specbounce--;
	}
	if (p->specbounce != req) {
		plog(p, "specular : specbounce reduced %d -> %d (more than %d mirror transforms)\n",
			req, p->specbounce, MAXSPECT);
	}
}

/* 鏡面の壁があるか (specbounce = 0 でも、鏡面に届いた光は壁に吸収されずに消える) */
/* これ以上 specbounce を増やせない (変換の数か入力の上限に届いている) か */
int spec_at_cap(const ppfd_t *p)
{
	return (p->specbounce >= MAXBOUNCE) || (enum_transforms(p, NULL, 0, p->specbounce + 2) > MAXSPECT)
	    || !spec_canopy_fits(p, (double)p->npatch, p->specbounce + 1);
}

/* 鏡面と群落を併用したとき、パッチ n 個・反射 ord 段の形態係数が上限に収まるか */
int spec_canopy_fits(const ppfd_t *p, double n, int ord)
{
	if (!p->canopy.on || !has_mirror(p)) return 1;
	return enum_transforms(p, NULL, 0, ord) * n * n <= (double)MAXFFS;
}

int has_mirror(const ppfd_t *p)
{
	int f;
	for (f = 0; f < 6; f++) {
		if (p->mat[p->wallmat[f]].rhos > 0.0) return 1;
	}
	return 0;
}

/* 拡散光の輸送用 : specbounce 段までの変換 (setup_images と同一の数え方) */
int spec_transforms(const ppfd_t *p, strans_t *tr, int maxn)
{
	return enum_transforms(p, tr, maxn, p->specbounce);
}

/* 変換を点に適用する */
vec3_t spec_apply(const ppfd_t *p, const strans_t *t, vec3_t a)
{
	a.x = spec_axis_map(a.x, p->Lx, t->n[0]);
	a.y = spec_axis_map(a.y, p->Ly, t->n[1]);
	a.z = spec_axis_map(a.z, p->Lz, t->n[2]);
	return a;
}

/* 変換を方向ベクトルに適用する (折り返し回数が奇数の軸だけ符号反転) */
vec3_t spec_apply_dir(const strans_t *t, vec3_t a)
{
	if ((t->n[0] % 2) != 0) a.x = -a.x;
	if ((t->n[1] % 2) != 0) a.y = -a.y;
	if ((t->n[2] % 2) != 0) a.z = -a.z;
	return a;
}

/*
パッチ q が変換 t の折り返し面の上に載っているか。

載っていると鏡像がパッチ自身と同じ平面に来て経路が退化する (自分が
置かれている鏡で自分を折り返すことになる) ので、拡張形態係数の計算から
落とす。「その軸で折り返していて (n != 0)、かつ座標が動かない」が条件。
*/
int spec_on_mirror(const ppfd_t *p, const strans_t *t, const patch_t *q)
{
	int    a;
	double L, c;

	if (q->iface >= 6) return 0;            /* 遮蔽物の面 (鏡面とは併用しない) */
	a = q->iface / 2;
	if (t->n[a] == 0) return 0;
	L = (a == 0) ? p->Lx : ((a == 1) ? p->Ly : p->Lz);
	c = (a == 0) ? q->p[0].x : ((a == 1) ? q->p[0].y : q->p[0].z);
	return (spec_axis_map(c, L, t->n[a]) == c);
}

/*
鏡像光源を p->emit の末尾に追加する。p->nemit は実光源のみを数えたまま
にはできないので、実光源数を nreal に控えて全体を nemit とする。

打ち切り誤差 (spec_lost) は「1 段深い変換が運ぶはずだった放射束」=
実光源の総放射束 × Σ(order = specbounce+1 の変換の重み)。鏡面が 1 面
だけなら 2 段目以降は必ず反対側の面 (ρs = 0) を通るので厳密に 0 になる。
*/
void setup_images(ppfd_t *p)
{
	const int nreal = p->nemit;
	strans_t *tr;
	double flux_real = 0.0;
	int    nt, it, i, f, nspecular = 0, nimg = 0;

	p->nimage = 0;
	p->spec_lost = 0.0;
	for (f = 0; f < 6; f++) {
		if (p->mat[p->wallmat[f]].rhos > 0.0) nspecular++;
	}
	if ((nspecular == 0) || (p->specbounce <= 0)) return;

	for (i = 0; i < nreal; i++) flux_real += p->emit[i].flux;

	tr = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	nt = enum_transforms(p, tr, MAXSPECT, p->specbounce + 1);

	/* 鏡像の総数はあらかじめ分かるので 1 回で確保する */
	for (it = 0; it < nt; it++) {
		if (tr[it].nmir <= p->specbounce) nimg += nreal;
	}
	p->emit = (emitter_t *)realloc(p->emit, (size_t)(nreal + nimg) * sizeof(emitter_t));
	if (p->emit == NULL) { fprintf(stderr, "*** out of memory\n"); exit(1); }

	for (it = 0; it < nt; it++) {
		if (tr[it].nmir > p->specbounce) {
			p->spec_lost += flux_real * tr[it].w;
			continue;
		}
		for (i = 0; i < nreal; i++) {
			emitter_t im = p->emit[i];
			im.flux = p->emit[i].flux * tr[it].w;
			im.watt = 0.0;                    /* 消費電力は実光源のみ */
			im.pos = spec_apply(p, &tr[it], im.pos);
			im.dir = spec_apply_dir(&tr[it], im.dir);
			im.ax  = spec_apply_dir(&tr[it], im.ax);
			im.ay  = spec_apply_dir(&tr[it], im.ay);
			im.cx  = spec_apply_dir(&tr[it], im.cx);
			im.cy  = spec_apply_dir(&tr[it], im.cy);
			im.img[0] = tr[it].n[0];
			im.img[1] = tr[it].n[1];
			im.img[2] = tr[it].n[2];
			p->emit[p->nemit++] = im;
			p->nimage++;
		}
	}
	free(tr);
}

/*
点 x (単位法線 n) における全光源からの直接分光放射照度 [W/m²] を
E[0..nlam-1] に加算する (E は呼び出し側でゼロ初期化しておく)。
*/
void direct_point_ex(const ppfd_t *p, vec3_t x, vec3_t n, double *E, double *dep, double *seg,
                     unsigned char *vflag)
{
	int    ie, i;
	double *acc = NULL;
	double  tr[512];
	const int nl = p->canopy.scatter ? p->cnl : p->canopy.nlayer;
	const int use_acc = (!p->canopy.on) && (p->nspec <= 4096);

	if (use_acc) {
		acc = (double *)xcalloc((size_t)p->nspec, sizeof(double));
	}

	for (ie = 0; ie < p->nemit; ie++) {
		const emitter_t *e = &p->emit[ie];
		const int nsub = e->nu * e->nv;
		const double fsub = e->flux / nsub;
		int iu, iv;

		for (iv = 0; iv < e->nv; iv++) {
			for (iu = 0; iu < e->nu; iu++) {
				vec3_t sp = e->pos;
				vec3_t r;
				double d, d2, cr, cs, inten, es;

				if (nsub > 1) {
					const double du = ((iu + 0.5) / e->nu - 0.5) * e->wsize;
					const double dv = ((iv + 0.5) / e->nv - 0.5) * e->hsize;
					sp = v_add(sp, v_add(v_scale(e->ax, du), v_scale(e->ay, dv)));
				}

				r = v_sub(x, sp);
				d2 = v_dot(r, r);
				if (d2 < 1e-18) continue;
				d = sqrt(d2);

				cr = -v_dot(n, r) / d;          /* 受光面が光源を向く向き */
				if (cr <= 0.0) continue;
				/*
				配光の縁 (cos^m の半球の境、実測配光の 0 の範囲) も影の縁と同じく
				被積分関数を不連続にするので、届かない点として vflag に記録する
				(縁がパッチをまたげば細分 : 天井近くの Lambert 光源の水平面が
				側壁のパッチをまたぐと、黒い箱でも収支 1e-4 台になっていた)。
				*/
				if (e->idist >= 0) {
					/* 実測配光 : Î は ∫Î dΩ = 1 に正規化済みなので I = Φ Î */
					const vec3_t u = v_scale(r, 1.0 / d);
					inten = fsub * photdist_dir(p, e, u);
				}
				else if (e->mexp < 0.0) {
					inten = fsub / (4.0 * PI);
				}
				else {
					cs = v_dot(e->dir, r) / d;
					inten = (cs <= 0.0) ? 0.0 : (fsub * (e->mexp + 1.0) / (2.0 * PI) * pow(cs, e->mexp));
				}
				if (inten <= 0.0) {
					if (vflag != NULL) vflag[ie] |= 2;
					continue;
				}
				if (occ_blocked_img(p, sp, x, e->img)) {      /* 棚板等の影 (鏡像は折り返して判定) */
					if (vflag != NULL) vflag[ie] |= 2;
					continue;
				}
				if (vflag != NULL) vflag[ie] |= 1;

				es = inten * cr / d2;

				if (dep != NULL) {
					/* この光線が層へ預ける分 (幾何係数は波長によらない) */
					canopy_deposit(p, sp, x, es, &dep[(size_t)e->ispec * nl], seg);
				}

				if (use_acc) {
					acc[e->ispec] += es;
				}
				else {
					const spec_t *sc = &p->spec[e->ispec];
					const double s = canopy_path(p, sp, x);
					canopy_trans(p, s, tr);
					for (i = sc->i0; i <= sc->i1; i++) {
						E[i] += es * sc->w[i] * tr[i];
					}
				}
			}
		}
	}

	if (use_acc) {
		int is;
		for (is = 0; is < p->nspec; is++) {
			if (acc[is] == 0.0) continue;
			for (i = p->spec[is].i0; i <= p->spec[is].i1; i++) {
				E[i] += acc[is] * p->spec[is].w[i];
			}
		}
		free(acc);
	}
}

void direct_point(const ppfd_t *p, vec3_t x, vec3_t n, double *E)
{
	direct_point_ex(p, x, n, E, NULL, NULL, NULL);
}

/*
各パッチの面積平均直接放射照度 Ed[ip*nlam + i]。

複合 3 点 Gauss (msub x msub の小矩形 x 3x3 点) で面積平均する。計算量は
nemit * npatch * (3*msub)^2 * (有効ビン数) に比例するので、光源が多い
ケースでは msub を落とさないと現実的な時間に収まらない。既定は光源数
から自動で決め、実際に使った値をログに出す (quadrature キーで上書き可)。

光源が少ないほど被積分関数が急峻なので、この既定は精度を落とさない
方向に働く : 検証ケース (光源 1 個) は常に msub = 3 になる。

遮蔽物があると影の境界で被積分関数が不連続になり、複合 Gauss の収束が
O(1/msub) まで落ちる (エネルギー収支の closure error に効く)。境界が
またぐパッチだけ msub を 8 倍 (上限 32) に上げ、細分したパッチ数を
ログに出す。それでも収支は 1e-4 程度が限界で、これは形態係数ではなく
直接光のパッチ求積の限界。
*/

/*
パッチ q の面積平均の直接放射照度を msub x msub の小矩形 x 3 x 3 点の
Gauss-Legendre で求積して E[] に、群落への預け入れを dp[] に加算する。
vflag が非 NULL なら、光源ごとに「どこかの求積点に届いた (1)」「どこかの
求積点で遮られた (2)」を立てる (影の境界の判定に使う)。
*/
/*
光源 (面光源は分割した点、鏡像も) からパッチの小矩形 [u0,u0+h] x [v0,v0+h]
までの最短距離の下限。小矩形を平行四辺形のまま媒介変数を切り詰めて近い点を
取る (壁・遮蔽物のパッチは長方形なので厳密。斜めの板では目安)。パッチの
平面上・裏側の光源は照らさないので数えない (1e300 を返しうる)。
*/
static double cell_dist(const ppfd_t *p, const patch_t *q, double u0, double v0, double h)
{
	const vec3_t eu = v_sub(q->p[1], q->p[0]);
	const vec3_t ev = v_sub(q->p[3], q->p[0]);
	const double uu = v_dot(eu, eu), vv = v_dot(ev, ev);
	double dmin = 1e300;
	int    ie, iu, iv;

	for (ie = 0; ie < p->nemit; ie++) {
		const emitter_t *e = &p->emit[ie];
		for (iv = 0; iv < e->nv; iv++) {
			for (iu = 0; iu < e->nu; iu++) {
				vec3_t sp = e->pos, r;
				double a, b, d;
				if (e->nu * e->nv > 1) {
					const double du = ((iu + 0.5) / e->nu - 0.5) * e->wsize;
					const double dv = ((iv + 0.5) / e->nv - 0.5) * e->hsize;
					sp = v_add(sp, v_add(v_scale(e->ax, du), v_scale(e->ay, dv)));
				}
				r = v_sub(sp, q->p[0]);
				/* パッチの平面上か裏側の光源はこのパッチを照らさない (受光側の cos <= 0) */
				if (v_dot(q->n, r) <= 1e-12 * (p->Lx + p->Ly + p->Lz)) continue;
				a = v_dot(r, eu) / uu;
				b = v_dot(r, ev) / vv;
				if (a < u0) a = u0;
				if (a > u0 + h) a = u0 + h;
				if (b < v0) b = v0;
				if (b > v0 + h) b = v0 + h;
				d = v_norm(v_sub(r, v_add(v_scale(eu, a), v_scale(ev, b))));
				if (d < dmin) dmin = d;
			}
		}
	}
	return dmin;
}

#define NEAR_MAXDEPTH 14

/*
小矩形 1 個の 3 x 3 Gauss 求積。光源が小矩形の大きさの 2 倍より近ければ
4 つに割って再帰する (点光源の近くでは放射照度が 1/d² の尖った山になり、
固定の求積点では山を拾えない : 天井から 1 cm の等方光源で収支 +2.6%)。
割らない小矩形は従来の固定格子と同じ演算になる。
*/
static void quad_cell(const ppfd_t *p, const patch_t *q, double u0, double v0, double h, int depth,
                      double *E, double *dp, double *tmp, double *dtmp, double *seg,
                      unsigned char *vflag, int *maxdepth)
{
	static const double gx[3] = {
		0.5 * (1.0 - 0.7745966692414834), 0.5, 0.5 * (1.0 + 0.7745966692414834)
	};
	static const double gw[3] = {
		0.5 * 0.5555555555555556, 0.5 * 0.8888888888888888, 0.5 * 0.5555555555555556
	};
	const int ns = p->nspec;
	const int nl = p->canopy.scatter ? p->cnl : p->canopy.nlayer;
	const vec3_t eu = v_sub(q->p[1], q->p[0]);
	const vec3_t ev = v_sub(q->p[3], q->p[0]);
	int gu, gv, i;

	if ((maxdepth != NULL) && (depth < NEAR_MAXDEPTH)) {
		const double size = h * ((v_norm(eu) > v_norm(ev)) ? v_norm(eu) : v_norm(ev));
		if (cell_dist(p, q, u0, v0, h) < 2.0 * size) {
			const double h2 = 0.5 * h;
			if (depth + 1 > *maxdepth) *maxdepth = depth + 1;
			quad_cell(p, q, u0,      v0,      h2, depth + 1, E, dp, tmp, dtmp, seg, vflag, maxdepth);
			quad_cell(p, q, u0 + h2, v0,      h2, depth + 1, E, dp, tmp, dtmp, seg, vflag, maxdepth);
			quad_cell(p, q, u0,      v0 + h2, h2, depth + 1, E, dp, tmp, dtmp, seg, vflag, maxdepth);
			quad_cell(p, q, u0 + h2, v0 + h2, h2, depth + 1, E, dp, tmp, dtmp, seg, vflag, maxdepth);
			return;
		}
	}
	for (gv = 0; gv < 3; gv++) {
		for (gu = 0; gu < 3; gu++) {
			const double u = u0 + (gx[gu] * h);
			const double v = v0 + (gx[gv] * h);
			const double w = gw[gu] * gw[gv] * h * h;
			const vec3_t x = v_add(q->p[0], v_add(v_scale(eu, u), v_scale(ev, v)));

			for (i = 0; i < p->nlam; i++) tmp[i] = 0.0;
			if (dtmp != NULL) {
				for (i = 0; i < ns * nl; i++) dtmp[i] = 0.0;
			}
			direct_point_ex(p, x, q->n, tmp, dtmp, seg, vflag);
			for (i = 0; i < p->nlam; i++) E[i] += w * tmp[i];
			if (dtmp != NULL) {
				for (i = 0; i < ns * nl; i++) dp[i] += w * dtmp[i];
			}
		}
	}
}

/*
パッチの直接光の複合求積 (msub x msub の小矩形それぞれに 3 x 3 Gauss)。
near = 1 なら光源に近い小矩形を再帰的に割る (quad_cell)。near = 0 の演算は
以前の固定格子とまったく同じ (小矩形の原点 su*h は (su + gx)*h と同じ値を作る
ように u0 + gx*h ではなく (su + gx)*h で計算する)。
*/
static void patch_quadrature(const ppfd_t *p, const patch_t *q, int msub, double *E, double *dp,
                             double *tmp, double *dtmp, double *seg, unsigned char *vflag,
                             int near, int *maxdepth, double *bin, int nbin)
{
	static const double gx[3] = {
		0.5 * (1.0 - 0.7745966692414834), 0.5, 0.5 * (1.0 + 0.7745966692414834)
	};
	static const double gw[3] = {
		0.5 * 0.5555555555555556, 0.5 * 0.8888888888888888, 0.5 * 0.5555555555555556
	};
	const int ns = p->nspec;
	const int nl = p->canopy.scatter ? p->cnl : p->canopy.nlayer;
	const vec3_t eu = v_sub(q->p[1], q->p[0]);
	const vec3_t ev = v_sub(q->p[3], q->p[0]);
	const double h = 1.0 / msub;
	int su, sv, gu, gv, i;

	for (sv = 0; sv < msub; sv++) {
		for (su = 0; su < msub; su++) {
			/* 小矩形が入る小区画 (bin == NULL なら数えない) */
			double *eb = (bin == NULL) ? NULL
			           : &bin[(size_t)((((sv * nbin) / msub) * nbin) + ((su * nbin) / msub)) * p->nlam];
			if (near) {
				if (eb == NULL) {
					quad_cell(p, q, su * h, sv * h, h, 0, E, dp, tmp, dtmp, seg, vflag, maxdepth);
				}
				else {
					/* 再帰の中では足し先を分けられないので、小矩形の前後の差を取る */
					for (i = 0; i < p->nlam; i++) eb[i] -= E[i];
					quad_cell(p, q, su * h, sv * h, h, 0, E, dp, tmp, dtmp, seg, vflag, maxdepth);
					for (i = 0; i < p->nlam; i++) eb[i] += E[i];
				}
				continue;
			}
			for (gv = 0; gv < 3; gv++) {
				for (gu = 0; gu < 3; gu++) {
					const double u = (su + gx[gu]) * h;
					const double v = (sv + gx[gv]) * h;
					const double w = gw[gu] * gw[gv] * h * h;
					const vec3_t x = v_add(q->p[0], v_add(v_scale(eu, u), v_scale(ev, v)));

					for (i = 0; i < p->nlam; i++) tmp[i] = 0.0;
					if (dtmp != NULL) {
						for (i = 0; i < ns * nl; i++) dtmp[i] = 0.0;
					}
					direct_point_ex(p, x, q->n, tmp, dtmp, seg, vflag);
					for (i = 0; i < p->nlam; i++) E[i] += w * tmp[i];
					if (eb != NULL) {
						for (i = 0; i < p->nlam; i++) eb[i] += w * tmp[i];
					}
					if (dtmp != NULL) {
						for (i = 0; i < ns * nl; i++) dp[i] += w * dtmp[i];
					}
				}
			}
		}
	}
}

/*
p->emit の光源からパッチ q へ届く直接光のパッチ平均 (E へ足す)。direct_patch と同じく、
近い光源のまわりは再帰的に割り、影や配光の縁がまたげば細かく求積し直す。
散乱なしの群落だけ (層への預け入れはしない)。
*/
void direct_average(const ppfd_t *p, const patch_t *q, double *E)
{
	const double l1 = v_norm(v_sub(q->p[1], q->p[0])), l2 = v_norm(v_sub(q->p[3], q->p[0]));
	const int msub = 2, near = (cell_dist(p, q, 0.0, 0.0, 1.0) < 2.0 * fmax(l1, l2) / msub);
	double *tmp = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	double *sum = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	unsigned char *vflag = (unsigned char *)xcalloc((size_t)p->nemit + 1, 1);
	int ie, i, mdep = 0, edge = 0;

	patch_quadrature(p, q, msub, sum, NULL, tmp, NULL, NULL, vflag, near, &mdep, NULL, 1);
	for (ie = 0; ie < p->nemit; ie++) {
		if (vflag[ie] == 3) edge = 1;
	}
	if (edge) {
		for (i = 0; i < p->nlam; i++) sum[i] = 0.0;
		patch_quadrature(p, q, 8 * msub, sum, NULL, tmp, NULL, NULL, NULL, near, &mdep, NULL, 1);
	}
	for (i = 0; i < p->nlam; i++) E[i] += sum[i];
	free(vflag);
	free(sum);
	free(tmp);
}

void direct_patch(ppfd_t *p)
{
	const int n = p->npatch;
	const int nl = p->canopy.scatter ? p->cnl : p->canopy.nlayer;
	const int ns = p->nspec;
	double *cd = NULL;
	int ip;
	int msub = p->msub;
	int nedge = 0, nnear = 0, depthmax = 0, msubf;

	if (msub <= 0) {
		msub = (p->nemit <= 8) ? 3 : ((p->nemit <= 64) ? 2 : 1);
	}
	if (p->patchsub > 1) {
		/* 小矩形の境が小区画の境にそろうように */
		p->nbin = p->patchsub;
		msub = ((msub + p->nbin - 1) / p->nbin) * p->nbin;
		msubf = ((((msub * 8 < 32) ? (msub * 8) : 32) + p->nbin - 1) / p->nbin) * p->nbin;
	}
	else {
		/* 確認 (warn_patch_uniform) 用 : 求積の小矩形をそのまま小区画にまとめる */
		p->nbin = (msub % 3 == 0) ? 3 : 2;
		msubf = (msub * 8 < 32) ? (msub * 8) : 32;
	}
	plog(p, "direct quadrature : msub = %d (%d points/patch)\n", msub, 9 * msub * msub);

	p->Ed = (double *)xcalloc((size_t)n * p->nlam, sizeof(double));
	p->esub = (double *)xcalloc((size_t)n * p->nbin * p->nbin * p->nlam, sizeof(double));
	if (p->canopy.scatter) {
		/* パッチごとに分けて溜め、あとで固定順に足す (スレッド数不変のため) */
		cd = (double *)xcalloc((size_t)n * ns * nl, sizeof(double));
	}

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) reduction(+:nedge,nnear)
#endif
	for (ip = 0; ip < n; ip++) {
		const patch_t *q = &p->patch[ip];
		double *E = &p->Ed[(size_t)ip * p->nlam];
		double *tmp = (double *)xcalloc((size_t)p->nlam, sizeof(double));
		double *dp = (cd != NULL) ? &cd[(size_t)ip * ns * nl] : NULL;
		double *dtmp = (cd != NULL) ? (double *)xcalloc((size_t)ns * nl, sizeof(double)) : NULL;
		double *seg = (cd != NULL) ? (double *)xmalloc((size_t)nl * sizeof(double)) : NULL;
		unsigned char *vflag = (unsigned char *)xcalloc((size_t)p->nemit, 1);
		int edge = 0, ie, i, near = 0, mdep = 0;
		const int nb2 = p->nbin * p->nbin;
		double *eb = &p->esub[(size_t)ip * nb2 * p->nlam];

		if (p->pcov[ip]) {
			/* 接して覆われたパッチには光が届かない (E = 0、預け入れも 0) */
			free(vflag);
			free(tmp);
			if (dtmp != NULL) free(dtmp);
			if (seg != NULL) free(seg);
			continue;
		}

		/*
		群落散乱が有効なら、このパッチへ向かう光束が層へ預ける分を集める。
		パッチ i に届くはずの放射束は A_i * (減衰前の面積平均放射照度) なので、
		面積平均の求積重みをそのまま使い、最後に A_i を掛ければよい。
		Σ_m 預け入れ + 透過 = 1 が望遠鏡和で厳密に成り立つ。
		*/
		/*
		光源がパッチの近く (粗い求積の小矩形 2 個ぶんより近い) なら、近い小矩形を
		再帰的に割る。遠いパッチは従来の固定格子のまま (ビット一致)。
		*/
		{
			const double ql = (v_norm(v_sub(q->p[1], q->p[0])) > v_norm(v_sub(q->p[3], q->p[0])))
			                ? v_norm(v_sub(q->p[1], q->p[0])) : v_norm(v_sub(q->p[3], q->p[0]));
			near = (cell_dist(p, q, 0.0, 0.0, 1.0) < 2.0 * ql / msub);
		}
		patch_quadrature(p, q, msub, E, dp, tmp, dtmp, seg, vflag, near, &mdep,
		                 (msub % p->nbin == 0) ? eb : NULL, p->nbin);

		/*
		影の境界がパッチをまたぐか : 粗い求積の点で、届いた点と遮られた点が
		両方ある光源があれば細分して求積し直す。判定点は求積点そのもの
		(Gauss 点は √(3/5) を含む無理数の位置) なので、小数で書いた棚板の辺に
		光線の族がまとめて乗って判定が丸めで割れることがない。セルの中心に
		ついて対称なので、鏡映したパッチでも同じ点の集合になる。
		以前の「5% 内側の 4 隅 + 中心」の 5 点 (有理数の位置) は、光線が板の辺に
		ちょうど乗ると鏡映の複製どうしで判定が割れていた。
		*/
		if (vflag != NULL) {
			for (ie = 0; ie < p->nemit; ie++) {
				if (vflag[ie] == 3) { edge = 1; break; }
			}
		}
		if (edge) {
			for (i = 0; i < p->nlam; i++) E[i] = 0.0;
			for (i = 0; i < nb2 * p->nlam; i++) eb[i] = 0.0;
			if (dp != NULL) {
				for (i = 0; i < ns * nl; i++) dp[i] = 0.0;
			}
			patch_quadrature(p, q, msubf, E, dp, tmp, dtmp, seg, NULL, near, &mdep,
			                 (msubf % p->nbin == 0) ? eb : NULL, p->nbin);
		}
		if ((edge ? msubf : msub) % p->nbin == 0) {
			/* 小区画の平均 (面積 1/nb2 で割る) - パッチの平均 */
			int k;
			for (k = 0; k < nb2; k++) {
				for (i = 0; i < p->nlam; i++) {
					double *v = &eb[((size_t)k * p->nlam) + i];
					*v = (*v * nb2) - E[i];
				}
			}
		}
		nedge += edge;
		nnear += near;
#ifdef _OPENMP
#pragma omp critical (near_depth)
#endif
		{
			if (mdep > depthmax) depthmax = mdep;
		}

		if (dp != NULL) {
			/*
			面積平均 -> 放射束 [W]。鏡面のパッチでは、届いた光のうち正反射する
			ρs の分は鏡像光源からの光線が展開した全経路で預け直すので、ここで
			預けるのは (1 - ρs) の分だけ (鏡面が無ければ係数は厳密に 1)。
			*/
			const double wq = q->area * (1.0 - p->mat[q->imat].rhos);
			for (i = 0; i < ns * nl; i++) dp[i] *= wq;
			free(dtmp);
			free(seg);
		}
		free(vflag);
		free(tmp);
	}

	if (cd != NULL) {
		/* 波長へ展開する (加算順序はパッチ -> スペクトル -> 層で固定) */
		int is, m, il;
		for (ip = 0; ip < n; ip++) {
			for (is = 0; is < ns; is++) {
				const spec_t *sc = &p->spec[is];
				for (m = 0; m < nl; m++) {
					const double d = cd[(((size_t)ip * ns) + is) * nl + m];
					if (d == 0.0) continue;
					for (il = sc->i0; il <= sc->i1; il++) {
						p->cdep[((size_t)m * p->nlam) + il] += d * sc->w[il];
					}
				}
			}
		}
		free(cd);
	}

	if (nedge > 0) {
		plog(p, "  shadow / beam edges : %d patches refined to msub = %d\n",
			nedge, msubf);
	}
	if (nnear > 0) {
		/* 近くの光源の山を拾うため割った (割り足りないとログで分かるように深さも出す) */
		plog(p, "  near-field : %d patches refined adaptively around close lamps (depth %d%s)\n",
			nnear, depthmax, (depthmax >= NEAR_MAXDEPTH) ? ", LIMIT REACHED : lamp too close to a surface" : "");
	}
}
