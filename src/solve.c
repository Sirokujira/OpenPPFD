/*
solve.c

解析の流れ (OpenFDTD sol/solve.c に相当するメインドライバ) :

  1. setup_patch      チャンバ壁面をパッチに分割
  2. setup_target     測定面グリッドの確保
  3. setup_ff         パッチ間形態係数 (+ 群落経路長)
  4. direct_patch     光源 -> パッチの直接放射照度
  5. solve_radiosity  相互反射 (波長ビンごとの線形系)
  6. gather_target    測定面の各セルで直接 + 間接を合成
  7. energy_balance   放射束の収支 (壁の吸収 / 群落の吸収)

エネルギー収支は検証の要。群落が無い閉キャビティでは、どの反射率でも
「壁の吸収 = 光源の放射束」が厳密に成り立つ (定常状態の熱力学的な要請で、
形状にはよらない)。ここからのずれがそのまま形態係数の求積誤差になる。
*/

#include "ppfd.h"

#define AUTODIV    4       /* むらが大きいときに自動で割る数 (1 辺) */
#define MAXAUTODIV 512     /* 自動で割ったときの片の数の上限 (32 ベッド。20 ベッドで計算時間は 1.7 倍) */

/* 測定面の各セルで直接光 + 壁からの間接光を合成する */
/*
マスの中の点の置き方。k 番目の行 (列) を横 (縦) に frac((k + 1) φ) だけずらす
(φ は黄金比)。縦横にそろった格子だと、軸に平行な影の縁に対して全部の行が同じ
向きに外れ、誤差が 1/n になる (棚のすき間の細い明部で targetsub = 8 でも 5%)。
行ごとにずらせば n 本の行が別々の位置で縁を挟み、誤差は 1/n² 程度まで落ちる。
マスの中心について点対称 (n が奇数なら真ん中は 0.5)。
*/
static double golden_shift(int k, int n)
{
	const double g = 0.6180339887498949;
	double f;

	if ((2 * k) + 1 == n) return 0.5;
	if (2 * k > n - 1) return 1.0 - golden_shift(n - 1 - k, n);
	f = (k + 1) * g;
	return f - floor(f);
}

/*
n が 4 以上なら、上のずらしの大小の順だけを使って等間隔に並べ直す。黄金比のままだとマスの端に
4 x 4 で 6%、5 x 5 で 5% のすき間が空き、そこだけにかかる影の縁の明部を、どのマスでも、確認の点でも
見逃す (傾いた面の平均が targetsub = 4 でも警告なしで -2.2%)。等間隔なら n x n 点の座標が n² 個の別々の
値になり、軸に平行な縁の誤差が 4 x 4 で 2/3、8 x 8 で半分になる。斜めの縁の誤差は変わらない (2 と 3 では
増えるので替えない)。√2 の無理数でわずかに縮めて、有理数の格子に点を置かない。
*/
static double sub_shift(int k, int n)
{
	const double f = golden_shift(k, n);
	int i, rank = 0;

	if ((n < 4) || ((2 * k) + 1 == n)) return f;
	for (i = 0; i < n; i++) rank += (golden_shift(i, n) < f);
	return 0.5 + ((((rank + 0.5) / n) - 0.5) * (1.0 - 0.014142135623730951));
}

/*
マス (ix, iy) の中の ns x ns 点で平均した直接光を E へ入れる (加算ではなく上書き)。
影の縁や配光の縁がマスの途中を通ると、中心 1 点ではマス全体が明るいか暗いかの
どちらかになる。間接光は indirect_average が別に平均する。
*/
static void direct_cell(const ppfd_t *p, const target_t *t, int ix, int iy, int ns, double *E)
{
	const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
	const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
	const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
	int iu, iv, il;

	for (il = 0; il < p->nlam; il++) E[il] = 0.0;
	for (iv = 0; iv < ns; iv++) {
		for (iu = 0; iu < ns; iu++) {
			const double u = (iu + sub_shift(iv, ns)) / ns, v = (iv + sub_shift(iu, ns)) / ns;
			direct_point(p, v_add(org, v_add(v_scale(eu, (ix + u) / t->nx),
			                                 v_scale(ev, (iy + v) / t->ny))), t->n, E);
		}
	}
	for (il = 0; il < p->nlam; il++) E[il] /= (double)(ns * ns);
}

/*
中心 1 点で足りるか : マスの中で平均した直接光との差が、面の平均 PPFD の 1% を
超えるなら知らせる (値は変えない)。targetsub を付けたときは、1 辺の点を増やした
平均 (1 つ多く、縁を作るものがあれば 4 点以上) との差で足りているかを見る (点の位置がすべて変わるので、縁の拾い方の誤差が
そのまま差に出る。水平すれすれの配光の縁では targetsub = 8 でも 3% ずれる)。
dind は物体が横切らないマスの間接光の差の合計 (indirect_spread)。
*/
static double warn_cell_average(ppfd_t *p, const target_t *t, const double *dq, double dind, int *warned)
{
	const int ncell = t->nx * t->ny;
	double s = 0.0, d = 0.0;
	int    ic, refl;

	for (ic = 0; ic < ncell; ic++) {
		s += calc_ppfd(p, &t->E[(size_t)ic * p->nlam]);
		d += dq[ic];
	}
	refl = fabs(dind) > fabs(d);
	d += dind;
	if (s <= 0.0) return 0.0;
	if (fabs(d) <= (0.01 * s)) return d / s;
	*warned = 1;
	if (p->targetsub > 1) {
		plog(p, "* WARNING : target \"%s\" : targetsub = %d is not enough; more points per side change the average "
			"PPFD by %+.1f %% (use targetsub = %d or more cells)\n", t->name, p->targetsub, 100.0 * d / s,
			(p->targetsub < 21) ? (3 * p->targetsub) : 64);
		fprintf(stderr, "*** warning : target \"%s\" : the average PPFD is off by about %.1f %% even with targetsub = %d "
			"(try targetsub = %d or more cells)\n", t->name, fabs(100.0 * d / s), p->targetsub,
			(p->targetsub < 21) ? (3 * p->targetsub) : 64);
		return 0.0;
	}
	if (refl) {
		plog(p, "* WARNING : target \"%s\" : reflected light varies inside the cells; averaging the light inside "
			"each cell changes the average PPFD by %+.1f %% (use targetsub = 4 or more cells)\n", t->name, 100.0 * d / s);
		fprintf(stderr, "*** warning : target \"%s\" : the average PPFD is off by about %.1f %% because reflected light "
			"varies inside the cells (try targetsub = 4 or more cells)\n", t->name, fabs(100.0 * d / s));
		return 0.0;
	}
	plog(p, "* WARNING : target \"%s\" : shadow, beam or object edges cross the cells; averaging the light inside "
		"each cell changes the average PPFD by %+.1f %% (use targetsub = 8 or more cells)\n", t->name, 100.0 * d / s);
	fprintf(stderr, "*** warning : target \"%s\" : the average PPFD is off by about %.1f %% because shadow, beam or object edges "
		"cross the cells (try targetsub = 8 or more cells)\n", t->name, fabs(100.0 * d / s));
	return 0.0;
}

/* 光量子 q[0] : PPFD、q[1] : 赤 (655-665 nm)、q[2] : 遠赤 (725-735 nm) を a 倍して足す */
static void add_bands(const ppfd_t *p, const double *E, double a, double *q)
{
	q[0] += a * calc_ppfd(p, E);
	q[1] += a * calc_bandppf(p, E, 655.0, 665.0);
	q[2] += a * calc_bandppf(p, E, 725.0, 735.0);
}

/*
面の R:FR がマスの中の平均で 5% を超えて変わるなら知らせる (値は変えない)。遠赤色の灯具だけが細い
ビームだったり、その影の縁がマスをまたいだりすると、PPFD はほとんど変わらないので warn_cell_average は
黙る (6 x 6 マスの面で R:FR 54、マスの中を平均すると 17.5 だった)。db : 全部のマスの差の合計。
*/
static void warn_cell_rfr(ppfd_t *p, const target_t *t, const double *db)
{
	double b[3] = {0.0, 0.0, 0.0}, r1, f1, x0 = 0.0, x1;
	char   was[32], adv[48];
	int    ic;

	for (ic = 0; ic < t->nx * t->ny; ic++) add_bands(p, &t->E[(size_t)ic * p->nlam], 1.0, b);
	r1 = b[1] + db[1];
	f1 = b[2] + db[2];
	if ((r1 <= 0.0) || (f1 <= 0.0)) return;
	x1 = r1 / f1;
	if (b[2] > 0.0) {
		x0 = b[1] / b[2];
		if (fabs(x1 - x0) <= 0.05 * x0) return;
		snprintf(was, sizeof(was), "%.3g", x0);
	}
	else {
		snprintf(was, sizeof(was), "undefined");        /* どのマスの中心にも遠赤色が届かない */
	}
	snprintf(adv, sizeof(adv), "targetsub = %d or more cells",
		(p->targetsub <= 1) ? 8 : ((p->targetsub < 21) ? (3 * p->targetsub) : 64));
	plog(p, "* WARNING : target \"%s\" : R:FR is %s but about %.3g with the light averaged inside each cell, because the red or "
		"far-red light varies inside the cells (use %s)\n", t->name, was, x1, adv);
	fprintf(stderr, "*** warning : target \"%s\" : R:FR is %s but about %.3g with the red and far-red light averaged "
		"inside each cell (try %s)\n", t->name, was, x1, adv);
}

/*
均斉度 (最小 / 平均) と最大がマスの中の平均で変わるなら知らせる。明るい所と暗い所が打ち消し合うと、
平均は 0.5% しか変わらなくても、影の縁のマスの中心が陰に入っただけで最小 / 平均は 2〜3 割低く出る
(warn_cell_average は平均しか見ない)。値は変えない。平均の警告 (warned) が出ていれば標準エラーには
重ねない (勧める設定は同じ)。
*/
static void warn_cell_extremes(ppfd_t *p, const target_t *t, const double *dq, double dind, int warned)
{
	const int ncell = t->nx * t->ny;
	double s[2] = {0.0, 0.0}, lo[2] = {0.0, 0.0}, hi[2] = {0.0, 0.0}, u[2], h[2];
	char   adv[80];
	int    ic, k;

	for (ic = 0; ic < ncell; ic++) {
		const double q = calc_ppfd(p, &t->E[(size_t)ic * p->nlam]);
		const double v[2] = {q, (q + dq[ic] > 0.0) ? (q + dq[ic]) : 0.0};
		for (k = 0; k < 2; k++) {
			s[k] += v[k];
			if ((ic == 0) || (v[k] < lo[k])) lo[k] = v[k];
			if ((ic == 0) || (v[k] > hi[k])) hi[k] = v[k];
		}
	}
	s[1] += dind;       /* 反射光の差は抜き出したマスの合計しか分からないので、平均だけを直す */
	if ((s[0] <= 0.0) || (s[1] <= 0.0)) return;
	for (k = 0; k < 2; k++) {
		u[k] = lo[k] * ncell / s[k];
		h[k] = hi[k] * ncell / s[k];
	}
	if ((fabs(u[1] - u[0]) <= 0.1 * ((u[0] > u[1]) ? u[0] : u[1])) || (fabs(u[1] - u[0]) <= 0.01)) u[1] = u[0];
	if (fabs(h[1] - h[0]) <= 0.1 * h[0]) h[1] = h[0];
	if ((u[1] == u[0]) && (h[1] == h[0])) return;
	if (p->targetsub > 21) sprintf(adv, "more cells");
	else sprintf(adv, "targetsub = %d or more cells", (p->targetsub > 1) ? (3 * p->targetsub) : 4);
	if (u[1] != u[0]) {
		plog(p, "* WARNING : target \"%s\" : min / average is %.3f but about %.3f with the light averaged %sinside each cell "
			"(use %s)\n", t->name, u[0], u[1], (p->targetsub > 1) ? "more finely " : "", adv);
		if (!warned) {
			fprintf(stderr, "*** warning : target \"%s\" : min / average (uniformity) is %.3f but about %.3f when the light is "
				"averaged inside each cell (try %s)\n", t->name, u[0], u[1], adv);
		}
	}
	if (h[1] != h[0]) {
		plog(p, "* WARNING : target \"%s\" : max / average is %.3f but about %.3f with the light averaged %sinside each cell "
			"(use %s)\n", t->name, h[0], h[1], (p->targetsub > 1) ? "more finely " : "", adv);
		if (!warned) {
			fprintf(stderr, "*** warning : target \"%s\" : max / average is %.3f but about %.3f when the light is "
				"averaged inside each cell (try %s)\n", t->name, h[0], h[1], adv);
		}
	}
}

/*
中心 1 点で足りるかを調べる点の数 (1 辺)。不連続な縁を作るもの (遮蔽物、範囲を
限った群落、実測配光) があれば 4、無ければ直接光は滑らかなので 2 で足りる
(光源の多い棚で 4 x 4 にすると計算時間が 2 倍になる)。
*/
static int subcheck(const ppfd_t *p)
{
	int i;

	if (occ_any(p)) return 4;
	for (i = 0; i < p->nslab; i++) {
		if (!p->slab[i].full) return 4;
	}
	for (i = 0; i < p->nemit; i++) {
		if (p->emit[i].idist >= 0) return 4;
	}
	return 2;
}

/*
四角形 q (放射発散度 B、鏡像なら変換 st) から点 x の放射照度を E へ足す。
*/
static void add_quad(const ppfd_t *p, vec3_t x, vec3_t nz, const patch_t *q, const double *B,
                     const strans_t *st, const double *kext, double *E)
{
	/* パッチへの経路の標本 (点 -> パッチは最大 4 x 4) と経路長の 2 点則 */
	vec3_t  xa[16], yb[16];
	double  W[16], f;
	float   pl[PLEN_N];
	patch_t qm;
	int     il, v;

	if (st != NULL) {
		qm = *q;
		for (v = 0; v < 4; v++) qm.p[v] = spec_apply(p, st, q->p[v]);
		qm.n = spec_apply_dir(st, q->n);
		q = &qm;
	}
	/* パッチの表側から見ているか (遮蔽物の裏面を拾わないため) */
	if (v_dot(q->n, v_sub(x, q->p[0])) <= 0.0) return;
	f = ff_point_poly(x, nz, q->p, 4);
	if (st != NULL) f = st->w * f;
	if (f <= 0.0) return;
	if (occ_any(p)) {
		/* 鏡像パッチへの直線は折り返して棚板の鏡像と照合する */
		if (st != NULL) qm.c = spec_apply(p, st, qm.c);
		f *= vis_point_patch(p, x, nz, q, (st != NULL) ? st->n : NULL, NULL);
		if (f <= 0.0) return;
	}
	/* 鏡像パッチへの直線から実経路の群落内長さを測る (床・天井の鏡映ぶんは
	   canopy_path が折り返す) */
	pl[1] = 0.0f;
	if (p->canopy.on) {
		const int ns = canopy_point_samples(p, x, nz, q->p, q->n, (st != NULL) ? st->n : NULL, xa, yb, W);
		canopy_plen(p, ns, xa, yb, W, pl);
	}
	if (pl[1] > 0.0f) {
		for (il = 0; il < p->nlam; il++) E[il] += B[il] * f * plen_trans(pl, kext[il]);
	}
	else {
		for (il = 0; il < p->nlam; il++) E[il] += B[il] * f;
	}
}

/*
パッチ ip から点 x の放射照度を E へ足す。

ラジオシティの放射発散度はパッチの中で一様とみなすが、直接光は影・配光の縁や
近い光源でパッチの中でも大きく変わる。配光の縁が壁のパッチの途中を通ると、暗い
部分も平均の明るさで光り、近くの測定面の間接光が数 % ずれる (下向きの器具より
上の、反射光だけを受ける面で -4.8%)。split = 1 なら、直接光の求積で得た小区画
ごとの差 (esub、平均 0) に拡散反射率を掛けて小区画ごとに足す。patchsub では反射して
届く光の差も入る (refine_patches)。差が平均の 0.2% に満たない
パッチは 1 枚のまま。full = 0 は差の分だけを足す (確認用)。
*/
static void add_patch(const ppfd_t *p, vec3_t x, vec3_t nz, int ip, const strans_t *st, const double *kext,
                      int split, int full, double *E)
{
	const int nl = p->nlam, nb = p->nbin;
	const patch_t *q = &p->patch[ip];
	const double *B = &p->B[(size_t)ip * nl];

	if ((st != NULL) && spec_on_mirror(p, st, q)) return;
	if (split) {
		const double *eb = &p->esub[(size_t)ip * nb * nb * nl];
		const double *rho = p->mat[q->imat].rho;
		double dmax = 0.0, b0 = 0.0;
		int    k, il;
		for (il = 0; il < nl; il++) b0 += B[il];
		for (k = 0; k < nb * nb; k++) {
			double d = 0.0;
			for (il = 0; il < nl; il++) d += rho[il] * eb[((size_t)k * nl) + il];
			if (fabs(d) > dmax) dmax = fabs(d);
		}
		if (dmax > 0.002 * b0) {
			const vec3_t eu = v_scale(v_sub(q->p[1], q->p[0]), 1.0 / nb);
			const vec3_t ev = v_scale(v_sub(q->p[3], q->p[0]), 1.0 / nb);
			double *Bs = (double *)xmalloc((size_t)nl * sizeof(double));
			for (k = 0; k < nb * nb; k++) {
				patch_t s = *q;
				s.p[0] = v_add(q->p[0], v_add(v_scale(eu, k % nb), v_scale(ev, k / nb)));
				s.p[1] = v_add(s.p[0], eu);
				s.p[2] = v_add(s.p[1], ev);
				s.p[3] = v_add(s.p[0], ev);
				s.c = v_scale(v_add(s.p[0], s.p[2]), 0.5);
				s.area = q->area / (nb * nb);
				for (il = 0; il < nl; il++) {
					Bs[il] = (full ? B[il] : 0.0) + (rho[il] * eb[((size_t)k * nl) + il]);
				}
				add_quad(p, x, nz, &s, Bs, st, kext, E);
			}
			free(Bs);
			return;
		}
	}
	if (full) add_quad(p, x, nz, q, B, st, kext, E);
}

/* 点 x へ届く反射光のうち、パッチの中の明暗 (小区画の差 esub) による分だけを E へ足す */
static void gather_uneven(const ppfd_t *p, vec3_t x, vec3_t nz, const strans_t *str, int nstr,
                          const double *kext, double *E)
{
	int ip, i2;

	for (ip = 0; ip < p->npatch; ip++) {
		add_patch(p, x, nz, ip, NULL, kext, 1, 0, E);
		for (i2 = 0; i2 < nstr; i2++) add_patch(p, x, nz, ip, &str[i2], kext, 1, 0, E);
	}
}

/* パッチの平均の放射照度が e [npatch*nlam] だけ変わったとき、点 x の放射照度が変わる分を E へ足す */
void gather_mean(const ppfd_t *p, const double *e, vec3_t x, vec3_t nz, const strans_t *str, int nstr,
                        const double *kext, double *E)
{
	const int nl = p->nlam;
	double *B = (double *)xmalloc((size_t)nl * sizeof(double));
	int     ip, i2, il;

	for (ip = 0; ip < p->npatch; ip++) {
		const patch_t *q = &p->patch[ip];
		for (il = 0; il < nl; il++) B[il] = p->mat[q->imat].rho[il] * e[((size_t)ip * nl) + il];
		add_quad(p, x, nz, q, B, NULL, kext, E);
		for (i2 = 0; i2 < nstr; i2++) {
			if (!spec_on_mirror(p, &str[i2], q)) add_quad(p, x, nz, q, B, &str[i2], kext, E);
		}
	}
	free(B);
}

#define UNEVEN_FINE 16           /* 明暗の見積もりを見直すときの点の数 (1 辺) */

/*
パッチの中の明暗を無視してよいか : 測定面の一部のマス (最大 5 x 5) で、小区画に
分けたときの差を求め、面の平均の 1% を超えるなら知らせる (値は変えない)。
patchsub = n を付けたときは、分けない場合との差 d から残りを d / n^1.5 と見積もる
(光子追跡と比べた残りの実測 : n = 2 で d の 0.1〜0.6、3 で 0.1〜0.25、4 で 0.15 前後)。
*/
static double uneven_estimate(const ppfd_t *p, const target_t *t, const strans_t *str, int nstr, const double *kext,
                              int fine, double *total)
{
	const int nl = p->nlam;
	const int mx = fine ? UNEVEN_FINE : ((t->nx < 5) ? t->nx : 5), my = fine ? UNEVEN_FINE : ((t->ny < 5) ? t->ny : 5);
	double *d = (double *)xmalloc((size_t)(3 * mx * my) * sizeof(double)), *r = d + (mx * my), *s = r + (mx * my);
	double sd = 0.0, sr = 0.0, ss = 0.0;
	int    k;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (k = 0; k < mx * my; k++) {
		const int ix = (((2 * (k % mx)) + 1) * t->nx) / (2 * mx), iy = (((2 * (k / mx)) + 1) * t->ny) / (2 * my);
		const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
		const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
		const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
		/* 細かく見るときはマスの中心によらず面を等分する (マスが粗くても明るい所を拾う) */
		const double u = fine ? (((k % mx) + 0.5) / mx) : ((ix + 0.5) / t->nx), v = fine ? (((k / mx) + 0.5) / my) : ((iy + 0.5) / t->ny);
		const vec3_t x = v_add(org, v_add(v_scale(eu, u), v_scale(ev, v)));
		double *E = (double *)xcalloc((size_t)nl, sizeof(double));
		gather_uneven(p, x, t->n, str, nstr, kext, E);
		d[k] = calc_ppfd(p, E);
		r[k] = 0.0;
		if (p->emean != NULL) {
			/* 明暗がほかのパッチの平均を変えた分 */
			int il;
			for (il = 0; il < nl; il++) E[il] = 0.0;
			gather_mean(p, p->emean, x, t->n, str, nstr, kext, E);
			r[k] = calc_ppfd(p, E);
		}
		s[k] = calc_ppfd(p, &t->E[(size_t)((iy * t->nx) + ix) * nl]);
		free(E);
	}
	for (k = 0; k < mx * my; k++) {
		sd += d[k];
		sr += r[k];
		ss += s[k];
	}
	/*
	明暗が 1 回届いた分と、反射をくり返した分は打ち消し合うことがあり、そのときほど
	見積もりは当てにならない (棚板の下の面で、合計 -1.0% に対して実際は 2.0%)。
	それぞれと合計のどれかが 1% を超えれば知らせ、いちばん大きいものを書く。
	*/
	{
		const double st = sd + sr;
		if (fabs(sr) > fabs(sd)) sd = sr;
		if (fabs(st) > fabs(sd)) sd = st;
	}
	free(d);
	*total = ss;
	return sd;
}

/* 面のすぐ近く (5 x 5 点の間隔より近い) に向かい合うパッチがあるか */
static int patch_close(const ppfd_t *p, const target_t *t)
{
	const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
	const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
	const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
	const vec3_t a = v_cross(ev, t->n), b = v_cross(t->n, eu);
	const double h = 0.2 * fmax(v_norm(eu), v_norm(ev));
	int ip;

	for (ip = 0; ip < p->npatch; ip++) {
		const patch_t *q = &p->patch[ip];
		const vec3_t w = v_sub(q->c, org);
		const double d = v_dot(t->n, w), u = v_dot(w, a) / v_dot(eu, a), v = v_dot(w, b) / v_dot(ev, b);
		if (p->pcov[ip] || (d <= 0.0) || (d >= h) || (v_dot(q->n, t->n) > -0.5)) continue;
		if ((u > 0.0) && (u < 1.0) && (v > 0.0) && (v < 1.0)) return 1;
	}
	return 0;
}

static double warn_patch_uniform(ppfd_t *p, const target_t *t, const strans_t *str, int nstr, const double *kext, int *warned)
{
	double ss, sd = uneven_estimate(p, t, str, nstr, kext, 0, &ss);

	/*
	明るいパッチのすぐ近くの面では、明暗の差は狭い山と谷で面の平均では打ち消し合う。
	25 点だとその一部だけを拾い、無い誤差を 5〜30% と書くので、細かく見直す。
	*/
	if ((ss > 0.0) && ((fabs(sd) > 0.007 * ss) || patch_close(p, t))) sd = uneven_estimate(p, t, str, nstr, kext, 1, &ss);
	if (p->patchsub > 1) sd /= p->patchsub * sqrt((double)p->patchsub);
	if (ss <= 0.0) return 0.0;
	if (fabs(sd) <= (0.01 * ss)) return sd / ss;
	*warned = 1;
	if (p->patchsub > 1) {
		plog(p, "* WARNING : target \"%s\" : patchsub = %d may still leave about %.1f %% in the average PPFD "
			"(use a larger patchsub, a finer patchdiv, or montecarlo)\n", t->name, p->patchsub, fabs(100.0 * sd / ss));
		fprintf(stderr, "*** warning : target \"%s\" : the average PPFD may be off by about %.1f %% even with patchsub = %d "
			"(try a larger patchsub, a finer patchdiv, or montecarlo)\n", t->name, fabs(100.0 * sd / ss), p->patchsub);
		return 0.0;
	}
	plog(p, "* WARNING : target \"%s\" : light varies inside the wall patches; resolving it changes the "
		"average PPFD by about %+.1f %% (use patchsub = 2 or a finer patchdiv)\n", t->name, 100.0 * sd / ss);
	fprintf(stderr, "*** warning : target \"%s\" : the average PPFD is off by about %.1f %% because the wall patches "
		"are coarse (try patchsub = 2 or a finer patchdiv)\n", t->name, fabs(100.0 * sd / ss));
	return 0.0;
}

/*
点 x (法線 nz) からスラブ js の上面 (*istop = 1) か下面 (0) への形態係数。隣の段の
向こう、群落の高さの中、面が棚板・床などに乗っているときは 0。鏡面で折り返して見える
面 (面の鏡像) も足す。
*/
static double slab_face_ff(const ppfd_t *p, vec3_t x, vec3_t nz, int js, const strans_t *str, int nstr, int *istop)
{
	const cslab_t *sl = &p->slab[js];
	vec3_t c0[4];
	double f, zc;
	int    hasup = 0, hasdn = 0, outer, i2, k;

	/* 隣の段より向こうからは、このスラブの面は見えない */
	for (k = 0; k < p->nslab; k++) {
		if (p->slab[k].tier == sl->tier - 1) {
			hasup = 1;
			if (x.z >= p->slab[k].zbot) return 0.0;
		}
		if (p->slab[k].tier == sl->tier + 1) {
			hasdn = 1;
			if (x.z <= p->slab[k].ztop) return 0.0;
		}
	}
	if (p->cfree) return 0.0;                /* 上下の面も小矩形 (canopy_face_point) が運ぶ */
	if ((x.z < sl->ztop) && (x.z > sl->zbot)) return 0.0;
	*istop = (x.z >= sl->ztop);
	outer = *istop ? !hasup : !hasdn;
	zc = *istop ? sl->ztop : sl->zbot;
	/* 面が棚板・床などに乗っていれば、面は向こう側から見えない */
	if (*istop ? sl->resttop : sl->restbot) return 0.0;
	/* 面の矩形 (栽培ベッドならベッドの範囲。断面全体なら従来どおり) */
	c0[0] = v_make(sl->x0, sl->y0, zc); c0[1] = v_make(sl->x1, sl->y0, zc);
	c0[2] = v_make(sl->x1, sl->y1, zc); c0[3] = v_make(sl->x0, sl->y1, zc);
	f = canopy_plane_ff_point(p, x, nz, c0, NULL);
	for (i2 = 0; i2 < nstr; i2++) {
		/*
		鏡面で折り返して見える面 (面の鏡像)。上面は天井で 1 回
		(n2 = +1)、下面は床で 1 回 (n2 = -1) まで : それより先の
		経路は自分の面を通って群落へ戻る (canopy_setup と同じ)
		*/
		vec3_t c4[4];
		int    v;
		if ((str[i2].n[2] != 0) && (!outer || (str[i2].n[2] != (*istop ? 1 : -1)))) continue;
		for (v = 0; v < 4; v++) c4[v] = spec_apply(p, &str[i2], c0[v]);
		f += str[i2].w * canopy_plane_ff_point(p, x, nz, c4, str[i2].n);
	}
	return f;
}

/* 点 x の間接光 (群落の散乱光・壁と遮蔽物の反射光・その鏡像) を E へ足す */
/*
群落 (ベッド) の面にちょうど乗った点は、法線の向く側へわずかにずらして内外を決める。
ずらさないと、床に置いた測定面や棚の裏の面から、すぐ前にある群落の散乱光が見えない。
面に乗っていない点は動かさない (値はビット一致)。
*/
static vec3_t canopy_side_of(const ppfd_t *p, vec3_t x, vec3_t n)
{
	const double eps = 1e-9 * (p->Lx + p->Ly + p->Lz);
	int j;

	for (j = 0; j < p->nslab; j++) {
		const cslab_t *c = &p->slab[j];
		const int ix = (x.x >= c->x0 - eps) && (x.x <= c->x1 + eps);
		const int iy = (x.y >= c->y0 - eps) && (x.y <= c->y1 + eps);
		const int iz = (x.z >= c->zbot - eps) && (x.z <= c->ztop + eps);
		if (!ix || !iy || !iz) continue;
		if ((fabs(x.z - c->zbot) <= eps) || (fabs(x.z - c->ztop) <= eps)
		 || (fabs(x.x - c->x0) <= eps) || (fabs(x.x - c->x1) <= eps)
		 || (fabs(x.y - c->y0) <= eps) || (fabs(x.y - c->y1) <= eps)) {
			return v_add(x, v_scale(n, 2.0 * eps));
		}
	}
	return x;
}

static void gather_indirect(const ppfd_t *p, vec3_t x, vec3_t nz, const strans_t *str, int nstr,
                            const double *kext, double *E)
{
	const int n = p->npatch;
	const int nl = p->nlam;
	const vec3_t xc = (p->canopy.on && p->canopy.scatter) ? canopy_side_of(p, x, nz) : x;
	int ip, il, i2;

	if (p->canopy.on && p->canopy.scatter) {
		/*
		群落が返す拡散光 : スラブごとに、外なら上下面から、内部なら層の
		流束から。遮蔽物があれば面を小矩形に割って可視率を掛ける (棚板の
		向こうのスラブの面は見えない = 0)。
		*/
		int js, inbed = 0;
		for (js = 0; js < p->nslab; js++) {
			const cslab_t *sl = &p->slab[js];
			int istop = 0;
			const double f = slab_face_ff(p, xc, nz, js, str, nstr, &istop);
			if (f > 0.0) {
				const double *bf = istop ? &p->cbtop[(size_t)js * nl] : &p->cbbot[(size_t)js * nl];
				for (il = 0; il < nl; il++) E[il] += f * bf[il];
			}
			else if ((xc.z < sl->ztop) && (xc.z > sl->zbot)
			      && (xc.x >= sl->x0) && (xc.x <= sl->x1) && (xc.y >= sl->y0) && (xc.y <= sl->y1)) {
				/* ベッドの内部 (通路にいる測定面は下の canopy_face_point で側面の光を受ける) */
				if (inbed) continue;    /* 接するベッドの共有面に乗った点は 1 回だけ */
				inbed = 1;
				for (il = 0; il < nl; il++) E[il] += canopy_interior(p, js, il, xc.z, nz.z);
			}
		}
	}

	/* 通路に面したベッドの側面から出る散乱光 */
	for (i2 = 0; i2 < p->nsf; i2++) {
		const double f = canopy_face_point(p, i2, xc, nz, str, nstr);
		if (f <= 0.0) continue;
		for (il = 0; il < nl; il++) E[il] += f * p->csfm[((size_t)i2 * nl) + il];
	}

	for (ip = 0; ip < n; ip++) add_patch(p, x, nz, ip, NULL, kext, p->patchsub > 1, 1, E);

	/* 鏡面壁ごしの拡散光 (鏡像パッチからの寄与。setup_ff の拡張と同じ帳簿) */
	for (i2 = 0; i2 < nstr; i2++) {
		for (ip = 0; ip < n; ip++) add_patch(p, x, nz, ip, &str[i2], kext, p->patchsub > 1, 1, E);
	}
}

/*
マス (ix, iy) を遮蔽物・斜めの板・範囲を限った群落 (散乱あり) が横切るか。
横切らないマスの間接光は途切れない (indirect_average)。
*/
static int cell_crossed(const ppfd_t *p, const target_t *t, int ix, int iy)
{
	const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
	const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
	const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
	vec3_t c[4], lo = v_make(1e300, 1e300, 1e300), hi = v_make(-1e300, -1e300, -1e300);
	int    i, k;

#define CROSSES(a0, a1, b0, b1, c0, c1) \
	(((a0) < hi.x - tol) && ((a1) > lo.x + tol) && ((b0) < hi.y - tol) && ((b1) > lo.y + tol) \
	 && ((c0) < hi.z - tol) && ((c1) > lo.z + tol))
	for (k = 0; k < 4; k++) {
		const double u = ix + (((k == 1) || (k == 2)) ? 1.0 : 0.0), v = iy + ((k >= 2) ? 1.0 : 0.0);
		c[k] = v_add(org, v_add(v_scale(eu, u / t->nx), v_scale(ev, v / t->ny)));
		if (c[k].x < lo.x) lo.x = c[k].x;
		if (c[k].y < lo.y) lo.y = c[k].y;
		if (c[k].z < lo.z) lo.z = c[k].z;
		if (c[k].x > hi.x) hi.x = c[k].x;
		if (c[k].y > hi.y) hi.y = c[k].y;
		if (c[k].z > hi.z) hi.z = c[k].z;
	}
	{
		for (i = 0; i < p->nocc; i++) {
			const occluder_t *o = &p->occ[i];
			if (CROSSES(o->x0, o->x1, o->y0, o->y1, o->z0, o->z1)) return 1;
		}
		if (p->canopy.scatter) {
			for (i = 0; i < p->nslab; i++) {
				const cslab_t *sl = &p->slab[i];
				double x0 = sl->x0, x1 = sl->x1, y0 = sl->y0, y1 = sl->y1;
				if (sl->full || (sl->gn == 0)) continue;
				if (sl->gn > 1) { x0 = sl->gx0; x1 = sl->gx1; y0 = sl->gy0; y1 = sl->gy1; }   /* leafdiv で割る前 */
				/* マスが丸ごとベッドの中なら縁は無い */
				if ((lo.x >= x0 - tol) && (hi.x <= x1 + tol) && (lo.y >= y0 - tol) && (hi.y <= y1 + tol)) continue;
				if (CROSSES(x0, x1, y0, y1, sl->zbot, sl->ztop)) return 1;
			}
		}
		for (i = 0; i < p->npanel; i++) {
			const panel_t *pn = &p->panel[i];
			vec3_t q[4], a = v_make(1e300, 1e300, 1e300), b = v_make(-1e300, -1e300, -1e300);
			double dmin = 1e300, dmax = -1e300;
			q[0] = pn->org;
			q[1] = v_add(pn->org, pn->eu);
			q[2] = v_add(q[1], pn->ev);
			q[3] = v_add(pn->org, pn->ev);
			for (k = 0; k < 4; k++) {
				const double d = v_dot(pn->n, v_sub(c[k], pn->org));
				if (d < dmin) dmin = d;
				if (d > dmax) dmax = d;
				if (q[k].x < a.x) a.x = q[k].x;
				if (q[k].y < a.y) a.y = q[k].y;
				if (q[k].z < a.z) a.z = q[k].z;
				if (q[k].x > b.x) b.x = q[k].x;
				if (q[k].y > b.y) b.y = q[k].y;
				if (q[k].z > b.z) b.z = q[k].z;
			}
			/* マスの角が板の平面の両側にあり、外接箱が重なる */
			if ((dmin < -tol) && (dmax > tol) && CROSSES(a.x, b.x, a.y, b.y, a.z, b.z)) return 1;
		}
	}
#undef CROSSES
	return 0;
}

/* マスの中の ns x ns 点 (direct_cell と同じ置き方) で平均した間接光を E へ足す */
static void indirect_cell(const ppfd_t *p, const target_t *t, int ix, int iy, int ns, const strans_t *str, int nstr,
                          const double *kext, double *E)
{
	const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
	const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
	const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
	double *Es = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	int iu, iv, il;

	for (iv = 0; iv < ns; iv++) {
		for (iu = 0; iu < ns; iu++) {
			const double u = (iu + sub_shift(iv, ns)) / ns, v = (iv + sub_shift(iu, ns)) / ns;
			gather_indirect(p, v_add(org, v_add(v_scale(eu, (ix + u) / t->nx), v_scale(ev, (iy + v) / t->ny))),
			                t->n, str, nstr, kext, Es);
		}
	}
	for (il = 0; il < p->nlam; il++) E[il] += Es[il] / (double)(ns * ns);
	free(Es);
}

/*
targetsub を付けたときの、マスの中の間接光の平均 (E へ足す)。戻り値は 1 辺の点の数。

ふつうのマスの間接光は滑らかなので 2 x 2 点で足りる。物体の縁が横切るマスと、2 x 2 点の
平均が中心の値から 2% より離れるマス (光る面のすぐ近く) は、直接光と同じ細かさ (最大 8)
で平均する。床の 5 cm 上の下向きの面では、2 x 2 点のままだと壁ぎわのマスの外側の
明るい縁を拾えず、面の平均が -22% ずれる (幅 2 m・8 x 8 マス)。
*/
static int indirect_average(const ppfd_t *p, const target_t *t, int ix, int iy, vec3_t x, const strans_t *str, int nstr,
                            const double *kext, double *E)
{
	const int nmax = (p->targetsub < 8) ? p->targetsub : 8;
	const int nl = p->nlam;
	double *Ec, *Em;
	int     il, n = nmax;

	if ((nmax <= 2) || cell_crossed(p, t, ix, iy)) {
		indirect_cell(p, t, ix, iy, nmax, str, nstr, kext, E);
		return nmax;
	}
	Ec = (double *)xcalloc((size_t)nl, sizeof(double));
	Em = (double *)xcalloc((size_t)nl, sizeof(double));
	gather_indirect(p, x, t->n, str, nstr, kext, Ec);
	indirect_cell(p, t, ix, iy, 2, str, nstr, kext, Em);
	{
		const double qc = calc_ppfd(p, Ec), qm = calc_ppfd(p, Em);
		if (fabs(qm - qc) <= 0.02 * qm) n = 2;
	}
	if (n == 2) {
		for (il = 0; il < nl; il++) E[il] += Em[il];
	}
	else {
		indirect_cell(p, t, ix, iy, n, str, nstr, kext, E);
	}
	free(Ec);
	free(Em);
	return n;
}

/*
マスの中の間接光の明暗を見積もる : targetsub を付けないときは 2 x 2 点の平均と中心の値の
差を、付けたときは 1 辺の点を 1 つ増やした平均との差 (2 x 2 点で足りると判断したマスは 0)
を、物体が横切らないマスについて合計する。total : PPFD・赤・遠赤の差 (add_bands の順)。

群落や床のすぐ近くの下向きの面では、壁ぎわのマスの中だけで壁からの光が何倍も
変わる (幅 3 m・10 x 10 マス・群落の 5 cm 上で、面の平均が -7%)。全部のマスで
調べると間接光の計算が 5 倍になるので、変化の大きい縁のマスと内側のマスから
それぞれ最大 NSPREAD 個を抜き出して、個数の比で全体へ延ばす。パッチと鏡像が
多い入力では 1 点が重いので、個数を NSPREAD / 4 まで減らす。
*/
#define NSPREAD 128

static void indirect_spread(const ppfd_t *p, const target_t *t, const strans_t *str, int nstr, const double *kext, double *total)
{
	const int nl = p->nlam, ncell = t->nx * t->ny;
	const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
	const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
	const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
	int    *list = (int *)xmalloc((size_t)ncell * sizeof(int));
	const double cost = (double)p->npatch * (1 + nstr);       /* 1 点の計算が足し合わせる面の数 */
	const int nmax = (cost <= 600.0) ? NSPREAD : ((cost >= 2400.0) ? (NSPREAD / 4) : (int)((600.0 * NSPREAD) / cost));
	int     part;

	total[0] = total[1] = total[2] = 0.0;
	for (part = 0; part < 2; part++) {      /* 0 : 縁のマス、1 : 内側 */
		double q[NSPREAD][3], sum[3] = {0.0, 0.0, 0.0};
		int    n = 0, ns, ic, k;

		for (ic = 0; ic < ncell; ic++) {
			const int ix = ic % t->nx, iy = ic / t->nx;
			const int edge = (ix == 0) || (iy == 0) || (ix == t->nx - 1) || (iy == t->ny - 1);
			if ((edge == (part == 0)) && !cell_crossed(p, t, ix, iy)) list[n++] = ic;
		}
		if (n == 0) continue;
		ns = (n < nmax) ? n : nmax;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (k = 0; k < ns; k++) {
			/* 等間隔に抜き出す (全部入るときは k 番目そのもの) */
			const int c = list[(int)(((k + 0.5) * n) / ns)];
			const int ix = c % t->nx, iy = c / t->nx;
			double *Ec = (double *)xcalloc((size_t)nl, sizeof(double));
			double *Em = (double *)xcalloc((size_t)nl, sizeof(double));
			const vec3_t x = v_add(org, v_add(v_scale(eu, (ix + 0.5) / t->nx), v_scale(ev, (iy + 0.5) / t->ny)));
			int m = 1;
			if (p->targetsub > 1) {
				m = indirect_average(p, t, ix, iy, x, str, nstr, kext, Ec);
			}
			else {
				gather_indirect(p, x, t->n, str, nstr, kext, Ec);
			}
			q[k][0] = q[k][1] = q[k][2] = 0.0;
			if ((p->targetsub <= 2) || (m != 2)) {
				/* 中点則の誤差は 1/m^2 で減るので、残りは 1 点増やした差の m/2 倍ほどある */
				const double a = (m > 2) ? (0.5 * m) : 1.0;
				indirect_cell(p, t, ix, iy, m + 1, str, nstr, kext, Em);
				add_bands(p, Em, a, q[k]);
				add_bands(p, Ec, -a, q[k]);
			}
			free(Ec);
			free(Em);
		}
		for (k = 0; k < ns; k++) {
			for (ic = 0; ic < 3; ic++) sum[ic] += q[k][ic];
		}
		for (ic = 0; ic < 3; ic++) total[ic] += (sum[ic] * n) / ns;
	}
	free(list);
}

/*
小区画の明暗のせいで、ほかのパッチの平均の放射照度がどれだけ変わるか (patchsub なしの
警告の見積もり)。明暗が最初に届く分をパッチの中心で集め、そのあとのくり返しの反射は
パッチの形態係数で最後まで足す。結果は emean [npatch*nlam] に置く。

これを数えないと、棚板の下のように反射光だけが届く面で +2〜3% のずれを 0.5% 前後と
見積もり、警告が出なかった。
*/
static void uneven_mean(ppfd_t *p, const strans_t *str, int nstr, const double *kext)
{
	const int nl = p->nlam;
	double *e = (double *)xcalloc((size_t)p->npatch * nl, sizeof(double));
	int    ip;

	p->emean = e;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (ip = 0; ip < p->npatch; ip++) {
		const patch_t *q = &p->patch[ip];
		const double *rho = p->mat[q->imat].rho;
		double rmax = 0.0;
		int    il;
		for (il = 0; il < nl; il++) {
			if (rho[il] > rmax) rmax = rho[il];
		}
		if (p->pcov[ip] || (rmax <= 0.0)) continue;
		gather_uneven(p, q->c, q->n, str, nstr, kext, &e[(size_t)ip * nl]);
	}
	radiosity_spread(p, e);
}

/*
群落に接していて、散乱光をカラムから直に受けるパッチか (canopy_setup の csfr と、群落が
乗っている面)。1 点の集め直し (gather_indirect) にはその光が入らないので、平均は
ラジオシティの解のままにして、小区画の間の比だけを使う。ほかのパッチは平均も直す。
*/
static int canopy_feeds(const ppfd_t *p, int ip)
{
	const patch_t *q = &p->patch[ip];
	const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
	int g, js;

	if (!p->canopy.on || !p->canopy.scatter) return 0;
	for (g = 0; (p->csfr != NULL) && (g < p->cnl); g++) {
		if (p->csfr[((size_t)ip * p->cnl) + g] > 0.0) return 1;
	}
	for (js = 0; js < p->nslab; js++) {
		const cslab_t *c = &p->slab[js];
		if ((q->c.x < c->x0) || (q->c.x > c->x1) || (q->c.y < c->y0) || (q->c.y > c->y1)) continue;
		if ((c->resttop || c->parttop) && (q->n.z < -0.5) && (fabs(q->c.z - c->ztop) <= tol)) return 1;
		if ((c->restbot || c->partbot) && (q->n.z > 0.5) && (fabs(q->c.z - c->zbot) <= tol)) return 1;
	}
	return 0;
}

/*
壁・遮蔽物のパッチへ反射して届く光を、小区画ごとに集め直す (patchsub)。

棚板のすぐ下まで壁のパッチが届いていると、棚板の上に当たる強い反射光が下の暗い
部分にも平均の明るさで広がり、狭いすき間から棚板の下へ入る光が多くなる (暗い
床で +2%、patchdiv を 2 倍にしても減りにくい)。ラジオシティの解を出発点に、小区画の
中心へ届く間接光を測定面と同じ手順で集め、小区画の放射発散度を置き換える。これを
REFINE_PASS 回くり返す (小区画どうしの反射の反復にあたる)。p->B と収支の計算は
変えない (測定面へ配る光だけに使う)。patchsub を付けないときは値に使わず、
warn_patch_uniform がずれを見積もるために 1 回だけ行う。明暗がほかの
パッチの平均を変える分は uneven_mean で別に求める。

leafscatter では、群落の横の側壁に当たる散乱光をパッチの平均でだけ数えている
(canopy_side_irr) ので、平均は変えずに小区画の間の比だけを使う (1 回)。
*/
#define REFINE_PASS 4
#define REFINE_MAX 40            /* 向かい合う白い板の間では 4 回で足りない */
#define REFINE_LOCAL 3e-3        /* 同じく、いちばん動いているパッチで */
#define REFINE_TOL 1e-3          /* 1 回の変化 (間接光・直接光に対する比) */

static void refine_patches(ppfd_t *p, const strans_t *str, int nstr, const double *kext)
{
	const int nb = p->nbin, nb2 = nb * nb, nl = p->nlam;
	const int est = (p->patchsub <= 1);                        /* 警告の見積もりだけに使う */
	const int npass = est ? 1 : REFINE_MAX;
	double chg = 0.0, loc = 0.0;
	const size_t len = (size_t)p->npatch * nb2 * nl;
	double *dir = (double *)xmalloc(len * sizeof(double));     /* 直接光の差 (direct_patch) */
	double *add = (double *)xmalloc(len * sizeof(double));
	size_t  m;
	int     ip, pass;

	for (m = 0; m < len; m++) dir[m] = p->esub[m];
	for (pass = 0; pass < npass; pass++) {
		for (m = 0; m < len; m++) add[m] = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (ip = 0; ip < p->npatch; ip++) {
			const patch_t *q = &p->patch[ip];
			const double *rho = p->mat[q->imat].rho;
			const vec3_t eu = v_sub(q->p[1], q->p[0]), ev = v_sub(q->p[3], q->p[0]);
			double *a = &add[(size_t)ip * nb2 * nl];
			const int keep = canopy_feeds(p, ip);
			double rmax = 0.0;
			int    k, il;

			for (il = 0; il < nl; il++) {
				if (rho[il] > rmax) rmax = rho[il];
			}
			if (p->pcov[ip] || (rmax <= 0.0)) continue;    /* 光らないパッチは分けなくてよい */
			for (k = 0; k < nb2; k++) {
				const double u = ((k % nb) + 0.5) / nb, v = ((k / nb) + 0.5) / nb;
				gather_indirect(p, v_add(q->p[0], v_add(v_scale(eu, u), v_scale(ev, v))), q->n,
				                str, nstr, kext, &a[(size_t)k * nl]);
			}
			for (il = 0; il < nl; il++) {
				/* ラジオシティの解でこのパッチに届いた間接光 */
				const double ei = (rho[il] > 0.0)
					? ((p->B[((size_t)ip * nl) + il] / rho[il]) - p->Ed[((size_t)ip * nl) + il]) : 0.0;
				double g = 0.0;
				for (k = 0; k < nb2; k++) g += a[((size_t)k * nl) + il];
				g /= nb2;
				for (k = 0; k < nb2; k++) {
					double *w = &a[((size_t)k * nl) + il];
					if (rho[il] <= 0.0) *w = 0.0;
					else if (!keep) *w -= ei;
					else *w = ((g > 0.0) && (ei > 0.0)) ? (ei * ((*w / g) - 1.0)) : 0.0;
				}
			}
		}
		/* 集め終えてから置き換える (途中で変えると結果がパッチの順とスレッド数で変わる) */
		{
			/*
			全体の平均だけで見ると、棚板で仕切った先の明るい段が変化を薄めて、
			まだ動いている段があるのに止まる (上の段の灯具しだいで下が -24%)。
			パッチごとの比でも見る。
			*/
			double sd = 0.0, st = 0.0, bm = 0.0;
			loc = 0.0;
			for (ip = 0; ip < p->npatch; ip++) {
				double b = 0.0;
				int il;
				for (il = 0; il < nl; il++) b += p->B[((size_t)ip * nl) + il];
				if (b > bm) bm = b;
			}
			for (ip = 0; ip < p->npatch; ip++) {
				const double *rho = p->mat[p->patch[ip].imat].rho, a = p->patch[ip].area;
				double pd = 0.0, pt = 0.0;
				int k, il;
				for (il = 0; il < nl; il++) {
					st += a * p->B[((size_t)ip * nl) + il];
					pt += p->B[((size_t)ip * nl) + il];
					for (k = 0; k < nb2; k++) {
						const size_t j = (((((size_t)ip * nb2) + k) * nl) + il);
						const double e = rho[il] * fabs((dir[j] + add[j]) - p->esub[j]) / nb2;
						sd += a * e;
						pd += e;
					}
				}
				if ((pt > 1e-9 * bm) && (pd > loc * pt)) loc = pd / pt;
			}
			chg = (st > 0.0) ? (sd / st) : 0.0;
		}
		for (m = 0; m < len; m++) p->esub[m] = dir[m] + add[m];
		/* 4 回は必ず行い、まだ動いていれば止まるまで続ける */
		if ((pass + 1 >= REFINE_PASS) && (chg <= REFINE_TOL) && (loc <= REFINE_LOCAL)) {
			pass++;
			break;
		}
	}
	if (est) uneven_mean(p, str, nstr, kext);
	if (p->patchsub > 1) plog(p, "patchsub : light on %d x %d sub-cells per patch, reflected light regathered %d times\n", nb, nb, pass);
	if ((npass == REFINE_MAX) && ((chg > REFINE_TOL) || (loc > REFINE_LOCAL))) {
		plog(p, "* WARNING : patchsub : the regathered light still changes by up to %.2g after %d passes (use montecarlo)\n", fmax(chg, loc), npass);
		fprintf(stderr, "*** warning : patchsub : reflected light inside the patches has not converged (use montecarlo)\n");
	}
	free(dir);
	free(add);
}

/* 群落の面から返る光 M [nslab*2*nlam] (上面、下面) のうち点 x に直接届く分を E へ足す */
/* 厚さ T (√(1-ω) を掛けた光学厚さ)・減衰固有値 q の葉の層が返す割合 */
static double leaf_refl(double q, double T)
{
	const double r = (1.0 - q) / (1.0 + q), t = exp(-T);
	return (r * (1.0 - (t * t))) / (1.0 - (r * r * t * t));
}

/*
厚さ T の葉の層を抜ける光の、leafscatter を付けない計算 (exp(-T)) に対する比。exp(-T) は
下へ限りなく続く群落の減り方で、層の出口から先に葉が無ければ返ってくる光が無い分だけ少ない。
遠赤色で最大 2 割 : 暗い壁の群落の下の R:FR は表示より 28% 高い。
*/
static double leaf_pass(double q, double T)
{
	const double r = (1.0 - q) / (1.0 + q), t = exp(-T);
	return (1.0 - (r * r)) / (1.0 - (r * r * t * t));
}

/* スラブ j と同じ範囲でその上 (dir = 1) か下 (-1) にすき間なく続くスラブ。無ければ -1 */
static int leaf_next(const ppfd_t *p, int j, int dir)
{
	const double eps = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const cslab_t *c = &p->slab[j];
	int k;

	for (k = 0; k < p->nslab; k++) {
		const cslab_t *b = &p->slab[k];
		if ((k == j) || (fabs((dir > 0) ? (b->zbot - c->ztop) : (b->ztop - c->zbot)) > eps)) continue;
		if ((fabs(b->x0 - c->x0) <= eps) && (fabs(b->x1 - c->x1) <= eps)
		 && (fabs(b->y0 - c->y0) <= eps) && (fabs(b->y1 - c->y1) <= eps)) return k;
	}
	return -1;
}

/* 重ねて書いた群落をまとめた、√(1-ω) を掛けた光学厚さ (z より上 dir = 1、下 -1、全部 0) */
static double leaf_depth(const ppfd_t *p, int j, double z, int dir, int il)
{
	double T = 0.0;
	int    k, d;

	for (d = -1; d <= 1; d += 2) {
		for (k = (d < 0) ? j : leaf_next(p, j, 1); k >= 0; k = leaf_next(p, k, d)) {
			const cslab_t *c = &p->slab[k];
			double lo = c->zbot, hi = c->ztop;
			if ((dir > 0) && (lo < z)) lo = z;
			if ((dir < 0) && (hi > z)) hi = z;
			if (hi > lo) T += c->k0 * c->a * (hi - lo) * sqrt(1.0 - canopy_omega_slab(p, k, il));
		}
	}
	return T;
}

/*
栽培ベッドの側面 k (0 : -x、1 : +x、2 : -y、3 : +y) の、通路に面した矩形。壁に付いた側面と、
隣のベッドが接して隠す部分は除く。見えるところが無ければ 0。
*/
static int leaf_side(const ppfd_t *p, int j, int k, vec3_t *c, vec3_t *n)
{
	const double eps = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const cslab_t *s = &p->slab[j];
	const double w = (k == 0) ? s->x0 : ((k == 1) ? s->x1 : ((k == 2) ? s->y0 : s->y1));
	double zlo = s->zbot;
	int i;

	if (s->full || (w <= eps) || (w >= ((k < 2) ? p->Lx : p->Ly) - eps)) return 0;
	for (i = 0; i < p->nslab; i++) {
		const cslab_t *b = &p->slab[i];
		const double wb = (k == 0) ? b->x1 : ((k == 1) ? b->x0 : ((k == 2) ? b->y1 : b->y0));
		if ((i == j) || (fabs(wb - w) > eps)) continue;
		if ((k < 2) ? ((b->y0 > s->y0 + eps) || (b->y1 < s->y1 - eps)) : ((b->x0 > s->x0 + eps) || (b->x1 < s->x1 - eps))) continue;
		if ((b->zbot <= zlo + eps) && (b->ztop > zlo)) zlo = b->ztop;
	}
	if (zlo >= s->ztop - eps) return 0;
	*n = v_make((k == 0) ? -1.0 : ((k == 1) ? 1.0 : 0.0), (k == 2) ? -1.0 : ((k == 3) ? 1.0 : 0.0), 0.0);
	if (k < 2) {
		c[0] = v_make(w, s->y0, zlo); c[1] = v_make(w, s->y1, zlo);
		c[2] = v_make(w, s->y1, s->ztop); c[3] = v_make(w, s->y0, s->ztop);
	}
	else {
		c[0] = v_make(s->x0, w, zlo); c[1] = v_make(s->x1, w, zlo);
		c[2] = v_make(s->x1, w, s->ztop); c[3] = v_make(s->x0, w, s->ztop);
	}
	return 1;
}

/* 群落の面 (スラブごとに 上・下・側面 4 つ) が返す光 M を、点 x (法線 nz) で受ける分 */
static void add_leaf_return(const ppfd_t *p, vec3_t x, vec3_t nz, const double *M, const strans_t *str, int nstr,
                            const double *kext, double *E)
{
	const int nl = p->nlam;
	int js, il, k, i2;

	for (js = 0; js < p->nslab; js++) {
		int istop = 0;
		const double f = slab_face_ff(p, x, nz, js, str, nstr, &istop);
		if (f > 0.0) {
			const double *m = &M[(((size_t)js * 6) + (istop ? 0 : 1)) * nl];
			for (il = 0; il < nl; il++) E[il] += f * m[il];
		}
		for (k = 0; k < 4; k++) {
			const double *m = &M[(((size_t)js * 6) + 2 + k) * nl];
			vec3_t c[4], n;
			if (!leaf_side(p, js, k, c, &n)) continue;
			for (i2 = -1; i2 < nstr; i2++) {
				vec3_t cc[4], ce, o;
				double fs, s;
				int v;
				for (v = 0; v < 4; v++) cc[v] = (i2 < 0) ? c[v] : spec_apply(p, &str[i2], c[v]);
				ce = v_scale(v_add(cc[0], cc[2]), 0.5);
				o = v_add(v_scale(v_add(c[0], c[2]), 0.5), n);
				if (i2 >= 0) o = spec_apply(p, &str[i2], o);
				if (v_dot(v_sub(x, ce), v_sub(o, ce)) <= 0.0) continue;         /* 面の裏側 */
				fs = canopy_plane_ff_point(p, x, nz, cc, (i2 < 0) ? NULL : str[i2].n);
				if (fs <= 0.0) continue;
				if (i2 >= 0) fs *= str[i2].w;
				/* 途中の群落で減る分 (面の中心への 1 本で代表させる) */
				s = canopy_path(p, x, v_add(ce, v_scale(v_sub(o, ce), 1e-6)));
				for (il = 0; il < nl; il++) E[il] += fs * m[il] * exp(-kext[il] * s);
			}
		}
	}
}

/* 群落の中の測定面 : 上と下の葉が返し合う分 (Ec はいまの値、Ea は外から返る分。Ea へ足す)。loss = 1 なら抜ける光の損失も数える */
static void leaf_inside(const ppfd_t *p, vec3_t x, vec3_t n, const double *M, const double *e, const strans_t *str, int nstr,
                        const double *kext, const double *Ec, int loss, double *Ea)
{
	const int nl = p->nlam;
	double *Eo;
	int     j, il;

	for (j = 0; j < p->nslab; j++) {
		const cslab_t *c = &p->slab[j];
		if ((x.z > c->zbot) && (x.z < c->ztop) && (x.x >= c->x0) && (x.x <= c->x1) && (x.y >= c->y0) && (x.y <= c->y1)) break;
	}
	if ((j >= p->nslab) || (fabs(n.z) < 0.1)) return;
	Eo = (double *)xcalloc((size_t)nl, sizeof(double));      /* 裏側へ届く光 */
	direct_point(p, x, v_scale(n, -1.0), Eo);
	gather_indirect(p, x, v_scale(n, -1.0), str, nstr, kext, Eo);
	add_leaf_return(p, x, v_scale(n, -1.0), M, str, nstr, kext, Eo);
	gather_mean(p, e, x, v_scale(n, -1.0), str, nstr, kext, Eo);
	for (il = 0; il < nl; il++) {
		const double q = sqrt(1.0 - canopy_omega_slab(p, j, il));
		const double rf = leaf_refl(q, leaf_depth(p, j, x.z, (n.z > 0.0) ? 1 : -1, il));   /* 面が向く側の葉 */
		const double rb = leaf_refl(q, leaf_depth(p, j, x.z, (n.z > 0.0) ? -1 : 1, il));
		const double pf = loss ? leaf_pass(q, leaf_depth(p, j, x.z, (n.z > 0.0) ? 1 : -1, il)) : 1.0;
		const double pb = loss ? leaf_pass(q, leaf_depth(p, j, x.z, (n.z > 0.0) ? -1 : 1, il)) : 1.0;
		const double E0 = Ec[il] + Ea[il];
		Ea[il] += fabs(n.z) * ((((pf * E0) + (rf * pb * Eo[il])) / (1.0 - (rf * rb))) - E0);
	}
	free(Eo);
}

/* パッチに当たる分と、そのあとのくり返し反射 (e [npatch*nlam]) */
static void leaf_spread(const ppfd_t *p, const double *M, const strans_t *str, int nstr, const double *kext, double *e)
{
	const int nl = p->nlam;
	int ip;

	memset(e, 0, (size_t)p->npatch * nl * sizeof(double));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (ip = 0; ip < p->npatch; ip++) {
		if (!p->pcov[ip]) add_leaf_return(p, p->patch[ip].c, p->patch[ip].n, M, str, nstr, kext, &e[(size_t)ip * nl]);
	}
	radiosity_spread(p, e);
}

static void warn_leaf_off(ppfd_t *p, const strans_t *str, int nstr, const double *kext)
{
	enum {NG = 4, NPASS = 3};
	const int nl = p->nlam, n = p->npatch, nf = 6 * p->nslab;
	const char *adv;
	double *M, *D, *G, *I, *e, *ep;
	int     js, il, it, ip, jf, pass, any = 0;

	if (!p->canopy.on || p->canopy.scatter) return;
	for (il = 0; il < nl; il++) {
		if (canopy_omega(p, il) > 0.0) any = 1;
	}
	if (!any) return;
	adv = leafscatter_allowed(p) ? "leafscatter = on, or montecarlo" : "montecarlo";

	/*
	群落の面から返る光 [W/m²]。返った光は壁で反射して群落へ戻り、また返るので、面に
	当たる光を NPASS 回集め直し、残りは減り方の比で足す (1 回だけだと白い壁の部屋で
	R:FR のずれ 49% を 27% と書き、足りない面では黙っていた)。D はその回に増えた分。
	*/
	M = (double *)xcalloc((size_t)nf * nl, sizeof(double));
	D = (double *)xcalloc((size_t)nf * nl, sizeof(double));
	G = (double *)xcalloc((size_t)nf * nl, sizeof(double));
	I = (double *)xcalloc((size_t)nf * nl, sizeof(double));      /* 上面・下面に入る光 */
	e = (double *)xcalloc((size_t)n * nl, sizeof(double));
	for (pass = 0; pass < NPASS; pass++) {
		memset(G, 0, (size_t)nf * nl * sizeof(double));
		memset(I, 0, (size_t)nf * nl * sizeof(double));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) private(js, il)
#endif
		for (jf = 0; jf < nf; jf++) {
			const cslab_t *c;
			vec3_t cr[4], nz;
			double *E, *Ed, *g = &G[(size_t)jf * nl];
			int k, kf = jf % 6;
			js = jf / 6;
			c = &p->slab[js];
			if (kf < 2) {
				const double z = kf ? c->zbot : c->ztop;
				if (leaf_next(p, js, kf ? -1 : 1) >= 0) continue;       /* 重ねて書いた群落の合わせ目 */
				nz = v_make(0.0, 0.0, kf ? -1.0 : 1.0);
				cr[0] = v_make(c->x0, c->y0, z); cr[1] = v_make(c->x1, c->y0, z); cr[3] = v_make(c->x0, c->y1, z);
			}
			else if (!leaf_side(p, js, kf - 2, cr, &nz)) continue;
			E = (double *)xcalloc((size_t)nl * 2, sizeof(double));
			Ed = &E[nl];
			for (k = 0; k < NG * NG; k++) {
				/* 有理数の格子から少しずらす (影の縁に乗らないように) */
				const vec3_t x = v_add(cr[0], v_add(v_scale(v_sub(cr[1], cr[0]), ((k % NG) + 0.4871) / NG),
				                                    v_scale(v_sub(cr[3], cr[0]), ((k / NG) + 0.5113) / NG)));
				if (pass == 0) {
					direct_point(p, x, nz, Ed);
					gather_indirect(p, x, nz, str, nstr, kext, E);
				}
				else {
					add_leaf_return(p, x, nz, D, str, nstr, kext, E);
					gather_mean(p, e, x, nz, str, nstr, kext, E);
				}
			}
			for (il = 0; il < nl; il++) {
				const double q = sqrt(1.0 - canopy_omega_slab(p, js, il));
				const double T = (kf < 2) ? leaf_depth(p, js, 0.0, 0, il)
				                          : (c->k0 * c->a * q * ((kf < 4) ? (c->x1 - c->x0) : (c->y1 - c->y0)));
				/*
				灯具の光は上から立って入り、深い所で散乱するので、一様に入る光より返りが少ない
				(1 - q H(μ)、H(μ) = (1 + 2μ) / (1 + 2μq)。μ = 0.85 で代表させる)。
				*/
				const double mu = 0.85, rb = 1.0 - (q * (1.0 + (2.0 * mu)) / (1.0 + (2.0 * mu * q)));
				const double wd = ((kf < 2) && (q < 1.0)) ? (rb * (1.0 + q) / (1.0 - q)) : 1.0;
				g[il] = ((E[il] + (wd * Ed[il])) / (NG * NG)) * leaf_refl(q, T);
				if (kf < 2) I[((size_t)jf * nl) + il] = (E[il] + Ed[il]) / (NG * NG);
			}
			free(E);
		}
		/* 上面から入って下面へ抜ける光 (とその逆) の、計算より少ない分を負の光として出口の面から出す */
		for (js = 0; js < p->nslab; js++) {
			int kf;
			for (kf = 0; kf < 2; kf++) {
				int k = js, m;
				while ((m = leaf_next(p, k, kf ? 1 : -1)) >= 0) k = m;      /* 重ねて書いた群落の反対の端 */
				if (leaf_next(p, js, kf ? -1 : 1) >= 0) continue;
				for (il = 0; il < nl; il++) {
					const double T = leaf_depth(p, js, 0.0, 0, il);
					G[(((size_t)((6 * k) + 1 - kf)) * nl) + il] -= I[(((size_t)((6 * js) + kf)) * nl) + il] * exp(-T)
						* (1.0 - leaf_pass(sqrt(1.0 - canopy_omega_slab(p, js, il)), T));
				}
			}
		}
		for (il = 0; il < nl; il++) {
			double a = 0.0, b = 0.0, w = 1.0;
			if (pass == NPASS - 1) {
				/* まだ続く分 : 1 回ごとに r 倍になるとみて 1/(1 - r) 倍する */
				for (jf = 0; jf < nf; jf++) {
					a += G[((size_t)jf * nl) + il];
					b += D[((size_t)jf * nl) + il];
				}
				if ((b > 0.0) && (a < b)) w = 1.0 / (1.0 - fmin(a / b, 0.9));
			}
			for (jf = 0; jf < nf; jf++) M[((size_t)jf * nl) + il] += w * G[((size_t)jf * nl) + il];
		}
		memcpy(D, G, (size_t)nf * nl * sizeof(double));
		leaf_spread(p, (pass == NPASS - 1) ? M : D, str, nstr, kext, e);
	}
	/* 葉が返した光は最後に壁が吸収する。残差で求めた群落の吸収は、その分だけ大きい */
	{
		double *w = (double *)xcalloc((size_t)nl, sizeof(double));
		for (ip = 0; ip < n; ip++) {
			const pmat_t *m = &p->mat[p->patch[ip].imat];
			if (p->pcov[ip]) continue;
			for (il = 0; il < nl; il++) w[il] += p->patch[ip].area * (1.0 - m->rho[il] - m->rhos) * e[((size_t)ip * nl) + il];
		}
		p->leafoff_w = 0.0;
		for (il = 0; il < nl; il++) p->leafoff_w += w[il];
		p->leafoff_ppf = calc_ppfd(p, w);
		free(w);
	}
	/* D : 返る光だけ (抜ける光の損失を除いた正の分) */
	for (jf = 0; jf < nf * nl; jf++) D[jf] = fmax(M[jf], 0.0);
	ep = (double *)xcalloc((size_t)n * nl, sizeof(double));
	leaf_spread(p, D, str, nstr, kext, ep);
	free(G);
	free(I);

	for (it = 0; it < p->ntarget; it++) {
		const target_t *t = &p->target[it];
		const int mx = (t->nx < 5) ? t->nx : 5, my = (t->ny < 5) ? t->ny : 5;
		double *E0 = (double *)xcalloc((size_t)nl, sizeof(double));
		double *E1 = (double *)xcalloc((size_t)nl, sizeof(double));
		double *Ea = (double *)xmalloc((size_t)nl * sizeof(double));
		double *Ep = (double *)xcalloc((size_t)nl, sizeof(double));
		double *Er = (double *)xmalloc((size_t)nl * sizeof(double));
		double q0, q1, d, rd = 0.0, fr0 = 0.0, dp, rp = 0.0;
		int k, hasfr = 0, inside = 0;
		for (k = 0; k < mx * my; k++) {
			const int ix = (((2 * (k % mx)) + 1) * t->nx) / (2 * mx), iy = (((2 * (k / mx)) + 1) * t->ny) / (2 * my);
			const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
			const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
			const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
			const vec3_t x = v_add(org, v_add(v_scale(eu, (ix + 0.5) / t->nx), v_scale(ev, (iy + 0.5) / t->ny)));
			const double *Ec = &t->E[(size_t)((iy * t->nx) + ix) * nl];
			for (il = 0; il < nl; il++) E0[il] += Ec[il];
			memset(Ea, 0, (size_t)nl * sizeof(double));
			add_leaf_return(p, x, t->n, M, str, nstr, kext, Ea);
			gather_mean(p, e, x, t->n, str, nstr, kext, Ea);
			leaf_inside(p, x, t->n, M, e, str, nstr, kext, Ec, 1, Ea);
			memset(Er, 0, (size_t)nl * sizeof(double));
			add_leaf_return(p, x, t->n, D, str, nstr, kext, Er);
			gather_mean(p, ep, x, t->n, str, nstr, kext, Er);
			leaf_inside(p, x, t->n, D, ep, str, nstr, kext, Ec, 0, Er);
			for (il = 0; il < nl; il++) Ep[il] += Er[il];
			for (il = 0; il < nl; il++) E1[il] += Ea[il];
		}
		for (il = 0; il < nl; il++) {
			E1[il] += E0[il];
			Ep[il] += E0[il];
		}
		q0 = calc_ppfd(p, E0);
		q1 = calc_ppfd(p, E1);
		d = (q0 > 0.0) ? ((q1 / q0) - 1.0) : 0.0;
		dp = (q0 > 0.0) ? ((calc_ppfd(p, Ep) / q0) - 1.0) : 0.0;
		{
			const double r0 = calc_bandppf(p, E0, 655.0, 665.0), f0 = calc_bandppf(p, E0, 725.0, 735.0);
			const double r1 = calc_bandppf(p, E1, 655.0, 665.0), f1 = calc_bandppf(p, E1, 725.0, 735.0);
			if ((r0 > 0.0) && (f0 > 0.0) && (r1 > 0.0) && (f1 > 0.0)) {
				fr0 = r0 / f0;
				rd = ((r1 / f1) / fr0) - 1.0;
				rp = ((calc_bandppf(p, Ep, 655.0, 665.0) / calc_bandppf(p, Ep, 725.0, 735.0)) / fr0) - 1.0;
				hasfr = 1;
			}
		}
		for (ip = 0; ip < p->nemit - p->nimage; ip++) {
			/* 灯具が群落の中・横にあると、葉へ直接入る光をこの見積もりは数えない (実際は数倍) */
			for (js = 0; js < p->nslab; js++) {
				if ((p->emit[ip].pos.z < p->slab[js].ztop) && (p->emit[ip].pos.z > p->slab[js].zbot)) inside = 1;
			}
		}
		/* 返る光と抜ける光の損失が打ち消し合うときも、片方だけの大きさで知らせる (見積もりの差は当てにならない) */
		if ((fabs(d) > 0.01) || (fabs(rd) > 0.05) || (dp > 0.01) || (fabs(rp) > 0.05)) {
			char msg[128], fr[64] = "";      /* 赤か遠赤の光が無ければ R:FR は書かない */
			const char *in = inside ? ", and several times more with a lamp at canopy height" : "";
			if ((fabs(d) > 0.01) || (fabs(rd) > 0.05)) {
				if (hasfr) snprintf(fr, sizeof(fr), "; R:FR should be about %.2f, not %.2f", fr0 * (1.0 + rd), fr0);
				snprintf(msg, sizeof(msg), "counting it changes the average PPFD by about %+.1f %%%s", 100.0 * d, fr);
			}
			else {
				if (hasfr) snprintf(fr, sizeof(fr), " and %.0f %% in R:FR", 100.0 * fabs(rp));
				snprintf(msg, sizeof(msg), "it matters by up to about %.1f %% in the average PPFD%s", 100.0 * dp, fr);
			}
			plog(p, "* WARNING : target \"%s\" : light scattered back by the leaves is ignored without leafscatter; %s%s (use %s)\n",
				t->name, msg, in, adv);
			fprintf(stderr, "*** warning : target \"%s\" : light scattered back by the leaves is ignored (%s%s); use %s\n",
				t->name, msg, in, adv);
		}
		free(E0);
		free(E1);
		free(Ea);
		free(Ep);
		free(Er);
	}
	free(D);
	free(M);
	free(e);
	free(ep);
}

/* 0 : PPFD、1 : 赤 (600-700 nm)、2 : 遠赤 (700-780 nm) の光量子 */
static double leaf_band(const ppfd_t *p, const double *E, int band)
{
	return (band == 0) ? calc_ppfd(p, E) : ((band == 1) ? calc_bandppf(p, E, 600.0, 700.0) : calc_bandppf(p, E, 700.0, 780.0));
}

/*
leafscatter のカラムは横に一様とみなすので、群落の一部だけが照らされていると
(棚の影が落ちる、広い群落の端だけ明るい) 暗い側の側面からも平均の明るさで
散乱光が出る (ベッドの横の面で最大 3.5 倍の実例)。群落の中ほどの高さで直接光を
見て、4 つの辺ぎわの平均が全体の平均の 0.7〜1.4 倍を外れたら leafdiv を勧める。
測定面が群落の高さにかかるときだけ標準エラーにも出す。
灯具が群落の下・中・横にあると、中ほどの高さの上向きの面には直接光がほとんど
届かない。そのときは 6 つの向きの和で見る (上向きだけを見ると、群落の横の面が
2.3 倍でも黙っていた)。反射光が主なら反射光も足す。
*/
static void leaf_light(const ppfd_t *p, vec3_t x, int six, int refl, const strans_t *str, int nstr, const double *kext, double *E)
{
	const vec3_t n[6] = {{0.0, 0.0, 1.0}, {0.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, -1.0, 0.0}};
	double *e = (double *)xmalloc((size_t)p->nlam * sizeof(double));
	int k, il;

	for (il = 0; il < p->nlam; il++) E[il] = 0.0;
	for (k = 0; k < (six ? 6 : 1); k++) {
		memset(e, 0, (size_t)p->nlam * sizeof(double));
		if (refl != 2) direct_point(p, x, n[k], e);         /* 2 = 反射光だけ */
		if (refl) gather_indirect(p, x, n[k], str, nstr, kext, e);
		for (il = 0; il < p->nlam; il++) E[il] += e[il];
	}
	free(e);
}

/*
下・横からの光が主な群落で、leafdiv で割っても残るずれがあるか。8 x 8 点の明るさ v (反射光も
数える) の 4 つの端の平均のうち、いちばん暗い端が全体の平均の 0.15 倍を切るかを見る。
光子追跡と 16 配置で比べると、0.18 倍以上なら 4 分割で比べても 6% 以内、0.09 倍以下では
暗い側が最大 21% ずれた (8 x 8 に割っても減らない)。明るい端は 4 倍を超えても合う。
*/
static int dim_edge(const double *v)
{
	double e[4] = {0.0, 0.0, 0.0, 0.0}, sum = 0.0;
	int k;

	for (k = 0; k < 64; k++) sum += v[k] / 8.0;
	for (k = 0; k < 8; k++) {
		e[0] += v[8 * k];
		e[1] += v[(8 * k) + 7];
		e[2] += v[k];
		e[3] += v[56 + k];
	}
	return fmin(fmin(e[0], e[1]), fmin(e[2], e[3])) < 0.15 * sum;
}

/*
all = 1 なら、上向きの光で判定した群落を 6 方向の直接光の和でも見直す。葉が受けて散乱
するのは全方向の光なので、上から一様に照らしていても、横からの補光が片寄れば葉の返す光は
片寄る (上 10 W + 左から 5 W で、群落の中と下の R:FR が左右で +9 / -13% ずれて黙っていた)。
*/
static int warn_leaf_band(ppfd_t *p, const strans_t *str, int nstr, const double *kext, int band, int all, int ask)
{
	enum {NG = 8};
	const int split = (p->canopy.ndivx * p->canopy.ndivy) > 1;
	double *E, *res;                        /* res[6 * j] : 平均、4 つの端の明るさ、下・横からの直接光か (1 : 暗い端がある、-1 : 無い) */
	char   adv[64];
	int j, it, sees = 0, side = 0, six = 0, refl = 0, seen = 0;
	const char *col = all ? ((band == 0) ? " (all directions)" : ((band == 1) ? " in the red (all directions)" : " in the far red (all directions)"))
	                      : ((band == 0) ? "" : ((band == 1) ? " in the red" : " in the far red"));
	double dim = 0.0, worst = 1.0, skew = 1.0, chg = 0.0, red = 0.0, far = 0.0, par = 0.0;

	if (!p->canopy.on || !p->canopy.scatter) return 0;
	/* 上からの光が一様なら 4 分割で足りる (光子追跡と 5% 以内。8 分割でも良くならない) ので、勧めるものが無い */
	if (all && (p->canopy.ndivx >= 4) && (p->canopy.ndivy >= 4)) return 0;
	if (!split) sprintf(adv, "use leafdiv = 4 4 or more");
	/* 4 x 4 より細かくしても、暗い側のずれは減らない (1 辺だけ照らした群落の R:FR が 4、8、12 分割で -35、-38、-38%) */
	else if ((p->canopy.ndivx >= 4) && (p->canopy.ndivy >= 4)) sprintf(adv, "finer leafdiv does not help; use montecarlo");
	else {
		const int nx = (p->canopy.ndivx >= 4) ? p->canopy.ndivx : (2 * p->canopy.ndivx);
		const int ny = (p->canopy.ndivy >= 4) ? p->canopy.ndivy : (2 * p->canopy.ndivy);
		sprintf(adv, "use leafdiv = %d %d, or montecarlo", (nx > 4) ? nx : 4, (ny > 4) ? ny : 4);
	}
	E = (double *)xmalloc((size_t)p->nlam * sizeof(double));
	res = (double *)xcalloc((size_t)p->nslab * 6, sizeof(double));
	for (j = 0; j < p->nslab; j++) {
		const cslab_t *c = &p->slab[j];
		double v[NG * NG], edge[4] = {0.0, 0.0, 0.0, 0.0}, sum = 0.0;
		int ix, iy, k;
		if ((c->lai <= 0.0) || (c->k0 <= 0.0)) continue;
		if (c->gn > 0) {
			/*
			粗い点で、上向きの直接光・6 方向の直接光・反射光の大きさを比べる。どの明るさで
			見るかは割る前の群落で 1 度だけ決める (区画ごとに決めると、灯具から遠い区画だけ
			6 方向の和になり、上からだけ照らしていても横から照らしたと書く)。
			*/
			const double gx0 = (c->gn > 1) ? c->gx0 : c->x0, gx1 = (c->gn > 1) ? c->gx1 : c->x1;
			const double gy0 = (c->gn > 1) ? c->gy0 : c->y0, gy1 = (c->gn > 1) ? c->gy1 : c->y1;
			double q1 = 0.0, q6 = 0.0, qr = 0.0, tot[64];
			six = refl = 0;
			for (k = 0; k < 64; k++) {
				const vec3_t x = v_make(gx0 + ((((k % 8) + 0.4871) / 8) * (gx1 - gx0)),
				                        gy0 + ((((k / 8) + 0.5113) / 8) * (gy1 - gy0)), 0.5 * (c->ztop + c->zbot));
				leaf_light(p, x, 0, 0, str, nstr, kext, E);
				q1 += leaf_band(p, E, band);
				leaf_light(p, x, 1, 0, str, nstr, kext, E);
				tot[k] = leaf_band(p, E, band);
				q6 += tot[k];
				if (p->B == NULL) continue;             /* 反射光をまだ解いていない (先に判定するとき) */
				leaf_light(p, x, 1, 2, str, nstr, kext, E);
				qr += leaf_band(p, E, band);
				tot[k] += leaf_band(p, E, band);
			}
			if (q1 < 0.2 * q6) six = 1;
			if (q6 < 0.2 * qr) six = refl = 1;
			if (six) sees = 1;
			dim = (six && !refl) ? (dim_edge(tot) ? 1.0 : -1.0) : 0.0;
			seen = six;                             /* 6 方向で判定済み (all = 1 では見直さない) */
		}
		if (all && seen) continue;
		for (iy = 0; iy < NG; iy++) {
			for (ix = 0; ix < NG; ix++) {
				/* 有理数の格子から少しずらす (影の縁に乗らないように) */
				const vec3_t x = v_make(c->x0 + (((ix + 0.4871) / NG) * (c->x1 - c->x0)),
				                        c->y0 + (((iy + 0.5113) / NG) * (c->y1 - c->y0)), 0.5 * (c->ztop + c->zbot));
				double q;
				leaf_light(p, x, six || all, refl, str, nstr, kext, E);
				q = leaf_band(p, E, band);
				if (band > 0) {
					par += leaf_band(p, E, 0);
					red += leaf_band(p, E, 1);
					far += leaf_band(p, E, 2);
				}
				v[(iy * NG) + ix] = q;
				sum += q / (NG * NG);
			}
		}
		if (sum <= 0.0) continue;
		for (k = 0; k < NG; k++) {
			edge[0] += v[k * NG] / NG;
			edge[1] += v[(k * NG) + NG - 1] / NG;
			edge[2] += v[k] / NG;
			edge[3] += v[((NG - 1) * NG) + k] / NG;
		}
		res[6 * j] = sum;
		for (k = 0; k < 4; k++) res[(6 * j) + 1 + k] = edge[k];
		res[(6 * j) + 5] = dim;
		for (k = 0; (k < 4) && !split && (p->ntray == 0); k++) {
			const double r = edge[k] / sum;
			if (fabs(r - 1.0) > fabs(worst - 1.0)) worst = r;
		}
		for (k = 0; (k < 4) && !split && (p->ntray == 0); k += 2) {
			/* 片寄り : 平均との比が小さくても、暗い側の端からは平均の明るさで出る */
			const double hi = fmax(edge[k], edge[k + 1]), lo = fmin(edge[k], edge[k + 1]);
			if (hi > skew * lo) skew = (lo > 0.0) ? (hi / lo) : 1e9;
		}
		for (it = 0; it < p->ntarget; it++) {
			const target_t *t = &p->target[it];
			const double z0 = t->sensor ? t->org.z : t->z;
			const double zu = t->sensor ? t->eu.z : 0.0, zv = t->sensor ? t->ev.z : 0.0;
			const double lo = z0 + ((zu < 0.0) ? zu : 0.0) + ((zv < 0.0) ? zv : 0.0);
			/* 群落の中と下、群落から返る光を受ける下・横向きの面がずれる (真上向きの面は影響が小さい) */
			if ((lo < c->ztop) || (t->n.z < 0.5)) sees = 1;
		}
	}
	free(E);
	if ((band > 0) && ((red < 0.02 * par) || (far < 0.02 * par))) {      /* R:FR が決まらない光 */
		free(res);
		return 0;
	}
	/*
	棚・トレイの縁で割った片 : 片の中の明暗を割る前の群落の平均に対する比に直し、群落の幅に
	占める片の幅を掛ける (片どうしの明暗はカラムが分かれているので数えない)。割って
	いない群落では幅の比が 1 で、上の判定と同じ。
	*/
	for (j = 0; !split && (p->ntray > 0) && (j < p->nslab); j++) {
		const cslab_t *c = &p->slab[j];
		const double w[2] = {(c->x1 - c->x0) / (c->gx1 - c->gx0), (c->y1 - c->y0) / (c->gy1 - c->gy0)};
		double avg = 0.0, area = 0.0;
		int i, k;
		if (res[6 * j] <= 0.0) continue;
		for (i = 0; i < p->nslab; i++) {
			const cslab_t *b = &p->slab[i];
			const double a = (b->x1 - b->x0) * (b->y1 - b->y0);
			if ((fabs(b->gx0 - c->gx0) > EPS) || (fabs(b->gx1 - c->gx1) > EPS) || (fabs(b->gy0 - c->gy0) > EPS)
			 || (fabs(b->gy1 - c->gy1) > EPS) || (fabs(b->zbot - c->zbot) > EPS) || (fabs(b->ztop - c->ztop) > EPS)) continue;
			avg += a * res[6 * i];
			area += a;
		}
		avg /= area;
		for (k = 0; k < 4; k++) {
			const double r = fmax(0.0, 1.0 + (w[k / 2] * (res[(6 * j) + 1 + k] - res[6 * j]) / avg));
			if (fabs(r - 1.0) > fabs(worst - 1.0)) worst = r;
		}
		for (k = 0; k < 4; k += 2) {
			const double e0 = res[(6 * j) + 1 + k], e1 = res[(6 * j) + 2 + k];
			const double q = w[k / 2] * fabs(e1 - e0) / avg;       /* (大 - 小) / 平均 → 大 / 小 */
			const double t = (q < 2.0) ? ((2.0 + q) / (2.0 - q)) : 1e9;
			if (t > skew) skew = t;
		}
	}
	/*
	leafdiv で割ってあれば、区画の端と平均の差を、割る前の群落の平均に対する比に
	直し、群落の幅に占める区画の幅を掛ける (区画の中の明暗はその幅でしか
	ならされない。掛けないと、精度が足りていても割る前と同じ警告が出続ける)。
	*/
	for (j = 0; split && (j < p->nslab); j++) {
		const cslab_t *c = &p->slab[j];
		double avg = 0.0, ge[4] = {0.0, 0.0, 0.0, 0.0};      /* 割る前の群落の平均と、4 つの端 */
		int i, k, ng[4] = {0, 0, 0, 0};
		for (i = 0; i < c->gn; i++) avg += res[6 * (j + i)] / c->gn;
		if (avg <= 0.0) continue;
		if (res[(6 * j) + 5] > 0.0) side = 1;
		/* 下・横からの光でも、暗い端が無ければ 4 分割で足りる (8 分割でも変わらない) */
		if ((res[(6 * j) + 5] < 0.0) && (p->canopy.ndivx >= 4) && (p->canopy.ndivy >= 4)) continue;
		for (i = 0; i < c->gn; i++) {
			const cslab_t *b = &p->slab[j + i];
			const double  *q = &res[6 * (j + i)];
			const int on[4] = {b->x0 <= c->gx0, b->x1 >= c->gx1, b->y0 <= c->gy0, b->y1 >= c->gy1};
			for (k = 0; k < 4; k++) {
				const double r = 1.0 + ((q[1 + k] - q[0]) / avg / ((k < 2) ? p->canopy.ndivx : p->canopy.ndivy));
				if (fabs(r - 1.0) > fabs(worst - 1.0)) {
					worst = r;
					chg = 100.0 * fabs(q[1 + k] - q[0]) / avg;
				}
				if (on[k]) { ge[k] += q[1 + k]; ng[k]++; }
			}
		}
		for (k = 0; k < 4; k++) {
			if (ng[k] > 0) ge[k] /= ng[k];
		}
		for (k = 0; k < 4; k += 2) {
			/* 4 つ以上に分けてあれば、区画の間のやりとりが片寄りを運ぶ。2 つや 3 つでは足りない */
			const double hi = fmax(ge[k], ge[k + 1]), lo = fmin(ge[k], ge[k + 1]);
			if (((k == 0) ? p->canopy.ndivx : p->canopy.ndivy) >= 4) continue;
			if (hi > skew * lo) skew = (lo > 0.0) ? (hi / lo) : 1e9;
		}
	}
	if (side) {
		free(res);
		plog(p, "* WARNING : leafscatter : the canopy is lit%s from below or from the side and one edge stays dark; leafdiv is not "
			"enough for that edge (use montecarlo)\n", col);
		if (sees) {
			fprintf(stderr, "*** warning : leafscatter : the canopy is lit unevenly%s from below or from the side; PPFD and R:FR "
				"near its dark edge may be off by 10 %% or more (use montecarlo)\n", col);
		}
		return 1;
	}
	free(res);
	if (ask) return sees && ((worst < 0.7) || (worst > 1.4) || (skew > 1.4));
	if ((worst >= 0.7) && (worst <= 1.4)) {
		if (skew <= 1.4) return 0;
		plog(p, "* WARNING : leafscatter : one canopy edge gets %.2f x the light%s of the opposite edge, but the "
			"scattered light is treated as uniform in that direction (%s)\n", skew, col, adv);
		if (sees) {
			fprintf(stderr, "*** warning : leafscatter : the canopy is lit unevenly%s (one edge gets %.2f x the light of the "
				"opposite edge); the light it returns may be off by 10 %% or more (%s)\n", col, skew, adv);
		}
		return 1;
	}
	if (split) {
		plog(p, "* WARNING : leafscatter : the direct light%s at the edge of a division differs from its mean by %.0f %% of the canopy "
			"average, but the scattered light is treated as uniform there (%s)\n", col, chg, adv);
		if (sees) {
			fprintf(stderr, "*** warning : leafscatter : the canopy is lit unevenly%s (the edge of one division differs from its mean by "
				"%.0f %% of the canopy average); R:FR inside and below it and the light it returns may be off by 10 %% or more (%s)\n",
				col, chg, adv);
		}
		return 1;
	}
	plog(p, "* WARNING : leafscatter : the direct light%s at a canopy edge is %.2f x the canopy average, but the "
		"scattered light is treated as uniform across the canopy (%s)\n", col, worst, adv);
	if (sees) {
		fprintf(stderr, "*** warning : leafscatter : the canopy is lit unevenly%s (edge / average = %.2f); "
			"R:FR inside and below it and the light it returns may be off by 10 %% or more (%s)\n", col, worst, adv);
	}
	return 1;
}

/*
灯具ごとにスペクトルが違うと、PPFD は一様でも赤や遠赤が片寄り、葉の返す光の R:FR が
ずれる (左右で灯具が違う部屋で -16%)。PPFD で黙っているときは赤と遠赤でも見る。
ask = 1 なら何も書かず、測定面に影響するむらがあれば 1 を返す (leaf_uneven)。
*/
static int warn_leaf_uniform(ppfd_t *p, const strans_t *str, int nstr, const double *kext, int ask)
{
	int i, mixed = 0;

	if (warn_leaf_band(p, str, nstr, kext, 0, 0, ask) || warn_leaf_band(p, str, nstr, kext, 0, 1, ask)) return 1;
	for (i = 1; i < p->nemit; i++) mixed |= (p->emit[i].ispec != p->emit[0].ispec);
	if (!mixed) return 0;
	for (i = 1; i <= 2; i++) {
		if (warn_leaf_band(p, str, nstr, kext, i, 0, ask) || warn_leaf_band(p, str, nstr, kext, i, 1, ask)) return 1;
	}
	return 0;
}

/*
棚・トレイの陰 (side = -1 なら下、+1 なら上) に、点の半分以上が入る測定面があるか。
面から離れると横から光が回るので、棚の短い辺の半分より近いものだけを見る。
群落を覆う割合が小さくても、陰の中では葉の光のずれがそのまま出る。
*/
static int tray_shades(const ppfd_t *p, double x0, double x1, double y0, double y1, double z, int side)
{
	const double gap = 0.5 * fmin(x1 - x0, y1 - y0);
	int it, k;

	for (it = 0; it < p->ntarget; it++) {
		const target_t *t = &p->target[it];
		int in = 0;
		for (k = 0; k < 25; k++) {
			const double a = ((k % 5) + 0.5) / 5, b = ((k / 5) + 0.5) / 5;
			const vec3_t x = v_add(t->org, v_add(v_scale(t->eu, a), v_scale(t->ev, b)));
			const double d = side * (x.z - z);
			if ((x.x > x0) && (x.x < x1) && (x.y > y0) && (x.y < y1) && (d >= 0.0) && (d < gap)) in++;
		}
		if (in >= 13) return 1;
	}
	return 0;
}

/*
カラムで表せない置き方 : 群落の中の傾いた測定面は、カラムの上下の流束から向きの重みで
作るので、近くの壁が半球を切る分や水平に近い向きの光を持たない (壁ぎわで 1.4〜14 倍、
中央で -10〜-20%)。群落のすぐ上下に一部だけを覆う棚・トレイがあると、面から出る光が
一様でなくなる (トレイの下で +8〜+49%)。どちらも値は直せないので知らせる。
*/
static void warn_leaf_shape(ppfd_t *p)
{
	int it, j, io, told = 0;

	if (!p->canopy.on || !p->canopy.scatter) return;
	for (it = 0; it < p->ntarget; it++) {
		const target_t *t = &p->target[it];
		int k, in = 0;
		if (!t->sensor || (fabs(t->n.z) > 0.9)) continue;
		for (j = 0; j < p->nslab; j++) {
			const cslab_t *c = &p->slab[j];
			if ((c->lai <= 0.0) || (c->k0 <= 0.0)) continue;
			for (k = 0; k < 25; k++) {
				const vec3_t x = canopy_side_of(p, v_add(t->org, v_add(v_scale(t->eu, ((k % 5) + 0.5) / 5),
				                                                       v_scale(t->ev, ((k / 5) + 0.5) / 5))), t->n);
				if ((x.x > c->x0) && (x.x < c->x1) && (x.y > c->y0) && (x.y < c->y1) && (x.z > c->zbot) && (x.z < c->ztop)) in = 1;
			}
		}
		if (!in) continue;
		plog(p, "* WARNING : target \"%s\" : a tilted plane inside a leafscatter canopy is only approximate "
			"(10-20 %% low in the middle, up to several times too high near a wall; use montecarlo)\n", t->name);
		fprintf(stderr, "*** warning : target \"%s\" : a tilted plane inside a leafscatter canopy is only approximate, "
			"above all near a wall (use montecarlo)\n", t->name);
	}
	for (j = 0; j < p->nslab; j++) {
		const cslab_t *c = &p->slab[j];
		/* leafdiv で割る前の群落で見る (区画ごとに見ると、同じ棚を何度も数える) */
		const double gx0 = (c->gn > 1) ? c->gx0 : c->x0, gx1 = (c->gn > 1) ? c->gx1 : c->x1;
		const double gy0 = (c->gn > 1) ? c->gy0 : c->y0, gy1 = (c->gn > 1) ? c->gy1 : c->y1;
		const double area = (gx1 - gx0) * (gy1 - gy0);
		const char  *adv = ((p->canopy.ndivx >= 4) && (p->canopy.ndivy >= 4)) ? "use montecarlo"
		                 : "leafdiv = 4 4 reduces it; use montecarlo";
		double cov[2] = {0.0, 0.0};
		int    s, shade[2] = {0, 0};
		if ((c->lai <= 0.0) || (c->k0 <= 0.0) || (c->gn < 1)) continue;
		for (io = 0; io < p->nocc + p->npanel; io++) {
			double x0, x1, y0, y1, z0, z1, a;
			if (io < p->nocc) {
				const occluder_t *o = &p->occ[io];
				x0 = o->x0; x1 = o->x1; y0 = o->y0; y1 = o->y1; z0 = o->z0; z1 = o->z1;
			}
			else {
				const panel_t *q = &p->panel[io - p->nocc];
				if (fabs(q->n.z) < 0.9) continue;
				x0 = q->org.x + fmin(q->eu.x, 0.0) + fmin(q->ev.x, 0.0);
				x1 = q->org.x + fmax(q->eu.x, 0.0) + fmax(q->ev.x, 0.0);
				y0 = q->org.y + fmin(q->eu.y, 0.0) + fmin(q->ev.y, 0.0);
				y1 = q->org.y + fmax(q->eu.y, 0.0) + fmax(q->ev.y, 0.0);
				z0 = q->org.z + fmin(q->eu.z, 0.0) + fmin(q->ev.z, 0.0);
				z1 = q->org.z + fmax(q->eu.z, 0.0) + fmax(q->ev.z, 0.0);
			}
			a = fmax(0.0, fmin(x1, gx1) - fmax(x0, gx0)) * fmax(0.0, fmin(y1, gy1) - fmax(y0, gy0));
			/* 群落の厚さより狭いすき間 */
			if ((z1 <= c->zbot) && (c->zbot - z1 < c->ztop - c->zbot)) {
				cov[0] += a;
				if ((a > 0.0) && tray_shades(p, x0, x1, y0, y1, z0, -1)) shade[0] = 1;
			}
			if ((z0 >= c->ztop) && (z0 - c->ztop < c->ztop - c->zbot)) {
				cov[1] += a;
				if ((a > 0.0) && tray_shades(p, x0, x1, y0, y1, z1, 1)) shade[1] = 1;
			}
		}
		for (s = 0; s < 2; s++) {
			if (((cov[s] < 0.2 * area) && !shade[s]) || (cov[s] > 0.98 * area)) continue;
			plog(p, "* WARNING : leafscatter : a shelf or tray close %s the canopy covers %.0f %% of it; light %s it may be "
				"too high by 10 %% or more (%s)\n",
				(s == 0) ? "below" : "above", 100.0 * cov[s] / area, (s == 0) ? "under" : "over", adv);
			if (!told) fprintf(stderr, "*** warning : leafscatter : light beyond a shelf or tray close to the canopy may be off by 10 %% "
				"or more (%s)\n", adv);
			told = 1;
		}
	}
}


static void gather_target(ppfd_t *p)
{
	const int nl = p->nlam;
	double *kext = (double *)xcalloc((size_t)nl, sizeof(double));
	strans_t *str = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	const int nstr = spec_transforms(p, str, MAXSPECT);
	const int nchk = subcheck(p);
	/* targetsub の確認の点。1 つ増やすだけだと、2 では薄い仕切りを 2 x 2 も 3 x 3 も外す */
	const int nmore = (p->targetsub + 1 > nchk) ? (p->targetsub + 1) : nchk;
	int     it, i;

	if (p->canopy.on) {
		for (i = 0; i < nl; i++) kext[i] = canopy_kext(p, i);
	}
	refine_patches(p, str, nstr, kext);

	for (it = 0; it < p->ntarget; it++) {
		target_t *t = &p->target[it];
		const double dx = (t->x1 - t->x0) / t->nx;
		const double dy = (t->y1 - t->y0) / t->ny;
		const int ncell = t->nx * t->ny;
		double *dq = (double *)xcalloc((size_t)ncell, sizeof(double));
		double *db = (double *)xcalloc((size_t)ncell * 3, sizeof(double));     /* マスごとの差 (add_bands の順) */
		double ecell, epat, dind[3];
		int ic, warned = 0;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (ic = 0; ic < ncell; ic++) {
			const int ix = ic % t->nx;
			const int iy = ic / t->nx;
			/* 受光面の法線 (target は上向き (0,0,1)、sensor は任意の向き) */
			const vec3_t nz = t->n;
			/* target は従来の式のまま (1 ビットも変えないため)。sensor は隅 + 2 辺 */
			const vec3_t x = t->sensor
				? v_add(t->org, v_add(v_scale(t->eu, (ix + 0.5) / t->nx), v_scale(t->ev, (iy + 0.5) / t->ny)))
				: v_make(t->x0 + ((ix + 0.5) * dx), t->y0 + ((iy + 0.5) * dy), t->z);
			double *E = &t->E[(size_t)ic * nl];
			/* 物体が横切るマスは、細い板に当たる点が 4 x 4 では 1 点しか無いことがある (直接光だけ細かく見る) */
			const int crossed = cell_crossed(p, t, ix, iy);
			const int nd = (crossed && (nmore < 8)) ? 8 : nmore;

			if (p->targetsub > 1) {
				double *Es = (double *)xmalloc((size_t)nl * sizeof(double));
				direct_cell(p, t, ix, iy, p->targetsub, E);
				direct_cell(p, t, ix, iy, nd, Es);
				add_bands(p, Es, 1.0, &db[3 * ic]);
				add_bands(p, E, -1.0, &db[3 * ic]);
				free(Es);
			}
			else {
				double *Es = (double *)xmalloc((size_t)nl * sizeof(double));
				direct_point(p, x, nz, E);
				direct_cell(p, t, ix, iy, crossed ? 8 : nchk, Es);
				add_bands(p, Es, 1.0, &db[3 * ic]);
				add_bands(p, E, -1.0, &db[3 * ic]);
				free(Es);
			}

			if (p->targetsub > 1) {
				double qd[3] = {0.0, 0.0, 0.0};
				add_bands(p, E, 1.0, qd);
				indirect_average(p, t, ix, iy, x, str, nstr, kext, E);
				if (crossed && (p->targetsub <= 4)) {
					/* 物体が横切るマスは間接光も途切れる (indirect_spread は横切らないマスだけを見る) */
					double *Em = (double *)xcalloc((size_t)nl, sizeof(double));
					int k;
					indirect_cell(p, t, ix, iy, nmore, str, nstr, kext, Em);
					add_bands(p, Em, 1.0, &db[3 * ic]);
					add_bands(p, E, -1.0, &db[3 * ic]);
					for (k = 0; k < 3; k++) db[(3 * ic) + k] += qd[k];
					free(Em);
				}
			}
			else {
				gather_indirect(p, x, nz, str, nstr, kext, E);
			}
			if (crossed && (p->targetsub <= 1)) {
				double *Ec = (double *)xcalloc((size_t)nl, sizeof(double));
				double *Em = (double *)xcalloc((size_t)nl, sizeof(double));
				gather_indirect(p, x, nz, str, nstr, kext, Ec);
				indirect_cell(p, t, ix, iy, 4, str, nstr, kext, Em);
				add_bands(p, Em, 1.0, &db[3 * ic]);
				add_bands(p, Ec, -1.0, &db[3 * ic]);
				free(Ec);
				free(Em);
			}
		}
		indirect_spread(p, t, str, nstr, kext, dind);
		for (ic = 0; ic < ncell; ic++) {
			dq[ic] = db[3 * ic];
			for (i = 1; i < 3; i++) dind[i] += db[(3 * ic) + i];      /* 赤と遠赤は合計だけを使う */
		}
		ecell = warn_cell_average(p, t, dq, dind[0], &warned);
		warn_cell_rfr(p, t, dind);
		if (p->targetsub > 1) {
			plog(p, "target \"%s\" : light averaged inside each cell (direct %d x %d points)\n",
				t->name, p->targetsub, p->targetsub);
		}
		epat = warn_patch_uniform(p, t, str, nstr, kext, &warned);
		if (!warned && (fabs(ecell + epat) > 0.01)) {
			/* どちらも 1% 以内でも、同じ向きなら合わせて 2% 近くずれる */
			char adv[80];
			const int ts = (2 * p->targetsub > 4) ? (2 * p->targetsub) : 4, ps = p->patchsub + 1;
			if ((ts > 64) || (ps > 8)) sprintf(adv, "montecarlo");
			else sprintf(adv, "targetsub = %d and patchsub = %d, or montecarlo", ts, ps);
			plog(p, "* WARNING : target \"%s\" : light varying inside the cells (%+.1f %%) and inside the wall patches "
				"(%+.1f %%) adds up in the average PPFD (use %s)\n",
				t->name, 100.0 * ecell, 100.0 * epat, adv);
			fprintf(stderr, "*** warning : target \"%s\" : the average PPFD is off by about %.1f %% because cells and wall "
				"patches are coarse (try %s)\n", t->name, fabs(100.0 * (ecell + epat)), adv);
			warned = 1;
		}
		warn_cell_extremes(p, t, dq, dind[0], warned);
		free(dq);
		free(db);
	}

	warn_leaf_off(p, str, nstr, kext);
	if (warn_leaf_uniform(p, str, nstr, kext, 0) && (p->canopy.divmany > 0)) {
		plog(p, "  the canopy was NOT split automatically : leafdiv = %d %d makes too many pieces (%d), which takes long\n",
			AUTODIV, AUTODIV, p->canopy.divmany);
	}
	warn_leaf_shape(p);

	free(str);
	free(kext);
}

/* 放射束・光量子束の総量と収支 */
/*
鏡像を specbounce 段で打ち切って消えた光。N 段目の経路で鏡面のパッチ i に届いた光の
うち正反射する ρs の分は N+1 段目の鏡像が運ぶはずだったもので、その経路は作っていない :
    Σ_i A_i ρs_i E_i(N 段目の経路だけ)
群落の無い閉キャビティでは収支のずれ (closure error) に等しい。散乱なしの群落の吸収は
残差で出すので、引いておかないと消えた光まで群落が吸収したことになる。
Ecut [nlam] に波長ごとの放射束 [W] を返す。
*/
static void spec_cut_flux(const ppfd_t *p, double *Ecut)
{
	const int nl = p->nlam, n = p->npatch;
	strans_t *tr;
	ppfd_t   *q;                    /* 最後の段の鏡像だけを光源に持つ写し */
	double   *part;                 /* パッチごとに溜めて固定順に足す (スレッド数不変) */
	int       ie, i, il;

	for (il = 0; il < nl; il++) Ecut[il] = 0.0;
	/* 群落の吸収を残差で出すときだけ要る (ほかは収支のずれで分かる)。鏡像の形態係数 ffs も群落があるときだけ持つ */
	if (!has_mirror(p) || !p->canopy.on || p->canopy.scatter) return;
	tr = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	spec_transforms(p, tr, MAXSPECT);
	q = (ppfd_t *)xmalloc(sizeof(ppfd_t));
	*q = *p;
	q->emit = (emitter_t *)xmalloc((size_t)p->nemit * sizeof(emitter_t));
	q->nemit = 0;
	for (ie = 0; ie < p->nemit; ie++) {
		const emitter_t *e = &p->emit[ie];
		if (abs(e->img[0]) + abs(e->img[1]) + abs(e->img[2]) == p->specbounce) q->emit[q->nemit++] = *e;
	}
	part = (double *)xcalloc((size_t)n * nl, sizeof(double));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < n; i++) {
		const patch_t *pi = &p->patch[i];
		const double w = pi->area * p->mat[pi->imat].rhos;
		double *a = &part[(size_t)i * nl], *E;
		int m, t, j;
		if ((w <= 0.0) || p->pcov[i]) continue;
		E = (double *)xcalloc((size_t)nl, sizeof(double));
		direct_average(q, pi, E);
		for (m = 0; m < nl; m++) a[m] += w * E[m];
		free(E);
		/* t = -1 は折り返さない経路 (specbounce = 0 のときの最後の段) */
		for (t = -1; t < p->nst; t++) {
			const double *f = (t < 0) ? p->ff : p->ffs;
			const float  *s = (t < 0) ? p->plen : p->plens;
			if (((t < 0) ? 0 : tr[t].nmir) != p->specbounce) continue;
			for (j = 0; j < n; j++) {
				const size_t c = ((size_t)((t < 0) ? 0 : t) * n * n) + ((size_t)i * n) + j;
				if (f[c] <= 0.0) continue;
				for (m = 0; m < nl; m++) {
					a[m] += w * f[c] * plen_trans(&s[c * PLEN_N], canopy_kext(p, m)) * p->B[((size_t)j * nl) + m];
				}
			}
		}
	}
	for (i = 0; i < n; i++) {
		for (il = 0; il < nl; il++) Ecut[il] += part[((size_t)i * nl) + il];
	}
	free(part);
	free(q->emit);
	free(q);
	free(tr);
}

static void energy_balance(ppfd_t *p)
{
	const int nl = p->nlam;
	double *E = (double *)xcalloc((size_t)nl, sizeof(double));
	int     ie, ip, il;

	p->flux_total = 0.0;
	p->watt_total = 0.0;
	p->ppf_total = 0.0;
	p->ppf_watt = p->lm_watt = 0.0;
	p->nwatt = 0;
	/* 鏡像は実在の光源ではないので総量には数えない */
	for (ie = 0; ie < p->nemit - p->nimage; ie++) {
		const emitter_t *e = &p->emit[ie];
		p->flux_total += e->flux;
		p->watt_total += e->watt;
		for (il = 0; il < nl; il++) E[il] = e->flux * p->spec[e->ispec].w[il];
		p->ppf_total += calc_ppfd(p, E);
		if (e->watt > 0.0) {
			/* 効率の分子は、消費電力を書いた光源の分だけ */
			p->ppf_watt += calc_ppfd(p, E);
			p->lm_watt += calc_lux(p, E);
			p->nwatt++;
		}
	}

	p->absorb_wall = 0.0;
	p->ppf_wall = 0.0;
	for (ip = 0; ip < p->npatch; ip++) {
		const pmat_t *m = &p->mat[p->patch[ip].imat];
		const double *Ei = &p->Einc[(size_t)ip * nl];
		double w = 0.0;
		for (il = 0; il < nl; il++) {
			/* 鏡面成分は鏡像が運ぶので、壁が吸収するのは 1 - rho_d - rho_s */
			double a = 1.0 - m->rho[il] - m->rhos;
			if (a < 0.0) a = 0.0;
			E[il] = Ei[il] * a;
			w += E[il];
		}
		p->absorb_wall += p->patch[ip].area * w;
		p->ppf_wall += p->patch[ip].area * calc_ppfd(p, E);
	}

	spec_cut_flux(p, E);
	p->spec_cut = 0.0;
	for (il = 0; il < nl; il++) p->spec_cut += E[il];
	p->ppf_cut = calc_ppfd(p, E);

	if (p->canopy.on && p->canopy.scatter) {
		/* 残差ではなく実計算 : 群落が吸収した分を層ごとに足し上げてある */
		double a = 0.0;
		for (il = 0; il < nl; il++) {
			E[il] = p->cabs[il];
			a += p->cabs[il];
		}
		p->absorb_canopy = a;
		p->canopy_abs = calc_ppfd(p, E);
	}
	else {
		/* 残差。鏡面の打ち切りで消えた光は群落が吸収したものではない */
		p->absorb_canopy = p->flux_total - p->absorb_wall - p->spec_cut;
		p->canopy_abs = p->ppf_total - p->ppf_wall - p->ppf_cut;
	}

	free(E);
}

/* モンテカルロのときの光源の総量 (energy_balance の前半と同じ) */
static void source_totals(ppfd_t *p)
{
	const int nl = p->nlam;
	double *E = (double *)xcalloc((size_t)nl, sizeof(double));
	int     ie, il;

	p->flux_total = 0.0;
	p->watt_total = 0.0;
	p->ppf_total = 0.0;
	p->ppf_watt = p->lm_watt = 0.0;
	p->nwatt = 0;
	for (ie = 0; ie < p->nemit; ie++) {
		const emitter_t *e = &p->emit[ie];
		p->flux_total += e->flux;
		p->watt_total += e->watt;
		for (il = 0; il < nl; il++) E[il] = e->flux * p->spec[e->ispec].w[il];
		p->ppf_total += calc_ppfd(p, E);
		if (e->watt > 0.0) {
			/* 効率の分子は、消費電力を書いた光源の分だけ */
			p->ppf_watt += calc_ppfd(p, E);
			p->lm_watt += calc_lux(p, E);
			p->nwatt++;
		}
	}
	free(E);
}

/* 出す光が消費電力より多い灯具 (単位の誤り、放射束と電力の取り違え) */
static void warn_watt(ppfd_t *p)
{
	int ie, n = 0, worst = -1;
	double r, rw = 1.0;

	for (ie = 0; ie < p->nemit - p->nimage; ie++) {
		const emitter_t *e = &p->emit[ie];
		if (e->watt <= 0.0) continue;
		r = e->flux / e->watt;
		if (r <= 1.0 + 1e-9) continue;
		n++;
		if (r > rw) { rw = r; worst = ie; }
	}
	if (n == 0) return;
	plog(p, "* WARNING : %d lamp(s) emit more than their electrical input (%.4g W of light from %.4g W); photon efficacy is "
		"not real (input is per lamp, also in an array)\n", n, p->emit[worst].flux, p->emit[worst].watt);
	if (!p->canopy.redo) fprintf(stderr, "*** warning : %d lamp(s) emit more light than their electrical input (%.4g W from %.4g W); check "
		"input <W> (per lamp, also in an array)\n", n, p->emit[worst].flux, p->emit[worst].watt);
}

/*
測定面の値はマスの中心の値。光源がマス 1 個より近いと、真下の 1/d² の山が
マスの間に落ちたり中心に乗ったりして、平均・最大・均斉度が当てにならない
(距離がマスの 0.2 倍で平均 -38%)。各点の値は正しいので、値は変えずに警告する。
*/
/* 光源の点 sp が、面の (u, v) のまわり (高さ d) のどこかを照らすか。裏向き・棚板の陰の器具を除く */
static int lamp_reaches(const ppfd_t *p, const emitter_t *e, vec3_t sp, vec3_t org, vec3_t eu, vec3_t ev,
                        double u, double v, double d)
{
	const double lu = d / v_norm(eu), lv = d / v_norm(ev);
	int k;

	for (k = 0; k < 10; k++) {
		double a = fmin(fmax(u + (((k % 3) - 1.013) * lu), 0.0013), 0.9987);
		double b = fmin(fmax(v + (((k / 3) - 0.987) * lv), 0.0013), 0.9987);
		vec3_t x;
		if (k == 9) {
			/* 配光の軸が面に当たる点 (傾けた細い配光は 9 点の間を抜ける) */
			const vec3_t n = v_cross(eu, ev);
			const double q = v_dot(n, e->dir), s = (q != 0.0) ? (v_dot(n, v_sub(org, sp)) / q) : -1.0;
			vec3_t h;
			if (s <= 0.0) continue;
			h = v_sub(v_add(sp, v_scale(e->dir, s)), org);
			a = fmin(fmax(v_dot(h, eu) / v_dot(eu, eu), 0.0013), 0.9987);
			b = fmin(fmax(v_dot(h, ev) / v_dot(ev, ev), 0.0013), 0.9987);
		}
		x = v_add(org, v_add(v_scale(eu, a), v_scale(ev, b)));
		if (emit_intensity(p, e, v_unit(v_sub(x, sp))) < 1e-3) continue;   /* 等方の 1% 未満 */
		if (!occ_blocked_img(p, x, sp, e->img)) return 1;
	}
	return 0;
}

static void warn_close_lamps(ppfd_t *p)
{
	int it, ie, iu, iv;

	for (it = 0; it < p->ntarget; it++) {
		const target_t *t = &p->target[it];
		const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
		const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
		const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
		/* targetsub > 1 なら直接光を見る点の間隔はマスより細かい */
		const double hu = v_norm(eu) / ((double)t->nx * p->targetsub), hv = v_norm(ev) / ((double)t->ny * p->targetsub);
		const double h = (hu > hv) ? hu : hv;
		const vec3_t a = v_cross(ev, t->n), b = v_cross(t->n, eu);
		double dmin = 1e300;

		for (ie = 0; ie < p->nemit; ie++) {
			const emitter_t *e = &p->emit[ie];
			for (iv = 0; iv < e->nv; iv++) {
				for (iu = 0; iu < e->nu; iu++) {
					const double du = (((iu + 0.5) / e->nu) - 0.5) * e->wsize;
					const double dv = (((iv + 0.5) / e->nv) - 0.5) * e->hsize;
					const vec3_t sp = v_add(e->pos, v_add(v_scale(e->ax, du), v_scale(e->ay, dv)));
					const vec3_t w = v_sub(sp, org);
					const double d = v_dot(t->n, w);        /* 受光側への距離 */
					const double u = v_dot(w, a) / v_dot(eu, a), v = v_dot(w, b) / v_dot(ev, b);
					if ((d <= 0.0) || (d >= dmin)) continue;
					if ((u * v_norm(eu) < -d) || ((u - 1.0) * v_norm(eu) > d)
					 || (v * v_norm(ev) < -d) || ((v - 1.0) * v_norm(ev) > d)) continue;   /* 面の外 */
					if ((d >= h) || !lamp_reaches(p, e, sp, org, eu, ev, u, v, d)) continue;
					dmin = d;
				}
			}
		}
		if (dmin < h) {
			const int nx = (int)ceil(1.5 * v_norm(eu) / dmin), ny = (int)ceil(1.5 * v_norm(ev) / dmin);
			plog(p, "* WARNING : target \"%s\" : a lamp is %.3g m from the plane but the cells are %.3g m wide; "
				"average / max / uniformity are not resolved (use about %d x %d cells)\n",
				t->name, dmin, h, (nx > t->nx) ? nx : t->nx, (ny > t->ny) ? ny : t->ny);
			if (!p->canopy.redo) fprintf(stderr, "*** warning : target \"%s\" : cells are wider than the distance to the nearest lamp; "
				"average / max / uniformity are not resolved\n", t->name);
		}
	}
}


/*
面光源は nu x nv 個の点光源で近似する (既定 4 x 4)。その間隔が測定面までの距離に
近いと、点ごとの山が測定面に残る (1.2 m の棒を 15 cm 上に置くと最大 +36%、平均 +3%)。間隔が距離と同じなら、ずれは最大で 2%、平均で 1% ほど。
光子追跡も同じ点から出すので、比べても見つからない。値は変えずに必要な分割数を知らせる。
*/
static void warn_coarse_lamps(ppfd_t *p)
{
	int it, ie, iu, iv;

	for (it = 0; it < p->ntarget; it++) {
		const target_t *t = &p->target[it];
		const vec3_t org = t->sensor ? t->org : v_make(t->x0, t->y0, t->z);
		const vec3_t eu = t->sensor ? t->eu : v_make(t->x1 - t->x0, 0.0, 0.0);
		const vec3_t ev = t->sensor ? t->ev : v_make(0.0, t->y1 - t->y0, 0.0);
		const vec3_t a = v_cross(ev, t->n), b = v_cross(t->n, eu);
		double worst = 1.0, wd = 0.0, ws = 0.0;
		int    nu = 0, nv = 0;

		for (ie = 0; ie < p->nemit - p->nimage; ie++) {
			const emitter_t *e = &p->emit[ie];
			const double su = e->wsize / e->nu, sv = e->hsize / e->nv;
			const double sp = (su > sv) ? su : sv;
			if ((sp <= 0.0) || (e->flux <= 0.0)) continue;
			for (iv = 0; iv < e->nv; iv++) {
				for (iu = 0; iu < e->nu; iu++) {
					const vec3_t x = v_add(e->pos, v_add(v_scale(e->ax, (((iu + 0.5) / e->nu) - 0.5) * e->wsize),
					                                     v_scale(e->ay, (((iv + 0.5) / e->nv) - 0.5) * e->hsize)));
					const vec3_t w = v_sub(x, org);
					const double d = v_dot(t->n, w);
					const double u = v_dot(w, a) / v_dot(eu, a), v = v_dot(w, b) / v_dot(ev, b);
					if ((d <= 0.0) || (sp <= worst * d)) continue;
					if ((u * v_norm(eu) < -d) || ((u - 1.0) * v_norm(eu) > d)
					 || (v * v_norm(ev) < -d) || ((v - 1.0) * v_norm(ev) > d)) continue;   /* 面の外 */
					if (!lamp_reaches(p, e, x, org, eu, ev, u, v, d)) continue;
					worst = sp / d;
					wd = d;
					ws = sp;
					nu = (int)ceil(e->wsize / (0.5 * d));
					nv = (int)ceil(e->hsize / (0.5 * d));
					if (nu < e->nu) nu = e->nu;
					if (nv < e->nv) nv = e->nv;
				}
			}
		}
		if (nu > 0) {
			plog(p, "* WARNING : target \"%s\" : an area lamp %.3g m from the plane is modelled as points %.3g m apart; "
				"max / uniformity / average are not resolved (use size <w> <h> %d %d)\n", t->name, wd, ws, nu, nv);
			if (!p->canopy.redo) fprintf(stderr, "*** warning : target \"%s\" : an area lamp is split too coarsely for its distance to the plane "
				"(try size <w> <h> %d %d)\n", t->name, nu, nv);
		}
	}
}

/*
q の灯具 (鏡像も含む) だけを点けたときに、測定面へ届く光 [ntarget*nlam] (5 x 5 点の和)。
直接光と、パッチの中心の直接光をくり返し反射させた分。警告の見積もり用で、葉の散乱と
パッチの中の明暗は入れない。光子追跡のときはパッチが無いので直接光だけ。
*/
void lamp_light(const ppfd_t *p, const ppfd_t *q, double *T)
{
	const int nl = p->nlam;
	double *kext = (double *)xcalloc((size_t)nl, sizeof(double));
	double *e = (double *)xcalloc((size_t)p->npatch * nl + 1, sizeof(double));
	strans_t *str = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	const int nstr = (p->npatch > 0) ? spec_transforms(p, str, MAXSPECT) : 0;
	int i, it, k;

	for (i = 0; p->canopy.on && (i < nl); i++) kext[i] = canopy_kext(p, i);
	if (p->npatch > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (i = 0; i < p->npatch; i++) {
			if (!p->pcov[i]) direct_point(q, p->patch[i].c, p->patch[i].n, &e[(size_t)i * nl]);
		}
		radiosity_spread(p, e);
	}
	for (it = 0; it < p->ntarget; it++) {
		const target_t *t = &p->target[it];
		for (k = 0; k < 25; k++) {
			const double a = ((k % 5) + 0.4871) / 5, b = ((k / 5) + 0.5113) / 5;
			const vec3_t x = v_add(t->org, v_add(v_scale(t->eu, a), v_scale(t->ev, b)));
			direct_point(q, x, t->n, &T[(size_t)it * nl]);
			if (p->npatch > 0) gather_mean(p, e, x, t->n, str, nstr, kext, &T[(size_t)it * nl]);
		}
	}
	free(kext);
	free(e);
	free(str);
}

/* 側面の近くの明るさの比を、壁から反射して届く光も入れて求め直す */
static int edge_again(ppfd_t *p)
{
	const int nl = p->nlam;
	double *kext, *e;
	strans_t *str;
	walllight_t r;
	int i, il, any = 0;

	if (!p->canopy.on || !p->canopy.scatter) return 0;
	for (i = 0; i < p->nslab; i++) {
		if (p->slab[i].gside > 0.0) any = 1;
	}
	if (!any) return 0;
	kext = (double *)xcalloc((size_t)nl, sizeof(double));
	e = (double *)xcalloc((size_t)p->npatch * nl, sizeof(double));
	str = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	for (i = 0; i < nl; i++) kext[i] = canopy_kext(p, i);
	for (i = 0; i < p->npatch; i++) {
		const double *rho = p->mat[p->patch[i].imat].rho;
		for (il = 0; il < nl; il++) {
			if (rho[il] > 0.0) e[((size_t)i * nl) + il] = p->B[((size_t)i * nl) + il] / rho[il];
		}
	}
	r.e = e;
	r.str = str;
	r.nstr = spec_transforms(p, str, MAXSPECT);
	r.kext = kext;
	canopy_edge(p, &r);
	free(kext);
	free(e);
	free(str);
	free(p->B);
	free(p->Einc);
	p->cscat_out = 0.0;
	return 1;
}

/*
leafdiv を書いていない群落で、光のむらが大きく、それが測定面に効くか。1 本のカラムは横に
一様とみなすので、暗い側も平均の明るさで光る (面を 4 分割して比べると最大で PPFD 28%、
R:FR 52% ずれる)。割れば光子追跡と 5% 以内になるので、4 x 4 に割って解き直す。
*/
static int leaf_uneven(ppfd_t *p)
{
	double *kext;
	strans_t *str;
	int i, r;

	if (!p->canopy.on || !p->canopy.scatter || p->canopy.divkey || p->canopy.redo || (p->canopy.divmany > 0)) return 0;
	kext = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	str = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	for (i = 0; i < p->nlam; i++) kext[i] = canopy_kext(p, i);
	r = warn_leaf_uniform(p, str, spec_transforms(p, str, MAXSPECT), kext, 1);
	free(kext);
	free(str);
	return r;
}

/* 1 回分の計算。群落のむらが大きくて割って解き直すべきなら、測定面へ集める前に 1 を返す */
static int solve_pass(ppfd_t *p)
{
	double t0;

	warn_watt(p);

	if (p->mc_n > 0) {
		/* 光子追跡 : 形態係数・鏡像・ラジオシティは使わない (montecarlo.c) */
		t0 = cputime();
		setup_target(p);
		warn_coarse_lamps(p);
		plog(p, "monte carlo : %d photons, seed %llu (cell values are cell averages)\n",
			p->mc_n, p->mc_seed);
		mc_solve(p);
		plog(p, "monte carlo done  (%.2f s)\n", cputime() - t0);
		source_totals(p);
		return 0;
	}

	t0 = cputime();
	spec_fit_order(p);
	setup_patch(p);
	setup_target(p);
	warn_close_lamps(p);
	warn_coarse_lamps(p);
	{
		int f, i, nwall = 0, uniform = 1;
		for (i = 0; i < p->npatch; i++) {
			if (p->patch[i].iface < 6) nwall++;
		}
		for (f = 0; f < 6; f++) {
			if ((p->wdivu[f] != p->ndivu) || (p->wdivv[f] != p->ndivv)) uniform = 0;
		}
		if (p->nsnap_ins > 0) uniform = 0;
		if (uniform) {
			plog(p, "patches = %d (chamber %d x %d x %d, occluders/panels %d), spectral bins = %d\n",
				p->npatch, 6, p->ndivu, p->ndivv, p->npatch - nwall, p->nlam);
		}
		else {
			plog(p, "patches = %d (chamber %d, per-face div, occluders/panels %d), spectral bins = %d\n",
				p->npatch, nwall, p->npatch - nwall, p->nlam);
		}
		if ((p->nsnap_moved + p->nsnap_ins) > 0) {
			/* 格子を変えたことは黙らない (接触する遮蔽物の外形と群落の高さの線へ寄せた) */
			plog(p, "patch grid aligned to contact lines%s : %d lines moved, %d inserted\n",
				p->canopy.on ? " / canopy heights" : "", p->nsnap_moved, p->nsnap_ins);
		}
		if (p->nsnap_skip) {
			plog(p, "  warning : the patch grid is not refined next to narrow gaps and canopies (%s); "
				"light near them may be off (reduce patchdiv%s, or use montecarlo)\n",
				(p->nsnap_skip == 2) ? "too many mirror images x patches" : "too many patches",
				(p->nsnap_skip == 2) ? " or specbounce" : "");
		}
		if (p->nsnap_diag > 0) {
			/* 斜めの接触線はそろえられない : パッチがまたぐので、そこを通して光が漏れうる */
			plog(p, "  warning : %d panel contact lines are not parallel to the patch grid "
				"(patches straddle them; refine div to reduce the leak)\n", p->nsnap_diag);
		}
		if (p->npcov > 0) {
			plog(p, "patches in contact with a facing surface (no light, excluded) = %d\n", p->npcov);
		}
	}

	setup_images(p);
	/* 直接光だけでむらが大きいと分かれば、形態係数などの重い計算をする前に割る */
	if (leaf_uneven(p)) return 1;
	setup_ff(p);
	plog(p, "form factor : row sum error = %.3e, reciprocity error = %.3e  (%.2f s)\n",
		p->ff_rowsum_err, p->ff_recip_err, cputime() - t0);
	if (p->canopy.on && p->canopy.scatter) {
		canopy_setup(p);
		if (p->canopy.redo) {
			plog(p, "canopy scatter : leafdiv = %d %d chosen automatically because the canopy is lit unevenly "
				"(write leafdiv = 1 1 to keep one column)\n", p->canopy.ndivx, p->canopy.ndivy);
		}
		if (p->traymany) {
			plog(p, "canopy scatter : the canopy was NOT split at the edges of the nearby shelves and trays (too many pieces)\n");
		}
		if ((p->nslab == 1) && p->cfree) {
			plog(p, "canopy scatter : %d layers, buried patches = %d of %d\n", p->canopy.nlayer, p->cnburied, p->npatch);
		}
		else if (p->nslab == 1) {
			plog(p, "canopy scatter : %d layers, plane closure up/down = %.4f / %.4f, "
				"buried patches = %d of %d\n",
				p->canopy.nlayer, p->cnorm_up[0], p->cnorm_dn[0], p->cnburied, p->npatch);
		}
		else {
			int js;
			plog(p, "canopy scatter : %d slabs x %d layers, buried patches = %d of %d\n",
				p->nslab, p->canopy.nlayer, p->cnburied, p->npatch);
			if (p->ncut > 0) {
				if (p->npiece - p->ntray > p->ncut) {
					plog(p, "  %d canopy slabs were split into %d pieces at the shelves, boxes and partitions passing "
						"through them (leaves inside a box are left out)\n", p->ncut, p->npiece - p->ntray);
				}
				if (p->ntray > 0) {
					plog(p, "  the canopy was split into %d pieces at the edges of the shelves and trays close above or below it\n",
						p->npiece);
				}
			}
			if (p->cfree) {
				plog(p, "  light leaving the top and bottom faces is traced through the other beds (no full shelves, "
					"or a specular floor / ceiling)\n");
			}
			for (js = 0; (js < p->nslab) && !p->cfree; js++) {
				plog(p, "  slab %d (z = %g..%g) : plane closure up/down = %.4f / %.4f\n",
					js, p->slab[js].zbot, p->slab[js].ztop, p->cnorm_up[js], p->cnorm_dn[js]);
			}
		}
	}
	if (p->nsf > 0) {
		double a = 0.0, lo = 0.0, hi = 0.0;
		int k;
		for (k = 0; k < p->nsf; k++) {
			const double c = (p->csf[k].norm > 0.0) ? (1.0 / p->csf[k].norm) : 1.0;
			if ((k == 0) || (c < lo)) lo = c;
			if ((k == 0) || (c > hi)) hi = c;
			a += p->csf[k].open;
		}
		plog(p, "canopy scatter : open bed %s = %.4g m2 in %d cells, closure = %.4f .. %.4f\n",
			p->cfree ? "faces" : "sides", a, p->nsf, lo, hi);
	}
	if (occ_any(p)) {
		/* 遮蔽が部分的な対だけは標本化 (= 厳密でない) なので数を出す */
		plog(p, "occluders   : %d, panels %d, partially shadowed patch pairs = %d, "
			"enclosed patches = %d\n",
			p->nocc, p->npanel, p->ff_npartial, p->ff_nblind);
	}

	if (p->canopy.on && p->canopy.scatter) canopy_edge(p, NULL);
	if (p->nimage > 0) {
		plog(p, "specular : %d mirror images (%d bounces), truncated flux = %.3e W\n",
			p->nimage, p->specbounce, p->spec_lost);
	}

	t0 = cputime();
	direct_patch(p);
	plog(p, "direct irradiance done  (%.2f s)\n", cputime() - t0);

	t0 = cputime();
	solve_radiosity(p);
	if (edge_again(p)) solve_radiosity(p);
	if (leaf_uneven(p)) return 1;
	plog(p, "radiosity : %d iterations, residual = %.3e  (%.2f s)\n",
		p->niter, p->resid, cputime() - t0);
	if (p->nonconv > 0) {
		/* 収束していない解を黙って出さない (反射率の高いキャビティで数 % 〜 数十 % 低く出る) */
		plog(p, "  * WARNING : radiosity did not converge in %d iterations for %d wavelength bins "
			"(estimated remaining error %.2e); results are too low. Raise the limit : solver = <maxiter> <tol>\n",
			p->maxiter, p->nonconv, p->resid);
		fprintf(stderr, "*** warning : radiosity did not converge (%d bins, remaining error %.2e); "
			"raise solver = <maxiter>\n", p->nonconv, p->resid);
	}

	t0 = cputime();
	gather_target(p);
	plog(p, "target planes done  (%.2f s)\n", cputime() - t0);

	energy_balance(p);
	return 0;
}

/* 計算で確保した配列を捨てて、入力を読んだ直後の状態 (q) へ戻す */
static void rewind_solve(ppfd_t *p, const ppfd_t *q)
{
	emitter_t *emit = p->emit;      /* 鏡像は後ろに足してあるだけなので、数を戻せば元の並び */
	void *a[] = {p->patch, p->pcov, p->ff, p->plen, p->ffs, p->plens, p->Ed, p->esub, p->emean, p->B, p->Einc,
	             p->cdep, p->cdepw, p->cffup, p->cffdn, p->cfdn, p->cfup, p->cbtop, p->cbbot, p->csfr, p->cside,
	             p->csf, p->csfp, p->csfd, p->csfm, p->csfo, p->cxs, p->cxq, p->cabs, p->cnorm_up, p->cnorm_dn,
	             p->cgedge, p->cqtop, p->cqbot, p->crtop, p->crbot, p->cxup, p->cxdn, p->cnup, p->cndn};
	int i;

	for (i = 0; i < (int)(sizeof(a) / sizeof(a[0])); i++) free(a[i]);
	for (i = 0; i < p->ntarget; i++) {
		free(p->target[i].E);
		p->target[i].E = NULL;
	}
	*p = *q;
	p->emit = emit;
}

void solve(ppfd_t *p)
{
	ppfd_t q;
	const int    n0 = p->nslab;
	const size_t ns = (size_t)((n0 > 0) ? n0 : 1) * sizeof(cslab_t);
	cslab_t *slab = (cslab_t *)xmalloc(ns);          /* 割る前の群落 */

	if (n0 > 0) memcpy(slab, p->slab, ns);
	if (p->canopy.on && p->canopy.scatter && (p->mc_n <= 0) && !p->canopy.divkey) {
		/* 自動で割れるかを先に試す。片が多いと時間がかかりすぎるので割らない (警告は出る) */
		int bad;
		q = *p;
		p->canopy.ndivx = p->canopy.ndivy = AUTODIV;
		bad = leaf_divide(p, 1);
		q.canopy.divmany = (bad || (p->nslab > MAXAUTODIV)) ? p->nslab : 0;
		free(p->slab);
		*p = q;
		p->slab = (cslab_t *)xmalloc(ns);
		memcpy(p->slab, slab, ns);
	}
	q = *p;
	if (solve_pass(p)) {
		plog(p, "canopy scatter : uneven light, solving again with leafdiv = %d %d\n\n", AUTODIV, AUTODIV);
		rewind_solve(p, &q);
		p->fplog = freopen(FN_LOG, "w", p->fplog);      /* 割る前の計算のログは残さない */
		if (p->fplog == NULL) {
			fprintf(stderr, "*** cannot open : %s\n", FN_LOG);
			exit(1);
		}
		memcpy(p->slab, slab, ns);
		p->canopy.ndivx = p->canopy.ndivy = AUTODIV;
		p->canopy.redo = 1;
		if (leaf_divide(p, 0)) exit(1);                 /* 上で試してあるので起きない */
		solve_pass(p);
	}
	free(slab);
}
