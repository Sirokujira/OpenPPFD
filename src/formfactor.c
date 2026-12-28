/*
formfactor.c

微小面 -> 多角形の形態係数 (閉形式) と、それを受光面上で数値積分した
パッチ間形態係数。

■ 微小面 dA (位置 p、単位法線 n) から平面多角形 P への形態係数
    F = (1/2π) | Σ_i (n · û_i) θ_i |
        û_i = (R_i × R_{i+1}) / |R_i × R_{i+1}|
        θ_i = ∠(R_i, R_{i+1})           R_i = P_i - p
これは多角形が dA の上半空間に完全に含まれるときの厳密解なので、
先に多角形を平面 {x : n·(x-p) ≥ 0} で Sutherland-Hodgman クリップする。

■ パッチ間
    F_ij = (1/A_i) ∫_{A_i} F_{dA→P_j} dA
を受光パッチ上の Gauss-Legendre 求積で評価する (放射側は閉形式なので
誤差は受光側の求積のみ)。近接パッチは被積分関数の変化が急なので
複合求積の分割数を上げる。

同一平面のパッチどうしは互いに見えないので明示的に 0 とする。

■ 遮蔽
遮蔽物 (occluder キー) が無ければキャビティは凸なので遮蔽判定は要らず、
F_ij は上の求積の精度で厳密になる。遮蔽物があるときは可視率

    V_ij = (影を除いた形態係数) / (影を無視した形態係数)

を掛ける。両パッチの外接箱がどの遮蔽物とも重ならなければ厳密に 1、
重なれば受光側の求積点ごとに、相手の多角形から影を切り取った残りの
形態係数を閉形式で求める (下の「影の切り取り」)。
棚板がキャビティを仕切るような配置ではすべての対が 0 か 1 になり、遮蔽が
あっても F は厳密なままになる。0 と 1 の間になった対の数はログに出す
(受光側の求積点が影の境界をまたぐ = 求積の誤差が残る箇所がどれだけあったか)。

■ 群落
群落があるときは対ごとの経路長の分布を 2 点 Gauss 則に縮めて持つ
(canopy_plen の説明を参照)。
*/

#include "ppfd.h"

/* Gauss-Legendre 3 点 (区間 [0,1] へ写像済み、重みの総和 = 1) */
static const double gx3[3] = {
	0.5 * (1.0 - 0.7745966692414834), 0.5, 0.5 * (1.0 + 0.7745966692414834)
};
static const double gw3[3] = {
	0.5 * 0.5555555555555556, 0.5 * 0.8888888888888888, 0.5 * 0.5555555555555556
};

/* 平面 {x : n·(x-p) >= 0} でのクリップ。戻り値 = 出力頂点数 */
static int clip_halfspace(const vec3_t *in, int nin, vec3_t p, vec3_t n, vec3_t *out, int maxout)
{
	int    i, nout = 0;
	double dprev;
	vec3_t vprev;

	if (nin < 3) return 0;

	vprev = in[nin - 1];
	dprev = v_dot(n, v_sub(vprev, p));

	for (i = 0; i < nin; i++) {
		const vec3_t vcur = in[i];
		const double dcur = v_dot(n, v_sub(vcur, p));

		if (dcur >= 0.0) {
			if (dprev < 0.0) {
				const double t = dprev / (dprev - dcur);
				if (nout < maxout) out[nout++] = v_add(vprev, v_scale(v_sub(vcur, vprev), t));
			}
			if (nout < maxout) out[nout++] = vcur;
		}
		else if (dprev >= 0.0) {
			const double t = dprev / (dprev - dcur);
			if (nout < maxout) out[nout++] = v_add(vprev, v_scale(v_sub(vcur, vprev), t));
		}
		vprev = vcur;
		dprev = dcur;
	}
	return nout;
}

/*
受光点を原点とした多角形 r (法線 n の表側へクリップ済み) の形態係数 (輪郭の閉形式)。
*/
static double ff_poly_rel(vec3_t n, const vec3_t *r, int m)
{
	int    i;
	double sum = 0.0;
	double dmax = 0.0, rmax = 0.0;

	/*
	クリップ後の多角形が受光点の接平面上に退化していないか。
	多角形が平面 n·(x-p) = 0 に完全に乗っているとき立体角は 0 だが、
	クリップは平面上の頂点 (d = 0) を残すので、線分に潰れた多角形が
	そのまま下の総和に流れ込む。頂点がほぼ同一直線上に並ぶと
	外積の丸め誤差がそのまま角度になるので、値は 0 ではなく数値ごみに
	なる (FMA を使うと顕在化し、棚板に接する壁パッチとの間に 1e-9
	程度の形態係数が生えて、仕切ったはずの部屋に光が漏れた)。
	*/
	for (i = 0; i < m; i++) {
		const double d = v_dot(n, r[i]);
		const double a = v_norm(r[i]);
		if (d > dmax) dmax = d;
		if (a > rmax) rmax = a;
	}
	if (dmax <= (1e-12 * rmax)) return 0.0;

	for (i = 0; i < m; i++) {
		const vec3_t r0 = r[i];
		const vec3_t r1 = r[(i + 1) % m];
		const vec3_t cr = v_cross(r0, r1);
		const double lc = v_norm(cr);
		double a0, a1, ct;

		if (lc < 1e-300) continue;
		a0 = v_norm(r0);
		a1 = v_norm(r1);
		if ((a0 < 1e-300) || (a1 < 1e-300)) continue;
		ct = v_dot(r0, r1) / (a0 * a1);
		if (ct > 1.0) ct = 1.0;
		if (ct < -1.0) ct = -1.0;
		sum += v_dot(n, v_scale(cr, 1.0 / lc)) * acos(ct);
	}

	sum = fabs(sum) / (2.0 * PI);
	return (sum > 0.0) ? sum : 0.0;
}

double ff_point_poly(vec3_t p, vec3_t n, const vec3_t *poly, int nv)
{
	vec3_t buf[12];
	int    m, i;

	m = clip_halfspace(poly, nv, p, n, buf, 12);
	if (m < 3) return 0.0;
	for (i = 0; i < m; i++) buf[i] = v_sub(buf[i], p);
	return ff_poly_rel(n, buf, m);
}

/*
矩形パッチ上の複合 Gauss 求積点を作る (msub × msub の小矩形 × 3 点 Gauss)。
xs / ws は最大 (msub*3)^2 要素。重みの総和は 1 (面積平均)。
*/
static int rect_quad(const patch_t *q, int msub, vec3_t *xs, double *ws)
{
	const vec3_t eu = v_sub(q->p[1], q->p[0]);
	const vec3_t ev = v_sub(q->p[3], q->p[0]);
	const double h = 1.0 / msub;
	int    su, sv, gu, gv, k = 0;

	for (sv = 0; sv < msub; sv++) {
		for (su = 0; su < msub; su++) {
			for (gv = 0; gv < 3; gv++) {
				for (gu = 0; gu < 3; gu++) {
					const double u = (su + gx3[gu]) * h;
					const double v = (sv + gx3[gv]) * h;
					xs[k] = v_add(q->p[0], v_add(v_scale(eu, u), v_scale(ev, v)));
					ws[k] = gw3[gu] * gw3[gv] * h * h;
					k++;
				}
			}
		}
	}
	return k;
}

/*
パッチ q から平面多角形 poly への形態係数 (受光側を複合 Gauss 求積)。
群落の上下面のような「パッチでない多角形」を相手にするとき用。

gn が零ベクトルでなければ、半空間 gn·(x - gp) > 0 にある求積点だけを
数える。群落面をまたぐ壁パッチが面の裏側からも寄与を拾わないようにする
(ff_point_poly は受光側の法線しか見ないので、これは呼び出し側の責任)。
*/
double ff_patch_poly(const patch_t *q, const vec3_t *poly, int nv, int msub,
                     vec3_t gp, vec3_t gn)
{
	vec3_t xs[144];
	double ws[144];
	const int gate = (v_dot(gn, gn) > 0.0);
	double f = 0.0;
	int    nq, g;

	if (msub < 1) msub = 1;
	if (msub > 4) msub = 4;
	nq = rect_quad(q, msub, xs, ws);
	for (g = 0; g < nq; g++) {
		if (gate && (v_dot(gn, v_sub(xs[g], gp)) <= 0.0)) continue;
		f += ws[g] * ff_point_poly(xs[g], q->n, poly, nv);
	}
	return f;
}

/* パッチの代表長さ (対角長) */
static double patch_size(const patch_t *q)
{
	return v_norm(v_sub(q->p[2], q->p[0]));
}

/* 受光側の求積の分割 : 近接パッチほど被積分関数が急峻なので増やす。影がかかる対 (shadow) は 2 以上 */
static int pair_msub(const patch_t *qi, const patch_t *qj, int shadow)
{
	const double si = patch_size(qi), sj = patch_size(qj);
	const double dist = v_norm(v_sub(v_scale(v_add(qj->p[0], qj->p[2]), 0.5), qi->c));
	const int    m = (dist < (0.75 * (si + sj))) ? 4 : ((dist < (2.0 * (si + sj))) ? 2 : 1);
	return (shadow && (m < 2)) ? 2 : m;
}

/*
可視率の標本点の 1 次元座標 (4 点の層化標本)。

小矩形の中心 (k + 1/2)/4 のような有理数の格子だと、2 桁の小数で書いた板の
辺に「光線の族」がまとめて乗る (例 : 板の高さ 0.53、辺 0.31 で
0.47 * 17/48 + 0.53 * 13/48 = 0.31 ちょうど)。乗った光線の当たり外れは
丸めで決まり、16 本単位で可視率が跳ぶ。そこで各層の中の位置を無理数に
ずらす。

  - どちらの集合も u -> 1 - u で閉じている : パッチを鏡映しても (角の順序が
    変わっても) 同じ点の集合になるので、鏡面の二重箱等価が保たれる。
  - 受光側 (vis_a : 黄金比) と放射側 (vis_b : √2) で別の集合を使う : 同じ
    集合だと s と 1 - s の組の中点が有理数に戻り、ちょうど中間の高さに
    置いた板の辺に乗る。√5 と √2 は有理数上で独立なので、2 点を結ぶ線分が
    有理数の座標を通ることはない。
*/
static const double vis_a[4] = {
	0.12732200375003502,        /* (2 - φ) / 3 */
	0.3819660112501051,        /* 2 - φ */
	0.6180339887498949,        /* φ - 1 = 1 - (2 - φ) */
	0.872677996249965         /* 1 - (2 - φ) / 3 */
};
static const double vis_b[4] = {
	0.13807118745769839,        /* (√2 - 1) / 3 */
	0.41421356237309515,        /* √2 - 1 */
	0.58578643762690485,        /* 2 - √2 = 1 - (√2 - 1) */
	0.86192881254230158         /* 1 - (√2 - 1) / 3 */
};

/* パッチ上の層化標本点 (4 x 4)。set = 0 : 受光側 (vis_a)、1 : 放射側 (vis_b) */
static vec3_t patch_sample(const patch_t *q, int iu, int iv, int set)
{
	const vec3_t eu = v_sub(q->p[1], q->p[0]);
	const vec3_t ev = v_sub(q->p[3], q->p[0]);
	const double *t = (set == 0) ? vis_a : vis_b;

	return v_add(q->p[0], v_add(v_scale(eu, t[iu]), v_scale(ev, t[iv])));
}

/*
点 x (法線 nx) と点 y (法線 ny) を結ぶ光線の重み = 形態係数の核
cosθ cosθ' / r² (の π 倍)。どちらかの面の裏側なら 0。ny が零ベクトルなら
放射側の向きは問わない。
*/
static double ray_weight(vec3_t x, vec3_t nx, vec3_t y, vec3_t ny)
{
	const vec3_t d = v_sub(y, x);
	const double r2 = v_dot(d, d);
	const double a = v_dot(nx, d);
	const double b = (v_dot(ny, ny) > 0.0) ? -v_dot(ny, d) : sqrt(r2);

	if (!((a > 0.0) && (b > 0.0))) return 0.0;
	return (a * b) / (r2 * r2);
}

/* 点の並びの軸並行の外接箱 */
static void bbox_add(vec3_t *lo, vec3_t *hi, vec3_t a)
{
	if (a.x < lo->x) lo->x = a.x;
	if (a.y < lo->y) lo->y = a.y;
	if (a.z < lo->z) lo->z = a.z;
	if (a.x > hi->x) hi->x = a.x;
	if (a.y > hi->y) hi->y = a.y;
	if (a.z > hi->z) hi->z = a.z;
}

/*
■ 影の切り取り (厳密な可視部分の形態係数)

受光点 x から見て凸な面 (板、箱の表側の面) が隠すのは、x を頂点として面の辺を通る
錐のうち、面より向こうの部分。相手の多角形をこの錐の平面で順に切り、錐の外に残った
部分だけを次の遮蔽物へ渡す。最後まで残った部分の形態係数 (閉形式) の和が、影を除いた
形態係数になる。受光点ごとに見える範囲がちょうど半球を分け合うので、行和は求積の
精度で 1 になる (光線の標本では、細いすき間があると行和が 3%、収支が 1% ずれた)。

VIS_EPS (チャンバの寸法比) より薄い切れ端は残さない : 棚板が断面いっぱいに仕切る配置で
丸めの切れ端が光を漏らさないように、明示的に落とす。
*/
#define VIS_EPS 1e-9
#define MAXPOLY 40
typedef struct {
	int    n;                           /* 平面の数。0 番は面の平面、残りは錐の側面 */
	vec3_t N[5];                        /* 影の側を向く単位法線 */
	double D[5];                        /* 影 : N·(y - x) > D */
} cone_t;

/*
受光点を原点とした凸な面 v[4] の影の錐。N0 は面から向こうを向く単位法線、d は面までの距離。
多角形 y が丸ごと錐の外にあると決まれば 0 を返す (visible_part が何もしない錐なので、
捨てても結果は 1 ビットも変わらない。平方根より前に判定するので速い)。
*/
static int face_cone(const vec3_t *v, vec3_t N0, double d, const vec3_t *y, int ny, cone_t *k)
{
	const vec3_t g = v_add(v_add(v[0], v[1]), v_add(v[2], v[3]));
	int i, j;

	for (j = 0; j < ny; j++) {
		if ((v_dot(N0, y[j]) - d) > 0.0) break;
	}
	if (j == ny) return 0;
	k->n = 1;
	k->N[0] = N0;
	k->D[0] = d;
	for (i = 0; i < 4; i++) {
		vec3_t c = v_cross(v[i], v[(i + 1) % 4]);
		const double sg = (v_dot(c, g) < 0.0) ? -1.0 : 1.0;
		double l;
		for (j = 0; j < ny; j++) {
			if ((sg * v_dot(c, y[j])) > 0.0) break;
		}
		l = v_norm(c);
		if (l <= 0.0) continue;
		if (j == ny) return 0;
		c = v_scale(c, sg / l);
		k->N[k->n] = c;
		k->D[k->n++] = 0.0;
	}
	return 1;
}

/*
候補 c が点 x から作る影の錐 (箱は表側の面ごとに最大 3 個) のうち、多角形 y (x が原点) に
かかりうるもの。戻り値 = 数、-1 = x は箱の中
*/
static int shadow_cones(const ocull_t *c, vec3_t x, const vec3_t *y, int ny, double eps, cone_t *k)
{
	int    ic, j, nk = 0;
	vec3_t l = v_make(0.0, 0.0, 0.0), h3 = l;    /* 受光点と y の外接箱 */

	for (j = 0; j < ny; j++) {
		if (y[j].x < l.x) l.x = y[j].x;
		if (y[j].y < l.y) l.y = y[j].y;
		if (y[j].z < l.z) l.z = y[j].z;
		if (y[j].x > h3.x) h3.x = y[j].x;
		if (y[j].y > h3.y) h3.y = y[j].y;
		if (y[j].z > h3.z) h3.z = y[j].z;
	}
	for (ic = 0; ic < c->nc; ic++) {
		const ocand_t *q = &c->c[ic];
		vec3_t v[4];
		if (q->box) {
			const vec3_t a = v_sub(q->org, x), b = v_sub(q->eu, x);
			/* 外接箱が離れていれば、どの光線も当たりえない */
			if ((a.x > h3.x + eps) || (b.x < l.x - eps) || (a.y > h3.y + eps) || (b.y < l.y - eps)
			 || (a.z > h3.z + eps) || (b.z < l.z - eps)) continue;
			const double lo[3] = {a.x, a.y, a.z}, hi[3] = {b.x, b.y, b.z};
			int ax, i, front = 0, thin = 0;
			for (ax = 0; ax < 3; ax++) {
				const int a1 = (ax + 1) % 3, a2 = (ax + 2) % 3;
				const double h = (lo[ax] > eps) ? lo[ax] : ((hi[ax] < -eps) ? hi[ax] : 0.0);
				double n0[3] = {0.0, 0.0, 0.0};
				if ((hi[ax] - lo[ax]) <= eps) thin = 1;
				if (h == 0.0) continue;
				front = 1;
				/* 厚さ 0 の箱の側面は面積が無い */
				if (((hi[a1] - lo[a1]) <= eps) || ((hi[a2] - lo[a2]) <= eps)) continue;
				for (i = 0; i < 4; i++) {
					double w[3];
					w[ax] = h;
					w[a1] = ((i == 1) || (i == 2)) ? hi[a1] : lo[a1];
					w[a2] = (i >= 2) ? hi[a2] : lo[a2];
					v[i] = v_make(w[0], w[1], w[2]);
				}
				n0[ax] = (h > 0.0) ? 1.0 : -1.0;
				nk += face_cone(v, v_make(n0[0], n0[1], n0[2]), fabs(h), y, ny, &k[nk]);
			}
			if (!front && !thin) {
				/* 箱の中なら何も見えない。面に乗っていれば箱へ入る向きだけを隠す */
				cone_t *kk = &k[nk];
				kk->n = 0;
				for (ax = 0; ax < 3; ax++) {
					double n0[3] = {0.0, 0.0, 0.0};
					if (lo[ax] >= -eps) n0[ax] = 1.0;
					else if (hi[ax] <= eps) n0[ax] = -1.0;
					else continue;
					kk->N[kk->n] = v_make(n0[0], n0[1], n0[2]);
					kk->D[kk->n++] = 0.0;
				}
				if (kk->n == 0) return -1;
				nk++;
			}
		}
		else {
			const double d = (q->sn > 0.0) ? (v_dot(v_sub(q->org, x), q->N) / q->sn) : 0.0;
			if (fabs(d) <= eps) continue;           /* 板の平面に乗った点からは線にしか見えない */
			v[0] = v_sub(q->org, x);
			v[1] = v_add(v[0], q->eu);
			v[2] = v_add(v[1], q->ev);
			v[3] = v_add(v[0], q->ev);
			nk += face_cone(v, v_scale(q->N, ((d < 0.0) ? -1.0 : 1.0) / q->sn), fabs(d), y, ny, &k[nk]);
		}
	}
	return nk;
}

/* 多角形 y (受光点が原点) を平面 N·y = D で切り、sgn > 0 なら影の側、< 0 なら反対側を残す */
static int cut_poly(const vec3_t *y, int ny, vec3_t N, double D, double sgn, vec3_t *out)
{
	int    i, m = 0;
	vec3_t a = y[ny - 1];
	double da = v_dot(N, a) - D;

	for (i = 0; i < ny; i++) {
		const vec3_t b = y[i];
		const double db = v_dot(N, b) - D;
		if (((da > 0.0) && (db < 0.0)) || ((da < 0.0) && (db > 0.0))) {
			out[m++] = v_add(a, v_scale(v_sub(b, a), da / (da - db)));
		}
		if ((sgn * db) >= 0.0) out[m++] = b;
		a = b;
		da = db;
	}
	return m;
}

/* 多角形 y (受光点が原点、受光面の表側) のうち、錐 k[nk] のどれにも隠れない部分の形態係数 */
static double visible_part(vec3_t n, const vec3_t *y, int ny, const cone_t *k, int nk, double eps, int *cut)
{
	double f = 0.0;

	if (ny < 3) return 0.0;
	if (ny > MAXPOLY - 8) {
		/* 頂点が増えすぎたら 2 つに分ける (凸なので対角線で切れる) */
		vec3_t a[MAXPOLY];
		const int h = ny / 2;
		int i;
		for (i = 0; i <= h; i++) a[i] = y[i];
		f = visible_part(n, a, h + 1, k, nk, eps, cut);
		for (i = h; i < ny; i++) a[i - h] = y[i];
		a[ny - h] = y[0];
		return f + visible_part(n, a, (ny - h) + 1, k, nk, eps, cut);
	}
	for (; nk > 0; k++, nk--) {
		vec3_t cur[MAXPOLY], out[MAXPOLY];
		int    m = ny, ip, i, hit = 1;

		for (ip = 0; (ip < k->n) && hit; ip++) {
			double dmax = -1e300;
			for (i = 0; i < ny; i++) {
				const double d = v_dot(k->N[ip], y[i]) - k->D[ip];
				if (d > dmax) dmax = d;
			}
			if (dmax <= eps) hit = 0;               /* 丸ごと錐の外 */
		}
		if (!hit) continue;

		for (i = 0; i < ny; i++) cur[i] = y[i];
		for (ip = 0; ip < k->n; ip++) {
			double dmin = 1e300, dmax = -1e300;
			for (i = 0; i < m; i++) {
				const double d = v_dot(k->N[ip], cur[i]) - k->D[ip];
				if (d < dmin) dmin = d;
				if (d > dmax) dmax = d;
			}
			if (dmax <= eps) {
				/* 残りも錐の外だった */
				return f + visible_part(n, cur, m, k + 1, nk - 1, eps, cut);
			}
			if (dmin < -eps) {
				const int mo = cut_poly(cur, m, k->N[ip], k->D[ip], -1.0, out);
				f += visible_part(n, out, mo, k + 1, nk - 1, eps, cut);
				m = cut_poly(cur, m, k->N[ip], k->D[ip], 1.0, out);
				for (i = 0; i < m; i++) cur[i] = out[i];
			}
			if (m < 3) return f;
		}
		*cut = 1;
		return f;                                       /* cur は影の中 */
	}
	return ff_poly_rel(n, y, ny);
}

/*
点 x (法線 nx) からパッチ q への形態係数のうち、候補 c に隠れない部分。影がかからなければ
*cut は 0 のままで、値は ff_point_poly と同じ演算 (ビット一致)。
*/
static double ff_point_visible(const ppfd_t *p, vec3_t x, vec3_t nx, const patch_t *q, const ocull_t *c, int *cut)
{
	const double eps = VIS_EPS * (p->Lx + p->Ly + p->Lz);
	cone_t k[3 * MAXOCAND];
	vec3_t y[12];
	int    nk, m, i;

	*cut = 0;
	m = clip_halfspace(q->p, 4, x, nx, y, 12);
	if (m < 3) return 0.0;
	for (i = 0; i < m; i++) y[i] = v_sub(y[i], x);
	nk = shadow_cones(c, x, y, m, eps, k);
	if (nk < 0) {
		*cut = 1;
		return 0.0;
	}
	return visible_part(nx, y, m, k, nk, eps, cut);
}

/*
可視率の推定 (vis_point_patch / vis_patch_patch) の組み立て :

  1. 両端 (点とパッチ、またはパッチとパッチ) の外接箱がどの遮蔽物とも
     重ならなければ、どの光線も当たりえないので厳密に 1。
  2. 重なれば、影を切り取った形態係数と切り取る前の比 (ff_point_visible)。
     パッチどうしは受光側の求積点 (影がかかる対は 6 x 6 以上) の平均。
  3. 当たりうる遮蔽物が MAXOCAND 個を超えるときだけ、光線の標本 (点 -> パッチは
     4 x 4 = 16 本、パッチ -> パッチは 4 x 4 x 4 x 4 = 256 本) で数える
     (*refined = 2。setup_ff が数をログに出す)。

以下は 3 の標本についての経緯。

以前は 2 x 2 の粗い標本が全一致ならそこで打ち切っていた。それだと影の
境界が粗い標本のすき間を通ると見落とし、1 本でも判定が割れた瞬間に細かい
推定へ跳ぶので、規則格子の光線が板の辺にちょうど乗る配置では丸めの違い
1 本で F が ~15% 動いた (slab 法と平面交差で結果が割れた実例あり)。
いまの組み立てでは、1 の判定の境目 (外接箱が触れ始める所) で細かい推定も
「全光線が通る = 1」になるので値が跳ばない。残る段差は光線 1 本ぶん
(1/16 または 1/256) だけ。

可視率は「両方の面の表側にある光線」だけで、形態係数の核の重みで数える
(ray_weight) :  F_影あり = ∫∫ K V / ∫∫ K × F。掛ける相手の F は相手の面の
裏側へ回った部分を最初から除いてある (クリップと放射側の向きの判定)。以前は
裏側の点からの光線も「箱に遮られた」と数えていたので、箱の面の平面をまたぐ
パッチで同じ部分を 2 回引き、行和が最大 4% 足りなかった (床に置いた箱で収支
-0.6%)。表側の標本が全部通れば厳密に 1。

*refined は可視率が 0 と 1 の間 (部分的な影) になった対で 1 (標本で数えたら 2) にする (診断)。
n は q が鏡像パッチのときの展開指数 (実在のパッチなら NULL)。
*/
double vis_point_patch(const ppfd_t *p, vec3_t x, vec3_t nx, const patch_t *q, const int *n, int *refined)
{
	const int nsub = 4;
	ocull_t c;
	vec3_t e[5];
	double wv = 0.0, wt = 0.0;
	int    nvis = 0, nfr = 0, nc, ju, jv, v;

	if (!occ_any(p)) return 1.0;
	e[4] = x;
	for (v = 0; v < 4; v++) e[v] = q->p[v];
	nc = occ_cull(p, e, 5, n, &c);
	if (nc == 0) return 1.0;
	if (nc > 0) {
		int cut = 0;
		const double fv = ff_point_visible(p, x, nx, q, &c, &cut);
		const double f = cut ? ff_point_poly(x, nx, q->p, 4) : 0.0;
		if (!cut) return 1.0;
		if ((fv <= 0.0) || (f <= 0.0)) return 0.0;
		if (refined != NULL) *refined = 1;
		return (fv < f) ? (fv / f) : 1.0;
	}

	for (jv = 0; jv < nsub; jv++) {
		for (ju = 0; ju < nsub; ju++) {
			const vec3_t y = patch_sample(q, ju, jv, 1);
			const double w = ray_weight(x, nx, y, q->n);
			if (w <= 0.0) continue;
			nfr++;
			wt += w;
			if (!occ_hit(p, &c, x, y, n)) {
				nvis++;
				wv += w;
			}
		}
	}
	if (nvis == nfr) return 1.0;
	if ((nvis > 0) && (refined != NULL)) *refined = 2;
	return wv / wt;
}

/*
パッチ i からパッチ j の可視率 (0..1)。組み立ては vis_point_patch と同じ。影を切り取って
求めたとき (*refined = 1)、ffv が NULL でなければ影を除いた形態係数そのものを入れる。
*/
static double vis_pair(const ppfd_t *p, const patch_t *qi, const patch_t *qj, const int *n, int *refined, double *ffv)
{
	const int nsub = 4;
	ocull_t c;
	vec3_t e[8];
	double wv = 0.0, wt = 0.0;
	int    nvis = 0, nfr = 0, nc, iu, iv, ju, jv, v;

	if (!occ_any(p)) return 1.0;
	for (v = 0; v < 4; v++) {
		e[v] = qi->p[v];
		e[v + 4] = qj->p[v];
	}
	nc = occ_cull(p, e, 8, n, &c);
	if (nc == 0) return 1.0;
	if (nc > 0) {
		vec3_t xs[144];
		double ws[144], fv = 0.0, f = 0.0;
		const int nq = rect_quad(qi, pair_msub(qi, qj, 1), xs, ws);
		int g, any = 0;
		for (g = 0; g < nq; g++) {
			int cut = 0;
			double a;
			if ((v_dot(qj->n, qj->n) > 0.0) && (v_dot(qj->n, v_sub(xs[g], qj->p[0])) <= 0.0)) continue;
			a = ff_point_visible(p, xs[g], qi->n, qj, &c, &cut);
			fv += ws[g] * a;
			f += ws[g] * (cut ? ff_point_poly(xs[g], qi->n, qj->p, 4) : a);
			any |= cut;
		}
		if (!any) return 1.0;
		if ((fv <= 0.0) || (f <= 0.0)) return 0.0;
		if (refined != NULL) *refined = 1;
		if (ffv != NULL) *ffv = fv;
		return (fv < f) ? (fv / f) : 1.0;
	}

	for (iv = 0; iv < nsub; iv++) {
		for (iu = 0; iu < nsub; iu++) {
			const vec3_t si = patch_sample(qi, iu, iv, 0);
			for (jv = 0; jv < nsub; jv++) {
				for (ju = 0; ju < nsub; ju++) {
					const vec3_t y = patch_sample(qj, ju, jv, 1);
					const double w = ray_weight(si, qi->n, y, qj->n);
					if (w <= 0.0) continue;
					nfr++;
					wt += w;
					if (!occ_hit(p, &c, si, y, n)) {
						nvis++;
						wv += w;
					}
				}
			}
		}
	}
	if (nvis == nfr) return 1.0;
	if ((nvis > 0) && (refined != NULL)) *refined = 2;
	return wv / wt;
}

double vis_patch_patch(const ppfd_t *p, const patch_t *qi, const patch_t *qj, const int *n, int *refined)
{
	return vis_pair(p, qi, qj, n, refined, NULL);
}

/*
■ パッチ間の群落透過率

形態係数の重みで平均した透過率は

    τ_ij(k) = ∫∫ K e^{-k s(x,y)} dA_x dA_y / ∫∫ K dA_x dA_y,
    K = cos θ_x cos θ_y / r²

で、経路長 s が対の中でばらつくので重心どうしの 1 本 (exp(-k s_c)) では
決まらない (指数の凸性で必ず過小評価になる。平行平板の間の拡散透過
2E₃(τ₀) で -0.35%)。k は葉の散乱係数を通じて波長ごとに変わるので、
対ごとに 1 個の透過率を持つことはできない。そこで経路長の分布 (K で
重み付けした標本) を 2 点の Gauss 則

    τ(k) ≈ w₁ e^{-k s₁} + (1 - w₁) e^{-k s₂}

に縮めて持つ。2 点は分布の 0〜3 次のモーメントを再現するので、
τ(k) を k = 0 のまわりで 3 次まで正しく与え、分布が 2 点以下の原子なら
(全部が同じ長さ、または「群落を通る / 通らない」が半々など) 厳密になる。

標本は両パッチ上の Gauss-Legendre 点の直積 (近接対は 4×4 × 4×4、遠い対は
2×2 × 2×2)。s(x,y) は端点について連続なので、影の判定のような有理数の
格子の問題は起きない (遮蔽物の影になる標本対は、可視率と同じく通らない
光線として重みから外す)。

leafscatter = on では k = G a が波長によらないので、標本の平均 τ を
そのまま 1 個の等価経路長 -ln τ / k で持つ (2 点に縮めない)。層への
預け入れ (canopy_setup) も同じ標本で作るので、対ごとに「透過 + 預け入れ
= 1」がそのまま成り立つ。
*/
static const double gx2[2] = {
	0.5 * (1.0 - 0.5773502691896258), 0.5 * (1.0 + 0.5773502691896258)
};
static const double gw2[2] = { 0.5, 0.5 };
static const double gx4[4] = {
	0.5 * (1.0 - 0.8611363115940526), 0.5 * (1.0 - 0.3399810435848563),
	0.5 * (1.0 + 0.3399810435848563), 0.5 * (1.0 + 0.8611363115940526)
};
static const double gw4[4] = {
	0.5 * 0.3478548451374538, 0.5 * 0.6521451548625461,
	0.5 * 0.6521451548625461, 0.5 * 0.3478548451374538
};

/*
受光側 (点 xr[0..nr-1]、重み wr、法線 nrm) と放射側 (角 q4、法線 nj) の
経路の標本を作る。放射側は m × m の Gauss 点。tn は放射側が鏡像パッチの
ときの展開指数 (実在なら NULL)。重みは総和 1 に規格化して返す。
戻り値 = 標本数 (0 : 群落を通りえない、または有効な標本が無い)。
*/
static int canopy_samples(const ppfd_t *p, const vec3_t *xr, const double *wr, int nr, vec3_t nrm,
                          const vec3_t *q4, vec3_t nj, int m, const int *tn,
                          vec3_t *xa, vec3_t *yb, double *W)
{
	const vec3_t eu = v_sub(q4[1], q4[0]);
	const vec3_t ev = v_sub(q4[3], q4[0]);
	const double *gx = (m == 4) ? gx4 : gx2;
	const double *gw = (m == 4) ? gw4 : gw2;
	vec3_t lo = q4[0], hi = q4[0];
	double wsum = 0.0;
	ocull_t c;
	vec3_t e[20];
	int    ns = 0, nc, a, iu, iv, v;

	for (v = 1; v < 4; v++) bbox_add(&lo, &hi, q4[v]);
	for (a = 0; a < nr; a++) bbox_add(&lo, &hi, xr[a]);
	if (!canopy_may_cross(p, lo.z, hi.z)) return 0;
	/* 受光側の点は最大 16 個 (4 x 4 の Gauss 点) */
	for (a = 0; a < nr; a++) e[a] = xr[a];
	for (v = 0; v < 4; v++) e[nr + v] = q4[v];
	nc = occ_cull(p, e, nr + 4, tn, &c);

	for (a = 0; a < nr; a++) {
		for (iv = 0; iv < m; iv++) {
			for (iu = 0; iu < m; iu++) {
				const vec3_t y = v_add(q4[0], v_add(v_scale(eu, gx[iu]), v_scale(ev, gx[iv])));
				const vec3_t d = v_sub(y, xr[a]);
				const double r2 = v_dot(d, d);
				const double ci = v_dot(nrm, d);
				const double cj = -v_dot(nj, d);
				double w;
				if ((ci <= 0.0) || (cj <= 0.0) || (r2 <= 0.0)) continue;
				if ((nc != 0) && occ_hit(p, &c, xr[a], y, tn)) continue;
				w = wr[a] * gw[iu] * gw[iv] * ci * cj / (r2 * r2);
				xa[ns] = xr[a];
				yb[ns] = y;
				W[ns] = w;
				wsum += w;
				ns++;
			}
		}
	}
	if ((ns == 0) || (wsum <= 0.0)) return 0;
	for (a = 0; a < ns; a++) W[a] /= wsum;
	return ns;
}

/* パッチ q の m × m Gauss 点 (重みの総和 1) */
static int patch_gauss(const patch_t *q, int m, vec3_t *xs, double *ws)
{
	const vec3_t eu = v_sub(q->p[1], q->p[0]);
	const vec3_t ev = v_sub(q->p[3], q->p[0]);
	const double *gx = (m == 4) ? gx4 : gx2;
	const double *gw = (m == 4) ? gw4 : gw2;
	int iu, iv, k = 0;

	for (iv = 0; iv < m; iv++) {
		for (iu = 0; iu < m; iu++) {
			xs[k] = v_add(q->p[0], v_add(v_scale(eu, gx[iu]), v_scale(ev, gx[iv])));
			ws[k] = gw[iu] * gw[iv];
			k++;
		}
	}
	return k;
}

/*
パッチ qi (受光側) とパッチ qj (放射側。鏡像なら角 q4・法線 nj・展開指数
tn) の経路の標本。近接対ほど経路長のばらつきが大きいので細かく取る。
setup_ff と canopy_setup (層への預け入れ) が同じ標本を使うための窓口。
*/
int canopy_pair_samples(const ppfd_t *p, const patch_t *qi, const vec3_t *q4, vec3_t nj,
                        const int *tn, vec3_t *xa, vec3_t *yb, double *W)
{
	const vec3_t cj = v_scale(v_add(q4[0], q4[2]), 0.5);
	const double si = patch_size(qi);
	const double sj = v_norm(v_sub(q4[2], q4[0]));
	const double dist = v_norm(v_sub(cj, qi->c));
	const int    m = (dist < (2.0 * (si + sj))) ? 4 : 2;
	vec3_t xs[16];
	double ws[16];
	const int nr = patch_gauss(qi, m, xs, ws);

	return canopy_samples(p, xs, ws, nr, qi->n, q4, nj, m, tn, xa, yb, W);
}

/* 点 x (法線 nrm) とパッチ (角 q4・法線 nj・展開指数 tn) の経路の標本 */
int canopy_point_samples(const ppfd_t *p, vec3_t x, vec3_t nrm, const vec3_t *q4, vec3_t nj,
                         const int *tn, vec3_t *xa, vec3_t *yb, double *W)
{
	const vec3_t cj = v_scale(v_add(q4[0], q4[2]), 0.5);
	const double sj = v_norm(v_sub(q4[2], q4[0]));
	const double dist = v_norm(v_sub(cj, x));
	const int    m = (dist < (2.0 * sj)) ? 4 : 2;
	const double w1 = 1.0;

	return canopy_samples(p, &x, &w1, 1, nrm, q4, nj, m, tn, xa, yb, W);
}

/*
標本 (xa, yb, W) の経路長の分布を 2 点 Gauss 則 (s₁, s₂, w₁) に縮めて
out[0..2] へ書く。ns = 0 なら経路長 0 (減衰なし)。leafscatter のときは
平均の透過率を 1 個の等価経路長で持つ (上の説明)。
*/
void canopy_plen(const ppfd_t *p, int ns, const vec3_t *xa, const vec3_t *yb, const double *W,
                 float *out)
{
	double s[CANOPY_MAXSAMP];
	double mu = 0.0, var = 0.0, m3 = 0.0;
	int    a;

	out[0] = 0.0f;
	out[1] = 0.0f;
	out[2] = 1.0f;
	if (ns <= 0) return;

	for (a = 0; a < ns; a++) {
		s[a] = canopy_path(p, xa[a], yb[a]);
		mu += W[a] * s[a];
	}
	if (p->canopy.scatter) {
		const double k = p->canopy.k0 * p->canopy.a;
		double tr = 0.0;
		for (a = 0; a < ns; a++) tr += W[a] * exp(-k * s[a]);
		if ((k > 0.0) && (tr > 0.0)) out[0] = (float)(-log(tr) / k);
		else                          out[0] = (float)mu;
		out[1] = out[0];
		return;
	}
	for (a = 0; a < ns; a++) {
		const double y = s[a] - mu;
		var += W[a] * y * y;
		m3  += W[a] * y * y * y;
	}
	if (var <= (1e-14 * ((mu * mu) + 1e-300))) {
		out[0] = (float)mu;
		out[1] = (float)mu;
		return;
	}
	{
		/* 平均まわりの 2 次の直交多項式 y² - c y - σ² の根 */
		const double c = m3 / var;
		const double r = sqrt((c * c) + (4.0 * var));
		const double y1 = 0.5 * (c - r);
		const double y2 = 0.5 * (c + r);
		double s1 = mu + y1;
		const double s2 = mu + y2;
		if (s1 < 0.0) s1 = 0.0;
		out[0] = (float)s1;
		out[1] = (float)s2;
		out[2] = (float)(y2 / (y2 - y1));
	}
}

/* 2 つのパッチが同一平面にあるか (互いに見えない) */
static int coplanar(const patch_t *a, const patch_t *b)
{
	if (fabs(v_dot(a->n, b->n)) < (1.0 - 1e-12)) return 0;
	return (fabs(v_dot(a->n, v_sub(b->c, a->c))) < 1e-9);
}

void setup_ff(ppfd_t *p)
{
	const int n = p->npatch;
	int    i;
	int    npartial = 0, nsamp = 0;

	p->ff = (double *)xcalloc((size_t)n * n, sizeof(double));
	if (p->canopy.on) {
		p->plen = (float *)xcalloc((size_t)n * n * PLEN_N, sizeof(float));
	}

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) reduction(+:npartial, nsamp)
#endif
	for (i = 0; i < n; i++) {
		int    j;
		vec3_t xs[144];
		double ws[144];
		vec3_t xa[CANOPY_MAXSAMP], yb[CANOPY_MAXSAMP];
		double W[CANOPY_MAXSAMP];
		const patch_t *qi = &p->patch[i];
		const double si = patch_size(qi);

		for (j = 0; j < n; j++) {
			const patch_t *qj = &p->patch[j];
			double dist, sj, f = 0.0, vis;
			int    msub, nq, g, refined = 0;

			if (i == j) continue;
			if (p->pcov[i] || p->pcov[j]) continue; /* 接して覆われたパッチ : 光が届かない */
			if (qi->iface == qj->iface) continue;   /* 同一面 : 互いに見えない */
			if (coplanar(qi, qj)) continue;         /* 同一平面 (遮蔽物と壁の接触等) */

			vis = vis_pair(p, qi, qj, NULL, &refined, &f);
			npartial += (refined > 0);
			nsamp += (refined == 2);
			if (vis <= 0.0) continue;

			if (p->plen != NULL) {
				const int ns = canopy_pair_samples(p, qi, qj->p, qj->n, NULL, xa, yb, W);
				canopy_plen(p, ns, xa, yb, W, &p->plen[(((size_t)i * n) + j) * PLEN_N]);
			}

			if (refined == 1) {
				/* 影を切り取ったときに、影を除いた形態係数も求めてある */
				p->ff[((size_t)i * n) + j] = f;
				continue;
			}

			sj = patch_size(qj);
			dist = v_norm(v_sub(qj->c, qi->c));
			/* 近接パッチほど被積分関数が急峻なので分割を増やす */
			msub = (dist < (0.75 * (si + sj))) ? 4 : ((dist < (2.0 * (si + sj))) ? 2 : 1);
			if (refined && (msub < 2)) msub = 2;    /* 光線の標本で影を数えた対 */
			nq = rect_quad(qi, msub, xs, ws);

			f = 0.0;
			for (g = 0; g < nq; g++) {
				/*
				放射側の向きの判定 : 求積点が qj の裏側にあるなら qj の
				表面は見えない。ff_point_poly は受光側の法線しか見ないので
				ここで落とす必要がある (凸キャビティだけなら常に真だが、
				遮蔽物の表裏の面は同じ多角形を共有するため必須)。
				*/
				if (v_dot(qj->n, v_sub(xs[g], qj->p[0])) <= 0.0) continue;
				f += ws[g] * ff_point_poly(xs[g], qi->n, qj->p, 4);
			}
			p->ff[((size_t)i * n) + j] = f * vis;
		}
	}
	p->ff_npartial = npartial;
	if (nsamp > 0) {
		plog(p, "form factor : %d patch pairs have more than %d occluders in between; their shadows are sampled with rays\n",
			nsamp, MAXOCAND);
	}

	/*
	診断 : 閉じた面の集合なら行和 = 1、相反則 A_i F_ij = A_j F_ji。
	遮蔽物が壁と接して完全に囲まれたパッチ (何も見えない) は行和 0 に
	なるが、そこには光も入らないので収支には効かない。数だけ数えて
	行和の判定からは外す。
	*/
	{
		double emax = 0.0, rmax = 0.0;
		int    j, nblind = 0;
		for (i = 0; i < n; i++) {
			double s = 0.0;
			for (j = 0; j < n; j++) s += p->ff[((size_t)i * n) + j];
			if (s <= 0.0) nblind++;
			else if (fabs(s - 1.0) > emax) emax = fabs(s - 1.0);
			for (j = i + 1; j < n; j++) {
				const double a = p->patch[i].area * p->ff[((size_t)i * n) + j];
				const double b = p->patch[j].area * p->ff[((size_t)j * n) + i];
				const double m = (fabs(a) > fabs(b)) ? fabs(a) : fabs(b);
				if (m > 1e-12) {
					const double e = fabs(a - b) / m;
					if (e > rmax) rmax = e;
				}
			}
		}
		p->ff_rowsum_err = emax;
		p->ff_recip_err = rmax;
		p->ff_nblind = nblind;
	}

	/*
	■ 鏡面壁の拡張形態係数
	拡散光が鏡面壁で正反射して届く経路を「放射側パッチの鏡像」として
	加算する。軸並行の直方体では、キャビティ内の点から鏡像パッチへの
	直線は必ず鏡面の矩形内で平面を横切る (鏡映が各座標を箱の範囲の
	鏡像へ写すため) ので、空のチャンバではこの拡張は厳密になる。

	これを入れないと、拡散壁からの放射が鏡面壁に当たったとき ρs 分が
	どこにも運ばれずに消え、収支が ρs × (鏡面壁への拡散入射) だけ
	破れる (実測 : 拡散床 ρd=0.6 + 鏡面天井 ρs=0.8 で closure -7.7%)。

	放射側パッチが最初の折り返し面の上にある場合は除外する (鏡映で
	自分自身に写り、直接項と二重計上になるため)。行和・相反則の診断は
	拡張前の基本形態係数に対して計算してある (拡張後の行和は 1 を
	超えるのが正しい : 鏡面壁への到達分は全量で数え、その続きの
	正反射分も別項として数える帳簿だから)。

	群落と併用するときは鏡像経路ごとの減衰を後で掛けるので分離保持し
	(下記)、遮蔽物があれば鏡像パッチへの直線で可視率を掛ける。
	*/
	{
		strans_t *tr = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
		const int nt = spec_transforms(p, tr, MAXSPECT);

		/*
		群落があるときは ff へ畳み込まず分離保持する。鏡像経路の群落内
		経路長は直接経路と異なるので、減衰を掛けるには項を分けておく
		必要がある。経路長は canopy_path が厳密に測る : 側壁の鏡映は
		z を保つのでそのまま、床・天井の鏡映は鏡像への直線の z を周期
		2Lz の三角波で折り返すと実経路の z プロファイルになる。
		群落が無ければ従来どおり畳み込む。
		*/
		if ((nt > 0) && p->canopy.on) {
			if ((size_t)nt * (size_t)n * (size_t)n > (size_t)32 * 1024 * 1024) {
				fprintf(stderr, "*** specular + canopy : too many transform entries "
					"(reduce patchdiv or specbounce)\n");
				exit(1);
			}
			p->nst = nt;
			p->ffs = (double *)xcalloc((size_t)nt * n * n, sizeof(double));
			p->plens = (float *)xcalloc((size_t)nt * n * n * PLEN_N, sizeof(float));
		}

		if (nt > 0) {
			int is;
			int npart_s = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) reduction(+:npart_s)
#endif
			for (is = 0; is < n; is++) {
				vec3_t xs[144];
				double ws[144];
				vec3_t xa[CANOPY_MAXSAMP], yb[CANOPY_MAXSAMP];
				double W[CANOPY_MAXSAMP];
				const patch_t *qi = &p->patch[is];
				const double si = patch_size(qi);
				int it, j;

				for (it = 0; it < nt; it++) {
					for (j = 0; j < n; j++) {
						const patch_t *qj = &p->patch[j];
						vec3_t q4[4], nj, cj;
						double dist, sj, f;
						int    msub, nq, g, v;

						if (spec_on_mirror(p, &tr[it], qj)) continue;
						if (p->pcov[is] || p->pcov[j]) continue;
						for (v = 0; v < 4; v++) q4[v] = spec_apply(p, &tr[it], qj->p[v]);
						nj = spec_apply_dir(&tr[it], qj->n);
						cj = spec_apply(p, &tr[it], qj->c);

						sj = patch_size(qj);
						dist = v_norm(v_sub(cj, qi->c));
						msub = (dist < (0.75 * (si + sj))) ? 4 : ((dist < (2.0 * (si + sj))) ? 2 : 1);
						nq = rect_quad(qi, msub, xs, ws);

						f = 0.0;
						for (g = 0; g < nq; g++) {
							/* 鏡像パッチの表側にある求積点だけが受け取る */
							if (v_dot(nj, v_sub(xs[g], q4[0])) <= 0.0) continue;
							f += ws[g] * ff_point_poly(xs[g], qi->n, q4, 4);
						}
						if ((f > 0.0) && occ_any(p)) {
							/*
							棚板の影 : 鏡像パッチへの直線を折り返して、通りうる
							チャンバの複製それぞれにある棚板の鏡像と照合する
							(occ_blocked_img)。鏡像パッチは角を写した仮のパッチで表す。
							*/
							patch_t qm = *qj;
							int     refined = 0;
							for (v = 0; v < 4; v++) qm.p[v] = q4[v];
							qm.n = nj;
							qm.c = cj;
							f *= vis_patch_patch(p, qi, &qm, tr[it].n, &refined);
							npart_s += (refined > 0);
						}
						if (p->nst > 0) {
							const size_t k = ((size_t)it * n * n) + ((size_t)is * n) + j;
							p->ffs[k] = tr[it].w * f;
							if (f > 0.0) {
								/* 鏡像パッチへの直線の z を折り返して測る (canopy_path) */
								const int ns = canopy_pair_samples(p, qi, q4, nj, tr[it].n, xa, yb, W);
								canopy_plen(p, ns, xa, yb, W, &p->plens[k * PLEN_N]);
							}
						}
						else {
							p->ff[((size_t)is * n) + j] += tr[it].w * f;
						}
					}
				}
			}
			if (occ_any(p)) {
				plog(p, "specular ff : partially shadowed mirrored patch pairs = %d\n", npart_s);
			}
			plog(p, "specular ff : %d mirror transforms %s\n",
				nt, (p->nst > 0) ? "kept separate (canopy attenuation per folded path)"
				                 : "folded into the form factors");
		}
		free(tr);
	}
}

/*
影の切り取りの自己検査 (oppfd --selftest) : 閉じた直方体の中のどの点から見ても、
見える面 (壁 6 枚、箱の面、板の表裏) の形態係数の和は厳密に 1。遮蔽物を無作為に
置き (重なってもよい)、切り取りすぎも切り残しもないことを確かめる。
*/
static double st_u(unsigned long long *s)
{
	*s = (*s * 6364136223846793005ULL) + 1442695040888963407ULL;
	return (double)(*s >> 11) / 9007199254740992.0;
}

/* 1 枚の面 (法線 n の側から見える) の、点 x から見える分。遮蔽物の候補も作る */
static double st_face(const ppfd_t *p, vec3_t x, vec3_t nx, vec3_t o, vec3_t eu, vec3_t ev, vec3_t n)
{
	patch_t q;
	double  f;
	memset(&q, 0, sizeof(q));
	q.p[0] = o;
	q.p[1] = v_add(o, eu);
	q.p[2] = v_add(q.p[1], ev);
	q.p[3] = v_add(o, ev);
	q.n = n;
	if (v_dot(n, v_sub(x, o)) <= 0.0) return 0.0;
	f = ff_point_poly(x, nx, q.p, 4);
	return (f > 0.0) ? (f * vis_point_patch(p, x, nx, &q, NULL, NULL)) : 0.0;
}

int vis_selftest(void)
{
	unsigned long long s = 20261228ULL;
	ppfd_t *p = (ppfd_t *)xcalloc(1, sizeof(ppfd_t));
	double  emax = 0.0;
	int     cfg, t, i, f, npt = 0, bad;

	p->Lx = 1.2;
	p->Ly = 0.8;
	p->Lz = 1.0;
	p->occ = (occluder_t *)xcalloc(3, sizeof(occluder_t));
	p->panel = (panel_t *)xcalloc(3, sizeof(panel_t));
	for (cfg = 0; cfg < 60; cfg++) {
		p->nocc = cfg % 4;
		p->npanel = (cfg / 4) % 4;
		for (i = 0; i < p->nocc; i++) {
			occluder_t *o = &p->occ[i];
			/* 重ならないように x 方向に並べる (2 個目は厚さ 0 の棚板) */
			o->x0 = (0.4 * i) + (0.1 * st_u(&s));
			o->x1 = o->x0 + 0.05 + (0.24 * st_u(&s));
			o->y0 = 0.3 * st_u(&s);
			o->y1 = o->y0 + 0.1 + (0.4 * st_u(&s));
			o->z0 = 0.05 + (0.15 * st_u(&s));
			o->z1 = o->z0 + ((i == 1) ? 0.0 : (0.05 + (0.2 * st_u(&s))));
		}
		for (i = 0; i < p->npanel; i++) {
			/* 斜めの板は箱より上に、高さを分けて置く */
			panel_t *q = &p->panel[i];
			q->org = v_make(0.5 * st_u(&s), 0.3 * st_u(&s), 0.52 + (0.16 * i));
			q->eu = v_make(0.1 + (0.5 * st_u(&s)), 0.0, 0.06 * (st_u(&s) - 0.5));
			q->ev = v_make(0.0, 0.1 + (0.3 * st_u(&s)), 0.06 * (st_u(&s) - 0.5));
		}
		occ_bounds(p);
		for (t = 0; t < 40; t++) {
			const vec3_t x = v_make(p->Lx * st_u(&s), p->Ly * st_u(&s), p->Lz * st_u(&s));
			const double ct = (2.0 * st_u(&s)) - 1.0, ph = 2.0 * PI * st_u(&s), st = sqrt(1.0 - (ct * ct));
			const vec3_t nx = (t % 2) ? v_make(st * cos(ph), st * sin(ph), ct) : v_make(0.0, 0.0, (t % 4) ? 1.0 : -1.0);
			double sum = 0.0;
			int    inside = 0;
			for (i = 0; i < p->nocc; i++) {
				const occluder_t *o = &p->occ[i];
				if ((x.x > o->x0) && (x.x < o->x1) && (x.y > o->y0) && (x.y < o->y1) && (x.z > o->z0) && (x.z < o->z1)) inside = 1;
			}
			if (inside) continue;
			for (i = -1; i < p->nocc; i++) {
				const vec3_t a = (i < 0) ? v_make(0.0, 0.0, 0.0) : v_make(p->occ[i].x0, p->occ[i].y0, p->occ[i].z0);
				const vec3_t b = (i < 0) ? v_make(p->Lx, p->Ly, p->Lz) : v_make(p->occ[i].x1, p->occ[i].y1, p->occ[i].z1);
				const double sg = (i < 0) ? -1.0 : 1.0;      /* 壁は内向き、箱は外向き */
				const vec3_t d = v_sub(b, a);
				for (f = 0; f < 6; f++) {
					const int ax = f / 2;
					const vec3_t eu = (ax == 0) ? v_make(0.0, d.y, 0.0) : v_make(d.x, 0.0, 0.0);
					const vec3_t ev = (ax == 2) ? v_make(0.0, d.y, 0.0) : v_make(0.0, 0.0, d.z);
					const vec3_t e = v_make((ax == 0) ? 1.0 : 0.0, (ax == 1) ? 1.0 : 0.0, (ax == 2) ? 1.0 : 0.0);
					const vec3_t o = (f % 2) ? v_add(a, v_make(d.x * e.x, d.y * e.y, d.z * e.z)) : a;
					if ((v_norm(eu) <= 0.0) || (v_norm(ev) <= 0.0)) continue;
					sum += st_face(p, x, nx, o, eu, ev, v_scale(e, (f % 2) ? sg : -sg));
				}
			}
			for (i = 0; i < p->npanel; i++) {
				const panel_t *q = &p->panel[i];
				const vec3_t N = v_cross(q->eu, q->ev);
				sum += st_face(p, x, nx, q->org, q->eu, q->ev, N);
				sum += st_face(p, x, nx, q->org, q->eu, q->ev, v_scale(N, -1.0));
			}
			npt++;
			if (fabs(sum - 1.0) > emax) emax = fabs(sum - 1.0);
		}
	}
	bad = (emax > 1e-6);
	printf("shadow : visible faces sum to 1           %d points, max error %.2e -> %s\n", npt, emax, bad ? "NG" : "OK");
	free(p->occ);
	free(p->panel);
	free(p);
	return bad;
}
