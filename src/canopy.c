/*
canopy.c

群落の散乱光をキャビティへ戻す (衝突源 + 層別のカラム)。

■ なぜ書き直したか
v1 の群落は「減衰のみ」で、葉が反射・透過した光を捨てていた。捨てた分は
エネルギー収支の残りとして `absorbed by canopy` に計上されるので収支は
帳尻が合うが、物理的には過大な吸収であり、群落下部の PPFD と R:FR、
白い反射壁の効きを系統的に過小評価する。

■ 二重計上をどう避けるか (ここが要)
v1 の減衰係数 μ = G a √(1-ω) の √(1-ω) は「素の遮断率」ではない。
後方散乱比 β = 1/2 の二流方程式

    dF↓/dτ = -(1-ω+ωβ) F↓ + ωβ F↑
   -dF↑/dτ = -(1-ω+ωβ) F↑ + ωβ F↓        (τ = 素の遮断の光学深さ)

の減衰固有値が u = √(a² - s²) = √((1-ω/2)² - (ω/2)²) = √(1-ω) であって、
すでに前方散乱を含んだ「総流束の減衰」を表している。したがって
「μ を据え置いたまま遮断分の ω を散乱として戻す」と実効消散がもう一度
√(1-ω) 倍だけ弱くなり、二重計上になる。

本実装の回避は構造的である :

  (1) 非衝突ビームの減衰は **素の遮断 k = G a** だけを使う (√(1-ω) は
      ビーム側に一切現れない。k は波長によらない)。
  (2) ビームから取り除いた流束はその場の層に預け、(1-ω) を吸収へ、
      ω を拡散場の湧き出しへ配る (取り除いた量 = 吸収 + 湧き出しは恒等式)。
  (3) 拡散場をカラムで解く。√(1-ω) にあたる減衰の弱まりは、解の性質として
      **出力側に** だけ現れる。

■ カラムの解き方 (向きを 2 つに分けた流束 + 層内の等方散乱)
葉で散乱した光は等方に出るので、深さ τ (= G a z) から面へ抜ける割合は
E₂(τ)/2 (E₂ は指数積分) である。各半球の放射輝度を一様とみなす二流では
これが exp(-2τ)/2 になり、浅い所で散乱した光が抜けすぎ、厚い群落では
抜けなさすぎる : 真上からの光の 1 回散乱の反射は二流が 1/3、厳密には
1 - ln 2 = 0.307 で、黒い壁のチャンバで群落の上へ返る光が光子追跡より
8〜14% 明るかった。

そこで片側の半球を double-Gauss の CANOPY_NQ = 2 方向 μ_q (重み w_q) に分け、
向きごとの流束を層ごとに exp(-k Δz/μ_q) で減衰させる。葉で受けた光は
層の中に一様な等方湧き出しになる (層内で受け直す分は等比級数で足す)。
湧き出し 1 が片側の向き q へ抜ける割合は

    e_q = (w_q/2) (1 - exp(-x_q)) / x_q,    x_q = k Δz / μ_q

で、残りは同じ層で受け止められる。受けた量・抜けた量・残りの和は代数的に
1 なので、ω によらず収支は閉じる。E₂(τ) は Σ w_q exp(-τ/μ_q) になり、
1 回散乱の反射は 0.3077。自己検査は半無限の群落の反射率を Chandrasekhar の
H 関数の厳密解 1 - √(1-ω) H(1) と比べる。

■ 1 次元近似の限界 (README にも明記)
拡散場は水平一様な 1 本のカラムとして解く。群落自体が水平一様
(canopy キーは x-y の広がりを持たない) で、散乱光は空間的に滑らかな
補正項なのでこの近似は妥当。横方向は、群落の高さ範囲にある側壁へ当たる分
(canopy_sides) と通路に面したベッドの側面から出る分 (spread_faces) を、
カラムの平均の流束で数える (側面に沿った明暗は表現しない)。
*/

#include "ppfd.h"

/* 片側の半球の向き (0..1 の 2 点 Gauss-Legendre)。湧き出しの重み w、一様な放射輝度の流束の割合 2wμ */
static const double canopy_mu[CANOPY_NQ] = { 0.21132486540518712, 0.78867513459481288 };
static const double canopy_wq[CANOPY_NQ] = { 0.5, 0.5 };

/*
群落の側面から逃げる光の、一様な放射輝度 (側面の放射照度 = φ/4、φ は平均の全方向
流束) に対する比。x = k a (a = 床面積 / 側面の長さ)。

散乱光は側面から戻ってこない (壁で反射した光は壁のパッチが別に運ぶ) ので、側面の
近くの光は外へ向かう向きに偏り、φ/4 より多く逃げる。いっぽう厚い群落では側面の
近くだけ薄くなり、平均の φ で数えると多すぎる。幅 2a の板に一様な湧き出しを置いた
拡散方程式 (外挿距離 β = 0.7104/k、κ² = 3 (1-ω)) の解

    4J/φ = (4/3) κ T / (1 + β κ T - T/(κ x)),   T = tanh(κ x)

(ω = 1 で 4/(3β + x)) に、拡散近似の成り立たない薄い板の補正を掛ける。板の積分方程式の
厳密解と x = 0.25〜10、ω = 0〜1 で 4% 以内で合う (selftest)。
*/
static double side_ratio(double x, double omega)
{
	const double beta = 0.7104;
	const double kp = sqrt(3.0 * (1.0 - omega));
	const double thin = 1.0 - (0.4 / (1.0 + (2.3 * x) + (0.6 * x * x)));

	if (kp * x < 1e-3) return (4.0 * thin) / ((3.0 * beta) + x);
	{
		const double t = tanh(kp * x);
		return ((4.0 / 3.0) * kp * t * thin) / (1.0 + (beta * kp * t) - (t / (kp * x)));
	}
}

/*
カラムの解き方の自己検証 (oppfd --selftest)。

幾何にも入力にも依存しないので、3 OS の CI で同じ値が出なければならない。
macOS (Apple Silicon) だけ FMA の有無で結果が変わった実例があるため、この種の
性質は CI で常時縛る。戻り値 = 失敗数。
*/
static int st_chk(const char *lbl, double a, double e, double tol)
{
	const double d = (e != 0.0) ? fabs((a - e) / e) : fabs(a - e);
	const int ok = (d <= tol);

	printf("%-40s %.17g vs %.17g -> %s (%.2e)\n", lbl, a, e, ok ? "OK" : "NG", d);
	return ok ? 0 : 1;
}

/* 等方散乱の H 関数 (Chandrasekhar) の H(1)。1/H(μ) = √(1-ω) + (ω/2) ∫ μ' H(μ')/(μ+μ') dμ' */
static double h_function1(double omega)
{
	/* μ' = v² と置いた中点則 (端の √ 型の振る舞いを均す) */
	enum { NH = 400 };
	double *H = (double *)xmalloc((size_t)NH * sizeof(double));
	const double u = sqrt(1.0 - omega);
	double h1 = 1.0;
	int    it, i, j;

	for (i = 0; i < NH; i++) H[i] = 1.0;
	for (it = 0; it < 200; it++) {
		double d = 0.0;
		for (i = 0; i <= NH; i++) {
			const double v = (i + 0.5) / NH;
			const double mu = (i < NH) ? (v * v) : 1.0;
			double g = 0.0, hn;
			for (j = 0; j < NH; j++) {
				const double vj = (j + 0.5) / NH, mj = vj * vj;
				g += (mj * H[j] / (mu + mj)) * (2.0 * vj / NH);
			}
			hn = 1.0 / (u + (0.5 * omega * g));
			if (i == NH) {
				h1 = hn;
			}
			else {
				if (fabs(hn - H[i]) > d) d = fabs(hn - H[i]);
				H[i] = hn;
			}
		}
		if (d < 1e-13) break;
	}
	free(H);
	return h1;
}

int canopy_selftest(void)
{
	const double z0[CANOPY_NQ] = { 0.0 };
	int    bad = 0;

	printf("=== canopy column self test ===\n");

	/*
	カラムの解き方 (adding sweep) : 対称な湧き出しなら上下の流出は等しい、
	完全反射の境界 (crbot = 1) は「鏡映して 2 倍にしたカラム」と等しい。
	吸収を残差で数えるので収支の判定では見えない (以前の Sb の余分な
	(1 + R Rb) はこれで見つかった)。
	*/
	{
		ppfd_t   q;
		cslab_t  sl[1];
		double   rt[1] = { 0.0 }, rb[1] = { 0.0 };
		double   Q[400], fdn[401], fup[401], qt[CANOPY_NQ], qb[CANOPY_NQ];
		double   et, eb, ab, et2, ab2;
		int      m, i;

		memset(&q, 0, sizeof(q));
		memset(sl, 0, sizeof(sl));
		sl[0].ztop = 1.0;
		sl[0].zbot = 0.0;
		sl[0].k0 = 0.5;
		sl[0].a = 3.0;
		q.slab = sl;
		q.nslab = 1;
		q.crtop = rt;
		q.crbot = rb;

		/* 対称な湧き出し (8 層) */
		q.canopy.nlayer = 8;
		for (m = 0; m < 8; m++) Q[m] = 1.0 + (0.3 * ((m < 4) ? m : (7 - m)));
		canopy_column(&q, 0, 0.6, Q, z0, z0, fdn, fup, qt, qb, &ab, NULL);
		et = fup[0];
		eb = fdn[q.canopy.nlayer];
		bad += st_chk("column : symmetric source -> top = bottom", et, eb, 1e-13);

		/* 完全反射の下端 (4 層) = 鏡映した 8 層のカラム (厚さも 2 倍) */
		q.canopy.nlayer = 4;
		sl[0].ztop = 0.5;
		rb[0] = 1.0;
		for (m = 0; m < 4; m++) Q[m] = 1.0 + (0.5 * m);
		canopy_column(&q, 0, 0.6, Q, z0, z0, fdn, fup, qt, qb, &ab, NULL);
		et = fup[0];
		eb = fdn[q.canopy.nlayer];
		q.canopy.nlayer = 8;
		sl[0].ztop = 1.0;
		rb[0] = 0.0;
		for (m = 0; m < 4; m++) Q[7 - m] = Q[m];
		canopy_column(&q, 0, 0.6, Q, z0, z0, fdn, fup, qt, qb, &ab2, NULL);
		et2 = fup[0];
		bad += st_chk("column : mirror boundary == doubled (top)", et, et2, 1e-13);
		bad += st_chk("column : mirror boundary == doubled (abs)", 2.0 * ab, ab2, 1e-12);

		/* 側壁へ逃げる分 : 湧き出し = 上下の流出 + 葉の吸収 + 側壁 */
		{
			double side[16], qs = 0.0, ss = 0.0;
			sl[0].gside = 0.8;
			canopy_column(&q, 0, 0.6, Q, z0, z0, fdn, fup, qt, qb, &ab, side);
			et = fup[0];
			eb = fdn[q.canopy.nlayer];
			for (m = 0; m < 8; m++) {
				qs += Q[m];
				ss += side[m];
			}
			bad += st_chk("column : top + bottom + leaves + sides = source", et + eb + ab + ss, qs, 1e-12);
			canopy_column(&q, 0, 1.0, Q, z0, z0, fdn, fup, qt, qb, &ab, side);
			et = fup[0];
			eb = fdn[q.canopy.nlayer];
			for (m = 0, ss = 0.0; m < 8; m++) ss += side[m];
			bad += st_chk("column : white leaves, all to top/bottom/sides", et + eb + ss, qs, 1e-12);
			sl[0].gside = 0.0;
		}

		/* 散乱しない葉 : 向きごとに exp(-τ/μ) で減るだけで、上へは何も返らない */
		{
			double in[CANOPY_NQ], e = 0.0;
			q.canopy.nlayer = 8;
			for (m = 0; m < 8; m++) Q[m] = 0.0;
			for (i = 0; i < CANOPY_NQ; i++) in[i] = 0.0;
			in[CANOPY_NQ - 1] = 1.0;
			canopy_column(&q, 0, 0.0, Q, in, z0, fdn, fup, qt, qb, &ab, NULL);
			e = exp(-1.5 / canopy_mu[CANOPY_NQ - 1]);
			bad += st_chk("column : omega=0 transmits exp(-tau/mu)", fdn[8], e, 1e-12);
			bad += st_chk("column : omega=0 reflects nothing", fup[0], 0.0, 0.0);
			bad += st_chk("column : omega=0 absorbs the rest", ab, 1.0 - e, 1e-12);
		}

		/* 側面から逃げる光 : 幅 2a の板 (等方散乱) の積分方程式を 400 層で解いた値 */
		{
			static const double sx[4] = { 0.25, 1.0, 3.0, 10.0 }, sw[4] = { 0.0, 0.6, 0.95, 1.0 };
			static const double sr[4][4] = { { 1.256, 1.251, 1.248, 1.248 }, { 1.228, 1.186, 1.152, 1.146 },
				{ 1.090, 0.963, 0.797, 0.757 }, { 1.026, 0.848, 0.505, 0.329 } };
			int j;
			for (i = 0; i < 4; i++) {
				for (j = 0; j < 4; j++) {
					bad += st_chk("column : side leakage of a scattering slab", side_ratio(sx[i], sw[j]), sr[i][j], 4e-2);
				}
			}
		}

		/* 厚い群落に真上から入る光の反射率 = 1 - √(1-ω) H(1) (等方散乱の厳密解) */
		q.canopy.nlayer = 400;
		sl[0].a = 80.0;                         /* 光学厚さ 40、1 層 0.1 */
		for (i = 1; i <= 4; i++) {
			const double om = 0.2 * i;
			for (m = 0; m < 400; m++) Q[m] = om * (exp(-0.1 * m) - exp(-0.1 * (m + 1)));
			canopy_column(&q, 0, om, Q, z0, z0, fdn, fup, qt, qb, &ab, NULL);
			bad += st_chk("column : deep canopy albedo = 1 - sqrt(1-w) H(1)", fup[0],
				1.0 - (sqrt(1.0 - om) * h_function1(om)), 1e-2);
		}
	}

	printf("%s (%d failures)\n", bad ? "*** canopy self test FAILED" : "canopy self test passed", bad);
	return bad;
}

/* 葉の散乱係数 ω = ρ + τ (クランプはここ 1 箇所に集約する) */
/* スラブ js の葉の散乱係数 (段ごとに葉材料が違うとき。散乱モデルのみ) */
double canopy_omega_slab(const ppfd_t *p, int js, int il)
{
	const pmat_t *m = &p->mat[p->slab[js].imat];
	double omega = m->rho[il] + m->tau[il];

	if (omega < 0.0) omega = 0.0;
	if (omega > 1.0) omega = 1.0;
	return omega;
}

double canopy_omega(const ppfd_t *p, int il)
{
	const pmat_t *m = &p->mat[p->canopy.imat];
	double omega = m->rho[il] + m->tau[il];

	if (omega < 0.0) omega = 0.0;
	if (omega > 1.0) omega = 1.0;
	return omega;
}

/*
群落の消散係数 [1/m]。
散乱モデルが有効なら素の遮断 k = G a (波長非依存)、
無効なら従来どおり Goudriaan 補正込みの G a √(1-ω)。
*/
double canopy_kext(const ppfd_t *p, int il)
{
	const canopy_t *c = &p->canopy;

	if (!c->on) return 0.0;
	if (c->scatter) return c->k0 * c->a;
	return c->k0 * sqrt(1.0 - canopy_omega(p, il)) * c->a;
}

/*
線分 a→b が層 g を通る長さ [m] を seg[0..cnl-1] に入れる。層の通し番号は
スラブ j (上から) の層 m (上から) で g = j * nlayer + m なので、g が増える
向きが z の下向き。散乱モデルでないときはスラブ 0 の層だけ。群落スラブの
外にある部分は無視する。戻り値 = スラブ内の全長 [m]。
*/
double canopy_segments(const ppfd_t *p, vec3_t a, vec3_t b, double *seg)
{
	const canopy_t *c = &p->canopy;
	const vec3_t d = v_sub(b, a);
	const double len = v_norm(d);
	const int ns = (c->scatter && (p->nslab > 0)) ? p->nslab : 1;
	const int nl = c->nlayer;
	double total = 0.0;
	int    m, j;

	for (m = 0; m < ns * nl; m++) seg[m] = 0.0;
	if (!c->on || (len < EPS)) return 0.0;

	for (j = 0; j < ns; j++) {
		const double ztop = (p->nslab > 0) ? p->slab[j].ztop : c->ztop;
		const double zbot = (p->nslab > 0) ? p->slab[j].zbot : c->zbot;
		const double dz = ztop - zbot;
		double *sj = &seg[(size_t)j * nl];

		if (fabs(d.z) < (EPS * (len + 1.0))) {
			/* ほぼ水平な線分 : 1 つの層に丸ごと入る */
			if ((a.z < zbot) || (a.z > ztop)) continue;
			m = (int)(((ztop - a.z) / dz) * nl);
			if (m < 0) m = 0;
			if (m > nl - 1) m = nl - 1;
			sj[m] = len;
			return len;
		}

		/* 層 m は z ∈ [ztop - (m+1)h, ztop - m h] (m = 0 が最上層) */
		for (m = 0; m < nl; m++) {
			const double h = dz / nl;
			const double zhi = ztop - (m * h);
			const double zlo = ztop - ((m + 1) * h);
			double t0 = (zlo - a.z) / d.z;
			double t1 = (zhi - a.z) / d.z;
			double lo = (t0 < t1) ? t0 : t1;
			double hi = (t0 < t1) ? t1 : t0;
			if (lo < 0.0) lo = 0.0;
			if (hi > 1.0) hi = 1.0;
			if (hi <= lo) continue;
			sj[m] = (hi - lo) * len;
			total += sj[m];
		}
	}
	return total;
}

/*
線分 a→b に沿って単位放射束が層ごとに落とす「遮断割合」を dep[] に加算する。
w は光線が運ぶ重み (放射束 [W] など)。

    dep[g] += w * exp(-Σ_{前の層} k s) * (1 - exp(-k_g Δs_g))

k_g = G_j a_j (層 g が属するスラブ j の素の遮断) は波長によらないので、
この係数は分光ループの外で 1 回だけ作れる。
Σ_g dep[g] + w exp(-Σ k s) = w が望遠鏡和で厳密に成り立つ。
光線は z について単調なので、通る順は g の昇順 (下向き) か降順 (上向き)。
戻り値 = 全経路の透過率。
*/
static double deposit_straight(const ppfd_t *p, vec3_t a, vec3_t b, double w, double *dep, double *seg)
{
	const canopy_t *c = &p->canopy;
	const int ns = (c->scatter && (p->nslab > 0)) ? p->nslab : 1;
	const int nl = c->nlayer;
	double tr = 1.0;
	int    g;

	if (canopy_segments(p, a, b, seg) <= 0.0) return 1.0;

	/* a に近い層から順に処理する (光線の向きで層の順序が変わる) */
	if (b.z <= a.z) {
		for (g = 0; g < ns * nl; g++) {
			const cslab_t *sl = &p->slab[g / nl];
			const double k = (p->nslab > 0) ? (sl->k0 * sl->a) : (c->k0 * c->a);
			const double e = exp(-k * seg[g]);
			dep[g] += w * tr * (1.0 - e);
			tr *= e;
		}
	}
	else {
		for (g = (ns * nl) - 1; g >= 0; g--) {
			const cslab_t *sl = &p->slab[g / nl];
			const double k = (p->nslab > 0) ? (sl->k0 * sl->a) : (c->k0 * c->a);
			const double e = exp(-k * seg[g]);
			dep[g] += w * tr * (1.0 - e);
			tr *= e;
		}
	}
	return tr;
}

/*
床・天井が鏡面のとき、箱の外へ出る線分は鏡像への直線 (展開した経路)。
実経路は z = k Lz の平面で折り返すたびに層を通る順序が入れ替わる (下りの
あとに上り) ので、線分をその平面で区切り、区間ごとに z を三角波 fold_z で
実チャンバへ戻してから、経路に沿った順に預ける (透過率は区間をまたいで
掛け継ぐ)。鏡映は弧長を保ち、各区間の中で実経路の z は単調なので、これで
展開しない実経路を 1 本ずつたどったのと同じ預け入れになる。
床・天井が鏡面でない、または線分が箱の中に収まるなら従来どおり 1 区間。
*/
/*
栽培ベッド (範囲を限ったスラブ) があるときの預け入れ。光線は横にも動くので、
層の順序は z だけでは決まらない (ベッド A の上の層を抜けて通路を横切り、
ベッド B の下の層へ入る、など)。そこでスラブ・層・(鏡面の軸の) 複製ごとに
光線が箱の中にある区間 [t0, t1] を集め、t の順に並べて透過率を掛け継ぐ。
区間どうしは空間的に重ならないので順序は一意。
*/
#define BED_MAXSEG 2048
/* 範囲 [c0, c1] の、展開した空間の k 番目の複製での範囲 */
static void copy_range(double L, int k, double c0, double c1, double *lo, double *hi)
{
	const double u = spec_axis_map(c0, L, k), v = spec_axis_map(c1, L, k);
	*lo = (u < v) ? u : v;
	*hi = (u < v) ? v : u;
}

/* 区間 [ta, tb] を 1 軸の範囲 [lo, hi] で切る。戻り値 0 : 残らない (canopy_box_intervals と同じ式) */
static int clip_axis(double a, double d, double len, double lo, double hi, double *ta, double *tb)
{
	double s0, s1;

	if (fabs(d) < (EPS * (len + 1.0))) return (a >= lo) && (a < hi);   /* 軸に平行 : 半開区間 [lo, hi) */
	s0 = (lo - a) / d;
	s1 = (hi - a) / d;
	if (s0 > s1) { const double t = s0; s0 = s1; s1 = t; }
	if (s0 > *ta) *ta = s0;
	if (s1 < *tb) *tb = s1;
	return *tb > *ta;
}

/* 線分 (始点 a、向き d) が、箱の複製 k を余裕 pad だけ広げたものを通るか (外れる箱を先に除くため) */
static int crosses_copy(const double *L, const int *k, double x0, double x1, double y0, double y1, double z0, double z1,
                        const double *a, const double *d, double len, double pad)
{
	const double c0[3] = { x0, y0, z0 }, c1[3] = { x1, y1, z1 };
	double lo, hi, ta = 0.0, tb = 1.0;
	int    i;

	for (i = 0; i < 3; i++) {
		copy_range(L[i], k[i], c0[i], c1[i], &lo, &hi);
		if (((a[i] < lo - pad) && (a[i] + d[i] < lo - pad)) || ((a[i] > hi + pad) && (a[i] + d[i] > hi + pad))) return 0;
	}
	for (i = 0; i < 3; i++) {
		copy_range(L[i], k[i], c0[i], c1[i], &lo, &hi);
		if (!clip_axis(a[i], d[i], len, lo - pad, hi + pad, &ta, &tb)) return 0;
	}
	return 1;
}

static double deposit_beds(const ppfd_t *p, vec3_t a, vec3_t b, double w, double *dep)
{
	const canopy_t *c = &p->canopy;
	const int nl = c->nlayer;
	const double len = v_norm(v_sub(b, a));
	double t0[BED_MAXSEG], t1[BED_MAXSEG], tr = 1.0;
	int    gi[BED_MAXSEG];
	int    n = 0, j, m, i, k;
	const double pad = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const double L[3] = { p->Lx, p->Ly, p->Lz };
	const double ac[3] = { a.x, a.y, a.z }, bc[3] = { b.x, b.y, b.z };
	const double dc[3] = { b.x - a.x, b.y - a.y, b.z - a.z };
	int    klo[3], khi[3], kc[3], nrep;

	if (len <= 0.0) return 1.0;
	/* 直線が通りうる複製の番号 (box_path と同じ。鏡面の無い軸は 0 だけ) */
	for (i = 0; i < 3; i++) {
		klo[i] = khi[i] = 0;
		if (((p->mat[p->wallmat[2 * i]].rhos > 0.0) || (p->mat[p->wallmat[(2 * i) + 1]].rhos > 0.0)) && (L[i] > 0.0)) {
			const int ka = (int)floor(ac[i] / L[i]), kb = (int)floor(bc[i] / L[i]);
			klo[i] = (ka < kb) ? ka : kb;
			khi[i] = (ka < kb) ? kb : ka;
		}
	}
	nrep = (khi[0] - klo[0] + 1) * (khi[1] - klo[1] + 1) * (khi[2] - klo[2] + 1);
	for (kc[0] = klo[0]; kc[0] <= khi[0]; kc[0]++)
	for (kc[1] = klo[1]; kc[1] <= khi[1]; kc[1]++)
	for (kc[2] = klo[2]; kc[2] <= khi[2]; kc[2]++) {
		/* 直線が通らない複製 (番号の箱の隅の方) は丸ごと飛ばす */
		if ((nrep > 1) && !crosses_copy(L, kc, 0.0, L[0], 0.0, L[1], 0.0, L[2], ac, dc, len, pad)) continue;
		for (j = 0; j < p->nslab; j++) {
			const cslab_t *sl = &p->slab[j];
			const double h = (sl->ztop - sl->zbot) / nl;
			double lo[2], hi[2], ta = 0.0, tb = 1.0, za, zb;
			int    ok = 1;

			/*
			外れる箱と層を先に除く (結果は変えない : 残った層は同じ式で測る)。箱は
			丸めの分だけ広げて調べる。leafdiv で割った組は、割る前の箱を外れれば
			組ごと飛ばす。
			*/
			if ((sl->gn > 1) && !crosses_copy(L, kc, sl->gx0, sl->gx1, sl->gy0, sl->gy1, sl->zbot, sl->ztop, ac, dc, len, pad)) {
				j += sl->gn - 1;
				continue;
			}
			/* x と y の区間は層によらないので、スラブごとに 1 度だけ求める */
			copy_range(L[0], kc[0], sl->x0, sl->x1, &lo[0], &hi[0]);
			copy_range(L[1], kc[1], sl->y0, sl->y1, &lo[1], &hi[1]);
			for (i = 0; i < 2; i++) {
				if (((ac[i] < lo[i] - pad) && (bc[i] < lo[i] - pad)) || ((ac[i] > hi[i] + pad) && (bc[i] > hi[i] + pad))) ok = 0;
			}
			for (i = 0; (i < 2) && ok; i++) ok = clip_axis(ac[i], dc[i], len, lo[i], hi[i], &ta, &tb);
			if (!ok) continue;
			za = a.z + (dc[2] * ta);
			zb = a.z + (dc[2] * tb);
			if (za > zb) { const double t = za; za = zb; zb = t; }
			for (m = 0; (m < nl) && (n < BED_MAXSEG); m++) {
				double z0, z1, u0 = ta, u1 = tb;
				copy_range(L[2], kc[2], sl->ztop - ((m + 1) * h), sl->ztop - (m * h), &z0, &z1);
				if ((z1 < za - pad) || (z0 > zb + pad)) continue;
				if (!clip_axis(a.z, dc[2], len, z0, z1, &u0, &u1)) continue;
				t0[n] = u0;
				t1[n] = u1;
				gi[n] = (j * nl) + m;
				n++;
			}
		}
	}
	/* t0 の昇順 (挿入ソート。区間の数は普通は数個) */
	for (i = 1; i < n; i++) {
		const double s0 = t0[i], s1 = t1[i];
		const int    g = gi[i];
		k = i - 1;
		while ((k >= 0) && (t0[k] > s0)) {
			t0[k + 1] = t0[k];
			t1[k + 1] = t1[k];
			gi[k + 1] = gi[k];
			k--;
		}
		t0[k + 1] = s0;
		t1[k + 1] = s1;
		gi[k + 1] = g;
	}
	for (i = 0; i < n; i++) {
		const cslab_t *sl = &p->slab[gi[i] / nl];
		const double e = exp(-(sl->k0 * sl->a) * ((t1[i] - t0[i]) * len));
		dep[gi[i]] += w * tr * (1.0 - e);
		tr *= e;
	}
	return tr;
}

double canopy_deposit(const ppfd_t *p, vec3_t a, vec3_t b, double w, double *dep, double *seg)
{
	const int zmir = (p->mat[p->wallmat[4]].rhos > 0.0) || (p->mat[p->wallmat[5]].rhos > 0.0);
	const vec3_t d = v_sub(b, a);
	double tcut[66];
	double tr = 1.0;
	int    nc = 0, k, k0, k1, i;

	if (p->cbeds) return deposit_beds(p, a, b, w, dep);   /* 鏡面の複製ごとの箱と照合する */
	if (!zmir || ((a.z >= 0.0) && (a.z <= p->Lz) && (b.z >= 0.0) && (b.z <= p->Lz))) {
		return deposit_straight(p, a, b, w, dep, seg);
	}

	/* 折り返しの平面 z = k Lz で区切る (区間の端の t を昇順に並べる) */
	tcut[nc++] = 0.0;
	if (fabs(d.z) > 0.0) {
		const double zlo = (a.z < b.z) ? a.z : b.z;
		const double zhi = (a.z < b.z) ? b.z : a.z;
		k0 = (int)floor(zlo / p->Lz) + 1;
		k1 = (int)ceil(zhi / p->Lz) - 1;
		for (k = k0; (k <= k1) && (nc < 65); k++) {
			const double t = ((k * p->Lz) - a.z) / d.z;
			if ((t > 0.0) && (t < 1.0)) tcut[nc++] = t;
		}
		/* d.z < 0 なら t は降順に積まれているので並べ直す (挿入ソート) */
		for (i = 1; i < nc; i++) {
			const double t = tcut[i];
			int j = i - 1;
			while ((j >= 0) && (tcut[j] > t)) { tcut[j + 1] = tcut[j]; j--; }
			tcut[j + 1] = t;
		}
	}
	tcut[nc++] = 1.0;

	for (i = 0; i + 1 < nc; i++) {
		const vec3_t u = v_add(a, v_scale(d, tcut[i]));
		const vec3_t v = v_add(a, v_scale(d, tcut[i + 1]));
		const vec3_t ur = v_make(u.x, u.y, fold_z(p, u.z));
		const vec3_t vr = v_make(v.x, v.y, fold_z(p, v.z));
		tr *= deposit_straight(p, ur, vr, w * tr, dep, seg);
	}
	return tr;
}

/*
2 点則で持った経路長 pl = (s1, s2, w1) の透過率 (canopy_plen を参照)。
s2 = 0 なら群落を通らない (減衰なし)。
*/
double plen_trans(const float *pl, double k)
{
	const double w1 = pl[2];

	if (pl[1] <= 0.0f) return 1.0;
	if (w1 >= 1.0) return exp(-k * pl[0]);
	return (w1 * exp(-k * pl[0])) + ((1.0 - w1) * exp(-k * pl[1]));
}

/* スラブ j の上面 (istop = 1) / 下面 (istop = 0) の矩形 */
static void canopy_plane(const ppfd_t *p, int j, int istop, vec3_t *poly)
{
	const cslab_t *sl = &p->slab[j];
	const double z = istop ? sl->ztop : sl->zbot;

	/* 断面全体なら x0 = 0, x1 = Lx (従来の矩形とビット一致) */
	poly[0] = v_make(sl->x0, sl->y0, z);
	poly[1] = v_make(sl->x1, sl->y0, z);
	poly[2] = v_make(sl->x1, sl->y1, z);
	poly[3] = v_make(sl->x0, sl->y1, z);
}

static void canopy_sides(ppfd_t *p, const strans_t *tr, int nt);
static void make_exchange(ppfd_t *p, double eps);

/* スラブの床面積 (栽培ベッドならベッドの範囲) */
static double slab_area(const cslab_t *sl)
{
	return (sl->x1 - sl->x0) * (sl->y1 - sl->y0);
}

/*
群落スラブ sl の上面 (side = 1) / 下面 (side = 0) が乗っている面のパッチ q が、
面と重なる割合 (q の面積に対する比)。q が面と同一平面で向かい合っていなければ
0。q がベッドの範囲に丸ごと入るなら厳密に 1 (断面全体のスラブが床に乗る従来の
場合と 1 ビットも変わらない)。
*/
static double rest_frac(const patch_t *q, const cslab_t *sl, int side, double tol)
{
	const double zf = side ? sl->ztop : sl->zbot;
	const double nzw = side ? -1.0 : 1.0;
	double xmin = q->p[0].x, xmax = q->p[0].x, ymin = q->p[0].y, ymax = q->p[0].y;
	int    v;

	if ((fabs(q->n.z - nzw) > 1e-9) || (fabs(q->c.z - zf) > tol) || (q->area <= 0.0)) return 0.0;
	for (v = 1; v < 4; v++) {
		if (q->p[v].x < xmin) xmin = q->p[v].x;
		if (q->p[v].x > xmax) xmax = q->p[v].x;
		if (q->p[v].y < ymin) ymin = q->p[v].y;
		if (q->p[v].y > ymax) ymax = q->p[v].y;
	}
	if ((xmax <= sl->x0) || (xmin >= sl->x1) || (ymax <= sl->y0) || (ymin >= sl->y1)) return 0.0;
	if ((xmin >= sl->x0) && (xmax <= sl->x1) && (ymin >= sl->y0) && (ymax <= sl->y1)) return 1.0;
	return poly_rect_area(q->p, 4, sl->x0, sl->x1, sl->y0, sl->y1) / q->area;
}

/* 影を調べるときの群落の面の分割数。leafdiv で割った小さい面は壁の格子と同じ細かさで足りる */
static int face_div(const ppfd_t *p, double w, double L, int n)
{
	int k;
	if ((p->canopy.ndivx * p->canopy.ndivy) <= 1) return n;
	k = (int)ceil(((w * n) / L) - 1e-9);
	return (k < 2) ? 2 : ((k > n) ? n : k);
}

/*
群落の上面 / 下面 (またはその鏡像) の多角形 poly4 への、パッチ q からの
形態係数。半空間 gn·(x - gp) > 0 にある求積点だけが見る (gn が零ベクトル
なら判定しない)。
tn は面が鏡像のときの展開指数 (実在なら NULL)。

遮蔽物が無ければ従来どおり多角形 1 枚の閉形式。遮蔽物があるときは、
面を patchdiv の格子の小矩形に割って、小矩形ごとの閉形式の形態係数に
可視率 (vis_patch_patch) を掛けて足す。面は断面全体の大きな多角形なので、
ここで可視率を見ないと棚板の向こうのパッチにも群落の散乱光が届いてしまう
(断面いっぱいの棚板の上の測定面に光が漏れていた)。
*/
static double plane_ff(const ppfd_t *p, const patch_t *q, const vec3_t *poly4, vec3_t gp,
                       vec3_t gn, const vec3_t *g2, const int *tn)
{
	const vec3_t eu = v_sub(poly4[1], poly4[0]);
	const vec3_t ev = v_sub(poly4[3], poly4[0]);
	const int nu = face_div(p, v_norm(eu), p->Lx, p->ndivu), nv = face_div(p, v_norm(ev), p->Ly, p->ndivv);
	double f = 0.0;
	int    iu, iv, v;

	/*
	g2 (NULL でなければ g2[0] = 点, g2[1] = 法線) : 2 枚目の半空間。そちらに
	入る求積点 (隣のスラブより向こう) は見ないので差し引く。同じ求積点の
	部分和なので、向こうに丸ごと入るパッチは厳密に 0 になる。
	*/
	if (!occ_any(p)) {
		f = ff_patch_poly(q, poly4, 4, 4, gp, gn);
		if (g2 != NULL) f -= ff_patch_poly(q, poly4, 4, 4, g2[0], g2[1]);
		return (f > 0.0) ? f : 0.0;
	}

	for (iv = 0; iv < nv; iv++) {
		for (iu = 0; iu < nu; iu++) {
			patch_t sub;
			double  fs;
			sub.p[0] = v_add(poly4[0], v_add(v_scale(eu, (double)iu / nu), v_scale(ev, (double)iv / nv)));
			sub.p[1] = v_add(sub.p[0], v_scale(eu, 1.0 / nu));
			sub.p[2] = v_add(sub.p[1], v_scale(ev, 1.0 / nv));
			sub.p[3] = v_add(sub.p[0], v_scale(ev, 1.0 / nv));
			fs = ff_patch_poly(q, sub.p, 4, 4, gp, gn);
			if (g2 != NULL) fs -= ff_patch_poly(q, sub.p, 4, 4, g2[0], g2[1]);
			if (fs <= 0.0) continue;
			sub.n = gn;
			sub.c = v_make(0.0, 0.0, 0.0);
			for (v = 0; v < 4; v++) sub.c = v_add(sub.c, v_scale(sub.p[v], 0.25));
			sub.area = 0.0;
			sub.imat = 0;
			sub.iface = -1;
			f += fs * vis_patch_patch(p, q, &sub, tn, NULL);
		}
	}
	return f;
}

/*
測定面の点 x (法線 nz) から群落の上面 / 下面 (またはその鏡像) への形態係数。
遮蔽物があれば plane_ff と同じく小矩形ごとに可視率を掛ける。
*/
double canopy_plane_ff_point(const ppfd_t *p, vec3_t x, vec3_t nz, const vec3_t *poly4, const int *tn)
{
	const vec3_t eu = v_sub(poly4[1], poly4[0]);
	const vec3_t ev = v_sub(poly4[3], poly4[0]);
	const int nu = face_div(p, v_norm(eu), p->Lx, p->ndivu), nv = face_div(p, v_norm(ev), p->Ly, p->ndivv);
	double f = 0.0;
	int    iu, iv, v;

	if (!occ_any(p)) return ff_point_poly(x, nz, poly4, 4);

	for (iv = 0; iv < nv; iv++) {
		for (iu = 0; iu < nu; iu++) {
			patch_t sub;
			double  fs;
			sub.p[0] = v_add(poly4[0], v_add(v_scale(eu, (double)iu / nu), v_scale(ev, (double)iv / nv)));
			sub.p[1] = v_add(sub.p[0], v_scale(eu, 1.0 / nu));
			sub.p[2] = v_add(sub.p[1], v_scale(ev, 1.0 / nv));
			sub.p[3] = v_add(sub.p[0], v_scale(ev, 1.0 / nv));
			fs = ff_point_poly(x, nz, sub.p, 4);
			if (fs <= 0.0) continue;
			sub.n = v_make(0.0, 0.0, 0.0);
			sub.c = v_make(0.0, 0.0, 0.0);
			for (v = 0; v < 4; v++) sub.c = v_add(sub.c, v_scale(sub.p[v], 0.25));
			sub.area = 0.0;
			sub.imat = 0;
			sub.iface = -1;
			f += fs * vis_point_patch(p, x, nz, &sub, tn, NULL);
		}
	}
	return f;
}

/*
散乱モデルの前処理 (setup_ff のあと)。

  cffup[i] / cffdn[i] : パッチ i から群落上面 / 下面への形態係数。
      上面より上のパッチだけが上面を、下面より下のパッチだけが下面を見る。
      群落の高さ範囲に重心があるパッチ (埋没パッチ) はどちらとも交換しない
      — 1 次元カラム近似では横方向の輸送が定義されないため。数はログに出す。

      面から出た放射束が過不足なくパッチへ渡るよう Σ_i A_i F_i = A_c へ
      正規化する。正規化前の比 (1 が理想) を診断として出す。求積誤差と
      埋没パッチのぶんだけ 1 から外れるので、近似の強さがそのまま見える。

  cdepw[i][m] : パッチ i の放射発散度 1 単位あたり、層 m へ預けられる
      放射束 [m²]。A_i Σ_j F_ij (i→j の経路が層 m で落とす割合)。
      i→j の経路は setup_ff が透過率を作ったのと同じ標本 (canopy_pair_samples)
      で運ぶので、対ごとに「透過 + 各層への預け入れ = 1」が成り立つ。
      素の遮断 k = G a は波長によらないので、この係数は 1 回作れば足りる。

■ 側壁の鏡面との併用
側壁 (x/y 面) の鏡映は z を保つので、鏡像への直線の z プロファイルは
実経路のものと同じで、層への預け入れはそのまま展開した直線で測れる。
帳簿は「光線は止まった所で預ける」に揃える :

  - 鏡面のパッチ j に届いた光のうち、止まる (吸収または拡散反射) のは
    (1 - ρs_j) の分。ρs_j の分は j の鏡像を通る拡張形態係数の経路が
    展開した全経路で運び、預け入れもそちらで数える。そこで i → j の
    預け入れは (1 - ρs_j) 倍する (直接光の光線も同じ。direct.c)。
    鏡面が無ければ係数は厳密に 1。
  - 群落の上下面から出た放射も鏡面で折り返す : 面の鏡像への形態係数を
    Π ρs の重みで足す。面から出た放射束が過不足なく止まるよう
    Σ_i A_i (1 - ρs_i) Σ_t w_t F(i → T_t(面)) = A_c へ正規化する。
    鏡面が無ければ従来の Σ_i A_i F_i = A_c そのもの。

完全鏡面 (ρs = 1) ならこれは「鏡映した幾何を実在させた二重箱」の帳簿と
項ごとに一致する (鏡面のパッチは何も預けず、鏡像経路が全経路を運ぶ)。
床・天井の鏡面は層の順序を入れ替える (預け入れの順序が折り返す) ので
併用させない (入力段で弾く)。
*/
void canopy_setup(ppfd_t *p)
{
	char *bur;                              /* 数えたパッチの印 */
	const canopy_t *c = &p->canopy;
	const int n = p->npatch;
	const int nsl = p->nslab;
	const int nl = nsl * c->nlayer;          /* 全スラブの層の通し数 */
	strans_t *tr;
	int    nt;
	int    i, m, js;

	p->cnl   = nl;
	p->carea = p->Lx * p->Ly;
	p->cffup = (double *)xcalloc((size_t)nsl * n, sizeof(double));
	p->cffdn = (double *)xcalloc((size_t)nsl * n, sizeof(double));
	p->cdepw = (double *)xcalloc((size_t)n * nl, sizeof(double));
	p->cdep  = (double *)xcalloc((size_t)nl * p->nlam, sizeof(double));
	p->cfdn  = (double *)xcalloc((size_t)nsl * (c->nlayer + 1) * p->nlam, sizeof(double));
	p->cfup  = (double *)xcalloc((size_t)nsl * (c->nlayer + 1) * p->nlam, sizeof(double));
	p->cbtop = (double *)xcalloc((size_t)nsl * p->nlam, sizeof(double));
	p->cbbot = (double *)xcalloc((size_t)nsl * p->nlam, sizeof(double));
	p->cabs  = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	p->cnorm_up = (double *)xcalloc((size_t)nsl, sizeof(double));
	p->cnorm_dn = (double *)xcalloc((size_t)nsl, sizeof(double));
	p->cqtop = (double *)xcalloc((size_t)nsl * p->nlam * CANOPY_NQ, sizeof(double));
	p->cqbot = (double *)xcalloc((size_t)nsl * p->nlam * CANOPY_NQ, sizeof(double));
	p->crtop = (double *)xcalloc((size_t)nsl, sizeof(double));
	p->crbot = (double *)xcalloc((size_t)nsl, sizeof(double));
	p->cxup  = (double *)xcalloc((size_t)nsl, sizeof(double));
	p->cxdn  = (double *)xcalloc((size_t)nsl, sizeof(double));

	tr = (strans_t *)xmalloc((size_t)MAXSPECT * sizeof(strans_t));
	nt = spec_transforms(p, tr, MAXSPECT);

	/*
	段 (tier) の隣接 : 面どうしで拡散光をやりとりするのは、隣り合う段が
	どちらも断面全体のスラブ 1 枚のときだけ (cnup / cndn)。栽培ベッドの段は
	隣の段との間に棚板がある (入力段で要求) のでやりとりは 0。
	*/
	p->cnup = (int *)xmalloc((size_t)nsl * sizeof(int));
	p->cndn = (int *)xmalloc((size_t)nsl * sizeof(int));
	p->cbeds = 0;
	for (js = 0; js < nsl; js++) {
		int k, cnt = 0;
		p->cnup[js] = -1;
		p->cndn[js] = -1;
		for (k = 0; k < nsl; k++) {
			if (p->slab[k].tier == p->slab[js].tier) cnt++;
		}
		if ((cnt > 1) || !p->slab[js].full) p->cbeds = 1;
	}
	for (js = 0; (js < nsl) && !p->cfree; js++) {
		int k;
		for (k = 0; k < nsl; k++) {
			const int single_js = p->slab[js].full, single_k = p->slab[k].full;
			if (!single_js || !single_k) continue;
			if (p->slab[k].tier == p->slab[js].tier - 1) p->cnup[js] = k;
			if (p->slab[k].tier == p->slab[js].tier + 1) p->cndn[js] = k;
		}
	}

	canopy_sides(p, tr, nt);        /* 光線の預け入れに cbeds を使うのでここで */

	/*
	隣り合うスラブの向かい合う面どうしの交換 (棚板が無い多段)。スラブ js の
	下面から出た放射のうち、スラブ js+1 の上面へそのまま届く割合 (側壁の
	鏡面で折り返す経路も)。面積が等しいので逆向きも同じ値。2 つの面の間に
	あるパッチ (すき間の側壁など) と遮蔽物は形態係数と可視率で効く。面が
	接していれば 1。届いた光は相手のカラムの境界からの拡散入射になる。
	*/
	for (js = 0; js < nsl; js++) {
		const double tol = 1e-9 * p->Lz;
		const vec3_t zero = v_make(0.0, 0.0, 0.0);
		const int jd = p->cndn[js];
		const double ac = slab_area(&p->slab[js]);
		vec3_t pb[4], pt[4];
		double cx = 0.0;
		if (jd < 0) continue;
		canopy_plane(p, js, 0, pb);
		canopy_plane(p, jd, 1, pt);
		if (p->slab[js].restbot || p->slab[jd].resttop) {
			/* どちらかの面が棚板に乗っていれば、面は棚板の向こうを見ない */
			cx = 0.0;
		}
		else if (p->slab[js].zbot - p->slab[jd].ztop <= tol) {
			cx = 1.0;
		}
		else {
			const int nu = p->ndivu, nv = p->ndivv;
			const vec3_t eu = v_sub(pb[1], pb[0]);
			const vec3_t ev = v_sub(pb[3], pb[0]);
			int iu, iv, t, v;
			for (iv = 0; iv < nv; iv++) {
				for (iu = 0; iu < nu; iu++) {
					patch_t sub;
					sub.p[0] = v_add(pb[0], v_add(v_scale(eu, (double)iu / nu), v_scale(ev, (double)iv / nv)));
					sub.p[3] = v_add(sub.p[0], v_scale(eu, 1.0 / nu));
					sub.p[2] = v_add(sub.p[3], v_scale(ev, 1.0 / nv));
					sub.p[1] = v_add(sub.p[0], v_scale(ev, 1.0 / nv));
					sub.n = v_make(0.0, 0.0, -1.0);
					sub.c = v_make(0.0, 0.0, 0.0);
					for (v = 0; v < 4; v++) sub.c = v_add(sub.c, v_scale(sub.p[v], 0.25));
					sub.area = ac / (nu * nv);
					sub.imat = 0;
					sub.iface = -1;
					cx += (sub.area / ac) * plane_ff(p, &sub, pt, zero, zero, NULL, NULL);
					for (t = 0; t < nt; t++) {
						vec3_t im[4];
						if (tr[t].n[2] != 0) continue;
						for (v = 0; v < 4; v++) im[v] = spec_apply(p, &tr[t], pt[v]);
						cx += (sub.area / ac) * tr[t].w * plane_ff(p, &sub, im, zero, zero, NULL, tr[t].n);
					}
				}
			}
		}
		p->cxdn[js] = cx;           /* 正規化の前の値 (下で面ごとに縮める) */
		p->cxup[jd] = cx;
	}

	p->cnburied = 0;
	bur = (char *)xcalloc((size_t)n, 1);
	for (js = 0; js < nsl; js++) {
		const cslab_t *sl = &p->slab[js];
		double *fu = &p->cffup[(size_t)js * n];
		double *fd = &p->cffdn[(size_t)js * n];
		const vec3_t gup = v_make(0.0, 0.0, 1.0), gdn = v_make(0.0, 0.0, -1.0);
		const vec3_t zero = v_make(0.0, 0.0, 0.0);
		const double tol = 1e-9 * p->Lz;
		/*
		面が何かに乗っている (面と同一平面で向かい合うパッチが面を覆う : 床・
		天井・棚板の面・水平な板)。面から出る放射はそのパッチが重なりの割合で
		そのまま受け、面はほかのどこからも見えない (入力段で全部覆うことを
		確かめてある)。onwall は面がチャンバの壁に乗っている場合 (鏡面の
		床・天井なら ρs の分が同じ面へ戻る)。
		*/
		const int ontop = sl->resttop, onbot = sl->restbot;
		const int onwtop = (sl->ztop >= p->Lz - tol), onwbot = (sl->zbot <= tol);
		/*
		面を見るのは、隣のスラブの手前までのパッチ (向こうは隣のスラブの面が
		断面全体をふさぐ)。上面の向こう = 上のスラブの下面より上、下面の向こう
		= 下のスラブの上面より下。
		*/
		const double ac = slab_area(sl);
		int    hasup = 0, hasdn = 0, k;
		double zup = 0.0, zdn = 0.0;
		vec3_t gtop2[2], gbot2[2];
		vec3_t ptop[4], pbot[4];
		double sup = 0.0, sdn = 0.0, rtop = 0.0, rbot = 0.0;

		/* 上 / 下の段 (同じ段のベッドどうしは同じ高さなので互いの面を見ない) */
		for (k = 0; k < nsl; k++) {
			if (p->slab[k].tier == sl->tier - 1) { hasup = 1; zup = p->slab[k].zbot; }
			if (p->slab[k].tier == sl->tier + 1) { hasdn = 1; zdn = p->slab[k].ztop; }
		}
		gtop2[0] = v_make(0.0, 0.0, zup);
		gtop2[1] = gup;
		gbot2[0] = v_make(0.0, 0.0, zdn);
		gbot2[1] = gdn;
		canopy_plane(p, js, 1, ptop);
		canopy_plane(p, js, 0, pbot);
		for (i = 0; i < n; i++) {
			const patch_t *q = &p->patch[i];
			/* 止まる割合 (鏡面のパッチでは正反射の分は先へ運ばれる) */
			const double stop = 1.0 - p->mat[q->imat].rhos;
			int t, v;
			/* 上面は「群落より上」の求積点だけ、下面は「群落より下」だけが見る */
			fu[i] = (ontop || p->cfree) ? 0.0 : plane_ff(p, q, ptop, ptop[0], gup, hasup ? gtop2 : NULL, NULL);
			fd[i] = (onbot || p->cfree) ? 0.0 : plane_ff(p, q, pbot, pbot[0], gdn, hasdn ? gbot2 : NULL, NULL);
			/*
			鏡面で折り返して見える上下面 (面の鏡像)。側壁の鏡映 (n2 = 0) は
			z を保つ。最上段の上面は天井で 1 回だけ (n2 = +1)、最下段の下面は
			床で 1 回だけ (n2 = -1) 折り返した経路まで : それより先は必ず自分の
			面を通って群落へ戻る (それは境界の反射率 crtop / crbot が運ぶ)。
			途中の段の面から天井・床へ向かう光は、先に隣のスラブへ入る。
			*/
			for (t = 0; (t < nt) && !p->cfree; t++) {     /* cfree の上下面は spread_faces が配る */
				vec3_t it[4], ib[4];
				for (v = 0; v < 4; v++) {
					it[v] = spec_apply(p, &tr[t], ptop[v]);
					ib[v] = spec_apply(p, &tr[t], pbot[v]);
				}
				if (!ontop && ((tr[t].n[2] == 0) || ((tr[t].n[2] == 1) && !hasup))) {
					fu[i] += tr[t].w * plane_ff(p, q, it, ptop[0], gup, hasup ? gtop2 : NULL, tr[t].n);
				}
				if (!onbot && ((tr[t].n[2] == 0) || ((tr[t].n[2] == -1) && !hasdn))) {
					fd[i] += tr[t].w * plane_ff(p, q, ib, pbot[0], gdn, hasdn ? gbot2 : NULL, tr[t].n);
				}
			}
			/* 面が乗っている面のパッチは、重なる部分で面の放射をそのまま受ける */
			if (ontop || sl->parttop) fu[i] = rest_frac(q, sl, 1, tol);
			if (onbot || sl->partbot) fd[i] = rest_frac(q, sl, 0, tol);
			/* 接して覆われたパッチ (床に寝かせた板の下の床など) は面を見ない */
			if (p->pcov[i]) {
				fu[i] = 0.0;
				fd[i] = 0.0;
			}
			sup += (q->area * stop) * fu[i];
			sdn += (q->area * stop) * fd[i];
			if ((fu[i] <= 0.0) && (fd[i] <= 0.0)
			 && (q->c.z < sl->ztop) && (q->c.z > sl->zbot)) {
				if (!bur[i]) p->cnburied++;     /* leafdiv で割ると同じパッチを何度も見る */
				bur[i] = 1;
			}
		}

		/*
		境界の反射率 : 面から出た放射のうち、床・天井の鏡面で折り返して
		そのまま同じ面へ戻る割合。戻った光はカラムの境界からの拡散入射として
		カラムへ入る (canopy_column)。面を小矩形の受光面に割って、面の鏡像
		(n2 = +1 / -1、側壁の鏡映との合成も) への形態係数を足す。面が鏡面の
		壁に乗っているなら、出た光はただちにその壁で正反射して戻る (ρs)。
		*/
		{
			const int nu = p->ndivu, nv = p->ndivv;
			int iu, iv, t, v, side;
			for (side = 0; side < 2; side++) {
				const vec3_t *pl = (side == 0) ? ptop : pbot;
				const int want = (side == 0) ? 1 : -1;
				const int onw = (side == 0) ? ontop : onbot;
				const int onwall = (side == 0) ? onwtop : onwbot;
				const double rsw = p->mat[p->wallmat[(side == 0) ? 5 : 4]].rhos;
				/* 同じ面へ戻るのは最上段の上面 / 最下段の下面だけ */
				const int outer = p->cfree || ((side == 0) ? !hasup : !hasdn);
				double r = 0.0;
				if (!outer) {
					r = 0.0;
				}
				else if (onw) {
					/* 棚板・板の鏡面は入力段で弾くので、戻るのは鏡面の床・天井だけ */
					r = onwall ? rsw : 0.0;
				}
				else if ((rsw > 0.0) && !p->cfree) {
					const vec3_t eu = v_sub(pl[1], pl[0]);
					const vec3_t ev = v_sub(pl[3], pl[0]);
					for (iv = 0; iv < nv; iv++) {
						for (iu = 0; iu < nu; iu++) {
							patch_t sub;
							sub.p[0] = v_add(pl[0], v_add(v_scale(eu, (double)iu / nu), v_scale(ev, (double)iv / nv)));
							sub.p[1] = v_add(sub.p[0], v_scale(eu, 1.0 / nu));
							sub.p[2] = v_add(sub.p[1], v_scale(ev, 1.0 / nv));
							sub.p[3] = v_add(sub.p[0], v_scale(ev, 1.0 / nv));
							if (side == 1) {
								/* 下面の受光面は下向き (頂点の順を逆にして法線を -z に) */
								const vec3_t tmp = sub.p[1];
								sub.p[1] = sub.p[3];
								sub.p[3] = tmp;
							}
							sub.n = (side == 0) ? gup : gdn;
							sub.c = v_make(0.0, 0.0, 0.0);
							for (v = 0; v < 4; v++) sub.c = v_add(sub.c, v_scale(sub.p[v], 0.25));
							sub.area = ac / (nu * nv);
							sub.imat = 0;
							sub.iface = -1;
							for (t = 0; t < nt; t++) {
								vec3_t im[4];
								if (tr[t].n[2] != want) continue;
								for (v = 0; v < 4; v++) im[v] = spec_apply(p, &tr[t], pl[v]);
								r += (sub.area / ac) * tr[t].w * plane_ff(p, &sub, im, zero, zero, NULL, tr[t].n);
							}
						}
					}
				}
				if (side == 0) rtop = r;
				else           rbot = r;
			}
		}

		/*
		面から出た放射束を過不足なく配るための正規化 : 止まる分 (パッチ) と
		戻る分 (境界の反射) の和が A_c になるようにそろえて縮める。鏡面の
		床・天井が無ければ戻る分は 0 で、従来の Σ_i A_i F_i = A_c そのもの。
		*/
		sup += ac * rtop;
		sdn += ac * rbot;
		/* 隣のスラブの面へ届く分も「止まる」側に数える (相手のカラムが受ける) */
		if (hasup) sup += ac * p->cxup[js];
		if (hasdn) sdn += ac * p->cxdn[js];
		p->cnorm_up[js] = (ac > 0.0) ? (sup / ac) : 0.0;
		p->cnorm_dn[js] = (ac > 0.0) ? (sdn / ac) : 0.0;
		/* 一部だけ乗った面の割合は面積の比そのもの (残りは make_planes の小矩形が配る) */
		if ((sup > EPS) && !sl->parttop) {
			for (i = 0; i < n; i++) fu[i] *= ac / sup;
			rtop *= ac / sup;
			if (hasup) p->cxup[js] *= ac / sup;
		}
		if ((sdn > EPS) && !sl->partbot) {
			for (i = 0; i < n; i++) fd[i] *= ac / sdn;
			rbot *= ac / sdn;
			if (hasdn) p->cxdn[js] *= ac / sdn;
		}
		p->crtop[js] = rtop;
		p->crbot[js] = rbot;
	}

	/* 壁パッチ間のビームが層へ預ける係数 */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < n; i++) {
		double *dep = &p->cdepw[(size_t)i * nl];
		double *seg = (double *)xmalloc((size_t)nl * sizeof(double));
		vec3_t *xa = (vec3_t *)xmalloc((size_t)CANOPY_MAXSAMP * sizeof(vec3_t));
		vec3_t *yb = (vec3_t *)xmalloc((size_t)CANOPY_MAXSAMP * sizeof(vec3_t));
		double *W  = (double *)xmalloc((size_t)CANOPY_MAXSAMP * sizeof(double));
		int     j, t;
		for (j = 0; j < n; j++) {
			/* 止まる分だけ預ける (鏡面のパッチ j では ρs の分を鏡像経路が運ぶ) */
			const double f = p->ff[((size_t)i * n) + j] * (1.0 - p->mat[p->patch[j].imat].rhos);
			int ns, a;
			if (f <= 0.0) continue;
			/* setup_ff が透過率を作ったのと同じ標本で預ける (対ごとに透過 + 預け入れ = 1) */
			ns = canopy_pair_samples(p, &p->patch[i], p->patch[j].p, p->patch[j].n, NULL, xa, yb, W);
			for (a = 0; a < ns; a++) canopy_deposit(p, xa[a], yb[a], f * W[a], dep, seg);
		}
		/* 鏡像経路 : 展開した直線のまま預ける (側壁の鏡映は z を保つ) */
		for (t = 0; t < p->nst; t++) {
			for (j = 0; j < n; j++) {
				const patch_t *qj = &p->patch[j];
				const double f = p->ffs[((size_t)t * n * n) + ((size_t)i * n) + j]
				               * (1.0 - p->mat[qj->imat].rhos);
				vec3_t q4[4];
				int ns, a, v;
				if (f <= 0.0) continue;
				for (v = 0; v < 4; v++) q4[v] = spec_apply(p, &tr[t], qj->p[v]);
				ns = canopy_pair_samples(p, &p->patch[i], q4, spec_apply_dir(&tr[t], qj->n),
				                         tr[t].n, xa, yb, W);
				for (a = 0; a < ns; a++) canopy_deposit(p, xa[a], yb[a], f * W[a], dep, seg);
			}
		}
		for (j = 0; j < nl; j++) dep[j] *= p->patch[i].area;
		free(seg);
		free(xa);
		free(yb);
		free(W);
	}
	free(tr);
	(void)m;
	free(bur);
}

/* 区間 [a0, a1] と [b0, b1] の重なりの長さ */
static double overlap(double a0, double a1, double b0, double b1)
{
	const double lo = (a0 > b0) ? a0 : b0, hi = (a1 < b1) ? a1 : b1;
	return (hi > lo) ? (hi - lo) : 0.0;
}

/* パッチの外接箱 */
static void patch_box(const patch_t *q, vec3_t *lo, vec3_t *hi)
{
	int v;
	*lo = q->p[0];
	*hi = q->p[0];
	for (v = 1; v < 4; v++) {
		if (q->p[v].x < lo->x) lo->x = q->p[v].x;
		if (q->p[v].y < lo->y) lo->y = q->p[v].y;
		if (q->p[v].z < lo->z) lo->z = q->p[v].z;
		if (q->p[v].x > hi->x) hi->x = q->p[v].x;
		if (q->p[v].y > hi->y) hi->y = q->p[v].y;
		if (q->p[v].z > hi->z) hi->z = q->p[v].z;
	}
}

/*
スラブ sl の側面 is (0..3 = xmin xmax ymin ymax) と同一平面で、群落の側を向いた
パッチ q の横の範囲 [*a, *b] を返す (接していなければ 0)。チャンバの側壁の
ほか、側面にぴったり付けた仕切り・箱の面も拾う。
*/
static int side_touch(const patch_t *q, const cslab_t *sl, int is, double eps, double *a, double *b)
{
	const double sg = ((is & 1) == 0) ? 1.0 : -1.0;       /* 群落の側へ向かう向き */
	vec3_t lo, hi;
	double w;

	patch_box(q, &lo, &hi);
	if (is < 2) {
		const double xs = (is == 0) ? sl->x0 : sl->x1;
		if ((sg * q->n.x) < 1.0 - 1e-9) return 0;
		if ((fabs(lo.x - xs) > eps) || (fabs(hi.x - xs) > eps)) return 0;
		*a = (lo.y > sl->y0) ? lo.y : sl->y0;
		*b = (hi.y < sl->y1) ? hi.y : sl->y1;
		w = hi.y - lo.y;
	}
	else {
		const double ys = (is == 2) ? sl->y0 : sl->y1;
		if ((sg * q->n.y) < 1.0 - 1e-9) return 0;
		if ((fabs(lo.y - ys) > eps) || (fabs(hi.y - ys) > eps)) return 0;
		*a = (lo.x > sl->x0) ? lo.x : sl->x0;
		*b = (hi.x < sl->x1) ? hi.x : sl->x1;
		w = hi.x - lo.x;
	}
	/* 傾いた平行四辺形 (外接箱と面積が違う) は対象外 */
	if (fabs((w * (hi.z - lo.z)) - q->area) > 1e-6 * q->area) return 0;
	return (*b > *a);
}

/* 面 cf から多角形 q4 (法線 nj、パッチ qj の像) への形態係数 × 可視率 */
static double face_ff(const ppfd_t *p, const cface_t *cf, const patch_t *qj, const vec3_t *q4,
                      vec3_t nj, const int *tn)
{
	const double si = v_norm(v_sub(cf->q.p[2], cf->q.p[0]));
	const double sj = v_norm(v_sub(q4[2], q4[0]));
	const double dist = v_norm(v_sub(v_scale(v_add(q4[0], q4[2]), 0.5), cf->q.c));
	const int msub = (dist < (0.75 * (si + sj))) ? 4 : ((dist < (2.0 * (si + sj))) ? 2 : 1);
	double f = ff_patch_poly(&cf->q, q4, 4, msub, q4[0], nj);
	if ((f > 0.0) && occ_any(p)) {
		patch_t qm = *qj;
		int v;
		for (v = 0; v < 4; v++) qm.p[v] = q4[v];
		qm.n = nj;
		qm.c = v_scale(v_add(q4[0], q4[2]), 0.5);
		f *= vis_patch_patch(p, &cf->q, &qm, tn, NULL);
	}
	return f;
}

/*
[x0, x1] を m 等分した線。一部だけ棚に乗った面 (side : 0 上、1 下) では、棚の縁の線も足す
(小矩形が棚の縁をまたがないようにする)。返り値は線の数。
*/
static int plane_lines(const ppfd_t *p, const cslab_t *sl, int side, int ax, double x0, double x1, int m, double *c)
{
	const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const double z = (side == 0) ? sl->ztop : sl->zbot;
	int i, k, v, n = m + 1;

	for (i = 0; i <= m; i++) c[i] = x0 + (((x1 - x0) * i) / m);
	if (!((side == 0) ? sl->parttop : sl->partbot)) return n;
	for (i = 0; i < p->nocc + p->npanel; i++) {
		double e[2];
		if (i < p->nocc) {
			const occluder_t *o = &p->occ[i];
			if (fabs(((side == 0) ? o->z0 : o->z1) - z) > tol) continue;
			e[0] = (ax == 0) ? o->x0 : o->y0;
			e[1] = (ax == 0) ? o->x1 : o->y1;
		}
		else {
			const panel_t *q = &p->panel[i - p->nocc];
			const double o = (ax == 0) ? q->org.x : q->org.y;
			const double u = (ax == 0) ? q->eu.x : q->eu.y, w = (ax == 0) ? q->ev.x : q->ev.y;
			if ((fabs(fabs(q->n.z) - 1.0) > 1e-9) || (fabs(q->org.z - z) > tol)) continue;
			e[0] = o + fmin(u, 0.0) + fmin(w, 0.0);
			e[1] = o + fmax(u, 0.0) + fmax(w, 0.0);
		}
		for (v = 0; v < 2; v++) {
			int at = 0;
			if ((e[v] <= x0 + tol) || (e[v] >= x1 - tol)) continue;
			while (c[at] < e[v] - tol) at++;
			if (fabs(c[at] - e[v]) <= tol) continue;
			for (k = n; k > at; k--) c[k] = c[k - 1];
			c[at] = e[v];
			n++;
		}
	}
	return n;
}

/*
段の間が棚板で仕切られていないか、ベッドと床・天井の鏡面があるとき (cfree) の、群落の上面 / 下面の小矩形。面が棚板や
床に乗っていれば、向かい合うパッチが直接受けるので作らない (rest_frac)。上下の面と
通路に面した側面を同じ扱い (spread_faces) にすると、通路を抜けて別の段へ入る光も、
途中のベッドの層に預けながら配れる。f が NULL なら数だけ返す。
*/
static int make_planes(const ppfd_t *p, int js, double du, cface_t *f)
{
	const cslab_t *sl = &p->slab[js];
	int mx = (int)ceil(((sl->x1 - sl->x0) / du) - 1e-9), my = (int)ceil(((sl->y1 - sl->y0) / du) - 1e-9);
	int side, ix, iy, i, n = 0;
	double *cx, *cy;

	if (!p->cfree) return 0;
	if (mx < 1) mx = 1;
	if (my < 1) my = 1;
	cx = (double *)xmalloc(((size_t)mx + 1 + ((size_t)2 * (p->nocc + p->npanel))) * sizeof(double));
	cy = (double *)xmalloc(((size_t)my + 1 + ((size_t)2 * (p->nocc + p->npanel))) * sizeof(double));
	for (side = 0; side < 2; side++) {                 /* 0 : 上面、1 : 下面 */
		const double z = (side == 0) ? sl->ztop : sl->zbot;
		const int part = (side == 0) ? sl->parttop : sl->partbot;
		const int nx = plane_lines(p, sl, side, 0, sl->x0, sl->x1, mx, cx) - 1;
		const int ny = plane_lines(p, sl, side, 1, sl->y0, sl->y1, my, cy) - 1;
		if ((side == 0) ? sl->resttop : sl->restbot) continue;
		for (iy = 0; iy < ny; iy++) {
			for (ix = 0; ix < nx; ix++) {
				const double a = cx[ix], b = cx[ix + 1], c = cy[iy], d = cy[iy + 1];
				const double area = (b - a) * (d - c);
				double open = area;
				/* 棚・トレイが覆う分は、そのパッチが直接受ける (rest_frac) */
				for (i = 0; part && (i < p->npatch); i++) {
					const patch_t *q = &p->patch[i];
					if (p->pcov[i] || (fabs(q->n.z - ((side == 0) ? -1.0 : 1.0)) > 1e-9)
					 || (fabs(q->c.z - z) > 1e-9 * p->Lz)) continue;
					open -= poly_rect_area(q->p, 4, a, b, c, d);
				}
				if (open <= 1e-6 * area) continue;
				if (f != NULL) {
					patch_t *q = &f[n].q;
					/* 外から見て反時計回り */
					q->p[0] = v_make(a, c, z);
					q->p[1] = (side == 0) ? v_make(b, c, z) : v_make(a, d, z);
					q->p[2] = v_make(b, d, z);
					q->p[3] = (side == 0) ? v_make(a, d, z) : v_make(b, c, z);
					q->n = v_make(0.0, 0.0, (side == 0) ? 1.0 : -1.0);
					q->c = v_scale(v_add(q->p[0], q->p[2]), 0.5);
					q->area = area;
					q->imat = 0;
					q->iface = -1;
					f[n].js = js;
					f[n].m0 = 0;
					f[n].m1 = p->canopy.nlayer;
					f[n].kind = side + 1;
					f[n].open = open;
					f[n].norm = 0.0;
				}
				n++;
			}
		}
	}
	free(cx);
	free(cy);
	return n;
}

/*
通路に面したベッドの側面を小矩形に割り、開いた面積を数える。隣に接する同じ段の
ベッドが覆う分は除く (互いにやりとりするだけなので正味 0 とみなす。対称なら
厳密で、並べたベッド = 1 枚のスラブになる)。側面に付いた壁・板が覆う分も除く
(その分は csfr が直接受け取る)。
*/
static void make_faces(ppfd_t *p, double eps)
{
	const int nl = p->canopy.nlayer;
	const int nv = (nl < 4) ? nl : 4;
	const int nu = (p->ndivu > p->ndivv) ? p->ndivu : p->ndivv;
	const double du = ((p->Lx > p->Ly) ? p->Lx : p->Ly) / nu;
	int pass, js, is, iu, iv, i, k;

	for (pass = 0; pass < 2; pass++) {
		int n = 0;
		for (js = 0; js < p->nslab; js++) {
			const cslab_t *sl = &p->slab[js];
			const double h = (sl->ztop - sl->zbot) / nl;
			n += make_planes(p, js, du, (pass == 1) ? &p->csf[n] : NULL);
			if (sl->full) continue;
			for (is = 0; is < 4; is++) {
				const double a0 = (is < 2) ? sl->y0 : sl->x0, a1 = (is < 2) ? sl->y1 : sl->x1;
				const double c = (is == 0) ? sl->x0 : (is == 1) ? sl->x1 : (is == 2) ? sl->y0 : sl->y1;
				const double L = (is < 2) ? p->Lx : p->Ly;
				int mu = (int)ceil(((a1 - a0) / du) - 1e-9);
				if ((is & 1) ? (c >= L - eps) : (c <= eps)) continue;   /* チャンバの壁に接する */
				if (mu < 1) mu = 1;
				for (iv = 0; iv < nv; iv++) {
					const int m0 = (iv * nl) / nv, m1 = ((iv + 1) * nl) / nv;
					const double z1 = sl->ztop - (m0 * h), z0 = sl->ztop - (m1 * h);
					for (iu = 0; iu < mu; iu++) {
						const double u0 = a0 + (((a1 - a0) * iu) / mu), u1 = a0 + (((a1 - a0) * (iu + 1)) / mu);
						const double area = (u1 - u0) * (z1 - z0);
						double open = area;
						for (k = 0; k < p->nslab; k++) {
							const cslab_t *s2 = &p->slab[k];
							const double c2 = (is == 0) ? s2->x1 : (is == 1) ? s2->x0 : (is == 2) ? s2->y1 : s2->y0;
							if ((k == js) || (s2->tier != sl->tier) || (fabs(c2 - c) > eps)) continue;
							open -= (z1 - z0) * ((is < 2) ? overlap(u0, u1, s2->y0, s2->y1)
							                              : overlap(u0, u1, s2->x0, s2->x1));
						}
						for (i = 0; i < p->npatch; i++) {
							vec3_t lo, hi;
							double a, b;
							if (p->pcov[i] || !side_touch(&p->patch[i], sl, is, eps, &a, &b)) continue;
							patch_box(&p->patch[i], &lo, &hi);
							open -= overlap(u0, u1, a, b) * overlap(z0, z1, lo.z, hi.z);
						}
						if (open <= 1e-6 * area) continue;
						if (pass == 1) {
							cface_t *f = &p->csf[n];
							patch_t *q = &f->q;
							/* 外から見て反時計回り : 辺 u × 辺 v = 外向きの法線 */
							const int fl = ((is == 0) || (is == 3));
							const double ua = fl ? u1 : u0, ub = fl ? u0 : u1;
							q->p[0] = (is < 2) ? v_make(c, ua, z0) : v_make(ua, c, z0);
							q->p[1] = (is < 2) ? v_make(c, ub, z0) : v_make(ub, c, z0);
							q->p[2] = (is < 2) ? v_make(c, ub, z1) : v_make(ub, c, z1);
							q->p[3] = (is < 2) ? v_make(c, ua, z1) : v_make(ua, c, z1);
							q->n = v_make((is == 0) ? -1.0 : (is == 1) ? 1.0 : 0.0,
							              (is == 2) ? -1.0 : (is == 3) ? 1.0 : 0.0, 0.0);
							q->c = v_scale(v_add(q->p[0], q->p[2]), 0.5);
							q->area = area;
							q->imat = 0;
							q->iface = -1;
							f->js = js;
							f->m0 = m0;
							f->m1 = m1;
							f->kind = 0;
							f->open = open;
							f->norm = 0.0;
						}
						n++;
					}
				}
			}
		}
		if (pass == 0) {
			p->nsf = n;
			if (n == 0) return;
			p->csf = (cface_t *)xcalloc((size_t)n, sizeof(cface_t));
		}
	}
}

/*
側面の小矩形から出た光を、壁 (鏡面で折り返す経路も) と途中のベッドの層へ配る
係数を作る。側面は放射輝度が一様な Lambert 面 (向きの分布は側面では持たない)。止まる
分の総和が 1 になるように縮めるので、側面から出た放射束は過不足なく配られる。
どこも見えない側面 (総和 0) は開いていないものとして外す。
*/
static void spread_faces(ppfd_t *p, const strans_t *tr, int nt)
{
	const int n = p->npatch, ns = p->nsf, nl = p->cnl;
	int s;

	if (ns == 0) return;
	p->csfp = (double *)xcalloc((size_t)n * ns, sizeof(double));
	p->csfd = (double *)xcalloc((size_t)ns * nl, sizeof(double));
	p->csfm = (double *)xcalloc((size_t)ns * p->nlam, sizeof(double));
	p->csfo = (double *)xcalloc((size_t)ns * p->nlam, sizeof(double));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (s = 0; s < ns; s++) {
		cface_t *cf = &p->csf[s];
		double *dep = &p->csfd[(size_t)s * nl];
		double *one = (double *)xmalloc((size_t)nl * sizeof(double));
		double *seg = (double *)xmalloc((size_t)nl * sizeof(double));
		vec3_t *xa = (vec3_t *)xmalloc((size_t)CANOPY_MAXSAMP * sizeof(vec3_t));
		vec3_t *yb = (vec3_t *)xmalloc((size_t)CANOPY_MAXSAMP * sizeof(vec3_t));
		double *W  = (double *)xmalloc((size_t)CANOPY_MAXSAMP * sizeof(double));
		double sum = 0.0;
		int j, t, g;
		for (j = 0; j < n; j++) {
			const patch_t *qj = &p->patch[j];
			const double stop = 1.0 - p->mat[qj->imat].rhos;
			if (p->pcov[j]) continue;
			for (t = -1; t < nt; t++) {
				const int *tn = (t < 0) ? NULL : tr[t].n;
				vec3_t q4[4], nj = qj->n;
				double f, trans = 1.0;
				int v, a, m;
				for (v = 0; v < 4; v++) q4[v] = qj->p[v];
				if (t >= 0) {
					if (spec_on_mirror(p, &tr[t], qj)) continue;
					for (v = 0; v < 4; v++) q4[v] = spec_apply(p, &tr[t], qj->p[v]);
					nj = spec_apply_dir(&tr[t], qj->n);
				}
				f = face_ff(p, cf, qj, q4, nj, tn);
				if (t >= 0) f *= tr[t].w;
				if (f <= 0.0) continue;
				sum += f * stop;
				/* 途中のベッドの層への預け入れ。透過率は残りなので 1 本ごとに厳密に閉じる */
				for (g = 0; g < nl; g++) one[g] = 0.0;
				m = canopy_pair_samples(p, &cf->q, q4, nj, tn, xa, yb, W);
				for (a = 0; a < m; a++) canopy_deposit(p, xa[a], yb[a], W[a], one, seg);
				for (g = 0; g < nl; g++) {
					trans -= one[g];
					dep[g] += f * stop * one[g];
				}
				if (trans < 0.0) trans = 0.0;
				p->csfp[((size_t)j * ns) + s] += f * trans;
			}
		}
		if (sum <= EPS) cf->open = 0.0;
		else            cf->norm = 1.0 / sum;
		for (g = 0; g < nl; g++) dep[g] *= cf->norm * cf->open;
		for (j = 0; j < n; j++) p->csfp[((size_t)j * ns) + s] *= (cf->norm * cf->open) / p->patch[j].area;
		free(one);
		free(seg);
		free(xa);
		free(yb);
		free(W);
	}
}

/*
点 x (法線 nz) が側面の小矩形 s から受ける放射照度 / 放射発散度。鏡面で
折り返して見える像と、影、途中の群落の減衰を含む。
*/
double canopy_face_point(const ppfd_t *p, int s, vec3_t x, vec3_t nz, const strans_t *tr, int nt)
{
	const cface_t *cf = &p->csf[s];
	vec3_t xa[16], yb[16];
	double W[16];
	double sum = 0.0;
	int t;

	if (cf->open <= 0.0) return 0.0;
	for (t = -1; t < nt; t++) {
		const int *tn = (t < 0) ? NULL : tr[t].n;
		patch_t qm = cf->q;
		float pl[PLEN_N];
		double f;
		int v;
		if (t >= 0) {
			for (v = 0; v < 4; v++) qm.p[v] = spec_apply(p, &tr[t], cf->q.p[v]);
			qm.n = spec_apply_dir(&tr[t], cf->q.n);
			qm.c = spec_apply(p, &tr[t], cf->q.c);
		}
		if (v_dot(qm.n, v_sub(x, qm.p[0])) <= 0.0) continue;
		f = ff_point_poly(x, nz, qm.p, 4);
		if (t >= 0) f *= tr[t].w;
		if (f <= 0.0) continue;
		if (occ_any(p)) f *= vis_point_patch(p, x, nz, &qm, tn, NULL);
		if (f <= 0.0) continue;
		pl[1] = 0.0f;
		canopy_plen(p, canopy_point_samples(p, x, nz, qm.p, qm.n, tn, xa, yb, W), xa, yb, W, pl);
		/* 散乱モデルの消散係数は波長によらない (k = G a) */
		if (pl[1] > 0.0f) f *= plen_trans(pl, canopy_kext(p, 0));
		sum += f;
	}
	return sum * cf->norm * (cf->open / cf->q.area);
}

/*
群落の側面に接する側壁のパッチを層ごとに拾う。csfr[i][g] はパッチ i の面積の
うち層 g の側面に接する割合、gside は光が逃げる側面の長さ (鏡面の分 ρs は光を
返すので除く) / (2 床面積)。ベッドの通路に面した側面は開いた面として数え、
出た光を spread_faces の係数で配る。
*/
static void canopy_sides(ppfd_t *p, const strans_t *tr, int nt)
{
	const int nl = p->canopy.nlayer;
	const double eps = 1e-9 * (p->Lx + p->Ly + p->Lz);
	int i, is, js, m, s;

	p->csfr = (double *)xcalloc((size_t)p->npatch * p->cnl, sizeof(double));
	p->cside = (double *)xcalloc((size_t)p->cnl * p->nlam, sizeof(double));
	make_faces(p, eps);
	make_exchange(p, eps);
	spread_faces(p, tr, nt);
	for (js = 0; js < p->nslab; js++) {
		cslab_t *sl = &p->slab[js];
		const double h = (sl->ztop - sl->zbot) / nl;
		double area = 0.0;                     /* 光が逃げる側面の面積 */
		for (i = 0; i < p->npatch; i++) {
			const patch_t *q = &p->patch[i];
			vec3_t lo, hi;
			double a, b;
			if (p->pcov[i]) continue;
			for (is = 0; is < 4; is++) {
				if (side_touch(q, sl, is, eps, &a, &b)) break;
			}
			if (is == 4) continue;
			patch_box(q, &lo, &hi);
			for (m = 0; m < nl; m++) {
				const double z1 = sl->ztop - (m * h);
				const double ov = overlap(lo.z, hi.z, z1 - h, z1);
				p->csfr[((size_t)i * p->cnl) + (js * nl) + m] = ((b - a) * ov) / q->area;
				area += (b - a) * ov * (1.0 - p->mat[q->imat].rhos);
				sl->sopen[is] += (b - a) * ov * (1.0 - p->mat[q->imat].rhos);
			}
		}
		for (s = 0; s < p->nsf; s++) {
			const vec3_t fn = p->csf[s].q.n;
			if ((p->csf[s].js != js) || (p->csf[s].kind != 0)) continue;
			area += p->csf[s].open;
			sl->sopen[(fabs(fn.x) > 0.5) ? ((fn.x > 0.0) ? 1 : 0) : ((fn.y > 0.0) ? 3 : 2)] += p->csf[s].open;
		}
		sl->gside = area / (2.0 * (sl->ztop - sl->zbot) * slab_area(sl));
	}
}

/*
側面の近くの直接光が平均の何倍か (gedge)。

1 本のカラムは湧き出しを横に一様とみなすが、側面から逃げるのは側面から平均自由行程
ほどの幅で散乱した光である。中央に寄せた器具では壁ぎわが暗いので、平均で数えると
逃げる光が多すぎる (黒い壁で群落の下が -7%)。側面から幅 d = min(1/k, 床面積 / 側面の
長さ) の帯の直接光と全体の平均の比を、逃げる面積で重み付けして掛ける。

層ごとに求める。帯の幅と標本の位置 (間隔 0.1 m、1 辺 40 点まで、層の中央) は群落を
割っても鏡映しても変わらないので、割った群落 = 1 枚、鏡面 = 2 倍の幾何が保たれる。

r を渡すと、壁や棚から反射して届く光も 6 つの向きから数える (r = NULL は直接光だけ)。
白い壁に近いベッドでは、側面のすぐ内側が壁の反射光で明るいので、直接光だけで比を
作ると逃げる遠赤色が足りず、狭い通路の R:FR が 9〜17% 高く出る (数えると 4% 以内)。
反射光はラジオシティの解から集めるので、1 度解いてから呼び、もう 1 度解く (solve)。
反射光を集める計算が重すぎる (点 x パッチと鏡像 が EDGE_MAXCOST を超える) 大きな部屋では、
1 辺が 12 点を超えるとき、縁の 4 点ずつだけをもとの間隔で置き、中は 4 点にする。
*/
#define EDGE_MAXCOST 1e8

static double edge_pos(int i, int n, double l, double step, int graded)
{
	if (!graded) return (l * i) / n;
	if (i <= 4) return step * i;
	if (i >= n - 4) return l - (step * (n - i));
	return (4.0 * step) + (((l - (8.0 * step)) * (i - 4)) / (n - 8));
}

void canopy_edge(ppfd_t *p, const walllight_t *r)
{
	const double step = 0.1;
	const int nl = p->canopy.nlayer;
	int g;

	if (p->cgedge == NULL) p->cgedge = (double *)xmalloc((size_t)p->cnl * sizeof(double));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (g = 0; g < p->cnl; g++) {
		const cslab_t *sl = &p->slab[g / nl];
		const double lx = sl->x1 - sl->x0, ly = sl->y1 - sl->y0;
		const double z = sl->ztop - ((((g % nl) + 0.5) * (sl->ztop - sl->zbot)) / nl);
		int nx = (int)ceil((lx / step) - 1e-6), ny = (int)ceil((ly / step) - 1e-6);
		double d, s = 0.0, open = 0.0, near = 0.0, b[4] = {0.0, 0.0, 0.0, 0.0}, w[4] = {0.0, 0.0, 0.0, 0.0};
		double *E, hx = 0.0, hy = 0.0;
		int ix, iy, k, grx = 0, gry = 0;
		p->cgedge[g] = 1.0;
		if ((sl->gside <= 0.0) || (sl->k0 * sl->a <= 0.0)) continue;
		E = (double *)xmalloc((size_t)p->nlam * sizeof(double));
		if (nx < 1) nx = 1;
		if (ny < 1) ny = 1;
		if (nx > 40) nx = 40;
		if (ny > 40) ny = 40;
		if (r != NULL) {
			hx = lx / nx;
			hy = ly / ny;
			if ((double)nx * ny * p->cnl * p->npatch * (1.0 + r->nstr) > EDGE_MAXCOST) {
				grx = nx > 12;
				gry = ny > 12;
			}
			if (grx) nx = 12;
			if (gry) ny = 12;
		}
		d = fmin(1.0 / (sl->k0 * sl->a), 0.5 / sl->gside);
		for (iy = 0; iy < ny; iy++) {
			for (ix = 0; ix < nx; ix++) {
				const double x0 = edge_pos(ix, nx, lx, hx, grx), x1 = edge_pos(ix + 1, nx, lx, hx, grx);
				const double y0 = edge_pos(iy, ny, ly, hy, gry), y1 = edge_pos(iy + 1, ny, ly, hy, gry);
				const double wa = ((x1 - x0) * (y1 - y0)) / (lx * ly);
				double f[4], q;                                       /* 帯に入る割合 */
				f[0] = overlap(0.0, d, x0, x1) / (x1 - x0);
				f[1] = overlap(lx - d, lx, x0, x1) / (x1 - x0);
				f[2] = overlap(0.0, d, y0, y1) / (y1 - y0);
				f[3] = overlap(ly - d, ly, y0, y1) / (y1 - y0);
				memset(E, 0, (size_t)p->nlam * sizeof(double));
				/* 葉は向きによらず受けるので、下からの光 (鏡面の床など) も数える */
				{
					const vec3_t n6[6] = {{0.0, 0.0, 1.0}, {0.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, -1.0, 0.0}};
					const vec3_t x = v_make(sl->x0 + (0.5 * (x0 + x1)), sl->y0 + (0.5 * (y0 + y1)), z);
					for (k = 0; k < ((r != NULL) ? 6 : 2); k++) {
						direct_point(p, x, n6[k], E);
						if (r != NULL) gather_mean(p, r->e, x, n6[k], r->str, r->nstr, r->kext, E);
					}
				}
				q = calc_ppfd(p, E);
				s += q * wa;
				for (k = 0; k < 4; k++) {
					b[k] += f[k] * q * wa;
					w[k] += f[k] * wa;
				}
			}
		}
		free(E);
		if (s <= 0.0) continue;
		for (k = 0; k < 4; k++) {
			if (w[k] <= 0.0) continue;
			near += (sl->sopen[k] * b[k]) / w[k];
			open += sl->sopen[k];
		}
		/* 光源がすぐ横にあるときに発散させない */
		if (open > 0.0) p->cgedge[g] = fmin(near / (open * s), 2.0);
	}
}

/*
接して並ぶ同じ段のベッドの間の横の拡散。

散乱光の放射照度 (両半球の和) を φ = 2 (F↓ + F↑) とすると、拡散近似の横の流束は
D (φ_a - φ_b) / Δ、D = 1/(3k)、Δ はベッドの中心の間隔 :
    J = (φ_a - φ_b) / (3 k Δ)
片側の流束の上限のつもりで分母に 4 を足すと、分割するほど 4 が積み重なって横へ
届かなくなる (暗い側の側面が分割の数とともに -85% まで落ちた)。分母の下限
CANOPY_XMIN は葉がごく薄いときに反復を抑えるためだけのもの。
差だけを運ぶので、同じ明るさのベッドどうしは厳密に 0 (並べたベッド = 1 枚の
スラブ)。共有面に仕切り板があれば、覆われた面積は除く。
*/
static void make_exchange(ppfd_t *p, double eps)
{
	int pass, a, b, i, ax;

	for (pass = 0; pass < 2; pass++) {
		int n = 0;
		for (a = 0; a < p->nslab; a++) {
			for (b = 0; b < p->nslab; b++) {
				const cslab_t *u = &p->slab[a], *v = &p->slab[b];
				if ((a == b) || (u->tier != v->tier)) continue;
				for (ax = 0; ax < 2; ax++) {
					/* u の max 側の面 = v の min 側の面 */
					const double H = u->ztop - u->zbot;
					const double du = 0.5 * (ax ? (u->y1 - u->y0) : (u->x1 - u->x0));
					const double dv = 0.5 * (ax ? (v->y1 - v->y0) : (v->x1 - v->x0));
					const double c0 = ax ? ((u->x0 > v->x0) ? u->x0 : v->x0) : ((u->y0 > v->y0) ? u->y0 : v->y0);
					const double c1 = ax ? ((u->x1 < v->x1) ? u->x1 : v->x1) : ((u->y1 < v->y1) ? u->y1 : v->y1);
					double area = (c1 - c0) * H;
					if (fabs(ax ? (u->y1 - v->y0) : (u->x1 - v->x0)) > eps) continue;
					if (c1 - c0 <= eps) continue;
					for (i = 0; i < p->npatch; i++) {
						vec3_t lo, hi;
						double q0, q1;
						if (p->pcov[i] || !side_touch(&p->patch[i], u, ax ? 3 : 1, eps, &q0, &q1)) continue;
						patch_box(&p->patch[i], &lo, &hi);
						area -= overlap(c0, c1, q0, q1) * overlap(u->zbot, u->ztop, lo.z, hi.z);
					}
					if (area <= 1e-9 * (c1 - c0) * H) continue;
					if (pass == 1) {
						p->cxs[n].a = a;
						p->cxs[n].b = b;
						p->cxs[n].g = ((2.0 * area) / H)
						            / fmax(CANOPY_XMIN, 3.0 * ((u->k0 * u->a * du) + (v->k0 * v->a * dv)));
					}
					n++;
				}
			}
		}
		if (pass == 0) {
			p->ncx = n;
			if (n == 0) return;
			p->cxs = (cxch_t *)xcalloc((size_t)n, sizeof(cxch_t));
			p->cxq = (double *)xcalloc((size_t)p->cnl * p->nlam, sizeof(double));
		}
	}
}

/*
横の拡散を解く。湧き出し QB [nslab*nl] を固定して、やりとり X = -G F(QB + X) の
不動点を緩和反復で求める (前回の X から始める)。F は各カラムの応答で、固有値は
[0, A]、A = max_a (Σ 2 g h / 床面積) × (湧き出し 1 に対する流束の最大) で
押さえられるので、緩和 2/(2 + A) で必ず収束する。X は対ごとに出入りが等しいので、
打ち切っても放射束は保存する。戻り値は X (層の通し番号)。
*/
static void canopy_exchange(ppfd_t *p, int il, const double *QB, const double *din, const double *uin, double *X)
{
	const int nl = p->canopy.nlayer, ns = p->nslab;
	double *sum = (double *)xcalloc((size_t)ns, sizeof(double));
	double *F = (double *)xcalloc((size_t)ns * nl, sizeof(double));
	double *Xn = (double *)xmalloc((size_t)ns * nl * sizeof(double));
	double *Q = (double *)xmalloc((size_t)nl * sizeof(double));
	double *fd = (double *)xmalloc((size_t)(nl + 1) * sizeof(double));
	double *fu = (double *)xmalloc((size_t)(nl + 1) * sizeof(double));
	const double z0[CANOPY_NQ] = { 0.0 };
	double qt[CANOPY_NQ], qb[CANOPY_NQ], ab, amax = 0.0, theta;
	int i, js, m, it;

	for (i = 0; i < p->ncx; i++) {
		const cxch_t *x = &p->cxs[i];
		const double h = (p->slab[x->a].ztop - p->slab[x->a].zbot) / nl;
		sum[x->a] += (2.0 * x->g * h) / slab_area(&p->slab[x->a]);
		sum[x->b] += (2.0 * x->g * h) / slab_area(&p->slab[x->b]);
	}
	for (js = 0; js < ns; js++) {
		double r = 0.0;
		if (sum[js] <= 0.0) continue;
		for (m = 0; m < nl; m++) Q[m] = 1.0;
		canopy_column(p, js, canopy_omega_slab(p, js, il), Q, z0, z0, fd, fu, qt, qb, &ab, NULL);
		for (m = 0; m <= nl; m++) if (fd[m] + fu[m] > r) r = fd[m] + fu[m];
		if (sum[js] * r > amax) amax = sum[js] * r;
	}
	theta = 2.0 / (2.0 + amax);

	for (it = 0; it < 1000; it++) {
		double dmax = 0.0, xmax = 0.0;
		for (js = 0; js < ns; js++) {
			if (sum[js] <= 0.0) continue;
			for (m = 0; m < nl; m++) Q[m] = QB[(js * nl) + m] + X[(js * nl) + m];
			canopy_column(p, js, canopy_omega_slab(p, js, il), Q, &din[js * CANOPY_NQ], &uin[js * CANOPY_NQ],
				fd, fu, qt, qb, &ab, NULL);
			for (m = 0; m < nl; m++) F[(js * nl) + m] = 0.5 * (fd[m] + fd[m + 1] + fu[m] + fu[m + 1]);
		}
		for (m = 0; m < ns * nl; m++) Xn[m] = 0.0;
		for (i = 0; i < p->ncx; i++) {
			const cxch_t *x = &p->cxs[i];
			const double h = (p->slab[x->a].ztop - p->slab[x->a].zbot) / nl;
			for (m = 0; m < nl; m++) {
				const double w = x->g * h * (F[(x->a * nl) + m] - F[(x->b * nl) + m]);
				Xn[(x->a * nl) + m] -= w / slab_area(&p->slab[x->a]);
				Xn[(x->b * nl) + m] += w / slab_area(&p->slab[x->b]);
			}
		}
		for (m = 0; m < ns * nl; m++) {
			const double d = theta * (Xn[m] - X[m]);
			X[m] += d;
			if (fabs(d) > dmax) dmax = fabs(d);
			if (fabs(QB[m]) > xmax) xmax = fabs(QB[m]);
		}
		if (dmax <= 1e-10 * xmax) break;
	}
	free(sum);
	free(F);
	free(Xn);
	free(Q);
	free(fd);
	free(fu);
}

/*
波長ビン il について、壁の放射発散度 B[] から群落の拡散場を解き、
上面 / 下面から出る流束と層界面の流束を更新する。
*aout に群落が吸収した放射束 [W] を返す。

湧き出し Q_m = ω (光源ビームの預け入れ + Σ_i cdepw[i][m] B_i) / A_c
*/
void canopy_field(ppfd_t *p, int il, const double *B, double *aout, double *sout)
{
	const canopy_t *c = &p->canopy;
	const int nl = c->nlayer;
	double *Q = (double *)xcalloc((size_t)nl, sizeof(double));
	double *QB = (double *)xcalloc((size_t)p->nslab * nl, sizeof(double));
	double *dsum = (double *)xcalloc((size_t)p->nslab, sizeof(double));
	double *din = (double *)xcalloc((size_t)p->nslab * CANOPY_NQ, sizeof(double));
	double *uin = (double *)xcalloc((size_t)p->nslab * CANOPY_NQ, sizeof(double));
	double *X = (p->ncx > 0) ? (double *)xmalloc((size_t)p->cnl * sizeof(double)) : NULL;
	double *side = (double *)xcalloc((size_t)nl, sizeof(double));
	double  atot = 0.0, stot = 0.0;
	int     i, m, js, iq;

	/* ベッドの側面から出てほかの (鏡面ごしなら自分の) ベッドへ入る光も同じ */
	for (i = 0; i < p->nsf; i++) {
		p->csfo[((size_t)i * p->nlam) + il] = p->csfm[((size_t)i * p->nlam) + il];
	}

	/* 湧き出し */
	for (js = 0; js < p->nslab; js++) {
		const double omega = canopy_omega_slab(p, js, il);     /* 段ごとの葉 */
		const double ac = slab_area(&p->slab[js]);             /* カラムの床面積 */
		const int ju = p->cnup[js], jd = p->cndn[js];
		for (m = 0; m < nl; m++) {
			/* 総和の順序を固定する (スレッド数によらず同じ値にするため) */
			const int g = (js * nl) + m;
			double d = p->cdep[((size_t)g * p->nlam) + il];
			for (i = 0; i < p->npatch; i++) {
				d += p->cdepw[((size_t)i * p->cnl) + g] * B[(size_t)i * p->nlam + il];
			}
			for (i = 0; i < p->nsf; i++) {
				d += p->csfd[((size_t)i * p->cnl) + g] * p->csfo[((size_t)i * p->nlam) + il];
			}
			dsum[js] += d;
			QB[g] = (omega * d) / ac;
		}
		/*
		隣のスラブの面から入る光は、前の反復の値で与える (反復の中で整合する)。
		向きごとに受け渡すので、接する 2 枚に割った群落は 1 枚と同じになる
		*/
		for (iq = 0; iq < CANOPY_NQ; iq++) {
			din[(js * CANOPY_NQ) + iq] = (ju >= 0)
				? (p->cxdn[ju] * p->cqbot[((((size_t)ju * p->nlam) + il) * CANOPY_NQ) + iq]) : 0.0;
			uin[(js * CANOPY_NQ) + iq] = (jd >= 0)
				? (p->cxup[jd] * p->cqtop[((((size_t)jd * p->nlam) + il) * CANOPY_NQ) + iq]) : 0.0;
		}
	}

	/* 接して並ぶベッドの間の横の拡散 */
	if (X != NULL) {
		for (m = 0; m < p->cnl; m++) X[m] = p->cxq[((size_t)m * p->nlam) + il];
		canopy_exchange(p, il, QB, din, uin, X);
		for (m = 0; m < p->cnl; m++) p->cxq[((size_t)m * p->nlam) + il] = X[m];
	}

	/* スラブごとに 1 本のカラム。隣のスラブとは向かい合う面どうしでつながる */
	for (js = 0; js < p->nslab; js++) {
		const double omega = canopy_omega_slab(p, js, il);
		const double ac = slab_area(&p->slab[js]);
		double *fdn = &p->cfdn[(((size_t)js * p->nlam) + il) * (nl + 1)];
		double *fup = &p->cfup[(((size_t)js * p->nlam) + il) * (nl + 1)];
		const size_t kq = (((size_t)js * p->nlam) + il) * CANOPY_NQ;
		double  etop, ebot, adiff = 0.0;

		for (m = 0; m < nl; m++) {
			Q[m] = QB[(js * nl) + m];
			if (X != NULL) Q[m] += X[(js * nl) + m];
		}

		canopy_column(p, js, omega, Q, &din[js * CANOPY_NQ], &uin[js * CANOPY_NQ], fdn, fup,
			&p->cqtop[kq], &p->cqbot[kq], &adiff, side);
		etop = fup[0];
		ebot = fdn[nl];

		if (p->slab[js].gside > 0.0) {
			/* 層の損失 [W/床 m²] を側壁の放射照度へ : 接する側壁の面積 = 2 gside h × 床面積 */
			const double h = (p->slab[js].ztop - p->slab[js].zbot) / nl;
			for (m = 0; m < nl; m++) {
				const size_t g = ((size_t)js * nl) + m;
				p->cside[(g * p->nlam) + il] = side[m] / (2.0 * p->slab[js].gside * h);
				stot += side[m] * ac;
			}
		}

		p->cbtop[((size_t)js * p->nlam) + il] = etop;
		p->cbbot[((size_t)js * p->nlam) + il] = ebot;
		/* 遮断分の (1-ω) が直接吸収、拡散場の吸収が adiff (どちらも W) */
		atot += ((1.0 - omega) * dsum[js]) + (adiff * ac);
		/* キャビティへ返した放射束 : 同じ面へ戻る分と隣のスラブへ入る分を除く */
		stot += ((etop * (1.0 - p->crtop[js] - p->cxup[js]))
		       + (ebot * (1.0 - p->crbot[js] - p->cxdn[js]))) * ac;
	}
	/* 側面の小矩形の放射発散度 = 覆う層の平均。上下の面はカラムの面の流束 */
	for (i = 0; i < p->nsf; i++) {
		const cface_t *cf = &p->csf[i];
		double e = 0.0;
		if (cf->kind != 0) {
			p->csfm[((size_t)i * p->nlam) + il] = ((cf->kind == 1) ? p->cbtop : p->cbbot)[((size_t)cf->js * p->nlam) + il];
			continue;
		}
		for (m = cf->m0; m < cf->m1; m++) {
			e += p->cside[((((size_t)cf->js * nl) + m) * p->nlam) + il];
		}
		p->csfm[((size_t)i * p->nlam) + il] = e / (cf->m1 - cf->m0);
	}
	*aout = atot;
	*sout = stot;

	free(QB);
	free(dsum);
	free(din);
	free(uin);
	if (X != NULL) free(X);
	free(side);
	free(Q);
}

/*
群落内部の高さ z で、単位法線の z 成分が nz の受光面が受ける拡散放射照度
[W/m²]。層界面の流束を線形内挿する。

各半球の放射輝度が一様とみなすと (下向き L↓ = F↓/π、上向き L↑ = F↑/π)
なので、天頂から角 β だけ傾いた面 (cos β = nz) が見る上半球の割合は
(1 + cos β)/2、下半球は (1 - cos β)/2 になる :

    E = F↓ (1 + nz)/2 + F↑ (1 - nz)/2

上向き (nz = 1) なら F↓、下向きなら F↑、鉛直なら両者の平均。nz = 1 では
係数が厳密に 1 と 0 なので、従来の上向きの値と 1 ビットも変わらない。
*/
double canopy_interior(const ppfd_t *p, int js, int il, double z, double nz)
{
	const canopy_t *c = &p->canopy;
	const cslab_t *sl = &p->slab[js];
	const int nl = c->nlayer;
	const double *fdn = &p->cfdn[(((size_t)js * p->nlam) + il) * (nl + 1)];
	const double *fup = &p->cfup[(((size_t)js * p->nlam) + il) * (nl + 1)];
	double f, dn, up;
	int    m;

	if ((z >= sl->ztop) || (z <= sl->zbot)) return 0.0;
	f = ((sl->ztop - z) / (sl->ztop - sl->zbot)) * nl;
	m = (int)f;
	if (m < 0) m = 0;
	if (m > nl - 1) m = nl - 1;
	f -= m;
	dn = (fdn[m] * (1.0 - f)) + (fdn[m + 1] * f);
	up = (fup[m] * (1.0 - f)) + (fup[m + 1] * f);
	return (dn * (0.5 * (1.0 + nz))) + (up * (0.5 * (1.0 - nz)));
}

/*
CANOPY_NQ 元の連立方程式 M x = b を nb 本の右辺について解く (b は [CANOPY_NQ][nb]、
解で上書き)。M = I - (反射の積) は対角優位なので軸選択は要らない。
*/
static void solve_q(double M[CANOPY_NQ][CANOPY_NQ], double *b, int nb)
{
	int i, j, k;

	for (i = 0; i < CANOPY_NQ; i++) {
		const double d = 1.0 / M[i][i];
		for (k = 0; k < CANOPY_NQ; k++) M[i][k] *= d;
		for (k = 0; k < nb; k++) b[(i * nb) + k] *= d;
		for (j = 0; j < CANOPY_NQ; j++) {
			const double f = M[j][i];
			if (j == i) continue;
			for (k = 0; k < CANOPY_NQ; k++) M[j][k] -= f * M[i][k];
			for (k = 0; k < nb; k++) b[(j * nb) + k] -= f * b[(i * nb) + k];
		}
	}
}

/* カラムの 1 層の応答 (canopy_column の説明の R, T, e, α, c)。cs は側壁が受ける割合 */
typedef struct {
	double R[CANOPY_NQ][CANOPY_NQ], T[CANOPY_NQ][CANOPY_NQ];
	double es[CANOPY_NQ], cl[CANOPY_NQ], cs[CANOPY_NQ];
	double pl, ps, al;              /* 湧き出しのうち同じ層で葉 / 側壁が受ける割合、α */
} clay_t;

static void layer_coef(double k0, double gs, double omega, double h, double tn, clay_t *L)
{
	double tr[CANOPY_NQ];
	int i, j;

	L->pl = L->ps = 0.0;
	for (i = 0; i < CANOPY_NQ; i++) {
		const double mu = canopy_mu[i], w = canopy_wq[i];
		const double kl = k0 / mu;
		const double ks = (gs * sqrt(1.0 - (mu * mu))) / (mu * tn);
		const double x = (kl + ks) * h;
		const double lf = (ks > 0.0) ? (kl / (kl + ks)) : 1.0;
		const double c = -expm1(-x);
		const double q = (x > 0.0) ? (c / x) : 1.0;
		tr[i] = exp(-x);
		L->es[i] = 0.5 * w * q;
		L->cl[i] = c * lf;
		L->cs[i] = c * (1.0 - lf);
		L->pl += w * (1.0 - q) * lf;
		L->ps += w * (1.0 - q) * (1.0 - lf);
	}
	L->al = 1.0 / (1.0 - (omega * L->pl));
	for (i = 0; i < CANOPY_NQ; i++) {
		for (j = 0; j < CANOPY_NQ; j++) {
			L->R[i][j] = L->es[i] * L->al * omega * L->cl[j];
			L->T[i][j] = L->R[i][j] + ((i == j) ? tr[i] : 0.0);
		}
	}
}

/*
スラブ js の 1 本のカラムを解く (冒頭「カラムの解き方」)。

  Q[m]      層 m の湧き出し [W/m²] (= ω × 預け入れ / 水平面積)
  din/uin   [CANOPY_NQ] 上面 / 下面から入る拡散流束の向きごとの値 (隣のスラブから)
  fdn/fup   層界面 (nlayer+1 点) の下向き / 上向き流束 [W/m²] (向きの和)
  qtop/qbot [CANOPY_NQ] 上面 / 下面から出る流束の向きごとの値 (和が fup[0] / fdn[n])
  *aabs     拡散場が層内で葉に吸収された総量 [W/m²]
  side      [nlayer] 側壁に当たった量 [W/m²] (NULL 可)

層の応答は、受けた光 c·in + 湧き出しが等方に散乱し直すので「対角 (素通し) +
階数 1 (散乱)」の形になる :

  反射 R_ij = e_i α ω c_j,   透過 T_ij = δ_ij exp(-x_i) + R_ij
  c_j = 向き j の光を葉が受ける割合,  α = 1 / (1 - ω × 層内で受け直す割合)

下から上への adding sweep で (R_b, S_b) を積み上げ、上から下へ流束を復元する。

側壁へ逃げる分 : 向き μ の光が鉛直面に当たる割合は 1 m あたり tanθ に比例する。
一様な放射輝度なら鉛直面の放射照度は F/2 で、流束は 1 m あたり
gside = (側壁の長さ)/(2 床面積) の割合で側壁に当たるので、その和が gside に
なるように向きへ配る。鏡面の側壁は光を返すので含めない (gside = 0)。

一様な放射輝度からのずれは side_ratio で補正する。
*/
void canopy_column(const ppfd_t *p, int js, double omega, const double *Q, const double *din, const double *uin,
                   double *fdn, double *fup, double *qtop, double *qbot, double *aabs, double *side)
{
	enum { NQ = CANOPY_NQ };
	const cslab_t *sl = &p->slab[js];
	const int n = p->canopy.nlayer;
	const double h = (sl->ztop - sl->zbot) / n;
	const double k0 = sl->k0 * sl->a;
	const double gs = (sl->gside > 0.0) ? (sl->gside * side_ratio(k0 / (2.0 * sl->gside), omega)) : 0.0;
	double M[NQ][NQ], tn = 0.0;
	clay_t *lay = (clay_t *)xmalloc((size_t)n * sizeof(clay_t));
	double *Rb = (double *)xcalloc((size_t)(n + 1) * NQ * NQ, sizeof(double));
	double *Sb = (double *)xcalloc((size_t)(n + 1) * NQ, sizeof(double));
	double *D = (double *)xcalloc((size_t)(n + 1) * NQ, sizeof(double));
	double *U = (double *)xcalloc((size_t)(n + 1) * NQ, sizeof(double));
	int    m, i, j, k;

	for (i = 0; i < NQ; i++) tn += 2.0 * canopy_wq[i] * sqrt(1.0 - (canopy_mu[i] * canopy_mu[i]));
	for (m = 0; m < n; m++) {
		const double *ge = (p->cgedge != NULL) ? &p->cgedge[(js * n) + m] : NULL;
		if ((m > 0) && ((gs <= 0.0) || (ge == NULL) || (ge[0] == ge[-1]))) lay[m] = lay[m - 1];
		else layer_coef(k0, (ge != NULL) ? (gs * ge[0]) : gs, omega, h, tn, &lay[m]);
	}

	/* 下面より下 : 鏡面の床で戻る分だけ反射する (向きは変わらない)。uin は下のスラブから */
	for (i = 0; i < NQ; i++) {
		Rb[(((n * NQ) + i) * NQ) + i] = p->crbot[js];
		Sb[(n * NQ) + i] = uin[i];
	}
	for (m = n - 1; m >= 0; m--) {
		const clay_t *L = &lay[m];
		/* 層の下の界面 : d = T d0 + R u + s, u = Rb d + Sb -> (I - R Rb) d = T d0 + R Sb + s */
		const double *B = &Rb[(size_t)(m + 1) * NQ * NQ];
		const double *S = &Sb[(size_t)(m + 1) * NQ];
		double d[NQ * (NQ + 1)], u[NQ][NQ + 1];
		for (i = 0; i < NQ; i++) {
			double a = L->es[i] * L->al * Q[m];
			for (j = 0; j < NQ; j++) {
				double g = 0.0;
				for (k = 0; k < NQ; k++) g += L->R[i][k] * B[(k * NQ) + j];
				M[i][j] = ((i == j) ? 1.0 : 0.0) - g;
				d[(i * (NQ + 1)) + j] = L->T[i][j];
				a += L->R[i][j] * S[j];
			}
			d[(i * (NQ + 1)) + NQ] = a;
		}
		solve_q(M, d, NQ + 1);
		for (i = 0; i < NQ; i++) {
			for (j = 0; j <= NQ; j++) {
				double a = (j == NQ) ? S[i] : 0.0;
				for (k = 0; k < NQ; k++) a += B[(i * NQ) + k] * d[(k * (NQ + 1)) + j];
				u[i][j] = a;
			}
		}
		for (i = 0; i < NQ; i++) {
			for (j = 0; j <= NQ; j++) {
				double a = (j == NQ) ? (L->es[i] * L->al * Q[m]) : L->R[i][j];
				for (k = 0; k < NQ; k++) a += L->T[i][k] * u[k][j];
				if (j == NQ) Sb[(m * NQ) + i] = a;
				else Rb[(((m * NQ) + i) * NQ) + j] = a;
			}
		}
	}

	/* 上面 : d_0 = din + crtop u_0, u_0 = Rb_0 d_0 + Sb_0 (crtop : 鏡面の天井で同じ面へ戻る分) */
	for (i = 0; i < NQ; i++) {
		for (j = 0; j < NQ; j++) M[i][j] = ((i == j) ? 1.0 : 0.0) - (p->crtop[js] * Rb[(i * NQ) + j]);
		D[i] = din[i] + (p->crtop[js] * Sb[i]);
	}
	solve_q(M, D, 1);
	for (i = 0; i < NQ; i++) {
		U[i] = Sb[i];
		for (j = 0; j < NQ; j++) U[i] += Rb[(i * NQ) + j] * D[j];
	}

	*aabs = 0.0;
	for (m = 0; m < n; m++) {
		const clay_t *L = &lay[m];
		const double *B = &Rb[(size_t)(m + 1) * NQ * NQ];
		const double *S = &Sb[(size_t)(m + 1) * NQ];
		const double *d0 = &D[(size_t)m * NQ];
		double *d1 = &D[(size_t)(m + 1) * NQ], *u1 = &U[(size_t)(m + 1) * NQ];
		double cap = 0.0, wall = 0.0, src;
		for (i = 0; i < NQ; i++) {
			d1[i] = L->es[i] * L->al * Q[m];
			for (j = 0; j < NQ; j++) {
				double g = 0.0;
				for (k = 0; k < NQ; k++) g += L->R[i][k] * B[(k * NQ) + j];
				M[i][j] = ((i == j) ? 1.0 : 0.0) - g;
				d1[i] += (L->T[i][j] * d0[j]) + (L->R[i][j] * S[j]);
			}
		}
		solve_q(M, d1, 1);
		for (i = 0; i < NQ; i++) {
			u1[i] = S[i];
			for (j = 0; j < NQ; j++) u1[i] += B[(i * NQ) + j] * d1[j];
		}
		/* 層で受けた光。src = 散乱し直した分を含む湧き出しの総量 */
		for (i = 0; i < NQ; i++) {
			cap  += L->cl[i] * (d0[i] + u1[i]);
			wall += L->cs[i] * (d0[i] + u1[i]);
		}
		src = L->al * (Q[m] + (omega * cap));
		*aabs += (1.0 - omega) * (cap + (L->pl * src));
		if (side != NULL) side[m] = wall + (L->ps * src);
	}

	for (m = 0; m <= n; m++) {
		fdn[m] = 0.0;
		fup[m] = 0.0;
		for (i = 0; i < NQ; i++) {
			fdn[m] += D[(m * NQ) + i];
			fup[m] += U[(m * NQ) + i];
		}
	}
	for (i = 0; i < NQ; i++) {
		qtop[i] = U[i];
		qbot[i] = D[(n * NQ) + i];
	}

	free(lay);
	free(Rb);
	free(Sb);
	free(D);
	free(U);
}
