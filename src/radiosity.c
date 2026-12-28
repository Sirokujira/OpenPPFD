/*
radiosity.c

壁面間の相互反射 (ラジオシティ)。波長ビンごとに独立な線形系

    B_i = ρ_i ( Ed_i + Σ_j F_ij τ_ij B_j )

を Jacobi 反復で解く。B は放射発散度 [W/m²]、Ed は直接放射照度、
τ_ij は群落スラブによるパッチ間の透過率 (対の中の経路長の分布を 2 点
Gauss 則に縮めたもの。formfactor.c の canopy_plen を参照)。ρ_i < 1 なので反復行列のスペクトル半径は 1 未満、
必ず収束する。

波長を外側ループにすると τ_ij の exp() が波長ごと 1 回 (2 点) で済み、反復の
内側では行列積だけになる。光源の放射束が 0 のビンは丸ごと飛ばす。
*/

#include "ppfd.h"

/* 群落の側面から側壁パッチ i へ当たる散乱光 [W/m²] */
static double canopy_side_irr(const ppfd_t *p, int i, int il)
{
	const double *f = &p->csfr[(size_t)i * p->cnl];
	double g = 0.0;
	int    m;

	for (m = 0; m < p->cnl; m++) {
		if (f[m] > 0.0) g += f[m] * p->cside[((size_t)m * p->nlam) + il];
	}
	/* 通路に面したベッドの側面から出る光 */
	for (m = 0; m < p->nsf; m++) {
		g += p->csfp[((size_t)i * p->nsf) + m] * p->csfm[((size_t)m * p->nlam) + il];
	}
	return g;
}

/* 群落を通る経路の減衰を掛けた形態係数 M [n*n] (鏡面で折り返す経路も足す) */
static void canopy_matrix(const ppfd_t *p, double kext, double *M)
{
	const int n = p->npatch;
	int i, j, t;

#ifdef _OPENMP
#pragma omp parallel for private(j) schedule(static)
#endif
	for (i = 0; i < n; i++) {
		for (j = 0; j < n; j++) {
			const size_t k = ((size_t)i * n) + j;
			M[k] = p->ff[k] * plen_trans(&p->plen[k * PLEN_N], kext);
		}
	}
	/* 鏡面拡張 : 鏡像経路それぞれの経路長で減衰させて加算する */
	for (t = 0; t < p->nst; t++) {
		const double *fs = &p->ffs[(size_t)t * n * n];
		const float  *ps = &p->plens[(size_t)t * n * n * PLEN_N];
#ifdef _OPENMP
#pragma omp parallel for private(j) schedule(static)
#endif
		for (i = 0; i < n; i++) {
			for (j = 0; j < n; j++) {
				const size_t k = ((size_t)i * n) + j;
				M[k] += fs[k] * plen_trans(&ps[k * PLEN_N], kext);
			}
		}
	}
}

/*
パッチの放射照度の小さなずれ e [npatch*nlam] を、くり返し反射した後のずれに置き換える :
x = e + F (ρ x)。解そのものではなく警告の見積もり (refine_patches) に使うので、残りが
1% になれば止める (群落の散乱で戻る分は含まない)。
*/
void radiosity_spread(const ppfd_t *p, double *e)
{
	const int n = p->npatch, nl = p->nlam;
	double *M = p->canopy.on ? (double *)xmalloc((size_t)n * n * sizeof(double)) : NULL;
	double *b = (double *)xmalloc((size_t)n * sizeof(double));     /* 直前の反射で増えた分 */
	double *g = (double *)xmalloc((size_t)n * sizeof(double));
	int    il, i, iter;

	for (il = 0; il < nl; il++) {
		const double *F = p->ff;
		double e0 = 0.0;
		for (i = 0; i < n; i++) {
			b[i] = e[((size_t)i * nl) + il];
			if (fabs(b[i]) > e0) e0 = fabs(b[i]);
		}
		if (e0 <= 0.0) continue;
		if (M != NULL) {
			canopy_matrix(p, canopy_kext(p, il), M);
			F = M;
		}
		for (iter = 0; iter < 500; iter++) {
			double d = 0.0;
			for (i = 0; i < n; i++) b[i] *= p->mat[p->patch[i].imat].rho[il];
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
			for (i = 0; i < n; i++) {
				const double *Fi = &F[(size_t)i * n];
				double s = 0.0;
				int    j;
				for (j = 0; j < n; j++) s += Fi[j] * b[j];
				g[i] = s;
			}
			for (i = 0; i < n; i++) {
				b[i] = g[i];
				e[((size_t)i * nl) + il] += g[i];
				if (fabs(g[i]) > d) d = fabs(g[i]);
			}
			if (d <= 0.01 * e0) break;
		}
	}
	if (M != NULL) free(M);
	free(b);
	free(g);
}

#define LOCAL_FLOOR 1e-12        /* これより暗いパッチは相対誤差を見ない (最大との比) */
#define LOCAL_TOL   100.0

void solve_radiosity(ppfd_t *p)
{
	const int n = p->npatch;
	const int nl = p->nlam;
	double  *M = NULL;
	double  *Bold, *Bnew;
	double  *Bfull = NULL;
	double  *ctmp = NULL;                   /* [2*nslab] 前の反復の面の流束 (収束判定) */
	const int scat = p->canopy.on && p->canopy.scatter;
	const int multi = scat && ((p->nslab > 1) || (p->nsf > 0));  /* 群落どうしのやりとりがある */
	int      il;
	int      itermax = 0;
	int      nonconv = 0;
	double   residmax = 0.0;

	p->B = (double *)xcalloc((size_t)n * nl, sizeof(double));
	p->Einc = (double *)xmalloc((size_t)n * nl * sizeof(double));
	memcpy(p->Einc, p->Ed, (size_t)n * nl * sizeof(double));

	if (p->canopy.on) {
		M = (double *)xmalloc((size_t)n * n * sizeof(double));
	}
	Bold = (double *)xcalloc((size_t)n, sizeof(double));
	Bnew = (double *)xcalloc((size_t)n, sizeof(double));
	if (scat) Bfull = (double *)xcalloc((size_t)n * nl, sizeof(double));
	if (scat) ctmp = (double *)xcalloc((size_t)(2 * p->nslab), sizeof(double));

	for (il = 0; il < nl; il++) {
		const double *F;
		double kext = 0.0;
		double emax = 0.0;
		int    i, iter, active = 0;

		/* このビンに光が入っているか */
		for (i = 0; i < n; i++) {
			if (p->Ed[((size_t)i * nl) + il] > 0.0) {
				active = 1;
				break;
			}
		}
		if (scat) {
			int m;
			for (m = 0; m < p->cnl; m++) {
				if (p->cdep[((size_t)m * nl) + il] > 0.0) active = 1;
			}
		}
		if (!active) continue;

		/* 反射率が全パッチで 0 なら相互反射は無い */
		for (i = 0; i < n; i++) {
			const double r = p->mat[p->patch[i].imat].rho[il];
			if (r > emax) emax = r;
		}
		if ((emax <= 0.0) && !scat) continue;

		if (p->canopy.on) {
			kext = canopy_kext(p, il);
			canopy_matrix(p, kext, M);
			F = M;
		}
		else {
			F = p->ff;
		}

		/* 初期値 : 直接光による 1 回反射 */
		for (i = 0; i < n; i++) {
			Bold[i] = p->mat[p->patch[i].imat].rho[il] * p->Ed[((size_t)i * nl) + il];
		}

		/*
		収束判定は「残りの誤差」で行う。Jacobi 反復の 1 回の変化 r_k は優勢な
		固有値 λ で幾何級数的に減るので、真の解までの残りは r_k λ / (1 - λ) 程度
		ある。λ は反射率に近く、反射率の高いキャビティ (白いフィルム 0.95〜0.99)
		では r_k だけで止めると残りが 1/(1 - λ) 倍大きい (ρ = 0.99 で PPFD が
		-13% のまま「収束」していた)。λ を連続する r の比で見積もり、
		r_k / (1 - λ) が判定値を下回るまで回す。
		*/
		double rprev = -1.0, lprev = -1.0;
		for (iter = 0; iter < p->maxiter; iter++) {
			double dmax = 0.0, bmax = 0.0, cdmax = 0.0, cmax = 0.0, rloc = 0.0;
			if (scat) {
				/*
				群落の拡散場を現在の B から解き直す。反復行列の一部として
				扱うので、収束すれば直接光・壁・群落が同時に整合する。
				スラブが複数あると、向かい合う面どうしのやりとりも反復で
				整合させるので、面の流束の変化も収束判定に入れる (壁が全部
				黒くて B が 0 でも、スラブどうしのやりとりは反復が要る)。
				*/
				double aw = 0.0, sw = 0.0;
				int    js;
				for (js = 0; multi && (js < p->nslab); js++) {
					ctmp[2 * js]       = p->cbtop[((size_t)js * nl) + il];
					ctmp[(2 * js) + 1] = p->cbbot[((size_t)js * nl) + il];
				}
				canopy_field(p, il, Bfull, &aw, &sw);
				for (js = 0; multi && (js < p->nslab); js++) {
					const double et = p->cbtop[((size_t)js * nl) + il];
					const double eb = p->cbbot[((size_t)js * nl) + il];
					const double d1 = fabs(et - ctmp[2 * js]), d2 = fabs(eb - ctmp[(2 * js) + 1]);
					if (d1 > cdmax) cdmax = d1;
					if (d2 > cdmax) cdmax = d2;
					if (et > cmax) cmax = et;
					if (eb > cmax) cmax = eb;
				}
				for (js = 0; multi && (js < p->nslab); js++) {
					const double et = p->cbtop[((size_t)js * nl) + il];
					const double eb = p->cbbot[((size_t)js * nl) + il];
					if (et > LOCAL_FLOOR * cmax) rloc = fmax(rloc, fabs(et - ctmp[2 * js]) / et);
					if (eb > LOCAL_FLOOR * cmax) rloc = fmax(rloc, fabs(eb - ctmp[(2 * js) + 1]) / eb);
				}
			}

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
			for (i = 0; i < n; i++) {
				const double *Fi = &F[(size_t)i * n];
				double g = p->Ed[((size_t)i * nl) + il];
				int    j;
				for (j = 0; j < n; j++) {
					g += Fi[j] * Bold[j];
				}
				if (scat) {
					int js;
					for (js = 0; js < p->nslab; js++) {
						const size_t ks = ((size_t)js * n) + i;
						const size_t kl = ((size_t)js * nl) + il;
						g += (p->cffup[ks] * p->cbtop[kl]) + (p->cffdn[ks] * p->cbbot[kl]);
					}
					g += canopy_side_irr(p, i, il);
				}
				Bnew[i] = p->mat[p->patch[i].imat].rho[il] * g;
			}

			for (i = 0; i < n; i++) {
				const double d = fabs(Bnew[i] - Bold[i]);
				if (d > dmax) dmax = d;
				if (Bnew[i] > bmax) bmax = Bnew[i];
			}
			for (i = 0; i < n; i++) {
				if (Bnew[i] > LOCAL_FLOOR * bmax) rloc = fmax(rloc, fabs(Bnew[i] - Bold[i]) / Bnew[i]);
				Bold[i] = Bnew[i];
				if (scat) Bfull[((size_t)i * nl) + il] = Bold[i];
			}

			if (iter + 1 > itermax) itermax = iter + 1;
			{
				double r, lam, reff, lloc;
				if (multi) {
					const double rb = (bmax > 0.0) ? (dmax / bmax) : 0.0;
					const double rc = (cmax > 0.0) ? (cdmax / cmax) : 0.0;
					if ((bmax <= 0.0) && (cmax <= 0.0)) break;
					r = (rb > rc) ? rb : rc;
				}
				else {
					if (bmax <= 0.0) break;
					r = dmax / bmax;
				}
				/* 減衰率の見積もり (はじめの数回は揺れるので 1 未満に切り詰めるだけ) */
				lam = ((rprev > 0.0) && (iter >= 2)) ? (r / rprev) : 0.0;
				if (lam < 0.0) lam = 0.0;
				if (lam > 0.999999) lam = 0.999999;
				reff = r / (1.0 - lam);
				rprev = r;
				/*
				いちばん明るいパッチとの比だけで見ると、棚板で仕切った暗い段が
				収束する前に止まる (上の段が 3 万倍明るいと -29%)。パッチごとの
				比でも残りの誤差を見る (判定値の LOCAL_TOL 倍。仕切りの無い部屋では
				先に満たすので、止まる回数も値も変わらない)。
				*/
				lloc = ((lprev > 0.0) && (iter >= 2)) ? (rloc / lprev) : 0.0;
				if (lloc > 0.999999) lloc = 0.999999;
				lprev = rloc;
				if ((reff < p->converg) && (rloc / (1.0 - lloc) < LOCAL_TOL * p->converg)) {
					if (reff > residmax) residmax = reff;
					break;
				}
				if (iter == p->maxiter - 1) {
					if (reff > residmax) residmax = reff;
					nonconv++;
				}
			}
		}

		/* 入射放射照度 (エネルギー収支の診断に使う) */
		if (scat) {
			double aw = 0.0, sw = 0.0;
			canopy_field(p, il, Bfull, &aw, &sw);
			p->cabs[il] = aw;
			p->cscat_out += sw;
		}
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
		for (i = 0; i < n; i++) {
			const double *Fi = &F[(size_t)i * n];
			double g = p->Ed[((size_t)i * nl) + il];
			int    j;
			for (j = 0; j < n; j++) {
				g += Fi[j] * Bold[j];
			}
			if (scat) {
				int js;
				for (js = 0; js < p->nslab; js++) {
					const size_t ks = ((size_t)js * n) + i;
					const size_t kl = ((size_t)js * nl) + il;
					g += (p->cffup[ks] * p->cbtop[kl]) + (p->cffdn[ks] * p->cbbot[kl]);
				}
				g += canopy_side_irr(p, i, il);
			}
			p->Einc[((size_t)i * nl) + il] = g;
			p->B[((size_t)i * nl) + il] = p->mat[p->patch[i].imat].rho[il] * g;
		}
	}

	p->niter = itermax;
	p->resid = residmax;
	p->nonconv = nonconv;

	free(Bold);
	free(Bnew);
	if (Bfull != NULL) free(Bfull);
	if (ctmp != NULL) free(ctmp);
	if (M != NULL) free(M);
}
