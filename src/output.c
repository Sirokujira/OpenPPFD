/*
output.c

ppfd.log (人間向け) と CSV (機械読み取り / GUI 向け) の出力。

一般照明 (lm / lx / lm/W) と植物用 (µmol/m²/s / µmol/J) を必ず並べて
出すのが本ソルバーの主眼。同じ器具でも視感度曲線 V(λ) と光合成の
光量子換算では効率の順位が入れ替わるため、両方を見ないと設計を誤る。
*/

#include "ppfd.h"

/* 測定面の 1 セル分のスペクトルへのポインタ */
#define TCELL(t, ic, nl) (&(t)->E[(size_t)(ic) * (nl)])

/* 測定面の統計 */
typedef struct {
	double avg, min, max, cv, u0;
	double ypfd, epar, lux, irr, rfr, dli;
	double *espec;                  /* 面平均スペクトル [W/m²] (呼び出し側で free) */
} tstat_t;

static void target_stat(const ppfd_t *p, const target_t *t, tstat_t *st)
{
	const int nl = p->nlam;
	const int ncell = t->nx * t->ny;
	double sum = 0.0, sum2 = 0.0, fr;
	int    ic, il;

	st->espec = (double *)xcalloc((size_t)nl, sizeof(double));
	st->min = 1e300;
	st->max = -1e300;

	for (ic = 0; ic < ncell; ic++) {
		const double *E = TCELL(t, ic, nl);
		const double q = calc_ppfd(p, E);
		sum += q;
		sum2 += q * q;
		if (q < st->min) st->min = q;
		if (q > st->max) st->max = q;
		for (il = 0; il < nl; il++) st->espec[il] += E[il];
	}
	for (il = 0; il < nl; il++) st->espec[il] /= ncell;

	st->avg = sum / ncell;
	{
		const double var = (sum2 / ncell) - (st->avg * st->avg);
		st->cv = (st->avg > 0.0) ? (sqrt((var > 0.0) ? var : 0.0) / st->avg) : 0.0;
	}
	st->u0 = (st->avg > 0.0) ? (st->min / st->avg) : 0.0;

	st->ypfd = calc_ypfd(p, st->espec);
	st->epar = calc_epar(p, st->espec);
	st->lux  = calc_lux(p, st->espec);
	st->irr  = calc_irradiance(p, st->espec);
	st->dli  = st->avg * p->photoperiod * 3600.0 * 1e-6;

	/* R:FR は狭帯域 (660±5 nm / 730±5 nm) の光量子束比 */
	fr = calc_bandppf(p, st->espec, 725.0, 735.0);
	st->rfr = (fr > 0.0) ? (calc_bandppf(p, st->espec, 655.0, 665.0) / fr) : 0.0;
}

/*
R:FR は 10 nm 幅の帯域の比なので、細い線・帯域の途中で終わる波長範囲・粗い刻みで
大きくずれる (既定の 5 nm 刻みで 660 + 733 nm の線が +43%)。光源の合計について、ビンに
分ける前のスペクトルの割合 (bred / bfr) とビンから数えた割合を比べ、5% を超えたら知らせる。
*/
/* スペクトルの光量子のうち [a, b] に入る割合 : ビンで数えた値と、細分した重みでの値 */
static void band_share(const ppfd_t *p, const spec_t *s, double a, double b, double *bin, double *fine)
{
	const double hf = p->dlam / NFINE, lo = p->lam[0] - (0.5 * p->dlam);
	double tb = 0.0, tf = 0.0;
	int    i;

	*bin = *fine = 0.0;
	for (i = 0; i < p->nlam; i++) {
		tb += s->w[i] * p->lam[i];
		*bin += s->w[i] * p->lam[i] * band_weight(p, i, a, b);
	}
	for (i = 0; i < p->nlam * NFINE; i++) {
		const double l0 = lo + (i * hf), l1 = l0 + hf;
		const double w = (fmin(l1, b) - fmax(l0, a)) / hf;
		tf += s->fine[i] * 0.5 * (l0 + l1);
		if (w > 0.0) *fine += s->fine[i] * 0.5 * (l0 + l1) * ((w < 1.0) ? w : 1.0);
	}
	if (tb > 0.0) *bin /= tb;
	if (tf > 0.0) *fine /= tf;
}

/* 光を出す灯具が使っているスペクトルか */
static int spec_used(const ppfd_t *p, int is)
{
	int ie;
	for (ie = 0; ie < p->nemit; ie++) {
		if ((p->emit[ie].ispec == is) && (p->emit[ie].flux > 0.0)) return 1;
	}
	return 0;
}

/*
ビンの中は一様とみなすので、帯域の端のビンを細いピークが通ると、内側と外側の
分け方がずれる (405 nm・半値全幅 10 nm の PPF が 5 nm 刻みで -3%、10 nm 刻みで -15%)。
光源の光量子の 1% を超えて数え違えるなら知らせる。
*/
static void warn_band_edges(ppfd_t *p)
{
	const double hf = p->dlam / NFINE, lo = p->lam[0] - (0.5 * p->dlam);
	int is, ib, i;

	for (is = 0; is < p->nspec; is++) {
		const spec_t *s = &p->spec[is];
		double vb = 0.0, vf = 0.0;
		int    told = 0;
		if (!spec_used(p, is) || (s->fine == NULL)) continue;
		for (ib = -1; ib < p->nband; ib++) {
			const char *name = (ib < 0) ? "PAR (400-700 nm)" : p->band[ib].name;
			double b, f;
			band_share(p, s, (ib < 0) ? 400.0 : p->band[ib].lam1, (ib < 0) ? 700.0 : p->band[ib].lam2, &b, &f);
			if (fabs(b - f) <= 0.01) continue;
			plog(p, "  * warning : spectrum \"%s\" has a narrow peak at the edge of %s : %.1f %% of its photons are counted "
				"there (should be %.1f %%); use a finer wavelength step\n", s->name, name, 100.0 * b, 100.0 * f);
			if (told++ > 0) continue;               /* 隣り合う帯域は同じ端で一緒にずれる */
			fprintf(stderr, "*** warning : spectrum \"%s\" is not resolved at the edge of %s (counts %.1f %% instead of "
				"%.1f %% of its photons; use a finer wavelength step)\n", s->name, name, 100.0 * b, 100.0 * f);
		}
		/* lx / lm : V(λ) はビンの中心の値 */
		for (i = 0; i < p->nlam; i++) vb += s->w[i] * p->vlambda[i];
		for (i = 0; i < p->nlam * NFINE; i++) vf += s->fine[i] * vlambda_at(lo + ((i + 0.5) * hf));
		if ((vf > 0.01) && (fabs((vb / vf) - 1.0) > 0.01)) {
			plog(p, "  * warning : lx / lm of spectrum \"%s\" are %+.1f %% off on this wavelength grid (also lamps given by "
				"lumens); use a finer step\n", s->name, 100.0 * ((vb / vf) - 1.0));
			fprintf(stderr, "*** warning : lx / lm of spectrum \"%s\" are about %.1f %% off (also lamps given by lumens; "
				"use a finer wavelength step)\n", s->name, 100.0 * fabs((vb / vf) - 1.0));
		}
	}
}

/*
全部の灯具の光を合わせた R:FR が合っていても、棚で仕切った段のように一部の灯具だけが
照らす面ではずれうる。面ごとに、スペクトル別の直接光と反射光 (lamp_light) から正しい比を
見積もって比べる。直接光だけで見ると、上向きの灯具で反射光だけが届く段の +43% を見落とす。
*/
static void warn_rfr_targets(ppfd_t *p)
{
	const int ns = p->nspec, nreal = p->nemit;
	double  *r = (double *)xcalloc((size_t)ns * 2, sizeof(double)), *f = &r[ns];
	double  *T;                     /* [スペクトル][測定面][nlam] 灯具のスペクトルごとの、面に届く光 */
	ppfd_t  *q = (ppfd_t *)xmalloc(sizeof(ppfd_t));
	int      is, it, ie, il, bad = 0;

	*q = *p;
	q->emit = (emitter_t *)xmalloc((size_t)(nreal + 1) * sizeof(emitter_t));
	for (is = 0; is < ns; is++) {
		for (il = 0; il < p->nlam; il++) {
			r[is] += p->spec[is].w[il] * band_weight(p, il, 655.0, 665.0);
			f[is] += p->spec[is].w[il] * band_weight(p, il, 725.0, 735.0);
		}
		/* どのスペクトルも数え違えていなければ、面ごとに見ることはない */
		if ((fabs(r[is] - p->spec[is].bred) > 0.02 * fmax(r[is], p->spec[is].bred))
		 || (fabs(f[is] - p->spec[is].bfr) > 0.02 * fmax(f[is], p->spec[is].bfr))) bad = 1;
	}
	T = (double *)xcalloc((size_t)ns * p->ntarget * p->nlam + 1, sizeof(double));
	for (is = 0; bad && (is < ns); is++) {
		q->nemit = 0;
		for (ie = 0; ie < nreal; ie++) {
			if (p->emit[ie].ispec == is) q->emit[q->nemit++] = p->emit[ie];
		}
		if (q->nemit > 0) lamp_light(p, q, &T[(size_t)is * p->ntarget * p->nlam]);
	}
	for (it = 0; bad && (it < p->ntarget); it++) {
		const target_t *t = &p->target[it];
		double cr = 0.0, cf = 0.0, tr = 0.0, tf = 0.0, tot = 0.0;    /* 計算の / 正しい 赤と遠赤 */
		for (is = 0; is < ns; is++) {
			const double *E = &T[(((size_t)is * p->ntarget) + it) * p->nlam];
			double er = 0.0, ef = 0.0, es = 0.0;
			for (il = 0; il < p->nlam; il++) {
				const double w = E[il] * p->lam[il];
				er += w * band_weight(p, il, 655.0, 665.0);
				ef += w * band_weight(p, il, 725.0, 735.0);
				es += w;
			}
			tot += es;
			cr += er;
			cf += ef;
			/* 刻みで 0 になった帯域は、その光の全体に対する割合で補う */
			tr += (r[is] > 0.0) ? (er * p->spec[is].bred / r[is]) : (es * p->spec[is].bred);
			tf += (f[is] > 0.0) ? (ef * p->spec[is].bfr / f[is]) : (es * p->spec[is].bfr);
		}
		if ((tot <= 0.0) && (p->mc_n > 0)) {
			/* 光子追跡で直接光が届かない面 : どの光源の光がどれだけ混ざるか分からない */
			plog(p, "  * warning : target \"%s\" : a lamp spectrum is not resolved by the wavelength grid in 655-665 or 725-735 nm; "
				"R:FR may be off (use a finer step)\n", t->name);
			fprintf(stderr, "*** warning : target \"%s\" : R:FR may not be resolved by the wavelength grid (use a finer wavelength step)\n",
				t->name);
			continue;
		}
		if ((tot <= 0.0) || (fmax(cr, tr) < 1e-3 * tot) || (fmax(cf, tf) < 1e-3 * tot)) continue;
		if (fabs((cr * tf) - (tr * cf)) <= 0.05 * tr * cf) continue;
		plog(p, "  * warning : target \"%s\" : R:FR of the light that reaches it is not resolved by the wavelength grid : %.4g as "
			"computed, %.4g for their spectra (use a finer step)\n", t->name, (cf > 0.0) ? (cr / cf) : 0.0, (tf > 0.0) ? (tr / tf) : 0.0);
		fprintf(stderr, "*** warning : target \"%s\" : R:FR is not resolved by the wavelength grid (use a finer wavelength step)\n",
			t->name);
	}
	free(q->emit);
	free(q);
	free(T);
	free(r);
}

static void warn_rfr(ppfd_t *p)
{
	double tr = 0.0, tf = 0.0, br = 0.0, bf = 0.0, er = 0.0, ef = 0.0, sum = 0.0, e;
	double rl = 1e300, rh = 0.0, fl = 1e300, fh = 0.0;     /* 刻みで見た / 元の、赤・遠赤それぞれの比の範囲 */
	int    ie, il;

	if (p->dlam > 10.0 + 1e-9) return;            /* 刻みの警告が別に出る */
	for (ie = 0; ie < p->nemit - p->nimage; ie++) {
		const emitter_t *em = &p->emit[ie];
		const spec_t    *s = &p->spec[em->ispec];
		double r = 0.0, f = 0.0;
		for (il = 0; il < p->nlam; il++) {
			r += s->w[il] * band_weight(p, il, 655.0, 665.0);
			f += s->w[il] * band_weight(p, il, 725.0, 735.0);
		}
		sum += em->flux;
		tr += em->flux * s->bred;
		tf += em->flux * s->bfr;
		br += em->flux * r;
		bf += em->flux * f;
		er += em->flux * fabs(r - s->bred);
		ef += em->flux * fabs(f - s->bfr);
		if ((em->flux > 0.0) && ((s->bred > 1e-6) || (r > 1e-6))) {
			const double q = (s->bred > 0.0) ? (r / s->bred) : 1e300;
			rl = fmin(rl, q);
			rh = fmax(rh, q);
		}
		if ((em->flux > 0.0) && ((s->bfr > 1e-6) || (f > 1e-6))) {
			const double q = (s->bfr > 0.0) ? (f / s->bfr) : 1e300;
			fl = fmin(fl, q);
			fh = fmax(fh, q);
		}
	}
	/* 範囲が遠赤の帯域を全く含まなければ、比は「決まらない」と測定面ごとに出る */
	if (p->lam[p->nlam - 1] + (0.5 * p->dlam) <= 725.0) return;
	/* 遠赤か赤がほとんど無い光源では R:FR を使わないので黙っている */
	if ((sum <= 0.0) || (((tf > bf) ? tf : bf) < 1e-3 * sum) || (((tr > br) ? tr : br) < 1e-3 * sum)) return;
	e = (er / ((tr > br) ? tr : br)) + (ef / ((tf > bf) ? tf : bf));
	/*
	同じ向きの誤差は比で打ち消し合う。どの灯具の光がどう混ざっても、比のずれは
	(赤の比の範囲) / (遠赤の比の範囲) に収まる (スペクトルが 1 種類なら厳密)。
	*/
	if ((rl > 0.0) && (fl > 0.0) && (rh < 1e6) && (fh < 1e6)) e = fmin(e, fmax((rh / fl) - 1.0, 1.0 - (rl / fh)));
	if (e <= 0.05) {
		warn_rfr_targets(p);
		return;
	}
	if ((tf > 0.0) && (bf > 0.0) && (tr > 0.0)) {
		plog(p, "  * warning : R:FR is not resolved by the wavelength grid : %.4g for the lamps as computed, %.4g for their "
			"spectra (use a finer step, and a range that covers 655-665 and 725-735 nm)\n", br / bf, tr / tf);
	}
	else {
		plog(p, "  * warning : R:FR is not resolved by the wavelength grid (use a finer step, and a range that covers "
			"655-665 and 725-735 nm)\n");
	}
	fprintf(stderr, "*** warning : R:FR is not resolved by the wavelength grid (use a finer wavelength step, and a range "
		"that covers 655-665 and 725-735 nm)\n");
}

void output_log(ppfd_t *p)
{
	const int nl = p->nlam;
	double  lm_total = 0.0;
	double  awall = 0.0, ewall = 0.0;
	int     ie, il, it, ib;

	plog(p, "\n");
	plog(p, "=== %s %d.%d.%d ===\n", PROGRAM, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
	if (p->title[0] != '\0') plog(p, "title :%s\n", p->title);
	plog(p, "chamber      : %g x %g x %g m\n", p->Lx, p->Ly, p->Lz);
	plog(p, "wavelength   : %g - %g nm, %g nm step (%d bins)\n",
		p->lam0, p->lam0 + ((nl - 1) * p->dlam), p->dlam, nl);
	if (p->ninwarn > 0) {
		/* 読み飛ばしたキー・行 (綴りの誤りなら意図した設定が効いていない) */
		int k;
		for (k = 0; (k < p->ninwarn) && (k < 16); k++) plog(p, "* input warning : %s\n", p->inwarn[k]);
		if (p->ninwarn > 16) plog(p, "* input warning : ... and %d more\n", p->ninwarn - 16);
	}
	plog(p, "sources      : %d\n", p->nemit - p->nimage);
	if (p->nimage > 0) {
		plog(p, "specular     : %d mirror images, %d bounces, truncated %.3e W\n",
			p->nimage, p->specbounce, p->spec_lost);
	}
	if (has_mirror(p) && (p->mc_n <= 0) && p->canopy.on && !p->canopy.scatter) {
		plog(p, "light cut after the last bounce = %.3e W (%.2f %% of the flux)\n",
			p->spec_cut, (p->flux_total > 0.0) ? (100.0 * p->spec_cut / p->flux_total) : 0.0);
	}
	for (ie = 0; ie < p->nemit - p->nimage; ie++) {
		/* 傾けた面光源は w の向きを取り違えやすい */
		const emitter_t *e = &p->emit[ie];
		if ((e->nu * e->nv <= 1) || (fabs(e->dir.z) >= DIR_VERT)) continue;
		plog(p, "area lamp %d  : w (%g m) runs along (%.3g %.3g %.3g), h (%g m) along (%.3g %.3g %.3g)\n", ie + 1,
			e->wsize, e->ax.x, e->ax.y, e->ax.z, e->hsize, e->ay.x, e->ay.y, e->ay.z);
	}
	plog(p, "photoperiod  : %g h/day\n", p->photoperiod);
	for (ie = 0; ie < p->nocc; ie++) {
		const occluder_t *o = &p->occ[ie];
		plog(p, "occluder     : %-10s x %g..%g, y %g..%g, z %g..%g m, %s\n",
			o->name, o->x0, o->x1, o->y0, o->y1, o->z0, o->z1, p->mat[o->imat].name);
	}
	for (ie = 0; ie < p->ncyl; ie++) {
		/* 曲面は内接多角形で近似している : 弦と円弧の最大のずれ (サジタ) を出す */
		const cyl_t *cy = &p->cyl[ie];
		const double da = (cy->a1 - cy->a0) / cy->nseg * (PI / 180.0);
		plog(p, "cylinder     : %-10s R = %g m, arc %g..%g deg, %d flat panels "
			"(inscribed polygon : sagitta %.3g m = %.2g R)\n",
			cy->name, cy->r, cy->a0, cy->a1, cy->nseg,
			cy->r * (1.0 - cos(0.5 * da)), 1.0 - cos(0.5 * da));
	}
	for (ie = 0; ie < p->npanel; ie++) {
		const panel_t *pn = &p->panel[ie];
		const vec3_t p1 = v_add(pn->org, pn->eu), p3 = v_add(pn->org, pn->ev);
		plog(p, "panel        : %-10s (%g %g %g) (%g %g %g) (%g %g %g), normal (%.4g %.4g %.4g), %s\n",
			pn->name, pn->org.x, pn->org.y, pn->org.z, p1.x, p1.y, p1.z, p3.x, p3.y, p3.z,
			pn->n.x, pn->n.y, pn->n.z, p->mat[pn->imat].name);
	}
	for (ie = 0; ie < p->nslab; ie++) {
		const cslab_t *c = &p->slab[ie];
		if (c->full) {
			plog(p, "canopy       : z = %g..%g m, LAI = %g, G = %g, leaf = %s\n",
				c->zbot, c->ztop, c->lai, c->k0, p->mat[c->imat].name);
		}
		else {
			plog(p, "canopy       : z = %g..%g m, x = %g..%g, y = %g..%g, LAI = %g, G = %g, leaf = %s\n",
				c->zbot, c->ztop, c->x0, c->x1, c->y0, c->y1, c->lai, c->k0,
				p->mat[c->imat].name);
		}
	}
	for (ie = 0; ie < p->ndist; ie++) {
		const photdist_t *d = &p->dist[ie];
		plog(p, "photometry   : %s (%s, %d x %d angles",
			d->path, d->isldt ? "EULUMDAT" : "IES LM-63", d->nc, d->ng);
		if (d->lm > 0.0) plog(p, ", rated %.4g lm", d->lm);
		if (d->watt > 0.0) plog(p, ", %.4g W", d->watt);
		plog(p, ") -- shape only, flux taken from the input file\n");
		if (!d->isldt && (d->ptype == 2 || d->ptype == 3)) {
			plog(p, "  photometric type %s (H, V : %s)\n", (d->ptype == 3) ? "A" : "B",
				(d->ptype == 3) ? "azimuth about up / elevation" : "latitude to lateral / rotation about lateral");
		}
		else if (!d->isldt && (d->ptype != 1)) {
			plog(p, "  * warning : photometric type %d is not type A/B/C; treated as type C\n", d->ptype);
		}
	}

	/* 光源側の総量 */
	for (ie = 0; ie < p->nemit - p->nimage; ie++) {
		const emitter_t *e = &p->emit[ie];
		double v = 0.0;
		for (il = 0; il < nl; il++) v += p->spec[e->ispec].w[il] * p->vlambda[il];
		lm_total += e->flux * K_MAX * v;
	}

	plog(p, "\n--- source totals ---\n");
	{
		/*
		計算する波長範囲から外れるスペクトルの分は計算に乗らない (W 欄の
		放射束は範囲内の分だけにしてある)。黙って捨てずにここで示す。
		*/
		int is;
		for (is = 0; is < p->nspec; is++) {
			if (p->spec[is].fin < 1.0) {
				plog(p, "  * spectrum \"%s\" : %.4g %% of its radiant flux lies outside %g - %g nm "
					"and is not modelled (W-rated sources keep only the in-range part)\n",
					p->spec[is].name, 100.0 * (1.0 - p->spec[is].fin),
					p->lam0 - (0.5 * p->dlam), p->lam[p->nlam - 1] + (0.5 * p->dlam));
			}
		}
		/*
		単色光は隣り合う 2 ビンへ線形に配る (光量子数は厳密)。ビンの中は一様と
		みなして帯域の割合を数えるので、配った 2 ビンが PAR の端 (400 / 700 nm)
		をまたぐと、帯域の中の線が一部しか数えられない (5 nm 刻みで 402.5 nm の
		線は 75%、10 nm 刻みで 405 nm の線は 75%)。黙って欠けさせず示す。
		*/
		for (is = 0; is < p->nspec; is++) {
			const spec_t *sc = &p->spec[is];
			double cnt = 0.0, truth;
			int    i2;
			if (sc->mono <= 0.0) continue;
			truth = ((sc->mono > 400.0) && (sc->mono < 700.0)) ? 1.0
			      : (((fabs(sc->mono - 400.0) < 1e-9) || (fabs(sc->mono - 700.0) < 1e-9)) ? 0.5 : 0.0);
			for (i2 = 0; i2 < p->nlam; i2++) cnt += sc->w[i2] * band_weight(p, i2, 400.0, 700.0);
			if (fabs(cnt - truth) > 1e-9) {
				plog(p, "  * warning : the %g nm line of spectrum \"%s\" is split across bins that straddle "
					"the PAR edge; PPF counts %.1f %% of it (should be %.0f %%). Use a wavelength step that puts "
					"the line on a bin centre\n", sc->mono, sc->name, 100.0 * cnt, 100.0 * truth);
				/* PPFD がその割合だけずれるので、ログだけにせず知らせる */
				if (spec_used(p, is) && (fabs(cnt - truth) > 0.01)) {
					fprintf(stderr, "*** warning : PPF / PPFD count %.1f %% of the %g nm line of spectrum \"%s\" (should be "
						"%.0f %%); use a wavelength step that puts the line on a bin centre\n",
						100.0 * cnt, sc->mono, sc->name, 100.0 * truth);
				}
			}
		}
		/* 同じことが R:FR の帯域と band の帯域の端でも起きる (R:FR は warn_rfr が知らせる) */
		for (is = 0; is < p->nspec; is++) {
			const spec_t *sc = &p->spec[is];
			int ib2, i2;
			if (sc->mono <= 0.0) continue;
			for (ib2 = 0; ib2 < p->nband; ib2++) {
				const double a = p->band[ib2].lam1, b = p->band[ib2].lam2;
				const double truth = ((fabs(sc->mono - a) < 1e-9) || (fabs(sc->mono - b) < 1e-9)) ? 0.5
				                   : (((sc->mono > a) && (sc->mono < b)) ? 1.0 : 0.0);
				double cnt = 0.0;
				for (i2 = 0; i2 < p->nlam; i2++) cnt += sc->w[i2] * band_weight(p, i2, a, b);
				if (fabs(cnt - truth) > 1e-9) {
					plog(p, "  * warning : band \"%s\" counts %.1f %% of the %g nm line of spectrum \"%s\" "
						"(should be %.0f %%); put the line on a bin centre\n",
						p->band[ib2].name, 100.0 * cnt, sc->mono, sc->name, 100.0 * truth);
				}
			}
		}
		warn_rfr(p);
		warn_band_edges(p);
		if (p->dlam > 10.0 + 1e-9) {
			plog(p, "  * warning : the wavelength step %g nm is coarser than the 10 nm R:FR bands "
				"(655-665 / 725-735 nm); R:FR is not resolved\n", p->dlam);
		}
		if ((p->lam0 - (0.5 * p->dlam) > 400.0 + 1e-9) || (p->lam[p->nlam - 1] + (0.5 * p->dlam) < 700.0 - 1e-9)) {
			plog(p, "  * warning : the wavelength range does not cover 400 - 700 nm; PPF / PPFD count only "
				"the computed part of PAR\n");
			/* 範囲の外へ出る光が 1% を超える灯具があるときだけ、標準エラーにも出す */
			for (is = 0; is < p->nspec; is++) {
				if (!spec_used(p, is) || (p->spec[is].fin >= 0.99)) continue;
				fprintf(stderr, "*** warning : the wavelength range does not cover 400 - 700 nm and cuts %.0f %% of the "
					"light of spectrum \"%s\"; PPF / PPFD count only the computed part\n",
					100.0 * (1.0 - p->spec[is].fin), p->spec[is].name);
			}
		}
	}
	plog(p, "radiant flux      = %12.6g W\n", p->flux_total);
	plog(p, "PPF (400-700nm)   = %12.6g umol/s\n", p->ppf_total);
	plog(p, "luminous flux     = %12.6g lm\n", lm_total);
	if (p->watt_total > 0.0) {
		plog(p, "input power       = %12.6g W\n", p->watt_total);
		plog(p, "photon efficacy   = %12.6g umol/J\n", p->ppf_watt / p->watt_total);
		plog(p, "luminous efficacy = %12.6g lm/W\n", p->lm_watt / p->watt_total);
		if (p->nwatt < p->nemit - p->nimage) {
			plog(p, "  * note : %d of %d sources have no \"input <W>\"; input power and efficacy cover only "
				"the other %d\n", p->nemit - p->nimage - p->nwatt, p->nemit - p->nimage, p->nwatt);
		}
	}
	else {
		plog(p, "input power       = (not given; add \"input <W>\" to a led/array key for efficacy)\n");
	}

	/* エネルギー収支 : 群落が無ければ壁の吸収 = 光源の放射束 (厳密) */
	for (it = 0; it < p->npatch; it++) {
		double s = 0.0;
		for (il = 0; il < nl; il++) s += p->Einc[((size_t)it * nl) + il];
		ewall += p->patch[it].area * s;
		awall += p->patch[it].area;
	}
	plog(p, "\n--- energy balance ---\n");
	plog(p, "emitted           = %12.6g W\n", p->flux_total);
	if (p->mc_n > 0) {
		/* 光子は必ずどこかで吸収されるので、収支のずれは打ち切った分だけ */
		plog(p, "absorbed by walls = %12.6g W%s\n", p->absorb_wall,
			occ_any(p) ? " (incl. occluders)" : "");
		if (p->canopy.on) {
			plog(p, "absorbed by canopy= %12.6g W (monte carlo, leaf scattering included)\n", p->absorb_canopy);
			plog(p, "canopy PPF capture= %12.6g umol/s (%.2f %% of PPF)\n",
				p->canopy_abs, (p->ppf_total > 0.0) ? (100.0 * p->canopy_abs / p->ppf_total) : 0.0);
		}
		plog(p, "truncated photons = %12.6g W (more than the interaction limit)\n", p->mc_lost);
		plog(p, "closure error     = %12.3e (should be 0; = truncated photons)\n",
			(p->flux_total > 0.0)
				? (((p->absorb_wall + p->absorb_canopy) - p->flux_total) / p->flux_total) : 0.0);
		goto targets;
	}
	plog(p, "absorbed by walls = %12.6g W%s\n", p->absorb_wall,
		occ_any(p) ? " (incl. occluders)" : "");
	plog(p, "mean wall irrad.  = %12.6g W/m2 (wall area %g m2)\n",
		(awall > 0.0) ? (ewall / awall) : 0.0, awall);
	if (p->canopy.on) {
		plog(p, "absorbed by canopy= %12.6g W%s\n", p->absorb_canopy,
			p->canopy.scatter ? "" : (has_mirror(p) ? " (residual, without the light cut by specbounce; scattering discarded)"
				: " (residual; scattering discarded)"));
		plog(p, "canopy PPF capture= %12.6g umol/s (%.2f %% of PPF)\n",
			p->canopy_abs, (p->ppf_total > 0.0) ? (100.0 * p->canopy_abs / p->ppf_total) : 0.0);
		if (!p->canopy.scatter && (fabs(p->leafoff_w) > 0.0)) {
			/* 残差なので、葉が返して壁が吸収した光まで群落の吸収に入っている */
			const double w = p->absorb_canopy - p->leafoff_w, q = p->canopy_abs - p->leafoff_ppf;
			plog(p, "  counting the light scattered back by the leaves : about %.4g W, %.4g umol/s (%.2f %% of PPF)\n",
				w, q, (p->ppf_total > 0.0) ? (100.0 * q / p->ppf_total) : 0.0);
		}
		if (p->canopy.scatter) {
			plog(p, "canopy scattered  = %12.6g W (returned to the cavity)\n", p->cscat_out);
			/* 群落の吸収を実計算しているので収支は独立に閉じるはず */
			plog(p, "closure error     = %12.3e (should be 0; = %s)\n",
				(p->flux_total > 0.0)
					? (((p->absorb_wall + p->absorb_canopy) - p->flux_total) / p->flux_total) : 0.0,
				has_mirror(p) ? "form factor quadrature error + light cut by specbounce" : "form factor quadrature error");
		}
	}
	else {
		plog(p, "closure error     = %12.3e (should be 0; = %s)\n",
			(p->flux_total > 0.0) ? ((p->absorb_wall - p->flux_total) / p->flux_total) : 0.0,
			has_mirror(p) ? "form factor quadrature error + light cut by specbounce" : "form factor quadrature error");
	}

	{
		/*
		収支のずれは、鏡面の経路の打ち切り (specbounce) で消えた光を含む。既定の 2 段では
		鏡面の側壁が並ぶ棚で PPFD が 12〜28% 低く出るのに、数字だけでは求積の誤差と読める。
		*/
		const double ce = (p->flux_total > 0.0)
			? (((p->absorb_wall + (p->canopy.on ? p->absorb_canopy : 0.0)) - p->flux_total) / p->flux_total) : 0.0;
		/* 散乱なしの群落の吸収は残差なので、上の式は打ち切りの分 (spec_cut) だけになる */
		if (has_mirror(p) && (ce < -0.01)) {
			const char *adv = spec_at_cap(p) ? "it cannot be raised further here; use montecarlo" : "raise specbounce, or use montecarlo";
			plog(p, "* WARNING : %.1f %% of the light is lost because mirror reflections stop after specbounce = %d "
				"(%s)\n", -100.0 * ce, p->specbounce, adv);
			fprintf(stderr, "*** warning : %.1f %% of the light is lost because mirror reflections stop after "
				"specbounce = %d (%s)\n", -100.0 * ce, p->specbounce, adv);
		}
		else if (fabs(ce) > 0.01) {
			plog(p, "* WARNING : the energy balance is off by %+.1f %% (refine patchdiv, or use montecarlo)\n", 100.0 * ce);
			fprintf(stderr, "*** warning : the energy balance is off by %+.1f %% (refine patchdiv, or use montecarlo)\n", 100.0 * ce);
		}
	}

	/* 測定面 */
targets:
	for (it = 0; it < p->ntarget; it++) {
		target_t *t = &p->target[it];
		tstat_t   st;
		target_stat(p, t, &st);

		if (t->sensor) {
			const vec3_t p1 = v_add(t->org, t->eu), p3 = v_add(t->org, t->ev);
			plog(p, "\n--- sensor \"%s\" ((%g %g %g) (%g %g %g) (%g %g %g), normal (%.4g %.4g %.4g), "
				"%d x %d cells) ---\n", t->name, t->org.x, t->org.y, t->org.z, p1.x, p1.y, p1.z,
				p3.x, p3.y, p3.z, t->n.x, t->n.y, t->n.z, t->nx, t->ny);
		}
		else {
			plog(p, "\n--- target \"%s\" (z = %g m, %d x %d cells) ---\n", t->name, t->z, t->nx, t->ny);
		}
		plog(p, "%-22s %12s %12s %12s\n", "quantity", "average", "min", "max");
		plog(p, "%-22s %12.5g %12.5g %12.5g\n", "PPFD [umol/m2/s]", st.avg, st.min, st.max);
		plog(p, "%-22s %12.5g\n", "YPFD (McCree)", st.ypfd);
		plog(p, "%-22s %12.5g\n", "ePAR 400-750 [umol]", st.epar);
		plog(p, "%-22s %12.5g\n", "DLI [mol/m2/day]", st.dli);
		plog(p, "%-22s %12.5g\n", "irradiance [W/m2]", st.irr);
		plog(p, "%-22s %12.5g\n", "illuminance [lx]", st.lux);
		plog(p, "%-22s %12.5g\n", "uniformity min/avg", st.u0);
		plog(p, "%-22s %12.5g\n", "CV (sigma/avg)", st.cv);
		plog(p, "%-22s %12.5g%s\n", "R:FR (660/730)", st.rfr,
			(calc_bandppf(p, st.espec, 725.0, 735.0) > 0.0) ? "" : "  (undefined : no photons in 725-735 nm)");
		if (st.avg > 0.0) {
			plog(p, "%-22s %12.5g\n", "YPFD/PPFD", st.ypfd / st.avg);
			plog(p, "%-22s %12.5g\n", "lx per umol/m2/s", st.lux / st.avg);
		}

		plog(p, "  spectral bands (photon flux fraction of 400-700nm PPFD):\n");
		for (ib = 0; ib < p->nband; ib++) {
			const double q = calc_bandppf(p, st.espec, p->band[ib].lam1, p->band[ib].lam2);
			plog(p, "    %-10s %7.1f-%7.1f nm : %10.5g umol/m2/s (%6.2f %%)\n",
				p->band[ib].name, p->band[ib].lam1, p->band[ib].lam2, q,
				(st.avg > 0.0) ? (100.0 * q / st.avg) : 0.0);
		}
		free(st.espec);
	}
}

/* 書けたかを確かめて閉じる (ディスクが一杯だと最後の fclose で初めて分かる) */
static int close_csv(FILE *fp, const char *fn)
{
	int bad = (ferror(fp) != 0);
	if (fclose(fp) != 0) bad = 1;
	if (bad) fprintf(stderr, "*** cannot write : %s\n", fn);
	return bad;
}

/* 戻り値 = 書けなかったファイルの数 */
int output_csv(ppfd_t *p)
{
	const int nl = p->nlam;
	FILE  *fp;
	int    it, il, nbad = 0;

	/* --- 面ごとの分布 --- */
	for (it = 0; it < p->ntarget; it++) {
		target_t *t = &p->target[it];
		const double dx = (t->x1 - t->x0) / t->nx;
		const double dy = (t->y1 - t->y0) / t->ny;
		char   fn[NAMELEN + 32];
		int    ix, iy;

		snprintf(fn, sizeof(fn), "ppfd_map_%s.csv", t->name);
		fp = fopen(fn, "w");
		if (fp == NULL) {
			fprintf(stderr, "*** cannot open : %s\n", fn);
			nbad++;
			continue;
		}
		/*
		列 1-10 は target / sensor 共通 (5 列目が PPFD)。sensor は 3, 4 列目を
		面内の座標 u, v [m] (隅からの eu, ev 方向の距離) にし、セル中心の
		x, y, z を末尾に足す。
		*/
		if (t->sensor) {
			fprintf(fp, "ix,iy,u_m,v_m,ppfd_umol_m2_s,ypfd_umol_m2_s,epar_umol_m2_s,lux,irradiance_W_m2,r_fr,"
			            "x_m,y_m,z_m\n");
		}
		else {
			fprintf(fp, "ix,iy,x_m,y_m,ppfd_umol_m2_s,ypfd_umol_m2_s,epar_umol_m2_s,lux,irradiance_W_m2,r_fr\n");
		}
		for (iy = 0; iy < t->ny; iy++) {
			for (ix = 0; ix < t->nx; ix++) {
				const int ic = (iy * t->nx) + ix;
				const double *E = TCELL(t, ic, nl);
				const double fr = calc_bandppf(p, E, 725.0, 735.0);
				const double rfr = (fr > 0.0) ? (calc_bandppf(p, E, 655.0, 665.0) / fr) : 0.0;
				if (t->sensor) {
					const double fu = (ix + 0.5) / t->nx, fv = (iy + 0.5) / t->ny;
					const vec3_t c = v_add(t->org, v_add(v_scale(t->eu, fu), v_scale(t->ev, fv)));
					fprintf(fp, "%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n",
						ix, iy, fu * v_norm(t->eu), fv * v_norm(t->ev),
						calc_ppfd(p, E), calc_ypfd(p, E), calc_epar(p, E),
						calc_lux(p, E), calc_irradiance(p, E), rfr, c.x, c.y, c.z);
				}
				else {
					fprintf(fp, "%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n",
						ix, iy,
						t->x0 + ((ix + 0.5) * dx), t->y0 + ((iy + 0.5) * dy),
						calc_ppfd(p, E), calc_ypfd(p, E), calc_epar(p, E),
						calc_lux(p, E), calc_irradiance(p, E), rfr);
				}
			}
		}
		nbad += close_csv(fp, fn);
	}

	/* --- 面ごとの要約 --- */
	fp = fopen(FN_SUMMARY, "w");
	if (fp == NULL) {
		fprintf(stderr, "*** cannot open : %s\n", FN_SUMMARY);
		nbad++;
	}
	if (fp != NULL) {
		fprintf(fp, "target,z_m,nx,ny,ppfd_avg,ppfd_min,ppfd_max,uniformity_min_avg,cv,"
		            "dli_mol_m2_day,ypfd,epar,lux,irradiance_W_m2,r_fr\n");
		for (it = 0; it < p->ntarget; it++) {
			target_t *t = &p->target[it];
			tstat_t   st;
			target_stat(p, t, &st);
			fprintf(fp, "%s,%.6g,%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n",
				t->name, t->z, t->nx, t->ny,
				st.avg, st.min, st.max, st.u0, st.cv, st.dli,
				st.ypfd, st.epar, st.lux, st.irr, st.rfr);
			free(st.espec);
		}
		nbad += close_csv(fp, FN_SUMMARY);
	}

	/* --- 面平均スペクトル --- */
	fp = fopen(FN_SPECTRUM, "w");
	if (fp == NULL) {
		fprintf(stderr, "*** cannot open : %s\n", FN_SPECTRUM);
		nbad++;
	}
	if (fp != NULL) {
		double **sp = (double **)xcalloc((size_t)p->ntarget, sizeof(double *));
		fprintf(fp, "lambda_nm,action_mccree,v_lambda");
		for (it = 0; it < p->ntarget; it++) {
			tstat_t st;
			target_stat(p, p->target + it, &st);
			sp[it] = st.espec;
			fprintf(fp, ",%s_Ee_W_m2_nm,%s_Q_umol_m2_s_nm", p->target[it].name, p->target[it].name);
		}
		fprintf(fp, "\n");
		for (il = 0; il < nl; il++) {
			fprintf(fp, "%.6g,%.6g,%.6g", p->lam[il], p->action[il], p->vlambda[il]);
			for (it = 0; it < p->ntarget; it++) {
				const double ee = sp[it][il] / p->dlam;
				fprintf(fp, ",%.6g,%.6g", ee, ee * PHOTON_K(p->lam[il]));
			}
			fprintf(fp, "\n");
		}
		for (it = 0; it < p->ntarget; it++) free(sp[it]);
		free(sp);
		nbad += close_csv(fp, FN_SPECTRUM);
	}
	return nbad;
}
