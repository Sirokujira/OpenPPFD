/*
photometry.c

実測配光ファイル (IESNA LM-63 / EULUMDAT) の読み込みと補間。

■ 何を使い、何を捨てるか
配光ファイルから使うのは**配光の形だけ**で、記載されている光度の絶対値
(cd) と定格光束 (lm) は使わない。理由は本プロジェクトの前提そのもので、
lm は V(λ) 基準の測光量なので、SPD を知らずに放射束 [W] や PPF へは
換算できないため。放射束は従来どおり led / array キーの W 欄 (または
ppf / lumens オプション) で与え、ファイルは

    I(γ, C) = Φ * Î(γ, C)          ∫ Î dΩ = 1

の Î だけを供給する。こうすると配光ファイルを使っても放射束は厳密に
保存され、閉キャビティのエネルギー収支の検証がそのまま効く。

■ 正規化を厳密にやる
Î は (γ, C) の格子上の値を双線形補間したものと定義する。すると正規化
定数 ∫ I dΩ は補間関数の厳密な積分として閉形式で書ける :

    C 方向 : 区分線形なので台形則が厳密
    γ 方向 : J(γ) が区分線形のとき
        ∫_a^b (p + q(γ-a)) sinγ dγ
            = p (cos a - cos b) + q [ (sin b - sin a) - (b-a) cos b ]

台形則で近似すると O(Δγ²) の誤差がそのまま放射束の誤差になり
closure error を汚すので、ここは厳密にやる価値がある。

■ 角度の定義
γ = 配光軸 (dir) からの角度 [deg]。IES 光度分布型 C / EULUMDAT と同じく
γ = 0 が配光軸方向 (既定では真下)。C = 配光軸まわりの方位角で、
C = 0 が +x 方向、C = 90 が +y 方向 (既定の dir = 0 0 -1 のとき)。
`rot <deg>` で器具を配光軸まわりに回せる。
表の範囲外の γ は光度 0 (上向き成分の無い器具の表が 0-90 で終わるため)。
*/

#include "ppfd.h"

/*
文字列の先頭の数値。小数点のコンマ (ドイツ語圏の EULUMDAT) は dec = 1 のとき
点とみなす。strict なら最後まで数値でなければ 0 (失敗)。atof は 12,5 を 12 に、
読めない文字を 0 にして黙って別の配光にするので使わない。
*/
static int parse_num(char *s, int dec, int strict, double *v)
{
	char *c, *end;
	if (dec) {
		for (c = s; *c != '\0'; c++) {
			if (*c == ',') *c = '.';
		}
	}
	*v = strtod(s, &end);
	if ((end == s) || !((*v - *v) == 0.0)) return 0;
	return !strict || (*end == '\0');
}

/* ---- 数値トークンの読み出し (空白 / 改行区切り。コンマは dec = 0 なら区切り、1 なら小数点) */
static int read_num(FILE *fp, double *v, int dec)
{
	char buf[128];
	int  n = 0;

	for (;;) {
		const int c = fgetc(fp);
		if (c == EOF) break;
		if ((c == ' ') || (c == '\t') || (c == '\r') || (c == '\n') || (!dec && (c == ','))) {
			if (n > 0) break;
			continue;
		}
		if (n < (int)sizeof(buf) - 1) buf[n++] = (char)c;
	}
	if (n == 0) return 0;
	buf[n] = '\0';
	return parse_num(buf, dec, 1, v);
}

static int read_nums(FILE *fp, double *v, int n, int dec)
{
	int i;
	for (i = 0; i < n; i++) {
		if (!read_num(fp, &v[i], dec)) return 0;
	}
	return 1;
}

/* 1 行読み捨て */
static int skip_line(FILE *fp, char *buf, size_t sz)
{
	return (read_line(fp, buf, sz) != 0);
}

/* ---- 正規化 : ∫ Î dΩ = 1 にする。戻り値 = 正規化前の ∫ I dΩ ------- */
/* ∫_a^b (Ka + q (x - a)) cos x dx (区分線形な関数と cos の積の閉形式) */
static double lin_cos(double a, double b, double ka, double kb)
{
	const double h = b - a;
	const double q = (h > 0.0) ? ((kb - ka) / h) : 0.0;
	return (ka * (sin(b) - sin(a))) + (q * ((h * sin(b)) + cos(b) - cos(a)));
}

/*
光度分布型 A / B の正規化。表は水平角 H (cpl) x 鉛直角 V (gam) の双線形。
  型 A : dΩ = cos V dV dH (H は鉛直軸まわりの方位角、V は仰角)
  型 B : dΩ = cos H dH dV (V は横軸まわりの面の回転角、H は横軸への緯度)
内側の積分は区分線形なので台形則が厳密、外側は lin_cos の閉形式。
*/
static double photdist_normalize_ab(photdist_t *d)
{
	const double deg = PI / 180.0;
	const int ng = d->ng, nc = d->nc;
	double total = 0.0;
	int    ig, ic;

	if (d->ptype == 3) {
		/* 型 A : K(V) = ∫ I dH、total = ∫ K(V) cos V dV */
		double *K = (double *)xcalloc((size_t)ng, sizeof(double));
		for (ig = 0; ig < ng; ig++) {
			if (nc <= 1) {
				K[ig] = PI * d->I[ig];                  /* H は -90..90 で一定 */
			}
			else {
				for (ic = 0; ic < nc - 1; ic++) {
					K[ig] += 0.5 * (d->cpl[ic + 1] - d->cpl[ic]) * deg
					       * (d->I[((size_t)ic * ng) + ig] + d->I[((size_t)(ic + 1) * ng) + ig]);
				}
			}
		}
		for (ig = 0; ig < ng - 1; ig++) {
			total += lin_cos(d->gam[ig] * deg, d->gam[ig + 1] * deg, K[ig], K[ig + 1]);
		}
		free(K);
	}
	else {
		/* 型 B : K(H) = ∫ I dV、total = ∫ K(H) cos H dH */
		const int nh = (nc <= 1) ? 1 : nc;
		double *K = (double *)xcalloc((size_t)nh, sizeof(double));
		for (ic = 0; ic < nh; ic++) {
			for (ig = 0; ig < ng - 1; ig++) {
				K[ic] += 0.5 * (d->gam[ig + 1] - d->gam[ig]) * deg
				       * (d->I[((size_t)ic * ng) + ig] + d->I[((size_t)ic * ng) + ig + 1]);
			}
		}
		if (nh == 1) {
			total = 2.0 * K[0];                          /* ∫ cos H dH (-90..90) = 2 */
		}
		else {
			for (ic = 0; ic < nh - 1; ic++) {
				total += lin_cos(d->cpl[ic] * deg, d->cpl[ic + 1] * deg, K[ic], K[ic + 1]);
			}
		}
		free(K);
	}

	if (total > EPS) {
		const size_t n = (size_t)ng * ((nc > 0) ? nc : 1);
		size_t k;
		for (k = 0; k < n; k++) d->I[k] /= total;
	}
	return total;
}

static double photdist_normalize(photdist_t *d)
{
	const double deg = PI / 180.0;
	double *J = (double *)xcalloc((size_t)d->ng, sizeof(double));
	double  total = 0.0;
	int     ig, ic;

	/* J(γ) = ∫ I dC : C 方向は区分線形なので台形則が厳密 */
	for (ig = 0; ig < d->ng; ig++) {
		if (d->nc <= 1) {
			J[ig] = 2.0 * PI * d->I[ig];
		}
		else {
			double s = 0.0;
			for (ic = 0; ic < d->nc - 1; ic++) {
				const double dc = (d->cpl[ic + 1] - d->cpl[ic]) * deg;
				s += 0.5 * dc * (d->I[((size_t)ic * d->ng) + ig] + d->I[((size_t)(ic + 1) * d->ng) + ig]);
			}
			J[ig] = s;
		}
	}

	/* ∫ J(γ) sinγ dγ : J が区分線形なので閉形式 */
	for (ig = 0; ig < d->ng - 1; ig++) {
		const double a = d->gam[ig] * deg;
		const double b = d->gam[ig + 1] * deg;
		const double h = b - a;
		double q;
		if (h <= 0.0) continue;
		q = (J[ig + 1] - J[ig]) / h;
		total += (J[ig] * (cos(a) - cos(b)))
		       + (q * ((sin(b) - sin(a)) - (h * cos(b))));
	}

	free(J);

	if (total > EPS) {
		const size_t n = (size_t)d->ng * ((d->nc > 0) ? d->nc : 1);
		size_t k;
		for (k = 0; k < n; k++) d->I[k] /= total;
	}
	return total;
}

/*
IES の水平角 (C 面) を対称性から 0..360 へ展開する。
入力 c[0..n-1] は昇順で c[0] = 0、末尾が 90 / 180 / 360 のいずれか。
戻り値 = 展開後の点数、*cout / *iout (各点が参照する元の面番号) を確保する。
*/
static int expand_cplanes(const double *c, int n, double **cout, int **iout)
{
	const double cmax = c[n - 1];
	double *ca;
	int    *ia;
	int     m = 0, i;

	if (n < 2) return 0;

	ca = (double *)xmalloc((size_t)(4 * n) * sizeof(double));
	ia = (int *)xmalloc((size_t)(4 * n) * sizeof(int));

	if ((fabs(c[0] - 90.0) < 1e-6) && (fabs(cmax - 270.0) < 1e-6)) {
		/*
		LM-63 : 水平角が 90 から 270 までなら 90-270 の面について左右対称
		(C -> 180 - C)。0..90 は 180..90 の面から、270..360 は 270..180 の面から
		鏡像で埋める。以前はこの形を「360 で閉じていない全周」として扱い、
		0..90 と 270..360 を埋めずに読んでいた (床の分布が左右で 1.88 / 2.22
		に割れた。正しくは対称な 1.41 / 1.41)。180 の面が必要。
		*/
		int i180 = -1;
		for (i = 0; i < n; i++) {
			if (fabs(c[i] - 180.0) < 1e-6) i180 = i;
		}
		if (i180 < 0) { free(ca); free(ia); return 0; }
		for (i = i180; i >= 1; i--) { ca[m] = 180.0 - c[i]; ia[m] = i; m++; }   /* 0 .. <90 */
		for (i = 0; i < n; i++)     { ca[m] = c[i];         ia[m] = i; m++; }   /* 90 .. 270 */
		for (i = n - 2; i >= i180; i--) { ca[m] = 540.0 - c[i]; ia[m] = i; m++; } /* >270 .. 360 */
		*cout = ca;
		*iout = ia;
		return m;
	}
	if (fabs(c[0]) > 1e-6) {
		/* 0 から始まらない水平角 (90-270 以外) は LM-63 の対称性に当てはまらない */
		free(ca);
		free(ia);
		return 0;
	}

	for (i = 0; i < n; i++) {
		ca[m] = c[i];
		ia[m] = i;
		m++;
	}
	if (fabs(cmax - 90.0) < 1e-6) {
		/* 4 分の 1 対称 : 90-180, 180-270, 270-360 を鏡像で埋める */
		for (i = n - 2; i >= 0; i--) { ca[m] = 180.0 - c[i]; ia[m] = i; m++; }
		for (i = 1; i < n; i++)      { ca[m] = 180.0 + c[i]; ia[m] = i; m++; }
		for (i = n - 2; i >= 0; i--) { ca[m] = 360.0 - c[i]; ia[m] = i; m++; }
	}
	else if (fabs(cmax - 180.0) < 1e-6) {
		/* 左右対称 : 180-360 を鏡像で埋める */
		for (i = n - 2; i >= 0; i--) { ca[m] = 360.0 - c[i]; ia[m] = i; m++; }
	}
	else if (cmax < (360.0 - 1e-6)) {
		/*
		全周だが末尾が 360 で閉じていない (0..350 等) : 周期性で閉じる。360 までの
		すき間が面の間隔より広いもの (0..45 など) は一部の面しか無い表なので読まない
		(残りの 315 度を 45 度の面と 0 度の面の補間で埋めると、対称な器具が 43% 片寄る)。
		*/
		double dmax = 0.0;
		for (i = 1; i < n; i++) {
			if (c[i] - c[i - 1] > dmax) dmax = c[i] - c[i - 1];
		}
		if ((360.0 - cmax) > (1.5 * dmax)) { free(ca); free(ia); return 0; }
		ca[m] = 360.0;
		ia[m] = 0;
		m++;
	}
	/* cmax が 360 ならそのまま (非対称) */

	*cout = ca;
	*iout = ia;
	return m;
}

/* ---- IESNA LM-63 -------------------------------------------------- */
/*
角度の並びと光度の値を確かめる。角度が昇順でない表・負の光度は、正規化の積分の
符号が崩れて光を作る (負の光度 -30 cd で収支 +32%) ので読まない。実測の雑音に
よるわずかな負 (最大値の 1% 以内) だけ 0 とみなす。戻り値 = 1 : 正しい
*/
static int photdist_check(photdist_t *d, const double *gam, int ng, const double *c, int nc, double *I)
{
	double vmax = 0.0, vmin = 0.0;
	int    i;

	for (i = 1; i < ng; i++) {
		if (gam[i] < gam[i - 1]) {
			sprintf(d->why, "vertical angles are not ascending (%g after %g)", gam[i], gam[i - 1]);
			return 0;
		}
	}
	for (i = 1; (c != NULL) && (i < nc); i++) {
		if (c[i] <= c[i - 1]) {
			sprintf(d->why, "horizontal angles are not ascending (%g after %g)", c[i], c[i - 1]);
			return 0;
		}
	}
	for (i = 0; i < ng * nc; i++) {
		if (I[i] > vmax) vmax = I[i];
		if (I[i] < vmin) vmin = I[i];
	}
	if (vmax <= 0.0) {
		sprintf(d->why, "no positive intensity in the table");
		return 0;
	}
	if (vmin < -0.01 * vmax) {
		sprintf(d->why, "negative intensity in the table (%.4g)", vmin);
		return 0;
	}
	if (vmin < 0.0) {
		for (i = 0; i < ng * nc; i++) {
			if (I[i] < 0.0) I[i] = 0.0;
		}
	}
	return 1;
}

static int load_ies(photdist_t *d, const char *path)
{
	FILE   *fp = fopen(path, "r");
	char    buf[LINELEN];
	double  hdr[13], tilt[4];
	double *gam = NULL, *craw = NULL, *iraw = NULL;
	double *cexp = NULL;
	int    *cidx = NULL;
	int     ng, ncr, nce, i, j, ok = 0;
	double  scale;

	if (fp == NULL) return 1;

	/* TILT= の行まで読み飛ばす */
	for (;;) {
		if (!skip_line(fp, buf, sizeof(buf))) { fclose(fp); return 1; }
		if (!strncmp(buf, "TILT=", 5) || !strncmp(buf, "tilt=", 5)) break;
	}
	if ((strstr(buf, "INCLUDE") != NULL) || (strstr(buf, "include") != NULL)) {
		/* 傾斜補正データ : 本ソルバーは器具を傾けないので読み飛ばす */
		int nt;
		if (!read_nums(fp, tilt, 2, 0)) { fclose(fp); return 1; }
		nt = (int)(tilt[1] + 0.5);
		for (i = 0; i < (2 * nt); i++) {
			double v;
			if (!read_num(fp, &v, 0)) { fclose(fp); return 1; }
		}
	}

	if (!read_nums(fp, hdr, 10, 0)) { fclose(fp); return 1; }
	if (!read_nums(fp, hdr + 10, 3, 0)) { fclose(fp); return 1; }

	ng  = (int)(hdr[3] + 0.5);
	ncr = (int)(hdr[4] + 0.5);
	if ((ng < 2) || (ncr < 1) || (ng > 4096) || (ncr > 4096)) { fclose(fp); return 1; }

	/* 光度の倍率 : multiplier * ballast factor (正規化するので形にのみ効く) */
	scale = hdr[2] * hdr[10];
	if (scale == 0.0) scale = 1.0;

	gam  = (double *)xmalloc((size_t)ng * sizeof(double));
	craw = (double *)xmalloc((size_t)ncr * sizeof(double));
	iraw = (double *)xmalloc((size_t)ng * ncr * sizeof(double));

	if (read_nums(fp, gam, ng, 0) && read_nums(fp, craw, ncr, 0)) {
		ok = 1;
		for (j = 0; j < ncr; j++) {
			if (!read_nums(fp, iraw + ((size_t)j * ng), ng, 0)) { ok = 0; break; }
		}
	}
	if (ok) {
		/* 小数点のコンマは区切りとして読むので、値が 2 倍の個数になって余る */
		double v;
		if (read_num(fp, &v, 0)) {
			sprintf(d->why, "more values than the header declares (%d x %d); decimal commas?", ncr, ng);
			ok = 0;
		}
	}
	fclose(fp);
	if (!ok) { free(gam); free(craw); free(iraw); return 1; }

	for (i = 0; i < ng * ncr; i++) iraw[i] *= scale;
	if (!photdist_check(d, gam, ng, craw, ncr, iraw)) { free(gam); free(craw); free(iraw); return 1; }

	/* 光度分布型 (hdr[5]) : 1 = type C、2 = type B、3 = type A */
	d->ptype = (int)(hdr[5] + 0.5);
	d->watt  = hdr[12];

	if ((d->ptype == 2) || (d->ptype == 3)) {
		/*
		型 A / B : 鉛直角 V (gam) と水平角 H (cpl) はどちらも -90..90。
		0..90 だけが書かれていれば、その角について対称に展開する
		(V : 水平面について、H : 鉛直面について)。
		*/
		const int vm = (gam[0] > -EPS) && (ng > 1);            /* V を鏡映して展開 */
		const int hm = (ncr > 1) && (craw[0] > -EPS);          /* H を鏡映して展開 */
		const int ngx = vm ? ((2 * ng) - ((fabs(gam[0]) <= EPS) ? 1 : 0)) : ng;
		const int ncx = (ncr == 1) ? 1 : (hm ? ((2 * ncr) - ((fabs(craw[0]) <= EPS) ? 1 : 0)) : ncr);
		double *gx = (double *)xmalloc((size_t)ngx * sizeof(double));
		double *cx = (ncx > 1) ? (double *)xmalloc((size_t)ncx * sizeof(double)) : NULL;
		double *ix = (double *)xmalloc((size_t)ngx * ncx * sizeof(double));
		int     k, m;
		/* 角度の並び (昇順) と、元の表の番号 */
		int    *gi = (int *)xmalloc((size_t)ngx * sizeof(int));
		int    *ci = (int *)xmalloc((size_t)ncx * sizeof(int));
		m = 0;
		if (vm) {
			for (k = ng - 1; k >= ((fabs(gam[0]) <= EPS) ? 1 : 0); k--) { gx[m] = -gam[k]; gi[m] = k; m++; }
		}
		for (k = 0; k < ng; k++) { gx[m] = gam[k]; gi[m] = k; m++; }
		m = 0;
		if (ncx > 1) {
			if (hm) {
				for (k = ncr - 1; k >= ((fabs(craw[0]) <= EPS) ? 1 : 0); k--) { cx[m] = -craw[k]; ci[m] = k; m++; }
			}
			for (k = 0; k < ncr; k++) { cx[m] = craw[k]; ci[m] = k; m++; }
		}
		else {
			ci[0] = 0;
		}
		for (j = 0; j < ncx; j++) {
			for (k = 0; k < ngx; k++) {
				ix[((size_t)j * ngx) + k] = iraw[((size_t)ci[j] * ng) + gi[k]];
			}
		}
		free(gi);
		free(ci);
		free(gam);
		free(craw);
		free(iraw);
		d->ng  = ngx;
		d->gam = gx;
		d->nc  = ncx;
		d->cpl = cx;
		d->I   = ix;
		d->lm  = photdist_normalize_ab(d);
		return 0;
	}

	if (ncr == 1) {
		d->nc  = 1;
		d->cpl = NULL;
		d->I   = iraw;
	}
	else {
		nce = expand_cplanes(craw, ncr, &cexp, &cidx);
		if (nce < 2) {
			sprintf(d->why, "horizontal angles %g - %g do not match a LM-63 symmetry (0-90, 0-180, 0-360, 90-270)",
				craw[0], craw[ncr - 1]);
			free(gam);
			free(craw);
			free(iraw);
			return 1;
		}
		d->nc  = nce;
		d->cpl = cexp;
		d->I   = (double *)xmalloc((size_t)nce * ng * sizeof(double));
		for (j = 0; j < nce; j++) {
			memcpy(d->I + ((size_t)j * ng), iraw + ((size_t)cidx[j] * ng), (size_t)ng * sizeof(double));
		}
		free(cidx);
		free(iraw);
	}
	free(craw);

	d->ng  = ng;
	d->gam = gam;
	d->lm  = photdist_normalize(d);
	return 0;
}

/* ---- EULUMDAT (LDT) ------------------------------------------------ */
/* C 面の角度が 0, 360/mc, ... の等間隔か */
static int ldt_uniform(const double *c, int mc)
{
	const double dc = 360.0 / mc;
	int j;
	for (j = 0; j < mc; j++) {
		if (fabs(c[j] - (j * dc)) > (0.02 * dc)) return 0;
	}
	return 1;
}

static int load_ldt(photdist_t *d, const char *path)
{
	FILE   *fp = fopen(path, "r");
	char    buf[LINELEN];
	double  v[16];
	double *gam = NULL, *craw = NULL, *iraw = NULL, *cexp = NULL;
	int     isym, mc, ng, mc1, nlamp, nce;
	int     i, j, ok;
	double  lampflux = 0.0;

	if (fp == NULL) return 1;

	/* 1-26 行目 : ヘッダ (1 行 1 項目) */
	if (!skip_line(fp, buf, sizeof(buf))) { fclose(fp); return 1; }   /* 1 : 会社名 */
	for (i = 1; i < 7; i++) {
		if (!skip_line(fp, buf, sizeof(buf))) { fclose(fp); return 1; }
		if (!parse_num(buf, 1, 0, &v[i])) {
			if ((i == 2) || (i == 3) || (i == 5)) { fclose(fp); return 1; }   /* Isym, Mc, Ng */
			v[i] = 0.0;
		}
	}
	isym = (int)(v[2] + 0.5);
	mc   = (int)(v[3] + 0.5);
	ng   = (int)(v[5] + 0.5);
	for (i = 7; i < 26; i++) {
		if (!skip_line(fp, buf, sizeof(buf))) { fclose(fp); return 1; }
	}
	if (!parse_num(buf, 1, 0, &v[7])) v[7] = 1.0;
	nlamp = (int)(v[7] + 0.5);   /* 26 行目 = 標準ランプ組数 */
	if (nlamp < 1) nlamp = 1;
	if ((mc < 1) || (ng < 2) || (mc > 4096) || (ng > 4096)) { fclose(fp); return 1; }

	/* ランプ諸元 : 1 組 6 行。3 行目が総光束 [lm] */
	for (i = 0; i < nlamp; i++) {
		for (j = 0; j < 6; j++) {
			if (!skip_line(fp, buf, sizeof(buf))) { fclose(fp); return 1; }
			if ((i == 0) && (j == 2)) lampflux = parse_num(buf, 1, 0, &v[8]) ? fabs(v[8]) : 0.0;
		}
	}

	/* 直接比 DR (10 個) は使わない */
	for (i = 0; i < 10; i++) {
		double t;
		if (!read_num(fp, &t, 1)) { fclose(fp); return 1; }
	}

	/*
	Isym : 0 = 非対称、1 = 回転対称、2 = C0-C180 面対称、
	       3 = C90-C270 面対称、4 = 両面対称
	格納されている C 面の数はこれで決まる。
	*/
	switch (isym) {
	case 1:  mc1 = 1;              break;
	case 2:  mc1 = (mc / 2) + 1;   break;
	case 3:  mc1 = (mc / 2) + 1;   break;
	case 4:  mc1 = (mc / 4) + 1;   break;
	default: mc1 = mc;             break;
	}
	if (mc1 < 1) mc1 = 1;

	craw = (double *)xmalloc((size_t)mc * sizeof(double));
	gam  = (double *)xmalloc((size_t)ng * sizeof(double));
	iraw = (double *)xmalloc((size_t)mc1 * ng * sizeof(double));

	ok = read_nums(fp, craw, mc, 1) && read_nums(fp, gam, ng, 1);
	if (ok) {
		for (j = 0; j < mc1; j++) {
			if (!read_nums(fp, iraw + ((size_t)j * ng), ng, 1)) { ok = 0; break; }
		}
	}
	fclose(fp);
	if (!ok) { free(craw); free(gam); free(iraw); return 1; }
	if (!photdist_check(d, gam, ng, NULL, mc1, iraw)) { free(craw); free(gam); free(iraw); return 1; }

	/* 光度は cd/1000lm なので定格光束を掛けて cd にする (形は変わらない) */
	if (lampflux > 0.0) {
		for (i = 0; i < mc1 * ng; i++) iraw[i] *= lampflux * 1e-3;
	}

	if (isym == 1) {
		d->nc  = 1;
		d->cpl = NULL;
		d->I   = iraw;
	}
	else if (!ldt_uniform(craw, mc)) {
		/*
		C 面の間隔が一様でない (Dc = 0) : ファイルの角度のまま、対称な面へ写して展開する。
		一様とみなすと配光の向きがずれる (平均 -5%、片寄りの軸も変わる)。
		*/
		const int st = (isym == 3) ? ((3 * mc) / 4) : 0;       /* 格納の先頭の面 */
		int bad = (fabs(craw[0]) > 1e-3) || (craw[mc - 1] >= 360.0);
		nce = mc + 1;
		for (j = 1; j < mc; j++) {
			if (craw[j] <= craw[j - 1]) bad = 1;
		}
		cexp = (double *)xmalloc((size_t)nce * sizeof(double));
		d->I = (double *)xmalloc((size_t)nce * ng * sizeof(double));
		for (j = 0; (j < nce) && !bad; j++) {
			double a = craw[j % mc];
			int    src = -1, k;
			cexp[j] = (j < mc) ? a : 360.0;
			if ((isym == 2) && (a > 180.0)) a = 360.0 - a;
			if ((isym == 3) && (a > 90.0) && (a < 270.0)) a = (a <= 180.0) ? (180.0 - a) : (540.0 - a);
			if (isym == 4) {
				if (a > 180.0) a = 360.0 - a;
				if (a > 90.0) a = 180.0 - a;
			}
			for (k = 0; k < mc1; k++) {
				double x = fabs(craw[(st + k) % mc] - a);
				if (x > 180.0) x = 360.0 - x;
				if (x < 0.05) { src = k; break; }
			}
			if (src < 0) bad = 1;
			else memcpy(d->I + ((size_t)j * ng), iraw + ((size_t)src * ng), (size_t)ng * sizeof(double));
		}
		free(iraw);
		if (bad) {
			sprintf(d->why, "the C-plane angles are not ascending from 0 or do not match Isym = %d", isym);
			free(cexp);
			free(d->I);
			free(craw);
			free(gam);
			return 1;
		}
		d->nc  = nce;
		d->cpl = cexp;
	}
	else {
		/* 一様な C 面 0, Δ, ..., 360 (末尾は先頭の複製) へ対称性を展開する */
		const double dc = 360.0 / mc;
		nce = mc + 1;
		cexp = (double *)xmalloc((size_t)nce * sizeof(double));
		d->I = (double *)xmalloc((size_t)nce * ng * sizeof(double));
		for (j = 0; j < nce; j++) {
			int src;
			double a = (j % mc) * dc;
			cexp[j] = j * dc;
			switch (isym) {
			case 2: {                       /* C0-C180 面対称 : I(-x) = I(x) */
				double x = (a > 180.0) ? (360.0 - a) : a;
				src = (int)((x / dc) + 0.5);
				break;
			}
			case 3: {                       /* C90-C270 面対称 : 格納は C270..C0..C90 */
				double x = a - 270.0;
				if (x < -180.0) x += 360.0;
				src = (int)((fabs(x) / dc) + 0.5);
				break;
			}
			case 4: {                       /* 両面対称 : 格納は C0..C90 */
				double x = a;
				while (x >= 180.0) x -= 180.0;
				if (x > 90.0) x = 180.0 - x;
				src = (int)((x / dc) + 0.5);
				break;
			}
			default:
				src = j % mc;
				break;
			}
			if (src < 0) src = 0;
			if (src > mc1 - 1) src = mc1 - 1;
			memcpy(d->I + ((size_t)j * ng), iraw + ((size_t)src * ng), (size_t)ng * sizeof(double));
		}
		d->nc  = nce;
		d->cpl = cexp;
		free(iraw);
	}
	free(craw);

	d->ng    = ng;
	d->gam   = gam;
	d->ptype = 1;
	d->lm    = photdist_normalize(d);
	return 0;
}

/*
配光ファイルを読み込んで登録する。同じパスを 2 度読まない (array で
同じ器具を並べても 1 回で済む)。戻り値 = 配光番号、失敗は -1。
*/
int photdist_load(ppfd_t *p, const char *path, int isldt)
{
	photdist_t d;
	int        i, rc;

	for (i = 0; i < p->ndist; i++) {
		if (!strcmp(p->dist[i].path, path) && (p->dist[i].isldt == isldt)) return i;
	}

	memset(&d, 0, sizeof(d));
	strncpy(d.path, path, sizeof(d.path) - 1);
	d.isldt = isldt;

	rc = isldt ? load_ldt(&d, path) : load_ies(&d, path);
	if (rc) {
		if (d.why[0] != '\0') fprintf(stderr, "*** %s : %s\n", path, d.why);
		return -1;
	}

	p->dist = (photdist_t *)realloc(p->dist, (size_t)(p->ndist + 1) * sizeof(photdist_t));
	if (p->dist == NULL) { fprintf(stderr, "*** out of memory\n"); exit(1); }
	p->dist[p->ndist] = d;
	return p->ndist++;
}

/* 型 A / B の Î(H, V) : 表の範囲外は 0 (双線形) */
static double photdist_value_hv(const photdist_t *d, double h, double v)
{
	int    ig, ic;
	double fg, fc, i0, i1;

	if ((v < d->gam[0]) || (v > d->gam[d->ng - 1])) return 0.0;
	ig = 0;
	while ((ig < d->ng - 2) && (v > d->gam[ig + 1])) ig++;
	{
		const double hh = d->gam[ig + 1] - d->gam[ig];
		fg = (hh > EPS) ? ((v - d->gam[ig]) / hh) : 0.0;
	}
	if (fg < 0.0) fg = 0.0;
	if (fg > 1.0) fg = 1.0;
	if (d->nc <= 1) {
		if ((h < -90.0) || (h > 90.0)) return 0.0;
		return (d->I[ig] * (1.0 - fg)) + (d->I[ig + 1] * fg);
	}
	if ((h < d->cpl[0]) || (h > d->cpl[d->nc - 1])) return 0.0;
	ic = 0;
	while ((ic < d->nc - 2) && (h > d->cpl[ic + 1])) ic++;
	{
		const double hh = d->cpl[ic + 1] - d->cpl[ic];
		fc = (hh > EPS) ? ((h - d->cpl[ic]) / hh) : 0.0;
	}
	if (fc < 0.0) fc = 0.0;
	if (fc > 1.0) fc = 1.0;
	i0 = (d->I[((size_t)ic * d->ng) + ig] * (1.0 - fg)) + (d->I[((size_t)ic * d->ng) + ig + 1] * fg);
	i1 = (d->I[((size_t)(ic + 1) * d->ng) + ig] * (1.0 - fg)) + (d->I[((size_t)(ic + 1) * d->ng) + ig + 1] * fg);
	return (i0 * (1.0 - fc)) + (i1 * fc);
}

/* 型 A / B の器具の座標 (x = 配光軸、z = 上)。鏡像の器具は実物の座標に戻す */
static void lamp_frame_ab(const emitter_t *e, vec3_t *px, vec3_t *py, vec3_t *pz)
{
	const double sx = (e->img[0] % 2) ? -1.0 : 1.0;
	const double sy = (e->img[1] % 2) ? -1.0 : 1.0;
	const double sz = (e->img[2] % 2) ? -1.0 : 1.0;
	const vec3_t ex = v_make(sx * e->dir.x, sy * e->dir.y, sz * e->dir.z);
	const vec3_t c0 = v_make(sx * e->cx.x, sy * e->cx.y, sz * e->cx.z);
	const double cr = cos(e->crot * (PI / 180.0)), sr = sin(e->crot * (PI / 180.0));
	vec3_t ez = (fabs(ex.z) < DIR_VERT) ? v_make(0.0, 0.0, 1.0) : c0;
	vec3_t ey;

	ez = v_sub(ez, v_scale(ex, v_dot(ez, ex)));
	ez = v_scale(ez, 1.0 / v_norm(ez));
	ey = v_cross(ez, ex);
	/* rot : 器具を配光軸まわりに回す */
	*px = ex;
	*py = v_add(v_scale(ey, cr), v_scale(ez, sr));
	*pz = v_sub(v_scale(ez, cr), v_scale(ey, sr));
}

/* 型 A / B の器具の座標で (x, y, z) の向きを部屋の座標にする (鏡像でない器具) */
vec3_t photdist_unmap(const emitter_t *e, double x, double y, double z)
{
	vec3_t ex, ey, ez;
	lamp_frame_ab(e, &ex, &ey, &ez);
	return v_add(v_scale(ex, x), v_add(v_scale(ey, y), v_scale(ez, z)));
}

/*
光源 e の向き u (単位ベクトル) への相対光度 Î [1/sr]。
  型 C (と EULUMDAT) : γ = 配光軸からの角、C = cx から cy へ向かう方位 - rot。
  型 A / B : 器具の座標 x = 配光軸 (dir)、z = 「上」(+z を配光軸に直交させた
      向き。配光軸が鉛直なら cx)、y = z x x を rot だけ配光軸まわりに回す。
      型 A : V = 仰角 asin(z)、H = 方位角 atan2(y, x)
      型 B : V = 横軸 y まわりの面の回転角 atan2(z, x)、H = 緯度 asin(y)
*/
double photdist_dir(const ppfd_t *p, const emitter_t *e, vec3_t u)
{
	const photdist_t *d = &p->dist[e->idist];

	if ((d->ptype != 2) && (d->ptype != 3)) {
		double cg = v_dot(u, e->dir);
		double ca;
		if (cg > 1.0) cg = 1.0;
		if (cg < -1.0) cg = -1.0;
		ca = atan2(v_dot(u, e->cy), v_dot(u, e->cx)) * (180.0 / PI) - e->crot;
		return photdist_value(d, acos(cg) * (180.0 / PI), ca);
	}
	{
		/*
		鏡像の器具は左手系になる。上の向き (+z) と右手系から座標を組み直すと、
		鏡像でなく向きの違う実物の配光になる (反射光が -32%〜+33%)。奇数回の
		鏡映を戻し、実物の器具の座標で測る。
		*/
		const double sx = (e->img[0] % 2) ? -1.0 : 1.0;
		const double sy = (e->img[1] % 2) ? -1.0 : 1.0;
		const double sz = (e->img[2] % 2) ? -1.0 : 1.0;
		vec3_t ex, ey, ez;
		double x, y, z, h, v;
		lamp_frame_ab(e, &ex, &ey, &ez);
		u = v_make(sx * u.x, sy * u.y, sz * u.z);
		x = v_dot(u, ex);
		y = v_dot(u, ey);
		z = v_dot(u, ez);
		if (y > 1.0) y = 1.0;
		if (y < -1.0) y = -1.0;
		if (z > 1.0) z = 1.0;
		if (z < -1.0) z = -1.0;
		if (d->ptype == 3) {
			v = asin(z) * (180.0 / PI);
			h = atan2(y, x) * (180.0 / PI);
		}
		else {
			v = atan2(z, x) * (180.0 / PI);
			h = asin(y) * (180.0 / PI);
		}
		return photdist_value_hv(d, h, v);
	}
}

/*
相対光度 Î(γ, C) [1/sr]。∫ Î dΩ = 1 に正規化済みなので、放射束 Φ の
器具の放射強度は I = Φ * Î。表の γ 範囲外は 0。
*/
double photdist_value(const photdist_t *d, double gam, double cang)
{
	int    ig, ic;
	double fg, fc, i0, i1;

	if ((gam < d->gam[0]) || (gam > d->gam[d->ng - 1])) return 0.0;

	/* γ の区間を探す (表は高々数百点なので線形探索で十分) */
	ig = 0;
	while ((ig < d->ng - 2) && (gam > d->gam[ig + 1])) ig++;
	{
		const double h = d->gam[ig + 1] - d->gam[ig];
		fg = (h > EPS) ? ((gam - d->gam[ig]) / h) : 0.0;
	}
	if (fg < 0.0) fg = 0.0;
	if (fg > 1.0) fg = 1.0;

	if (d->nc <= 1) {
		return (d->I[ig] * (1.0 - fg)) + (d->I[ig + 1] * fg);
	}

	cang = fmod(cang, 360.0);
	if (cang < 0.0) cang += 360.0;

	ic = 0;
	while ((ic < d->nc - 2) && (cang > d->cpl[ic + 1])) ic++;
	{
		const double h = d->cpl[ic + 1] - d->cpl[ic];
		fc = (h > EPS) ? ((cang - d->cpl[ic]) / h) : 0.0;
	}
	if (fc < 0.0) fc = 0.0;
	if (fc > 1.0) fc = 1.0;

	i0 = (d->I[((size_t)ic * d->ng) + ig] * (1.0 - fg))
	   + (d->I[((size_t)ic * d->ng) + ig + 1] * fg);
	i1 = (d->I[((size_t)(ic + 1) * d->ng) + ig] * (1.0 - fg))
	   + (d->I[((size_t)(ic + 1) * d->ng) + ig + 1] * fg);

	return (i0 * (1.0 - fc)) + (i1 * fc);
}

/* 向き u への光度 (放射束 1 W あたり、∫I dΩ = 1) */
double emit_intensity(const ppfd_t *p, const emitter_t *e, vec3_t u)
{
	double c;

	if (e->idist >= 0) return photdist_dir(p, e, u);
	if (e->mexp < 0.0) return 1.0 / (4.0 * PI);
	c = v_dot(e->dir, u);
	return (c <= 0.0) ? 0.0 : ((e->mexp + 1.0) / (2.0 * PI) * pow(c, e->mexp));
}
