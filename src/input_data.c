/*
input_data.c

.ppfd 入力ファイルの読み込み (key = value 形式、OpenFDTD sol/input_data.c の方式)。

分光グリッド (wavelength キー) と作用曲線 (actionspectrum キー) は他の
すべてのキーの解釈に必要なので、ファイルを 2 回走査する
(1 回目 : グリッドの確定 / 2 回目 : 本体)。

キー省略時の既定値は「省略しても意味が変わらない」値に初期化し、
未知のキーは黙って読み飛ばす (前方互換)。
*/

#include "ppfd.h"
#include <ctype.h>

#define MAXTOKEN 512
#define K_BOLTZ (1.380649e-23)

/* 動的配列の伸長 (C99 VLA は MSVC 非対応のため malloc/realloc + フラット配列) */
#define APPEND(ptr, num, cap, type) \
	do { \
		if ((num) >= (cap)) { \
			(cap) = (cap) ? (2 * (cap)) : 16; \
			(ptr) = (type *)realloc((ptr), (size_t)(cap) * sizeof(type)); \
			if ((ptr) == NULL) { fprintf(stderr, "*** out of memory\n"); exit(1); } \
		} \
	} while (0)

/* 昇順に並べ替える (遮蔽物の範囲指定はどちら向きでもよい) */
#define SORT2(a, b) \
	do { \
		if ((a) > (b)) { const double t_ = (a); (a) = (b); (b) = t_; } \
	} while (0)

int find_mat(const ppfd_t *p, const char *name)
{
	int i;
	/* 入力で定義した材料を先に探す (組み込みの 0 番 black を定義し直せるように) */
	for (i = 1; i < p->nmat; i++) {
		if (!strcmp(p->mat[i].name, name)) return i;
	}
	return ((p->nmat > 0) && !strcmp(p->mat[0].name, name)) ? 0 : -1;
}

int find_spec(const ppfd_t *p, const char *name)
{
	int i;
	for (i = 0; i < p->nspec; i++) {
		if (!strcmp(p->spec[i].name, name)) return i;
	}
	return -1;
}

/* 面名 -> 面番号 (0:xmin 1:xmax 2:ymin 3:ymax 4:zmin 5:zmax) */
static int faceid(const char *s)
{
	if (streq_ci(s, "xmin")) return 0;
	if (streq_ci(s, "xmax")) return 1;
	if (streq_ci(s, "ymin")) return 2;
	if (streq_ci(s, "ymax")) return 3;
	if (streq_ci(s, "zmin") || streq_ci(s, "floor")) return 4;
	if (streq_ci(s, "zmax") || streq_ci(s, "ceiling")) return 5;
	return -1;
}

static void input_bad(ppfd_t *, const char *, const char *);
static void input_warn(ppfd_t *, const char *);

/* Windows のメモ帳などが先頭に付ける UTF-8 の BOM を外す */
static void strip_bom(char *buf)
{
	if (!strncmp(buf, "\xEF\xBB\xBF", 3)) memmove(buf, buf + 3, strlen(buf + 3) + 1);
}

/* 行を 1 本読んで正規化する。EOF で 0、"end" で 0 (*ended = 1) を返す */
static int readline_norm(ppfd_t *p, FILE *fp, char *buf, size_t sz, int *lineno, int *ended)
{
	int rc;

	*ended = 0;
	while ((rc = read_line(fp, buf, sz)) != 0) {
		size_t n;
		(*lineno)++;                /* ファイル上の行番号 (警告に使う) */
		if (*lineno == 1) strip_bom(buf);
		if ((rc < 0) && (buf[0] != '#')) {
			p->inln = *lineno;
			buf[40] = '\0';
			input_bad(p, "line too long", buf);
			continue;
		}
		if (strlen(buf) <= 1) continue;
		if (buf[0] == '#') continue;
		n = strlen(buf);
		while ((n > 0) && ((buf[n - 1] == '\n') || (buf[n - 1] == '\r'))) {
			buf[--n] = '\0';
		}
		if (!strncmp(buf, "end", 3) && ((buf[3] == '\0') || (buf[3] == ' ') || (buf[3] == '\t'))) {
			*ended = 1;
			return 0;
		}
		if (n == 0) continue;
		return 1;
	}
	return 0;
}

/*
入力の数値はすべてここを通す。atof / atoi は読めない文字を黙って 0 や途中までの
値にする (1.0 の 1 を小文字の l で打つと 0 W、100mW が 100 W、O.7 が 0、
0,9 が 0、1e5 回が 1 回) ので使わない。最後まで数値として読めなければ
行番号つきで報告し、入力の読み終わりで計算を止める。
*/
static void input_bad(ppfd_t *p, const char *what, const char *tok)
{
	fprintf(stderr, "*** line %d : %s : \"%.80s\"\n", p->inln, what, tok);
	p->ninbad++;
}

static double numf(ppfd_t *p, const char *s)
{
	char  *end;
	const double v = strtod(s, &end);

	/* v - v は inf / nan なら 0 にならない */
	if ((end == s) || (*end != '\0') || !((v - v) == 0.0)) {
		input_bad(p, "not a number", s);
		return 0.0;
	}
	return v;
}

static int numi(ppfd_t *p, const char *s)
{
	const int    nb = p->ninbad;
	const double v = numf(p, s);

	if (p->ninbad != nb) return 0;
	if ((v != floor(v)) || (fabs(v) > 2147483647.0)) {
		input_bad(p, "not an integer", s);
		return 0;
	}
	return (int)v;
}

/* "λ:v" または "λ:v1:v2" を分解する。戻り値 = 取れた値の数 (1 or 2)、失敗は 0 */
static int parse_pair(ppfd_t *p, const char *tok, double *lam, double *v1, double *v2)
{
	char   tmp[256];
	char  *c1, *c2;

	strncpy(tmp, tok, sizeof(tmp) - 1);
	tmp[sizeof(tmp) - 1] = '\0';
	c1 = strchr(tmp, ':');
	if (c1 == NULL) {
		input_bad(p, "not of the form lambda:value", tok);
		return 0;
	}
	*c1++ = '\0';
	c2 = strchr(c1, ':');
	if (c2 != NULL) *c2++ = '\0';

	*lam = numf(p, tmp);
	*v1 = numf(p, c1);
	if (c2 != NULL) {
		*v2 = numf(p, c2);
		return 2;
	}
	return 1;
}

/*
分光テーブルをグリッドへ再標本化する。
tok[0..ntok-1] は "λ:v[:v2]" 形式、または file <path> のときは読み込み済みの配列。
*/
static void resample(const ppfd_t *p, const double *xl, const double *y, int n, double *out)
{
	int i;
	for (i = 0; i < p->nlam; i++) {
		out[i] = interp_table(xl, y, n, p->lam[i]);
	}
}

/* 名前を写す。長い名前を黙って切ると、正しく書いた参照が「知らない名前」になる */
static void copy_name(ppfd_t *p, char *dst, const char *src)
{
	if (strlen(src) > NAMELEN - 1) {
		char msg[80];
		sprintf(msg, "name longer than %d bytes", NAMELEN - 1);
		input_bad(p, msg, src);
	}
	strncpy(dst, src, NAMELEN - 1);
	dst[NAMELEN - 1] = '\0';
}

/*
反射率の表が計算する波長範囲を覆っているか。外側は端の値を延ばすので、µm で書いた表は
全波長が一定の値になり (PPFD が半分)、PAR だけの表は遠赤色も赤色と同じ反射率になる。
*/
static void table_cover(ppfd_t *p, const double *xl, int n, const char *name)
{
	/* 評価に効く 400 - 735 nm (PAR と R:FR の帯域) のうち、計算する範囲だけを見る */
	const double glo = (p->lam0 > 400.0) ? p->lam0 : 400.0;
	const double end = p->lam0 + ((p->nlam - 1) * p->dlam), ghi = (end < 735.0) ? end : 735.0;
	char msg[200];

	if (n < 2) return;                      /* 1 点だけの表は一定の値のつもり */
	if (xl[n - 1] < 20.0) {
		input_bad(p, "wavelengths must be in nm (micrometres?)", name);
	}
	else if ((xl[n - 1] < p->lam0) || (xl[0] > end)) {
		input_bad(p, "the table lies outside the computed wavelength range", name);
	}
	else if ((xl[0] > glo + 10.0) || (xl[n - 1] < ghi - 10.0)) {
		sprintf(msg, "material %.40s : the table covers %g - %g nm; its end values are held over the rest of %g - %g nm",
			name, xl[0], xl[n - 1], glo, ghi);
		input_warn(p, msg);
	}
}

/* 波長は昇順でなければ補間できない (降順だと全波長が先頭の値になる) */
static int table_ascending(ppfd_t *p, const double *xl, int n, const char *name)
{
	int i;
	for (i = 1; i < n; i++) {
		if (xl[i] < xl[i - 1]) {
			input_bad(p, "wavelengths are not in ascending order", name);
			return 0;
		}
	}
	return 1;
}

/*
表のファイルの 1 行を数値に分ける。区切りは空白・タブ・セミコロン・コンマ
(分光器の CSV)。戻り値 = 読めた値の数 (最大 4、5 列目から先は見ない)。
読めない文字があれば *bad にその場所を返す。

コンマは小数点にも使われる (欧州の分光器の "400 0,5")。sscanf で読むと整数部
だけが残って全部 0 か 1 の表になる (照度 -61%) ので、ほかの区切りと数字に
挟まれたコンマが同じ行にあれば小数点とみて弾く (どちらの意味か決めない)。
*/
static int split_table_line(char *buf, double *v, const char **bad)
{
	size_t i;
	int    tight = 0, sep = 0, n = 0;
	char  *q;

	*bad = NULL;
	q = strchr(buf, '#');
	if (q != NULL) *q = '\0';
	i = strlen(buf);
	while ((i > 0) && isspace((unsigned char)buf[i - 1])) buf[--i] = '\0';
	while (isspace((unsigned char)*buf)) buf++;

	for (i = 0; buf[i] != '\0'; i++) {
		if (buf[i] == ',') {
			if ((i > 0) && isdigit((unsigned char)buf[i - 1]) && isdigit((unsigned char)buf[i + 1])) tight = 1;
		}
		else if ((buf[i] == ';') || isspace((unsigned char)buf[i])) {
			/* "400, 0.5" のようにコンマに添えた空白は区切りとして数えない */
			size_t j = i;
			while (isspace((unsigned char)buf[j])) j++;
			if ((buf[j] != ',') && ((i == 0) || (buf[i - 1] != ','))) sep = 1;
			if (j > i) i = j - 1;
		}
	}
	if (tight && sep && (isdigit((unsigned char)buf[0]))) {
		*bad = buf;
		return 0;
	}

	for (q = strtok(buf, " \t\r\n;,"); (q != NULL) && (n < 4); q = strtok(NULL, " \t\r\n;,")) {
		char *end;
		v[n] = strtod(q, &end);
		if ((*end != '\0') || !((v[n] - v[n]) == 0.0)) {
			*bad = q;
			return n;
		}
		n++;
	}
	return n;
}

/*
"λ v [v2]" 形式のテキストを読む。戻り値 = 行数 (0 = 失敗)。
数値の行が始まる前の、数値で始まらない行 (見出し) と値が 1 つだけの行は読み
飛ばす。始まった後の読めない行は、黙って捨てると別の表になる (1 行で照度
+24%) ので弾く。maxcol = 2 なら 3 列目は使わないことを警告する。
*/
static int read_tablefile(ppfd_t *p, const char *path, double **xl, double **y1, double **y2, int maxcol)
{
	FILE   *fp = fopen(path, "r");
	char    buf[LINELEN];
	int     n = 0, cap = 0, line = 0, rc, extra = 0, has3 = 0;
	double *a = NULL, *b = NULL, *c = NULL;

	if (fp == NULL) return 0;

	while ((rc = read_line(fp, buf, sizeof(buf))) != 0) {
		double      v[4] = {0.0, 0.0, 0.0, 0.0};
		const char *bad;
		int         nv;
		line++;
		if (line == 1) strip_bom(buf);
		if (buf[0] == '#') continue;
		nv = split_table_line(buf, v, &bad);
		if (rc < 0) bad = "(line too long)";
		if ((nv == 0) && (bad == NULL)) continue;       /* 空行 */
		if (n == 0) {
			if ((bad != NULL) && (nv == 0) && !isdigit((unsigned char)bad[0])) continue;   /* 見出し */
			if ((bad == NULL) && (nv == 1)) continue;                                      /* 点数など */
		}
		if ((bad != NULL) || (nv < 2)) {
			fprintf(stderr, "*** %s : line %d : %s : \"%.80s\"\n", path, line,
				(bad == NULL) ? "a value is missing"
				: ((nv == 0) && (strchr(bad, ',') != NULL))
					? "decimal comma? (use a point, or commas only as separators)" : "not a number",
				(bad == NULL) ? buf : bad);
			p->ninbad++;
			fclose(fp);
			free(a);
			free(b);
			free(c);
			return 0;
		}
		if ((nv > maxcol) && (maxcol == 3)) {
			/* 吸収率を挟んだ表 (λ R A T) の 3 列目を τ と読むと、葉が何倍も光を通す */
			fprintf(stderr, "*** %s : line %d : more than 3 columns (a material file takes lambda, rho, tau)\n", path, line);
			p->ninbad++;
			fclose(fp);
			free(a);
			free(b);
			free(c);
			return 0;
		}
		if (nv > maxcol) extra = 1;
		if ((maxcol == 3) && (n > 0) && ((nv >= 3) != has3)) {
			fprintf(stderr, "*** %s : line %d : give tau (the third column) on every line or on none\n", path, line);
			p->ninbad++;
			fclose(fp);
			free(a);
			free(b);
			free(c);
			return 0;
		}
		has3 = (nv >= 3);
		if (n >= cap) {
			cap = cap ? (2 * cap) : 64;
			a = (double *)realloc(a, (size_t)cap * sizeof(double));
			b = (double *)realloc(b, (size_t)cap * sizeof(double));
			c = (double *)realloc(c, (size_t)cap * sizeof(double));
			if ((a == NULL) || (b == NULL) || (c == NULL)) { fprintf(stderr, "*** out of memory\n"); exit(1); }
		}
		a[n] = v[0];
		b[n] = v[1];
		c[n] = v[2];
		n++;
	}
	if (extra) {
		char msg[200];
		sprintf(msg, "%.100s : only the first two columns (lambda, value) are used", path);
		input_warn(p, msg);
	}
	fclose(fp);
	if (!table_ascending(p, a, n, path)) {
		free(a);
		free(b);
		free(c);
		return 0;
	}

	*xl = a;
	*y1 = b;
	*y2 = c;
	return n;
}

/*
材料の分光特性を組み立てる。tok[k] 以降が mode + 引数。
戻り値 0 = 成功。
*/
static int build_material(ppfd_t *p, pmat_t *m, char **tok, int ntok, int k)
{
	int i;

	m->rho = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	m->tau = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	m->rhos = 0.0;

	/*
	鏡面反射率は末尾の "specular <v>" で与える (モードによらず共通)。
	波長非依存のスカラ : 反射フィルムや研磨アルミはほぼ中性なので、
	分光にせず 1 個の値で持つ (README に明記)。
	*/
	/*
	光沢反射は末尾の "glossy <ρg> <n>" (montecarlo のみ。鏡面の向きのまわりの
	cos^n ローブ)。specular と同じく波長非依存のスカラ。
	*/
	m->rhog = 0.0;
	m->gexp = 0.0;
	/* モード名と最初の引数 (値・ファイル名) の後ろから探す。順序はどちらでもよい */
	for (i = k + 2; i < ntok; i++) {
		if (streq_ci(tok[i], "glossy") || streq_ci(tok[i], "specular") || streq_ci(tok[i], "mirror")) break;
	}
	{
		int j = i;
		while (j < ntok) {
			if (streq_ci(tok[j], "glossy") && (j + 2 < ntok)) {
				m->rhog = numf(p, tok[j + 1]);
				m->gexp = numf(p, tok[j + 2]);
				j += 3;
			}
			else if ((streq_ci(tok[j], "specular") || streq_ci(tok[j], "mirror")) && (j + 1 < ntok)) {
				m->rhos = numf(p, tok[j + 1]);
				j += 2;
			}
			else {
				input_bad(p, "unexpected material option", tok[j]);
				return 1;
			}
		}
		/* 範囲外の値は 0..1 へ丸めずに弾く (1.5 を 1 と読むと別の材料になる) */
		if ((m->rhog < 0.0) || (m->rhog > 1.0) || (m->rhos < 0.0) || (m->rhos > 1.0) || (m->gexp < 0.0)) return 1;
		if (i < ntok) ntok = i;     /* 以降はモード引数から外す */
	}

	if (k >= ntok) return 1;

	if (streq_ci(tok[k], "gray") || streq_ci(tok[k], "grey")) {
		const double r = (k + 1 < ntok) ? numf(p, tok[k + 1]) : 0.0;
		const double t = (k + 2 < ntok) ? numf(p, tok[k + 2]) : 0.0;
		if ((k + 1 >= ntok) || (k + 3 < ntok)) return 1;
		for (i = 0; i < p->nlam; i++) {
			m->rho[i] = r;
			m->tau[i] = t;
		}
		return 0;
	}
	else if (streq_ci(tok[k], "table")) {
		double *xl, *y1, *y2;
		int     n = 0, j, np0 = 0;
		const int nmax = ntok - k - 1;
		if (nmax <= 0) return 1;
		xl = (double *)xmalloc((size_t)nmax * sizeof(double));
		y1 = (double *)xmalloc((size_t)nmax * sizeof(double));
		y2 = (double *)xmalloc((size_t)nmax * sizeof(double));
		for (j = k + 1; j < ntok; j++) {
			double lam = 0, v1 = 0, v2 = 0;
			const int np = parse_pair(p, tok[j], &lam, &v1, &v2);
			if (np == 0) continue;
			if ((n > 0) && (np != np0)) {
				/* 書いていない点を τ = 0 と読むと、その波長だけ葉が光を通さなくなる */
				input_bad(p, "give tau at every point of the table or at none", tok[j]);
				continue;
			}
			np0 = np;
			xl[n] = lam;
			y1[n] = v1;
			y2[n] = v2;
			n++;
		}
		if ((n == 0) || !table_ascending(p, xl, n, "table")) { free(xl); free(y1); free(y2); return 1; }
		table_cover(p, xl, n, m->name);
		resample(p, xl, y1, n, m->rho);
		resample(p, xl, y2, n, m->tau);
		free(xl); free(y1); free(y2);
		return 0;
	}
	else if (streq_ci(tok[k], "file")) {
		double *xl = NULL, *y1 = NULL, *y2 = NULL;
		int     n;
		if (k + 1 >= ntok) return 1;
		n = read_tablefile(p, tok[k + 1], &xl, &y1, &y2, 3);
		if (n == 0) return 1;
		table_cover(p, xl, n, m->name);
		resample(p, xl, y1, n, m->rho);
		resample(p, xl, y2, n, m->tau);
		free(xl); free(y1); free(y2);
		return 0;
	}

	return 1;
}

/* スペクトル (ビン重み、総和 1) を組み立てる。戻り値 0 = 成功 */
/*
スペクトルの放射束のうち、計算する波長範囲 [lam0 - dλ/2, lam_end + dλ/2] に
入る割合。範囲外の分は計算に乗らない : W 欄で与えた放射束 (スペクトル全体の
値) にこの割合を掛けて範囲内の分だけを光源に持たせる (以前は範囲内のビンへ
全量を押し込んでいたので、400-700 nm の計算に 730 nm の LED 1 W を入れると
PPF が 2000 倍に、3000 K の黒体なら約 12 倍になっていた)。外れが 1e-4 (0.01%)
未満なら厳密に 1 とする : 白色 LED の蛍光体のガウス形の裾 (380-780 nm の外へ
1e-5 程度) のような無視できる分で値もログも変えない (ふつうの入力は 1 ビットも
変わらない)。
*/
static double spec_fin(double fout)
{
	return (fout < 1e-4) ? 1.0 : (1.0 - fout);
}

/* ガウス形 (中心 c、半値全幅 fw) の範囲 [lo, hi] の外の割合 */
static double gauss_out(double c, double fw, double lo, double hi)
{
	const double sig = fw / (2.0 * sqrt(2.0 * log(2.0)));
	return 0.5 * erfc((hi - c) / (sig * sqrt(2.0))) + 0.5 * erfc((c - lo) / (sig * sqrt(2.0)));
}

/* 区分線形の表の [a, b] の積分 (表の範囲の外は 0) */
static double table_integral(const double *x, const double *y, int n, double a, double b)
{
	double s = 0.0;
	int    j;
	for (j = 0; j + 1 < n; j++) {
		const double x0 = x[j], x1 = x[j + 1];
		const double l = (x0 > a) ? x0 : a, h = (x1 < b) ? x1 : b;
		if ((x1 <= x0) || (h <= l)) continue;
		{
			const double yl = y[j] + ((y[j + 1] - y[j]) * (l - x0) / (x1 - x0));
			const double yh = y[j] + ((y[j + 1] - y[j]) * (h - x0) / (x1 - x0));
			s += 0.5 * (yl + yh) * (h - l);
		}
	}
	return s;
}

/* 波長 l の線が帯域に入る割合 (端の上なら半分) */
static double line_in(double l, double a, double b)
{
	if ((fabs(l - a) < 1e-9) || (fabs(l - b) < 1e-9)) return 0.5;
	return ((l > a) && (l < b)) ? 1.0 : 0.0;
}

/*
高さ 1 のガウス形のビン i の重み (分光密度のビン平均)。半値全幅が刻みの 2 倍以上なら
中心の値で足りる (なめらかなので和は積分に指数的に近い)。それより細いピークを中心の
値で代表させると、ビンの中心との位置関係で何割も増減し (5 nm 幅・10 nm 刻みで
PPFD -26%)、刻みより細い線は消えて消灯になるので、ビンの積分を erfc の閉形式で取る。
*/
static double gauss_bin(const ppfd_t *p, int i, double c, double fw)
{
	if (fw >= (2.0 * p->dlam)) {
		const double t = (p->lam[i] - c) / fw;
		return exp(-4.0 * log(2.0) * t * t);
	}
	return (0.5 * sqrt(PI / log(2.0)) * fw / p->dlam)
	     * (1.0 - gauss_out(c, fw, p->lam[i] - (0.5 * p->dlam), p->lam[i] + (0.5 * p->dlam)));
}

/* 区分線形の表の積分 [a, b]。表の外は端の値を延ばす (interp_table と同じ) */
static double table_held(const double *x, const double *y, int n, double a, double b)
{
	double s = table_integral(x, y, n, a, b);
	if (a < x[0]) s += y[0] * (((b < x[0]) ? b : x[0]) - a);
	if (b > x[n - 1]) s += y[n - 1] * (b - ((a > x[n - 1]) ? a : x[n - 1]));
	return s;
}

/* 細分した重みを総和 1 にする (負の値は雑音なので 0) */
static void fine_normalize(const ppfd_t *p, spec_t *s)
{
	double sum = 0.0;
	int    j;
	for (j = 0; j < p->nlam * NFINE; j++) {
		if (s->fine[j] < 0.0) s->fine[j] = 0.0;
		sum += s->fine[j];
	}
	if (sum <= 0.0) {
		free(s->fine);
		s->fine = NULL;
		return;
	}
	for (j = 0; j < p->nlam * NFINE; j++) s->fine[j] /= sum;
}

static int build_spectrum(ppfd_t *p, spec_t *s, char **tok, int ntok, int k)
{
	const double hf = p->dlam / NFINE;
	const double glo = p->lam0 - (0.5 * p->dlam);
	const double ghi = p->lam[p->nlam - 1] + (0.5 * p->dlam);
	double in;              /* 計算する範囲に入る分 */
	int i;

	s->w = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	s->fin = 1.0;
	if (k >= ntok) return 1;

	if (streq_ci(tok[k], "mono")) {
		/*
		単色光。グリッド点に乗らない波長は隣接 2 点へ線形配分する。
		光量子換算係数 k(λ) は λ の 1 次式なので、この配分で PPFD は厳密。
		*/
		double f;
		int    i0;
		if (ntok != k + 2) return 1;
		s->mono = numf(p, tok[k + 1]);
		s->bred = line_in(s->mono, 655.0, 665.0);
		s->bfr = line_in(s->mono, 725.0, 735.0);
		f = (s->mono - p->lam0) / p->dlam;
		if ((f < -EPS) || (f > (p->nlam - 1) + EPS)) return 2;   /* グリッド外 */
		i0 = (int)f;
		if (i0 >= p->nlam - 1) {
			s->w[p->nlam - 1] = 1.0;
		}
		else {
			const double fr = f - i0;
			s->w[i0]     = 1.0 - fr;
			s->w[i0 + 1] = fr;
		}
		return 0;
	}
	else if (streq_ci(tok[k], "gauss")) {
		const double c = (k + 1 < ntok) ? numf(p, tok[k + 1]) : 0.0;
		const double fw = (k + 2 < ntok) ? numf(p, tok[k + 2]) : 0.0;
		if ((fw <= 0.0) || (ntok != k + 3)) return 1;
		for (i = 0; i < p->nlam; i++) {
			s->w[i] = gauss_bin(p, i, c, fw);
		}
		spec_normalize(s->w, p->nlam);
		s->fine = (double *)xmalloc((size_t)p->nlam * NFINE * sizeof(double));
		for (i = 0; i < p->nlam * NFINE; i++) s->fine[i] = 1.0 - gauss_out(c, fw, glo + (i * hf), glo + ((i + 1) * hf));
		fine_normalize(p, s);
		s->fin = spec_fin(gauss_out(c, fw, glo, ghi));
		in = 1.0 - gauss_out(c, fw, glo, ghi);
		if (in > EPS) {
			s->bred = (1.0 - gauss_out(c, fw, 655.0, 665.0)) / in;
			s->bfr = (1.0 - gauss_out(c, fw, 725.0, 735.0)) / in;
		}
		return 0;
	}
	else if (streq_ci(tok[k], "sum")) {
		/* 3 つ組 (中心, 半値全幅, 重み) の繰り返し : 白色 LED = 青ピーク + 蛍光体 */
		int j;
		int npeak = 0;
		double wsum = 0.0, wout = 0.0;
		if (((ntok - k - 1) % 3) != 0) return 1;         /* 3 つ組になっていない */
		s->fine = (double *)xcalloc((size_t)p->nlam * NFINE, sizeof(double));
		for (j = k + 1; j + 2 < ntok; j += 3) {
			const double c = numf(p, tok[j]);
			const double fw = numf(p, tok[j + 1]);
			const double a = numf(p, tok[j + 2]);
			if ((fw <= 0.0) || (a < 0.0)) return 1;           /* 負の放射束は無い */
			for (i = 0; i < p->nlam; i++) s->w[i] += a * gauss_bin(p, i, c, fw);
			for (i = 0; i < p->nlam * NFINE; i++) {
				s->fine[i] += a * fw * (1.0 - gauss_out(c, fw, glo + (i * hf), glo + ((i + 1) * hf)));
			}
			/* ピークの放射束は a × fw に比例 (ガウス形の積分) */
			wsum += a * fw;
			wout += a * fw * gauss_out(c, fw, glo, ghi);
			s->bred += a * fw * (1.0 - gauss_out(c, fw, 655.0, 665.0));
			s->bfr += a * fw * (1.0 - gauss_out(c, fw, 725.0, 735.0));
			npeak++;
		}
		if (npeak == 0) return 1;
		spec_normalize(s->w, p->nlam);
		fine_normalize(p, s);
		if (wsum > 0.0) s->fin = spec_fin(wout / wsum);
		in = wsum - wout;
		if (in > EPS * wsum) {
			s->bred /= in;
			s->bfr /= in;
		}
		return 0;
	}
	else if (streq_ci(tok[k], "blackbody")) {
		const double T = (k + 1 < ntok) ? numf(p, tok[k + 1]) : 0.0;
		if ((T <= 0.0) || (ntok != k + 2)) return 1;
		for (i = 0; i < p->nlam; i++) {
			const double lm = p->lam[i] * 1e-9;
			const double x = (H_PLANCK * C0) / (lm * K_BOLTZ * T);
			s->w[i] = (x < 700.0) ? (1.0 / (pow(lm, 5.0) * (exp(x) - 1.0))) : 0.0;
		}
		spec_normalize(s->w, p->nlam);
		/*
		範囲内の割合 : ∫_lo^hi λ^-5 / (e^{a/λ} - 1) dλ (Simpson、4000 区間) と
		全波長の積分 a^-4 π^4 / 15 (a = hc / kT) の比
		*/
		{
			const double a = (H_PLANCK * C0) / (K_BOLTZ * T);
			const int    nsimp = 4000;
			const double lo = (glo > 1.0 ? glo : 1.0) * 1e-9, hi = ghi * 1e-9;
			const double h = (hi - lo) / nsimp;
			double sum = 0.0, tot;
			int    j;
			for (j = 0; j <= nsimp; j++) {
				const double lm = lo + (j * h);
				const double x = a / lm;
				const double f = (x < 700.0) ? (1.0 / (pow(lm, 5.0) * (exp(x) - 1.0))) : 0.0;
				sum += f * (((j == 0) || (j == nsimp)) ? 1.0 : ((j % 2) ? 4.0 : 2.0));
			}
			sum *= h / 3.0;
			tot = pow(PI, 4.0) / (15.0 * pow(a, 4.0));
			s->fin = spec_fin(1.0 - (sum / tot));
			/* 帯域の割合 (なめらかなので 1 nm ごとの中点則で足りる) */
			for (j = 0; (j < 10) && (sum > 0.0); j++) {
				const double l1 = (655.5 + j) * 1e-9, l2 = (725.5 + j) * 1e-9;
				if (a / l1 < 700.0) s->bred += 1e-9 / (pow(l1, 5.0) * (exp(a / l1) - 1.0)) / sum;
				if (a / l2 < 700.0) s->bfr += 1e-9 / (pow(l2, 5.0) * (exp(a / l2) - 1.0)) / sum;
			}
		}
		return 0;
	}
	else if (streq_ci(tok[k], "table") || streq_ci(tok[k], "file")) {
		double *xl = NULL, *y1 = NULL, *y2 = NULL;
		double  neg = 0.0, pos = 0.0, ext = 0.0;
		char    msg[256];
		int     n = 0;
		if (streq_ci(tok[k], "file")) {
			if (k + 1 >= ntok) return 1;
			n = read_tablefile(p, tok[k + 1], &xl, &y1, &y2, 2);
		}
		else {
			int j;
			const int nmax = ntok - k - 1;
			if (nmax <= 0) return 1;
			xl = (double *)xmalloc((size_t)nmax * sizeof(double));
			y1 = (double *)xmalloc((size_t)nmax * sizeof(double));
			y2 = (double *)xmalloc((size_t)nmax * sizeof(double));
			for (j = k + 1; j < ntok; j++) {
				double lam = 0, v1 = 0, v2 = 0;
				if (parse_pair(p, tok[j], &lam, &v1, &v2) != 1) {
					if (strchr(tok[j], ':') != NULL) input_bad(p, "a spectrum takes lambda:value", tok[j]);
					continue;
				}
				xl[n] = lam;
				y1[n] = v1;
				y2[n] = v2;
				n++;
			}
		}
		if ((n == 0) || !table_ascending(p, xl, n, "table")) { free(xl); free(y1); free(y2); return 1; }
		/*
		テーブルは分光放射束密度 [W/nm 相対]。グリッド中心で標本化して
		ビン重みにする (どのみち総和 1 へ正規化するので dλ 倍は不要)。
		表の刻みが計算の刻みより細かければ、ビンの中の平均にする : 中心の値だけを
		取ると、細い輝線 (蛍光体の赤など) を丸ごと落とすか何倍にも数える。
		範囲外は interp_table が端値でクランプするため、テーブルの外側で
		0 にしたい場合は両端に 0 の点を明示すること。
		*/
		{
			int fine = 0;
			for (i = 1; i < n; i++) {
				if ((xl[i] - xl[i - 1] < p->dlam * (1.0 - 1e-9)) && (xl[i] > glo) && (xl[i - 1] < ghi)) fine = 1;
			}
			if (fine) {
				for (i = 0; i < p->nlam; i++) {
					s->w[i] = table_held(xl, y1, n, p->lam[i] - (0.5 * p->dlam), p->lam[i] + (0.5 * p->dlam)) / p->dlam;
				}
			}
			else {
				resample(p, xl, y1, n, s->w);
			}
			in = table_held(xl, y1, n, glo, ghi);
			if (in > 0.0) {
				s->bred = table_held(xl, y1, n, 655.0, 665.0) / in;
				s->bfr = table_held(xl, y1, n, 725.0, 735.0) / in;
			}
		}
		for (i = 0; i < p->nlam; i++) {
			if (s->w[i] < 0.0) {
				neg -= s->w[i];                 /* 実測の雑音なら僅か */
				s->w[i] = 0.0;
			}
			pos += s->w[i];
			if ((p->lam[i] < xl[0]) || (p->lam[i] > xl[n - 1])) ext += s->w[i];
		}
		if (pos <= 0.0) {
			input_bad(p, "spectrum is zero over the computed wavelength range", s->name);
			free(xl); free(y1); free(y2);
			return 1;
		}
		if (neg > 0.01 * pos) {
			sprintf(msg, "spectrum \"%.60s\" : negative values (%.3g %% of the total) are taken as 0",
				s->name, 100.0 * neg / pos);
			input_warn(p, msg);
		}
		if ((n > 1) && (xl[n - 1] < 20.0)) {
			input_bad(p, "wavelengths must be in nm (micrometres?)", s->name);
		}
		else if ((xl[n - 1] < glo) || (xl[0] > ghi)) {
			sprintf(msg, "spectrum \"%.60s\" : the table covers %g - %g nm, outside the computed range; it gives no light",
				s->name, xl[0], xl[n - 1]);
			input_warn(p, msg);
		}
		else if (ext > 0.01 * pos) {
			sprintf(msg, "spectrum \"%.60s\" : the table covers %g - %g nm; its end values are held outside, which "
				"is %.3g %% of the flux (add points with 0)", s->name, xl[0], xl[n - 1], 100.0 * ext / pos);
			input_warn(p, msg);
		}
		spec_normalize(s->w, p->nlam);
		s->fine = (double *)xmalloc((size_t)p->nlam * NFINE * sizeof(double));
		for (i = 0; i < p->nlam * NFINE; i++) s->fine[i] = table_held(xl, y1, n, glo + (i * hf), glo + ((i + 1) * hf));
		fine_normalize(p, s);
		/* 表の範囲のうち計算する波長範囲に入る割合 (表は区分線形、表の外は数えない) */
		{
			const double tot = table_integral(xl, y1, n, -1e300, 1e300);
			if (tot > 0.0) s->fin = spec_fin(1.0 - (table_integral(xl, y1, n, glo, ghi) / tot));
		}
		free(xl); free(y1); free(y2);
		return 0;
	}

	return 1;
}

/*
スペクトルの裾を切って有効ビン範囲 [i0, i1] を決める。

gauss / blackbody は数学的にはどこまでも裾を引くが、ピークの 1e-10 以下は
物理的にも数値的にも無意味で、内側ループ長 (= 実行時間) を 3 倍近く
悪化させる。切ったあと総和 1 へ再正規化するので放射束は厳密に保存する。
mono はこれで 1〜2 ビンになる。
*/
static void spec_trim(spec_t *s, int nlam)
{
	const double thresh = 1e-10;
	double wmax = 0.0;
	int    i;

	for (i = 0; i < nlam; i++) {
		if (s->w[i] > wmax) wmax = s->w[i];
	}
	for (i = 0; i < nlam; i++) {
		if (s->w[i] < (thresh * wmax)) s->w[i] = 0.0;
	}
	spec_normalize(s->w, nlam);

	s->i0 = 0;
	s->i1 = nlam - 1;
	while ((s->i0 < nlam - 1) && (s->w[s->i0] == 0.0)) s->i0++;
	while ((s->i1 > s->i0) && (s->w[s->i1] == 0.0)) s->i1--;
}

/*
dir から正規直交系を 2 組作る。

  ax, ay : 面光源のローカル軸 (向きは任意でよい)
  cx, cy : 実測配光の C 面基準。dir = (0,0,-1) のとき cx = +x, cy = +y に
           なるよう +x を dir に直交化して作る (C=0 が +x、C=90 が +y)。
*/
static void make_frame(emitter_t *e)
{
	vec3_t up = v_make(0, 0, 1);
	vec3_t t;
	double s;

	/* 真上・真下だけ w を y 方向にする (傾けた器具では w は水平) */
	if (fabs(e->dir.z) >= DIR_VERT) up = v_make(1, 0, 0);
	e->ax = v_unit(v_cross(up, e->dir));
	e->ay = v_unit(v_cross(e->dir, e->ax));

	t = v_make(1, 0, 0);
	if (fabs(v_dot(e->dir, t)) > 0.9) t = v_make(0, 1, 0);
	s = v_dot(t, e->dir);
	e->cx = v_unit(v_sub(t, v_scale(e->dir, s)));
	e->cy = v_unit(v_cross(e->cx, e->dir));
}

/* スペクトル既知の光源で PPF [µmol/s] から放射束 [W] へ */
static double flux_from_ppf(const ppfd_t *p, int is, double ppf)
{
	double k = 0.0;
	int    i;

	for (i = 0; i < p->nlam; i++) {
		const double w = band_weight(p, i, 400.0, 700.0);
		if (w > 0.0) k += p->spec[is].w[i] * PHOTON_K(p->lam[i]) * w;
	}
	return (k > EPS) ? (ppf / k) : 0.0;
}

/* スペクトル既知の光源で 光束 [lm] から放射束 [W] へ */
static double flux_from_lm(const ppfd_t *p, int is, double lm)
{
	double k = 0.0;
	int    i;

	for (i = 0; i < p->nlam; i++) {
		k += p->spec[is].w[i] * p->vlambda[i];
	}
	k *= K_MAX;
	return (k > EPS) ? (lm / k) : 0.0;
}

/* led / array 共通のオプション引数を読む。戻り値 0 = 成功 */
static int emitter_options(ppfd_t *p, emitter_t *e, char **tok, int ntok, int k)
{
	int bycat = 0;          /* ppf / lumens で与えた (範囲内の放射束がそのまま出る) */
	int nshape = 0;         /* 配光を決めるオプションの数 */

	while (k < ntok) {
		if (streq_ci(tok[k], "beam") || streq_ci(tok[k], "iso") || streq_ci(tok[k], "ies") || streq_ci(tok[k], "ldt")) {
			if (nshape++ == 1) {
				input_warn(p, "a lamp has more than one of beam / iso / ies / ldt; ies / ldt wins, otherwise the last one");
			}
		}
		if ((streq_ci(tok[k], "ppf") || streq_ci(tok[k], "lumens")) && bycat) {
			input_warn(p, "a lamp has more than one of ppf / lumens; only the last one is used");
		}
		if (streq_ci(tok[k], "beam") && (k + 1 < ntok)) {
			e->mexp = numf(p, tok[k + 1]);
			if (e->mexp < 0.0) return 1;        /* 負は等方の印に使っている (等方は iso) */
			k += 2;
		}
		else if (streq_ci(tok[k], "iso")) {
			e->mexp = -1.0;
			k += 1;
		}
		else if (streq_ci(tok[k], "dir") && (k + 3 < ntok)) {
			const vec3_t dv = v_make(numf(p, tok[k + 1]), numf(p, tok[k + 2]), numf(p, tok[k + 3]));
			if (v_norm(dv) <= 0.0) return 1;
			e->dir = v_unit(dv);
			k += 4;
		}
		else if (streq_ci(tok[k], "size") && (k + 2 < ntok)) {
			e->wsize = numf(p, tok[k + 1]);
			e->hsize = numf(p, tok[k + 2]);
			if ((e->wsize < 0.0) || (e->hsize < 0.0)) return 1;
			k += 3;
			if ((k + 1 < ntok) && (tok[k][0] >= '0') && (tok[k][0] <= '9')) {
				e->nu = numi(p, tok[k]);
				e->nv = numi(p, tok[k + 1]);
				if ((e->nu < 1) || (e->nv < 1)) return 1;
				k += 2;
			}
		}
		else if (streq_ci(tok[k], "input") && (k + 1 < ntok)) {
			e->watt = numf(p, tok[k + 1]);
			if (e->watt < 0.0) return 1;
			k += 2;
		}
		else if ((streq_ci(tok[k], "ies") || streq_ci(tok[k], "ldt")) && (k + 1 < ntok)) {
			e->idist = photdist_load(p, tok[k + 1], streq_ci(tok[k], "ldt"));
			if (e->idist < 0) {
				fprintf(stderr, "*** cannot read photometric file : %s\n", tok[k + 1]);
				return 1;
			}
			k += 2;
		}
		else if (streq_ci(tok[k], "rot") && (k + 1 < ntok)) {
			e->crot = numf(p, tok[k + 1]);
			k += 2;
		}
		else if (streq_ci(tok[k], "ppf") && (k + 1 < ntok)) {
			/* 放射束をカタログの PPF [µmol/s] で与える (W 欄は無視される) */
			const double q = numf(p, tok[k + 1]);
			e->flux = flux_from_ppf(p, e->ispec, q);
			if ((q > 0.0) && ((e->flux <= 0.0) || (p->spec[e->ispec].fin < 1e-9))) {
				/* 遠赤だけの光源など。以前は放射束 0 (消灯) として計算していた */
				input_bad(p, "ppf given for a spectrum that emits no light in 400-700 nm", p->spec[e->ispec].name);
			}
			bycat = 1;
			k += 2;
		}
		else if (streq_ci(tok[k], "lumens") && (k + 1 < ntok)) {
			const double q = numf(p, tok[k + 1]);
			e->flux = flux_from_lm(p, e->ispec, q);
			if ((q > 0.0) && ((e->flux <= 0.0) || (p->spec[e->ispec].fin < 1e-9))) {
				/* 遠赤だけの光源など。以前は放射束 0 (消灯) として計算していた */
				input_bad(p, "lumens given for a spectrum that emits no visible light", p->spec[e->ispec].name);
			}
			bycat = 1;
			k += 2;
		}
		else {
			return 1;   /* 未知のオプション */
		}
	}
	/*
	W 欄の放射束はスペクトル全体の値なので、計算する波長範囲に入る分だけを
	持たせる。ppf / lumens からの換算は範囲内の重みで解くので、もともと範囲内の
	放射束になっている (PAR・V(λ) が範囲に入っていれば厳密)。
	*/
	if (!bycat) e->flux *= p->spec[e->ispec].fin;
	make_frame(e);
	if (e->nu < 1) e->nu = 1;
	if (e->nv < 1) e->nv = 1;
	return 0;
}

/*
群落スラブの上面 (side = 1) / 下面 (side = 0) が、同一平面で向かい合う面に
乗っている面積 [m²]。向かい合う面は、下面なら床・棚板の上面・水平な板、
上面なら天井・棚板の下面・水平な板 (板は両面)。重なる面どうしがあれば
二重に数える (そうした入力は呼び出し側で弾く)。
*/
static double face_cover(const ppfd_t *p, const cslab_t *c, int side)
{
	const double tol = 1e-9 * p->Lz;
	const double zf = side ? c->ztop : c->zbot;
	double a = 0.0;
	int    i;

	if ((side == 0) ? (zf <= tol) : (zf >= p->Lz - tol)) {
		a += (c->x1 - c->x0) * (c->y1 - c->y0);
	}
	for (i = 0; i < p->nocc; i++) {
		const occluder_t *o = &p->occ[i];
		const double zo = side ? o->z0 : o->z1;
		const double wx = ((o->x1 < c->x1) ? o->x1 : c->x1) - ((o->x0 > c->x0) ? o->x0 : c->x0);
		const double wy = ((o->y1 < c->y1) ? o->y1 : c->y1) - ((o->y0 > c->y0) ? o->y0 : c->y0);
		if ((fabs(zo - zf) > tol) || (wx <= 0.0) || (wy <= 0.0)) continue;
		a += wx * wy;
	}
	for (i = 0; i < p->npanel; i++) {
		const panel_t *pn = &p->panel[i];
		vec3_t q[4];
		if ((fabs(fabs(pn->n.z) - 1.0) > 1e-9) || (fabs(pn->org.z - zf) > tol)) continue;
		q[0] = pn->org;
		q[1] = v_add(pn->org, pn->eu);
		q[2] = v_add(q[1], pn->ev);
		q[3] = v_add(pn->org, pn->ev);
		a += poly_rect_area(q, 4, c->x0, c->x1, c->y0, c->y1);
	}
	return a;
}

/*
光源 e の放射束のうち、半空間 d . ns < 0 (面 ns の裏側) へ向かう割合。
配光 (等方 / cos^m / 実測配光) を中点則で積分する (180 x 360)。半空間へ
まったく出さない配光 (面に向けて 0) は厳密に 0 になる : cos^m は cs <= 0、
実測配光は表の範囲外が 0。
*/
static double emit_frac_back(const ppfd_t *p, const emitter_t *e, vec3_t ns)
{
	const int nt = 180, np = 360;
	const vec3_t w = v_scale(ns, -1.0);
	const vec3_t a0 = (fabs(w.x) < 0.9) ? v_make(1, 0, 0) : v_make(0, 1, 0);
	const vec3_t t1 = v_unit(v_cross(w, a0));
	const vec3_t t2 = v_cross(w, t1);
	double f = 0.0;
	int    it, ip;

	for (it = 0; it < nt; it++) {
		const double th = (it + 0.5) * (0.5 * PI / nt);
		const double st = sin(th), ct = cos(th);
		const double dom = st * (0.5 * PI / nt) * (2.0 * PI / np);
		for (ip = 0; ip < np; ip++) {
			const double ph = (ip + 0.5) * (2.0 * PI / np);
			const vec3_t d = v_add(v_scale(w, ct), v_add(v_scale(t1, st * cos(ph)), v_scale(t2, st * sin(ph))));
			f += emit_intensity(p, e, d) * dom;
		}
	}
	return f;
}

/*
光源 (面光源は分割した点) が面の上・遮蔽物の中にないか。面にちょうど乗った光源が
面の側へ出す光は、距離 0 で面に当たる : 求積では拾えず (天井に置いた等方光源で
収支 -50%)、厚さ 0 の棚板なら光線の端が板の面に乗るので素通りして上の段を
照らす。面の上に置くなら面へ向けて光を出さない配光 (下向きの beam / dir) にする。
厚さ 0 の板・斜めの板は片面にだけ出していればよい (板の反対側に付いた器具)。
*/
static int check_emitter_surfaces(const ppfd_t *p)
{
	const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const double ctol = 1e-5 * (p->Lx + p->Ly + p->Lz);   /* 角の座標は計算に使わない。6 桁で書いた位置を許す */
	const double L[3] = {p->Lx, p->Ly, p->Lz};
	static const char *wname[6] = {"xmin", "xmax", "ymin", "ymax", "floor", "ceiling"};
	int ie, iu, iv, a, io;

	for (ie = 0; ie < p->nemit; ie++) {
		const emitter_t *e = &p->emit[ie];
		/* 面光源の角 : 分割した点だけを見ると、はみ出した器具が分割の細かさしだいで通る */
		for (iu = 0; (iu < 4) && (e->nu * e->nv > 1); iu++) {
			const vec3_t q = v_add(e->pos, v_add(v_scale(e->ax, ((iu % 2) ? 0.5 : -0.5) * e->wsize),
			                                     v_scale(e->ay, ((iu / 2) ? 0.5 : -0.5) * e->hsize)));
			if ((q.x < -ctol) || (q.y < -ctol) || (q.z < -ctol)
			 || (q.x > p->Lx + ctol) || (q.y > p->Ly + ctol) || (q.z > p->Lz + ctol)) {
				fprintf(stderr, "*** light source %d : its corner (%g, %g, %g) is outside the chamber "
					"(size <w> <h> : w runs along (%.3g, %.3g, %.3g))\n", ie + 1, q.x, q.y, q.z, e->ax.x + 0.0, e->ax.y + 0.0, e->ax.z + 0.0);
				return 1;
			}
		}
		for (iv = 0; iv < e->nv; iv++) {
			for (iu = 0; iu < e->nu; iu++) {
				vec3_t sp = e->pos;
				double c[3];
				if (e->nu * e->nv > 1) {
					const double du = ((iu + 0.5) / e->nu - 0.5) * e->wsize;
					const double dv = ((iv + 0.5) / e->nv - 0.5) * e->hsize;
					sp = v_add(sp, v_add(v_scale(e->ax, du), v_scale(e->ay, dv)));
				}
				c[0] = sp.x; c[1] = sp.y; c[2] = sp.z;
				for (a = 0; a < 3; a++) {
					if ((c[a] < -tol) || (c[a] > L[a] + tol)) {
						fprintf(stderr, "*** light source %d at (%g, %g, %g) is outside the chamber\n",
							ie + 1, sp.x, sp.y, sp.z);
						return 1;
					}
				}
				for (a = 0; a < 6; a++) {
					const int ax = a / 2;
					vec3_t ns = v_make(0, 0, 0);
					double fr;
					if (fabs(c[ax] - ((a % 2) ? L[ax] : 0.0)) > tol) continue;
					if (ax == 0) ns.x = (a % 2) ? -1.0 : 1.0;
					if (ax == 1) ns.y = (a % 2) ? -1.0 : 1.0;
					if (ax == 2) ns.z = (a % 2) ? -1.0 : 1.0;
					fr = emit_frac_back(p, e, ns);
					if (fr > 1e-6) {
						fprintf(stderr, "*** light source %d at (%g, %g, %g) lies on the %s and sends %.1f %% "
							"of its flux into it\n", ie + 1, sp.x, sp.y, sp.z, wname[a], 100.0 * fr);
						fprintf(stderr, "    (move it into the room, or aim its distribution away : beam / dir)\n");
						return 1;
					}
				}
				for (io = 0; io < p->nocc; io++) {
					const occluder_t *o = &p->occ[io];
					const double lo[3] = {o->x0, o->y0, o->z0}, hi[3] = {o->x1, o->y1, o->z1};
					int inside = 1, onface = -1, k, thin = -1;
					for (k = 0; k < 3; k++) {
						if (hi[k] - lo[k] <= 1e-12) thin = k;
						if ((c[k] < lo[k] - tol) || (c[k] > hi[k] + tol)) inside = 0;
					}
					if (!inside) continue;
					for (k = 0; k < 3; k++) {
						if ((fabs(c[k] - lo[k]) <= tol) || (fabs(c[k] - hi[k]) <= tol)) onface = k;
					}
					if (onface < 0) {
						fprintf(stderr, "*** light source %d at (%g, %g, %g) is inside occluder \"%s\"\n",
							ie + 1, sp.x, sp.y, sp.z, o->name);
						return 1;
					}
					for (k = 0; k < 3; k++) {
						/* 面に乗る軸ごとに、外向きの法線の裏 (箱の中) へ出す光 */
						int s;
						if ((thin >= 0) && (k != thin)) continue;     /* 厚さ 0 の板の縁の面は無い */
						for (s = 0; s < 2; s++) {
							vec3_t ns = v_make(0, 0, 0);
							double fr, fr2 = 1.0;
							if (fabs(c[k] - ((s == 0) ? lo[k] : hi[k])) > tol) continue;
							if (k == 0) ns.x = (s == 0) ? -1.0 : 1.0;
							if (k == 1) ns.y = (s == 0) ? -1.0 : 1.0;
							if (k == 2) ns.z = (s == 0) ? -1.0 : 1.0;
							fr = emit_frac_back(p, e, ns);
							/* 厚さ 0 の板は表裏のどちらか片側へだけ出していればよい */
							if (k == thin) fr2 = emit_frac_back(p, e, v_scale(ns, -1.0));
							if ((fr > 1e-6) && (fr2 > 1e-6)) {
								fprintf(stderr, "*** light source %d at (%g, %g, %g) lies on occluder \"%s\" and "
									"sends %.1f %% of its flux into it\n", ie + 1, sp.x, sp.y, sp.z, o->name,
									100.0 * ((k == thin) ? ((fr < fr2) ? fr : fr2) : fr));
								fprintf(stderr, "    (move it off the surface, or aim its distribution away : beam / dir)\n");
								return 1;
							}
							if (k == thin) break;   /* 板の両面は同じ平面 */
						}
					}
				}
				for (io = 0; io < p->npanel; io++) {
					const panel_t *pn = &p->panel[io];
					const vec3_t N = v_cross(pn->eu, pn->ev);
					const double nn = v_dot(N, N);
					const vec3_t r = v_sub(sp, pn->org);
					double u, v, fr, fr2;
					if (fabs(v_dot(r, pn->n)) > tol) continue;
					u = v_dot(v_cross(r, pn->ev), N) / nn;
					v = v_dot(v_cross(pn->eu, r), N) / nn;
					if ((u < -1e-9) || (u > 1.0 + 1e-9) || (v < -1e-9) || (v > 1.0 + 1e-9)) continue;
					fr = emit_frac_back(p, e, pn->n);
					fr2 = emit_frac_back(p, e, v_scale(pn->n, -1.0));
					if ((fr > 1e-6) && (fr2 > 1e-6)) {
						fprintf(stderr, "*** light source %d at (%g, %g, %g) lies on panel \"%s\" and sends "
							"light through both sides\n", ie + 1, sp.x, sp.y, sp.z, pn->name);
						fprintf(stderr, "    (move it off the panel, or aim its distribution to one side : beam / dir)\n");
						return 1;
					}
				}
			}
		}
	}
	return 0;
}

/*
平行四辺形 (斜めの板) を箱 lo..hi で切り取った多角形の面積。3 次元の
Sutherland-Hodgman で 6 枚の半空間に順に切る (凸多角形なので頂点は 1 枚
ごとに高々 1 個増え、4 + 6 = 10 個で足りる)。
*/
static double panel_box_area(const panel_t *pn, const double *lo, const double *hi)
{
	vec3_t a[16], b[16];
	int    na = 4, nb, k, e;
	double area;
	vec3_t s = v_make(0, 0, 0);

	a[0] = pn->org;
	a[1] = v_add(pn->org, pn->eu);
	a[2] = v_add(a[1], pn->ev);
	a[3] = v_add(pn->org, pn->ev);
	for (e = 0; e < 6; e++) {
		const int ax = e / 2;
		const double lim = (e % 2) ? hi[ax] : lo[ax];
		nb = 0;
		for (k = 0; k < na; k++) {
			const vec3_t p0 = a[k], p1 = a[(k + 1) % na];
			const double c0 = (ax == 0) ? p0.x : ((ax == 1) ? p0.y : p0.z);
			const double c1 = (ax == 0) ? p1.x : ((ax == 1) ? p1.y : p1.z);
			const double d0 = (e % 2) ? (lim - c0) : (c0 - lim);
			const double d1 = (e % 2) ? (lim - c1) : (c1 - lim);
			if (d0 >= 0.0) b[nb++] = p0;
			if ((d0 >= 0.0) != (d1 >= 0.0)) b[nb++] = v_add(p0, v_scale(v_sub(p1, p0), d0 / (d0 - d1)));
		}
		na = nb;
		for (k = 0; k < na; k++) a[k] = b[k];
		if (na < 3) return 0.0;
	}
	for (k = 1; k + 1 < na; k++) {
		s = v_add(s, v_cross(v_sub(a[k], a[0]), v_sub(a[k + 1], a[0])));
	}
	area = 0.5 * v_norm(s);
	return area;
}

/*
知らないキー・読めない行の警告。前方互換のため計算は止めない (読み飛ばす) が、
綴りの誤り (leafscater, photoperoid, actionspektrum) を黙って読み飛ばすと、
意図した設定 (散乱、日長、作用曲線) が既定値のまま計算されて気づけない
(photoperiod の綴りの誤りで DLI が 33% ずれる)。標準エラーとログに出す。
*/
static void input_warn(ppfd_t *p, const char *msg)
{
	fprintf(stderr, "*** warning : %s\n", msg);
	if (p->ninwarn < 16) {
		size_t n = strlen(msg);
		if (n > sizeof(p->inwarn[0]) - 1) n = sizeof(p->inwarn[0]) - 1;
		memcpy(p->inwarn[p->ninwarn], msg, n);
		p->inwarn[p->ninwarn][n] = '\0';
	}
	p->ninwarn++;
}

/* 2 つの短い文字列の編集距離 (Levenshtein、大文字小文字を区別しない、64 文字まで) */
static int edit_distance(const char *a, const char *b)
{
	int d[65][65];
	int la = (int)strlen(a), lb = (int)strlen(b), i, j;
	if (la > 64) la = 64;
	if (lb > 64) lb = 64;
	for (i = 0; i <= la; i++) d[i][0] = i;
	for (j = 0; j <= lb; j++) d[0][j] = j;
	for (i = 1; i <= la; i++) {
		for (j = 1; j <= lb; j++) {
			const int c = (tolower((unsigned char)a[i - 1]) == tolower((unsigned char)b[j - 1])) ? 0 : 1;
			int m = d[i - 1][j] + 1;
			if (d[i][j - 1] + 1 < m) m = d[i][j - 1] + 1;
			if (d[i - 1][j - 1] + c < m) m = d[i - 1][j - 1] + c;
			d[i][j] = m;
		}
	}
	return d[la][lb];
}

/* 行末の # 以降はコメント。戻り値 = 残りのトークン数 */
static int strip_comment(char **token, int ntok)
{
	int i;
	for (i = 0; i < ntok; i++) {
		if (token[i][0] == '#') return i;
	}
	return ntok;
}

/*
値の個数の検査。省略できる組 (範囲の 4 個、div の 3 個) が途中で切れていると
以前は組ごと黙って無視して既定値で計算していた。余分な値も、綴りの誤りや
値のずれなので弾く。戻り値 0 = 正しい。
*/
static int check_count(ppfd_t *p, const char *key, int ntok)
{
	static const struct { const char *key; int n1, n2; } tbl[] = {     /* "key =" の後の個数 */
		{"wavelength", 3, 3}, {"actionspectrum", 2, 2}, {"chamber", 3, 3}, {"patchdiv", 2, 2},
		{"photoperiod", 1, 1}, {"solver", 1, 2}, {"quadrature", 1, 1}, {"targetsub", 1, 1}, {"patchsub", 1, 1}, {"specbounce", 1, 1},
		{"montecarlo", 1, 2}, {"leafscatter", 1, 1}, {"leaflayers", 1, 1}, {"leafdiv", 2, 2}, {"band", 3, 3},
		{"wall", 2, 5}, {"occluder", 8, 11}, {"panel", 11, 14}, {"canopy", 5, 9},
		{"target", 4, 8}, {"sensor", 12, 12}
	};
	const int n = ntok - 2;
	char what[80];
	int  i;

	for (i = 0; i < (int)(sizeof(tbl) / sizeof(tbl[0])); i++) {
		if (strcmp(key, tbl[i].key)) continue;
		if ((n == tbl[i].n1) || (n == tbl[i].n2)) return 0;
		if (tbl[i].n1 == tbl[i].n2) sprintf(what, "%d values given, %d expected", n, tbl[i].n1);
		else sprintf(what, "%d values given, %d or %d expected", n, tbl[i].n1, tbl[i].n2);
		input_bad(p, what, key);
		return 1;
	}
	return 0;
}

static void warn_unknown_key(ppfd_t *p, const char *key, int line)
{
	static const char *known[] = {
		"title", "wavelength", "chamber", "patchdiv", "photoperiod", "solver", "quadrature", "targetsub", "patchsub",
		"specbounce", "actionspectrum", "montecarlo", "material", "spectrum", "led", "array",
		"wall", "occluder", "panel", "cylinder", "canopy", "leafscatter", "leaflayers", "leafdiv",
		"target", "sensor", "band"
	};
	const int nk = (int)(sizeof(known) / sizeof(known[0]));
	char msg[200];
	int  k, best = -1, bd = 1000;
	for (k = 0; k < nk; k++) {
		const int dd = edit_distance(key, known[k]);
		if (dd < bd) { bd = dd; best = k; }
	}
	if ((best >= 0) && (bd <= 3)) {
		sprintf(msg, "line %d : unknown key \"%.40s\" ignored (did you mean \"%s\"?)", line, key, known[best]);
	}
	else {
		sprintf(msg, "line %d : unknown key \"%.40s\" ignored", line, key);
	}
	input_warn(p, msg);
}

/* 遮蔽物 io (nocc 以上は板) の外接箱。軸に平行な箱・長方形でなければ 0 */
static int cut_box(const ppfd_t *p, int io, double *lo, double *hi)
{
	if (io < p->nocc) {
		const occluder_t *o = &p->occ[io];
		lo[0] = o->x0; lo[1] = o->y0; lo[2] = o->z0;
		hi[0] = o->x1; hi[1] = o->y1; hi[2] = o->z1;
	}
	else {
		const panel_t *q = &p->panel[io - p->nocc];
		const double org[3] = {q->org.x, q->org.y, q->org.z};
		const double eu[3] = {q->eu.x, q->eu.y, q->eu.z}, ev[3] = {q->ev.x, q->ev.y, q->ev.z};
		const double tol = 1e-12 * (p->Lx + p->Ly + p->Lz);
		int ax, nu = 0, nv = 0;
		for (ax = 0; ax < 3; ax++) {
			nu += (fabs(eu[ax]) > tol);
			nv += (fabs(ev[ax]) > tol);
			lo[ax] = org[ax] + fmin(eu[ax], 0.0) + fmin(ev[ax], 0.0);
			hi[ax] = org[ax] + fmax(eu[ax], 0.0) + fmax(ev[ax], 0.0);
		}
		if ((nu != 1) || (nv != 1)) return 0;
	}
	return 1;
}

/* 箱 (厚さ 0 の向きがあってもよい) が群落の内側を通るか */
static int box_in_slab(const cslab_t *c, const double *lo, const double *hi, double tol)
{
	const double slo[3] = {c->x0, c->y0, c->zbot}, shi[3] = {c->x1, c->y1, c->ztop};
	int ax;

	for (ax = 0; ax < 3; ax++) {
		if (hi[ax] - lo[ax] <= 1e-12) {
			if (!((lo[ax] > slo[ax] + tol) && (lo[ax] < shi[ax] - tol))) return 0;
		}
		else if (fmin(hi[ax], shi[ax]) - fmax(lo[ax], slo[ax]) <= tol) return 0;
	}
	return 1;
}

#define TRAY_MIN   0.25    /* 縁で群落を割るトレイの幅の下限 (群落の厚さに対する比) */
#define MAXTRAYCUT 40      /* トレイの縁で割って増やす片の上限 */

/*
棚・トレイ (箱・水平な板) が群落のすぐ上か下にあって、その一部にかかるか。すき間が群落の厚さより
狭いものだけを見る (warn_leaf_shape と同じ)。厚さの 1/4 より細い棒は影がぼけるので割らない。
*/
static int tray_near(const cslab_t *c, const double *lo, const double *hi, double tol)
{
	const double h = c->ztop - c->zbot;

	if (fmin(hi[0] - lo[0], hi[1] - lo[1]) < TRAY_MIN * h) return 0;
	if ((fmin(hi[0], c->x1) - fmax(lo[0], c->x0) <= tol) || (fmin(hi[1], c->y1) - fmax(lo[1], c->y0) <= tol)) return 0;
	return ((lo[2] >= c->ztop - tol) && (lo[2] - c->ztop < h)) || ((hi[2] <= c->zbot + tol) && (c->zbot - hi[2] < h));
}

/* 群落 c を軸 ax の座標 v で割り、向こう側を *d へ。端なら割らずに 0 */
static int cut_slab(cslab_t *c, int ax, double v, double tol, cslab_t *d)
{
	const double lo = (ax == 0) ? c->x0 : ((ax == 1) ? c->y0 : c->zbot);
	const double hi = (ax == 0) ? c->x1 : ((ax == 1) ? c->y1 : c->ztop);

	if ((v <= lo + tol) || (v >= hi - tol)) return 0;
	*d = *c;
	if (ax == 0)      { c->x1 = v; d->x0 = v; }
	else if (ax == 1) { c->y1 = v; d->y0 = v; }
	else {
		c->ztop = v;
		d->zbot = v;
		c->lai = c->a * (c->ztop - c->zbot);
		d->lai = d->a * (d->ztop - d->zbot);
	}
	if (ax < 2) c->full = d->full = 0;
	return 1;
}

/* 割った片 (幅 w、割る前の幅 w0) を leafdiv = n で割る数 */
static int cut_div(const ppfd_t *p, double w, double w0, int n)
{
	int k;
	if ((p->ncut == 0) || (w >= w0 * (1.0 - 1e-9))) return n;
	k = (int)ceil(((n * w) / w0) - 0.25);           /* 端数の細い片を作りすぎない */
	return (k < 1) ? 1 : ((k > n) ? n : k);
}

/*
群落 c を割る面を選ぶ : c の内側を通る箱の面のうち、ほかの箱を横切る数が最も少ないもの。
同じなら、上下の面、箱の長い辺の端、短い辺の端の順 (薄い仕切りの範囲の外を割らない)。
割れる面が無ければ 0 (c は全部が箱の中)、箱が通っていなければ -1。
tray = 1 なら、箱の代わりに上下の近くの棚・トレイ (tray_near) の縁で割る (鉛直な面だけ)。
*/
static int pick_cut(const ppfd_t *p, const cslab_t *c, double tol, int tray, int *bax, double *bv)
{
	const int no = p->nocc + p->npanel;
	const double slo[3] = {c->x0, c->y0, c->zbot}, shi[3] = {c->x1, c->y1, c->ztop};
	double lo[3], hi[3], l2[3], h2[3];
	int io, k, ax, e, best = -1, any = 0;

	for (io = 0; io < no; io++) {
		if (!cut_box(p, io, lo, hi) || !(tray ? tray_near(c, lo, hi, tol) : box_in_slab(c, lo, hi, tol))) continue;
		any = 1;
		for (ax = 0; ax < (tray ? 2 : 3); ax++) {
			for (e = 0; e < 2; e++) {
				const double v = e ? hi[ax] : lo[ax];
				int cost = 0;
				if ((v <= slo[ax] + tol) || (v >= shi[ax] - tol)) continue;
				for (k = 0; k < no; k++) {
					if (!cut_box(p, k, l2, h2) || !(tray ? tray_near(c, l2, h2, tol) : box_in_slab(c, l2, h2, tol))) continue;
					if ((l2[ax] < v - tol) && (h2[ax] > v + tol)) cost += 3;
				}
				if (ax < 2) cost += (hi[ax] - lo[ax] >= hi[1 - ax] - lo[1 - ax]) ? 1 : 2;
				if ((best < 0) || (cost < best)) {
					best = cost;
					*bax = ax;
					*bv = v;
				}
			}
		}
	}
	return any ? (best >= 0) : -1;
}

/*
群落の中を通る棚・箱・仕切り (軸に平行なもの) の面で群落を割る。散乱場のカラムは中に
遮るものを持てないが、割れば棚に乗った段・仕切りに接したベッドとして解ける。葉面積密度は
変えず、箱の中に入る葉は除く (光が届かない)。片の数が計算時間を決めるので、ほかの箱を
切らない面から順に割る (全部の箱の高さで層に割ると、箱 3 個で 31 片になる。この順なら 14 片)。
*/
static void split_canopy(ppfd_t *p, int *cap)
{
	const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
	const int n0 = p->nslab;
	int j, m, ax = 0, cut = 0;
	double v = 0.0;

	for (j = 0; j < n0; j++) {
		cslab_t *c = &p->slab[j];
		c->gx0 = c->x0; c->gx1 = c->x1;                 /* 割る前の範囲 (leafdiv の細かさに使う) */
		c->gy0 = c->y0; c->gy1 = c->y1;
	}
	for (m = 0; m < p->nslab; m++) {
		int r;
		while ((r = pick_cut(p, &p->slab[m], tol, 0, &ax, &v)) > 0) {
			cslab_t c = p->slab[m], d;
			if (!cut_slab(&c, ax, v, tol, &d)) break;
			cut = 1;
			p->slab[m] = c;
			APPEND(p->slab, p->nslab, *cap, cslab_t);
			p->slab[p->nslab++] = d;
		}
		if (r == 0) {                                   /* 全部が箱の中 */
			cut = 1;
			p->slab[m--] = p->slab[--p->nslab];
		}
	}
	/*
	上下の近くの棚・トレイの縁でも割る。1 本のカラムは横に一様とみなすので、割らないと
	トレイの陰の葉が平均の明るさで光る (トレイの下で PPFD +12%、R:FR -26%)。片が増えすぎるなら
	割る前へ戻す (warn_leaf_shape が知らせる)。
	*/
	{
		const int n1 = p->nslab;
		cslab_t *keep = (cslab_t *)xmalloc((size_t)((n1 > 0) ? n1 : 1) * sizeof(cslab_t));
		memcpy(keep, p->slab, (size_t)n1 * sizeof(cslab_t));
		for (m = 0; (m < p->nslab) && (p->nslab <= MAXTRAYCUT + n1); m++) {
			if ((p->slab[m].lai <= 0.0) || (p->slab[m].k0 <= 0.0)) continue;
			while ((p->nslab <= MAXTRAYCUT + n1) && (pick_cut(p, &p->slab[m], tol, 1, &ax, &v) > 0)) {
				cslab_t c = p->slab[m], d;
				if (!cut_slab(&c, ax, v, tol, &d)) break;
				p->slab[m] = c;
				APPEND(p->slab, p->nslab, *cap, cslab_t);
				p->slab[p->nslab++] = d;
			}
		}
		if (p->nslab > MAXTRAYCUT + n1) {
			memcpy(p->slab, keep, (size_t)n1 * sizeof(cslab_t));
			p->nslab = n1;
			p->traymany = 1;
		}
		p->ntray = p->nslab - n1;
		if (p->ntray > 0) cut = 1;
		free(keep);
	}
	if (!cut) return;
	/* 上から順、同じ高さ範囲の片が並ぶように並べ直す */
	for (j = 1; j < p->nslab; j++) {
		const cslab_t t = p->slab[j];
		for (m = j - 1; m >= 0; m--) {
			const cslab_t *q = &p->slab[m];
			if ((q->ztop > t.ztop + EPS) || ((fabs(q->ztop - t.ztop) <= EPS) && (q->zbot >= t.zbot - EPS))) break;
			p->slab[m + 1] = p->slab[m];
		}
		p->slab[m + 1] = t;
	}
	p->ncut = n0;
	p->npiece = p->nslab;
}

/*
leafscatter = on で計算できる置き方か (できなければ理由を書いて 1)。quiet は、警告が
leafscatter を勧めてよいかを確かめるときに使う (leafscatter_allowed)。
*/
static int leafscatter_check(ppfd_t *p, int quiet)
{
	int j, k;

	/*
	散乱モデルではスラブごとに 1 本のカラム (水平範囲 = 床面積) を解く。
	段ごとに断面全体のスラブなら、隣り合う段と向かい合う面どうしで
	拡散光をやりとりする (canopy_setup の cxup / cxdn)。栽培ベッドの段
	(範囲を限ったスラブ、または同じ高さに並ぶ複数のスラブ) は :
	  - 上下の面と、通路に面した側面から散乱光が出る (canopy.c の
	    spread_faces)
	  - 隣の段との間に断面いっぱいの棚板があれば、上下の面はその段の中だけで
	    配る。無ければ (通路のあるラック、高さの違うベッド) cfree を立て、
	    上下の面も側面と同じ小矩形として、途中のベッドを通しながら配る
	  - 床・天井が鏡面でも cfree で配る (面の鏡像が別のベッドへ戻る経路)。
	    床・天井・トレイに乗るのは可 (上の resttop / restbot)
	*/
	const int zmir = (p->mat[p->wallmat[4]].rhos > 0.0) || (p->mat[p->wallmat[5]].rhos > 0.0);
	/*
	群落の中を通る斜めの板は弾く。散乱場はスラブごとに 1 本の鉛直カラムで、
	カラムの中に遮るものを持たないので、散乱光が板の向こうへ出る。軸に平行な
	箱・板は、その面で群落を割って (split_canopy) カラムの外へ出してある。
	光子追跡 (montecarlo) は群落を 3 次元で追うのでこの制限は無い。
	*/
	{
		const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
		int io;
		for (j = 0; j < p->nslab; j++) {
			const cslab_t *c = &p->slab[j];
			const double slo[3] = {c->x0, c->y0, c->zbot}, shi[3] = {c->x1, c->y1, c->ztop};
			for (io = 0; io < p->npanel; io++) {
				double ilo[3], ihi[3];
				int ax;
				if (cut_box(p, p->nocc + io, ihi, ilo)) continue;      /* 軸に平行な長方形は split_canopy が割る */
				for (ax = 0; ax < 3; ax++) {
					ilo[ax] = slo[ax] + tol;
					ihi[ax] = shi[ax] - tol;
				}
				if (panel_box_area(&p->panel[io], ilo, ihi) > tol * tol) {
					if (!quiet) fprintf(stderr, "*** leafscatter : panel \"%s\" passes through the canopy z = %g..%g\n",
						p->panel[io].name, c->zbot, c->ztop);
					if (!quiet) fprintf(stderr, "    (split the canopy at the panel, move the panel out, or use montecarlo)\n");
					return 1;
				}
			}
		}
	}
	/*
	面が何かに乗っているか。同一平面で向かい合う面 (床・棚板の上面など)
	が面を全部覆えば、面から出る散乱光はそのパッチがそのまま受け、面は
	ほかのどこからも見えない (canopy_setup / gather_target)。一部だけ
	覆うなら cfree を立て、覆われた分はそのパッチが受け、残りは小矩形
	(make_planes) で配る。
	*/
	for (j = 0; j < p->nslab; j++) {
		cslab_t *c = &p->slab[j];
		const double ac = (c->x1 - c->x0) * (c->y1 - c->y0);
		int side;
		for (side = 0; side < 2; side++) {
			const double cov = face_cover(p, c, side);
			if (cov > ac * (1.0 + 1e-9)) {
				if (!quiet) fprintf(stderr, "*** leafscatter : surfaces under/over the canopy face z = %g overlap\n",
					side ? c->ztop : c->zbot);
				return 1;
			}
			if (cov >= ac * (1.0 - 1e-9)) {
				if (side) c->resttop = 1;
				else      c->restbot = 1;
			}
			else if (cov > ac * 1e-9) {
				if (side) c->parttop = 1;
				else      c->partbot = 1;
				p->cfree = 1;
			}
		}
	}
	for (j = 0; j < p->nslab; j++) {
		int bedtier = !p->slab[j].full;
		for (k = 0; k < p->nslab; k++) {
			if ((k != j) && (p->slab[k].tier == p->slab[j].tier)) bedtier = 1;
		}
		for (k = 0; k < p->nslab; k++) {
			if ((p->slab[k].tier != p->slab[j].tier)
			 && (p->slab[k].zbot < p->slab[j].ztop - EPS) && (p->slab[j].zbot < p->slab[k].ztop - EPS)) {
				p->cfree = 1;                 /* 高さの違うベッドが並ぶ */
			}
		}
		if (!bedtier) continue;
		if (zmir) p->cfree = 1;               /* 面の鏡像が別のベッドへ戻る経路も小矩形なら運べる */
		/* 隣の段との間の棚板 */
		for (k = 0; k < p->nslab; k++) {
			double zlo, zhi;
			int    io, shelf = 0;
			if ((p->slab[k].tier != p->slab[j].tier + 1) && (p->slab[k].tier != p->slab[j].tier - 1)) continue;
			zlo = (p->slab[k].tier > p->slab[j].tier) ? p->slab[k].ztop : p->slab[j].ztop;
			zhi = (p->slab[k].tier > p->slab[j].tier) ? p->slab[j].zbot : p->slab[k].zbot;
			for (io = 0; io < p->nocc; io++) {
				const occluder_t *o = &p->occ[io];
				if ((o->x0 <= EPS) && (o->x1 >= p->Lx - EPS) && (o->y0 <= EPS) && (o->y1 >= p->Ly - EPS)
				 && (o->z0 >= zlo - EPS) && (o->z1 <= zhi + EPS)) {
					shelf = 1;
					break;
				}
			}
			if (!shelf) p->cfree = 1;
		}
	}
	return 0;
}

int leafscatter_allowed(ppfd_t *p)
{
	int *r = (int *)xmalloc(((size_t)p->nslab * 4 + 1) * sizeof(int));
	const int fr = p->cfree;
	int j, ok;

	for (j = 0; j < p->nslab; j++) {
		r[4 * j] = p->slab[j].resttop;
		r[(4 * j) + 1] = p->slab[j].restbot;
		r[(4 * j) + 2] = p->slab[j].parttop;
		r[(4 * j) + 3] = p->slab[j].partbot;
	}
	ok = !leafscatter_check(p, 1);
	for (j = 0; j < p->nslab; j++) {
		p->slab[j].resttop = r[4 * j];
		p->slab[j].restbot = r[(4 * j) + 1];
		p->slab[j].parttop = r[(4 * j) + 2];
		p->slab[j].partbot = r[(4 * j) + 3];
	}
	p->cfree = fr;
	free(r);
	return ok;
}

/* 1 度しか書けないキー (2 度書くと後の値だけが効く) */
#define NSINGLE 15
static const char *single_key[NSINGLE] = {
	"wavelength", "actionspectrum", "chamber", "patchdiv", "photoperiod", "solver", "quadrature",
	"targetsub", "patchsub", "specbounce", "montecarlo", "leafscatter", "leaflayers", "leafdiv", "title"
};

/*
群落を leafdiv の数に割り、減衰重み・段の番号・面に乗っているかを決める (できない置き方なら 1)。
むらが大きくて自動で割るとき (solve) は、割っていない群落からもう一度呼ぶ。
*/
int leaf_divide(ppfd_t *p, int quiet)
{
	int j;

	/*
	leafdiv : 散乱場を横に分けて解く。各スラブを同じ諸元の接するベッドに
	割るだけで、間の拡散は canopy_exchange が運ぶ。光子追跡は 3 次元で
	追うので割らない。
	*/
	for (j = 0; j < p->nslab; j++) p->slab[j].gn = 1;
	if (p->canopy.scatter && (p->mc_n <= 0) && ((p->canopy.ndivx * p->canopy.ndivy) > 1)) {
		const int n0 = p->nslab;
		cslab_t *q = (cslab_t *)xmalloc((size_t)n0 * p->canopy.ndivx * p->canopy.ndivy * sizeof(cslab_t));
		int ix, iy, n = 0;
		for (j = 0; j < n0; j++) {
			const cslab_t c = p->slab[j];
			/* 棚・箱で割った片は、割る前の群落を割るのと同じ細かさにする */
			const int nx = cut_div(p, c.x1 - c.x0, c.gx1 - c.gx0, p->canopy.ndivx);
			const int ny = cut_div(p, c.y1 - c.y0, c.gy1 - c.gy0, p->canopy.ndivy);
			for (iy = 0; iy < ny; iy++) {
				for (ix = 0; ix < nx; ix++) {
					cslab_t d = c;
					d.full = 0;
					d.gn = ((ix == 0) && (iy == 0)) ? (nx * ny) : 0;
					d.gx0 = c.x0; d.gx1 = c.x1;
					d.gy0 = c.y0; d.gy1 = c.y1;
					if (ix > 0)      d.x0 = c.x0 + (((c.x1 - c.x0) * ix) / nx);
					if (ix < nx - 1) d.x1 = c.x0 + (((c.x1 - c.x0) * (ix + 1)) / nx);
					if (iy > 0)      d.y0 = c.y0 + (((c.y1 - c.y0) * iy) / ny);
					if (iy < ny - 1) d.y1 = c.y0 + (((c.y1 - c.y0) * (iy + 1)) / ny);
					q[n++] = d;
				}
			}
		}
		free(p->slab);
		p->slab = q;
		p->nslab = n;
	}
	/*
	減衰重み。消散係数は基準スラブの k = G_r a_r √(1-ω) のままにして、
	段ごとの違いを経路長の側へ寄せる (w_r は厳密に 1.0 なので、スラブが
	1 枚だけの入力は従来と 1 ビットも変わらない)。基準は G a > 0 の
	最初のスラブ (葉の無い段を先頭に書いても 0 除算にならないように)。
	*/
	{
		int    iref = 0;
		double ref;
		for (j = 0; j < p->nslab; j++) {
			if ((p->slab[j].k0 * p->slab[j].a) > 0.0) { iref = j; break; }
		}
		ref = p->slab[iref].k0 * p->slab[iref].a;
		p->canopy.ztop = p->slab[iref].ztop;
		p->canopy.zbot = p->slab[iref].zbot;
		p->canopy.lai  = p->slab[iref].lai;
		p->canopy.k0   = p->slab[iref].k0;
		p->canopy.a    = p->slab[iref].a;
		for (j = 0; j < p->nslab; j++) {
			/* ref = 0 は全段が葉ゼロ (kext も 0 なので重みは効かない) */
			p->slab[j].w = (j == iref) ? 1.0 :
				((ref > 0.0) ? ((p->slab[j].k0 * p->slab[j].a) / ref) : 1.0);
		}
	}
	/*
	段 (tier) : 同じ高さ範囲に並ぶスラブ (栽培ベッド) を 1 段とする。
	スラブは ztop の降順なので、同じ高さ範囲のものは並んでいる。
	*/
	{
		int nt = 0;
		for (j = 0; j < p->nslab; j++) {
			if ((j > 0) && (fabs(p->slab[j].ztop - p->slab[j - 1].ztop) <= EPS)
			 && (fabs(p->slab[j].zbot - p->slab[j - 1].zbot) <= EPS)) {
				p->slab[j].tier = p->slab[j - 1].tier;
			}
			else {
				p->slab[j].tier = nt++;
			}
		}
	}
	if (p->canopy.scatter && (p->mc_n <= 0) && leafscatter_check(p, quiet)) return 1;
	return 0;
}

int input_data(FILE *fp, ppfd_t *p)
{
	int    nline = 0, ierr = 0, lineno = 0, ended = 0;
	int    wallset[6] = {0, 0, 0, 0, 0, 0};     /* 名前で指定した面 */
	int    seen[NSINGLE];
	char   strline[LINELEN], strsave[LINELEN];
	char  *token[MAXTOKEN];
	const char sep[] = " \t";
	int    cmat = 0, cspec = 0, cemit = 0, ctarget = 0, cband = 0, cocc = 0, cslab = 0, cpanel = 0;
	int    ccyl = 0, ntok2;
	int    i;
	double *ax_lam = NULL, *ax_v = NULL, *ax_v2 = NULL;
	int    nax = 0;

	/* 既定値 */
	memset(p, 0, sizeof(ppfd_t));
	memset(seen, 0, sizeof(seen));
	p->lam0 = 380.0;
	p->dlam = 5.0;
	p->nlam = 81;                   /* 380..780 nm */
	p->Lx = p->Ly = p->Lz = 1.0;
	p->ndivu = p->ndivv = 6;
	p->photoperiod = 16.0;
	p->maxiter = 20000;   /* 上限。ふつうは数十〜数百回で収束して抜ける (実際の回数はログ) */
	p->converg = 1e-6;
	p->canopy.k0 = 0.5;
	p->canopy.nlayer = 8;
	p->canopy.ndivx = 1;
	p->canopy.ndivy = 1;
	p->targetsub = 1;
	p->patchsub = 1;
	p->mc_seed = 1;
	p->specbounce = 2;

	/* ---- 1 回目 : 分光グリッドと作用曲線を確定する ---------------- */
	while (readline_norm(p, fp, strline, sizeof(strline), &lineno, &ended)) {
		int ntok;
		strcpy(strsave, strline);
		ntok = tokenize(strline, sep, token, MAXTOKEN);
		if ((nline == 0) && (ntok >= 1) && !strcmp(token[0], PROGRAM)) {
			nline++;
			continue;
		}
		nline++;
		p->inln = lineno;
		ntok = strip_comment(token, ntok);
		if ((ntok < 3) || strcmp(token[1], "=")) continue;

		if (!strcmp(token[0], "wavelength") && (ntok >= 5)) {
			const double l1 = numf(p, token[2]);
			const double l2 = numf(p, token[3]);
			const double dl = numf(p, token[4]);
			if ((dl <= 0.0) || (l2 <= l1)) {
				fprintf(stderr, "*** invalid wavelength data\n");
				ierr = 1;
			}
			else {
				p->lam0 = l1;
				p->dlam = dl;
				p->nlam = (int)floor(((l2 - l1) / dl) + 0.5) + 1;
				if (p->nlam < 2) p->nlam = 2;
			}
		}
		else if (!strcmp(token[0], "actionspectrum") && (ntok >= 4) && streq_ci(token[2], "file")) {
			nax = read_tablefile(p, token[3], &ax_lam, &ax_v, &ax_v2, 2);
			if (nax == 0) {
				fprintf(stderr, "*** cannot read actionspectrum file : %s\n", token[3]);
				ierr = 1;
			}
		}
		else if (!strcmp(token[0], "actionspectrum") && (ntok >= 4)) {
			input_bad(p, "expected actionspectrum = file <path>", token[2]);
		}
	}
	if (ierr || (p->ninbad > 0)) return 1;

	spectrum_grid(p);
	if (nax > 0) {
		p->action = (double *)xmalloc((size_t)p->nlam * sizeof(double));
		resample(p, ax_lam, ax_v, nax, p->action);
		{
			/* % で書いた表 (YPFD が 100 倍) と、PAR を覆わない表を知らせる */
			double vmax = 0.0, vmin = 0.0;
			char   msg[200];
			for (i = 0; i < nax; i++) {
				if (ax_v[i] > vmax) vmax = ax_v[i];
				if (ax_v[i] < vmin) vmin = ax_v[i];
			}
			if ((vmax > 1.5) || (vmin < 0.0)) {
				sprintf(msg, "actionspectrum : values run from %g to %g; YPFD expects relative values with a peak of 1",
					vmin, vmax);
				input_warn(p, msg);
			}
			if ((ax_lam[0] > 400.0) || (ax_lam[nax - 1] < 700.0)) {
				sprintf(msg, "actionspectrum : the table covers %g - %g nm; its end values are held over the rest of "
					"400 - 700 nm", ax_lam[0], ax_lam[nax - 1]);
				input_warn(p, msg);
			}
		}
		free(ax_lam); free(ax_v); free(ax_v2);
	}
	spectrum_builtin(p);

	/* 材料 0 = 完全吸収 (黒)。wall 未指定の面はこれになる */
	APPEND(p->mat, p->nmat, cmat, pmat_t);
	memset(&p->mat[0], 0, sizeof(pmat_t));
	strcpy(p->mat[0].name, "black");
	p->mat[0].rho = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	p->mat[0].tau = (double *)xcalloc((size_t)p->nlam, sizeof(double));
	p->nmat = 1;

	/* ---- 2 回目 : 本体 -------------------------------------------- */
	rewind(fp);
	nline = 0;
	lineno = 0;
	while (readline_norm(p, fp, strline, sizeof(strline), &lineno, &ended)) {
		int ntok;
		strcpy(strsave, strline);
		ntok = tokenize(strline, sep, token, MAXTOKEN);
		if ((nline == 0) && (ntok >= 1) && !strcmp(token[0], PROGRAM)) {
			nline++;
			continue;
		}
		nline++;
		p->inln = lineno;
		if (ntok >= MAXTOKEN) {
			input_bad(p, "too many values on one line", token[0]);
			continue;
		}
		if ((ntok > 0) && strcmp(token[0], "title")) ntok = strip_comment(token, ntok);
		if ((ntok < 3) || strcmp(token[1], "=")) {
			/* "key = value" の形でない行 (= や値が抜けた行) */
			char msg[200];
			if (ntok == 0) continue;
			sprintf(msg, "line %d : not of the form \"key = value\", ignored : %.120s", lineno, strsave);
			input_warn(p, msg);
			continue;
		}

		if (check_count(p, token[0], ntok)) continue;
		for (i = 0; i < NSINGLE; i++) {
			char msg[200];
			if (strcmp(token[0], single_key[i])) continue;
			if (seen[i] > 0) {
				sprintf(msg, "line %d : \"%s\" was already given on line %d; the last one is used",
					lineno, token[0], seen[i]);
				input_warn(p, msg);
			}
			seen[i] = lineno;
		}

		if (!strcmp(token[0], "title")) {
			const char *q = strstr(strsave, "=");
			strncpy(p->title, (q != NULL) ? (q + 1) : "", sizeof(p->title) - 1);
			p->title[sizeof(p->title) - 1] = '\0';
		}
		else if (!strcmp(token[0], "wavelength") || !strcmp(token[0], "actionspectrum")) {
			/* 1 回目で処理済み */
		}
		else if (!strcmp(token[0], "chamber")) {
			if (ntok < 5) { fprintf(stderr, "*** invalid chamber data\n"); ierr = 1; continue; }
			p->Lx = numf(p, token[2]);
			p->Ly = numf(p, token[3]);
			p->Lz = numf(p, token[4]);
			if ((p->Lx <= 0) || (p->Ly <= 0) || (p->Lz <= 0)) {
				fprintf(stderr, "*** invalid chamber data\n");
				ierr = 1;
			}
		}
		else if (!strcmp(token[0], "patchdiv")) {
			if (ntok < 4) { fprintf(stderr, "*** invalid patchdiv data\n"); ierr = 1; continue; }
			p->ndivu = numi(p, token[2]);
			p->ndivv = numi(p, token[3]);
			if ((p->ndivu < 1) || (p->ndivv < 1)) {
				fprintf(stderr, "*** invalid patchdiv data\n");
				ierr = 1;
			}
		}
		else if (!strcmp(token[0], "material")) {
			pmat_t m;
			memset(&m, 0, sizeof(m));
			copy_name(p, m.name, token[2]);
			if (find_mat(p, m.name) >= 1) {
				/* 先に書いた方だけが使われるので、2 つ目は黙って無視されていた */
				input_bad(p, "material defined twice", m.name);
				continue;
			}
			if (build_material(p, &m, token, ntok, 3)) {
				fprintf(stderr, "*** invalid material data : %s\n", strsave);
				ierr = 1;
				continue;
			}
			APPEND(p->mat, p->nmat, cmat, pmat_t);
			p->mat[p->nmat++] = m;
		}
		else if (!strcmp(token[0], "spectrum")) {
			spec_t s;
			int    rc;
			memset(&s, 0, sizeof(s));
			copy_name(p, s.name, token[2]);
			if (find_spec(p, s.name) >= 0) {
				/* 先に書いた方だけが使われるので、2 つ目は黙って無視されていた */
				input_bad(p, "spectrum defined twice", s.name);
				continue;
			}
			rc = build_spectrum(p, &s, token, ntok, 3);
			if (rc == 2) {
				fprintf(stderr, "*** spectrum \"%s\" : wavelength outside the [%g, %g] nm grid\n",
					s.name, p->lam0, p->lam0 + ((p->nlam - 1) * p->dlam));
				ierr = 1;
				continue;
			}
			else if (rc) {
				fprintf(stderr, "*** invalid spectrum data : %s\n", strsave);
				ierr = 1;
				continue;
			}
			spec_trim(&s, p->nlam);
			APPEND(p->spec, p->nspec, cspec, spec_t);
			p->spec[p->nspec++] = s;
		}
		else if (!strcmp(token[0], "wall")) {
			/* wall = <面> <材料名> [div <nu> <nv>] */
			int im, f, du = 0, dv = 0;
			if (ntok < 4) { fprintf(stderr, "*** invalid wall data\n"); ierr = 1; continue; }
			if ((ntok >= 7) && !streq_ci(token[4], "div")) {
				input_bad(p, "expected div", token[4]);
				continue;
			}
			if (ntok >= 7) {
				du = numi(p, token[5]);
				dv = numi(p, token[6]);
				if ((du < 1) || (dv < 1)) {
					fprintf(stderr, "*** invalid wall div : %s %s\n", token[5], token[6]);
					ierr = 1;
					continue;
				}
			}
			im = find_mat(p, token[3]);
			if (im < 0) {
				fprintf(stderr, "*** unknown material : %s\n", token[3]);
				ierr = 1;
				continue;
			}
			{
				/* 名前で指定した面を後の行が置き換えたら知らせる (all / side の後の個別指定はふつうの書き方) */
				const int f1 = faceid(token[2]);
				const int nf = streq_ci(token[2], "all") ? 6 : (streq_ci(token[2], "side") ? 4 : 0);
				int nover = 0;
				for (f = 0; f < 6; f++) {
					if ((f < nf) || (f == f1)) nover += wallset[f];
				}
				if (nover > 0) {
					char msg[160];
					sprintf(msg, "line %d : wall = %.20s replaces a wall given by name on an earlier line", lineno, token[2]);
					input_warn(p, msg);
				}
				for (f = 0; f < 6; f++) {
					if (f < nf) wallset[f] = 0;
					else if (f == f1) wallset[f] = 1;
				}
			}
			if (streq_ci(token[2], "all")) {
				for (f = 0; f < 6; f++) {
					p->wallmat[f] = im;
					p->wdivu[f] = du;
					p->wdivv[f] = dv;
				}
			}
			else if (streq_ci(token[2], "side")) {
				for (f = 0; f < 4; f++) {
					p->wallmat[f] = im;
					p->wdivu[f] = du;
					p->wdivv[f] = dv;
				}
			}
			else {
				f = faceid(token[2]);
				if (f < 0) {
					fprintf(stderr, "*** unknown face : %s\n", token[2]);
					ierr = 1;
					continue;
				}
				p->wallmat[f] = im;
				p->wdivu[f] = du;
				p->wdivv[f] = dv;
			}
		}
		else if (!strcmp(token[0], "led")) {
			emitter_t e;
			/* led = x y z W spectrum [options] */
			if (ntok < 7) { fprintf(stderr, "*** invalid led data\n"); ierr = 1; continue; }
			memset(&e, 0, sizeof(e));
			e.pos = v_make(numf(p, token[2]), numf(p, token[3]), numf(p, token[4]));
			e.flux = numf(p, token[5]);
			e.ispec = find_spec(p, token[6]);
			if (e.ispec < 0) {
				fprintf(stderr, "*** unknown spectrum : %s\n", token[6]);
				ierr = 1;
				continue;
			}
			e.dir = v_make(0, 0, -1);
			e.mexp = 1.0;
			e.idist = -1;
			e.nu = e.nv = 4;
			if (emitter_options(p, &e, token, ntok, 7)) {
				fprintf(stderr, "*** invalid led option : %s\n", strsave);
				ierr = 1;
				continue;
			}
			APPEND(p->emit, p->nemit, cemit, emitter_t);
			p->emit[p->nemit++] = e;
		}
		else if (!strcmp(token[0], "array")) {
			/* array = x0 y0 z nx ny px py W_each spectrum [options] */
			emitter_t e0;
			int    ax, ay, nxa, nya;
			double x0, y0, z0, px, py;
			if (ntok < 11) { fprintf(stderr, "*** invalid array data\n"); ierr = 1; continue; }
			x0 = numf(p, token[2]);
			y0 = numf(p, token[3]);
			z0 = numf(p, token[4]);
			nxa = numi(p, token[5]);
			nya = numi(p, token[6]);
			px = numf(p, token[7]);
			py = numf(p, token[8]);
			memset(&e0, 0, sizeof(e0));
			e0.flux = numf(p, token[9]);
			e0.ispec = find_spec(p, token[10]);
			if (e0.ispec < 0) {
				fprintf(stderr, "*** unknown spectrum : %s\n", token[10]);
				ierr = 1;
				continue;
			}
			if ((nxa < 1) || (nya < 1)) { fprintf(stderr, "*** invalid array data\n"); ierr = 1; continue; }
			e0.dir = v_make(0, 0, -1);
			e0.mexp = 1.0;
			e0.idist = -1;
			e0.nu = e0.nv = 4;
			if (emitter_options(p, &e0, token, ntok, 11)) {
				fprintf(stderr, "*** invalid array option : %s\n", strsave);
				ierr = 1;
				continue;
			}
			for (ay = 0; ay < nya; ay++) {
				for (ax = 0; ax < nxa; ax++) {
					emitter_t e = e0;
					e.pos = v_make(x0 + (ax * px), y0 + (ay * py), z0);
					APPEND(p->emit, p->nemit, cemit, emitter_t);
					p->emit[p->nemit++] = e;
				}
			}
		}
		else if (!strcmp(token[0], "target")) {
			target_t t;
			if (ntok < 6) { fprintf(stderr, "*** invalid target data\n"); ierr = 1; continue; }
			memset(&t, 0, sizeof(t));
			copy_name(p, t.name, token[2]);
			t.z = numf(p, token[3]);
			t.nx = numi(p, token[4]);
			t.ny = numi(p, token[5]);
			if ((t.nx < 1) || (t.ny < 1)) { fprintf(stderr, "*** invalid target data\n"); ierr = 1; continue; }
			if (ntok >= 10) {
				t.x0 = numf(p, token[6]);
				t.x1 = numf(p, token[7]);
				t.y0 = numf(p, token[8]);
				t.y1 = numf(p, token[9]);
				if ((t.x1 <= t.x0) || (t.y1 <= t.y0)) {
					/* x1 < x0 は「範囲の指定なし」の印なので、ここで弾かないと全面になる */
					fprintf(stderr, "*** target \"%s\" : extent x %g..%g, y %g..%g is empty or reversed\n",
						t.name, t.x0, t.x1, t.y0, t.y1);
					ierr = 1;
					continue;
				}
			}
			else {
				t.x0 = 0.0;
				t.x1 = -1.0;   /* setup_target でチャンバ全面に展開 */
				t.y0 = 0.0;
				t.y1 = -1.0;
			}
			APPEND(p->target, p->ntarget, ctarget, target_t);
			p->target[p->ntarget++] = t;
		}
		else if (!strcmp(token[0], "sensor")) {
			/*
			sensor = name x0 y0 z0  x1 y1 z1  x3 y3 z3  nu nv
			任意の向きの測定面。隅 p0 と隣り合う 2 隅 p1 (u 辺の端), p3 (v 辺の
			端) の平行四辺形で、受光するのは (p1-p0) x (p3-p0) の側。
			壁面栽培の垂直面・葉の側面・下向きのセンサ (床の照り返し) 用。
			*/
			target_t t;
			vec3_t   c;
			double   an;
			if (ntok < 14) { fprintf(stderr, "*** invalid sensor data\n"); ierr = 1; continue; }
			memset(&t, 0, sizeof(t));
			copy_name(p, t.name, token[2]);
			t.sensor = 1;
			t.org = v_make(numf(p, token[3]), numf(p, token[4]), numf(p, token[5]));
			t.eu  = v_sub(v_make(numf(p, token[6]), numf(p, token[7]), numf(p, token[8])), t.org);
			t.ev  = v_sub(v_make(numf(p, token[9]), numf(p, token[10]), numf(p, token[11])), t.org);
			t.nx = numi(p, token[12]);
			t.ny = numi(p, token[13]);
			if ((t.nx < 1) || (t.ny < 1)) { fprintf(stderr, "*** invalid sensor data\n"); ierr = 1; continue; }
			c = v_cross(t.eu, t.ev);
			an = v_norm(c);
			if (an <= (1e-12 * (v_dot(t.eu, t.eu) + v_dot(t.ev, t.ev)))) {
				fprintf(stderr, "*** invalid sensor data (degenerate parallelogram) : %s\n", t.name);
				ierr = 1;
				continue;
			}
			t.n = v_scale(c, 1.0 / an);
			t.z = t.org.z + (0.5 * (t.eu.z + t.ev.z));
			APPEND(p->target, p->ntarget, ctarget, target_t);
			p->target[p->ntarget++] = t;
		}
		else if (!strcmp(token[0], "occluder")) {
			/* occluder = name x0 x1 y0 y1 z0 z1 material [div nu nv] */
			occluder_t o;
			int im;
			if (ntok < 10) { fprintf(stderr, "*** invalid occluder data\n"); ierr = 1; continue; }
			memset(&o, 0, sizeof(o));
			copy_name(p, o.name, token[2]);
			o.x0 = numf(p, token[3]);  o.x1 = numf(p, token[4]);
			o.y0 = numf(p, token[5]);  o.y1 = numf(p, token[6]);
			o.z0 = numf(p, token[7]);  o.z1 = numf(p, token[8]);
			SORT2(o.x0, o.x1);
			SORT2(o.y0, o.y1);
			SORT2(o.z0, o.z1);
			im = find_mat(p, token[9]);
			if (im < 0) {
				fprintf(stderr, "*** unknown material : %s\n", token[9]);
				ierr = 1;
				continue;
			}
			o.imat = im;
			if ((ntok >= 13) && !streq_ci(token[10], "div")) {
				input_bad(p, "expected div", token[10]);
				continue;
			}
			if (ntok >= 13) {
				o.ndivu = numi(p, token[11]);
				o.ndivv = numi(p, token[12]);
			}
			if (((o.x1 - o.x0) <= 0.0) && ((o.y1 - o.y0) <= 0.0)) {
				fprintf(stderr, "*** invalid occluder data (degenerate in 2 axes)\n");
				ierr = 1;
				continue;
			}
			if (((o.x1 - o.x0) <= 0.0) && ((o.z1 - o.z0) <= 0.0)) {
				fprintf(stderr, "*** invalid occluder data (degenerate in 2 axes)\n");
				ierr = 1;
				continue;
			}
			if (((o.y1 - o.y0) <= 0.0) && ((o.z1 - o.z0) <= 0.0)) {
				fprintf(stderr, "*** invalid occluder data (degenerate in 2 axes)\n");
				ierr = 1;
				continue;
			}
			APPEND(p->occ, p->nocc, cocc, occluder_t);
			p->occ[p->nocc++] = o;
		}
		else if (!strcmp(token[0], "panel")) {
			/*
			panel = name x0 y0 z0  x1 y1 z1  x3 y3 z3  material [div nu nv]
			隅 p0 と、p0 に隣り合う 2 隅 p1 (u 辺の端), p3 (v 辺の端) で
			平行四辺形を与える (4 隅目 = p1 + p3 - p0)。表は (p1-p0) x (p3-p0)。
			*/
			panel_t pn;
			vec3_t  c;
			double  an;
			int     im;
			if (ntok < 13) { fprintf(stderr, "*** invalid panel data\n"); ierr = 1; continue; }
			memset(&pn, 0, sizeof(pn));
			copy_name(p, pn.name, token[2]);
			pn.org = v_make(numf(p, token[3]), numf(p, token[4]), numf(p, token[5]));
			pn.eu  = v_sub(v_make(numf(p, token[6]), numf(p, token[7]), numf(p, token[8])), pn.org);
			pn.ev  = v_sub(v_make(numf(p, token[9]), numf(p, token[10]), numf(p, token[11])), pn.org);
			im = find_mat(p, token[12]);
			if (im < 0) {
				fprintf(stderr, "*** unknown material : %s\n", token[12]);
				ierr = 1;
				continue;
			}
			pn.imat = im;
			if ((ntok >= 16) && !streq_ci(token[13], "div")) {
				input_bad(p, "expected div", token[13]);
				continue;
			}
			if (ntok >= 16) {
				pn.ndivu = numi(p, token[14]);
				pn.ndivv = numi(p, token[15]);
			}
			c = v_cross(pn.eu, pn.ev);
			an = v_norm(c);
			if (an <= (1e-12 * (v_dot(pn.eu, pn.eu) + v_dot(pn.ev, pn.ev)))) {
				fprintf(stderr, "*** invalid panel data (degenerate parallelogram) : %s\n", pn.name);
				ierr = 1;
				continue;
			}
			pn.n = v_scale(c, 1.0 / an);
			APPEND(p->panel, p->npanel, cpanel, panel_t);
			p->panel[p->npanel++] = pn;
		}
		else if (!strcmp(token[0], "cylinder")) {
			/*
			cylinder = name x0 y0 z0  x1 y1 z1  R nseg material [arc a0 a1] [div nu nv]
			軸 p0 -> p1、半径 R の円柱 (arc を書けば角度 a0..a1 [deg] の円弧 =
			反射フード・半割りの管) を、内接する nseg 枚の長方形の板に分ける。
			角度の基準は軸に直交する「上」(+z を軸に直交させた向き。軸が z に
			平行なら +x)、向きは軸 p0 -> p1 のまわりの右ねじ。両端は開いた管
			(中空) で、板は両面 (panel と同じ)。分割の既定は軸方向 patchdiv、
			弦方向 1。
			*/
			cyl_t  cy;
			vec3_t a0, a1, ax, e1, e2;
			double len, r, d0 = 0.0, d1 = 360.0;
			int    nseg, im, k, nu = 0, nv = 1, it;
			if (ntok < 12) { fprintf(stderr, "*** invalid cylinder data\n"); ierr = 1; continue; }
			memset(&cy, 0, sizeof(cy));
			copy_name(p, cy.name, token[2]);
			a0 = v_make(numf(p, token[3]), numf(p, token[4]), numf(p, token[5]));
			a1 = v_make(numf(p, token[6]), numf(p, token[7]), numf(p, token[8]));
			r = numf(p, token[9]);
			nseg = numi(p, token[10]);
			im = find_mat(p, token[11]);
			if (im < 0) {
				fprintf(stderr, "*** unknown material : %s\n", token[11]);
				ierr = 1;
				continue;
			}
			for (it = 12; it < ntok; it++) {
				if (streq_ci(token[it], "arc") && (it + 2 < ntok)) {
					d0 = numf(p, token[it + 1]);
					d1 = numf(p, token[it + 2]);
					it += 2;
				}
				else if (streq_ci(token[it], "div") && (it + 2 < ntok)) {
					nu = numi(p, token[it + 1]);
					nv = numi(p, token[it + 2]);
					it += 2;
				}
				else {
					input_bad(p, "unexpected cylinder option", token[it]);
				}
			}
			ax = v_sub(a1, a0);
			len = v_norm(ax);
			if ((len <= 0.0) || (r <= 0.0) || (nseg < 1) || (d1 <= d0) || ((d1 - d0) > 360.0 + 1e-9)) {
				fprintf(stderr, "*** invalid cylinder data : %s\n", cy.name);
				ierr = 1;
				continue;
			}
			ax = v_scale(ax, 1.0 / len);
			/* 角度の基準 e1 (軸に直交する「上」) と e2 = 軸 x e1 */
			e1 = (fabs(ax.z) < 0.999) ? v_make(0.0, 0.0, 1.0) : v_make(1.0, 0.0, 0.0);
			e1 = v_sub(e1, v_scale(ax, v_dot(e1, ax)));
			e1 = v_scale(e1, 1.0 / v_norm(e1));
			e2 = v_cross(ax, e1);
			cy.r = r;
			cy.a0 = d0;
			cy.a1 = d1;
			cy.nseg = nseg;
			cy.ipanel0 = p->npanel;
			for (k = 0; k < nseg; k++) {
				const double ta = (d0 + ((d1 - d0) * k / nseg)) * (PI / 180.0);
				const double tb = (d0 + ((d1 - d0) * (k + 1) / nseg)) * (PI / 180.0);
				const vec3_t va = v_add(v_scale(e1, r * cos(ta)), v_scale(e2, r * sin(ta)));
				const vec3_t vb = v_add(v_scale(e1, r * cos(tb)), v_scale(e2, r * sin(tb)));
				panel_t pn;
				vec3_t  c;
				memset(&pn, 0, sizeof(pn));
				snprintf(pn.name, NAMELEN, "%.100s.%d", cy.name, k);
				pn.org = v_add(a0, va);
				pn.eu  = v_sub(a1, a0);
				pn.ev  = v_sub(vb, va);
				pn.imat = im;
				pn.ndivu = nu;
				pn.ndivv = nv;
				c = v_cross(pn.eu, pn.ev);
				pn.n = v_scale(c, 1.0 / v_norm(c));
				APPEND(p->panel, p->npanel, cpanel, panel_t);
				p->panel[p->npanel++] = pn;
			}
			APPEND(p->cyl, p->ncyl, ccyl, cyl_t);
			p->cyl[p->ncyl++] = cy;
		}
		else if (!strcmp(token[0], "canopy")) {
			int    im;
			cslab_t sl;
			/*
			canopy = ztop zbot LAI G leafmaterial [x0 x1 y0 y1]
			(複数行で多段ラックの各段・栽培ベッドごとの群落)。水平範囲を
			省略すると断面全体 (従来のスラブ)。LAI は範囲の床面積あたり。
			*/
			if ((ntok < 7) || ((ntok > 7) && (ntok < 11))) {
				fprintf(stderr, "*** invalid canopy data\n");
				ierr = 1;
				continue;
			}
			memset(&sl, 0, sizeof(sl));
			sl.ztop = numf(p, token[2]);
			sl.zbot = numf(p, token[3]);
			sl.lai  = numf(p, token[4]);
			sl.k0   = numf(p, token[5]);
			sl.full = 1;
			if (ntok >= 11) {
				/* 範囲の検査はチャンバの寸法が決まってから (入力の読み終わり) */
				sl.x0 = numf(p, token[7]);
				sl.x1 = numf(p, token[8]);
				sl.y0 = numf(p, token[9]);
				sl.y1 = numf(p, token[10]);
				sl.full = 0;
			}
			im = find_mat(p, token[6]);
			if (im < 0) {
				fprintf(stderr, "*** unknown material : %s\n", token[6]);
				ierr = 1;
				continue;
			}
			if (sl.ztop <= sl.zbot) {
				fprintf(stderr, "*** invalid canopy data (ztop <= zbot)\n");
				ierr = 1;
				continue;
			}
			/* 葉材料が段ごとに違ってよいかは leafscatter で決まる (入力の読み終わりで判定) */
			sl.imat = im;
			sl.a = sl.lai / (sl.ztop - sl.zbot);
			APPEND(p->slab, p->nslab, cslab, cslab_t);
			p->slab[p->nslab++] = sl;
			if (p->nslab == 1) {
				/* 先頭スラブの諸元は canopy_t 側にも持つ (散乱モデルと出力が使う) */
				p->canopy.ztop = sl.ztop;
				p->canopy.zbot = sl.zbot;
				p->canopy.lai  = sl.lai;
				p->canopy.k0   = sl.k0;
				p->canopy.a    = sl.a;
				p->canopy.imat = im;
				p->canopy.on   = 1;
			}
		}
		else if (!strcmp(token[0], "band")) {
			band_t b;
			if (ntok < 5) { fprintf(stderr, "*** invalid band data\n"); ierr = 1; continue; }
			memset(&b, 0, sizeof(b));
			copy_name(p, b.name, token[2]);
			b.lam1 = numf(p, token[3]);
			b.lam2 = numf(p, token[4]);
			if (b.lam2 <= b.lam1) input_bad(p, "band with lambda2 <= lambda1", b.name);
			APPEND(p->band, p->nband, cband, band_t);
			p->band[p->nband++] = b;
		}
		else if (!strcmp(token[0], "photoperiod")) {
			p->photoperiod = numf(p, token[2]);
			if ((p->photoperiod < 0.0) || (p->photoperiod > 24.0)) input_bad(p, "photoperiod outside 0..24 h", token[2]);
		}
		else if (!strcmp(token[0], "montecarlo")) {
			/* montecarlo = <光子数> [種] : 決定論の解法の代わりに光子追跡で解く */
			const double nn = numf(p, token[2]);
			const double sd = (ntok >= 4) ? numf(p, token[3]) : 1.0;
			if ((nn < 0.0) || (nn > 2147483647.0) || (nn != floor(nn))) {
				input_bad(p, "montecarlo photons must be an integer in 0..2147483647", token[2]);
				continue;
			}
			if ((sd < 0.0) || (sd > 9007199254740992.0) || (sd != floor(sd))) {
				input_bad(p, "montecarlo seed must be a non-negative integer", token[3]);
				continue;
			}
			p->mc_n = (int)nn;
			if (ntok >= 4) p->mc_seed = (unsigned long long)sd;
		}
		else if (!strcmp(token[0], "solver")) {
			if (ntok >= 3) p->maxiter = numi(p, token[2]);
			if (ntok >= 4) p->converg = numf(p, token[3]);
			if (p->maxiter < 1) input_bad(p, "solver iterations below 1", token[2]);
			if (p->converg <= 0.0) input_bad(p, "solver tolerance must be positive", token[3]);
		}
		else if (!strcmp(token[0], "leafscatter")) {
			/*
			群落の散乱光をキャビティへ戻すか。既定 off は v1 と完全に同じ挙動。
			キー名を canopy* にしないのは ppfd_check.sh が群落なしの変種を
			grep -v '^canopy' で作っているため (巻き添えで消える)。
			*/
			if (!streq_ci(token[2], "on") && !streq_ci(token[2], "twostream") && !streq_ci(token[2], "off")) {
				input_bad(p, "leafscatter must be on or off", token[2]);
			}
			p->canopy.scatter = (streq_ci(token[2], "on") || streq_ci(token[2], "twostream")) ? 1 : 0;
		}
		else if (!strcmp(token[0], "leaflayers")) {
			p->canopy.nlayer = numi(p, token[2]);
			if ((p->canopy.nlayer < 1) || (p->canopy.nlayer > 256)) input_bad(p, "leaflayers outside 1..256", token[2]);
		}
		else if (!strcmp(token[0], "leafdiv")) {
			/* 群落を横に分けて散乱場を解く数 (既定 1 x 1 : 横に一様) */
			p->canopy.divkey = 1;
			p->canopy.ndivx = numi(p, token[2]);
			p->canopy.ndivy = numi(p, token[3]);
			if ((p->canopy.ndivx < 1) || (p->canopy.ndivx > 16)) input_bad(p, "leafdiv outside 1..16", token[2]);
			if ((p->canopy.ndivy < 1) || (p->canopy.ndivy > 16)) input_bad(p, "leafdiv outside 1..16", token[3]);
		}
		else if (!strcmp(token[0], "specbounce")) {
			/* 上限は変換の数で決める (spec_fit_order が下げたらログに出す) */
			p->specbounce = numi(p, token[2]);
			if (p->specbounce < 0) input_bad(p, "negative specbounce", token[2]);
			if (p->specbounce > MAXBOUNCE) {
				fprintf(stderr, "*** warning : specbounce %d -> %d\n", p->specbounce, MAXBOUNCE);
				p->specbounce = MAXBOUNCE;
			}
		}
		else if (!strcmp(token[0], "targetsub")) {
			p->targetsub = numi(p, token[2]);
			if ((p->targetsub < 1) || (p->targetsub > 64)) input_bad(p, "targetsub outside 1..64", token[2]);
		}
		else if (!strcmp(token[0], "patchsub")) {
			p->patchsub = numi(p, token[2]);
			if ((p->patchsub < 1) || (p->patchsub > 8)) input_bad(p, "patchsub outside 1..8", token[2]);
		}
		else if (!strcmp(token[0], "quadrature")) {
			p->msub = numi(p, token[2]);
			if (p->msub < 0) input_bad(p, "negative quadrature", token[2]);
		}
		else {
			/* 未知のキーは読み飛ばす (前方互換) が、綴りの誤りに気づけるよう警告する */
			warn_unknown_key(p, token[0], lineno);
		}
	}
	if (!ended) {
		input_warn(p, "no \"end\" line : the file may be cut short");
	}
	else {
		/* end の後に書き足した行は効かない */
		const int lend = lineno;
		int nrest = 0;
		while (read_line(fp, strline, sizeof(strline)) != 0) {
			ntok2 = tokenize(strline, " \t\r\n", token, 1);
			if ((ntok2 > 0) && (token[0][0] != '#')) nrest++;
		}
		if (nrest > 0) {
			char msg[200];
			sprintf(msg, "%d line(s) after \"end\" (line %d) are ignored", nrest, lend);
			input_warn(p, msg);
		}
	}
	if (ierr || (p->ninbad > 0)) return 1;

	/* 帯域の既定値 (band キーが 1 つも無いとき) */
	if (p->nband == 0) {
		static const char *nm[] = {"UV-A", "blue", "green", "red", "far-red"};
		static const double l1[] = {315.0, 400.0, 500.0, 600.0, 700.0};
		static const double l2[] = {400.0, 500.0, 600.0, 700.0, 750.0};
		for (i = 0; i < 5; i++) {
			band_t b;
			memset(&b, 0, sizeof(b));
			strncpy(b.name, nm[i], NAMELEN - 1);
			b.lam1 = l1[i];
			b.lam2 = l2[i];
			APPEND(p->band, p->nband, cband, band_t);
			p->band[p->nband++] = b;
		}
	}

	if (p->nemit == 0) {
		fprintf(stderr, "*** no light source (led / array)\n");
		return 1;
	}
	if (p->ntarget == 0) {
		fprintf(stderr, "*** no target plane (target)\n");
		return 1;
	}

	/* 任意の向きの測定面はチャンバの内側に収める */
	for (i = 0; i < p->ntarget; i++) {
		const target_t *t = &p->target[i];
		const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
		int k;
		if (!t->sensor) continue;
		for (k = 0; k < 4; k++) {
			const vec3_t c = v_add(t->org, v_add(((k == 1) || (k == 2)) ? t->eu : v_make(0, 0, 0),
			                                    (k >= 2) ? t->ev : v_make(0, 0, 0)));
			if ((c.x < -tol) || (c.x > p->Lx + tol) || (c.y < -tol) || (c.y > p->Ly + tol)
			 || (c.z < -tol) || (c.z > p->Lz + tol)) {
				fprintf(stderr, "*** sensor \"%s\" sticks out of the chamber "
					"(corner %g %g %g)\n", t->name, c.x, c.y, c.z);
				return 1;
			}
		}
	}

	/*
	物理的にありえない入力を弾く (以前は黙って計算していた) :
	  - 反射率・透過率が 0..1 の外、ρd + ρs + ρg > 1 (エネルギーを生む : 壁の
	    反射率 1.2 で収支 +11.8%)
	  - 葉の ρ + τ > 1 (散乱係数 ω > 1)、負の LAI・G (負の LAI で PPFD 3e94)
	  - 負の放射束
	  - チャンバの外の測定面 (外の値を読むか 0 になる)、同じ名前の測定面
	    (分布の CSV が上書きされて片方が消える)
	  - 光を吸収する面が無いキャビティ (全面が ρ = 1 や完全鏡面 : 光が
	    いつまでも残り、反復が収束しない)
	*/
	{
		const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
		int im, il, k;
		for (im = 0; im < p->nmat; im++) {
			const pmat_t *m = &p->mat[im];
			for (il = 0; il < p->nlam; il++) {
				if ((m->rho[il] < -1e-12) || (m->rho[il] > 1.0 + 1e-12)
				 || (m->tau[il] < -1e-12) || (m->tau[il] > 1.0 + 1e-12)) {
					fprintf(stderr, "*** material \"%s\" : reflectance / transmittance outside 0..1 "
						"(%g / %g at %g nm)\n", m->name, m->rho[il], m->tau[il], p->lam[il]);
					return 1;
				}
				if (m->rho[il] + m->rhos + m->rhog > 1.0 + 1e-12) {
					fprintf(stderr, "*** material \"%s\" : rho_d + rho_s + rho_g = %g > 1 at %g nm\n",
						m->name, m->rho[il] + m->rhos + m->rhog, p->lam[il]);
					return 1;
				}
			}
		}
		for (k = 0; k < p->nslab; k++) {
			const cslab_t *c = &p->slab[k];
			const pmat_t *m = &p->mat[c->imat];
			if ((c->lai < 0.0) || (c->k0 < 0.0)) {
				fprintf(stderr, "*** canopy z = %g..%g : negative LAI or G (%g, %g)\n", c->zbot, c->ztop, c->lai, c->k0);
				return 1;
			}
			for (il = 0; il < p->nlam; il++) {
				if (m->rho[il] + m->tau[il] > 1.0 + 1e-12) {
					fprintf(stderr, "*** leaf material \"%s\" : rho + tau = %g > 1 at %g nm\n",
						m->name, m->rho[il] + m->tau[il], p->lam[il]);
					return 1;
				}
			}
		}
		for (k = 0; k < p->nemit; k++) {
			if (p->emit[k].flux < 0.0) {
				fprintf(stderr, "*** light source %d : negative radiant flux (%g W)\n", k + 1, p->emit[k].flux);
				return 1;
			}
		}
		for (k = 0; k < p->ntarget; k++) {
			const target_t *t = &p->target[k];
			int j;
			/* 名前は CSV のファイル名と列に使う。使えない文字は Windows の規則に合わせる */
			for (j = 0; t->name[j] != '\0'; j++) {
				if (((unsigned char)t->name[j] < 32) || (strchr("/\\:*?\"<>|,", t->name[j]) != NULL)) {
					fprintf(stderr, "*** target / sensor name \"%s\" : '%c' cannot be used (the name goes into the "
						"map CSV file name and the CSV columns)\n", t->name, t->name[j]);
					return 1;
				}
			}
			for (j = 0; j < k; j++) {
				/* 大文字小文字だけの違いは Windows / macOS では同じファイルになる */
				if (streq_ci(p->target[j].name, t->name)) {
					fprintf(stderr, "*** two target / sensor planes are named \"%s\" (the map CSV would be overwritten%s)\n",
						t->name, strcmp(p->target[j].name, t->name) ? " where file names ignore case" : "");
					return 1;
				}
			}
			if (t->sensor) continue;
			if ((t->z < -tol) || (t->z > p->Lz + tol)) {
				fprintf(stderr, "*** target \"%s\" : z = %g is outside the chamber (0..%g)\n", t->name, t->z, p->Lz);
				return 1;
			}
			if (t->x1 >= t->x0) {
				if ((t->x1 - t->x0 <= 0.0) || (t->y1 - t->y0 <= 0.0)
				 || (t->x0 < -tol) || (t->x1 > p->Lx + tol) || (t->y0 < -tol) || (t->y1 > p->Ly + tol)) {
					fprintf(stderr, "*** target \"%s\" : extent x %g..%g, y %g..%g is empty or outside the chamber\n",
						t->name, t->x0, t->x1, t->y0, t->y1);
					return 1;
				}
			}
		}
		/* どこかの面 (または葉) が光を吸収するか : 光源が光を出す波長ごとに */
		for (il = 0; il < p->nlam; il++) {
			int used = 0, absorbs = 0, f;
			for (k = 0; k < p->nspec; k++) {
				if (p->spec[k].w[il] > 0.0) used = 1;
			}
			if (!used) continue;
			for (f = 0; f < 6; f++) {
				const pmat_t *m = &p->mat[p->wallmat[f]];
				if (1.0 - m->rho[il] - m->rhos - m->rhog > 1e-9) absorbs = 1;
			}
			for (k = 0; k < p->nocc; k++) {
				const pmat_t *m = &p->mat[p->occ[k].imat];
				if (1.0 - m->rho[il] - m->rhos - m->rhog > 1e-9) absorbs = 1;
			}
			for (k = 0; k < p->npanel; k++) {
				const pmat_t *m = &p->mat[p->panel[k].imat];
				if (1.0 - m->rho[il] - m->rhos - m->rhog > 1e-9) absorbs = 1;
			}
			for (k = 0; k < p->nslab; k++) {
				const pmat_t *m = &p->mat[p->slab[k].imat];
				if ((p->slab[k].lai > 0.0) && (p->slab[k].k0 > 0.0) && (1.0 - m->rho[il] - m->tau[il] > 1e-9)) absorbs = 1;
			}
			if (!absorbs) {
				fprintf(stderr, "*** no surface or leaf absorbs light at %g nm : the light never leaves the chamber\n",
					p->lam[il]);
				fprintf(stderr, "    (give some surface a reflectance below 1)\n");
				return 1;
			}
		}
	}

	/*
	鏡面反射を運ぶのはチャンバの壁 (鏡像法) だけ。棚板や斜めの板に鏡面の
	材料を付けると、その ρs の分は吸収 (1 - ρd - ρs) からも外され、どこへも
	運ばれずに消える (収支が黙って破れる : 実測 -1.4%)。入力段で弾く。
	*/
	for (i = 0; i < p->nocc; i++) {
		/* はみ出した面のパッチも相互反射に加わり、光を作る (収支 +15%) */
		const occluder_t *o = &p->occ[i];
		const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
		if ((o->x0 < -tol) || (o->x1 > p->Lx + tol) || (o->y0 < -tol) || (o->y1 > p->Ly + tol)
		 || (o->z0 < -tol) || (o->z1 > p->Lz + tol)) {
			fprintf(stderr, "*** occluder \"%s\" is outside the chamber : x %g..%g, y %g..%g, z %g..%g\n",
				o->name, o->x0, o->x1, o->y0, o->y1, o->z0, o->z1);
			return 1;
		}
		if ((p->mat[p->occ[i].imat].rhos > 0.0) && (p->mc_n <= 0)) {
			fprintf(stderr, "*** occluder \"%s\" : specular material \"%s\" is not supported\n",
				p->occ[i].name, p->mat[p->occ[i].imat].name);
			fprintf(stderr, "    (specular reflection is modelled on chamber walls only)\n");
			return 1;
		}
	}
	for (i = 0; i < p->npanel; i++) {
		if ((p->mat[p->panel[i].imat].rhos > 0.0) && (p->mc_n <= 0)) {
			fprintf(stderr, "*** panel \"%s\" : specular material \"%s\" is not supported\n",
				p->panel[i].name, p->mat[p->panel[i].imat].name);
			fprintf(stderr, "    (specular reflection is modelled on chamber walls only)\n");
			return 1;
		}
	}

	if ((p->nslab == 0) && p->canopy.scatter) {
		/* 層の作業領域は群落の層の数で取るので、群落が無いまま散乱を解くとはみ出して書く */
		input_warn(p, "leafscatter = on has no effect without a canopy");
		p->canopy.scatter = 0;
	}
	if (p->canopy.scatter && (p->mc_n <= 0)) {
		/*
		層の中の湧き出しは一様とみなすので、1 層の光学深さが大きいと光が層の下側まで
		届いたことになる (LAI 12・G 0.9 を 8 層で解くと群落の下が 2.2 倍)。
		*/
		double tmax = 0.0;
		for (i = 0; i < p->nslab; i++) {
			const double t = p->slab[i].k0 * p->slab[i].lai;
			if (t > tmax) tmax = t;
		}
		if (tmax > 0.4 * p->canopy.nlayer) {
			const int need = (int)ceil(tmax / 0.2);
			char msg[200];
			sprintf(msg, "leaflayers = %d is too coarse for G x LAI = %.3g (light below and inside the canopy may be "
				"too high by 5 %% or more); use leaflayers = %d", p->canopy.nlayer, tmax, (need < 256) ? need : 256);
			input_warn(p, msg);
		}
	}

	/*
	斜めの板はチャンバの内側に収める。はみ出すと板の裏表が壁の外の何も
	無い空間を見ることになり、閉じた面の集合でなくなって収支が壊れる。
	*/
	for (i = 0; i < p->npanel; i++) {
		const panel_t *pn = &p->panel[i];
		const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
		int k;
		for (k = 0; k < 4; k++) {
			const vec3_t c = v_add(pn->org, v_add(((k == 1) || (k == 2)) ? pn->eu : v_make(0, 0, 0),
			                                     (k >= 2) ? pn->ev : v_make(0, 0, 0)));
			if ((c.x < -tol) || (c.x > p->Lx + tol) || (c.y < -tol) || (c.y > p->Ly + tol)
			 || (c.z < -tol) || (c.z > p->Lz + tol)) {
				fprintf(stderr, "*** panel \"%s\" sticks out of the chamber "
					"(corner %g %g %g)\n", pn->name, c.x, c.y, c.z);
				return 1;
			}
		}
	}

	/*
	面が同じ場所に重なる置き方のうち、二重計上になるものを弾く。
	  - 体積の重なる箱 : 同じ向きの面が重なり、同じ光を 2 枚が受ける
	  - 同じ平面で重なる厚さ 0 の板どうし : 重なった部分の 4 面がすべて互いに
	    覆われ (setup_patch の pcov)、そこへ来た光をだれも受けない
	  - 壁・遮蔽物の面と同一平面で重なる斜めの板 (覆う / 覆われるを扱わない)
	向かい合う面の接触 (床に直に置いた箱、床に寝かせた板、棚板に載せた箱、
	側壁に接する棚板) は可 : 格子を接触線にそろえ、覆われたパッチを外す。
	*/
	{
		const double tol = 1e-9 * (p->Lx + p->Ly + p->Lz);
		int a, b;
		for (a = 0; a < p->nocc; a++) {
			for (b = a + 1; b < p->nocc; b++) {
				const occluder_t *u = &p->occ[a], *v = &p->occ[b];
				const double wx = ((u->x1 < v->x1) ? u->x1 : v->x1) - ((u->x0 > v->x0) ? u->x0 : v->x0);
				const double wy = ((u->y1 < v->y1) ? u->y1 : v->y1) - ((u->y0 > v->y0) ? u->y0 : v->y0);
				const double wz = ((u->z1 < v->z1) ? u->z1 : v->z1) - ((u->z0 > v->z0) ? u->z0 : v->z0);
				const int tu = ((u->x1 - u->x0) <= 1e-12) ? 0 : (((u->y1 - u->y0) <= 1e-12) ? 1 : (((u->z1 - u->z0) <= 1e-12) ? 2 : -1));
				const int tv = ((v->x1 - v->x0) <= 1e-12) ? 0 : (((v->y1 - v->y0) <= 1e-12) ? 1 : (((v->z1 - v->z0) <= 1e-12) ? 2 : -1));
				int bad = 0;
				if ((wx > tol) && (wy > tol) && (wz > tol)) bad = 1;          /* 体積の重なり */
				if ((tu >= 0) && (tu == tv)) {
					/* 同じ向きの板 : 同じ平面で面積が重なる */
					const double w1 = (tu == 0) ? wy : wx, w2 = (tu == 2) ? wy : wz;
					if ((fabs((tu == 0) ? (u->x0 - v->x0) : ((tu == 1) ? (u->y0 - v->y0) : (u->z0 - v->z0))) <= tol)
					 && (w1 > tol) && (w2 > tol)) bad = 1;
				}
				if (bad) {
					fprintf(stderr, "*** occluders \"%s\" and \"%s\" overlap (the shared surface would be "
						"counted twice)\n", u->name, v->name);
					fprintf(stderr, "    (touching is fine : put one on top of the other, or merge them)\n");
					return 1;
				}
			}
		}
		for (a = 0; a < p->npanel; a++) {
			const panel_t *pn = &p->panel[a];
			const int an = (fabs(pn->n.x) > 1.0 - 1e-9) ? 0 : ((fabs(pn->n.y) > 1.0 - 1e-9) ? 1 : ((fabs(pn->n.z) > 1.0 - 1e-9) ? 2 : -1));
			const double L[3] = {p->Lx, p->Ly, p->Lz};
			const double w = (an == 0) ? pn->org.x : ((an == 1) ? pn->org.y : pn->org.z);
			int bad = 0;
			if (an < 0) continue;
			if ((fabs(w) <= tol) || (fabs(w - L[an]) <= tol)) bad = 1;
			for (b = 0; (b < p->nocc) && !bad; b++) {
				const occluder_t *o = &p->occ[b];
				const double lo[3] = {o->x0, o->y0, o->z0}, hi[3] = {o->x1, o->y1, o->z1};
				vec3_t c[4];
				double mn[3], mx[3];
				int k, v2, ov = 1;
				if ((fabs(w - lo[an]) > tol) && (fabs(w - hi[an]) > tol)) continue;
				c[0] = pn->org;
				c[1] = v_add(pn->org, pn->eu);
				c[2] = v_add(c[1], pn->ev);
				c[3] = v_add(pn->org, pn->ev);
				for (k = 0; k < 3; k++) {
					mn[k] = 1e300;
					mx[k] = -1e300;
					for (v2 = 0; v2 < 4; v2++) {
						const double x = (k == 0) ? c[v2].x : ((k == 1) ? c[v2].y : c[v2].z);
						if (x < mn[k]) mn[k] = x;
						if (x > mx[k]) mx[k] = x;
					}
					if ((k != an) && ((((mx[k] < hi[k]) ? mx[k] : hi[k]) - ((mn[k] > lo[k]) ? mn[k] : lo[k])) <= tol)) ov = 0;
				}
				if (ov) bad = 1;
			}
			if (bad) {
				fprintf(stderr, "*** panel \"%s\" lies on a wall / occluder face (the surface would be "
					"counted twice)\n", pn->name);
				fprintf(stderr, "    (raise it off the surface, or use an occluder plate instead)\n");
				return 1;
			}
		}
	}

	if (check_emitter_surfaces(p)) return 1;

	/* ---- 群落スラブ : z の降順に並べ、重なりを弾き、減衰重みを決める ---- */
	if (p->nslab > 0) {
		int j, k;
		/* 枚数は多くないので単純な選択ソート (ztop の降順 = 上の段から) */
		for (j = 0; j < p->nslab - 1; j++) {
			int best = j;
			for (k = j + 1; k < p->nslab; k++) {
				if (p->slab[k].ztop > p->slab[best].ztop) best = k;
			}
			if (best != j) {
				const cslab_t t = p->slab[j];
				p->slab[j] = p->slab[best];
				p->slab[best] = t;
			}
		}
		/*
		葉材料は、散乱モデルが無効なら全スラブで共通にする。減衰は
		exp(-Σ_j G_j a_j √(1-ω_j) s_j) なので、材料 (= ω) が段ごとに違うと
		波長ごとの重みが段ごとに変わり、パッチ対の経路長を 1 個のスカラに
		まとめられなくなる。leafscatter = on ではビームを素の遮断 k = G a
		(波長によらない) で運び、ω は段ごとのカラムにしか現れないので、
		段ごとに違う葉材料 (段ごとに違う作物) を置ける。光子追跡も段ごとの葉で追う。
		*/
		for (j = 1; j < p->nslab; j++) {
			if ((p->slab[j].imat != p->slab[0].imat) && !p->canopy.scatter && (p->mc_n <= 0)) {
				fprintf(stderr, "*** canopy slabs with different leaf materials (\"%s\" != \"%s\") "
					"need leafscatter = on\n", p->mat[p->slab[j].imat].name, p->mat[p->slab[0].imat].name);
				fprintf(stderr, "    (without scattering the extinction G a sqrt(1-omega) depends on the "
					"wavelength slab by slab)\n");
				return 1;
			}
		}
		/*
		水平範囲 : 省略は断面全体。範囲を書いても断面全体を覆うなら従来の
		スラブとして扱う (同じ経路で計算するので結果がビット一致する)。
		*/
		for (j = 0; j < p->nslab; j++) {
			cslab_t *c = &p->slab[j];
			if (!c->full) {
				if ((c->x1 <= c->x0) || (c->y1 <= c->y0)) {
					fprintf(stderr, "*** invalid canopy extent : x %g..%g, y %g..%g\n",
						c->x0, c->x1, c->y0, c->y1);
					return 1;
				}
				if ((c->x0 < -EPS) || (c->x1 > p->Lx + EPS) || (c->y0 < -EPS) || (c->y1 > p->Ly + EPS)) {
					fprintf(stderr, "*** canopy extent outside chamber : x %g..%g, y %g..%g\n",
						c->x0, c->x1, c->y0, c->y1);
					return 1;
				}
				if ((c->x0 <= EPS) && (c->x1 >= p->Lx - EPS) && (c->y0 <= EPS) && (c->y1 >= p->Ly - EPS)) {
					c->full = 1;
				}
			}
			if (c->full) {
				c->x0 = 0.0;
				c->x1 = p->Lx;
				c->y0 = 0.0;
				c->y1 = p->Ly;
			}
			/*
			範囲を限った群落は鏡像の複製へ写すので、チャンバの中に収める。断面全体でも、
			はみ出した分の葉は光に当たらず、LAI の一部だけが効く (群落の下が 1.7 倍)。
			*/
			if ((c->zbot < -EPS) || (c->ztop > p->Lz + EPS)) {
				fprintf(stderr, "*** canopy outside chamber : z = %g..%g\n", c->zbot, c->ztop);
				return 1;
			}
		}
		for (j = 0; j < p->nslab; j++) {
			for (k = j + 1; k < p->nslab; k++) {
				/* 重なると同じ葉を二重に数えるので弾く (接するのは可) */
				const cslab_t *u = &p->slab[j], *v = &p->slab[k];
				if ((u->zbot < v->ztop) && (v->zbot < u->ztop)
				 && (u->x0 < v->x1) && (v->x0 < u->x1)
				 && (u->y0 < v->y1) && (v->y0 < u->y1)) {
					fprintf(stderr, "*** canopy slabs overlap : z = %g..%g and %g..%g\n",
						v->zbot, v->ztop, u->zbot, u->ztop);
					return 1;
				}
			}
		}
		if (p->canopy.scatter && (p->mc_n <= 0)) split_canopy(p, &cslab);
		if (leaf_divide(p, 0)) return 1;
	}

	/*
	鏡像法は「折り返した経路を直線で表す」ので、群落や遮蔽物があると
	経路長も遮蔽判定も合わない。黙って誤差を出すより弾く。
	*/
	{
		int f, spec = 0;
		for (f = 0; f < 6; f++) {
			if (p->mat[p->wallmat[f]].rhos > 0.0) spec = 1;
		}
		/* 反射率の合計が 1 を超える材料は非物理 (収支の検証も壊れる) */
		if (spec) {
			int im2, il2;
			for (im2 = 0; im2 < p->nmat; im2++) {
				if (p->mat[im2].rhos <= 0.0) continue;
				for (il2 = 0; il2 < p->nlam; il2++) {
					if (p->mat[im2].rho[il2] + p->mat[im2].rhos > 1.0 + 1e-12) {
						fprintf(stderr, "*** material \"%s\" : rho_d + rho_s > 1\n",
							p->mat[im2].name);
						return 1;
					}
				}
			}
		}
		/*
		鏡面と群落の併用 (入力段で弾くものは無い) :
		側壁 (x/y 面) の鏡映は z を保つので群落スラブは鏡映で不変。
		床・天井の鏡映はスラブを動かすが、鏡像への直線の z を周期 2Lz の
		三角波で折り返せば実経路の z プロファイルが厳密に得られるので、
		canopy_path (geometry.c) がその折り返しで経路長を測る。どちらも
		弧長は鏡映で保たれるため、群落減衰は鏡像への直線のまま厳密。
		散乱の還流 (leafscatter) も同じ展開した直線で、経路に沿った順に層へ
		預ける (canopy_deposit)。群落の面から出た光が床・天井の鏡面で同じ面へ
		戻る分は二流の境界の反射率になる (canopy_setup の crtop / crbot)。
		*/
	}

	/*
	光沢反射 (glossy) はラジオシティでは表せない (放射輝度が向きによらない
	前提) ので montecarlo のときだけ受け付ける。ρd + ρs + ρg <= 1。
	*/
	{
		int im2, il2;
		for (im2 = 0; im2 < p->nmat; im2++) {
			const pmat_t *m = &p->mat[im2];
			if (m->rhog <= 0.0) continue;
			if (p->mc_n <= 0) {
				fprintf(stderr, "*** material \"%s\" : glossy reflection needs montecarlo = <photons>\n", m->name);
				fprintf(stderr, "    (radiosity assumes view-independent radiance)\n");
				return 1;
			}
			for (il2 = 0; il2 < p->nlam; il2++) {
				if (m->rho[il2] + m->rhos + m->rhog > 1.0 + 1e-12) {
					fprintf(stderr, "*** material \"%s\" : rho_d + rho_s + rho_g > 1\n", m->name);
					return 1;
				}
			}
		}
	}

	return 0;
}
