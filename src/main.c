/*
main.c

OpenPPFD : 植物工場照明 (PPFD / スペクトル / 輻射伝達) ソルバー

    oppfd [-n <threads>] <input.ppfd>

出力は実行時のカレントディレクトリに ppfd.log / ppfd_summary.csv /
ppfd_spectrum.csv / ppfd_map_<target>.csv。
*/

#include "ppfd.h"

#ifdef _OPENMP
#include <omp.h>
#endif

static void usage(void)
{
	fprintf(stderr, "Usage: oppfd [-n <threads>] <input.ppfd>\n");
	fprintf(stderr, "  -n <threads>  number of OpenMP threads (default: system)\n");
	fprintf(stderr, "  --selftest    run internal algebraic identity checks and exit\n");
}

int main(int argc, char **argv)
{
	ppfd_t  p;
	FILE   *fp;
	const char *fname = NULL;
	int     i, nthread = 0, nbad;
	double  t0;

	for (i = 1; i < argc; i++) {
		if (!strcmp(argv[i], "-n") && (i + 1 < argc)) {
			char *end;
			const long v = strtol(argv[++i], &end, 10);
			if ((end == argv[i]) || (*end != '\0') || (v < 1) || (v > 4096)) {
				fprintf(stderr, "*** -n takes a number of threads : %s\n", argv[i]);
				return 1;
			}
			nthread = (int)v;
		}
		else if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) {
			usage();
			return 0;
		}
		else if (!strcmp(argv[i], "--selftest")) {
			/* 幾何にも入力にも依存しない代数的性質の検査 (3 OS の CI で回す) */
			{
				const int bad = occ_selftest() + vis_selftest() + canopy_selftest();
				return bad ? 1 : 0;
			}
		}
		else if (argv[i][0] == '-') {
			fprintf(stderr, "*** unknown option : %s\n", argv[i]);
			usage();
			return 1;
		}
		else {
			if (fname != NULL) {
				/* 以前は最後の 1 つだけを黙って計算していた */
				fprintf(stderr, "*** give one input file at a time : %s, %s\n", fname, argv[i]);
				return 1;
			}
			fname = argv[i];
		}
	}
	if (fname == NULL) {
		usage();
		return 1;
	}

#ifdef _OPENMP
	if (nthread > 0) omp_set_num_threads(nthread);
#else
	(void)nthread;
#endif

	fp = fopen(fname, "r");
	if (fp == NULL) {
		fprintf(stderr, "*** cannot open : %s\n", fname);
		return 1;
	}

	if (input_data(fp, &p)) {
		fclose(fp);
		fprintf(stderr, "*** input error\n");
		return 1;
	}
	fclose(fp);

	if (p.nlam > MAXLAM) {
		fprintf(stderr, "*** too many spectral bins : %d > %d (increase the wavelength step)\n",
			p.nlam, MAXLAM);
		return 1;
	}

	p.fplog = fopen(FN_LOG, "w");
	if (p.fplog == NULL) {
		fprintf(stderr, "*** cannot open : %s\n", FN_LOG);
		return 1;
	}

	t0 = cputime();
	solve(&p);
	output_log(&p);
	nbad = output_csv(&p);
	/* 「正常終了」は出力が全部書けてから */
	if (nbad == 0) plog(&p, "\n=== normal end ===\n");
	else           plog(&p, "\n*** %d output file(s) could not be written ***\n", nbad);
	plog(&p, "cpu time = %.2f sec\n", cputime() - t0);

	if (ferror(p.fplog)) nbad++;
	if (fclose(p.fplog) != 0) nbad++;
	if (nbad > 0) {
		fprintf(stderr, "*** output is incomplete\n");
		return 1;
	}
	return 0;
}
