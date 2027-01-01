/*
ppfd.h

OpenPPFD : 植物工場照明 (PPFD / スペクトル / 輻射伝達) ソルバー
定数・構造体・全プロトタイプ

OpenFDTD / OpenPEEC の姉妹プロジェクト。波動光学 (FDTD/RCWA) ではなく
光線・輻射伝達の問題を扱う。測光量が一般照明 (lm/lx, V(λ)) ではなく
光合成光量子束密度 (PPFD, µmol/m²/s, McCree 作用曲線) である点が本質。
*/

#ifndef _PPFD_H_
#define _PPFD_H_

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PROGRAM "OpenPPFD"
#define VERSION_MAJOR 1
#define VERSION_MINOR 0
#define VERSION_BUILD 0

#define FN_LOG     "ppfd.log"
#define FN_SUMMARY "ppfd_summary.csv"
#define FN_SPECTRUM "ppfd_spectrum.csv"

/* 数学・物理定数 (自前マクロ : <math.h> の M_PI には依存しない) */
#define PI      (4.0 * atan(1.0))
#define C0      (2.99792458e8)      /* 光速 [m/s] */
#define H_PLANCK (6.62607015e-34)   /* プランク定数 [J s] */
#define N_AVOG  (6.02214076e23)     /* アボガドロ定数 [1/mol] */
#define K_MAX   (683.0)             /* 最大視感効果度 [lm/W] @555nm */
#define EPS     (1e-12)

/*
光子換算係数 [µmol/(s·m²) per (W/m²)] @ λ [nm]
    1 mol の光子のエネルギー = h c N_A / λ [J/mol]  (λ [m])
    → µmol/J = 1e6 λ_nm 1e-9 / (h c N_A) = λ_nm * 1e-3 / 0.119626566
             = λ_nm * 8.359346e-3
h, c, N_A はいずれも SI 定義値なので、この係数は厳密量。
*/
#define PHOTON_K(lam) ((lam) * 1e-3 / (H_PLANCK * C0 * N_AVOG))

#define NAMELEN 128
#define NFINE 20                    /* spec_t.fine : 1 ビンの細分の数 */
#define DIR_VERT (1.0 - 1e-9)       /* |dir.z| がこれ以上なら真上・真下とみなす */
/*
1 行の長さの上限。BUFSIZ は使わない : glibc 8192、macOS 1024、MSVC 512 と
処理系で違い、実測スペクトルの表 (81 点で 900 文字) が Windows だけ途中で
切れて PPFD が 19% 小さくなった。
*/
#define LINELEN 32768
#define MAXPATCH 2400               /* 形態係数行列が N^2 doubles */
#define MAXLAM 512                  /* 分光グリッド点数の上限 */

/* ---- ベクトル ---------------------------------------------------- */
typedef struct {double x, y, z;} vec3_t;

/* ---- 材料 (Lambert 拡散面 / 葉) ----------------------------------- */
typedef struct {
	char    name[NAMELEN];
	double *rho;                    /* [nlam] 拡散反射率 0..1 */
	double *tau;                    /* [nlam] 分光透過率 0..1 (葉のみ使用) */
	double  rhos;                   /* 鏡面反射率 0..1 (波長非依存。吸収 = 1-rho-rhos) */
	double  rhog;                   /* 光沢反射率 0..1 (montecarlo のみ。Phong ローブ) */
	double  gexp;                   /* 光沢ローブの指数 n (cos^n、鏡面の向きのまわり) */
} pmat_t;

/* ---- スペクトル (波長ビンごとの放射束の重み、総和 1) --------------- */
typedef struct {
	char    name[NAMELEN];
	double *w;                      /* [nlam] Σw = 1 */
	int     i0, i1;                 /* w != 0 のビン範囲 (両端含む)。内側ループの短縮用 */
	double  fin;                    /* 放射束のうち計算する波長範囲に入る割合 (外れが 1e-4 未満なら 1) */
	double  mono;                   /* 単色光の波長 [nm] (単色光でなければ 0) */
	double *fine;                   /* [nlam * NFINE] ビンを NFINE 等分した重み (総和 1)。帯域の端で分けた割合の
	                                   確かめに使う。単色光では NULL */
	double  bred, bfr;              /* 655-665 / 725-735 nm の割合 (ビンに分ける前の値。範囲内の放射束に対する比) */
} spec_t;

/* ---- 実測配光 (IESNA LM-63 / EULUMDAT) ----------------------------- */
typedef struct {
	char    path[256];              /* ファイルパス (重複読み込みの判定にも使う) */
	int     isldt;                  /* 0 = IES, 1 = EULUMDAT */
	char    why[128];               /* 読めなかった理由 (表示用) */
	int     ptype;                  /* IES の光度分布型 (1 = type C) */
	int     ng, nc;                 /* 鉛直角 γ の数 / 水平角 C の数 (1 = 回転対称) */
	double *gam;                    /* [ng] γ [deg] 昇順、0 = 配光軸方向 */
	double *cpl;                    /* [nc] C [deg] 昇順 0..360 (対称性を展開済み) */
	double *I;                      /* [nc*ng] 相対光度 [1/sr]、∫I dΩ = 1 に正規化 */
	double  lm;                     /* ファイル記載の光度から求めた光束 [lm] (参考値) */
	double  watt;                   /* ファイル記載の消費電力 [W] (参考値) */
} photdist_t;

/* ---- 鏡面反射の変換 (箱型ビリヤードの展開指数) -----------------------
軸並行の直方体では、互いに直交する面の鏡映は可換なので「折り返した面の
並び」で鏡像を数えると同じ像を何度も数えてしまう (xmax→zmax と
zmax→xmax は同じ点)。鏡映群は軸ごとの無限二面体群の直積なので、鏡像は
軸ごとの展開指数 n[3] だけで一意に決まる :

    n = 0 : 折り返さない
    n > 0 : max 面から交互に n 回 (xmax, xmin, xmax, ...)
    n < 0 : min 面から交互に |n| 回

座標は n が偶数なら c + n L、奇数なら (n+1) L - c へ写る。 */
/* パッチ間の群落内経路長は対ごとに 2 点 Gauss 則 (s1, s2, w1) で持つ
   (formfactor.c の説明を参照)。標本数の上限は 4x4 x 4x4。 */
#define PLEN_N         3
#define CANOPY_MAXSAMP 256
#define CANOPY_XMIN 0.05            /* 横の拡散の光学的な間隔 3 k Δ の下限 (canopy_exchange) */
#define CANOPY_CUTTAU 0.25          /* 群落の横の壁のパッチの、縦の光学厚さの上限 (canopy_cuts) */
#define CANOPY_CUTMAX 16            /* 群落 1 枚あたりの縦の分割数の上限 */
#define CANOPY_NQ 2                 /* 群落の拡散光の向きの数 (片側の半球。canopy_column) */

#define MAXFFS (32 * 1024 * 1024)    /* 鏡面 + 群落の形態係数の数 (変換の数 x パッチの数の 2 乗) の上限 */
#define MAXSPECT 512                /* 変換数の上限 (超えたらログに出して打ち切る) */
#define MAXBOUNCE 64                /* specbounce の入力の上限 */
typedef struct {
	int     n[3];                   /* 軸ごとの展開指数 */
	int     nmir;                   /* 折り返し回数 = |n0| + |n1| + |n2| */
	double  w;                      /* 重み = 交差する面の Π ρs */
} strans_t;

/* ---- 光源 --------------------------------------------------------- */
typedef struct {
	vec3_t  pos;                    /* 中心位置 [m] */
	vec3_t  dir;                    /* 配光軸 (単位ベクトル) */
	vec3_t  ax, ay;                 /* 面光源のローカル軸 (単位ベクトル) */
	vec3_t  cx, cy;                 /* 配光ファイルの C 面基準 (C=0 が cx、C=90 が cy) */
	double  flux;                   /* 放射束 [W] */
	double  watt;                   /* 消費電力 [W] (0 = 未指定) */
	int     ispec;                  /* スペクトル番号 */
	double  mexp;                   /* 配光 I(θ) ∝ cos^m θ (m<0 = 等方) */
	int     idist;                  /* 実測配光番号 (-1 = cos^m の解析形) */
	double  crot;                   /* 配光軸まわりの回転 [deg] */
	double  wsize, hsize;           /* 面光源の寸法 [m] (0 = 点光源) */
	int     nu, nv;                 /* 面光源の分割数 */
	int     img[3];                 /* 鏡像の展開指数 (実光源は 0,0,0)。遮蔽判定が
	                                   鏡像への直線を折り返して棚板の鏡像と照合する */
} emitter_t;

/* ---- 壁パッチ (平面四角形) ---------------------------------------- */
typedef struct {
	vec3_t  p[4];                   /* 頂点 (法線まわり CCW) */
	vec3_t  n;                      /* 単位法線 (キャビティ内向き) */
	vec3_t  c;                      /* 重心 */
	double  area;                   /* 面積 [m²] */
	int     imat;                   /* 材料番号 */
	int     iface;                  /* 所属面 0..5 */
} patch_t;

/* ---- 測定面 -------------------------------------------------------
target キー : 水平で上向きの面 (z, x0..x1, y0..y1)。
sensor キー : 任意の向きの平行四辺形 (隅 org と 2 辺 eu, ev)。受光するのは
              n = (eu x ev)/|eu x ev| の側。nx, ny は eu, ev 方向の分割数。 */
typedef struct {
	char    name[NAMELEN];
	double  z;                      /* 高さ [m] (sensor は中心の高さ) */
	int     nx, ny;
	double  x0, x1, y0, y1;
	int     sensor;                 /* 1 = sensor キー (任意の向き) */
	vec3_t  org, eu, ev;            /* sensor の隅と 2 辺 */
	vec3_t  n;                      /* 受光面の単位法線 (target は (0,0,1)) */
	double *E;                      /* [nx*ny*nlam] 分光放射照度 [W/m²] */
} target_t;

/* ---- 帯域 (光量子束の割合を出す) ----------------------------------- */
typedef struct {
	char    name[NAMELEN];
	double  lam1, lam2;
} band_t;

/* ---- 遮蔽物 (棚板・トレイ・バッフル : 軸並行直方体) ----------------- */
typedef struct {
	char    name[NAMELEN];
	double  x0, x1, y0, y1, z0, z1; /* 昇順に正規化済み。1 辺が 0 なら両面板 */
	int     imat;                   /* 表面材料 */
	int     ndivu, ndivv;           /* 1 面あたりの分割数 (0 = patchdiv に従う) */
} occluder_t;

/* ---- 斜めの板 (反射板・傾けたトレイ : 任意の向きの平行四辺形) --------
厚さ 0 の両面板。表 (n = eu x ev の向き) と裏の 2 面がラジオシティに参加する。
軸並行の遮蔽物 (occluder) の一般化だが、箱ではなく 1 枚の平面なので
遮蔽判定は「線分と平行四辺形の交差」で行う。 */
typedef struct {
	char    name[NAMELEN];
	vec3_t  org;                    /* 隅 p0 */
	vec3_t  eu, ev;                 /* 2 辺 (p1 - p0, p3 - p0)。4 隅目 = p0 + eu + ev */
	vec3_t  n;                      /* 表の単位法線 = (eu x ev) / |eu x ev| */
	int     imat;                   /* 表面材料 (表裏共通) */
	int     ndivu, ndivv;           /* eu / ev 方向の分割数 (0 = patchdiv に従う) */
} panel_t;

/* ---- 円柱・円弧の面 (cylinder キー : 斜めの板 nseg 枚で近似する) ------
円柱の軸 p0 -> p1、半径 R、角度 a0..a1 [deg] の円弧を、内接する nseg 枚の
長方形の板 (panel) に分けて置く。曲面そのものではなく内接多角形なので、
弦と円弧のずれ (サジタ R (1 - cos(Δa/2))) をログに出す。 */
typedef struct {
	char    name[NAMELEN];
	double  r, a0, a1;              /* 半径 [m]、角度範囲 [deg] */
	int     nseg;                   /* 板の枚数 */
	int     ipanel0;                /* 最初の板の番号 (panel[ipanel0 .. +nseg-1]) */
} cyl_t;

/* ---- 群落スラブ 1 枚 (多段ラックでは段ごとに、栽培ベッドごとに置ける) - */
typedef struct {
	double  ztop, zbot;             /* ztop > zbot */
	double  lai;                    /* 葉面積指数 [-] */
	double  k0;                     /* 葉群投影係数 G */
	double  a;                      /* 葉面積密度 = lai / (ztop - zbot) [1/m] */
	double  w;                      /* 先頭スラブ基準の減衰重み = (k0 a) / (k0_0 a_0)。
	                                   先頭は厳密に 1.0 なので 1 枚だけの入力は
	                                   従来と 1 ビットも変わらない */
	int     imat;                   /* 葉材料 (段ごとに違ってよいのは leafscatter = on のとき) */
	double  x0, x1, y0, y1;         /* 水平範囲 (栽培ベッドの上だけの群落)。省略時は断面全体 */
	int     full;                   /* 1 : 断面全体を覆う (従来のスラブと同じ経路で計算) */
	int     tier;                   /* 段の番号 (同じ高さ範囲に並ぶベッドは同じ段。上から 0) */
	int     resttop, restbot;       /* 1 : 上面 / 下面が面 (床・天井・棚板・板) に乗っていて、
	                                   向かい合う同一平面のパッチが面を覆う (leafscatter 用) */
	int     parttop, partbot;       /* 1 : 上面 / 下面の一部だけが棚・トレイ・板に乗っている (残りは小矩形で配る) */
	int     gn;                     /* leafdiv で割った組の先頭なら組のベッドの数 (割っていなければ 1、先頭以外は 0) */
	double  gx0, gx1, gy0, gy1;     /* 組の先頭 : 割る前の水平範囲 */
	double  gside;                  /* 側壁へ逃げる散乱光の減衰率 [1/m] (接する側壁の長さ / 2 / 床面積) */
	double  sopen[4];               /* 光が逃げる側面の面積 [m²] (x0 / x1 / y0 / y1 側) */
} cslab_t;

/* 通路に面した栽培ベッドの側面の小矩形 (散乱光を放射する面) */
typedef struct {
	patch_t q;                      /* 角・外向きの法線・重心・面積 */
	int     js;                     /* ベッドの番号 */
	int     m0, m1;                 /* 覆う層 [m0, m1) */
	int     kind;                   /* 0 : 側面、1 : 上面、2 : 下面 (上下面は cfree のときだけ) */
	double  open;                   /* 開いた面積 [m²] (隣のベッドや板が覆う分を除く) */
	double  norm;                   /* 放射束を過不足なく配るための係数 */
} cface_t;

/* 接して並ぶベッドの間の横の拡散 (canopy_exchange) */
typedef struct {
	int     a, b;                   /* ベッドの番号 */
	double  g;                      /* 層の平均の流束の差 1 あたりにやりとりする放射束 / 層の厚さ [m] */
} cxch_t;

/* ---- 群落 (Beer-Lambert 減衰スラブ + 衝突源二流散乱) ----------------
先頭スラブ (slab[0]) の諸元をそのまま持つ。散乱モデル (scatter) は
1 枚のときだけ有効なので、その場合これが唯一のスラブになる。 */
typedef struct {
	int     on;
	double  ztop, zbot;             /* ztop > zbot */
	double  lai;                    /* 葉面積指数 [-] */
	double  k0;                     /* 葉群投影係数 G (球状分布 0.5 / 水平葉 1.0) */
	int     imat;                   /* 葉材料 (ω = rho + tau) */
	double  a;                      /* 葉面積密度 = lai / (ztop - zbot) [1/m] */
	/* 散乱光の還流 (leafscatter キー。既定 off = v1 と完全に同じ挙動) */
	int     scatter;                /* 1 = 散乱をキャビティへ戻す */
	int     nlayer;                 /* 二流の層数 (leaflayers、既定 8) */
	int     ndivx, ndivy;           /* 群落を横に分けるカラムの数 (leafdiv、既定 1 x 1) */
	int     divkey;                 /* 1 : leafdiv が書いてある (無ければ、むらが大きいとき自動で割って解き直す) */
	int     redo;                   /* 1 : 自動で割って解き直している */
	int     divmany;                /* 自動で割ると片が多すぎるので割らなかった (割ったときの数) */
} canopy_t;

/* ---- 解析コンテキスト --------------------------------------------- */
typedef struct {
	char      title[LINELEN];

	/* 分光グリッド : lam[i] = lam0 + i*dlam、ビン幅 dlam */
	int       nlam;
	double    lam0, dlam;
	double   *lam;

	/* チャンバ */
	double    Lx, Ly, Lz;
	int       wallmat[6];           /* 面 0:xmin 1:xmax 2:ymin 3:ymax 4:zmin 5:zmax */
	int       ndivu, ndivv;         /* 1 面あたりの分割数 */
	int       wdivu[6], wdivv[6];   /* 面ごとの分割数 (wall の div。0 = patchdiv に従う) */

	/* 入力テーブル */
	int       nmat, nspec, nemit, ntarget, nband, ndist, nocc, nslab, npanel;
	pmat_t   *mat;
	spec_t   *spec;
	emitter_t *emit;
	target_t *target;
	band_t   *band;
	photdist_t *dist;
	occluder_t *occ;
	panel_t   *panel;               /* [npanel] 斜めの板 */
	vec3_t    occlo, occhi;         /* 遮蔽物と板の全部の外接箱 (occ_bounds) */
	int        mc_n;                /* montecarlo の光子数 (0 = 決定論の解法) */
	unsigned long long mc_seed;     /* 乱数の種 */
	double     mc_lost;             /* 相互作用の上限で打ち切った放射束 [W] */
	int        ncyl;
	cyl_t     *cyl;                 /* [ncyl] 円柱・円弧 (板は panel に入っている) */
	cslab_t   *slab;                /* [nslab] 群落スラブ (z の昇順、重なりなし) */
	canopy_t  canopy;

	/* 解析条件 */
	double    photoperiod;          /* [h/day] */
	int       maxiter;
	double    converg;
	int       msub;                 /* パッチ直接光の複合求積分割数 (0 = 自動) */
	int       specbounce;           /* 鏡面反射の鏡像段数 (既定 2) */
	int       nimage;               /* 生成した鏡像光源の数 (診断) */
	double    spec_lost;            /* 段数打ち切りで失われた放射束 [W] (診断) */
	double   *action;               /* [nlam] 光合成作用曲線 (McCree) */
	double   *vlambda;              /* [nlam] 標準比視感度 V(λ) */

	/* 導出量 */
	int       npatch;
	char      inwarn[16][200];      /* 入力の警告 (知らないキー・読めない行)。ログの先頭に出す */
	int       targetsub;            /* 測定面のマスの中で直接光を平均する点の数 (1 辺あたり。1 = 中心だけ) */
	int       patchsub;             /* 測定面へ届く反射光で、パッチの中の直接光の明暗を分ける数 (1 辺。1 = 分けない) */
	int       nbin;                 /* esub の 1 辺の数 (patchsub、1 なら確認用に 2 か 3) */
	double   *esub;                 /* [npatch*nbin*nbin*nlam] 小区画の直接光 - パッチの平均 [W/m²] (平均 0) */
	double   *emean;                /* [npatch*nlam] 小区画の明暗が反射をくり返してパッチの平均を変える分 (警告の見積もり用。patchsub > 1 なら NULL) */
	int       inln;                 /* 読んでいる行の番号 (値の誤りの報告に使う) */
	int       ninbad;               /* 数値として読めない値・余分な引数などの数 (0 でなければ計算しない) */
	int       ninwarn;              /* 警告の数 (16 を超えた分は数だけ数える) */
	int       nonconv;              /* 反復の上限で止まった (収束しなかった) 波長ビンの数 */
	int       nsnap_moved, nsnap_ins; /* 接触線にそろえた格子線 (動かした / 挿入した本数) */
	int       nsnap_skip;           /* 1 : 狭いすき間の線をそろえるとパッチが多すぎるので接触線だけにした */
	int       nsnap_diag;           /* 格子の軸に平行でない接触線の数 (そろえられない) */
	unsigned char *pcov;            /* [npatch] 1 : 向かい合う面と接して覆われたパッチ (光が届かない) */
	int       npcov;
	patch_t  *patch;
	double   *ff;                   /* [npatch*npatch] 形態係数 F_ij */
	float    *plen;                 /* [npatch*npatch*PLEN_N] 群落内の経路長の 2 点則 (s1, s2, w1) [m] */
	int       nst;                  /* 分離保持している鏡面変換の数 (群落併用時のみ非 0) */
	double   *ffs;                  /* [nst*npatch*npatch] 鏡面拡張の形態係数 */
	float    *plens;                /* [nst*npatch*npatch*PLEN_N] 鏡像経路の同上 */
	double   *Ed;                   /* [npatch*nlam] 直接放射照度 [W/m²] */
	double   *B;                    /* [npatch*nlam] 放射発散度 [W/m²] */
	double   *Einc;                 /* [npatch*nlam] 入射放射照度 (直接+間接) */

	/* 群落散乱 (canopy.scatter のときだけ確保。単位系はコメント参照) */
	double   *cdep;                 /* [cnl*nlam] 光源ビームが層へ預けた放射束 [W] (層 g = スラブ j * nlayer + m) */
	double   *cdepw;                /* [npatch*cnl] 放射発散度 1 単位あたりの預け入れ [m²] */
	double   *cffup;                /* [nslab*npatch] パッチ i が見るスラブ j の上面の形態係数 */
	double   *cffdn;                /* [nslab*npatch] 同 下面 */
	double   *cfdn, *cfup;          /* [nslab*nlam*(nlayer+1)] 層界面の下向き/上向き拡散流束 */
	double   *cbtop, *cbbot;        /* [nslab*nlam] 上面/下面から出る拡散流束 [W/m²] */
	double   *csfr;                 /* [npatch*cnl] 側壁パッチの面積のうち層 g の側面に接する割合 */
	double   *cside;                /* [cnl*nlam] 層 g が側壁へ当てる拡散放射照度 [W/m²] */
	int       cfree;                /* 1 : 段の間が棚板で仕切られていないか、ベッド + 床・天井の鏡面 (群落の上下面も小矩形として配る) */
	int       ncut;                 /* 群落の中を通る棚・箱・仕切りで割った群落の数 (割る前の枚数。0 : 割っていない) */
	int       npiece;               /* 割ったあとの数 (leafdiv で割る前) */
	int       ntray;                /* そのうち、上下の近くの棚・トレイの縁で割って増えた数 */
	int       traymany;             /* トレイの縁で割ると片が多すぎるので割らなかった */
	int       nsf;                  /* 通路に面したベッドの側面 (cfree なら上下面も) の小矩形の数 */
	cface_t  *csf;                  /* [nsf] */
	double   *csfp;                 /* [npatch*nsf] 側面の放射発散度 1 あたりのパッチの放射照度 */
	double   *csfd;                 /* [nsf*cnl] 同 層への預け入れ [m²] */
	double   *csfm, *csfo;          /* [nsf*nlam] 側面の放射発散度 [W/m²] と 1 つ前の反復の値 */
	int       ncx;                  /* 接するベッドの対の数 */
	cxch_t   *cxs;                  /* [ncx] */
	double   *cxq;                  /* [cnl*nlam] 横の拡散で層へ入る正味の流束 [W/床 m²] */
	double   *cabs;                 /* [nlam] 拡散場が群落内で吸収した放射束 [W] */
	double    carea;                /* 群落の水平断面積 [m²] */
	double   *cnorm_up, *cnorm_dn;  /* [nslab] 正規化前の Σ A_i F_i / A_c (1 が理想) */
	int       cnl;                  /* 層の通し数 = nslab * nlayer (散乱モデルのとき) */
	double   *cgedge;               /* [cnl] 層ごとの、側面の近くの光 / 平均 (canopy_edge。NULL なら 1) */
	double   *cqtop, *cqbot;        /* [nslab*nlam*CANOPY_NQ] cbtop / cbbot の向きごとの内訳 */
	double   *crtop, *crbot;        /* [nslab] 面から出た放射が鏡面の天井 / 床で同じ面へ戻る割合 */
	double   *cxup, *cxdn;          /* [nslab] 上面 / 下面から出た放射が隣のスラブの面へ届く割合 */
	int      *cnup, *cndn;          /* [nslab] 面どうしでやりとりする上 / 下のスラブ (無ければ -1) */
	int       cbeds;                /* 散乱モデルに栽培ベッド (範囲を限った / 並んだスラブ) がある */
	int       cnburied;             /* 群落の高さ範囲に埋没したパッチ数 */
	double    cscat_out;            /* 群落が返した放射束 [W] (診断) */

	/* 診断 */
	double    ff_rowsum_err;        /* 行和 Σ_j F_ij の 1 からの最大偏差 */
	double    ff_recip_err;         /* 相反則 A_i F_ij = A_j F_ji : 合わない分の和 / A_i の最大 */
	int       ff_nblind;            /* 完全に囲まれて何も見えないパッチ数 (行和 = 0) */
	int       ff_npartial;          /* 遮蔽が部分的で標本化に頼ったパッチ対の数 */
	int       niter;
	double    resid;
	double    flux_total;           /* 全光源の放射束 [W] */
	double    ppf_total;            /* 全光源の光量子束 PPF [µmol/s] */
	double    watt_total;           /* 消費電力 (input) を書いた光源の消費電力の和 [W] */
	double    ppf_watt, lm_watt;    /* 同じ光源の PPF [µmol/s] と光束 [lm] (効率の分子) */
	int       nwatt;                /* 消費電力を書いた光源の数 */
	double    absorb_wall;          /* 壁が吸収した放射束 [W] */
	double    absorb_canopy;        /* 群落が吸収した放射束 [W] = 収支の残り */
	double    leafoff_w;            /* leafscatter なしで、葉が返す光を数えると群落の吸収から減る分 [W] の見積もり (warn_leaf_off) */
	double    leafoff_ppf;          /* 同じく光量子 (400-700 nm) [µmol/s] */
	double    spec_cut;             /* specbounce 段の先へ運ばれず消えた放射束 [W] (spec_cut_flux) */
	double    ppf_cut;              /* 同、PPF [µmol/s] */
	double    ppf_wall;             /* 壁が吸収した PPF [µmol/s] */
	double    canopy_abs;           /* 群落が吸収した PPF [µmol/s] */

	FILE     *fplog;
} ppfd_t;

/* ---- プロトタイプ -------------------------------------------------- */

/* utils.c */
int     read_line(FILE *, char *, size_t);
int     tokenize(char *, const char *, char **, int);
int     streq_ci(const char *, const char *);
void    *xmalloc(size_t);
void    *xcalloc(size_t, size_t);
double  cputime(void);
void    plog(ppfd_t *, const char *, ...);

/* vector (utils.c) */
/* ヘッダに置いて展開させる : 遮蔽判定などの最内ループで毎回呼ぶので、別の
   翻訳単位の関数にすると呼び出しだけで計算時間の半分を使う */
static inline vec3_t v_make(double x, double y, double z)
{
	vec3_t v;
	v.x = x;
	v.y = y;
	v.z = z;
	return v;
}

static inline vec3_t v_add(vec3_t a, vec3_t b)
{
	return v_make(a.x + b.x, a.y + b.y, a.z + b.z);
}

static inline vec3_t v_sub(vec3_t a, vec3_t b)
{
	return v_make(a.x - b.x, a.y - b.y, a.z - b.z);
}

static inline vec3_t v_scale(vec3_t a, double s)
{
	return v_make(a.x * s, a.y * s, a.z * s);
}

static inline double v_dot(vec3_t a, vec3_t b)
{
	return (a.x * b.x) + (a.y * b.y) + (a.z * b.z);
}

static inline vec3_t v_cross(vec3_t a, vec3_t b)
{
	return v_make((a.y * b.z) - (a.z * b.y),
	              (a.z * b.x) - (a.x * b.z),
	              (a.x * b.y) - (a.y * b.x));
}

static inline double v_norm(vec3_t a)
{
	return sqrt(v_dot(a, a));
}

static inline vec3_t v_unit(vec3_t a)
{
	const double d = v_norm(a);
	return (d > EPS) ? v_scale(a, 1.0 / d) : v_make(0, 0, 1);
}

/* spectrum.c */
void    spectrum_grid(ppfd_t *);
void    spectrum_builtin(ppfd_t *);
double  interp_table(const double *, const double *, int, double);
void    spec_normalize(double *, int);
double  band_weight(const ppfd_t *, int, double, double);
double  vlambda_at(double);
double  calc_ppfd(const ppfd_t *, const double *);
double  calc_ypfd(const ppfd_t *, const double *);
double  calc_epar(const ppfd_t *, const double *);
double  calc_lux(const ppfd_t *, const double *);
double  calc_bandppf(const ppfd_t *, const double *, double, double);
double  calc_irradiance(const ppfd_t *, const double *);

/* photometry.c */
int     photdist_load(ppfd_t *, const char *, int);
double  photdist_value(const photdist_t *, double, double);
double  photdist_dir(const ppfd_t *, const emitter_t *, vec3_t);
vec3_t  photdist_unmap(const emitter_t *, double, double, double);
double  emit_intensity(const ppfd_t *, const emitter_t *, vec3_t);

/* input_data.c */
int     input_data(FILE *, ppfd_t *);
int      leaf_divide(ppfd_t *, int);
int     find_mat(const ppfd_t *, const char *);
int     find_spec(const ppfd_t *, const char *);

/* canopy.c */
int     canopy_selftest(void);
double  canopy_omega(const ppfd_t *, int);
double  canopy_omega_slab(const ppfd_t *, int, int);
double  canopy_kext(const ppfd_t *, int);
double  canopy_segments(const ppfd_t *, vec3_t, vec3_t, double *);
void    canopy_setup(ppfd_t *);
void    canopy_field(ppfd_t *, int, const double *, double *, double *);
double  canopy_interior(const ppfd_t *, int, int, double, double);
double  canopy_deposit(const ppfd_t *, vec3_t, vec3_t, double, double *, double *);
double  plen_trans(const float *, double);
double  canopy_face_point(const ppfd_t *, int, vec3_t, vec3_t, const strans_t *, int);
/* 壁・遮蔽物から反射して届く光を任意の点で集めるための組 (gather_mean の引数) */
typedef struct {
	const double   *e;              /* [npatch*nlam] パッチの放射照度 */
	const strans_t *str;
	int             nstr;
	const double   *kext;           /* [nlam] */
} walllight_t;
double  canopy_plane_ff_point(const ppfd_t *, vec3_t, vec3_t, const vec3_t *, const int *);
void    canopy_edge(ppfd_t *, const walllight_t *);
void    gather_mean(const ppfd_t *, const double *, vec3_t, vec3_t, const strans_t *, int, const double *, double *);
void    canopy_column(const ppfd_t *, int, double, const double *, const double *, const double *,
                      double *, double *, double *, double *, double *, double *);

/* geometry.c */
void    setup_patch(ppfd_t *);
void    setup_target(ppfd_t *);
double  canopy_path(const ppfd_t *, vec3_t, vec3_t);
int     canopy_may_cross(const ppfd_t *, double, double);
double  fold_z(const ppfd_t *, double);
double  poly_rect_area(const vec3_t *, int, double, double, double, double);
int     canopy_box_intervals(const ppfd_t *, double, double, double, double, double, double,
                             vec3_t, vec3_t, double *, double *, int);
void    canopy_trans(const ppfd_t *, double, double *);
int     occ_blocked(const ppfd_t *, vec3_t, vec3_t);
int     occ_any(const ppfd_t *);
void    occ_bounds(ppfd_t *);
int     occ_blocked_img(const ppfd_t *, vec3_t, vec3_t, const int *);
/*
光線の束に当たりうる遮蔽物の候補 (鏡像の座標は写し終えたもの)。
box = 1 : 軸並行の箱 [org, eu]、0 : 平行四辺形 org + u eu + v ev
*/
#define MAXOCAND 64
typedef struct {
	int     box;
	vec3_t  org, eu, ev;
	vec3_t  N;                      /* eu x ev (正規化しない) */
	double  nn, sn;                 /* |N|^2, |N| */
} ocand_t;
typedef struct {
	int     nc;                     /* 候補の数 (0 : どの光線も遮られない、-1 : 多すぎるので全部を調べる) */
	vec3_t  lo, hi;                 /* 候補全部の外接箱 (余裕つき) */
	ocand_t c[MAXOCAND];
} ocull_t;
int     occ_cull(const ppfd_t *, const vec3_t *, int, const int *, ocull_t *);
int     occ_selftest(void);
int     occ_hit(const ppfd_t *, const ocull_t *, vec3_t, vec3_t, const int *);

/* formfactor.c */
double  ff_point_poly(vec3_t, vec3_t, const vec3_t *, int);
double  ff_patch_poly(const patch_t *, const vec3_t *, int, int, vec3_t, vec3_t);
int     vis_selftest(void);
double  vis_point_patch(const ppfd_t *, vec3_t, vec3_t, const patch_t *, const int *, int *);
double  vis_patch_patch(const ppfd_t *, const patch_t *, const patch_t *, const int *, int *);
int     canopy_pair_samples(const ppfd_t *, const patch_t *, const vec3_t *, vec3_t,
                            const int *, vec3_t *, vec3_t *, double *);
int     canopy_point_samples(const ppfd_t *, vec3_t, vec3_t, const vec3_t *, vec3_t,
                             const int *, vec3_t *, vec3_t *, double *);
void    canopy_plen(const ppfd_t *, int, const vec3_t *, const vec3_t *, const double *, float *);
void    setup_ff(ppfd_t *);

/* direct.c */
void    direct_patch(ppfd_t *);
void    setup_images(ppfd_t *);
void    spec_fit_order(ppfd_t *);
int     has_mirror(const ppfd_t *);
int     spec_at_cap(const ppfd_t *);
int     spec_canopy_fits(const ppfd_t *, double, int);
int     leafscatter_allowed(ppfd_t *);
void    lamp_light(const ppfd_t *, const ppfd_t *, double *);
int     spec_transforms(const ppfd_t *, strans_t *, int);
vec3_t  spec_apply(const ppfd_t *, const strans_t *, vec3_t);
vec3_t  spec_apply_dir(const strans_t *, vec3_t);
int     spec_on_mirror(const ppfd_t *, const strans_t *, const patch_t *);
/* 展開指数 n における軸の座標写像 (箱の長さ L) */
static inline double spec_axis_map(double c, double L, int n)
{
	/* C の % は負数で符号が残るので、奇数判定はそのまま使える */
	return ((n % 2) == 0) ? (c + ((double)n * L)) : (((double)(n + 1) * L) - c);
}
void    direct_point(const ppfd_t *, vec3_t, vec3_t, double *);
void    direct_average(const ppfd_t *, const patch_t *, double *);
void    direct_point_ex(const ppfd_t *, vec3_t, vec3_t, double *, double *, double *, unsigned char *);

/* montecarlo.c */
void    mc_solve(ppfd_t *);

/* radiosity.c */
void    solve_radiosity(ppfd_t *);
void    radiosity_spread(const ppfd_t *, double *);

/* solve.c */
void    solve(ppfd_t *);

/* output.c */
void    output_log(ppfd_t *);
int     output_csv(ppfd_t *);

#endif  /* _PPFD_H_ */
