#!/bin/sh
# ppfd_check.sh — OpenPPFD 検証 (CI 用)
#
# data/sample/ のケースを実行し、解析解と比較する。期待値の導出は
# 各 .ppfd ファイルのコメントを参照。すべて厳密解 (定義または閉形式) で、
# 数値誤差の出どころは形態係数の求積と面光源の分割のみ。
#
# 使い方 : ppfd_check.sh <oppfd 実行ファイル(絶対パス)> [作業ディレクトリ]

set -e

OPPFD="$1"
WORK="${2:-.}"
SRC="$(cd "$(dirname "$0")" && pwd)"

if [ -z "$OPPFD" ]; then
	echo "Usage: ppfd_check.sh <oppfd> [workdir]" >&2
	exit 2
fi

mkdir -p "$WORK"
cp "$SRC"/*.ppfd "$WORK/"
cp "$SRC"/*.ies "$SRC"/*.ldt "$WORK/"
status=0

# 555 nm の光子換算係数 [umol/J] = 555 * 1e-3 / (h c N_A)
KPH555=4.6394372

# run <input.ppfd>
run() {
	(cd "$WORK" && "$OPPFD" -n 2 "$1" > /dev/null)
	grep -q "normal end" "$WORK/ppfd.log"
}

# chk <label> <actual> <expected> <tol> : 相対誤差判定
chk() {
	awk -v a="$2" -v e="$3" -v tol="$4" -v lb="$1" 'BEGIN {
		if ((a == "") || (e == "")) {
			printf "%-28s no value (actual=%s expected=%s) -> NG\n", lb, a, e;
			exit 1
		}
		d = (e == 0) ? (a - e) : ((a - e) / e); ad = (d < 0) ? -d : d;
		printf "%-28s actual=%.7g expected=%.7g -> %s %+.4f%%\n", lb, a, e, (ad <= tol) ? "OK" : "NG", d * 100;
		exit (ad <= tol) ? 0 : 1
	}' || status=1
}

# chkabs <label> <actual> <limit> : |actual| <= limit 判定
chkabs() {
	awk -v a="$2" -v l="$3" -v lb="$1" 'BEGIN {
		if (a == "") {
			printf "%-28s no value -> NG\n", lb;
			exit 1
		}
		aa = (a < 0) ? -a : a;
		printf "%-28s actual=%.4g -> %s (|x| <= %g)\n", lb, a, (aa <= l) ? "OK" : "NG", l;
		exit (aa <= l) ? 0 : 1
	}' || status=1
}

# logval <ラベル> : ppfd.log の "<ラベル> = <値> <単位>" から値を取る
logval() {
	awk -F= -v k="$1" 'index($0, k) == 1 {gsub(/^[ \t]+/, "", $2); split($2, f, " "); print f[1]; exit}' "$WORK/ppfd.log"
}

# cell <map.csv> <ix> <iy> <列番号> : 指定セルの値
cell() {
	awk -F, -v ix="$2" -v iy="$3" -v c="$4" 'NR > 1 && $1 == ix && $2 == iy {print $c; exit}' "$WORK/$1"
}

# trunc : 鏡像の打ち切りで捨てた放射束 [W]。
# logval では使えない ("specular ff :" の行が先に当たり、その行に = が無い)。
trunc() {
	awk -F'truncated flux =' 'NF > 1 {split($2, f, " "); print f[1]; exit}' "$WORK/ppfd.log"
}

# sumval <列番号> : ppfd_summary.csv の 1 行目 (最初の target)
sumval() {
	awk -F, -v c="$1" 'NR == 2 {print $c; exit}' "$WORK/ppfd_summary.csv"
}

# sumrow <面の名前> <列番号> : ppfd_summary.csv の指定の面の値
sumrow() {
	awk -F, -v n="$1" -v c="$2" 'NR > 1 && $1 == n {print $c; exit}' "$WORK/ppfd_summary.csv"
}

# maxdiff <map1.csv> <map2.csv> [1] : PPFD 列の最大相対差。
# 第 3 引数 1 で 2 番目の表の (ix, iy) を入れ替えて比較する (90 度回転の判定用)。
maxdiff() {
	awk -F, -v tr="$3" '
		FNR == NR { if (FNR > 1) a[$1 "," $2] = $5; next }
		FNR > 1 {
			k = (tr == "1") ? ($2 "," $1) : ($1 "," $2)
			if (k in a) {
				d = a[k] - $5; if (d < 0) d = -d
				m = (a[k] > $5) ? a[k] : $5
				if (m > 0 && d / m > x) x = d / m
				n++
			}
		}
		END {if (n) printf "%.3e", x}
	' "$WORK/$1" "$WORK/$2"
}

# warned <説明> <入力> <警告の語> <1 = 出る / 0 = 出ない> : 計算はする
warned() {
	(cd "$WORK" && "$OPPFD" -n 1 "$2" > /dev/null 2> ba.err) || true
	if grep -q "$3" "$WORK/ba.err"; then w=1; else w=0; fi
	if grep -q "normal end" "$WORK/ppfd.log" && [ "$w" = "$4" ]; then
		echo "$1 -> OK"
	else
		echo "$1 -> NG" >&2
		status=1
	fi
}
# refused <説明> <メッセージ> <引数...> : 終了コードが 0 でなく、メッセージが出る
refused() {
	d=$1; m=$2; shift 2
	if (cd "$WORK" && "$OPPFD" "$@" > /dev/null 2> bc.err); then r=0; else r=1; fi
	if [ "$r" = 1 ] && grep -q "$m" "$WORK/bc.err"; then
		echo "$d -> OK"
	else
		echo "$d -> NG" >&2
		status=1
	fi
}

echo "== (a) unit conversion / inverse square law =="
run unit.ppfd
chk "PPF (1W @555nm)"      "$(logval 'PPF (400-700nm)')" "$KPH555" 1e-4
chk "luminous flux (1W)"   "$(logval 'luminous flux')"   683.0     1e-4
chkabs "cavity closure (rho=0)" "$(logval 'closure error')" 1e-6

# 中心セル (ix=iy=10, x=y=0.5) : E = (Phi/pi) h^2/(h^2+r^2)^2, r=0, h=0.5
E0=$(awk -v k="$KPH555" 'BEGIN {h = 0.5; printf "%.9g", (1.0 / (4 * atan2(1, 1) * h * h)) * k}')
chk "PPFD at r=0"          "$(cell ppfd_map_floor.csv 10 10 5)" "$E0" 2e-3
chk "PPFD max = centre"    "$(sumval 7)"                        "$E0" 2e-3

# 斜め方向のセル (ix=15, iy=10) : cos^4 則
E1=$(awk -v k="$KPH555" 'BEGIN {
	pi = 4 * atan2(1, 1); h = 0.5; r = (15 + 0.5) / 21 - 0.5;
	printf "%.9g", (1.0 / pi) * h * h / ((h * h + r * r) ^ 2) * k
}')
chk "PPFD at r=0.238 (cos^4)" "$(cell ppfd_map_floor.csv 15 10 5)" "$E1" 2e-3

# DLI = PPFD_avg * photoperiod * 3600 * 1e-6
DLI=$(awk -v q="$(sumval 5)" 'BEGIN {printf "%.9g", q * 16 * 3600 * 1e-6}')
chk "DLI arithmetic"       "$(sumval 10)" "$DLI" 1e-5

echo
echo "== (b) closed cavity energy balance =="
run cavity.ppfd
chk "absorbed by walls (rho=0.9)" "$(logval 'absorbed by walls')" 1.0 5e-3
# 一様反射率なら壁面の平均入射放射照度 = Phi / (A_tot (1 - rho))
chk "mean wall irradiance"        "$(logval 'mean wall irrad.')" \
	"$(awk 'BEGIN {printf "%.9g", 1.0 / (3.24 * 0.1)}')" 5e-3
# 反射率 0 の変種 : 直接光ソルバー単体の収支
sed 's/gray 0.90*/gray 0.0/' "$SRC/cavity.ppfd" > "$WORK/cavity_black.ppfd"
run cavity_black.ppfd
chk "absorbed by walls (rho=0)"   "$(logval 'absorbed by walls')" 1.0 5e-3

echo
echo "== (c) Beer-Lambert canopy extinction =="
grep -v '^canopy' "$SRC/canopy.ppfd" > "$WORK/canopy_none.ppfd"
sed 's/^canopy = 0.8 0.4 2.0 0.5/canopy = 0.8 0.4 2.0 1.0/' "$SRC/canopy.ppfd" > "$WORK/canopy_g1.ppfd"

run canopy_none.ppfd
Q0=$(cell ppfd_map_below.csv 10 10 5)
# 群落なしの絶対値も解析解と比較 (h = 1.0 - 0.2 = 0.8)
E2=$(awk -v k="$KPH555" 'BEGIN {h = 0.8; printf "%.9g", (1.0 / (4 * atan2(1, 1) * h * h)) * k}')
chk "no canopy, PPFD at r=0" "$Q0" "$E2" 2e-3

run canopy.ppfd
Q1=$(cell ppfd_map_below.csv 10 10 5)
chk "transmittance G=0.5 LAI=2" "$(awk -v a="$Q1" -v b="$Q0" 'BEGIN {printf "%.9g", a / b}')" \
	"$(awk 'BEGIN {printf "%.9g", exp(-1.0)}')" 1e-2

run canopy_g1.ppfd
Q2=$(cell ppfd_map_below.csv 10 10 5)
chk "transmittance G=1.0 LAI=2" "$(awk -v a="$Q2" -v b="$Q0" 'BEGIN {printf "%.9g", a / b}')" \
	"$(awk 'BEGIN {printf "%.9g", exp(-2.0)}')" 1e-2

echo
echo "== (d) Lambertian rectangular panel, on-axis =="
run panel.ppfd
# E = Phi * F / A_s,  F = 4 * F_corner(X = a/h, Y = b/h)  (a,b = 半幅)
E3=$(awk -v k="$KPH555" 'BEGIN {
	pi = 4 * atan2(1, 1); a = 0.2; b = 0.15; h = 0.5; As = (2 * a) * (2 * b);
	X = a / h; Y = b / h; sx = sqrt(1 + X * X); sy = sqrt(1 + Y * Y);
	F = 4 * (X / sx * atan2(Y / sx, 1) + Y / sy * atan2(X / sy, 1)) / (2 * pi);
	printf "%.9g", (F / As) * k
}')
chk "panel PPFD on axis"   "$(cell ppfd_map_floor.csv 10 10 5)" "$E3" 1e-2

echo
echo "== (e) McCree action spectrum normalisation =="
# 625 nm は組み込み作用曲線の正規化点なので YPFD == PPFD (曲線の値によらない)
sed 's/mono 555/mono 625/' "$SRC/unit.ppfd" > "$WORK/unit625.ppfd"
run unit625.ppfd
chk "YPFD/PPFD at 625nm"   "$(awk -v y="$(cell ppfd_map_floor.csv 10 10 6)" -v q="$(cell ppfd_map_floor.csv 10 10 5)" \
	'BEGIN {printf "%.9g", y / q}')" 1.0 5e-3

echo
echo "== (f) plant factory rack (smoke) =="
run rack.ppfd
RTOP=$(sumval 5)
RBASE=$(awk -F, 'NR == 3 {print $5}' "$WORK/ppfd_summary.csv")
FRTOP=$(sumval 15)
FRBASE=$(awk -F, 'NR == 3 {print $15}' "$WORK/ppfd_summary.csv")
awk -v t="$RTOP" -v b="$RBASE" -v ft="$FRTOP" -v fb="$FRBASE" 'BEGIN {
	printf "%-28s canopy top=%.4g  base=%.4g umol/m2/s\n", "rack PPFD", t, b;
	printf "%-28s canopy top=%.4g  base=%.4g\n", "rack R:FR", ft, fb;
	ok = (b < t) && (fb < ft) && (t > 0);
	printf "%-28s -> %s (PPFD and R:FR must fall through the canopy)\n", "rack monotonicity", ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

echo
echo "== (g) photometric distribution files (IES LM-63 / EULUMDAT) =="
# 配光ファイルは形だけを与え、放射束は入力ファイルの W 欄から取る。
# したがって配光によらず PPF は保存される。
run photometry.ppfd
chk "IES flux conservation"   "$(logval 'PPF (400-700nm)')" "$KPH555" 1e-4
# 等方配光 : E = Phi/(4 pi h^2), h = 0.5  ("iso" オプションと同じ)
EI=$(awk -v k="$KPH555" 'BEGIN {h = 0.5; printf "%.9g", k / (16 * atan2(1, 1) * h * h)}')
chk "IES isotropic at r=0"    "$(cell ppfd_map_floor.csv 10 10 5)" "$EI" 2e-3
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_ies_iso.csv"

# Lambert 配光 (1 deg 刻みの表) : "beam 1" の解析解と一致する
sed 's/ies iso\.ies/ies lambert.ies/' "$SRC/photometry.ppfd" > "$WORK/phot_lambert.ppfd"
run phot_lambert.ppfd
chk "IES Lambertian at r=0"   "$(cell ppfd_map_floor.csv 10 10 5)" "$E0" 2e-3

# 同じ配光を EULUMDAT (Isym=1) で書いたもの : IES と一致するはず
sed 's/ies iso\.ies/ldt iso.ldt/' "$SRC/photometry.ppfd" > "$WORK/phot_ldt.ppfd"
run phot_ldt.ppfd
chkabs "EULUMDAT == IES (iso)"  "$(maxdiff map_ies_iso.csv ppfd_map_floor.csv)" 1e-6

# 非対称配光 I ~ cos(gamma) (1 + 0.6 sin(gamma) cos 2C) : IES (C 面 0-90 の
# 4 分の 1 対称) と EULUMDAT (Isym=4) の一致、C=0 が +x であること、
# rot 90 で床面分布が転置されること、放射束が保存されること。
sed 's/ies iso\.ies/ies asym.ies/' "$SRC/photometry.ppfd" > "$WORK/phot_asym.ppfd"
run phot_asym.ppfd
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_asym.csv"
# 中心から等距離の 2 セル (+x 方向と +y 方向) の比 = (1 + 0.6 s)/(1 - 0.6 s)
chk "asym C=0 (+x) vs C=90"   "$(awk -v a="$(cell map_asym.csv 20 10 5)" -v b="$(cell map_asym.csv 10 20 5)" \
	'BEGIN {printf "%.9g", a / b}')" \
	"$(awk 'BEGIN {r = 20.5 / 21 - 0.5; s = r / sqrt((r * r) + 0.25);
		printf "%.9g", (1 + 0.6 * s) / (1 - 0.6 * s)}')" 2e-3
# 配光ファイルの正規化 (∫ I dOmega = 1) が厳密でなければ収支がずれる
chkabs "IES closure (normalise)" "$(logval 'closure error')" 1e-6
sed 's/ies iso\.ies/ldt asym.ldt/' "$SRC/photometry.ppfd" > "$WORK/phot_asym_ldt.ppfd"
run phot_asym_ldt.ppfd
chkabs "EULUMDAT == IES (asym)"  "$(maxdiff map_asym.csv ppfd_map_floor.csv)" 1e-6
sed 's/ies iso\.ies/ies asym.ies rot 90/' "$SRC/photometry.ppfd" > "$WORK/phot_rot.ppfd"
run phot_rot.ppfd
chkabs "rot 90 transposes map"   "$(maxdiff map_asym.csv ppfd_map_floor.csv 1)" 1e-6

# IES の水平角が 90..270 なら 90-270 の面について左右対称 (LM-63)。同じ配光を
# 0..360 で書いたものと一致する (以前は 0..90 と 270..360 を埋めず左右で 1.88 / 2.22
# に割れていた)。90..270 以外で 0 から始まらない水平角は読めないものとして弾く
sed 's/ies iso\.ies/ies sym360.ies/' "$SRC/photometry.ppfd" > "$WORK/phot_sym360.ppfd"
run phot_sym360.ppfd
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_sym360.csv"
sed 's/ies iso\.ies/ies sym90.ies/' "$SRC/photometry.ppfd" > "$WORK/phot_sym90.ppfd"
run phot_sym90.ppfd
chkabs "IES 90-270 == 0-360"  "$(maxdiff map_sym360.csv ppfd_map_floor.csv)" 1e-6
sed 's/^90 100 110 /45 100 110 /' "$SRC/sym90.ies" > "$WORK/symbad.ies"
sed 's/ies iso\.ies/ies symbad.ies/' "$SRC/photometry.ppfd" > "$WORK/phot_symbad.ppfd"
if (cd "$WORK" && "$OPPFD" phot_symbad.ppfd > /dev/null 2>&1); then
	echo "IES odd horizontal angles rejected -> NG (accepted)" >&2
	status=1
else
	echo "IES odd horizontal angles rejected -> OK"
fi

# カタログ値 (PPF [umol/s] / 光束 [lm]) からの放射束換算。
# 555 nm 単色なら lumens 683 がちょうど 1 W。
sed 's/input 1\.0/input 1.0 ppf 10/' "$SRC/unit.ppfd" > "$WORK/unit_ppf.ppfd"
run unit_ppf.ppfd
chk "flux from ppf"        "$(logval 'PPF (400-700nm)')" 10.0 1e-6
sed 's/input 1\.0/input 1.0 lumens 683/' "$SRC/unit.ppfd" > "$WORK/unit_lm.ppfd"
run unit_lm.ppfd
chk "flux from lumens"     "$(logval 'radiant flux')" 1.0 1e-6

echo
echo "== (h) occluders (shelves / baffles) =="
# (h-1) 断面いっぱいの棚板で 2 室に仕切る : 下室は真っ暗、収支は閉じたまま
run shelf.ppfd
chk "shelf: absorbed by walls"  "$(logval 'absorbed by walls')" 1.0 1e-4
# 全パッチ面積 8 m2 (チャンバ 6 + 棚板の表裏 2)、rho = 0.8
chk "shelf: mean irradiance"    "$(logval 'mean wall irrad.')" \
	"$(awk 'BEGIN {printf "%.9g", 1.0 / (0.2 * 8.0)}')" 1e-4
chkabs "shelf: sealed (lower=0)" "$(awk -F, 'NR == 3 {print $7}' "$WORK/ppfd_summary.csv")" 0
# 遮蔽が完全に 2 値なので形態係数は厳密なまま (標本化に落ちた対が 0)
chkabs "shelf: exact visibility" \
	"$(awk -F'=' '/partially shadowed/ {split($2, f, ","); print f[1]}' "$WORK/ppfd.log")" 0
chkabs "shelf: ff row sum"      "$(awk -F'=' '/row sum error/ {split($2, f, ","); print f[1]}' "$WORK/ppfd.log")" 1e-6

# (h-2) 点光源 + 小さな板の本影 : 影の中は厳密に 0、影の外は逆二乗則
run shadow.ppfd
chkabs "shadow: umbra is dark"  "$(cell ppfd_map_floor.csv 5 5 5)" 0
# 影の外のセル (ix=0, iy=5) : E = (Phi/pi) h^2/(h^2+r^2)^2, h=0.9, r=0.4545455
E4=$(awk -v k="$KPH555" 'BEGIN {
	pi = 4 * atan2(1, 1); h = 0.9; r = 0.5 - 0.5 / 11;
	printf "%.9g", (1.0 / pi) * h * h / ((h * h + r * r) ^ 2) * k
}')
chk "shadow: lit cell"          "$(cell ppfd_map_floor.csv 0 5 5)" "$E4" 2e-3
# 影に隠れた分は板が吸収するので収支は閉じる (影の境界の求積誤差だけ残る)
chkabs "shadow: closure"        "$(logval 'closure error')" 1e-3

# (h-3) 2 段ラック : 棚板で仕切った段どうしは完全に独立になる。
# 下段の LED を消しても上段の分布は 1 ビットも変わらず、下段は真っ暗になる。
run rack2.ppfd
cp "$WORK/ppfd_map_tier2.csv" "$WORK/map_tier2.csv"
awk -F, 'NR == 3 {printf "%-28s tier1 (lower, with LEDs) = %.4g umol/m2/s -> %s\n", \
	"rack2 lower tier lit", $5, ($5 > 0) ? "OK" : "NG"; exit ($5 > 0) ? 0 : 1}' \
	"$WORK/ppfd_summary.csv" || status=1
sed '/^array = 0.1 0.15 0.40/d' "$SRC/rack2.ppfd" > "$WORK/rack2_top.ppfd"
run rack2_top.ppfd
chkabs "rack2: tiers independent" "$(maxdiff map_tier2.csv ppfd_map_tier2.csv)" 1e-6
chkabs "rack2: lower tier dark"   "$(awk -F, 'NR == 3 {print $7}' "$WORK/ppfd_summary.csv")" 0

echo
echo "== (i) canopy column (conservation, symmetry, exact albedo) =="
# 幾何にも入力にも依存しない性質。macOS (Apple Silicon) だけ FMA の
# 有無で結果が変わった実例があるので、この種の恒等式は 3 OS で常時縛る。
if "$OPPFD" --selftest > "$WORK/selftest.log" 2>&1; then
	awk 'END {printf "%-28s -> OK (%s)\n", "canopy column self test", $0}' "$WORK/selftest.log"
else
	echo "canopy column self test         -> NG" >&2
	grep -- '-> NG' "$WORK/selftest.log" >&2 || true
	status=1
fi
# 遮蔽の枝刈り : 当たるものを落とすと影が黙って消える
if grep -q '^occlusion : .*-> OK' "$WORK/selftest.log"; then
	echo "occlusion culling self test  -> OK (culled == exhaustive)"
else
	echo "occlusion culling self test  -> NG" >&2
	status=1
fi

echo
echo "== (j) canopy scattering returned to the cavity =="
# (j-1) omega = 0 なら散乱は無いので、leafscatter = on でも出力がビット一致する
sed 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/canopy.ppfd" > "$WORK/scat0.ppfd"
run canopy.ppfd
cp "$WORK/ppfd_map_below.csv" "$WORK/map_noscat.csv"
run scat0.ppfd
chkabs "scatter: omega=0 identical" "$(maxdiff map_noscat.csv ppfd_map_below.csv)" 0

# (j-2) 散乱を戻すと群落の吸収は残差ではなく実計算になるので、収支が独立に閉じる
sed -e 's/^material = blackleaf gray 0.0 0.0/material = blackleaf gray 0.25 0.25/' \
    -e 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/canopy.ppfd" > "$WORK/scat_w.ppfd"
run scat_w.ppfd
chkabs "scatter: closure (omega=0.5)" "$(logval 'closure error')" 1e-5
# 戻した散乱光は正でなければならない
awk -v s="$(logval 'canopy scattered')" 'BEGIN {
	printf "%-28s actual=%.4g -> %s (must be > 0)\n", "scatter: flux returned", s, (s > 0) ? "OK" : "NG";
	exit (s > 0) ? 0 : 1}' || status=1

# (j-3) omega = 1 (無吸収葉) なら群落は 1 光子も吸収しない (構造的に厳密)
sed -e 's/^material = blackleaf gray 0.0 0.0/material = blackleaf gray 0.5 0.5/' \
    -e 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/canopy.ppfd" > "$WORK/scat_w1.ppfd"
run scat_w1.ppfd
chkabs "scatter: omega=1 no capture" "$(logval 'absorbed by canopy')" 0
chk "scatter: omega=1 walls take all" "$(logval 'absorbed by walls')" 1.0 2e-3

echo
echo "== (k) specular walls (mirror-image method) =="
run mirror.ppfd
# E = Phi/(4 pi) (1/d1^2 + rho_s/d2^2), d1 = 0.5, d2 = 1.0, rho_s = 0.8
EM=$(awk -v k="$KPH555" 'BEGIN {pi = 4 * atan2(1, 1); printf "%.9g", (1 / (4 * pi)) * ((1 / 0.25) + 0.8) * k}')
chk "mirror: direct + image"    "$(cell ppfd_map_mid.csv 10 10 5)" "$EM" 2e-3
# 鏡面が 1 面なら鏡像は自分自身の面で折り返さないので打ち切り誤差が無い
chkabs "mirror: no truncation"  "$(trunc)" 0
# 鏡面成分は鏡像が運ぶので、壁が吸収するのは (1 - rho_d - rho_s)。収支は閉じる
chkabs "mirror: closure"        "$(logval 'closure error')" 1e-6
chk "mirror: walls take all"    "$(logval 'absorbed by walls')" 1.0 1e-6
# 鏡面反射率を 0 にすると鏡像が消え、直接光だけの解析解に戻る
sed 's/^material = mirror gray 0.0 specular 0.8/material = mirror gray 0.0 specular 0.0/' \
	"$SRC/mirror.ppfd" > "$WORK/mirror_off.ppfd"
run mirror_off.ppfd
E5=$(awk -v k="$KPH555" 'BEGIN {pi = 4 * atan2(1, 1); printf "%.9g", k / (4 * pi * 0.25)}')
chk "mirror: rho_s=0 direct only" "$(cell ppfd_map_mid.csv 10 10 5)" "$E5" 2e-3

echo
echo "== (l) specular + diffuse interreflection (extended form factors) =="
# 拡散床の放射が鏡面天井で正反射して戻る経路 (拡張形態係数)。
# これが無いと rho_s x (鏡面壁への拡散入射) が消え、収支が数 % 破れる。
run mirror2.ppfd
cp "$WORK/ppfd_map_mid.csv" "$WORK/map_spec.csv"
chkabs "specdiff: closure (rho_s=1)" "$(logval 'closure error')" 1e-5
chkabs "specdiff: no truncation"     "$(trunc)" 0
# 二重箱等価 : 完全鏡面の折り返し = 鏡映した幾何 (鏡面コードを通らない参照解)
run mirror2ref.ppfd
chkabs "specdiff: folded equivalence" "$(maxdiff map_spec.csv ppfd_map_mid.csv)" 1e-6
# 部分鏡面 (rho_s = 0.8) でも収支が閉じる (修正前は -7.7% 破れていた)
sed 's/specular 1.0/specular 0.8/' "$SRC/mirror2.ppfd" > "$WORK/mirror2p.ppfd"
run mirror2p.ppfd
chkabs "specdiff: closure (rho_s=.8)" "$(logval 'closure error')" 1e-5
# 非物理な材料 (rho_d + rho_s > 1) は入力段で弾かれる
sed 's/^material = white  gray 0.6/material = white  gray 0.6 specular 0.5/' \
	"$SRC/mirror2.ppfd" > "$WORK/mirror2bad.ppfd"
if (cd "$WORK" && "$OPPFD" mirror2bad.ppfd > /dev/null 2>&1); then
	echo "specdiff: rho_d+rho_s>1 rejected -> NG (accepted invalid material)" >&2
	status=1
else
	echo "specdiff: rho_d+rho_s>1 rejected -> OK"
fi

echo
echo "== (m) specular side wall + canopy =="
# 側壁の鏡映は z を保つので群落スラブ (z だけで決まる) は鏡映で不変。
# 折り返した経路の z プロファイル = 鏡像への直線の z プロファイルとなり、
# 群落減衰は直線評価のまま厳密。完全鏡面 (rho_s=1) の側壁は
# 「x 方向に 2 倍にした幾何 + 光源の鏡像」と厳密に等価。
run mirror3.ppfd
cp "$WORK/ppfd_map_mid.csv" "$WORK/map_m3.csv"
M3AVG=$(sumval 5)
run mirror3ref.ppfd
chkabs "speccan: folded equivalence" "$(maxdiff map_m3.csv ppfd_map_mid.csv)" 1e-6
# 鏡を外すと床の平均 PPFD は下がる (鏡像の寄与の符号判定)
sed 's/specular 1.0/specular 0.0/' "$SRC/mirror3.ppfd" > "$WORK/mirror3off.ppfd"
run mirror3off.ppfd
awk -v m="$M3AVG" -v o="$(sumval 5)" 'BEGIN {
	printf "%-28s mirror=%.6g  off=%.6g -> %s (mirror must add light)\n", \
		"speccan: mirror adds PPFD", m, o, (m > o) ? "OK" : "NG";
	exit (m > o) ? 0 : 1
}' || status=1
# 側壁の鏡面は leafscatter と併用できる (検証 (v))。収支が閉じること
sed 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/mirror3.ppfd" > "$WORK/mirror3ls.ppfd"
run mirror3ls.ppfd
chkabs "speccan: +leafscatter closure" "$(logval 'closure error')" 1e-5

echo
echo "== (n) specular ceiling + canopy (folded path attenuation) =="
# z の鏡映は群落スラブを動かすので、鏡像への直線をそのまま測ると誤る。
# 鏡像への直線は箱型ビリヤードの展開なので、実経路の z は周期 2Lz の
# 三角波で厳密に得られる (canopy_path)。ztop = Lz にしてあるので効果は
# 最大 : この折り返しを落とすと下の等価判定が 8.2e-2 まで悪化する。
#
# (1) 直接光だけの解析解。壁をすべて黒にし測定面を 1 セル (中心 0.5,0.5) に
#     すると、残るのは実光源 (z=0.75) と鏡像 (z=1.25) の 2 本だけ :
#       E = Phi/(4 pi) * [ 1/0.70^2 * exp(-k*0.25) + 1/1.20^2 * exp(-k*0.75) ]
#     鏡像側の経路長 0.75 が折り返しの値 (素の直線評価なら 0.50)。
#     k = G * a * sqrt(1-omega) = 0.5 * (1.0/0.5) * sqrt(0.8) = 0.8944272
#     PPFD = E * 4.6394372 = 0.7335746 umol/m2/s
sed -e 's/^wall = zmin white/wall = zmin black/' \
    -e 's/^target      = base 0.05 12 6/target      = base 0.05 1 1/' \
	"$SRC/mirror4.ppfd" > "$WORK/mirror4d.ppfd"
run mirror4d.ppfd
chk "speccan-z: folded direct" "$(sumval 5)" 0.7335746 1e-6
# (2) 完全鏡面の天井は「z 方向に 2 倍にした幾何 + 光源の鏡像」と厳密に等価。
#     群落は自分の鏡像と合体して 1 枚のスラブになる (LAI は厚みに比例)。
run mirror4.ppfd
cp "$WORK/ppfd_map_base.csv" "$WORK/map_m4.csv"
M4AVG=$(sumval 5)
run mirror4ref.ppfd
chkabs "speccan-z: folded equivalence" "$(maxdiff map_m4.csv ppfd_map_base.csv)" 1e-6
# (3) 鏡を外すと床の平均 PPFD は下がる (鏡像の寄与の符号判定)
sed 's/specular 1.0/specular 0.0/' "$SRC/mirror4.ppfd" > "$WORK/mirror4off.ppfd"
run mirror4off.ppfd
awk -v m="$M4AVG" -v o="$(sumval 5)" 'BEGIN {
	printf "%-28s mirror=%.6g  off=%.6g -> %s (mirror must add light)\n", \
		"speccan-z: mirror adds PPFD", m, o, (m > o) ? "OK" : "NG";
	exit (m > o) ? 0 : 1
}' || status=1
# 散乱の還流だけは鏡像経路ぶんの層への預け入れが要るので、まだ弾かれる
# 鏡面の天井 + leafscatter (検証 (x))。群落の上面が鏡面の天井に乗る配置で収支が閉じる
sed 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/mirror4.ppfd" > "$WORK/mirror4ls.ppfd"
run mirror4ls.ppfd
chkabs "speccan-z: +leafscatter closure" "$(logval 'closure error')" 1e-6

echo
echo "== (o) stacked canopy slabs (multi-tier racks) =="
# canopy 行を複数書くと段ごとに群落を置ける。減衰は段ごとの寄与の和
#   tau = Σ_j G_j a_j s_j
# になり、鉛直光線 (s_j = 各段の厚み) では Σ_j G_j LAI_j に一致する。
grep -v '^canopy' "$SRC/canopy2.ppfd" > "$WORK/canopy2_none.ppfd"
run canopy2_none.ppfd
C0=$(cell ppfd_map_below.csv 10 10 5)
C1=$(cell ppfd_map_below.csv 15 10 5)
run canopy2.ppfd
# 中心セル : tau = 0.5*1.5 + 1.0*0.8 = 1.55
chk "stacked: vertical transmit" \
	"$(awk -v a="$(cell ppfd_map_below.csv 10 10 5)" -v b="$C0" 'BEGIN {printf "%.9g", a / b}')" \
	"$(awk 'BEGIN {printf "%.9g", exp(-1.55)}')" 1e-3
# 斜めセル : どちらの段も経路長が 1/cos(theta) 倍になる
chk "stacked: oblique transmit" \
	"$(awk -v a="$(cell ppfd_map_below.csv 15 10 5)" -v b="$C1" 'BEGIN {printf "%.9g", a / b}')" \
	"$(awk 'BEGIN {h = 0.8; r = 15.5 / 21 - 0.5; printf "%.9g", exp(-1.55 * sqrt(h * h + r * r) / h)}')" 1e-3
# 1 枚のスラブを 2 枚に割っても (葉面積密度が同じなら) 結果は変わらない。
# rack.ppfd は白壁 (rho = 0.9) + 実測相当の葉なので、直接光だけでなく
# パッチ間の群落透過率 (plen) と相互反射を通した経路も一緒に縛れる。
run rack.ppfd
cp "$WORK/ppfd_map_canopybase.csv" "$WORK/map_r1.csv"
sed 's/^canopy = 0.25 0.05 3.0 0.5 leaf/canopy = 0.25 0.15 1.5 0.5 leaf\ncanopy = 0.15 0.05 1.5 0.5 leaf/' \
	"$SRC/rack.ppfd" > "$WORK/rack_split.ppfd"
run rack_split.ppfd
chkabs "stacked: split == single" "$(maxdiff map_r1.csv ppfd_map_canopybase.csv)" 1e-12
# 重なったスラブは同じ葉を二重に数えるので入力段で弾かれる
sed 's/^canopy = 0.5 0.3 0.8 1.0 blackleaf/canopy = 0.8 0.3 0.8 1.0 blackleaf/' \
	"$SRC/canopy2.ppfd" > "$WORK/canopy2ov.ppfd"
if (cd "$WORK" && "$OPPFD" canopy2ov.ppfd > /dev/null 2>&1); then
	echo "stacked: overlap rejected -> NG (accepted overlapping slabs)" >&2
	status=1
else
	echo "stacked: overlap rejected -> OK"
fi
# 段ごとに違う葉材料は経路長を 1 個にまとめられないので弾かれる
sed -e 's/^material = black     gray 0.0/material = black     gray 0.0\nmaterial = greenleaf gray 0.1 0.1/' \
    -e 's/^canopy = 0.5 0.3 0.8 1.0 blackleaf/canopy = 0.5 0.3 0.8 1.0 greenleaf/' \
	"$SRC/canopy2.ppfd" > "$WORK/canopy2mat.ppfd"
if (cd "$WORK" && "$OPPFD" canopy2mat.ppfd > /dev/null 2>&1); then
	echo "stacked: mixed leaf rejected -> NG (accepted two leaf materials)" >&2
	status=1
else
	echo "stacked: mixed leaf rejected -> OK"
fi
# 棚板の無い複数スラブ + leafscatter : 向かい合う面どうしで拡散光をやりとりする (検証 (y))。
# 黒い壁でも反射の反復が回る (スラブどうしのやりとりを収束判定に入れてある)
sed 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/canopy2.ppfd" > "$WORK/canopy2ls.ppfd"
run canopy2ls.ppfd
chkabs "stacked: +leafscatter closure" "$(logval 'closure error')" 1e-6

echo
echo "== (p) two specular faces (commuting mirrors) =="
# 直交する面の鏡映は可換 (M_zmax M_xmax = M_xmax M_zmax) なので、折り返した
# 面の並びで鏡像を数えると角の鏡像を 2 回数えてしまう。軸ごとの展開指数で
# 数えるとこれが起きない。壁を黒くした変種で直接光の解析解と比べる :
#   鏡像は 3 個 (1.5,0.5,0.5) (0.5,0.5,1.5) (1.5,0.5,1.5)
#   E = Phi/(4 pi) Σ cos/d^2 -> PPFD = 2.7155297 umol/m2/s
# 面の並びで数えると角が 2 回入って 2.8170250 (+3.7%) になる。
sed -e 's/^wall = ymin white/wall = ymin black/' \
    -e 's/^target      = s 0.1 12 6/target      = s 0.1 1 1/' \
	"$SRC/mirror5.ppfd" > "$WORK/mirror5d.ppfd"
run mirror5d.ppfd
chk "twomirror: 3 images" "$(sumval 5)" 2.7155297 1e-6
# 反対側の面が黒なので 3 段目の経路は消える = 打ち切り誤差は厳密に 0
chkabs "twomirror: no truncation" "$(trunc)" 0
# 鏡面成分は鏡像が運ぶので、拡散壁を戻しても収支は閉じる
run mirror5.ppfd
chkabs "twomirror: closure" "$(logval 'closure error')" 1e-6
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m5.csv"
# 完全鏡面の 2 面 = x と z の両方で 2 倍にした幾何 (角の変換も 1 対 1)
run mirror5ref.ppfd
chkabs "twomirror: folded equivalence" "$(maxdiff map_m5.csv ppfd_map_s.csv)" 1e-6

echo
echo "== (q) specular walls + occluders (folded shadow test) =="
# 鏡像への直線は箱型ビリヤードの展開なので、実経路は展開空間に並んだ
# チャンバの複製を順に通る。遮蔽判定は「通りうる複製それぞれにある棚板の
# 鏡像」と照合すれば厳密になる (occ_blocked_img)。mirror6.ppfd の板は
# 反射光の 1 本目の脚だけを遮り、鏡像への直線は実在の板に当たらないので、
# 素の直線判定では影が消える (+18.7%)。
# (1) 板と床を黒くした変種 : 残るのは実光源の 1 本だけ
sed -e 's/^wall = zmin white/wall = zmin black/' -e 's/ white div 4 4/ black div 4 4/' \
    -e 's/^target      = s 0.1 12 6/target      = s 0.1 1 1/' \
	"$SRC/mirror6.ppfd" > "$WORK/mirror6d.ppfd"
run mirror6d.ppfd
chk "specocc: reflected leg shadowed" "$(sumval 5)" 0.5267227 1e-6
# (2) 板にも拡散反射させて収支と二重箱等価 (板の鏡像を実在の 2 枚目として置く)。
# 遮蔽物があるときの収支は影の境界の求積で 1e-4 台が下限 (形態係数の問題ではない)
run mirror6.ppfd
chkabs "specocc: closure" "$(logval 'closure error')" 1e-3
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m6.csv"
run mirror6ref.ppfd
chkabs "specocc: folded equivalence" "$(maxdiff map_m6.csv ppfd_map_s.csv)" 1e-6
# (3) 鏡面 2 面 (xmax, zmax) + 板 : 角の鏡像への直線は 4 つの複製を通るので、
# 参照解は 2 x 1 x 2 の箱に板 4 枚。mirror5 / mirror5ref に板を足して作る。
# 板の高さ 0.61 はかすめにくい配置として選んだもの。下の 0.57 の判定も参照。
sed 's/^wall = zmax mirror/wall = zmax mirror\noccluder = plate 0.7 0.9 0.3 0.7 0.61 0.61 white div 4 4/' \
	"$SRC/mirror5.ppfd" > "$WORK/mirror5o.ppfd"
sed 's/^wall = ymin white/wall = ymin white\noccluder = p00 0.7 0.9 0.3 0.7 0.61 0.61 white div 4 4\noccluder = p10 1.1 1.3 0.3 0.7 0.61 0.61 white div 4 4\noccluder = p01 0.7 0.9 0.3 0.7 1.39 1.39 white div 4 4\noccluder = p11 1.1 1.3 0.3 0.7 1.39 1.39 white div 4 4/' \
	"$SRC/mirror5ref.ppfd" > "$WORK/mirror5oref.ppfd"
run mirror5o.ppfd
chkabs "specocc2: closure" "$(logval 'closure error')" 1e-3
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m5o.csv"
run mirror5oref.ppfd
chkabs "specocc2: folded equivalence" "$(maxdiff map_m5o.csv ppfd_map_s.csv)" 1e-6
# 板の高さ 0.57 : 直接光の影の境界判定を「5% 内側の 4 隅 + 中心」の 5 点
# (有理数の位置) でしていたころは、判定点からの光線が t = 0.4 でちょうど板の辺
# y = 0.3 に乗り、参照解の鏡映の複製どうしで細分の有無が割れて 3.5e-5 ずれた。
# 判定を粗い求積の Gauss 点 (√(3/5) を含む無理数の位置) で行うようにしてから 0。
sed 's/ 0\.61 0\.61 / 0.57 0.57 /' "$WORK/mirror5o.ppfd" > "$WORK/mirror5g.ppfd"
sed 's/ 0\.61 0\.61 / 0.57 0.57 /g; s/ 1\.39 1\.39 / 1.43 1.43 /g' "$WORK/mirror5oref.ppfd" > "$WORK/mirror5gref.ppfd"
run mirror5g.ppfd
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m5g.csv"
run mirror5gref.ppfd
chkabs "specocc2: grazing height 0.57" "$(maxdiff map_m5g.csv ppfd_map_s.csv)" 1e-6

echo
echo "== (r) tilted panels (arbitrary parallelogram plates) =="
# tiltpanel.ppfd : 45 度傾けた黒い板。床の 3 点の直接光 (壁も黒なので間接光なし)
run tiltpanel.ppfd
# a : 光線が板の中心を貫く -> 厳密に 0
chkabs "panel: shadowed point" "$(sumval 5)" 0
# b : 光線は板の外接箱を通り抜けるが板の平面とは板の外で交わる -> 遮られない。
#     箱として扱う実装ならここが 0 になる
chk "panel: through bounding box" "$(awk -F, 'NR == 3 {print $5; exit}' "$WORK/ppfd_summary.csv")" 0.4127722 1e-6
chk "panel: clear point" "$(awk -F, 'NR == 4 {print $5; exit}' "$WORK/ppfd_summary.csv")" 0.5267227 1e-6
# 白い壁 (rho 0.5) と白い板 : 閉キャビティの収支。遮蔽物の影の境界は可視率の
# 標本化なので 1e-3 台が下限 (同じ位置の軸並行の板でも同じ桁 : 3.7e-4)
sed -e 's/^wall = all black/wall = all white/' -e 's/ black div 4 4/ white div 4 4/' \
    -e 's/^material = white gray 0.8/material = white gray 0.5/' \
    -e '/^target/d' -e 's/^photoperiod/target = floor 0.1 12 12\nphotoperiod/' \
	"$SRC/tiltpanel.ppfd" > "$WORK/panelw.ppfd"
run panelw.ppfd
chkabs "panel: closure (rho 0.5)" "$(logval 'closure error')" 2e-3
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_pw.csv"
# 板を x = y で鏡映すると (光源も箱も x = y について対称) 床の分布は転置になる
sed 's/^panel = tilt 0.3 0.3 0.4  0.5 0.3 0.6  0.3 0.7 0.4/panel = tilt 0.3 0.3 0.4  0.3 0.5 0.6  0.7 0.3 0.4/' \
	"$WORK/panelw.ppfd" > "$WORK/panelwt.ppfd"
run panelwt.ppfd
chkabs "panel: x=y mirror -> transpose" "$(maxdiff map_pw.csv ppfd_map_floor.csv 1)" 1e-9
# 水平な panel は厚さ 0 の occluder と同じ (mirror6.ppfd の板を置き換え。鏡面の
# 折り返し判定 occ_blocked_img の板の側も通る)
run mirror6.ppfd
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m6b.csv"
sed 's/^occluder = plate 0.7 0.9 0.3 0.7 0.57 0.57 white div 4 4/panel = plate 0.7 0.3 0.57  0.9 0.3 0.57  0.7 0.7 0.57 white div 4 4/' \
	"$SRC/mirror6.ppfd" > "$WORK/mirror6p.ppfd"
run mirror6p.ppfd
chkabs "panel: horizontal == occluder" "$(maxdiff map_m6b.csv ppfd_map_s.csv)" 1e-9
# 同じ板を 2 通りに書いても (panel / occluder) 結果がそろうこと。ちょうど中間の
# 高さ (z = 0.5) の板は、有理数の格子の標本だと床と天井の標本を結ぶ光線の族が
# 板の辺にまとめて乗り、交差判定の丸めの違いで可視率が跳んでいた (7.2e-4)。
# 標本位置を無理数 (受光側 : 黄金比、放射側 : √2) にずらしてからは 1e-5 台。
sed 's/^panel = tilt .*/panel = tilt 0.3 0.3 0.5  0.5 0.3 0.5  0.3 0.7 0.5  white div 4 4/' \
	"$WORK/panelw.ppfd" > "$WORK/panelmid.ppfd"
sed 's/^panel = tilt .*/occluder = tilt 0.3 0.5 0.3 0.7 0.5 0.5 white div 4 4/' \
	"$WORK/panelw.ppfd" > "$WORK/occmid.ppfd"
run panelmid.ppfd
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_pmid.csv"
run occmid.ppfd
chkabs "visibility: panel == occluder" "$(maxdiff map_pmid.csv ppfd_map_floor.csv)" 1e-4
chkabs "visibility: mid-height closure" "$(logval 'closure error')" 1e-3
# 鏡面 + 斜めの板 : 板の鏡像 (x -> 2 - x) を実在の 2 枚目として置いた参照解と比べる
sed 's/^occluder = plate .*/panel = tilt 0.71 0.33 0.52  0.88 0.33 0.67  0.71 0.69 0.52  white div 4 4/' \
	"$SRC/mirror6.ppfd" > "$WORK/mirror6t.ppfd"
sed -e 's/^occluder = plate .*/panel = tilt 0.71 0.33 0.52  0.88 0.33 0.67  0.71 0.69 0.52  white div 4 4/' \
    -e 's/^occluder = plate2 .*/panel = tilt2 1.29 0.33 0.52  1.12 0.33 0.67  1.29 0.69 0.52  white div 4 4/' \
	"$SRC/mirror6ref.ppfd" > "$WORK/mirror6tref.ppfd"
run mirror6t.ppfd
chkabs "panel: specular closure" "$(logval 'closure error')" 1e-3
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m6t.csv"
run mirror6tref.ppfd
chkabs "panel: specular folded equiv." "$(maxdiff map_m6t.csv ppfd_map_s.csv)" 1e-6
# 退化した板 (3 隅が一直線) とチャンバからはみ出す板は入力段で弾かれる
sed 's/^panel = tilt .*/panel = tilt 0.3 0.3 0.4  0.5 0.3 0.6  0.7 0.3 0.8  black/' "$SRC/tiltpanel.ppfd" > "$WORK/paneldeg.ppfd"
if (cd "$WORK" && "$OPPFD" paneldeg.ppfd > /dev/null 2>&1); then
	echo "panel: degenerate rejected -> NG (accepted a collinear panel)" >&2
	status=1
else
	echo "panel: degenerate rejected -> OK"
fi
sed 's/^panel = tilt .*/panel = tilt 0.3 0.3 0.4  0.5 0.3 0.6  0.3 1.2 0.4  black/' "$SRC/tiltpanel.ppfd" > "$WORK/panelout.ppfd"
if (cd "$WORK" && "$OPPFD" panelout.ppfd > /dev/null 2>&1); then
	echo "panel: outside chamber rejected -> NG (accepted a panel outside the box)" >&2
	status=1
else
	echo "panel: outside chamber rejected -> OK"
fi
# 鏡面を運ぶのは壁だけ。棚板・板に鏡面材料を付けると ρs が帳簿から消える
# (-1.4%) ので入力段で弾かれる (遮蔽物にもともとあった穴を同時に塞いだ)
sed 's/^occluder = plate 0.7 0.9 0.3 0.7 0.57 0.57 white div 4 4/occluder = plate 0.7 0.9 0.3 0.7 0.57 0.57 mirror div 4 4/' \
	"$SRC/mirror6.ppfd" > "$WORK/occspec.ppfd"
if (cd "$WORK" && "$OPPFD" occspec.ppfd > /dev/null 2>&1); then
	echo "plate: specular material rejected -> NG (accepted a specular occluder)" >&2
	status=1
else
	echo "plate: specular material rejected -> OK"
fi

echo "== (s) oriented sensors (vertical / downward measuring planes) =="
# sensor.ppfd : 黒いチャンバの中心の点光源。どの向きの面も直接光の解析解
#   E = Phi/(4 pi) (n . (S - x)) / d^3   (n . (S - x) > 0 のときだけ)
run sensor.ppfd
chk "sensor: vertical (-x)"      "$(sumrow wall 5)" 1.6510888 1e-6
chkabs "sensor: downward, below" "$(sumrow down 5)" 0
chk "sensor: downward, above"    "$(sumrow ceil 5)" 4.1021631 1e-6
# 同じ水平面を target と sensor で書いても分布がそろう。rack.ppfd (白壁・
# 棚板・群落) に leafscatter を入れ、群落の内部 (z = 0.06) で比べる
sed 's/^target = canopybase 0.06 25 13/target = canopybase 0.06 25 13\nsensor = cb2 0 0 0.06  1.2 0 0.06  0 0.6 0.06  25 13\nleafscatter = on\nleafdiv = 1 1/' \
	"$SRC/rack.ppfd" > "$WORK/rack_sensor.ppfd"
run rack_sensor.ppfd
chkabs "sensor: == target (in canopy)" "$(maxdiff ppfd_map_canopybase.csv ppfd_map_cb2.csv)" 1e-12
# 群落の内部の傾いた面 : 二流近似では各半球の放射輝度が一様なので
#   E = F_down (1 + nz)/2 + F_up (1 - nz)/2
# 光源を 3 つの面すべての平面上に置き (直接光は cos = 0 で 0)、壁を黒く
# すると、残るのは群落の拡散場だけ : 上向き = F_down、下向き = F_up、
# 鉛直 = その平均。要約 CSV は 6 桁なので 2e-6 で判定する
# (F_down だけを使う誤った実装なら 1e-3 ずれる)
sed -e 's/^material = black gray 0.0/material = black gray 0.0\nmaterial = leaf  gray 0.4 0.4/' \
    -e 's/^led = 0.5 0.5 0.5 1.0 na555 iso/led = 0.5 0.2 0.5 1.0 na555 iso\ncanopy = 0.7 0.3 2.0 0.5 leaf\nleafscatter = on\nleafdiv = 1 1/' \
    -e '/^sensor = /d' \
    -e 's/^target = floor 0.1 1 1/target = floor 0.1 1 1\nsensor = up   0.4 0.4 0.5  0.6 0.4 0.5  0.4 0.6 0.5  1 1\nsensor = dn   0.4 0.4 0.5  0.4 0.6 0.5  0.6 0.4 0.5  1 1\nsensor = vert 0.5 0.4 0.4  0.5 0.4 0.6  0.5 0.6 0.4  1 1/' \
	"$SRC/sensor.ppfd" > "$WORK/sensor_canopy.ppfd"
run sensor_canopy.ppfd
chk "sensor: tilted in canopy" "$(sumrow vert 5)" \
	"$(awk -v u="$(sumrow up 5)" -v d="$(sumrow dn 5)" 'BEGIN {printf "%.9g", (u + d) / 2}')" 2e-6
# はみ出す面・退化した面は入力段で弾かれる
sed 's/^sensor = wall .*/sensor = wall  0.9 0.4 0.2  1.3 0.4 0.4  0.9 0.6 0.2  1 1/' "$SRC/sensor.ppfd" > "$WORK/sensorout.ppfd"
if (cd "$WORK" && "$OPPFD" sensorout.ppfd > /dev/null 2>&1); then
	echo "sensor: outside chamber rejected -> NG (accepted a sensor outside the box)" >&2
	status=1
else
	echo "sensor: outside chamber rejected -> OK"
fi
sed 's/^sensor = wall .*/sensor = wall  0.9 0.4 0.2  0.9 0.4 0.4  0.9 0.4 0.6  1 1/' "$SRC/sensor.ppfd" > "$WORK/sensordeg.ppfd"
if (cd "$WORK" && "$OPPFD" sensordeg.ppfd > /dev/null 2>&1); then
	echo "sensor: degenerate rejected -> NG (accepted a collinear sensor)" >&2
	status=1
else
	echo "sensor: degenerate rejected -> OK"
fi

echo "== (t) diffuse transmittance through a canopy slab (2 E3) =="
# difftrans.ppfd : 側壁 4 面が完全鏡面の平行平板。天井 (白) の拡散光が
# 黒葉の群落を透過して黒い床に届く割合は 2 E3(tau0) で厳密。
# パッチ重心どうしの経路長で減衰させた以前の実装は -0.34%〜-1.47%
run difftrans.ppfd
chk "difftrans: tau0=1 floor"     "$(logval 'absorbed by walls')" 0.2193839 1e-4
chk "difftrans: tau0=1 target"    "$(sumval 14)" 0.2193839 1e-4
sed 's/^material = blackleaf gray 0.0 0.0/material = blackleaf gray 0.3 0.45/' \
	"$SRC/difftrans.ppfd" > "$WORK/difftrans05.ppfd"
run difftrans05.ppfd
chk "difftrans: tau0=0.5 floor"   "$(logval 'absorbed by walls')" 0.4432087 5e-4
sed 's/^canopy = 0.25 0.05 2.0/canopy = 0.25 0.05 6.0/' \
	"$SRC/difftrans.ppfd" > "$WORK/difftrans3.ppfd"
run difftrans3.ppfd
chk "difftrans: tau0=3 floor"     "$(logval 'absorbed by walls')" 0.0178613 5e-4
# leafscatter : 層への預け入れを透過率と同じ標本で作るので、白壁の
# キャビティでも収支が閉じる (canopy.ppfd を白壁・散乱葉にした変種)
sed -e 's/^material = blackleaf gray 0.0 0.0/material = blackleaf gray 0.25 0.25\nmaterial = white gray 0.7/' \
    -e 's/^wall     = all black/wall = all white/' \
    -e 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/canopy.ppfd" > "$WORK/scat_white.ppfd"
run scat_white.ppfd
chkabs "difftrans: scatter closure" "$(logval 'closure error')" 1e-5

echo "== (u) canopy over growing beds only (finite horizontal extent) =="
# canopybed.ppfd : x 0.3..0.7, y 0.3..0.7, z 0.4..0.8 の箱だけに黒葉の群落。
# 天井中心の光源から 3 点へ向かう光線の箱の中の長さを解析的に求め、
# canopy 行を消した変種との比 (透過率) で判定する
run canopybed.ppfd
bc_c=$(sumrow c 5); bc_e=$(sumrow e 5); bc_k=$(sumrow k 5)
sed '/^canopy/d' "$SRC/canopybed.ppfd" > "$WORK/canopybed0.ppfd"
run canopybed0.ppfd
chk "bed: vertical through"   "$(awk -v a="$bc_c" -v b="$(sumrow c 5)" 'BEGIN {printf "%.9g", a / b}')" 0.3678794 1e-5
chk "bed: exits side face"    "$(awk -v a="$bc_e" -v b="$(sumrow e 5)" 'BEGIN {printf "%.9g", a / b}')" 0.5717708 1e-5
chk "bed: exits edge"         "$(awk -v a="$bc_k" -v b="$(sumrow k 5)" 'BEGIN {printf "%.9g", a / b}')" 0.5420633 1e-5
# 範囲を断面全体にすると従来のスラブと同じ経路になる (ビット一致)。
# rack.ppfd (白壁・棚板) の群落を 2 枚のベッドに割っても結果が変わらない
run rack.ppfd
cp "$WORK/ppfd_map_canopybase.csv" "$WORK/map_bed0.csv"
sed 's/^canopy = 0.25 0.05 3.0 0.5 leaf/canopy = 0.25 0.05 3.0 0.5 leaf  0 1.2 0 0.6/' \
	"$SRC/rack.ppfd" > "$WORK/rack_bedfull.ppfd"
run rack_bedfull.ppfd
chkabs "bed: full extent == slab" "$(maxdiff map_bed0.csv ppfd_map_canopybase.csv)" 0
sed 's/^canopy = 0.25 0.05 3.0 0.5 leaf/canopy = 0.25 0.05 3.0 0.5 leaf  0 0.6 0 0.6\ncanopy = 0.25 0.05 3.0 0.5 leaf  0.6 1.2 0 0.6/' \
	"$SRC/rack.ppfd" > "$WORK/rack_beds.ppfd"
run rack_beds.ppfd
chkabs "bed: two beds == slab" "$(maxdiff map_bed0.csv ppfd_map_canopybase.csv)" 1e-9
# 鏡面 2 面 (xmax, zmax) + ベッド : 鏡像への直線を通りうる複製それぞれの
# 箱の鏡像と照合する。参照解は 2 x 1 x 2 の箱に光源 4 個と箱 4 個
run mirror7.ppfd
cp "$WORK/ppfd_map_s.csv" "$WORK/map_m7.csv"
run mirror7ref.ppfd
chkabs "bed: specular folded equiv." "$(maxdiff map_m7.csv ppfd_map_s.csv)" 1e-6
# 重なったベッド・はみ出すベッドは入力段で弾かれる (leafscatter との併用は検証 (aa))
for v in ov out; do
	case $v in
	ov)  sed 's/^canopy = .*/canopy = 0.8 0.4 2.0 0.5 blackleaf  0.3 0.7 0.3 0.7\ncanopy = 0.6 0.5 1.0 0.5 blackleaf  0.6 0.9 0.3 0.7/' \
		"$SRC/canopybed.ppfd" > "$WORK/canopybed_$v.ppfd" ;;
	out) sed 's/^canopy = .*/canopy = 0.8 0.4 2.0 0.5 blackleaf  0.3 1.2 0.3 0.7/' \
		"$SRC/canopybed.ppfd" > "$WORK/canopybed_$v.ppfd" ;;
	esac
	if (cd "$WORK" && "$OPPFD" "canopybed_$v.ppfd" > /dev/null 2>&1); then
		echo "bed: invalid ($v) rejected -> NG (accepted)" >&2
		status=1
	else
		echo "bed: invalid ($v) rejected -> OK"
	fi
done

echo "== (v) specular side walls + leafscatter =="
# mirror8.ppfd : 側壁 2 面 (x = 1, y = 1) が完全鏡面、散乱葉の群落。
# 鏡面のパッチで終わる光線は (1 - rho_s) の分だけ預け、rho_s の分は
# 鏡像経路が展開した全経路で預ける。群落の上下面も鏡面で折り返す
run mirror8.ppfd
chkabs "specscat: closure" "$(logval 'closure error')" 1e-6
m8c=$(logval 'absorbed by canopy')
for t in below above mid; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_m8$t.csv"; done
# 完全鏡面の 2 面 = x と y で 2 倍にした幾何 (光源 4 個、群落は 2 x 2 に広がる)
run mirror8ref.ppfd
chkabs "specscat: equiv. below canopy" "$(maxdiff map_m8below.csv ppfd_map_below.csv)" 1e-6
chkabs "specscat: equiv. above canopy" "$(maxdiff map_m8above.csv ppfd_map_above.csv)" 1e-6
chkabs "specscat: equiv. in canopy"    "$(maxdiff map_m8mid.csv ppfd_map_mid.csv)" 1e-6
chk "specscat: canopy absorption" "$m8c" "$(awk -v a="$(logval 'absorbed by canopy')" 'BEGIN {printf "%.9g", a / 4}')" 1e-5
# 部分的な鏡面 (rho_d 0.05 + rho_s 0.9) と白壁でも収支が閉じる
sed -e 's/^material = mirror gray 0.0 specular 1.0/material = mirror gray 0.05 specular 0.9/' \
    -e 's/^wall = all  black/wall = all  white/' "$SRC/mirror8.ppfd" > "$WORK/mirror8p.ppfd"
run mirror8p.ppfd
chkabs "specscat: partial mirror closure" "$(logval 'closure error')" 1e-5

echo "== (w) multi-tier racks with leafscatter (one two-stream column per tier) =="
# rack3.ppfd : 断面いっぱいの棚板で仕切った 2 段、各段に光源と散乱葉の群落。
# 段ごとに独立なカラムなので、各段を独立なチャンバとして解いた結果と一致する
run rack3.ppfd
r3c=$(logval 'absorbed by canopy'); r3w=$(logval 'absorbed by walls')
for t in a_top a_in b_top b_in; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_r3$t.csv"; done
run rack3a.ppfd
rac=$(logval 'absorbed by canopy'); raw=$(logval 'absorbed by walls')
chkabs "tiers: lower == alone (top)"  "$(maxdiff map_r3a_top.csv ppfd_map_a_top.csv)" 1e-6
chkabs "tiers: lower == alone (in)"   "$(maxdiff map_r3a_in.csv ppfd_map_a_in.csv)" 1e-6
sed -e 's/^wall = zmin tray/wall = zmin white/' -e 's/^led = .*/led = 0.6 0.4 0.45 0.8 white4000 beam 1/' \
    -e 's/^canopy = .*/canopy = 0.25 0.05 1.5 0.5 leaf/' \
    -e 's/^target = a_top  0.30/target = b_top  0.30/' -e 's/^target = a_in   0.15/target = b_in   0.15/' \
	"$SRC/rack3a.ppfd" > "$WORK/rack3b.ppfd"
run rack3b.ppfd
rbc=$(logval 'absorbed by canopy'); rbw=$(logval 'absorbed by walls')
chkabs "tiers: upper == alone (top)"  "$(maxdiff map_r3b_top.csv ppfd_map_b_top.csv)" 1e-6
chkabs "tiers: upper == alone (in)"   "$(maxdiff map_r3b_in.csv ppfd_map_b_in.csv)" 1e-6
chk "tiers: canopy abs = sum" "$r3c" "$(awk -v a="$rac" -v b="$rbc" 'BEGIN {printf "%.9g", a + b}')" 1e-5
chk "tiers: wall abs = sum"   "$r3w" "$(awk -v a="$raw" -v b="$rbw" 'BEGIN {printf "%.9g", a + b}')" 1e-5
# 段ごとに違う葉材料 (leafscatter = on のとき) : 上段だけ別の葉にしても、
# 上段は「その葉で単独に解いたもの」と一致する (ω は段ごとのカラムにしか現れない)
sed -e 's/^material = leaf  table .*/&\nmaterial = leaf2 table 400:0.10:0.05 550:0.25:0.20 660:0.08:0.04 730:0.40:0.40/' \
    -e 's/^canopy = 0.75 0.55 1.5 0.5 leaf/canopy = 0.75 0.55 1.5 0.5 leaf2/' "$SRC/rack3.ppfd" > "$WORK/rack3l2.ppfd"
run rack3l2.ppfd
for t in b_top b_in; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_r3l2$t.csv"; done
sed -e 's/^canopy = 0.25 0.05 1.5 0.5 leaf/canopy = 0.25 0.05 1.5 0.5 leaf2/' \
    -e 's/^material = leaf  table .*/&\nmaterial = leaf2 table 400:0.10:0.05 550:0.25:0.20 660:0.08:0.04 730:0.40:0.40/' \
	"$WORK/rack3b.ppfd" > "$WORK/rack3bl2.ppfd"
run rack3bl2.ppfd
chkabs "tiers: per-tier leaf (top)" "$(maxdiff map_r3l2b_top.csv ppfd_map_b_top.csv)" 1e-6
chkabs "tiers: per-tier leaf (in)"  "$(maxdiff map_r3l2b_in.csv ppfd_map_b_in.csv)" 1e-6
# 散乱なしでは段ごとの葉材料は経路長 1 本にまとめられないので弾く
sed '/^leafscatter/d' "$WORK/rack3l2.ppfd" > "$WORK/rack3l2ns.ppfd"
if (cd "$WORK" && "$OPPFD" rack3l2ns.ppfd > /dev/null 2>&1); then
	echo "tiers: mixed leaf w/o scatter rejected -> NG (accepted)" >&2
	status=1
else
	echo "tiers: mixed leaf w/o scatter rejected -> OK"
fi
# 棚板の上へ散乱光が漏れない : 上段の光源と群落を外すと上段の測定面は 0
sed -e '/^led = 0.6 0.4 0.95/d' -e '/^canopy = 0.75/d' "$SRC/rack3.ppfd" > "$WORK/rack3leak.ppfd"
run rack3leak.ppfd
chkabs "tiers: no leak above shelf" "$(sumrow b_top 5)" 0
# 棚板を外すと 2 段は向かい合う面どうしでやりとりする (検証 (y))。収支が閉じること
sed '/^occluder = shelf/d' "$SRC/rack3.ppfd" > "$WORK/rack3open.ppfd"
run rack3open.ppfd
# (以前は棚板の下の Lambert 光源の水平面が側壁のパッチをまたいで 5.3e-5。配光の縁で細分する)
chkabs "tiers: no shelf closure" "$(logval 'closure error')" 5e-6
# specbounce の上限は変換の数で決まる : 鏡面 4 面 (2 軸) なら 14 段まで入り、
# 打ち切りの収支誤差が 6 段の -1.4% から下がる。上限を超えた要求はログに出して下げる
sed -e '/^canopy/d' -e 's/^specbounce .*/specbounce  = 20/' "$SRC/difftrans.ppfd" > "$WORK/specdeep.ppfd"
run specdeep.ppfd
if grep -q "specbounce reduced 20 -> 14" "$WORK/ppfd.log"; then
	echo "specbounce: reduction logged -> OK"
else
	echo "specbounce: reduction logged -> NG" >&2
	status=1
fi
chkabs "specbounce: deep closure" "$(logval 'closure error')" 3e-3

echo "== (x) specular floor/ceiling + leafscatter (folded deposits, mirror boundary) =="
# mirror9.ppfd : 完全鏡面の床に乗った群落 = z で鏡映して 2 倍にした幾何
# (群落は鏡映面をはさんで 1 枚、光源の鏡像を実光源として置く)
run mirror9.ppfd
chkabs "zscat: closure" "$(logval 'closure error')" 1e-6
m9c=$(logval 'absorbed by canopy')
for t in above mid; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_m9$t.csv"; done
run mirror9ref.ppfd
chkabs "zscat: equiv. above canopy" "$(maxdiff map_m9above.csv ppfd_map_above.csv)" 1e-6
chkabs "zscat: equiv. in canopy"    "$(maxdiff map_m9mid.csv ppfd_map_mid.csv)" 1e-6
chk "zscat: canopy absorption" "$m9c" "$(awk -v a="$(logval 'absorbed by canopy')" 'BEGIN {printf "%.9g", a / 2}')" 1e-5
# 床と天井の両方が部分的な鏡面 (rho_d 0.05 + rho_s 0.9) で、群落と鏡面の間に
# すき間がある : 鏡像の連鎖は無限に続くので打ち切りが収支に出るが、段数を
# 上げると 0 へ収束する (4 段 -6.8e-3、16 段 -1.2e-4、32 段 -2.8e-6)
sed -e 's/^material = mirror gray 0.0 specular 1.0/material = mirror gray 0.05 specular 0.9/' \
    -e 's/^wall = all  black/wall = all  white/' -e 's/^wall = xmax mirror/wall = xmax white/' \
    -e 's/^wall = ymax mirror/wall = ymax white\nwall = zmax mirror\nwall = zmin mirror/' \
    -e 's/^specbounce .*/specbounce = 16/' "$SRC/mirror8.ppfd" > "$WORK/mirror8z.ppfd"
run mirror8z.ppfd
chkabs "zscat: two z-mirrors, 16 orders" "$(logval 'closure error')" 2e-4

echo "== (y) facing canopy slabs without a shelf (slab-to-slab diffuse exchange) =="
# 1 枚の群落を接する 2 枚に割っても結果が変わらない : 接した面どうしは
# 拡散光を全部やりとりし (cx = 1)、二流の adding と同じ解に収束する。
# rack.ppfd (白壁) の群落を 16 層 1 枚 / 8 層 x 2 枚 (層の厚さは同じ) で比べる
sed -e 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nleaflayers = 16\nphotoperiod/' \
    -e 's/^target = canopybase 0.06 25 13/target = canopybase 0.06 25 13\ntarget = upper 0.2 25 13/' \
	"$SRC/rack.ppfd" > "$WORK/rack_one.ppfd"
run rack_one.ppfd
for t in canopytop canopybase upper; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_one$t.csv"; done
r1c=$(logval 'absorbed by canopy')
sed -e 's/^canopy = 0.25 0.05 3.0 0.5 leaf/canopy = 0.25 0.15 1.5 0.5 leaf\ncanopy = 0.15 0.05 1.5 0.5 leaf/' \
    -e 's/^leaflayers = 16/leaflayers = 8/' "$WORK/rack_one.ppfd" > "$WORK/rack_two.ppfd"
run rack_two.ppfd
# 実際の差は 3e-8 (経路長が float)。CSV は 6 桁なので、丸めの境をまたぐと最後の 1 桁
# (最大 1e-5) 違って見える
chkabs "facing: split == single (top)"   "$(maxdiff map_onecanopytop.csv ppfd_map_canopytop.csv)" 1e-5
chkabs "facing: split == single (upper)" "$(maxdiff map_oneupper.csv ppfd_map_upper.csv)" 1e-5
chkabs "facing: split == single (base)"  "$(maxdiff map_onecanopybase.csv ppfd_map_canopybase.csv)" 1e-5
chk "facing: split canopy abs" "$(logval 'absorbed by canopy')" "$r1c" 1e-6
# mirror10.ppfd : 鏡面の天井と群落の間にすき間 = z で 2 倍にした幾何
# (群落と鏡像の 2 枚が棚板なしで向かい合う)
run mirror10.ppfd
chkabs "facing: ceiling-gap closure" "$(logval 'closure error')" 1e-6
m10c=$(logval 'absorbed by canopy')
for t in above mid below; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_m10$t.csv"; done
run mirror10ref.ppfd
chkabs "facing: equiv. above canopy" "$(maxdiff map_m10above.csv ppfd_map_above.csv)" 1e-6
chkabs "facing: equiv. in canopy"    "$(maxdiff map_m10mid.csv ppfd_map_mid.csv)" 1e-6
chkabs "facing: equiv. below canopy" "$(maxdiff map_m10below.csv ppfd_map_below.csv)" 1e-6
chk "facing: canopy absorption" "$m10c" "$(awk -v a="$(logval 'absorbed by canopy')" 'BEGIN {printf "%.9g", a / 2}')" 1e-5

echo "== (z) cylinders and arcs (inscribed polygon of flat panels) =="
# cylinder.ppfd : 壁から壁まで渡した黒い 16 面の管の真上の点光源。
# 軸からの距離 0.50 R の光線は必ず遮られ、1.47 R の光線は必ず通る
run cylinder.ppfd
chkabs "cylinder: shadowed (d = 0.50 R)" "$(sumrow c 5)" 0
chk "cylinder: clear (d = 1.47 R)" "$(sumrow o 5)" 0.5477301 1e-6
if grep -q "cylinder     : rod .* 16 flat panels (inscribed polygon : sagitta" "$WORK/ppfd.log"; then
	echo "cylinder: sagitta logged -> OK"
else
	echo "cylinder: sagitta logged -> NG" >&2
	status=1
fi
# 4 面・45° 始まりの筒 = 同じ断面の occluder の箱 (白い壁・白い管。壁パッチの
# 境界が箱の辺に乗るよう patchdiv 10、面の分割もそろえる)。箱は slab 法、
# 板は平行四辺形の交差で遮蔽を判定するので、辺をかすめる光線の分だけ違う
sed -e 's/^patchdiv   = 6 6/patchdiv   = 10 10/' -e 's/^wall     = all black/wall     = all white/' \
    -e 's/^cylinder = .*/cylinder = rod  0.5 0.0 0.5  0.5 1.0 0.5  0.1414213562373095 4 white arc 45 405 div 10 10/' \
	"$SRC/cylinder.ppfd" > "$WORK/cylprism.ppfd"
run cylprism.ppfd
chkabs "cylinder: prism closure" "$(logval 'closure error')" 2e-3
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_cylprism.csv"
sed -e 's/^patchdiv   = 6 6/patchdiv   = 10 10/' -e 's/^wall     = all black/wall     = all white/' \
    -e 's/^cylinder = .*/occluder = box 0.4 0.6 0.0 1.0 0.4 0.6 white div 10 10/' \
	"$SRC/cylinder.ppfd" > "$WORK/cylbox.ppfd"
run cylbox.ppfd
chkabs "cylinder: 4-gon == box" "$(maxdiff map_cylprism.csv ppfd_map_floor.csv)" 1e-3
# 半割りの反射フード (光源の上の円弧 180°、白) も板として収支に入る。
# 開口から中を見るパッチ対の可視率の標本化が残差を決める (-1.7e-3)
sed -e 's/^wall     = all black/wall     = all white/' \
    -e 's/^led = .*/led = 0.5 0.5 0.62 1.0 na555 iso/' \
    -e 's/^cylinder = .*/cylinder = hood 0.5 0.1 0.6  0.5 0.9 0.6  0.15 8 white arc -90 90/' \
	"$SRC/cylinder.ppfd" > "$WORK/cylhood.ppfd"
run cylhood.ppfd
chkabs "cylinder: half-pipe hood closure" "$(logval 'closure error')" 3e-3
# 退化した管 (半径 0 / 長さ 0) とチャンバからはみ出す管は入力段で弾く
for v in r0 out; do
	case $v in
	r0)  sed 's/^cylinder = .*/cylinder = rod  0.5 0.0 0.5  0.5 1.0 0.5  0.0 16 black/' "$SRC/cylinder.ppfd" > "$WORK/cyl_$v.ppfd" ;;
	out) sed 's/^cylinder = .*/cylinder = rod  0.5 0.0 0.5  0.5 1.0 0.5  0.6 16 black/' "$SRC/cylinder.ppfd" > "$WORK/cyl_$v.ppfd" ;;
	esac
	if (cd "$WORK" && "$OPPFD" "cyl_$v.ppfd" > /dev/null 2>&1); then
		echo "cylinder: invalid ($v) rejected -> NG (accepted)" >&2
		status=1
	else
		echo "cylinder: invalid ($v) rejected -> OK"
	fi
done

echo "== (aa) canopy beds with leafscatter (one two-stream column per bed) =="
# bedscat.ppfd : 断面全体の 1 枚 = x = 0.5 で割った対称な 2 つのベッド
run bedscat.ppfd
bsc=$(logval 'absorbed by canopy'); bss=$(logval 'canopy scattered')
for t in above mid below; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_bs$t.csv"; done
sed 's/^canopy = 0.4 0.2 2.0 0.5 leaf/canopy = 0.4 0.2 2.0 0.5 leaf  0 0.5 0 1\ncanopy = 0.4 0.2 2.0 0.5 leaf  0.5 1 0 1/' \
	"$SRC/bedscat.ppfd" > "$WORK/bedscat2.ppfd"
run bedscat2.ppfd
chkabs "bedscat: 2 beds == slab (above)" "$(maxdiff map_bsabove.csv ppfd_map_above.csv)" 1e-6
chkabs "bedscat: 2 beds == slab (in)"    "$(maxdiff map_bsmid.csv ppfd_map_mid.csv)" 1e-6
chkabs "bedscat: 2 beds == slab (below)" "$(maxdiff map_bsbelow.csv ppfd_map_below.csv)" 1e-6
chk "bedscat: canopy absorption" "$(logval 'absorbed by canopy')" "$bsc" 1e-6
chk "bedscat: scattered returned" "$(logval 'canopy scattered')" "$bss" 1e-6
# 通路のある 1 つのベッド (非対称) でも収支が閉じる
sed 's/^canopy = 0.4 0.2 2.0 0.5 leaf/canopy = 0.4 0.2 2.0 0.5 leaf  0.125 0.625 0.25 0.75/' \
	"$SRC/bedscat.ppfd" > "$WORK/bedscat1.ppfd"
run bedscat1.ppfd
chkabs "bedscat: one bed closure" "$(logval 'closure error')" 1e-6
# canopybed.ppfd (黒い壁のベッド) + leafscatter (以前は拒否)
sed 's/^photoperiod/leafscatter = on\nleafdiv = 1 1\nphotoperiod/' "$SRC/canopybed.ppfd" > "$WORK/canopybedls.ppfd"
run canopybedls.ppfd
chkabs "bedscat: canopybed closure" "$(logval 'closure error')" 1e-6
# mirror11.ppfd : 鏡面の側壁の隣のベッド = x 方向に 2 倍 (ベッドが 2 つ並ぶ)
run mirror11.ppfd
chkabs "bedscat: mirror closure" "$(logval 'closure error')" 1e-6
m11c=$(logval 'absorbed by canopy')
for t in above mid below; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_m11$t.csv"; done
run mirror11ref.ppfd
chkabs "bedscat: mirror equiv. (above)" "$(maxdiff map_m11above.csv ppfd_map_above.csv)" 1e-6
chkabs "bedscat: mirror equiv. (in)"    "$(maxdiff map_m11mid.csv ppfd_map_mid.csv)" 1e-6
chkabs "bedscat: mirror equiv. (below)" "$(maxdiff map_m11below.csv ppfd_map_below.csv)" 1e-6
chk "bedscat: mirror canopy abs" "$m11c" "$(awk -v a="$(logval 'absorbed by canopy')" 'BEGIN {printf "%.9g", a / 2}')" 1e-5
# 以前は弾いていた組み合わせ : 床・天井の鏡面 / 高さの違うベッドの並び /
# 棚板なしで別の段にあるベッド。どれも解けて収支が閉じる (値は節 (bi) で確かめる)
for v in zmir height noshelf; do
	case $v in
	zmir)    sed 's/^wall = zmax white/wall = zmax mirror/; s/^specbounce .*/specbounce = 2/' "$SRC/mirror11.ppfd" > "$WORK/bedls_$v.ppfd" ;;
	height)  sed 's/^canopy = 0.4 0.2 2.0 0.5 leaf  1.1 1.5 0.2 0.8/canopy = 0.45 0.25 2.0 0.5 leaf  1.1 1.5 0.2 0.8/' \
	             "$SRC/mirror11ref.ppfd" > "$WORK/bedls_$v.ppfd" ;;
	noshelf) sed 's/^canopy = 0.4 0.2 2.0 0.5 leaf  1.1 1.5 0.2 0.8/canopy = 0.9 0.7 2.0 0.5 leaf  1.1 1.5 0.2 0.8/' \
	             "$SRC/mirror11ref.ppfd" > "$WORK/bedls_$v.ppfd" ;;
	esac
	run "bedls_$v.ppfd"
	chkabs "bedscat: $v accepted, closure" "$(logval 'closure error')" 2e-6
done

echo "== (ab) monte carlo photon tracing (general reflection, 3-D canopy scattering) =="
# mc.ppfd : 黒いチャンバの点光源。測定面全体の平均 = Φ Ω / (4π A) (統計誤差 0.097%)
run mc.ppfd
chk "mc: point source (solid angle)" "$(sumval 14)" 0.2087326 4e-3
chkabs "mc: black chamber closure" "$(logval 'closure error')" 1e-12
# スレッド数によらずビット一致 (光子の数は整数)
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_mc2.csv"
(cd "$WORK" && "$OPPFD" -n 1 mc.ppfd > /dev/null)
chkabs "mc: 1 thread == 2 threads" "$(maxdiff map_mc2.csv ppfd_map_floor.csv)" 0
# 平行平板の拡散透過 2 E3(tau0) (difftrans.ppfd)。鏡像の打ち切りが無いので
# 決定論の解法より解析解に近い (統計誤差 : tau0 = 1 で 0.094%、3 で 0.37%)
sed 's/^photoperiod/montecarlo = 4000000 11\nphotoperiod/' "$SRC/difftrans.ppfd" > "$WORK/mcdt1.ppfd"
run mcdt1.ppfd
chk "mc: 2E3(1) floor"   "$(logval 'absorbed by walls')" 0.2193839 4e-3
sed -e 's/^photoperiod/montecarlo = 4000000 11\nphotoperiod/' -e 's/^canopy = 0.25 0.05 2.0/canopy = 0.25 0.05 1.0/' \
	"$SRC/difftrans.ppfd" > "$WORK/mcdt05.ppfd"
run mcdt05.ppfd
chk "mc: 2E3(0.5) floor" "$(logval 'absorbed by walls')" 0.4432087 3e-3
sed -e 's/^photoperiod/montecarlo = 4000000 11\nphotoperiod/' -e 's/^canopy = 0.25 0.05 2.0/canopy = 0.25 0.05 6.0/' \
	"$SRC/difftrans.ppfd" > "$WORK/mcdt3.ppfd"
run mcdt3.ppfd
chk "mc: 2E3(3) floor"   "$(logval 'absorbed by walls')" 0.0178613 1.5e-2
# 無吸収葉 (ω = 1) は 1 光子も吸収しない (構造的に厳密)。白壁なら収支も厳密
sed -e 's/^material = blackleaf gray 0.0 0.0/material = blackleaf gray 0.5 0.5\nmaterial = white gray 0.7/' \
    -e 's/^wall     = all black/wall = all white/' -e 's/^photoperiod/montecarlo = 1000000 5\nphotoperiod/' \
	"$SRC/canopy.ppfd" > "$WORK/mcw1.ppfd"
run mcw1.ppfd
chkabs "mc: omega=1 no capture" "$(logval 'absorbed by canopy')" 0
chkabs "mc: white cavity closure" "$(logval 'closure error')" 1e-12
# 白いキャビティ (cavity.ppfd) : 光子追跡 = ラジオシティ (ラジオシティの離散化の分)
run cavity.ppfd
cavd=$(sumval 14)
sed 's/^photoperiod/montecarlo = 1000000 5\nphotoperiod/' "$SRC/cavity.ppfd" > "$WORK/mccav.ppfd"
run mccav.ppfd
chk "mc: == radiosity (white cavity)" "$(sumval 14)" "$cavd" 1e-2
# 光沢反射 : ローブの指数を大きくすると鏡面に一致する (mirror5.ppfd の鏡面 2 面)
sed 's/^specbounce .*/montecarlo = 4000000 3/' "$SRC/mirror5.ppfd" > "$WORK/mcm5.ppfd"
run mcm5.ppfd
mcs=$(sumval 5)
sed 's/^material = mirror gray 0.0 specular 1.0/material = mirror gray 0.0 glossy 1.0 1e7/' "$WORK/mcm5.ppfd" > "$WORK/mcm5g.ppfd"
run mcm5g.ppfd
chk "mc: glossy n->inf == mirror" "$(sumval 5)" "$mcs" 3e-3
chkabs "mc: glossy closure" "$(logval 'closure error')" 1e-12
# 光沢の幅を広げると鏡面の像がぼける (同じ光子の数で、鏡像の向きの集中が下がる) :
# 収支は厳密のまま
sed 's/^material = mirror gray 0.0 specular 1.0/material = mirror gray 0.0 glossy 0.9 20/' "$WORK/mcm5.ppfd" > "$WORK/mcm5g20.ppfd"
run mcm5g20.ppfd
chkabs "mc: glossy n=20 closure" "$(logval 'closure error')" 1e-12
# 決定論の解法では光沢を受け付けない (ラジオシティは放射輝度が向きによらない前提)
sed 's/^material = mirror gray 0.0 specular 1.0/material = mirror gray 0.0 glossy 1.0 100/' "$SRC/mirror5.ppfd" > "$WORK/detglossy.ppfd"
if (cd "$WORK" && "$OPPFD" detglossy.ppfd > /dev/null 2>&1); then
	echo "mc: glossy w/o montecarlo rejected -> NG (accepted)" >&2
	status=1
else
	echo "mc: glossy w/o montecarlo rejected -> OK"
fi
# 棚板の鏡面 (決定論では弾く) も光子追跡なら扱える : 収支は厳密
sed -e 's/^occluder = plate .*/occluder = plate 0.7 0.9 0.3 0.7 0.57 0.57 mfilm div 4 4/' \
    -e 's/^material = mirror gray 0.0 specular 1.0/material = mirror gray 0.0 specular 1.0\nmaterial = mfilm gray 0.05 specular 0.9/' \
    -e 's/^specbounce .*/montecarlo = 1000000 3/' "$SRC/mirror6.ppfd" > "$WORK/mcocc.ppfd"
run mcocc.ppfd
chkabs "mc: specular shelf closure" "$(logval 'closure error')" 1e-12
# 群落の横方向の散乱 (mclateral.ppfd) : 通路の鉛直面はベッドの側面からの散乱光を
# 受ける (黒葉より明るい)
run mclateral.ppfd
lat1=$(sumrow aisle 5)
sed 's/^material = leaf  gray 0.25 0.25/material = leaf  gray 0.0 0.0/' "$SRC/mclateral.ppfd" > "$WORK/mclat0.ppfd"
run mclat0.ppfd
lat0=$(sumrow aisle 5)
awk -v a="$lat1" -v b="$lat0" 'BEGIN {
	r = a / b;
	printf "%-28s scatter/black = %.4f -> %s (must be > 1.1)\n", "mc: lateral scattering to aisle", r, (r > 1.1) ? "OK" : "NG";
	exit (r > 1.1) ? 0 : 1}' || status=1
sed 's/^montecarlo.*//' "$WORK/mclat0.ppfd" > "$WORK/detlat0.ppfd"
run detlat0.ppfd
chk "mc: black leaf == deterministic" "$lat0" "$(sumrow aisle 5)" 1.5e-2

echo "== (ac) IES photometric types A / B =="
# phottype.ppfd : +x 向きの器具、「|V| <= 30° で一定」の帯。正規化の分母
# (帯の立体角) が型で違い、型 A の (H, V) = (60°, 25°) の向きは型 B では帯の外
run phottype.ppfd
chk "phottype: A on axis"      "$(sumrow axis 14)" 3.0870075 1e-5
chk "phottype: A (H,V)=(60,25)" "$(sumrow off 14)" 3.0870075 1e-5
sed 's/bandA\.ies/bandB.ies/' "$SRC/phottype.ppfd" > "$WORK/phottypeb.ppfd"
run phottypeb.ppfd
chk "phottype: B on axis"      "$(sumrow axis 14)" 4.5472841 1e-5
chkabs "phottype: B same dir = 0" "$(sumrow off 14)" 0
# 正規化は双線形の表の厳密な積分 : 白いキャビティでも壁の吸収 = 放射束
# (残差は帯の縁が壁パッチをまたぐ直接光の求積 : quadrature 4 で -2.7e-4、16 で -3.0e-5)
sed -e 's/^material = black gray 0.0/material = black gray 0.0\nmaterial = white gray 0.8/' \
    -e 's/^wall     = all black/wall     = all white/' -e 's/^photoperiod/quadrature = 16\nphotoperiod/' \
	"$WORK/phottypeb.ppfd" > "$WORK/phottypebw.ppfd"
run phottypebw.ppfd
chkabs "phottype: B white closure" "$(logval 'closure error')" 1e-4
# 光子追跡でも同じ配光 (棄却法で向きを引く) : 帯を受ける面 x = 0.95 の平均が決定論と一致
sed 's/^target = floor 0.0 4 4/sensor = front 0.95 1 0  0.95 0 0  0.95 1 1  40 40/' "$WORK/phottypeb.ppfd" > "$WORK/phottypebf.ppfd"
run phottypebf.ppfd
ptd=$(sumrow front 14)
sed 's/^photoperiod/montecarlo = 4000000 3\nphotoperiod/' "$WORK/phottypebf.ppfd" > "$WORK/phottypebmc.ppfd"
run phottypebmc.ppfd
chk "phottype: B monte carlo == det" "$(sumrow front 14)" "$ptd" 5e-3

echo "== (ad) canopies resting on a surface (floor / shelf) with leafscatter =="
# rest.ppfd : 床に乗ったベッド (下段) と棚板に乗った断面全体の群落 (上段)。
# 面に乗った面の散乱光はその下のパッチが重なりの割合で受け、面はほかの
# どこからも見えない。棚板で仕切った 2 段 = 段ごとの単独計算 (上段の棚板 =
# 単独計算の床)。以前は棚板に乗った群落の下面の光が棚板を素通りして下の段へ
# 漏れ (rack3 の上段を棚板に乗せると下段の群落の上 +2.4%)、床に乗ったベッドは弾いていた
run rest.ppfd
rsc=$(logval 'absorbed by canopy')
chkabs "rest: closure" "$(logval 'closure error')" 1e-6
for t in a_top a_in b_top b_in; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_rs$t.csv"; done
# 面に乗った面の分配は「重なりの割合」の総和 = 面積 (ベッドの縁は床のパッチの格子にそろえていない)
chk "rest: bed on floor plane sum" "$(awk '/^  slab 1 / {print $NF; exit}' "$WORK/ppfd.log")" 1 1e-4
sed -e 's/^canopy = .*/canopy = 0.20 0.0 2.0 0.5 leaf  0.2 0.7 0.15 0.85/' -e 's/^target = a_in   0.15/target = a_in   0.10/' \
	"$SRC/rack3a.ppfd" > "$WORK/restlo.ppfd"
run restlo.ppfd
rlc=$(logval 'absorbed by canopy')
chkabs "rest: lower == alone (top)" "$(maxdiff map_rsa_top.csv ppfd_map_a_top.csv)" 1e-6
chkabs "rest: lower == alone (in)"  "$(maxdiff map_rsa_in.csv ppfd_map_a_in.csv)" 1e-6
sed -e 's/^wall = zmin tray/wall = zmin white/' -e 's/^led = .*/led = 0.6 0.4 0.45 0.8 white4000 beam 1/' \
    -e 's/^canopy = .*/canopy = 0.20 0.0 1.5 0.5 leaf/' \
    -e 's/^target = a_top  0.30/target = b_top  0.30/' -e 's/^target = a_in   0.15/target = b_in   0.10/' \
	"$SRC/rack3a.ppfd" > "$WORK/restup.ppfd"
run restup.ppfd
ruc=$(logval 'absorbed by canopy')
chkabs "rest: upper == alone (top)" "$(maxdiff map_rsb_top.csv ppfd_map_b_top.csv)" 1e-6
chkabs "rest: upper == alone (in)"  "$(maxdiff map_rsb_in.csv ppfd_map_b_in.csv)" 1e-6
chk "rest: canopy abs = sum" "$rsc" "$(awk -v a="$rlc" -v b="$ruc" 'BEGIN {printf "%.9g", a + b}')" 1e-5
# 連続性 : 上段の群落を 1e-6 m 浮かせる (面はどこにも乗らず、形態係数で配る)
sed 's/^canopy = 0.70 0.50/canopy = 0.70 0.500001/' "$SRC/rest.ppfd" > "$WORK/restlift.ppfd"
run restlift.ppfd
chkabs "rest: lifted 1e-6 (top)" "$(maxdiff map_rsb_top.csv ppfd_map_b_top.csv)" 1e-5
chkabs "rest: lifted 1e-6 (in)"  "$(maxdiff map_rsb_in.csv ppfd_map_b_in.csv)" 1e-5
chkabs "rest: lifted 1e-6 (lower)" "$(maxdiff map_rsa_in.csv ppfd_map_a_in.csv)" 1e-5
# 床に乗ったベッドどうし : x = 0.5 で割った 2 つのベッド = 床に乗った断面全体の 1 枚
sed 's/^canopy = 0.4 0.2 2.0 0.5 leaf/canopy = 0.2 0.0 2.0 0.5 leaf/' "$SRC/bedscat.ppfd" > "$WORK/restf1.ppfd"
run restf1.ppfd
for t in above mid below; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_rf$t.csv"; done
sed 's/^canopy = 0.4 0.2 2.0 0.5 leaf/canopy = 0.2 0.0 2.0 0.5 leaf  0 0.5 0 1\ncanopy = 0.2 0.0 2.0 0.5 leaf  0.5 1 0 1/' \
	"$SRC/bedscat.ppfd" > "$WORK/restf2.ppfd"
run restf2.ppfd
chkabs "rest: 2 beds on floor == slab (above)" "$(maxdiff map_rfabove.csv ppfd_map_above.csv)" 1e-6
chkabs "rest: 2 beds on floor == slab (in)"    "$(maxdiff map_rfbelow.csv ppfd_map_below.csv)" 1e-6
# 鏡面の側壁の隣の、床に乗ったベッド = x 方向に 2 倍 (ベッドの縁は床の格子にそろえていない)
sed 's/^canopy = 0.4 0.2 2.0/canopy = 0.4 0.0 2.0/' "$SRC/mirror11.ppfd" > "$WORK/restm.ppfd"
run restm.ppfd
chkabs "rest: mirror bed on floor closure" "$(logval 'closure error')" 1e-6
rmc=$(logval 'absorbed by canopy')
for t in above mid below; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_rm$t.csv"; done
sed 's/^canopy = 0.4 0.2 2.0/canopy = 0.4 0.0 2.0/' "$SRC/mirror11ref.ppfd" > "$WORK/restmr.ppfd"
run restmr.ppfd
chkabs "rest: mirror equiv. (above)" "$(maxdiff map_rmabove.csv ppfd_map_above.csv)" 1e-6
chkabs "rest: mirror equiv. (in)"    "$(maxdiff map_rmmid.csv ppfd_map_mid.csv)" 1e-6
chk "rest: mirror canopy abs" "$rmc" "$(awk -v a="$(logval 'absorbed by canopy')" 'BEGIN {printf "%.9g", a / 2}')" 1e-5
# 以前は弾いていた組み合わせ : 面の一部だけが乗る (値は節 (bi) で確かめる)
for v in shelf tray; do
	case $v in
	shelf) sed 's/^occluder = shelf 0 1 0 1/occluder = shelf 0 1 0 0.9/' "$SRC/rest.ppfd" > "$WORK/restbad_$v.ppfd" ;;
	tray)  sed -e 's/^occluder = shelf.*/&\noccluder = tray 0.3 0.6 0.3 0.6 0.0 0.1 tray/' \
	           -e 's/^canopy = 0.20 0.0 2.0/canopy = 0.30 0.1 2.0/' "$SRC/rest.ppfd" > "$WORK/restbad_$v.ppfd" ;;
	esac
	run "restbad_$v.ppfd"
	chkabs "rest: partly resting ($v) accepted, closure" "$(logval 'closure error')" 1e-3
done

echo "== (ae) occluders in contact (grid aligned to contact lines, covered patches excluded) =="
# contact.ppfd : 側壁の格子線に乗らない z = 0.4 の棚板、光源は下だけ。
# 側壁の格子線を棚板の高さへ動かすので、棚板の上は厳密に 0 (以前は 0.077 漏れていた)
run contact.ppfd
chkabs "contact: no leak above shelf" "$(sumrow above 5)" 0
chkabs "contact: shelf closure" "$(logval 'closure error')" 1e-6
if grep -q 'aligned to contact lines : 4 lines moved' "$WORK/ppfd.log"; then
	echo "contact: grid alignment logged -> OK"
else
	echo "contact: grid alignment logged -> NG" >&2
	status=1
fi
# 斜めの板 (panel) の仕切りでも同じ : 板と壁の交線へ格子をそろえる。x = 0.4 の鉛直な
# 仕切り (光源は x < 0.4 だけ) の向こうは厳密に 0、同じ板を occluder で書いたものとビット一致
# (以前は panel だけ格子をそろえず 0.119 漏れていた)
for v in occ pan; do
	case $v in
	occ) o='occluder = shelf 0.4 0.4 0 1 0 1 white' ;;
	pan) o='panel = shelf 0.4 0 0  0.4 1 0  0.4 0 1 white' ;;
	esac
	sed -e "s/^occluder = .*/$o/" -e 's/^led = .*/led = 0.2 0.5 0.5 1.0 g iso/' \
	    -e 's/^target = above .*/target = left  0.3 4 8 0.0 0.4 0 1/' -e 's/^target = below .*/target = right 0.3 4 8 0.4 1.0 0 1/' \
		"$SRC/contact.ppfd" > "$WORK/contact_div$v.ppfd"
	run "contact_div$v.ppfd"
	cp "$WORK/ppfd_map_left.csv" "$WORK/map_cdiv$v.csv"
	chkabs "contact: $v divider no leak" "$(sumrow right 5)" 0
done
chkabs "contact: panel divider == occluder" "$(maxdiff map_cdivocc.csv map_cdivpan.csv)" 0
# 格子の軸に平行でない接触線 (斜めの仕切りと床・天井の交線) はそろえられないのでログで警告する
sed -e 's/^occluder = .*/panel = d 0.2 0 0  0.8 1 0  0.2 0 1 white/' -e 's/^led = .*/led = 0.2 0.5 0.5 1.0 g iso/' \
	"$SRC/contact.ppfd" > "$WORK/contact_diag.ppfd"
run contact_diag.ppfd
if grep -q 'warning : 2 panel contact lines are not parallel' "$WORK/ppfd.log"; then
	echo "contact: diagonal contact warned -> OK"
else
	echo "contact: diagonal contact warned -> NG" >&2
	status=1
fi
# 面どうしの接触 : 光源を上へ移し、棚板を接触する遮蔽物に置き換えた変種の収支
for v in block onshelf mat poster box; do
	case $v in
	block)   o='occluder = block 0 1 0 1 0.0 0.2 white' ; tol=1e-6 ;;
	onshelf) o='occluder = shelf 0 1 0 1 0.5 0.5 white\noccluder = block 0 1 0 1 0.5 0.7 white' ; tol=1e-6 ;;
	mat)     o='occluder = mat 0.2 0.7 0.15 0.85 0.0 0.0 white' ; tol=1e-6 ;;
	poster)  o='occluder = poster 0.0 0.0 0.2 0.7 0.3 0.8 black' ; tol=1e-6 ;;
	box)     o='occluder = tray 0.2 0.7 0.15 0.85 0.0 0.125 white' ; tol=3e-3 ;;
	esac
	sed -e "s/^occluder = .*/$o/" -e 's/^led = .*/led = 0.5 0.5 0.9 1.0 g iso/' "$SRC/contact.ppfd" > "$WORK/contact_$v.ppfd"
	run "contact_$v.ppfd"
	chkabs "contact: $v closure" "$(logval 'closure error')" "$tol"
done
# 床いっぱいの黒いマット = 黒い床 (覆われた床のパッチは外れ、マットの上面が床になる)
sed -e 's/^occluder = .*/occluder = mat 0 1 0 1 0.0 0.0 black/' -e 's/^led = .*/led = 0.5 0.5 0.9 1.0 g iso/' \
	"$SRC/contact.ppfd" > "$WORK/contact_fullmat.ppfd"
run contact_fullmat.ppfd
cp "$WORK/ppfd_map_below.csv" "$WORK/map_cmat.csv"
sed -e '/^occluder = /d' -e 's/^led = .*/led = 0.5 0.5 0.9 1.0 g iso/' -e 's/^wall = all  white/&\nwall = zmin black/' \
	"$SRC/contact.ppfd" > "$WORK/contact_blackfloor.ppfd"
run contact_blackfloor.ppfd
chkabs "contact: black mat == black floor" "$(maxdiff map_cmat.csv ppfd_map_below.csv)" 1e-6
# 光子追跡でも同じ : 同じ t に床とマットの上面があるとき、覆われた床ではなくマットに当たる
# (以前は床に当たり、白い床として反射していた : 床の近くの測定面 +26%)
sed 's/^solver/montecarlo = 200000 1\nsolver/' "$WORK/contact_fullmat.ppfd" > "$WORK/contact_fullmatmc.ppfd"
run contact_fullmatmc.ppfd
cp "$WORK/ppfd_map_below.csv" "$WORK/map_cmatmc.csv"
sed 's/^solver/montecarlo = 200000 1\nsolver/' "$WORK/contact_blackfloor.ppfd" > "$WORK/contact_blackfloormc.ppfd"
run contact_blackfloormc.ppfd
chkabs "contact: mc black mat == black floor" "$(maxdiff map_cmatmc.csv ppfd_map_below.csv)" 0
# 弾く置き方 : 同じ平面で重なる板 / 体積の重なる箱 / 床に寝かせた斜めの板
for v in plates boxes panel; do
	case $v in
	plates) o='occluder = a 0.2 0.7 0.15 0.85 0.3 0.3 white\noccluder = b 0.5 0.9 0.15 0.85 0.3 0.3 white' ;;
	boxes)  o='occluder = a 0.2 0.7 0.15 0.85 0.3 0.4 white\noccluder = b 0.5 0.9 0.15 0.85 0.3 0.4 white' ;;
	panel)  o='panel = p 0.2 0.15 0.0  0.7 0.15 0.0  0.2 0.85 0.0 white' ;;
	esac
	sed -e "s/^occluder = .*/$o/" "$SRC/contact.ppfd" > "$WORK/contactbad_$v.ppfd"
	if (cd "$WORK" && "$OPPFD" "contactbad_$v.ppfd" > /dev/null 2>&1); then
		echo "contact: overlap ($v) rejected -> NG (accepted)" >&2
		status=1
	else
		echo "contact: overlap ($v) rejected -> OK"
	fi
done

echo "== (af) lamps close to surfaces (near-field quadrature, lamps on a surface rejected) =="
# lamp.ppfd : 黒いチャンバ、天井から 1 cm の等方光源 : 壁の吸収 = 放射束 (以前 +2.6%)
run lamp.ppfd
chkabs "lamp: iso 1 cm below ceiling" "$(logval 'closure error')" 1e-5
if grep -q 'near-field : .* patches refined' "$WORK/ppfd.log"; then
	echo "lamp: near-field refinement logged -> OK"
else
	echo "lamp: near-field refinement logged -> NG" >&2
	status=1
fi
# 2 mm でも閉じる (細分は光源のまわりだけ)
sed 's/^led = .*/led = 0.5 0.5 0.998 1.0 g iso/' "$SRC/lamp.ppfd" > "$WORK/lamp2mm.ppfd"
run lamp2mm.ppfd
chkabs "lamp: iso 2 mm below ceiling" "$(logval 'closure error')" 1e-5
# 天井近くの Lambert 光源 : 配光の縁 (水平面) が側壁をまたぐ (以前 1.5e-4)
sed 's/^led = .*/led = 0.5 0.5 0.98 1.0 g beam 1/' "$SRC/lamp.ppfd" > "$WORK/lampbeam.ppfd"
run lampbeam.ppfd
chkabs "lamp: beam 1 near ceiling" "$(logval 'closure error')" 1e-6
# 天井にちょうど置いた下向きの光源は受け付ける (天井へは出さない)
sed 's/^led = .*/led = 0.5 0.5 1.0 1.0 g beam 1/' "$SRC/lamp.ppfd" > "$WORK/lampceil.ppfd"
run lampceil.ppfd
chkabs "lamp: beam 1 on the ceiling" "$(logval 'closure error')" 1e-6
# 厚さ 0 の棚板の下に付けた下向きの光源 : 棚板の上は厳密に 0
sed -e 's/^led = .*/led = 0.5 0.5 0.5 1.0 g beam 1\noccluder = shelf 0 1 0 1 0.5 0.5 black/' \
    -e 's/^target = floor 0.0 8 8/target = floor 0.0 8 8\ntarget = above 0.7 8 8/' "$SRC/lamp.ppfd" > "$WORK/lampshelf.ppfd"
run lampshelf.ppfd
chkabs "lamp: under a shelf, none above" "$(sumrow above 5)" 0
chkabs "lamp: under a shelf closure" "$(logval 'closure error')" 1e-6
# 弾く置き方 : 天井の等方光源 / 天井へ傾けた光源 / 棚板の上の等方光源 / 箱の中 / チャンバの外
for v in iso tilt shelf box out; do
	case $v in
	iso)   l='led = 0.5 0.5 1.0 1.0 g iso' ;;
	tilt)  l='led = 0.5 0.5 1.0 1.0 g beam 1 dir 1 0 -1' ;;
	shelf) l='led = 0.5 0.5 0.5 1.0 g iso\noccluder = shelf 0 1 0 1 0.5 0.5 black' ;;
	box)   l='led = 0.5 0.5 0.45 1.0 g iso\noccluder = box 0.4 0.6 0.4 0.6 0.4 0.5 black' ;;
	out)   l='led = 0.5 0.5 1.2 1.0 g beam 1' ;;
	esac
	sed "s/^led = .*/$l/" "$SRC/lamp.ppfd" > "$WORK/lampbad_$v.ppfd"
	if (cd "$WORK" && "$OPPFD" "lampbad_$v.ppfd" > /dev/null 2>&1); then
		echo "lamp: on a surface ($v) rejected -> NG (accepted)" >&2
		status=1
	else
		echo "lamp: on a surface ($v) rejected -> OK"
	fi
done

echo "== (ag) leafscatter canopy crossed by an occluder (split there automatically) =="
# 散乱場はスラブごとに 1 本の鉛直カラムなので、群落を横切る棚板があると散乱光が
# カラムの中を通って棚板の向こうへ出ていた (光源が棚板の下だけでも上の測定面に
# 0.11 umol/m2/s)。いまは棚板の高さで自動で 2 枚に割って段として扱い、上は厳密に 0
sed -e 's/^canopy = 0.75 0.55 1.5 0.5 leaf/canopy = 0.75 0.55 1.5 0.5 leaf/' \
    -e '/^led = 0.6 0.4 0.95/d' -e 's/^canopy = 0.25 0.05 2.0 0.5 leaf/canopy = 0.50 0.05 2.0 0.5 leaf\ncanopy = 0.75 0.50 1.5 0.5 leaf/' \
    -e '/^canopy = 0.75 0.55/d' "$SRC/rack3.ppfd" > "$WORK/crossbad.ppfd"
sed -e '/^canopy = 0.75 0.50/d' -e 's/^canopy = 0.50 0.05 2.0 0.5 leaf/canopy = 0.75 0.05 2.0 0.5 leaf/' \
	"$WORK/crossbad.ppfd" > "$WORK/crossbad1.ppfd"
run crossbad.ppfd
chkabs "cross: split canopy, none above shelf" "$(sumrow b_top 5)" 0
chkabs "cross: split canopy closure" "$(logval 'closure error')" 1e-6
sed 's/^canopy = 0.75 0.05 2.0 0.5 leaf/canopy = 0.75 0.05 3.111111111111111 0.5 leaf/; s/^canopy = 0.75 0.50 .*//' "$WORK/crossbad1.ppfd" > "$WORK/crossauto.ppfd"
sed 's/^canopy = 0.75 0.50 1.5 /canopy = 0.75 0.50 1.111111111111111 /' "$WORK/crossbad.ppfd" > "$WORK/crosshand.ppfd"
run crosshand.ppfd
for t in $(awk -F, 'NR > 1 {print $1}' "$WORK/ppfd_summary.csv"); do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_cr$t.csv"; done
run crossauto.ppfd
if grep -q '1 canopy slabs were split into 2 pieces' "$WORK/ppfd.log"; then echo "cross: automatic split logged -> OK"
else echo "cross: automatic split logged -> NG" >&2; status=1; fi
chkabs "cross: automatic split, none above" "$(sumrow b_top 5)" 0
chkabs "cross: automatic == split by hand" "$(for t in $(awk -F, 'NR > 1 {print $1}' "$WORK/ppfd_summary.csv"); do maxdiff map_cr$t.csv ppfd_map_$t.csv; done | sort -g | tail -1)" 1e-9
# 光子追跡は群落を 3 次元で追うので受け付ける (棚板の上は厳密に 0)
sed 's/^photoperiod/montecarlo = 200000 1\nphotoperiod/' "$WORK/crossbad1.ppfd" > "$WORK/crossmc.ppfd"
run crossmc.ppfd
chkabs "cross: monte carlo, none above shelf" "$(sumrow b_top 5)" 0
# 箱・鉛直な仕切り・水平な板は割って解く (値は節 (bj) で確かめる)。斜めの板は弾く
for v in box divider panel tilted; do
	case $v in
	box)     o='occluder = box 0.3 0.6 0.3 0.6 0.10 0.20 white' ;;
	divider) o='occluder = wall2 0.7 0.7 0 1 0 0.5 white' ;;
	panel)   o='panel = p 0.2 0.2 0.15  0.8 0.2 0.15  0.2 0.8 0.15 white' ;;
	tilted)  o='panel = p 0.2 0.2 0.12  0.8 0.2 0.18  0.2 0.8 0.12 white' ;;
	esac
	sed "s/^occluder = shelf .*/&\n$o/" "$SRC/rack3.ppfd" > "$WORK/crossbad_$v.ppfd"
	if [ $v = tilted ]; then
		refused "cross: tilted panel through canopy rejected" 'passes through the canopy' crossbad_$v.ppfd
	else
		run "crossbad_$v.ppfd"
		chkabs "cross: $v through canopy, closure" "$(logval 'closure error')" 2e-3
	fi
done

echo "== (ah) spectrum partly outside the wavelength range =="
# range.ppfd : 3000 K の黒体 1 W を 400-700 nm で計算。範囲外の分は計算に乗らない
run range.ppfd
chk "range: blackbody PPF (exact)" "$(logval 'PPF (400-700nm)')" 0.4028691 2e-4
chk "range: in-range radiant flux" "$(logval 'radiant flux')" 0.08232771 1e-5
if grep -q 'spectrum "bb" : 91.77 % of its radiant flux lies outside' "$WORK/ppfd.log"; then
	echo "range: out-of-range part logged -> OK"
else
	echo "range: out-of-range part logged -> NG" >&2
	status=1
fi
chkabs "range: closure" "$(logval 'closure error')" 1e-6
# PPF は計算する波長範囲によらない
for w in "380 780 5" "300 2000 5"; do
	sed "s/^wavelength = .*/wavelength = $w/" "$SRC/range.ppfd" > "$WORK/range_w.ppfd"
	run range_w.ppfd
	chk "range: PPF with $w" "$(logval 'PPF (400-700nm)')" 0.4028691 2e-4
done
# ppf で与えた光源は範囲内の放射束で解くので PPF がそのまま出る
sed 's/^led = .*/led = 0.5 0.5 0.9 1.0 bb iso ppf 10/' "$SRC/range.ppfd" > "$WORK/range_ppf.ppfd"
run range_ppf.ppfd
chk "range: ppf-rated source" "$(logval 'PPF (400-700nm)')" 10 1e-9
# 単色光が PAR の端をまたぐ 2 ビンに配られると一部しか数えられないので警告する
# (5 nm 刻みで 402.5 nm の線は 75% : PPF 2.53 umol/s、正しくは 3.3646)。ビンの中心に乗る線は警告しない
sed -e 's/^spectrum = .*/spectrum = bb mono 402.5/' "$SRC/range.ppfd" > "$WORK/range_mono.ppfd"
(cd "$WORK" && "$OPPFD" range_mono.ppfd > /dev/null 2> range.err) || status=1
if grep -q 'line of spectrum "bb" is split across bins that straddle the PAR edge; PPF counts 75.0 %' "$WORK/ppfd.log"; then
	echo "range: mono line at PAR edge warned -> OK"
else
	echo "range: mono line at PAR edge warned -> NG" >&2
	status=1
fi
# ログだけでなく標準エラーにも出す (画面で気づけるように)。ずれない波長では黙っている
if grep -q 'PPF / PPFD count 75.0 % of the 402.5 nm line' "$WORK/range.err"; then
	echo "range: PAR edge line on stderr -> OK"
else
	echo "range: PAR edge line on stderr -> NG" >&2
	status=1
fi
sed -e 's/^spectrum = .*/spectrum = bb mono 405/' "$SRC/range.ppfd" > "$WORK/range_mono2.ppfd"
run range_mono2.ppfd
chk "range: mono 405 nm on a bin centre" "$(logval 'PPF (400-700nm)')" "$(awk 'BEGIN {printf "%.9g", 405e-3 / (6.62607015e-34 * 299792458 * 6.02214076e23)}')" 1e-5
if grep -q 'straddle the PAR edge' "$WORK/ppfd.log"; then
	echo "range: no warning on a bin centre -> NG" >&2
	status=1
else
	echo "range: no warning on a bin centre -> OK"
fi
# R:FR の 10 nm 帯より粗い刻みは警告する
sed 's/^wavelength = .*/wavelength = 380 780 20/' "$SRC/range.ppfd" > "$WORK/range_coarse.ppfd"
run range_coarse.ppfd
if grep -q 'coarser than the 10 nm R:FR bands' "$WORK/ppfd.log"; then
	echo "range: coarse step warned -> OK"
else
	echo "range: coarse step warned -> NG" >&2
	status=1
fi
# 400-700 nm を覆わない範囲は警告する (PPF は計算した部分だけ)
sed 's/^wavelength = .*/wavelength = 450 650 5/' "$SRC/range.ppfd" > "$WORK/range_narrow.ppfd"
run range_narrow.ppfd
if grep -q 'does not cover 400 - 700 nm' "$WORK/ppfd.log"; then
	echo "range: narrow range warned -> OK"
else
	echo "range: narrow range warned -> NG" >&2
	status=1
fi

echo "== (ai) highly reflective cavities (convergence) and physically invalid inputs =="
# cavity.ppfd を白いフィルム ρ = 0.99 に : 壁の平均入射放射照度 = Φ / (A (1 - ρ))。
# 以前は反復の 1 回の変化だけで止め (上限 200 回)、残りの誤差 1/(1 - ρ) 倍を
# 見落として -13% のまま黙って出していた。いまは残りの誤差で判定する
sed 's/gray 0\.9$/gray 0.99/' "$SRC/cavity.ppfd" > "$WORK/cavity99.ppfd"
run cavity99.ppfd
chk "conv: rho 0.99 mean wall irradiance" "$(logval 'mean wall irrad.')" \
	"$(awk 'BEGIN {a = 2 * (1.2 * 0.6 + 1.2 * 0.5 + 0.6 * 0.5); printf "%.9g", 1.0 / (a * (1 - 0.99))}')" 1e-4
chkabs "conv: rho 0.99 closure" "$(logval 'closure error')" 1e-5
# 反復の上限で止まったら警告する (収束していない解を黙って出さない)
sed 's/^photoperiod/solver = 200 1e-6\nphotoperiod/' "$WORK/cavity99.ppfd" > "$WORK/cavity99cap.ppfd"
run cavity99cap.ppfd
if grep -q 'WARNING : radiosity did not converge' "$WORK/ppfd.log"; then
	echo "conv: non-convergence warned -> OK"
else
	echo "conv: non-convergence warned -> NG" >&2
	status=1
fi
# 物理的にありえない入力は弾く : 反射率 > 1 / < 0、葉の ρ + τ > 1、負の LAI、
# 負の放射束、チャンバの外の測定面、同じ名前の測定面、光を吸収する面が無いキャビティ
for v in rho neg leaf lai flux tout tz dup lossless; do
	case $v in
	rho)      e='s/gray 0\.9$/gray 1.2/' ;;
	neg)      e='s/gray 0\.9$/gray -0.1/' ;;
	leaf)     e='s/^photoperiod/material = leaf gray 0.7 0.6\ncanopy = 0.2 0.0 2.0 0.5 leaf\nphotoperiod/' ;;
	lai)      e='s/^photoperiod/material = leaf gray 0.1 0.1\ncanopy = 0.2 0.0 -2.0 0.5 leaf\nphotoperiod/' ;;
	flux)     e='s/^led = 0.6 0.3 0.25 1.0/led = 0.6 0.3 0.25 -1.0/' ;;
	tout)     e='s/^target      = mid 0.25 5 5/target = mid 0.25 5 5 0.5 1.5 0 0.6/' ;;
	tz)       e='s/^target      = mid 0.25 5 5/target = mid 0.75 5 5/' ;;
	dup)      e='s/^target      = mid 0.25 5 5/&\ntarget = mid 0.1 5 5/' ;;
	lossless) e='s/gray 0\.9$/gray 1.0/' ;;
	esac
	sed "$e" "$SRC/cavity.ppfd" > "$WORK/invalid_$v.ppfd"
	if (cd "$WORK" && "$OPPFD" "invalid_$v.ppfd" > /dev/null 2>&1); then
		echo "invalid: $v rejected -> NG (accepted)" >&2
		status=1
	else
		echo "invalid: $v rejected -> OK"
	fi
done

echo "== (aj) misspelled keys and malformed lines are warned (not silently ignored) =="
# 知らないキーは前方互換のため読み飛ばすが、綴りの誤りで意図した設定が既定値のまま
# 計算されないよう、行番号と近いキーをログに出す (photoperiod の誤りで DLI が 33% ずれる)
sed -e 's/^photoperiod/photoperoid/' -e 's/^target      = mid 0.25 5 5/&\nleafscatter on/' "$SRC/cavity.ppfd" > "$WORK/typo.ppfd"
run typo.ppfd
if grep -q 'unknown key "photoperoid" ignored (did you mean "photoperiod"?)' "$WORK/ppfd.log"; then
	echo "typo: misspelled key warned -> OK"
else
	echo "typo: misspelled key warned -> NG" >&2
	status=1
fi
if grep -q 'not of the form "key = value", ignored : leafscatter on' "$WORK/ppfd.log"; then
	echo "typo: malformed line warned -> OK"
else
	echo "typo: malformed line warned -> NG" >&2
	status=1
fi
# 正しい入力では警告しない
run cavity.ppfd
if grep -q 'input warning' "$WORK/ppfd.log"; then
	echo "typo: no warning on a valid input -> NG" >&2
	status=1
else
	echo "typo: no warning on a valid input -> OK"
fi

echo "== (ak) unreadable numbers, wrong value counts and duplicate names are rejected =="
# 以前は atof / atoi が読めない文字を黙って 0 や途中までの値にしていた
# (100mW -> 100 W、l.0 -> 0 W、O.9 -> 0)。個数の足りない範囲・div は組ごと無視、
# 2 つ目の同名の材料も無視、降順の表は全波長が先頭の値になっていた
sed 's/^photoperiod = 16/photoperiod = 16   # h/' "$SRC/cavity.ppfd" > "$WORK/num_ok.ppfd"
run num_ok.ppfd
chk "number: trailing comment accepted" "$(logval 'absorbed by walls')" 1.0 1e-4
for v in unit letter nan int count div opt dup order pair wl per scat; do
	case $v in
	unit)   e='s/^led = 0.6 0.3 0.25 1.0/led = 0.6 0.3 0.25 100mW/' ;;
	letter) e='s/gray 0\.9$/gray O.9/' ;;
	nan)    e='s/^led = 0.6 0.3 0.25 1.0/led = 0.6 0.3 0.25 nan/' ;;
	int)    e='s/mid 0.25 5 5/mid 0.25 5.5 5/' ;;
	count)  e='s/mid 0.25 5 5/mid 0.25 5 5 0 0.5/' ;;
	div)    e='s/^wall .*/wall = all white div 8/' ;;
	opt)    e='s/gray 0\.9$/gray 0.7 specualr 0.2/' ;;
	dup)    e='s/^wall .*/material = white gray 0.2\n&/' ;;
	order)  e='s/gray 0\.9$/table 700:0.9 400:0.1/' ;;
	pair)   e='s/gray 0\.9$/table 400:0.9 700;0.1/' ;;
	wl)     e='s/^wavelength .*/wavelength = 400 700/' ;;
	per)    e='s/^photoperiod .*/photoperiod = 30/' ;;
	scat)   e='s/^photoperiod .*/leafscatter = ture/' ;;
	esac
	sed "$e" "$SRC/cavity.ppfd" > "$WORK/num_$v.ppfd"
	if cmp -s "$SRC/cavity.ppfd" "$WORK/num_$v.ppfd" || (cd "$WORK" && "$OPPFD" "num_$v.ppfd" > /dev/null 2>&1); then
		echo "number: $v rejected -> NG (accepted)" >&2
		status=1
	else
		echo "number: $v rejected -> OK"
	fi
done
# 組み込みの black を定義し直せる (以前は無視されて 0 のまま)
sed -e 's/^material = white/material = black/' -e 's/all white/all black/' "$SRC/cavity.ppfd" > "$WORK/num_black.ppfd"
run num_black.ppfd
chk "number: black redefined (rho 0.9)" "$(logval 'mean wall irrad.')" "$(awk 'BEGIN {printf "%.9g", 1.0 / (3.24 * 0.1)}')" 1e-4
# EULUMDAT の小数点のコンマ : 点で書いた同じファイルと一致 (以前は 12,5 を 12 と読み PPFD -30%)
sed 's/ies iso\.ies/ldt asym.ldt/' "$SRC/photometry.ppfd" > "$WORK/ldt_dot.ppfd"
run ldt_dot.ppfd
cp "$WORK/ppfd_map_floor.csv" "$WORK/map_ldtdot.csv"
sed 's/\./,/g' "$SRC/asym.ldt" > "$WORK/comma.ldt"
sed 's/ies iso\.ies/ldt comma.ldt/' "$SRC/photometry.ppfd" > "$WORK/ldt_comma.ppfd"
run ldt_comma.ppfd
chkabs "LDT decimal comma == point" "$(maxdiff map_ldtdot.csv ppfd_map_floor.csv)" 0

echo "== (al) scattered light inside the canopy: two-stream == monte carlo =="
# 拡散光は斜めにも進むので消散係数はビームの 2 倍 (半球で一様な放射輝度)。以前は係数 1 で
# 散乱光が抜けすぎ、群落の下が LAI 3 で +12.6%、LAI 5・ω 0.5 で +79% だった (収支は閉じる)
cat > "$WORK/diffus.ppfd" <<'EOT'
OpenPPFD 1 0
wavelength = 540 570 15
chamber = 1.5 1.5 1.2
patchdiv = 6 6
spectrum = g mono 555
material = w gray 0.7
material = leaf gray 0.1 0.08
wall = all w
led = 0.5 0.7 1.1 1 g beam 1
canopy = 0.6 0.2 3 0.5 leaf
leafscatter = on
leafdiv = 1 1
target = below 0.1 12 12
target = above 0.8 12 12
end
EOT
sed -e 's/^canopy .*/canopy = 0.6 0.2 5 0.5 leaf/' -e 's/gray 0.1 0.08/gray 0.25 0.25/' "$WORK/diffus.ppfd" > "$WORK/diffus5.ppfd"
for v in diffus diffus5; do
	sed 's/^leafscatter .*/montecarlo = 4000000 3/' "$WORK/$v.ppfd" > "$WORK/${v}mc.ppfd"
	run "${v}mc.ppfd"
	mcb=$(sumrow below 5); mca=$(sumrow above 5)
	run "$v.ppfd"
	chk "$v: below canopy == mc" "$(sumrow below 5)" "$mcb" 6e-2
	chk "$v: above canopy == mc" "$(sumrow above 5)" "$mca" 1e-2
	chkabs "$v: closure" "$(logval 'closure error')" 1e-5
done

echo "== (am) lamp closer to a target than one cell is warned =="
# 測定面の値はマスの中心の値なので、光源がマス 1 個より近いと平均が決まらない
# (20 x 20 で -38%)。警告し、勧める分割にすると細かい分割の平均と一致する
cat > "$WORK/close.ppfd" <<'EOT'
OpenPPFD 1 0
wavelength = 540 570 15
chamber = 1 1 1
material = k gray 0
wall = all k
spectrum = g mono 555
led = 0.513 0.487 0.51 1 g beam 1
target = t 0.5 20 20
end
EOT
run close.ppfd
if grep -q 'WARNING : target "t" .*use about 150 x 150' "$WORK/ppfd.log"; then
	echo "close lamp: warned -> OK"
else
	echo "close lamp: warned -> NG" >&2
	status=1
fi
sed 's/^target .*/target = t 0.5 500 500/' "$WORK/close.ppfd" > "$WORK/close5.ppfd"
run close5.ppfd
fine=$(sumrow t 5)
sed 's/^target .*/target = t 0.5 150 150/' "$WORK/close.ppfd" > "$WORK/close1.ppfd"
run close1.ppfd
chk "close lamp: suggested cells" "$(sumrow t 5)" "$fine" 1e-2
if grep -q 'WARNING : target' "$WORK/ppfd.log"; then
	echo "close lamp: no warning when resolved -> NG" >&2
	status=1
else
	echo "close lamp: no warning when resolved -> OK"
fi

echo "== (an) box standing on the floor: visibility counts only rays in front of both faces =="
# 可視率は両方の面の表側にある光線だけで数える。以前は箱の面の裏側へ回った部分を
# 形態係数と可視率の両方で引き、行和が 4.3% 足りず収支が -0.62% だった
cat > "$WORK/boxvis.ppfd" <<'EOT'
OpenPPFD 1 0
wavelength = 540 570 15
chamber = 1.19 1.49 1.47
patchdiv = 8 8
spectrum = g mono 555
material = w gray 0.8
material = f gray 0.4
wall = all w
wall = floor f
led = 0.778 0.651 1.219 1 g beam 1
occluder = b 0.143 0.54 0.224 1.015 0 0.662 w
target = up 0.926 12 12
end
EOT
run boxvis.ppfd
chkabs "box: closure" "$(logval 'closure error')" 1e-3
chkabs "box: form factor row sums" "$(sed -n 's/.*row sum error = \([^,]*\),.*/\1/p' "$WORK/ppfd.log")" 1.2e-2

echo "== (ao) shadow edges crossing the target cells (targetsub) =="
# 中心 1 点だと影の縁がまたぐマスは全体が明か暗になる。targetsub はマスの中で直接光を平均する。
# 黒い箱 + 点光源 + 板の床の平均は解析解がある : 全体の矩形の形態係数から影の矩形の分を引く
# (Lambert の点光源なので cos^2 / (pi r^2) の積分)。誤差は点の間隔に比例する
cat > "$WORK/sub1.ppfd" <<'EOT'
OpenPPFD 1 0
wavelength = 540 570 15
chamber = 1 1 1
patchdiv = 4 4
spectrum = g mono 555
material = k gray 0
wall = all k
led = 0.52 0.47 0.9 1 g beam 1
occluder = plate 0.31 0.64 0.27 0.71 0.4 0.4 k
target = t 0.05 6 6
sensor = s 0 0 0.05 1 0 0.05 0 1 0.05 6 6
end
EOT
sed 's/^patchdiv .*/&\ntargetsub = 64/' "$WORK/sub1.ppfd" > "$WORK/sub64.ppfd"
sed 's/^patchdiv .*/&\ntargetsub = 16/' "$WORK/sub1.ppfd" > "$WORK/sub16.ppfd"
sed 's/^patchdiv .*/&\ntargetsub = 0/' "$WORK/sub1.ppfd" > "$WORK/sub0.ppfd"
exact=$(awk 'function at(x) {return atan2(x, 1)}
function g(a, b,  p, q) {p = sqrt(a*a + h*h); q = sqrt(b*b + h*h); return (a/p*at(b/p) + b/q*at(a/q)) / (2*pi)}
function f(x0, x1, y0, y1) {return g(x1-sx, y1-sy) - g(x0-sx, y1-sy) - g(x1-sx, y0-sy) + g(x0-sx, y0-sy)}
BEGIN {pi = atan2(0, -1); h = 0.85; m = h / 0.5; sx = 0.52; sy = 0.47
k = 555e-9 / (6.62607015e-34 * 299792458 * 6.02214076e23) * 1e6
printf "%.9g", k * (f(0, 1, 0, 1) - f(sx + (0.31-sx)*m, sx + (0.64-sx)*m, sy + (0.27-sy)*m, sy + (0.71-sy)*m))}')
run sub64.ppfd
chk "targetsub 64 == closed form" "$(sumrow t 5)" "$exact" 5e-3
run sub1.ppfd
if grep -q 'WARNING : target "t" : shadow, beam or object edges' "$WORK/ppfd.log"; then
	echo "targetsub: edge crossing warned -> OK"
else
	echo "targetsub: edge crossing warned -> NG" >&2
	status=1
fi
run sub16.ppfd
chk "targetsub 16 == closed form" "$(sumrow t 5)" "$exact" 5e-3
chk "targetsub: sensor == target" "$(sumrow s 5)" "$(sumrow t 5)" 1e-5
if grep -q 'WARNING : target' "$WORK/ppfd.log"; then
	echo "targetsub: no warning when averaged -> NG" >&2
	status=1
else
	echo "targetsub: no warning when averaged -> OK"
fi
if (cd "$WORK" && "$OPPFD" sub0.ppfd > /dev/null 2>&1); then
	echo "targetsub: 0 rejected -> NG" >&2
	status=1
else
	echo "targetsub: 0 rejected -> OK"
fi

echo "== (ap) scattered light lost to the side walls beside the canopy =="
# 節だけを取り出しても動くように、(al) の入力をここでも書く
cat > "$WORK/diffus.ppfd" <<'EOT'
OpenPPFD 1 0
wavelength = 540 570 15
chamber = 1.5 1.5 1.2
patchdiv = 6 6
spectrum = g mono 555
material = w gray 0.7
material = leaf gray 0.1 0.08
wall = all w
led = 0.5 0.7 1.1 1 g beam 1
canopy = 0.6 0.2 3 0.5 leaf
leafscatter = on
leafdiv = 1 1
target = below 0.1 12 12
target = above 0.8 12 12
end
EOT
# 群落の高さにある側壁へ当たる散乱光。以前は数えず、幅 0.8 m・散乱の強い葉 (遠赤) で群落の下が
# +36%、中が +18% だった。遠赤だけが多く出るので R:FR もずれる (R:FR は 1 波長ずつの比で見る)
sed -e 's/^chamber .*/chamber = 0.8 0.8 1.2/' -e 's/^led .*/led = 0.4 0.4 1.1 1 g beam 1/' \
	-e 's/gray 0.1 0.08/gray 0.45 0.4/' -e 's/^material = w .*/material = w gray 0.0/' \
	-e 's/^target = above .*/target = mid 0.4 12 12/' "$WORK/diffus.ppfd" > "$WORK/sidewall.ppfd"
sed 's/^leafscatter .*/montecarlo = 4000000 3/' "$WORK/sidewall.ppfd" > "$WORK/sidewallmc.ppfd"
run sidewallmc.ppfd
mcb=$(sumrow below 5); mcm=$(sumrow mid 5)
run sidewall.ppfd
chk "side walls: below canopy == mc" "$(sumrow below 5)" "$mcb" 6e-2
chk "side walls: inside canopy == mc" "$(sumrow mid 5)" "$mcm" 6e-2
chkabs "side walls: closure" "$(logval 'closure error')" 1e-5

echo "== (aq) scattered light leaving the open sides of a bed =="
# 通路に面したベッドの側面から出る散乱光。以前は数えず、ベッドの横の鉛直な測定面が -14%、
# 側面に仕切りを付けたベッドの下が +24% だった (R:FR はベッドの横で 7-16% ずれていた)
cat > "$WORK/bedside.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.2 1.0 1.0
patchdiv   = 8 8
spectrum = g mono 555
material = black gray 0
material = grey  gray 0.5
material = leaf  gray 0.45 0.4
wall = all black
led = 0.35 0.5 0.9 1 g beam 1
canopy = 0.6 0.2 3 0.5 leaf 0.2 0.5 0.2 0.8
leafscatter = on
leafdiv = 1 1
target = below 0.1 12 10
sensor = side 0.7 0.2 0.2 0.7 0.2 0.6 0.7 0.8 0.2 8 8
end
EOT
sed 's/^canopy.*/&\noccluder = part 0.5 0.5 0 1 0 1 grey/' "$WORK/bedside.ppfd" > "$WORK/bedpart.ppfd"
for v in bedside bedpart; do
	sed 's/^leafscatter .*/montecarlo = 4000000 3/' "$WORK/$v.ppfd" > "$WORK/${v}mc.ppfd"
	run "${v}mc.ppfd"
	mcb=$(sumrow below 5); mcs=$(sumrow side 5)
	run "$v.ppfd"
	chk "$v: below canopy == mc" "$(sumrow below 5)" "$mcb" 4e-2
	# 仕切り (側面にぴったり接する厚さ 0 の板) の向こうへは厳密に漏れない
	if [ "$v" = bedside ]; then chk "$v: beside bed == mc" "$(sumrow side 5)" "$mcs" 4e-2
	else chkabs "$v: nothing behind the partition" "$(sumrow side 5)" 0; fi
	chkabs "$v: closure" "$(logval 'closure error')" 1e-5
done

echo "== (ar) unevenly lit canopy (leafdiv : lateral columns with diffusion) =="
# 対称な光源なら 2 x 2 に割った 4 本のカラムは同じ解 = 断面全体の 1 枚 (横の拡散は 0)
run bedscat.ppfd
for t in above mid below; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_ld$t.csv"; done
sed 's/^leafdiv .*/leafdiv = 2 2/' "$SRC/bedscat.ppfd" > "$WORK/leafdiv22.ppfd"
run leafdiv22.ppfd
for t in above mid below; do
	chkabs "leafdiv: 2x2 == one column ($t)" "$(maxdiff map_ld$t.csv ppfd_map_$t.csv)" 1e-6
done
# 広いベッドの左の方だけを照らす。横に一様とみなすと、暗い右の側面からも平均の明るさで
# 散乱光が出る (測定面 side が 2 倍)。割って書いたベッド = leafdiv
cat > "$WORK/uneven.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.9 1.0 1.0
patchdiv   = 8 8
spectrum = g mono 555
material = black gray 0
material = leaf  gray 0.45 0.4
wall = all black
led = 0.8 0.4 0.95 1 g beam 2
canopy = 0.56 0.41 3.7 0.5 leaf 0 1.79 0.03 0.78
leafscatter = on
leafdiv = 1 1
target = up 0.7 12 10
sensor = side 1.83 0.03 0.42 1.83 0.03 0.56 1.83 0.78 0.42 8 8
end
EOT
sed 's/^leafscatter .*/montecarlo = 6000000 3/' "$WORK/uneven.ppfd" > "$WORK/unevenmc.ppfd"
run unevenmc.ppfd
mcs=$(sumrow side 5)
(cd "$WORK" && "$OPPFD" uneven.ppfd > /dev/null 2> uneven.err)
if grep -q 'lit unevenly' "$WORK/uneven.err"; then
	echo "leafdiv: uneven light warned -> OK"
else
	echo "leafdiv: uneven light warned -> NG" >&2
	status=1
fi
sed 's/^leafdiv .*/leafdiv = 8 4/' "$WORK/uneven.ppfd" > "$WORK/uneven84.ppfd"
run uneven84.ppfd
chk "leafdiv: dark side == mc" "$(sumrow side 5)" "$mcs" 6e-2
chkabs "leafdiv: closure" "$(logval 'closure error')" 1e-5
awk '/^canopy/ {for (i = 0; i < 2; i++) printf "canopy = 0.56 0.41 3.7 0.5 leaf %.4f %.4f 0.03 0.78\n", 0.895 * i, 0.895 * (i + 1); next} {print}' \
	"$WORK/uneven.ppfd" > "$WORK/unevenb.ppfd"
run unevenb.ppfd
cp "$WORK/ppfd_map_side.csv" "$WORK/map_ldside.csv"
sed 's/^leafdiv .*/leafdiv = 2 1/' "$WORK/uneven.ppfd" > "$WORK/uneven21.ppfd"
run uneven21.ppfd
chkabs "leafdiv: 2x1 == two beds" "$(maxdiff map_ldside.csv ppfd_map_side.csv)" 1e-6

echo "== (as) reading tables and writing results =="
# 入出力の端で黙って別の値になっていたもの。iocase <名前> <spectrum 行> [追加の行] で
# 入力を作り、iorun が終了コードと標準エラーを残す
iocase() {
	{
		echo "OpenPPFD 1 0"
		echo "wavelength = 380 780 5"
		echo "patchdiv = 3 3"
		echo "$2"
		echo "led = 0.5 0.5 0.9 10 s ${4}"
		echo "target = t 0.1 4 4"
		[ -z "$3" ] || echo "$3"
		echo "end"
	} > "$WORK/$1.ppfd"
}
iorun() {
	iorc=0
	(cd "$WORK" && "$OPPFD" "$1.ppfd" > /dev/null 2> io.err) || iorc=$?
}
iook() {
	if [ "$2" -eq 1 ]; then echo "io: $1 -> OK"; else echo "io: $1 -> NG" >&2; status=1; fi
}
# ioreject <名前> <標準エラーに出る語> / iowarn <同> (計算は続ける)
ioreject() {
	iorun "$1"
	if [ "$iorc" -ne 0 ] && grep -q "$2" "$WORK/io.err"; then iook "$1 rejected" 1; else iook "$1 rejected" 0; fi
}
iowarn() {
	iorun "$1"
	if [ "$iorc" -eq 0 ] && grep -q "$2" "$WORK/io.err" && grep -q "$2" "$WORK/ppfd.log"; then
		iook "$1 warned" 1; else iook "$1 warned" 0; fi
}
# 1 nm 刻みの表 (1 行 8900 文字。BUFSIZ は glibc 8192、macOS 1024、MSVC 512) = 同じ値のファイル
awk 'BEGIN {for (l = 380; l <= 780; l++) printf "%d %.15f\n", l, 1e-3 + exp(-((l - 450) / 15)^2) + exp(-((l - 660) / 20)^2) + exp(-((l - 775) / 5)^2)}' > "$WORK/spd.txt"
iocase tabfile "spectrum = s file spd.txt"
iocase tabline "spectrum = s table $(awk '{printf " %s:%s", $1, $2}' "$WORK/spd.txt")"
sed 's/ /,/' "$WORK/spd.txt" > "$WORK/spdcsv.txt"
iocase tabcsv "spectrum = s file spdcsv.txt"
run tabfile.ppfd; cp "$WORK/ppfd_map_t.csv" "$WORK/map_io.csv"
run tabline.ppfd; chkabs "io: long line == file" "$(maxdiff map_io.csv ppfd_map_t.csv)" 0
run tabcsv.ppfd;  chkabs "io: csv == file" "$(maxdiff map_io.csv ppfd_map_t.csv)" 0
# 小数点のコンマ (以前は整数部だけ : 照度 -61%)、読めない行 (以前は行ごと捨てた : +24%)
tr . , < "$WORK/spd.txt" > "$WORK/spdcomma.txt"
sed 's/^660 1\./660 l./' "$WORK/spd.txt" > "$WORK/spdbad.txt"
iocase comma "spectrum = s file spdcomma.txt"; ioreject comma "decimal comma"
iocase badrow "spectrum = s file spdbad.txt";  ioreject badrow "line 281"
# PAR の光を出さない光源の ppf (以前は消灯)、CSV のファイル名にならない名前
iocase ppfdark "spectrum = s mono 750" "" "ppf 100"; ioreject ppfdark "ppf given for a spectrum"
iocase slash "spectrum = s mono 555" "target = a/b 0.2 4 4"; ioreject slash "cannot be used"
# 700 nm で 0 に落ちない表は 780 nm まで端の値が続く
iocase tail "spectrum = s table 400:0 660:1 700:0.5"; iowarn tail "held outside"
iocase twice "spectrum = s mono 555" "patchdiv = 4 4"; iowarn twice "already given on line 3"
sed '/^end/d' "$WORK/tail.ppfd" > "$WORK/noend.ppfd"; iowarn noend "cut short"
{ cat "$WORK/tail.ppfd"; echo "photoperiod = 8"; } > "$WORK/afterend.ppfd"; iowarn afterend "after \"end\""
# 消費電力を一部の光源にだけ書いても効率は書いた光源のもの (以前は 2 倍)
iocase onelamp "spectrum = s mono 555" "" "input 20"; run onelamp.ppfd; e1=$(logval "photon efficacy")
iocase twolamp "spectrum = s mono 555" "led = 0.3 0.3 0.9 10 s" "input 20"; run twolamp.ppfd
chk "io: efficacy of rated lamps" "$(logval "photon efficacy")" "$e1" 1e-9
# 書けなかったら正常終了と言わない
mkdir -p "$WORK/ppfd_map_nofile.csv"
iocase nofile "spectrum = s mono 555" "target = nofile 0.2 4 4"; iorun nofile
if [ "$iorc" -ne 0 ] && ! grep -q "normal end" "$WORK/ppfd.log"; then iook "unwritable csv is an error" 1; else iook "unwritable csv is an error" 0; fi

echo "== (at) light varying inside wall patches and cells cut by objects =="
# 測定面を箱が横切る。箱の中は光が届かず、マスの中で間接光も途切れる。箱の辺に
# そろえた細かい測定面の平均 (マスが切れないので正しい) = 粗い測定面 + targetsub
cat > "$WORK/cutcell.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.0 1.0 1.0
patchdiv   = 6 6
spectrum = g mono 555
material = w gray 0.8
material = q gray 0.5
wall = all w
led = 0.5 0.5 0.7 1 g beam 1 dir 0 0 1
occluder = box 0.4 0.6 0.4 0.6 0.2 0.5 q
target = fine 0.35 50 50
target = coarse 0.35 6 6
end
EOT
(cd "$WORK" && "$OPPFD" cutcell.ppfd > /dev/null 2> cutcell.err)
if grep -q 'target "coarse".*object edges' "$WORK/cutcell.err" && ! grep -q 'target "fine"' "$WORK/cutcell.err"; then
	echo "cut cells: only the coarse target warned -> OK"
else
	echo "cut cells: only the coarse target warned -> NG" >&2
	status=1
fi
qf=$(sumrow fine 5)
sed 's/^patchdiv .*/&\ntargetsub = 8/; /^target = fine/d' "$WORK/cutcell.ppfd" > "$WORK/cutcell8.ppfd"
run cutcell8.ppfd
chk "cut cells: targetsub == aligned fine cells" "$(sumrow coarse 5)" "$qf" 1e-2
# 配光の縁が壁のパッチの途中を通る。器具より上の下向きの測定面には反射光だけが届く。
# 粗い分割 + patchsub = 細かい分割
cat > "$WORK/patchsub.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.0 1.0 1.0
patchdiv   = 6 6
spectrum = g mono 555
material = w gray 0.6
wall = all w
led = 0.5 0.7 0.8 1 g beam 0
sensor = up 0.1 0.1 0.85 0.1 0.9 0.85 0.9 0.1 0.85 6 6
end
EOT
(cd "$WORK" && "$OPPFD" patchsub.ppfd > /dev/null 2> patchsub.err)
if grep -q 'wall patches are coarse' "$WORK/patchsub.err"; then
	echo "patchsub: coarse patches warned -> OK"
else
	echo "patchsub: coarse patches warned -> NG" >&2
	status=1
fi
sed 's/^patchdiv .*/patchdiv = 16 16/' "$WORK/patchsub.ppfd" > "$WORK/patchsubf.ppfd"
run patchsubf.ppfd
qf=$(sumrow up 5)
sed 's/^patchdiv .*/&\npatchsub = 4/' "$WORK/patchsub.ppfd" > "$WORK/patchsub4.ppfd"
run patchsub4.ppfd
chk "patchsub: coarse + patchsub == fine patches" "$(sumrow up 5)" "$qf" 1e-2
sed 's/^patchdiv .*/&\npatchsub = 0/' "$WORK/patchsub.ppfd" > "$WORK/patchsub0.ppfd"
if (cd "$WORK" && "$OPPFD" patchsub0.ppfd > /dev/null 2>&1); then
	echo "patchsub: 0 rejected -> NG" >&2
	status=1
else
	echo "patchsub: 0 rejected -> OK"
fi
# 鏡面の壁 = 2 倍の幾何 (小区画も鏡像で折り返す)
cat > "$WORK/psmir.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 0.8 1.0 1.0
patchdiv   = 4 4
patchsub   = 2
spectrum = g mono 555
material = w gray 0.5
material = m gray 0 specular 1
wall = all w
wall = xmin m
led = 0.31 0.45 0.8 1 g beam 1
occluder = s 0.2 0.47 0.23 0.71 0.33 0.33 w
target = low 0.13 6 6
end
EOT
sed -e 's/^chamber .*/chamber = 1.6 1.0 1.0/' -e '/^wall = xmin/d' \
	-e 's/^led .*/led = 1.11 0.45 0.8 1 g beam 1\nled = 0.49 0.45 0.8 1 g beam 1/' \
	-e 's/^occluder .*/occluder = s 1.0 1.27 0.23 0.71 0.33 0.33 w\noccluder = r 0.33 0.6 0.23 0.71 0.33 0.33 w/' \
	-e 's/^wall = all w/&\nwall = ymin w div 4 8\nwall = ymax w div 8 4\nwall = zmin w div 8 4\nwall = zmax w div 4 8/' \
	-e 's/^target .*/target = low 0.13 6 6 0.8 1.6 0 1/' "$WORK/psmir.ppfd" > "$WORK/psmirref.ppfd"
run psmirref.ppfd
cp "$WORK/ppfd_map_low.csv" "$WORK/map_psref.csv"
run psmir.ppfd
chkabs "patchsub: mirror == doubled box" "$(maxdiff map_psref.csv ppfd_map_low.csv)" 1e-5
# 棚板の下の暗い床 : 狭いすき間から入る反射光だけが届く。壁のパッチとマスの中の反射光の
# 明暗を分けないと光子追跡より 2 〜 3% 明るい (patchsub = 4 で直接光だけを分けても残る)
cat > "$WORK/under.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.143 1.743 1.283
patchdiv   = 6 6
spectrum = g mono 555
material = w gray 0.3
material = q gray 0.8
wall = all w
led = 0.489 0.665 1.026 1 g beam 3
occluder = s 0.227 1.109 0.112 1.58 0.381 0.381 q
target = low 0.189 12 12
end
EOT
sed 's/^patchdiv .*/&\nmontecarlo = 12000000 5/' "$WORK/under.ppfd" > "$WORK/undermc.ppfd"
run undermc.ppfd
qf=$(sumrow low 5)
sed 's/^patchdiv .*/&\ntargetsub = 8\npatchsub = 2/' "$WORK/under.ppfd" > "$WORK/under2.ppfd"
run under2.ppfd
chk "patchsub: dark floor under a shelf == mc" "$(sumrow low 5)" "$qf" 1.2e-2

echo "== (au) warnings when targetsub / patchsub are still too coarse =="
# 水平すれすれの配光の縁 : targetsub = 8 でも 3% ずれる
cat > "$WORK/graze8.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 2.216 1.491 1.488
patchdiv   = 4 4
targetsub  = 8
spectrum = g mono 555
material = w gray 0
wall = all w
led = 1.456 0.544 1.1904 1 g beam 0 dir 1.168 0.480 -1.000
sensor = up 0.1 0.1 1.2648 0.1 1.391 1.2648 2.116 0.1 1.2648 12 12
end
EOT
sed 's/^targetsub .*/targetsub = 24/' "$WORK/graze8.ppfd" > "$WORK/graze24.ppfd"
warned "targetsub: 8 is too coarse, warned" graze8.ppfd 'even with targetsub = 8' 1
warned "targetsub: 24 is enough, quiet" graze24.ppfd 'warning : target' 0
# 群落の下の床 : 群落のまわりの格子を細かくしたので既定で足りる (光学厚さ 1 ごとの線では 1% ずれて警告した。
# 反射光の明暗の警告は下の shade1 が縛る)
cat > "$WORK/reflect.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.343 0.874 1.728
patchdiv   = 6 6
specbounce = 3
spectrum = g mono 555
material = w gray 0.85
material = m gray 0.05 specular 0.85
material = lf gray 0
wall = all w
wall = zmin m
canopy = 0.441 0.108927 2.361 0.5 lf
led = 0.723 0.42 1.3824 1 g ies bandB.ies dir -1.325 1.233 -0.834
target = low 0.241 12 12
end
EOT
sed 's/^patchdiv .*/&\npatchsub = 4\ntargetsub = 4/' "$WORK/reflect.ppfd" > "$WORK/reflect4.ppfd"
run reflect4.ppfd
qr=$(sumval 5)
warned "wall patches beside a canopy: quiet" reflect.ppfd 'wall patches are coarse' 0
chk "wall patches beside a canopy: 6 x 6 is enough" "$(sumval 5)" "$qr" 7e-3
# 棚板の下の暗い床 ((at) と同じ配置)
cat > "$WORK/shade2.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.143 1.743 1.283
patchdiv   = 6 6
targetsub  = 8
patchsub   = 2
spectrum = g mono 555
material = w gray 0.3
material = q gray 0.8
wall = all w
led = 0.489 0.665 1.026 1 g beam 3
occluder = s 0.227 1.109 0.112 1.58 0.381 0.381 q
target = low 0.189 12 12
end
EOT
warned "patchsub: 2 is enough, quiet" shade2.ppfd 'warning : target' 0
# 同じ配置で壁の反射率 0.6、patchsub なし : 光子追跡より 3% 明るい。明暗が反射をくり返して
# 効く分まで見積もらないと 0.7% とみなして警告が出ない
sed -e '/^patchsub/d' -e 's/^material = w .*/material = w gray 0.6/' "$WORK/shade2.ppfd" > "$WORK/shade1.ppfd"
warned "patchsub: dark floor without it, warned" shade1.ppfd 'wall patches are coarse' 1
# 棚板の下へほとんど光が届かない配置を粗い 4 x 4 で : patchsub = 2 でも光子追跡より 2.7% 明るい
sed -e 's/^chamber .*/chamber = 1.266 1.078 1.477/' \
	-e 's/^led .*/led = 0.834 0.751 1.0339 1 g ies asym.ies rot 173 size 0.27 0.159 6 6/' \
	-e 's/^occluder .*/occluder = s 0 1.246 0.299 0.92 0.647 0.647 q/' -e 's/^patchdiv .*/patchdiv = 4 4/' \
	-e 's/^target = .*/target = low 0.154 12 12/' "$WORK/shade2.ppfd" > "$WORK/shade3.ppfd"
warned "patchsub: 2 is too coarse, warned" shade3.ppfd 'even with patchsub = 2' 1

echo "== (av) light returned by the canopy, wall grid at the canopy heights =="
# 群落の上へ返る光 (下向きの面)。葉で散乱した光が抜ける割合を exp(-2τ) 1 本で表すと
# 光子追跡より明るい (この配置で +9%)
cat > "$WORK/canret.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1.5 1.5 1.1
patchdiv   = 8 8
targetsub  = 4
spectrum = g mono 555
material = w gray 0
material = lf gray 0.25 0.25
wall = all w
canopy = 0.6 0.2 3 0.5 lf
leafscatter = on
leafdiv = 1 1
led = 0.75 0.75 1.0 1 g beam 1 size 1.35 1.35 5 5
sensor = dn 0 0 0.65 0 1.5 0.65 1.5 0 0.65 10 10
target = low 0.15 10 10
end
EOT
sed 's/^targetsub .*/montecarlo = 6000000 3/' "$WORK/canret.ppfd" > "$WORK/canretmc.ppfd"
run canretmc.ppfd
qf=$(sumrow dn 5)
qg=$(sumrow low 5)
run canret.ppfd
chk "canopy: light returned upward == mc" "$(sumrow dn 5)" "$qf" 3e-2
chk "canopy: light below == mc" "$(sumrow low 5)" "$qg" 4e-2
# 白い壁 + 濃い群落 : 側壁のパッチが群落の上面をまたぐと、上の光を群落の中まで配る
# (6 x 6 の分割で群落の下が +10%、群落の上へ返る光が -14%)
cat > "$WORK/cangrid.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 2.015 1.23 1.703
patchdiv   = 6 6
targetsub  = 4
spectrum = g mono 555
material = w gray 0.85
material = lf gray 0.3 0
wall = all w
canopy = 0.496 0.302 4.678 0.5 lf
leafscatter = on
leafdiv = 1 1
led = 1.02161 0.36039 1.2772 1 g ldt asym.ldt
target = low 0.151 12 12 0.1 1.915 0.1 1.13
sensor = dn 0.1 0.1 0.59818 0.1 1.13 0.59818 1.915 0.1 0.59818 12 12
end
EOT
sed 's/^targetsub .*/montecarlo = 4000000 5/' "$WORK/cangrid.ppfd" > "$WORK/cangridmc.ppfd"
run cangridmc.ppfd
qf=$(sumrow dn 5)
qg=$(sumrow low 5)
run cangrid.ppfd
chk "canopy: coarse white walls, returned == mc" "$(sumrow dn 5)" "$qf" 4e-2
chk "canopy: coarse white walls, below == mc" "$(sumrow low 5)" "$qg" 3e-2
# 棚板の接触線に乗った格子線は、近くの箱の接触線 (0.54) へ動かさない
# (以前は動かして、棚板で仕切った下の段へ 0.015 µmol/m²/s 漏れていた)
cat > "$WORK/nearline.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 1 1 1
patchdiv   = 8 8
spectrum = g mono 555
material = w gray 0.7
wall = all w
led = 0.4 0.5 0.95 1 g beam 1
occluder = shelf 0 1 0 1 0.5 0.5 w
occluder = box 0 0.3 0.2 0.8 0.54 0.8 w
target = low 0.2 8 8
end
EOT
run nearline.ppfd
chkabs "contact lines: nothing leaks below the shelf" "$(sumrow low 5)" 0

echo "== (aw) reflected light varying inside the cells =="
# 黒い床の 5 cm 上の下向きの面 : 白い壁の下端だけが光るので、壁ぎわのマスの外側だけ
# 明るい。中心の値では面の平均が半分以下になる。targetsub の間接光が 2 x 2 点のままだと
# targetsub = 4 でも -22% ずれ、警告も出なかった
cat > "$WORK/spread.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 2 2 1
patchdiv   = 8 8
spectrum = g mono 555
material = w gray 0.8
material = k gray 0
wall = all w
wall = zmin k
led = 1 1 0.95 1 g beam 1 size 1.6 1.6 5 5
sensor = dn 0 0 0.05 0 2 0.05 2 0 0.05 8 8
target = up 0.5 8 8
end
EOT
sed 's/^\(sensor.*\) 8 8$/\1 64 64/;s/^patchdiv.*/&\ntargetsub = 4/' "$WORK/spread.ppfd" > "$WORK/spreadref.ppfd"
sed 's/^patchdiv.*/&\ntargetsub = 8/' "$WORK/spread.ppfd" > "$WORK/spread8.ppfd"
sed 's/^patchdiv.*/&\ntargetsub = 2/' "$WORK/spread.ppfd" > "$WORK/spread2.ppfd"
run spreadref.ppfd
qf=$(sumrow dn 5)
run spread8.ppfd
chk "spread: targetsub == fine cells" "$(sumrow dn 5)" "$qf" 1e-2
# 既定と、点の足りない targetsub = 2 は警告する。変化の無い面 (up) は警告しない
run spread2.ppfd
n2=$(grep -c 'target "dn" : targetsub = 2 is not enough' "$WORK/ppfd.log" || true)
run spread.ppfd
n1=$(grep -c 'target "dn" : reflected light varies inside the cells' "$WORK/ppfd.log" || true)
nu=$(grep -c 'target "up" : .*averag' "$WORK/ppfd.log" || true)
if [ "$n1 $n2 $nu" = "1 1 0" ]; then
	echo "spread: warned only where the cells are too coarse -> OK"
else
	echo "spread: warned only where the cells are too coarse -> NG ($n1 $n2 $nu)"
	status=1
fi

echo "== (ax) scattered light leaking through the canopy sides =="
# 幅 0.8 m・黒い壁・ω 0.85。側面の近くの散乱光は外へ偏るので、一様な放射輝度 (φ/4) で
# 数えると逃げる光が足りない (上へ返る光が +10%、leafdiv で割ると群落の下が +10%)
cat > "$WORK/leak1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 540 570 15
chamber    = 0.8 0.8 1.1
patchdiv   = 8 8
targetsub  = 4
spectrum = g mono 555
material = w gray 0
material = lf gray 0.425 0.425
wall = all w
canopy = 0.6 0.2 1 0.5 lf
leafscatter = on
leafdiv = 1 1
led = 0.4 0.4 1.0 1 g beam 1 size 0.72 0.72 5 5
sensor = dn 0 0 0.65 0 0.8 0.65 0.8 0 0.65 10 10
target = low 0.15 10 10
end
EOT
sed 's/^targetsub .*/montecarlo = 6000000 3/' "$WORK/leak1.ppfd" > "$WORK/leak1mc.ppfd"
sed 's/^canopy = 0.6 0.2 1 /canopy = 0.6 0.2 5 /;s/^leafdiv .*/leafdiv = 4 4/' "$WORK/leak1.ppfd" > "$WORK/leak5.ppfd"
sed 's/^canopy = 0.6 0.2 1 /canopy = 0.6 0.2 5 /' "$WORK/leak1mc.ppfd" > "$WORK/leak5mc.ppfd"
run leak1mc.ppfd
qf=$(sumrow dn 5)
run leak1.ppfd
chk "leak: light returned upward == mc" "$(sumrow dn 5)" "$qf" 5e-2
run leak5mc.ppfd
qf=$(sumrow low 5)
run leak5.ppfd
chk "leak: leafdiv, below canopy == mc" "$(sumrow low 5)" "$qf" 4e-2
# 中央に寄せた光源 : 測定面が群落の下だけでも leafdiv を勧める (以前は標準エラーに出なかった)
sed 's/^led.*/led = 0.4 0.4 1.0 1 g beam 8/;/^sensor/d;s/^leafdiv .*/leafdiv = 1 1/' "$WORK/leak5.ppfd" > "$WORK/leakw.ppfd"
if (cd "$WORK" && "$OPPFD" leakw.ppfd 2>&1 >/dev/null) | grep -q 'lit unevenly.*leafdiv'; then
	echo "leak: uneven canopy warned for a plane below it -> OK"
else
	echo "leak: uneven canopy warned for a plane below it -> NG"
	status=1
fi

echo
echo "== (ay) light scattered back by the leaves without leafscatter =="
# 葉は遠赤色の 8 割を散乱する。leafscatter を付けないと群落が返す分を捨てるので、PPFD は
# 数 % でも R:FR が 40% 高く出る。値は変えず、測定面ごとに大きさを知らせる
cat > "$WORK/leafoff.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 440 760 10
chamber    = 1.2 1.0 1.2
patchdiv   = 6 6
targetsub  = 4
spectrum = l table 430:0 450:1 470:0 640:0 660:3 680:0 710:0 730:0.8 750:0
material = w gray 0.8
material = lf table 400:0.05:0.02 450:0.05:0.02 500:0.06:0.03 550:0.15:0.10 600:0.08:0.04 660:0.05:0.02 690:0.10:0.08 700:0.22:0.20 720:0.42:0.42 780:0.47:0.47
wall = all w
canopy = 0.45 0.15 3 0.5 lf
led = 0.6 0.5 1.05 1 l beam 1
target = above 0.48 6 6
sensor = up 0.1 0.1 1.15 0.1 0.9 1.15 1.1 0.1 1.15 6 6
end
EOT
sed 's/^canopy .*/&\nleafscatter = on\nleafdiv = 1 1/' "$WORK/leafoff.ppfd" > "$WORK/leafon.ppfd"
sed 's/^canopy .*/&\nmontecarlo = 4000000 7/' "$WORK/leafoff.ppfd" > "$WORK/leafmc.ppfd"
sed 's/^material = lf .*/material = lf gray 0/' "$WORK/leafoff.ppfd" > "$WORK/leafblack.ppfd"
warned "leaf return: warned without leafscatter" leafoff.ppfd 'scattered back by the leaves' 1
rf=$(sumrow up 15)
est=$(sed -n 's/.*"up" : light scattered back.*R:FR should be about \([0-9.]*\), not.*/\1/p' "$WORK/ppfd.log")
warned "leaf return: quiet with leafscatter" leafon.ppfd 'scattered back by the leaves' 0
ro=$(sumrow up 15)
# 警告に書いた R:FR = leafscatter を付けたときの値 (表示の値 rf に対する比で比べる)
chkabs "leaf return: R:FR estimate" "$(awk -v a="$rf" -v b="$ro" -v e="${est:-999}" 'BEGIN {print (e - b) / a}')" 0.06
warned "leaf return: quiet for black leaves" leafblack.ppfd 'scattered back by the leaves' 0
run leafmc.ppfd
chk "leaf return: leafscatter R:FR == mc" "$ro" "$(sumrow up 15)" 8e-2

echo
echo "== (az) exact shadows and the patch grid next to narrow gaps =="
# 側壁から 3 cm 離した棚板 : 影を光線の標本で数え、格子を棚板の高さにそろえないと、
# 下の面が光子追跡より 3.3% 明るく、形態係数の行和が 0.8% ずれる
cat > "$WORK/gap.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber    = 1.706 1.486 1.46
patchdiv   = 5 5
targetsub  = 8
spectrum = g mono 555
material = w gray 0.8
material = q gray 0.7
wall = all w
led = 0.45 0.674 1.117 1 g beam 1
occluder = s 0.255 1.574 0.03 1.21 0.486 0.486 q
target = low 0.208 6 6
end
EOT
sed 's/^targetsub .*/montecarlo = 6000000 5/' "$WORK/gap.ppfd" > "$WORK/gapmc.ppfd"
sed 's/^occluder .*/panel = s 0.255 0.03 0.486 1.574 0.03 0.486 0.255 1.21 0.486 q/' "$WORK/gap.ppfd" > "$WORK/gappan.ppfd"
run gapmc.ppfd
gm=$(sumrow low 5)
run gap.ppfd
chk "narrow gap: under the shelf == mc" "$(sumrow low 5)" "$gm" 1.5e-2
if grep -q 'aligned to contact lines' "$WORK/ppfd.log"; then
	echo "narrow gap: grid aligned and logged -> OK"
else
	echo "narrow gap: grid aligned and logged -> NG" >&2
	status=1
fi
chkabs "narrow gap: form factor row sums" "$(sed -n 's/.*row sum error = \([^,]*\),.*/\1/p' "$WORK/ppfd.log")" 6e-3
cp "$WORK/ppfd_map_low.csv" "$WORK/gap_low.csv"
run gappan.ppfd
chkabs "narrow gap: flat panel == thin occluder" "$(maxdiff ppfd_map_low.csv gap_low.csv)" 1e-9

echo "== (ba) inputs that used to be misread without a message =="
# reject <label> <file> <標準エラーに出る語> : 計算せずに理由を出して終わること
reject() {
	if (cd "$WORK" && "$OPPFD" -n 1 "$2" > /dev/null 2> ba.err); then
		echo "$1: accepted -> NG" >&2
		status=1
	elif grep -q "$3" "$WORK/ba.err"; then
		echo "$1: rejected -> OK"
	else
		echo "$1: rejected without the reason -> NG" >&2
		status=1
	fi
}
# 黒い箱 : 光子追跡の床 (z = 0) の測定面 = 決定論 (以前は丸めで床に届かず最大 -20%)
cat > "$WORK/ba0.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 0.8
patchdiv = 6 6
spectrum = g mono 555
material = k gray 0
wall = all k
led = 0.5 0.5 0.5 1 g beam 1
target = fl 0 20 20
end
EOT
sed 's/^patchdiv .*/montecarlo = 1000000 3/' "$WORK/ba0.ppfd" > "$WORK/ba0mc.ppfd"
run ba0.ppfd
v0=$(sumrow fl 5)
run ba0mc.ppfd
chk "mc: target on the floor" "$(sumrow fl 5)" "$v0" 5e-3

# EULUMDAT : Isym = 3 (C270..C0..C90 の順に格納) = 同じ配光の Isym = 0
# C 面の間隔が一様でない表 = 一様な表 (C について折れ線の配光なので厳密)
ldt() {     # ldt <isym> <mc> <dc> <C 面の角度> <格納する面の角度>
	awk -v isym="$1" -v mc="$2" -v dc="$3" -v cl="$4" -v st="$5" 'BEGIN {
		print "test"; print 2; print isym; print mc; print dc; print 10; print 10;
		for (i = 8; i <= 25; i++) print 0;
		print 1; print 1; print "lamp"; print 1000; print "-"; print "-"; print 10;
		for (i = 0; i < 10; i++) print 0;
		n = split(cl, c, " "); for (i = 1; i <= n; i++) print c[i];
		for (g = 0; g <= 90; g += 10) print g;
		n = split(st, c, " ");
		for (i = 1; i <= n; i++) {
			# C90-C270 の面について対称で、C90 側が明るい : C270 からの角の折れ線
			x = c[i] - 270; if (x < -180) x += 360; if (x < 0) x = -x;
			f = 1 + ((x <= 60) ? 0 : ((x <= 90) ? (x - 60) / 30 : 1 + ((x - 90) / 45)));
			for (g = 0; g <= 90; g += 10) printf "%.9g\n", (g < 85) ? 100 * f * (1 - g / 90) + 50 : 0;
		}
	}'
}
c30="0 30 60 90 120 150 180 210 240 270 300 330"
ldt 0 12 30 "$c30" "$c30" > "$WORK/ba_s0.ldt"
ldt 3 12 30 "$c30" "270 300 330 0 30 60 90" > "$WORK/ba_s3.ldt"
cun="0 90 180 210 270 330"
ldt 0 6 0 "$cun" "$cun" > "$WORK/ba_un.ldt"
cat > "$WORK/ba1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 0.8
patchdiv = 6 6
spectrum = g mono 555
material = k gray 0.3
wall = all k
led = 0.5 0.5 0.7 1 g ldt ba_s0.ldt
target = fl 0.1 10 10
end
EOT
sed 's/ba_s0/ba_s3/' "$WORK/ba1.ppfd" > "$WORK/ba1s3.ppfd"
sed 's/ba_s0/ba_un/' "$WORK/ba1.ppfd" > "$WORK/ba1un.ppfd"
run ba1.ppfd
cp "$WORK/ppfd_map_fl.csv" "$WORK/ba1.csv"
chk "ldt: brighter toward C90" "$(awk -F, 'NR > 1 {if ($2 >= 5) a += $5; else b += $5} END {print (a > 1.3 * b) ? 1 : 0}' "$WORK/ba1.csv")" 1 0
run ba1s3.ppfd
chkabs "ldt: Isym 3 == Isym 0" "$(maxdiff ppfd_map_fl.csv ba1.csv)" 1e-9
run ba1un.ppfd
chkabs "ldt: uneven C planes == even" "$(maxdiff ppfd_map_fl.csv ba1.csv)" 1e-6

# IES : 読み違える表は読まない
ies() {     # ies <鉛直角の並び> <水平角の並び> <光度の書式> <4 番目の鉛直角の光度>
	echo "IESNA:LM-63-1995"
	echo "TILT=NONE"
	echo "1 1000 1 4 $(echo "$2" | wc -w | tr -d ' ') 1 2 0 0 0"
	echo "1 1 10"
	echo "$1"
	echo "$2"
	for ba_c in $2; do echo "$3 $3 $3 $4"; done
}
ies "0 30 60 90" "0" 100 0 > "$WORK/ba_ok.ies"
ies "0 30 60 90" "0 22.5 45" 100 0 > "$WORK/ba_45.ies"
ies "0 30 60 90" "0" 100,0 0,0 > "$WORK/ba_comma.ies"
ies "0 60 30 90" "0" 100 0 > "$WORK/ba_order.ies"
ies "0 30 60 90" "0" 100 -30 > "$WORK/ba_neg.ies"
for ba_f in ok 45 comma order neg; do
	sed "s/ldt ba_s0.ldt/ies ba_$ba_f.ies/" "$WORK/ba1.ppfd" > "$WORK/ba_$ba_f.ppfd"
done
warned "ies: plain table accepted" ba_ok.ppfd 'ba_ok' 0
reject "ies: planes 0-45 only" ba_45.ppfd 'LM-63 symmetry'
reject "ies: decimal commas" ba_comma.ppfd 'more values'
reject "ies: angles out of order" ba_order.ppfd 'not ascending'
reject "ies: negative intensity" ba_neg.ppfd 'negative intensity'

# チャンバからはみ出す物・逆順の範囲・一部だけ τ のある葉
awk '{print} /^wall/ {print "occluder = s 0.2 1.3 0.2 0.8 0.4 0.4 k"}' "$WORK/ba0.ppfd" > "$WORK/ba2.ppfd"
reject "occluder outside the chamber" ba2.ppfd 'outside the chamber'
awk '{print} /^wall/ {print "canopy = 0.2 -0.2 3 0.5 k"}' "$WORK/ba0.ppfd" > "$WORK/ba3.ppfd"
reject "canopy below the floor" ba3.ppfd 'outside chamber'
sed 's/^target .*/target = fl 0 20 20 0.7 0.2 0.1 0.5/' "$WORK/ba0.ppfd" > "$WORK/ba4.ppfd"
reject "target with x0 > x1" ba4.ppfd 'reversed'
sed 's/^material .*/material = k table 400:0.1:0.3 600:0.1 700:0.1:0.3/' "$WORK/ba0.ppfd" > "$WORK/ba5.ppfd"
reject "tau on some points only" ba5.ppfd 'give tau'

# 刻みより細いピーク : W 欄 10 W の PPF は刻みによらず解析解 (ビンの積分は厳密、
# 光子の換算だけがビンの中心の波長)
cat > "$WORK/ba6.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 380 780 10
chamber = 1 1 0.8
patchdiv = 4 4
spectrum = s sum 450 5 1 655 5 1 730 5 0.5
material = k gray 0
wall = all k
led = 0.5 0.5 0.5 10 s beam 1
target = fl 0.1 4 4
end
EOT
run ba6.ppfd
chk "narrow peaks: PPF, 10 nm step" "$(logval 'PPF (400-700nm)')" \
	"$(awk -v k="$KPH555" 'BEGIN {print 10 * (450 + 655) / 2.5 * k / 555}')" 2e-3
# 1 nm 刻みの表の細い輝線 (5 nm 刻みの中心の値だけでは丸ごと消える)
awk 'BEGIN {for (l = 380; l <= 780; l++) {v = 10 - ((l > 450) ? l - 450 : 450 - l) / 2; if (v < 0) v = 0;
	if (l >= 657 && l <= 659) v += 40; print l, v}}' > "$WORK/ba7.txt"
sed 's/^spectrum .*/spectrum = s file ba7.txt/; s/^wavelength .*/wavelength = 380 780 5/' "$WORK/ba6.ppfd" > "$WORK/ba7.ppfd"
sed 's/^wavelength .*/wavelength = 380 780 1/' "$WORK/ba7.ppfd" > "$WORK/ba7f.ppfd"
run ba7f.ppfd
v0=$(logval 'PPF (400-700nm)')
run ba7.ppfd
chk "narrow line in a 1 nm table" "$(logval 'PPF (400-700nm)')" "$v0" 2e-3

# 黙って一方を捨てる書き方・分割の粗い面光源・帯域の端をまたぐ線は知らせる
sed 's/beam 1/beam 1 ppf 5 lumens 100/' "$WORK/ba0.ppfd" > "$WORK/ba8.ppfd"
warned "ppf and lumens together: warned" ba8.ppfd 'more than one of ppf' 1
sed 's/ies ba_ok.ies/ies ba_ok.ies beam 2/' "$WORK/ba_ok.ppfd" > "$WORK/ba9.ppfd"
warned "ies and beam together: warned" ba9.ppfd 'more than one of beam' 1
awk '/^wall/ {print "wall = floor k"} {print}' "$WORK/ba0.ppfd" > "$WORK/ba10.ppfd"
warned "wall = all after a face: warned" ba10.ppfd 'replaces a wall' 1
awk '{print} /^wall/ {print "wall = floor k"}' "$WORK/ba0.ppfd" > "$WORK/ba11.ppfd"
warned "a face after wall = all: silent" ba11.ppfd 'replaces a wall' 0
sed 's/^led .*/led = 0.5 0.5 0.15 1 g beam 1 size 0.03 0.8/; s/^target .*/target = fl 0 40 40/' "$WORK/ba0.ppfd" > "$WORK/ba12.ppfd"
warned "area lamp split too coarsely: warned" ba12.ppfd 'area lamp' 1
sed 's/size 0.03 0.8/size 0.03 0.8 1 16/' "$WORK/ba12.ppfd" > "$WORK/ba13.ppfd"
warned "area lamp split finely: silent" ba13.ppfd 'area lamp' 0
for ba_l in 730 733; do
	sed "s/^wavelength .*/wavelength = 400 780 5/; s/^spectrum .*/spectrum = r mono 660\\nspectrum = f mono $ba_l/" "$WORK/ba0.ppfd" |
		awk '/^led/ {sub(/ g /, " r "); print; sub(/ r /, " f "); print; next} {print}' > "$WORK/ba14_$ba_l.ppfd"
done
warned "R:FR on bin centres: silent" ba14_730.ppfd 'R:FR' 0
warned "R:FR line across a band edge: warned" ba14_733.ppfd 'R:FR' 1

echo "== (bb) panels crossing shelves, lost mirror light, canopy limits =="
# 断面いっぱいの棚板と、それに交わる板 (panel) の仕切り : 光源のある区画だけが明るい。
# 板の格子を棚板の高さにそろえないと、隣の区画へ 0.34 漏れ、明るい区画が -6%
cat > "$WORK/bb1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 1
patchdiv = 6 6
spectrum = g mono 555
material = w gray 0.8
wall = all w
led = 0.3 0.5 0.2 1 g beam 1
occluder = shelf 0 1 0 1 0.42 0.42 w
panel = part 0.55 0 0 0.55 1 0 0.55 0 1 w
target = lo1 0.1 8 8 0 0.55 0 1
target = lo2 0.1 8 8 0.55 1 0 1
target = up1 0.6 8 8 0 0.55 0 1
end
EOT
sed 's/^panel .*/occluder = part 0.55 0.55 0 1 0 1 w/' "$WORK/bb1.ppfd" > "$WORK/bb1o.ppfd"
run bb1.ppfd
chkabs "crossing panel: dark room above" "$(sumrow up1 5)" 1e-9
chkabs "crossing panel: dark room beside" "$(sumrow lo2 5)" 1e-9
chkabs "crossing panel: energy balance" "$(logval 'closure error')" 1e-5
v0=$(sumrow lo1 5)
run bb1o.ppfd
chk "crossing panel == thin occluder" "$v0" "$(sumrow lo1 5)" 1e-6

# 鏡面の側壁 : 既定の specbounce = 2 では光が 1 割以上消えるので知らせる
cat > "$WORK/bb2.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1.2 0.6 0.5
patchdiv = 4 4
spectrum = g mono 555
material = m gray 0.05 specular 0.9
material = w gray 0.5
wall = all w
wall = side m
led = 0.6 0.3 0.45 1 g beam 1
target = c 0.1 6 6
end
EOT
sed 's/^patchdiv .*/&\nspecbounce = 20/' "$WORK/bb2.ppfd" > "$WORK/bb2b.ppfd"
warned "mirror light lost at 2 bounces: warned" bb2.ppfd 'light is lost' 1
warned "mirror light kept at 20 bounces: silent" bb2b.ppfd 'light is lost' 0

# 群落の無い leafscatter = on は off と同じ (以前は領域の外へ書いて異常終了した)
cat > "$WORK/bb3.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 0.8
patchdiv = 4 4
spectrum = g mono 555
material = w gray 0.5
wall = all w
led = 0.5 0.5 0.5 1 g beam 1
leafscatter = on
leafdiv = 1 1
target = fl 0.1 8 8
end
EOT
sed '/^leafscatter/d' "$WORK/bb3.ppfd" > "$WORK/bb3n.ppfd"
run bb3n.ppfd
cp "$WORK/ppfd_map_fl.csv" "$WORK/bb3n.csv"
run bb3.ppfd
chkabs "leafscatter without a canopy == off" "$(maxdiff ppfd_map_fl.csv bb3n.csv)" 0

# 群落の近似が効かない置き方は知らせる (ふつうの置き方は黙っている)
cat > "$WORK/bb4.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 1
patchdiv = 4 4
spectrum = g mono 555
material = w gray 0.7
material = leaf gray 0.4 0.4
wall = all w
array = 0.125 0.125 0.95 4 4 0.25 0.25 1 g beam 1
canopy = 0.7 0.5 2 0.5 leaf
leafscatter = on
leafdiv = 1 1
target = low 0.3 6 6
end
EOT
sed 's/ 2 0.5 leaf/ 12 0.9 leaf/' "$WORK/bb4.ppfd" > "$WORK/bb5.ppfd"
sed 's/^leafscatter .*/&\nleaflayers = 54/' "$WORK/bb5.ppfd" > "$WORK/bb5b.ppfd"
sed 's/^leafscatter .*/&\noccluder = tray 0.1 0.9 0.1 0.9 0.45 0.45 w/' "$WORK/bb4.ppfd" > "$WORK/bb6.ppfd"
sed 's/^target .*/sensor = v 0.5 0.3 0.52 0.5 0.7 0.52 0.5 0.3 0.68 4 4/' "$WORK/bb4.ppfd" > "$WORK/bb7.ppfd"
sed 's/^array .*/led = 0.1 0.5 0.1 1 g beam 1 dir 0 0 1/' "$WORK/bb4.ppfd" > "$WORK/bb8.ppfd"
warned "even canopy: silent" bb4.ppfd 'leafscatter\|leaflayers' 0
warned "too few leaf layers: warned" bb5.ppfd 'leaflayers = 8 is too coarse' 1
warned "enough leaf layers: silent" bb5b.ppfd 'too coarse' 0
# 棚・トレイの縁では群落を割って解く (節 (bk))。割らない細い棒は知らせる
bars=$(awk 'BEGIN {for (i = 0; i < 8; i++) printf "occluder = b%d 0.1 0.9 %.3f %.3f 0.45 0.45 w\\n", i, 0.1 + i*0.1, 0.14 + i*0.1}')
sed "s/^leafscatter .*/&\n$bars/" "$WORK/bb4.ppfd" > "$WORK/bb6b.ppfd"
warned "tray close below the canopy: split, silent" bb6.ppfd 'shelf or tray' 0
warned "thin bars close below the canopy: warned" bb6b.ppfd 'shelf or tray' 1
warned "vertical plane in the canopy: warned" bb7.ppfd 'tilted plane' 1
warned "canopy lit unevenly from below: warned" bb8.ppfd 'lit unevenly' 1

echo "== (bc) light cut by specbounce with a canopy, one-sided canopies, names and command line =="
# 鏡面の側壁 + 葉のほとんど無い群落 : 消えた光 = 群落の無いときの収支のずれ。群落の吸収は 0
# (引かないと、消えた 1 割以上の光まで群落が吸収したことになる)
cat > "$WORK/bc1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1.2 0.6 0.5
patchdiv = 4 4
spectrum = g mono 555
material = m gray 0.05 specular 0.9
material = w gray 0.5
material = leaf gray 0.1 0.1
wall = all w
wall = side m
led = 0.6 0.3 0.45 1 g beam 1
canopy = 0.2 0.1 1e-7 0.5 leaf
target = c 0.3 6 6
end
EOT
sed '/^canopy/d' "$WORK/bc1.ppfd" > "$WORK/bc1n.ppfd"
sed 's/ 1e-7 0.5 leaf/ 3 0.5 leaf/' "$WORK/bc1.ppfd" > "$WORK/bc1c.ppfd"
run bc1n.ppfd
v0=$(logval 'closure error' | sed 's/^-//')
run bc1.ppfd
chk "light cut by specbounce == closure error" "$(logval 'light cut after the last bounce')" "$v0" 2e-3
chkabs "canopy without leaves absorbs nothing" "$(logval 'absorbed by canopy')" 1e-3
sed 's/^patchdiv .*/&\nspecbounce = 0/' "$WORK/bc1.ppfd" > "$WORK/bc1z.ppfd"
run bc1z.ppfd
chkabs "same with specbounce = 0" "$(logval 'absorbed by canopy')" 2e-3
warned "mirror light lost above a canopy: warned" bc1c.ppfd 'light is lost' 1

# 天井で反射した光だけで照らす群落 : 片寄っていれば知らせ、対称なら黙っている
cat > "$WORK/bc2.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 2 1 1
patchdiv = 4 4
spectrum = g mono 555
material = w gray 0.7
material = leaf gray 0.4 0.4
wall = all w
array = 0.2 0.125 0.65 2 4 0.2 0.25 2 g beam 1 dir 0 0 1
canopy = 0.6 0.1 3 0.5 leaf
leafscatter = on
leafdiv = 1 1
target = low 0.05 8 8
end
EOT
sed 's/^array .*/array = 0.25 0.125 0.65 4 4 0.5 0.25 1 g beam 1 dir 0 0 1/' "$WORK/bc2.ppfd" > "$WORK/bc2s.ppfd"
warned "canopy lit from one side by the ceiling: warned" bc2.ppfd 'lit unevenly' 1
warned "canopy lit evenly by the ceiling: silent" bc2s.ppfd 'lit unevenly' 0

# 黙って別の計算になっていた入力とコマンド行
sed 's/leaf gray 0.4 0.4/leaf table 0.4:0.1 0.7:0.3/' "$WORK/bc2s.ppfd" > "$WORK/bc3.ppfd"
sed 's/leaf gray 0.4 0.4/leaf table 400:0.1 600:0.3/; s/^wavelength .*/wavelength = 400 750 50/' "$WORK/bc2s.ppfd" > "$WORK/bc4.ppfd"
LONG=name_of_thirty_two_characters_01
LONG=$LONG$LONG$LONG$LONG
sed "s/leaf/$LONG/g; s/^$LONG.*scatter.*//" "$WORK/bc2s.ppfd" > "$WORK/bc5.ppfd"
refused "reflectance table in micrometres" 'must be in nm' bc3.ppfd
warned "reflectance table ends inside PAR: warned" bc4.ppfd 'end values are held' 1
refused "name too long" 'longer than 127' bc5.ppfd
refused "-n without a number" 'number of threads' -n abc bc2s.ppfd
refused "two input files" 'one input file' bc2s.ppfd bc1.ppfd

echo "== (bd) mirrored type B lamps, tilted bars, separated rooms, warnings that must stay silent =="
# 光度分布型 B の器具の鏡像 = 鏡映した 2 倍の箱に置いた実物 (rot は符号が逆になる)
cat > "$WORK/bdband.ies" <<EOT
IESNA:LM-63-2002
[TEST] synthetic band, photometric type B
TILT=NONE
1 1000 1 10 4 2 2 0 0 0
1 1 100
0 10 20 30 40 50 60 70 80 90
0 30 60 90
100 100 100 100 0 0 0 0 0 0
100 100 100 100 0 0 0 0 0 0
100 100 100 100 0 0 0 0 0 0
100 100 100 100 0 0 0 0 0 0
EOT
cat > "$WORK/bd1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 0.9 0.8 0.7
patchdiv = 6 6
spectrum = g mono 555
material = k gray 0
material = m gray 0 specular 1.0
wall = all k
wall = xmax m
specbounce = 1
led = 0.6 0.35 0.5 1 g ies bdband.ies rot 35
target = c 0 4 4 0.6 0.9 0 0.3
end
EOT
sed 's/^chamber .*/chamber = 1.8 0.8 0.7/; /^wall = xmax/d; s/^led .*/&\nled = 1.2 0.35 0.5 1 g ies bdband.ies rot -35/' "$WORK/bd1.ppfd" > "$WORK/bd1d.ppfd"
sed 's/^wall = xmax/wall = zmin/; s/^led .*/led = 0.4 0.35 0.4 1 g ies bdband.ies rot 25 dir 1 0.3 -0.5/; s/^target .*/sensor = c 0.89 0 0 0.89 0 0.7 0.89 0.8 0 5 5/' "$WORK/bd1.ppfd" > "$WORK/bd2.ppfd"
sed 's/^chamber .*/chamber = 0.9 0.8 1.4/; /^wall = zmin/d; s/^led .*/led = 0.4 0.35 1.1 1 g ies bdband.ies rot 25 dir 1 0.3 -0.5\nled = 0.4 0.35 0.3 1 g ies bdband.ies rot -25 dir 1 0.3 0.5/; s/^sensor .*/sensor = c 0.89 0 0.7 0.89 0 1.4 0.89 0.8 0.7 5 5/' "$WORK/bd2.ppfd" > "$WORK/bd2d.ppfd"
run bd1d.ppfd
v0=$(sumval 5)
run bd1.ppfd
chk "type B lamp in a wall mirror == doubled box" "$(sumval 5)" "$v0" 1e-5
run bd2d.ppfd
v0=$(sumval 5)
run bd2.ppfd
chk "type B lamp in a floor mirror == doubled box" "$(sumval 5)" "$v0" 1e-5
# 傾けた型 B の器具 : 上の向きが 8 度を境に 90 度回らない
sed 's/^wall = xmax.*//; s/^led .*/led = 0.4 0.2 0.5 1 g ies bdband.ies dir 0 0.140 -1/; s/^target .*/target = c 0.05 8 8 0.2 0.6 0.2 0.8/' "$WORK/bd1.ppfd" > "$WORK/bd3.ppfd"
sed 's/ 0.140 -1/ 0.145 -1/' "$WORK/bd3.ppfd" > "$WORK/bd3b.ppfd"
run bd3b.ppfd
v0=$(sumval 5)
run bd3.ppfd
chk "type B lamp tilted 8.0 deg == 8.3 deg (no jump)" "$(sumval 5)" "$v0" 1e-2
# 傾けた棒状の器具 : w は水平 (分割した点を 1 つずつ書いたものと同じ)
cat > "$WORK/bd4.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 2 1.6 1
patchdiv = 6 6
spectrum = g mono 555
led = 1 0.5 0.6 4 g size 0.8 0.04 4 1 dir 0 0.2 -1
target = c 0.2 8 8 0.2 1.8 0.4 1.0
end
EOT
sed 's/^led .*/led = 0.7 0.5 0.6 1 g dir 0 0.2 -1\nled = 0.9 0.5 0.6 1 g dir 0 0.2 -1\nled = 1.1 0.5 0.6 1 g dir 0 0.2 -1\nled = 1.3 0.5 0.6 1 g dir 0 0.2 -1/' "$WORK/bd4.ppfd" > "$WORK/bd4p.ppfd"
run bd4p.ppfd
v0=$(sumval 5)
run bd4.ppfd
chk "tilted bar lies horizontally == its points" "$(sumval 5)" "$v0" 1e-9
sed 's/size 0.8 0.04 4 1/size 2.1 0.04 4 1/' "$WORK/bd4.ppfd" > "$WORK/bd4o.ppfd"
refused "area lamp longer than the chamber" 'its corner' bd4o.ppfd

# 棚板で仕切った暗い段は、上の段の明るさに左右されない
cat > "$WORK/bd5.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 655 665 5
chamber = 1 1 1
patchdiv = 6 6
material = a gray 0.3
material = b gray 0.98
wall = zmax a
wall = side b
wall = zmin b
occluder = s 0 1 0 1 0.5 0.5 b
spectrum = m mono 660
led = 0.5 0.5 0.9 1000 m
led = 0.5 0.5 0.4 0.005 m
target = low 0.1 5 5
end
EOT
sed '/ 1000 m$/d' "$WORK/bd5.ppfd" > "$WORK/bd5n.ppfd"
run bd5n.ppfd
v0=$(sumval 5)
run bd5.ppfd
chk "dim white room below a shelf == upper lamp off" "$(sumval 5)" "$v0" 1e-3
cat > "$WORK/bd6.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 655 665 10
chamber = 1 1 1
patchdiv = 2 2
material = a gray 0.1
material = b gray 0.98
wall = all a
occluder = shelf 0 1 0 1 0.6 0.6 a
occluder = u 0.2 0.8 0.2 0.8 0.320 0.330 b
occluder = l 0.2 0.8 0.2 0.8 0.290 0.300 b
spectrum = m mono 660
led = 0.1 0.5 0.31 10 m dir 1 0 0
led = 0.5 0.5 0.95 5000 m
sensor = mid 0.2 0.2 0.31 0.8 0.2 0.31 0.2 0.8 0.31 4 4
patchsub = 2
end
EOT
sed '/ 5000 m$/d' "$WORK/bd6.ppfd" > "$WORK/bd6n.ppfd"
run bd6n.ppfd
v0=$(sumval 5)
run bd6.ppfd
chk "patchsub below a shelf == upper lamp off" "$(sumval 5)" "$v0" 1e-3

# 無い誤差・届かない器具・使い切った助言で警告しない
cat > "$WORK/bd7.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1.2 0.6 0.8
patchdiv = 8 6
spectrum = g mono 555
material = w gray 0.8
material = tray gray 0.6
wall = all w
targetsub = 4
occluder = sh 0 1.0 0 0.6 0.42 0.42 tray
led = 0.5 0.3 0.37 5 g beam 1 dir 0 0 1
target = low 0.3 12 8
end
EOT
warned "spot on a shelf underside: no false patch warning" bd7.ppfd 'wall patches are' 0
cat > "$WORK/bd8.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 1
patchdiv = 4 4
spectrum = g mono 555
led = 0.5 0.5 0.5 1 g beam 1
sensor = up 0 0 0.52 0 1 0.52 1 0 0.52 6 6
target = low 0.1 6 6
end
EOT
sed 's/ beam 1/ iso/' "$WORK/bd8.ppfd" > "$WORK/bd8i.ppfd"
warned "lamp facing away from a close plane: silent" bd8.ppfd 'nearest lamp' 0
warned "lamp shining on a close plane: warned" bd8i.ppfd 'nearest lamp' 1
cat > "$WORK/bd9.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1.5 0.8 0.6
patchdiv = 3 2
leaflayers = 3
spectrum = g mono 555
material = w gray 0.8
material = leaf gray 0.1 0.05
wall = all w
$(awk 'BEGIN {for (i = 0; i < 8; i++) printf "occluder = b%d 0.1 1.4 %.3f %.3f 0.16 0.16 w\n", i, 0.05 + i*0.09, 0.09 + i*0.09}')
array = 0.25 0.2 0.55 3 2 0.5 0.4 5 g beam 1
canopy = 0.4 0.2 2 0.5 leaf
leafscatter = on
leafdiv = 4 4
target = low 0.1 4 4
end
EOT
run bd9.ppfd
chk "bars under a divided canopy: warned once" "$(grep -c 'close below the canopy' "$WORK/ppfd.log")" 1 1e-9
chk "buried wall patches counted once" "$(sed -n 's/.*buried patches = \([0-9]*\) of/\1/p' "$WORK/ppfd.log" | awk '{print ($1 > 0 && $1 <= $2) ? 1 : 0}')" 1 1e-9
warned "leafdiv = 4 4 is not advised again" bd9.ppfd 'leafdiv = 4 4' 0
# 赤と遠赤が同じ向きにずれるスペクトル : 比は合っているので警告しない
sed 's/^wavelength .*/wavelength = 400 780 10/; s/ mono 555/ table 400:0 640:1 660:1.3 680:1 710:0.1 730:0.13 750:0.1 780:0/' "$WORK/bd8.ppfd" > "$WORK/bd10.ppfd"
warned "red and far red off alike: R:FR silent" bd10.ppfd 'R:FR is not resolved' 0

# 黙って読み替えていた入力
printf '400 0.05 0.90 0.05\n700 0.05 0.90 0.05\n' > "$WORK/bd4col.txt"
sed 's/^material = a .*/material = a file bd4col.txt/' "$WORK/bd5.ppfd" > "$WORK/bd11.ppfd"
sed 's/^material = a .*/material = a table 800:0.2 1000:0.4/' "$WORK/bd5.ppfd" > "$WORK/bd12.ppfd"
sed 's/^patchdiv .*/actionspectrum = table 400:0.5/' "$WORK/bd5.ppfd" > "$WORK/bd13.ppfd"
sed 's/^patchdiv .*/patchdiv = 65536 65536/' "$WORK/bd5.ppfd" > "$WORK/bd14.ppfd"
sed 's/ mono 660/ table 0.4:1 0.7:1/' "$WORK/bd5.ppfd" > "$WORK/bd15.ppfd"
sed 's/ b$/ 壁面用白色反射フィルム/; s/ b gray/ 壁面用白色反射フィルム gray/' "$WORK/bd5n.ppfd" > "$WORK/bd16.ppfd"
refused "material file with four columns" 'more than 3 columns' bd11.ppfd
refused "reflectance table outside the range" 'outside the computed' bd12.ppfd
refused "actionspectrum without file" 'actionspectrum = file' bd13.ppfd
refused "patchdiv = 65536" 'too many patches' bd14.ppfd
refused "spectrum table in micrometres" 'must be in nm' bd15.ppfd
warned "Japanese material name of 33 bytes" bd16.ppfd 'unknown material' 0

echo "== (be) narrow peaks at the band edges, advice that the input accepts =="
# 405 nm の細いピーク : 既定の刻みでは PAR に入る割合を数え違える。警告に書いた正しい割合 = 1 nm 刻みの PPF
cat > "$WORK/be1.ppfd" <<EOT
OpenPPFD 1 0
chamber = 1 1 1
patchdiv = 4 4
spectrum = s gauss 405 10
led = 0.5 0.5 0.9 1 s iso
target = t 0.1 4 4
end
EOT
sed 's/^patchdiv .*/&\nwavelength = 380 780 1/' "$WORK/be1.ppfd" > "$WORK/be1f.ppfd"
sed 's/ 405 10/ 450 20/' "$WORK/be1.ppfd" > "$WORK/be1b.ppfd"
sed 's/ 405 10/ 450 20/; s/ iso/ iso lumens 100/; s/^patchdiv .*/&\nwavelength = 380 780 20/' "$WORK/be1.ppfd" > "$WORK/be1l.ppfd"
warned "violet peak at the PAR edge: warned" be1.ppfd 'edge of PAR' 1
v1=$(logval 'PPF (400-700nm)')
v2=$(sed -n 's/.*edge of PAR.* : \([0-9.]*\) % of its photons.*should be \([0-9.]*\) %.*/\1 \2/p' "$WORK/ppfd.log" | awk '{print $2 / $1}')
run be1f.ppfd
chk "share in the warning == PPF ratio" "$v2" "$(logval 'PPF (400-700nm)' | awk -v a="$v1" '{print $1 / a}')" 1e-2
warned "violet peak on a 1 nm grid: silent" be1f.ppfd 'edge of' 0
warned "blue peak inside PAR: silent" be1b.ppfd 'edge of' 0
warned "lumens on a 20 nm grid: warned" be1l.ppfd 'lx / lm' 1

# 以前は leafdiv を使えなかった置き方 (棚板の無い 2 段、鏡面の天井) : 勧めた設定がそのまま使える
cat > "$WORK/be2.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1.5 0.8 0.8
patchdiv = 4 3
spectrum = g mono 555
material = w gray 0.6
material = m gray 0.05 specular 0.8
material = leaf gray 0.2 0.2
wall = all w
led = 0.2 0.4 0.75 5 g beam 1
canopy = 0.5 0.3 1.5 0.5 leaf
canopy = 0.3 0.1 1.5 0.5 leaf
leafscatter = on
leafdiv = 1 1
target = low 0.05 4 4
end
EOT
sed '/^canopy = 0.3/d; s/^wall = all w/&\nwall = ceiling m/' "$WORK/be2.ppfd" > "$WORK/be3.ppfd"
for f in be2 be3; do
	warned "uneven canopy, leafdiv advised: $f" $f.ppfd 'lit unevenly.*use leafdiv = 4 4' 1
	sed 's/^leafdiv .*/leafdiv = 4 4/' "$WORK/$f.ppfd" > "$WORK/${f}d.ppfd"
	run ${f}d.ppfd
	chkabs "leafdiv works there: $f, closure" "$(logval 'closure error')" 1e-5
done

echo "== (bf) planes on a canopy face, light above a canopy, warnings that were lost =="
# 群落の面にちょうど乗った測定面 = 1 mm 離した測定面 (以前は散乱光が見えず R:FR が 2 倍)
cat > "$WORK/bf.inc" <<EOT
OpenPPFD 1 0
wavelength = 650 740 10
patchdiv = 4 4
material = w gray 0.8
material = k gray 0
material = d gray 0.1
material = leaf table 650:0.05:0.03 680:0.05:0.03 700:0.2:0.18 730:0.45:0.40 780:0.48:0.45
spectrum = q sum 660 20 1 730 20 1
EOT
{ cat "$WORK/bf.inc"; cat <<EOT
chamber = 1 0.8 0.6
wall = all w
led = 0.5 0.4 0.5 5 q
canopy = 0.3 0 2 0.5 leaf
leafscatter = on
leafdiv = 1 1
target = z0 0 6 5
target = z1 0.001 6 5
sensor = t0 0 0 0.3 0 0.8 0.3 1 0 0.3 6 5
sensor = t1 0 0 0.299 0 0.8 0.299 1 0 0.299 6 5
end
EOT
} > "$WORK/bf1.ppfd"
run bf1.ppfd
chk "floor under a canopy: PPFD"     "$(sumrow z0 5)"  "$(sumrow z1 5)"  1e-2
chk "floor under a canopy: R:FR"     "$(sumrow z0 15)" "$(sumrow z1 15)" 1e-2
chk "downward plane on the top: PPFD" "$(sumrow t0 5)"  "$(sumrow t1 5)"  1e-2
{ cat "$WORK/bf.inc"; cat <<EOT
chamber = 1.2 0.8 0.8
wall = all w
led = 0.6 0.4 0.7 5 q
canopy = 0.4 0.15 4 0.5 leaf 0.2 0.6 0.1 0.7
leafscatter = on
leafdiv = 1 1
sensor = o0 0.6 0.1 0.15  0.6 0.7 0.15 0.6 0.1 0.4 6 5
sensor = o1 0.601 0.1 0.15  0.601 0.7 0.15 0.601 0.1 0.4 6 5
end
EOT
} > "$WORK/bf2.ppfd"
run bf2.ppfd
chk "sensor on a bed side: PPFD" "$(sumrow o0 5)"  "$(sumrow o1 5)"  1e-2
chk "sensor on a bed side: R:FR" "$(sumrow o0 15)" "$(sumrow o1 15)" 1e-2

# 白い壁の部屋の、群落のすぐ上の下向きの面 (以前は -7.6%)
{ cat "$WORK/bf.inc"; cat <<EOT
patchdiv = 6 6
targetsub = 4
patchsub = 2
chamber = 0.75 1.15 1.3
wall = all w
canopy = 0.3 0 1.9 0.5 k
led = 0.375 0.575 0.95 1 q
sensor = dn 0 0 0.31 0 1.15 0.31 0.75 0 0.31 8 8
end
EOT
} | sed '3d' > "$WORK/bf3.ppfd"
sed 's/^end/montecarlo = 3000000 7\nend/' "$WORK/bf3.ppfd" > "$WORK/bf3m.ppfd"
run bf3m.ppfd
v=$(sumval 5)
run bf3.ppfd
chk "downward plane above a canopy == MC" "$(sumval 5)" "$v" 3e-2

# 鏡のすぐ近くの灯具 : 葉がほとんど無い群落は何も吸収しない (以前は 10 W のうち 3.8 W)
{ cat "$WORK/bf.inc"; cat <<EOT
material = m gray 0.1 specular 0.9
chamber = 1 0.7 0.8
wall = all k
wall = xmin m
led = 0.001 0.375 0.645 10 q iso
canopy = 0.4 0.2 1e-9 0.5 k
specbounce = 0
target = t 0.1 4 4
end
EOT
} > "$WORK/bf4.ppfd"
run bf4.ppfd
chkabs "empty canopy absorbs nothing [W]" "$(logval 'absorbed by canopy')" 0.05

# 棚で仕切った段の R:FR : 上の段の白い灯具が、下の段の数え違いを隠さない
{ cat "$WORK/bf.inc"; cat <<EOT
wavelength = 400 780 5
chamber = 1 0.6 1
wall = all d
occluder = shelf 0 1 0 0.6 0.5 0.5 d
spectrum = white table 380:0.1 420:1 780:1
spectrum = r mono 660
spectrum = f mono 733
led = 0.5 0.3 0.95 100 white
led = 0.4 0.3 0.45 5 r
led = 0.6 0.3 0.45 0.25 f
target = up 0.6 6 6
target = low 0.1 6 6
end
EOT
} | sed '2d' > "$WORK/bf5.ppfd"
warned "R:FR of one tier: warned"         bf5.ppfd 'target "low" : R:FR is not resolved' 1
warned "R:FR of the white tier: silent"   bf5.ppfd 'target "up" : R:FR is not resolved' 0
# 傾けた細い配光の面光源
{ cat "$WORK/bf.inc"; cat <<EOT
chamber = 2 1 1
wall = all k
target = t 0.5 100 50
led = 0.5 0.5 0.6 10 q beam 160 size 0.9 0.02 4 1 dir 0.37461 0 -0.92718
end
EOT
} > "$WORK/bf6.ppfd"
warned "coarse tilted narrow lamp: warned" bf6.ppfd 'split too coarsely' 1
# 群落のむら : 2 x 2 では足りない / 下からの光は montecarlo / 棚が小さくても陰の測定面
{ cat "$WORK/bf.inc"; cat <<EOT
chamber = 1.6 1 1.2
wall = all d
canopy = 0.5 0.2 3 0.5 leaf
leafscatter = on
leafdiv = 2 2
target = bel 0.12 4 4
led = 0.55 0.5 1.1 20 q
end
EOT
} > "$WORK/bf7.ppfd"
sed 's/^leafdiv .*/leafdiv = 4 4/; s/^led .*/led = 0.8 0.5 0.02 20 q dir 0 0 1/' "$WORK/bf7.ppfd" > "$WORK/bf7b.ppfd"
sed 's/^leafdiv .*/leafdiv = 4 4/; s/^led .*/array = 0.2 0.25 1.15 4 2 0.4 0.5 10 q/' "$WORK/bf7.ppfd" > "$WORK/bf7c.ppfd"
sed 's/^target .*/occluder = s 0.5 1.1 0.25 0.75 0.17 0.17 d\ntarget = ut 0.05 4 4 0.5 1.1 0.25 0.75/' "$WORK/bf7c.ppfd" > "$WORK/bf7d.ppfd"
warned "one-sided light, leafdiv 2 2: warned"  bf7.ppfd  'lit unevenly.*leafdiv = 4 4' 1
warned "light from below, leafdiv 4 4: warned" bf7b.ppfd 'lit unevenly from below.*(use montecarlo)' 1
warned "even light, leafdiv 4 4: silent"       bf7c.ppfd 'leafscatter :' 0
sed 's/^occluder .*/occluder = s 0.5 1.1 0.45 0.52 0.17 0.17 d/; s/^target .*/target = ut 0.14 4 4 0.5 1.1 0.45 0.52/' "$WORK/bf7d.ppfd" > "$WORK/bf7e.ppfd"
warned "plane under a small tray: split, silent" bf7d.ppfd 'shelf or tray close' 0
warned "plane under a thin bar: warned"        bf7e.ppfd 'shelf or tray close' 1
# 段数が上限なら、増やすようには勧めない
{ cat "$WORK/bf.inc"; cat <<EOT
material = m gray 0.05 specular 0.9
chamber = 0.3 0.3 3
wall = side m
specbounce = 30
led = 0.15 0.15 2.8 1 q
target = a 0.1 4 4
end
EOT
} > "$WORK/bf8.ppfd"
warned "specbounce at its cap: use montecarlo" bf8.ppfd 'cannot be raised further here; use montecarlo' 1
# 6 桁で書いた面光源の角 (壁から 4e-8 m)
{ cat "$WORK/bf.inc"; cat <<EOT
chamber = 1.2 0.6 0.5
wall = all d
target = t 0.1 4 4
led = 0.0353553 0.3 0.45 10 q dir 1 0 -1 size 0.6 0.1
end
EOT
} > "$WORK/bf9.ppfd"
warned "lamp corner typed with 6 digits: accepted" bf9.ppfd 'outside the chamber' 0

echo "== (bg) photon tracing : seeds, many layers, narrow beams, noise =="
# seed 0 : 隣の光子が同じ乱数列を使わない (以前は白い壁で -8%)
cat > "$WORK/bg1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 450 460 10
chamber = 1 1 1
patchdiv = 4 4
spectrum = g mono 450
material = w gray 0.98
wall = all w
led = 0.5 0.5 0.9 1 g
target = t 0.3 8 8
end
EOT
sed 's/^end/montecarlo = 100000 0\nend/' "$WORK/bg1.ppfd" > "$WORK/bg1m.ppfd"
run bg1.ppfd
v=$(sumval 5)
run bg1m.ppfd
chk "seed 0 in a white cavity == radiosity" "$(sumval 5)" "$v" 1.2e-2
# 群落を 100 枚に分けて書いても 1 枚と同じ光子 (以前は 65 枚目から素通りした)
cat > "$WORK/bg2.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 1
spectrum = g mono 555
material = k gray 0
material = lf gray 0.1 0.1
wall = all k
led = 0.5 0.5 0.95 1 g
target = t 0.05 4 4
montecarlo = 400000 3
canopy = 0.9 0.1 6 0.5 lf
end
EOT
{ sed '/^canopy/d; /^end/d' "$WORK/bg2.ppfd"
awk 'BEGIN {for (i = 0; i < 100; i++) printf "canopy = %.10g %.10g 0.06 0.5 lf\n", 0.9 - 0.008 * i, 0.9 - 0.008 * (i + 1)}'
echo end; } > "$WORK/bg2n.ppfd"
run bg2.ppfd
v=$(sumval 5)
run bg2n.ppfd
chk "100 touching layers == 1 slab" "$(sumval 5)" "$v" 1e-3
# 細い実測配光 : 全球から選ぶと受理されず、軸へまっすぐ出していた
iesn() {     # iesn <型> <鉛直角> <水平角> <光度...>
	cat <<EOT
IESNA:LM-63-2002
TILT=NONE
1 -1 1 $(echo $2 | wc -w) $(echo $3 | wc -w) $1 2 0 0 0
1 1 0
$2
$3
$4
EOT
}
iesn 1 "0 0.2 0.4" "0" "1000 500 0" > "$WORK/bgc.ies"
iesn 2 "-3 -1 0 2 4" "-2 0 1 5" "0 0 0 0 0  0 400 1000 300 0  0 200 700 100 0  0 0 0 0 0" > "$WORK/bgb.ies"
iesn 3 "-30 -10 0 20 40" "-20 0 10 50" "0 0 0 0 0  0 400 1000 300 0  0 200 700 100 0  0 0 0 0 0" > "$WORK/bga.ies"
cat > "$WORK/bg3.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1 1 1
patchdiv = 4 4
spectrum = g mono 555
material = k gray 0
wall = all k
led = 0.5 0.5 0.9 1 g ies bgc.ies
target = t 0.4 24 24 0.49912736 0.50087264 0.49912736 0.50087264
end
EOT
sed 's/^end/montecarlo = 200000 1\nend/' "$WORK/bg3.ppfd" > "$WORK/bg3m.ppfd"
run bg3.ppfd
v=$(sumval 5)
run bg3m.ppfd
chk "narrow IES beam (0.2 deg) == direct" "$(sumval 5)" "$v" 1e-2
for a in a b; do
	if [ $a = a ]; then r="0 24 24 0.45 1 0.3 1"; else r="0 24 24 0.72 0.8 0.36 0.42"; fi
	sed -e "s/^led .*/led = 0.4 0.3 0.9 1 g ies bg$a.ies rot 25 dir 0.4 0.1 -1/" -e "s/^target .*/target = t $r/" "$WORK/bg3.ppfd" > "$WORK/bg4.ppfd"
	sed 's/^end/montecarlo = 400000 1\nend/' "$WORK/bg4.ppfd" > "$WORK/bg4m.ppfd"
	run bg4.ppfd
	cp "$WORK/ppfd_map_t.csv" "$WORK/bg4_t.csv"
	v=$(sumval 5)
	run bg4m.ppfd
	chk "IES type $a, tilted and rotated == direct" "$(sumval 5)" "$v" 1e-2
done
# 光子追跡にはカラムの近似の制限が要らない : 高さと葉の違うベッド、鏡面の床
cat > "$WORK/bg5.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 610 780 10
chamber = 1.2 0.8 0.8
spectrum = q sum 660 20 1 730 20 0.5
material = w gray 0.8
material = m gray 0.1 specular 0.8
material = l1 table 610:0.05:0.03 700:0.2:0.18 780:0.48:0.45
material = l2 table 610:0.08:0.05 700:0.2:0.18 780:0.40:0.40
wall = all w
wall = floor m
led = 0.6 0.4 0.75 2 q
canopy = 0.4 0.1 3 0.5 l1 0.1 0.5 0.1 0.7
canopy = 0.5 0.1 3 0.5 l2 0.7 1.1 0.1 0.7
target = t 0.6 6 6
montecarlo = 300000 2
end
EOT
warned "beds of different leaves and heights: traced" bg5.ppfd 'warning' 0
chkabs "  closure" "$(logval 'closure error')" 1e-6
sed 's/^end/leafscatter = on\nleafdiv = 1 1\nend/' "$WORK/bg5.ppfd" > "$WORK/bg5s.ppfd"
warned "  also with leafscatter = on" bg5s.ppfd 'warning' 0
# 統計誤差 : 光子が足りなければ警告する
sed 's/^montecarlo .*/montecarlo = 3000 2/' "$WORK/bg5.ppfd" > "$WORK/bg5n.ppfd"
warned "too few photons: warned" bg5n.ppfd 'too few photons' 1

echo "== (bh) canopies next to walls, shelves and other beds =="
# 白い壁との間が狭い通路 : 側面へ入る反射光を数えないと R:FR が 9〜13% 高い (光子追跡 6e7 個の値と比べる)
cat > "$WORK/bh1.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 650 740 10
chamber = 1.2 0.8 0.7
patchdiv = 6 6
spectrum = q sum 660 20 1 730 20 0.3
material = w gray 0.88
material = tray gray 0.35
material = leaf table 650:0.05:0.02 660:0.05:0.02 690:0.10:0.08 700:0.22:0.20 720:0.42:0.42 740:0.45:0.45
wall = all w
wall = floor tray
occluder = tr 0.1 1.1 0.1 0.7 0.08 0.1 tray
canopy = 0.35 0.1 5 0.6 leaf 0.1 1.1 0.1 0.7
led = 0.6 0.4 0.65 20 q size 0.6 1 4 6
target = top 0.37 8 6 0.1 1.1 0.1 0.7
target = fl 0.02 12 8
sensor = side 0.02 0 0.1 0.02 0.8 0.1 0.02 0 0.35 12 6
leafscatter = on
leafdiv = 1 1
end
EOT
run bh1.ppfd
chk "narrow aisle, floor R:FR == traced" "$(sumrow fl 15)" 1.4345 0.05
chk "  bed side R:FR == traced" "$(sumrow side 15)" 1.4170 0.05
chkabs "  closure" "$(logval 'closure error')" 1e-3
# 散乱しない葉では leafscatter の有無によらず同じ (以前は patchsub で棚の下が合わず、警告も出なかった)
cat > "$WORK/bh2.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
chamber = 1.8 1.2 1.4
patchdiv = 3 3
spectrum = g mono 555
material = k gray 0.05
material = f gray 0.9
material = lf gray 0 0
wall = all k
wall = floor f
occluder = s0 0 1.4 0 1.2 0.07 0.07 f
canopy = 0.35 0.07 1 0.5 lf 0 1.4 0 1.2
led = 0.7 0.6 1 10 g size 0.05 0.9 1 6
target = under 0.02 4 4 0 1.4 0 1.2
patchsub = 2
end
EOT
sed 's/^end/leafscatter = on\nleafdiv = 1 1\nend/' "$WORK/bh2.ppfd" > "$WORK/bh2s.ppfd"
run bh2.ppfd
v=$(sumval 5)
run bh2s.ppfd
chk "patchsub, black leaves: scatter on == off" "$(sumval 5)" "$v" 1e-4
warned "  remaining error warned" bh2s.ppfd 'even with patchsub' 1
# 上から 1 列の器具で照らした群落を、下や横から照らしたとは書かない
cat > "$WORK/bh3.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.8 1 0.6
patchdiv = 4 4
spectrum = q sum 660 20 1 730 20 1
material = w gray 0.7
material = leaf table 650:0.05:0.03 740:0.45:0.40
wall = all w
canopy = 0.3 0.1 3 0.5 leaf
array = 0.9 0.125 0.42 1 4 0 0.25 10 q
target = low 0.09 6 4
leafscatter = on
leafdiv = 8 1
end
EOT
warned "one lamp row above: not 'from below'" bh3.ppfd 'from below or from the side' 0
# 上向きの器具で反射光だけが届く段の R:FR も確かめる
cat > "$WORK/bh4.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 400 780 5
patchdiv = 3 3
material = d gray 0.6
wall = all d
chamber = 1 0.6 1
occluder = shelf 0 1 0 0.6 0.5 0.5 d
spectrum = white table 380:0.1 420:1 780:1
spectrum = r mono 660
spectrum = f mono 733
led = 0.5 0.3 0.95 100 white
led = 0.4 0.3 0.35 5 r dir 0 0 1
led = 0.6 0.3 0.35 0.25 f dir 0 0 1
target = up 0.6 4 4
target = low 0.1 4 4
end
EOT
warned "R:FR of an indirectly lit tier: warned" bh4.ppfd 'target "low" : R:FR' 1
warned "  not for the other tier" bh4.ppfd 'target "up" : R:FR' 0
sed 's/^wavelength .*/wavelength = 400 780 1/' "$WORK/bh4.ppfd" > "$WORK/bh4f.ppfd"
warned "  quiet with a 1 nm step" bh4f.ppfd 'R:FR' 0
# leafscatter なしの警告 : 重ねて書いた群落 = 1 枚、低いベッドの上、使えない設定は勧めない
cat > "$WORK/bh5.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 650 740 10
chamber = 1.2 0.8 0.8
patchdiv = 4 4
spectrum = q sum 660 20 1 730 20 0.5
material = w gray 0.8
material = leaf table 650:0.05:0.03 700:0.2:0.18 740:0.45:0.40
wall = all w
led = 0.6 0.4 0.75 20 q
target = mid 0.2 4 4
canopy = 0.4 0.1 3 0.5 leaf
end
EOT
{ sed '/^canopy/d; /^end/d' "$WORK/bh5.ppfd"
echo "canopy = 0.4 0.3 1 0.5 leaf"
echo "canopy = 0.3 0.1 2 0.5 leaf"
echo end; } > "$WORK/bh5n.ppfd"
warned "leafscatter off, inside the canopy" bh5.ppfd 'use leafscatter = on' 1
v=$(sed -n 's/.*R:FR should be about \([0-9.]*\), not.*/\1/p' "$WORK/ba.err")
warned "  same canopy in 2 layers" bh5n.ppfd 'scattered back' 1
chk "  same estimate" "$(sed -n 's/.*R:FR should be about \([0-9.]*\), not.*/\1/p' "$WORK/ba.err")" "$v" 1e-9
sed -e 's/^canopy .*/canopy = 0.45 0.05 3.5 0.5 leaf 0.1 0.55 0.1 0.7\ncanopy = 0.15 0.05 0.8 0.5 leaf 0.6 1.1 0.1 0.7/' \
	-e 's/^target .*/target = low 0.17 4 4 0.6 1.1 0.1 0.7/' "$WORK/bh5.ppfd" > "$WORK/bh6.ppfd"
warned "above a low bed next to a tall one: warned" bh6.ppfd 'target "low" : light scattered back' 1
warned "  leafscatter advised" bh6.ppfd 'use leafscatter' 1
sed 's/^wall = all w/&\npanel = cut 0.05 0.05 0.2 0.6 0.05 0.3 0.05 0.75 0.2 w/' "$WORK/bh6.ppfd" > "$WORK/bh6s.ppfd"
warned "  not where it is an input error" bh6s.ppfd 'use leafscatter' 0
# 鏡面の側壁と群落 : 細かい格子で形態係数の上限を超えるときは粗い格子で計算する
cat > "$WORK/bh7.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 655 665 10
material = w gray 0.7
material = m gray 0.02 specular 0.95
material = leaf gray 0 0
spectrum = q mono 660
specbounce = 9
wall = all w
wall = side m
patchdiv = 5 5
chamber = 1.2 0.6 0.5
led = 0.5 0.3 0.45 20 q
canopy = 0.3 0.05 10 0.5 leaf
target = t0 0.31 3 2
end
EOT
run bh7.ppfd
if grep -q 'too many mirror images x patches' "$WORK/ppfd.log"; then echo "mirrors + canopy: coarse grid, logged -> OK"
else echo "mirrors + canopy: coarse grid, logged -> NG" >&2; status=1; fi
# 出す光が消費電力より多い灯具
sed 's/^led .*/led = 0.6 0.4 0.75 20 q input 8/; /^canopy/d' "$WORK/bh5.ppfd" > "$WORK/bh8.ppfd"
warned "more light than electrical input: warned" bh8.ppfd 'emit more light than' 1
sed 's/input 8/input 38/' "$WORK/bh8.ppfd" > "$WORK/bh8b.ppfd"
warned "  quiet for a real lamp" bh8b.ppfd 'emit more light than' 0

echo "== (bi) leafscatter without full shelves: racks with aisles, beds of different heights, mirrors =="
# 段の間が棚板で仕切られていないとき、群落の上下面も小矩形として途中のベッドを通しながら配る
# 鏡面の天井 + ベッド = z で 2 倍の箱 (ベッドとその鏡像が棚板なしで 2 段に並ぶ)
cat > "$WORK/bi.inc" <<EOT
OpenPPFD 1 0
wavelength = 550 560 10
patchdiv = 5 5
specbounce = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.7
material = b gray 0.4
material = m gray 0 specular 1
material = leaf gray 0.4 0.4
spectrum = s mono 555
led = 0.4 0.4 0.8 5 s iso
led = 0.9 0.4 0.85 5 s beam 1
target = up 0.72 5 5
target = in 0.4 5 5 0.2 0.7 0.1 0.7
target = lo 0.1 5 5
EOT
{ cat "$WORK/bi.inc"; cat <<EOT
chamber = 1.2 0.9 0.9
wall = all w
wall = floor b
wall = ceiling m
canopy = 0.5 0.3 2 0.5 leaf 0.2 0.7 0.1 0.7
end
EOT
} > "$WORK/bi1.ppfd"
{ cat "$WORK/bi.inc"; cat <<EOT
chamber = 1.2 0.9 1.8
wall = xmin w div 5 10
wall = xmax w div 10 5
wall = ymin w div 10 5
wall = ymax w div 5 10
wall = floor b
wall = ceiling b
led = 0.4 0.4 1.0 5 s iso
led = 0.9 0.4 0.95 5 s beam 1 dir 0 0 1
canopy = 0.5 0.3 2 0.5 leaf 0.2 0.7 0.1 0.7
canopy = 1.5 1.3 2 0.5 leaf 0.2 0.7 0.1 0.7
end
EOT
} > "$WORK/bi1r.ppfd"
run bi1.ppfd
chkabs "no shelf: mirror ceiling closure" "$(logval 'closure error')" 2e-6
for t in up in lo; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_bi1$t.csv"; done
run bi1r.ppfd
for t in up in lo; do
	chkabs "no shelf: mirror ceiling == doubled ($t)" "$(maxdiff map_bi1$t.csv ppfd_map_$t.csv)" 1e-6
done
# 断面いっぱいの棚板で仕切った 2 段 (面どうしの経路) = 縁に 1 µm のすき間を空けた棚板 (小矩形の経路)
{ cat "$WORK/bi.inc"; cat <<EOT
chamber = 1.2 0.9 0.9
wall = all w
occluder = sh 0 1.2 0 0.9 0.45 0.45 b
led = 0.5 0.4 0.4 5 s beam 1
canopy = 0.25 0.12 2 0.5 leaf 0.2 0.7 0.1 0.7
canopy = 0.65 0.52 2 0.5 leaf 0.2 0.7 0.1 0.7
end
EOT
} > "$WORK/bi2.ppfd"
sed 's/^occluder .*/occluder = sh 0.000001 1.2 0 0.9 0.45 0.45 b/' "$WORK/bi2.ppfd" > "$WORK/bi2g.ppfd"
run bi2.ppfd
cp "$WORK/ppfd_summary.csv" "$WORK/bi2.csv"
run bi2g.ppfd
for t in up in lo; do
	chk "no shelf: 1 um slit == full shelf ($t)" "$(sumrow $t 5)" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bi2.csv")" 2e-3
done
# 通路のあるラック (棚板に載せた 2 段) と、高さの違うベッドを光子追跡と比べる
cat > "$WORK/bi3.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.8 1.0 1.6
patchdiv = 6 6
targetsub = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.8
material = tray gray 0.5
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
occluder = tr 0.4 1.4 0.1 0.9 0.8 0.8 tray
canopy = 0.35 0.1 3 0.5 leaf 0.4 1.4 0.1 0.9
canopy = 1.05 0.8 2 0.5 leaf 0.4 1.4 0.1 0.9
array = 0.65 0.35 0.78 2 2 0.5 0.3 3 s size 0.05 0.2 2 4
array = 0.65 0.35 1.5 2 2 0.5 0.3 3 s size 0.05 0.2 2 4
target = top1 0.36 6 6 0.4 1.4 0.1 0.9
target = low1 0.08 6 6 0.4 1.4 0.1 0.9
target = top2 1.06 6 6 0.4 1.4 0.1 0.9
sensor = aisle 0.1 0 0 0.1 0 1.6 0.1 1 0 6 6
end
EOT
cat > "$WORK/bi4.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.8 1.0 1.6
patchdiv = 6 6
targetsub = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.8
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
canopy = 0.45 0.1 3 0.5 leaf 0.2 0.8 0.1 0.9
canopy = 0.75 0.4 2 0.5 leaf 0.8 1.6 0.1 0.9
led = 0.9 0.5 1.5 10 s size 0.8 0.6 4 4
target = top1 0.47 6 6 0.2 0.8 0.1 0.9
target = low1 0.08 6 6 0.2 0.8 0.1 0.9
target = top2 0.77 6 6 0.8 1.6 0.1 0.9
sensor = aisle 0.1 0 0 0.1 0 1.6 0.1 1 0 6 6
end
EOT
for f in bi3 bi4; do
	run $f.ppfd
	chkabs "no shelf: $f closure" "$(logval 'closure error')" 2e-5
	cp "$WORK/ppfd_summary.csv" "$WORK/$f.csv"
	sed 's/^end/montecarlo = 3000000 5\nend/' "$WORK/$f.ppfd" > "$WORK/${f}m.ppfd"
	run ${f}m.ppfd
	for t in top1 low1 top2 aisle; do
		chk "no shelf: $f $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/$f.csv")" "$(sumrow $t 5)" 2e-2
		chk "no shelf: $f $t irradiance vs MC" "$(awk -F, -v n=$t '$1 == n {print $14}' "$WORK/$f.csv")" "$(sumrow $t 14)" 2e-2
	done
done

# 棚から葉がはみ出した群落 (面の一部だけが棚・斜めに置いた板に乗る) = 1 um 持ち上げた群落、光子追跡
cat > "$WORK/bi5.inc" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.6 1.0 1.4
patchdiv = 6 6
targetsub = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.8
material = t gray 0.5
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
led = 0.8 0.5 1.3 10 s size 0.8 0.6 4 4
target = top 0.92 6 6 0.3 1.3 0.2 0.8
target = low 0.45 6 6 0.3 1.3 0.2 0.8
target = flr 0.05 8 5
canopy = 0.9 0.6 3 0.5 leaf 0.3 1.3 0.2 0.8
EOT
{ cat "$WORK/bi5.inc"; echo "occluder = tr 0.2 0.83 0.1 0.9 0.57 0.6 t"; echo end; } > "$WORK/bi5a.ppfd"
{ cat "$WORK/bi5.inc"; echo "panel = tr 0.65 0.25 0.6 1.12 0.42 0.6 0.55 0.53 0.6 t"; echo end; } > "$WORK/bi5b.ppfd"
for f in bi5a bi5b; do
	run $f.ppfd
	chkabs "overhanging canopy: $f closure" "$(logval 'closure error')" 1e-3
	cp "$WORK/ppfd_summary.csv" "$WORK/$f.csv"
	sed 's/^canopy = 0.9 0.6 /canopy = 0.900001 0.600001 /' "$WORK/$f.ppfd" > "$WORK/${f}g.ppfd"
	run ${f}g.ppfd
	for t in top low flr; do
		chk "overhanging canopy: $f $t == 1 um gap" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/$f.csv")" "$(sumrow $t 5)" 1e-3
	done
done
sed 's/^end/montecarlo = 2000000 5\nend/' "$WORK/bi5a.ppfd" > "$WORK/bi5m.ppfd"
run bi5m.ppfd
for t in top low flr; do
	chk "overhanging canopy: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bi5a.csv")" "$(sumrow $t 5)" 2e-2
done

echo "== (bj) boxes, partitions and lamps inside a leafscatter canopy (split automatically) vs photon tracing =="
# 群落の中の棚・灯具を付けた箱・鉛直な仕切り : 面で割ったベッドとして解く。光子追跡は割らずに 3 次元で追う
cat > "$WORK/bj.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.6 1.0 1.4
patchdiv = 6 6
targetsub = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.8
material = t gray 0.5
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
occluder = bar 0.3 1.3 0.46 0.54 0.7 0.74 t
occluder = part 0.8 0.8 0.2 0.46 0.5 0.8 t
led = 0.8 0.5 1.3 10 s size 0.8 0.6 4 4
led = 0.8 0.5 0.69 2 s beam 1 size 0.04 0.8 1 8
canopy = 0.9 0.5 3 0.5 leaf 0.3 1.3 0.2 0.8
target = top 0.92 6 6 0.3 1.3 0.2 0.8
target = up 0.82 6 6 0.3 1.3 0.2 0.8
target = dn 0.6 6 6 0.3 1.3 0.2 0.8
target = low 0.45 6 6 0.3 1.3 0.2 0.8
sensor = aisle 0.1 0 0 0.1 0 1.4 0.1 1 0 6 6
end
EOT
run bj.ppfd
chkabs "inside: closure" "$(logval 'closure error')" 1e-3
cp "$WORK/ppfd_summary.csv" "$WORK/bj.csv"
sed 's/^end/montecarlo = 3000000 5\nend/' "$WORK/bj.ppfd" > "$WORK/bjm.ppfd"
run bjm.ppfd
for t in top up dn low aisle; do
	chk "inside: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bj.csv")" "$(sumrow $t 5)" 2.5e-2
	chk "inside: $t irradiance vs MC" "$(awk -F, -v n=$t '$1 == n {print $14}' "$WORK/bj.csv")" "$(sumrow $t 14)" 2.5e-2
done

echo "== (bk) trays close above or below a leafscatter canopy (split at their edges) =="
# 1 本のカラムは横に一様とみなすので、割らないとトレイの陰の葉が平均の明るさで光る (PPFD +12%、R:FR -26%)
cat > "$WORK/bk.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.8 1.2 1.6
patchdiv = 8 8
targetsub = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.8
material = t gray 0.5
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
occluder = tray 1.0 1.6 0.1 1.1 0.64 0.66 t
led = 0.9 0.6 1.5 10 s size 1.2 0.8 6 4
canopy = 0.6 0.3 3 0.5 leaf 0.3 1.5 0.2 1.0
target = ut 0.601 6 6 1.0 1.5 0.2 1.0
target = um 0.45 6 6 1.0 1.5 0.2 1.0
target = ul 0.299 6 6 1.0 1.5 0.2 1.0
target = top 0.601 6 6 0.3 1.5 0.2 1.0
end
EOT
run bk.ppfd
if grep -q 'split into 2 pieces at the edges' "$WORK/ppfd.log"; then echo "tray: split logged -> OK"
else echo "tray: split logged -> NG" >&2; status=1; fi
chkabs "tray: closure" "$(logval 'closure error')" 1e-3
cp "$WORK/ppfd_summary.csv" "$WORK/bk.csv"
for t in ut um ul top; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_bk$t.csv"; done
sed 's/^canopy .*/canopy = 0.6 0.3 3 0.5 leaf 0.3 1.0 0.2 1.0\ncanopy = 0.6 0.3 3 0.5 leaf 1.0 1.5 0.2 1.0/' "$WORK/bk.ppfd" > "$WORK/bkh.ppfd"
run bkh.ppfd
chkabs "tray: automatic == split by hand" "$(for t in ut um ul top; do maxdiff map_bk$t.csv ppfd_map_$t.csv; done | sort -g | tail -1)" 1e-9
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bk.ppfd" > "$WORK/bkm.ppfd"
run bkm.ppfd
for t in ut um ul top; do
	chk "tray: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bk.csv")" "$(sumrow $t 5)" 5e-2
	chk "tray: $t R:FR vs MC" "$(awk -F, -v n=$t '$1 == n {print $15}' "$WORK/bk.csv")" "$(sumrow $t 15)" 8e-2
done
# 片が増えすぎるなら割らずに知らせる
sed "s/^patchdiv .*/patchdiv = 2 2/; s/^targetsub .*//; s/^occluder .*/$(awk 'BEGIN {for (i = 0; i < 24; i++) printf "occluder = o%d %.2f %.2f %.2f %.2f 0.64 0.64 t\\n", i, 0.35 + (i%6)*0.19, 0.45 + (i%6)*0.19, 0.25 + int(i/6)*0.19, 0.35 + int(i/6)*0.19}')/" "$WORK/bk.ppfd" > "$WORK/bkn.ppfd"
run bkn.ppfd
if grep -q 'NOT split at the edges' "$WORK/ppfd.log"; then echo "tray: too many pieces, not split and logged -> OK"
else echo "tray: too many pieces, not split and logged -> NG" >&2; status=1; fi
warned "tray: too many pieces, warned" bkn.ppfd 'shelf or tray close' 1

echo "== (bl) lamps of different colour over a leafscatter canopy : even PPFD, uneven far red =="
# PPFD は左右で同じでも、遠赤色が片寄ると葉の返す光の R:FR がずれる。PPFD だけを見て黙らない
cat > "$WORK/bl.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.8 1.0 1.4
patchdiv = 6 6
targetsub = 2
leafscatter = on
leafdiv = 1 1
material = w gray 0.5
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.8
spectrum = q table 660:1 730:0.1
wall = all w
led = 0.35 0.5 1.3 0 s ppf 30 size 0.6 0.6 4 4
led = 1.45 0.5 1.3 0 q ppf 30 size 0.6 0.6 4 4
canopy = 0.5 0.2 3 0.5 leaf 0.2 1.6 0.2 0.8
sensor = left 0.2 0.8 0.52 0.9 0.8 0.52 0.2 0.2 0.52 4 4
sensor = right 0.9 0.8 0.52 1.6 0.8 0.52 0.9 0.2 0.52 4 4
end
EOT
sed 's/ q ppf / s ppf /' "$WORK/bl.ppfd" > "$WORK/bl1.ppfd"
sed 's/^leafdiv .*/leafdiv = 4 4/' "$WORK/bl.ppfd" > "$WORK/bl4.ppfd"
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bl.ppfd" > "$WORK/blm.ppfd"
warned "two colours, even PPFD: warned"  bl.ppfd  'lit unevenly in the .*leafdiv = 4 4' 1
warned "same colour: silent"             bl1.ppfd 'lit unevenly' 0
warned "two colours, leafdiv 4 4: silent" bl4.ppfd 'lit unevenly' 0
run bl4.ppfd
cp "$WORK/ppfd_summary.csv" "$WORK/bl4.csv"
run blm.ppfd
for t in left right; do
	chk "two colours: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bl4.csv")" "$(sumrow $t 5)" 5e-2
	chk "two colours: $t R:FR vs MC" "$(awk -F, -v n=$t '$1 == n {print $15}' "$WORK/bl4.csv")" "$(sumrow $t 15)" 6e-2
done

echo "== (bm) unevenly lit leafscatter canopy : leafdiv chosen automatically =="
# leafdiv を書いていなければ、むらが大きいときだけ 4 x 4 に割って解き直す。手で書いた計算と同じ値になり、
# leafdiv = 1 1 と書けば割らない。解き直しで鏡像の灯具が二重に数えられないよう、鏡面の壁を入れる
cat > "$WORK/bm.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.6 0.9 1.1
patchdiv = 6 6
targetsub = 2
leafscatter = on
material = w gray 0.4
material = m gray 0.05 specular 0.8
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
wall = xmax m
led = 0.35 0.45 1.0 10 s size 0.3 0.6 3 4
canopy = 0.5 0.25 3 0.5 leaf 0.1 1.3 0.15 0.75
target = low 0.2 6 4 0.1 1.3 0.15 0.75
sensor = ul 0.1 0.75 0.52 0.7 0.75 0.52 0.1 0.15 0.52 4 4
sensor = ur 0.7 0.75 0.52 1.3 0.75 0.52 0.7 0.15 0.52 4 4
end
EOT
sed 's/^end/leafdiv = 4 4\nend/' "$WORK/bm.ppfd" > "$WORK/bm4.ppfd"
sed 's/^end/leafdiv = 1 1\nend/' "$WORK/bm.ppfd" > "$WORK/bm1.ppfd"
sed 's/^led .*/led = 0.8 0.45 1.05 10 s size 0.85 1.5 5 8/; s/^wall = xmax m/wall = side m/' "$WORK/bm.ppfd" > "$WORK/bme.ppfd"
sed 's/^end/leafdiv = 1 1\nend/' "$WORK/bme.ppfd" > "$WORK/bme1.ppfd"
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bm.ppfd" > "$WORK/bmm.ppfd"
run bm4.ppfd
for t in low ul ur; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_bm$t.csv"; done
warned "auto leafdiv: no warning left" bm.ppfd 'lit unevenly' 0
if grep -q 'leafdiv = 4 4 chosen automatically' "$WORK/ppfd.log"; then echo "auto leafdiv: logged -> OK"
else echo "auto leafdiv: logged -> NG" >&2; status=1; fi
chkabs "auto leafdiv == written leafdiv = 4 4" "$(for t in low ul ur; do maxdiff map_bm$t.csv ppfd_map_$t.csv; done | sort -g | tail -1)" 1e-12
cp "$WORK/ppfd_summary.csv" "$WORK/bm.csv"
warned "leafdiv = 1 1 is respected and warned" bm1.ppfd 'lit unevenly' 1
run bmm.ppfd
for t in low ul ur; do
	chk "auto leafdiv: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bm.csv")" "$(sumrow $t 5)" 5e-2
	chk "auto leafdiv: $t R:FR vs MC" "$(awk -F, -v n=$t '$1 == n {print $15}' "$WORK/bm.csv")" "$(sumrow $t 15)" 6e-2
done
# 一様に照らされた群落は割らない (値も時間も変わらない)
run bme1.ppfd
for t in low ul ur; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_bm$t.csv"; done
run bme.ppfd
if grep -q 'chosen automatically' "$WORK/ppfd.log"; then echo "even light: not split -> NG" >&2; status=1
else echo "even light: not split -> OK"; fi
chkabs "even light == leafdiv = 1 1" "$(for t in low ul ur; do maxdiff map_bm$t.csv ppfd_map_$t.csv; done | sort -g | tail -1)" 1e-12
# 5 ベッドの列 (80 片)。ベッドごとに片側だけ照らす。以前は片が多いとして割らず、明るい側と暗い側がずれた
cat > "$WORK/bm5.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 3.1 0.9 0.9
patchdiv = 8 5
targetsub = 2
leafscatter = on
material = w gray 0.4
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
$(awk 'BEGIN {for (i = 0; i < 5; i++) printf "canopy = 0.4 0.15 2.5 0.5 leaf %.1f %.1f 0.15 0.75\nled = %.2f 0.45 0.8 10 s beam 12\n", 0.1 + 0.6 * i, 0.6 + 0.6 * i, 0.2 + 0.6 * i}')
sensor = ul 1.3 0.75 0.42 1.55 0.75 0.42 1.3 0.15 0.42 3 6
sensor = ur 1.55 0.75 0.42 1.8 0.75 0.42 1.55 0.15 0.42 3 6
end
EOT
sed 's/^end/montecarlo = 6000000 5\nend/' "$WORK/bm5.ppfd" > "$WORK/bm5m.ppfd"
warned "five beds: no warning left" bm5.ppfd 'lit unevenly' 0
if grep -q 'chosen automatically' "$WORK/ppfd.log"; then echo "five beds: split -> OK"
else echo "five beds: split -> NG" >&2; status=1; fi
cp "$WORK/ppfd_summary.csv" "$WORK/bm5.csv"
run bm5m.ppfd
for t in ul ur; do
	chk "five beds: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bm5.csv")" "$(sumrow $t 5)" 6e-2
	chk "five beds: $t R:FR vs MC" "$(awk -F, -v n=$t '$1 == n {print $15}' "$WORK/bm5.csv")" "$(sumrow $t 15)" 6e-2
done
# 割ると片が多すぎる群落 (33 ベッド x 16) は割らずに知らせる
sed "s/^patchdiv .*/patchdiv = 2 2/; s/^targetsub .*//; /^wall = xmax/d; /^target /d; /^sensor = ur/d; s/3 4$/1 2/; s/4 4$/2 2/; s/^canopy .*/$(awk 'BEGIN {for (i = 0; i < 33; i++) printf "canopy = 0.5 0.25 3 0.5 leaf %.3f %.3f %.2f %.2f\\n", 0.1 + 0.12 * (i % 11), 0.2 + 0.12 * (i % 11), 0.1 + 0.25 * int(i / 11), 0.3 + 0.25 * int(i / 11)}')/" "$WORK/bm.ppfd" > "$WORK/bmn.ppfd"
warned "too many pieces: not split, warned" bmn.ppfd 'lit unevenly' 1
if grep -q 'NOT split automatically' "$WORK/ppfd.log"; then echo "too many pieces: logged -> OK"
else echo "too many pieces: logged -> NG" >&2; status=1; fi

echo "== (bn) even light from above + a lamp at the side of a leafscatter canopy =="
# 上からの光が一様だと、上向きの光だけの判定では横からの補光の片寄りが見えず、割らずに黙っていた
# (群落の下の R:FR が左右で +17% / -29%)。葉が受けるのは全方向の光なので 6 方向の和でも見る
cat > "$WORK/bn.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.8 1.0 1.4
patchdiv = 6 6
targetsub = 2
leafscatter = on
material = d gray 0.3
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all d
led = 0.9 0.5 1.3 10 s size 0.8 1.4 4 6
led = 0.1 0.5 0.45 5 s dir 1 0 0
canopy = 0.6 0.3 3 0.5 leaf 0.3 1.5 0.2 0.8
target = ml 0.45 6 6 0.3 0.9 0.2 0.8
target = mr 0.45 6 6 0.9 1.5 0.2 0.8
target = ll 0.299 6 6 0.3 0.9 0.2 0.8
target = lr 0.299 6 6 0.9 1.5 0.2 0.8
end
EOT
sed 's/^end/leafdiv = 1 1\nend/' "$WORK/bn.ppfd" > "$WORK/bn1.ppfd"
sed 's/^end/leafdiv = 4 4\nend/' "$WORK/bn.ppfd" > "$WORK/bn4.ppfd"
sed '/^led = 0.1/d' "$WORK/bn.ppfd" > "$WORK/bne.ppfd"
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bn.ppfd" > "$WORK/bnm.ppfd"
warned "side lamp: leafdiv = 1 1 warned" bn1.ppfd 'lit unevenly (all directions)' 1
run bn4.ppfd
for t in ml mr ll lr; do cp "$WORK/ppfd_map_$t.csv" "$WORK/map_bn$t.csv"; done
warned "side lamp: split, no warning left" bn.ppfd 'lit unevenly' 0
if grep -q 'chosen automatically' "$WORK/ppfd.log"; then echo "side lamp: split automatically -> OK"
else echo "side lamp: split automatically -> NG" >&2; status=1; fi
chkabs "side lamp: automatic == leafdiv = 4 4" "$(for t in ml mr ll lr; do maxdiff map_bn$t.csv ppfd_map_$t.csv; done | sort -g | tail -1)" 1e-12
cp "$WORK/ppfd_summary.csv" "$WORK/bn.csv"
run bnm.ppfd
for t in ml mr ll lr; do
	chk "side lamp: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bn.csv")" "$(sumrow $t 5)" 5e-2
	chk "side lamp: $t R:FR vs MC" "$(awk -F, -v n=$t '$1 == n {print $15}' "$WORK/bn.csv")" "$(sumrow $t 15)" 6e-2
done
run bne.ppfd
if grep -q 'chosen automatically' "$WORK/ppfd.log"; then echo "no side lamp: not split -> NG" >&2; status=1
else echo "no side lamp: not split -> OK"; fi

echo "== (bo) leafscatter canopy lit only from the side : warned only when one edge stays dark =="
# 白い壁なら反射光が暗い側を埋めるので、4 x 4 で足りる (以前は「10% 以上ずれる」と必ず警告していた)。
# 暗い壁では暗い側が 8 x 8 でも 20% 前後ずれるので警告する
cat > "$WORK/bo.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.6 1.0 1.2
patchdiv = 6 6
targetsub = 2
leafscatter = on
material = w gray 0.8
material = d gray 0.1
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all w
led = 0.05 0.5 0.35 20 s dir 1 0 0
canopy = 0.5 0.2 1.5 0.5 leaf 0.2 1.4 0.2 0.8
target = ml 0.35 6 6 0.2 0.8 0.2 0.8
target = mr 0.35 6 6 0.8 1.4 0.2 0.8
target = ll 0.199 6 6 0.2 0.8 0.2 0.8
target = lr 0.199 6 6 0.8 1.4 0.2 0.8
end
EOT
sed 's/^wall = all w/wall = all d/' "$WORK/bo.ppfd" > "$WORK/bod.ppfd"
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bo.ppfd" > "$WORK/bom.ppfd"
warned "side light, dark walls: warned" bod.ppfd 'from below or from the side.*(use montecarlo)' 1
warned "side light, white walls: silent" bo.ppfd 'leafscatter :' 0
if grep -q 'chosen automatically' "$WORK/ppfd.log"; then echo "side light: split automatically -> OK"
else echo "side light: split automatically -> NG" >&2; status=1; fi
cp "$WORK/ppfd_summary.csv" "$WORK/bo.csv"
run bom.ppfd
for t in ml mr ll lr; do
	chk "side light: $t PPFD vs MC" "$(awk -F, -v n=$t '$1 == n {print $5}' "$WORK/bo.csv")" "$(sumrow $t 5)" 5e-2
	chk "side light: $t R:FR vs MC" "$(awk -F, -v n=$t '$1 == n {print $15}' "$WORK/bo.csv")" "$(sumrow $t 15)" 6e-2
done

echo "== (bp) thin divider missed by targetsub = 2, and advice for a split canopy =="
# 幅 2 cm の仕切り 2 枚が横切る面では、2 x 2 点も 3 x 3 点も仕切りを外し、面の平均が 2% ほどずれたまま
# 警告が出なかった (確認の点は 4 x 4 以上)。targetsub = 8 なら光子追跡と合う
cat > "$WORK/bp.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 655 665 5
chamber = 1.6 1.0 1.6
patchdiv = 6 6
targetsub = 2
material = d gray 0.18
wall = all d
spectrum = s mono 660
led = 0.8 0.5 1.45 10 s size 0.7 0.95 6 6
occluder = p 0.8 0.82 0 1.0 0.7 1.0 d
occluder = q 0.59 0.61 0 1.0 0.7 1.0 d
target = up 0.76 6 6 0.2 1.46 0.1 0.8
end
EOT
sed 's/^targetsub .*/targetsub = 8/' "$WORK/bp.ppfd" > "$WORK/bp8.ppfd"
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bp.ppfd" > "$WORK/bpm.ppfd"
warned "thin divider, targetsub = 2: warned" bp.ppfd 'average PPFD is off' 1
bpe=$(sed -n 's/.*"up" : targetsub = 2 is not enough.* PPFD by \([-+0-9.]*\) %.*/\1/p' "$WORK/ppfd.log")
BP2=$(sumrow up 5)
warned "thin divider, targetsub = 8: silent" bp8.ppfd 'average PPFD is off' 0
BP8=$(sumrow up 5)
run bpm.ppfd
chk "thin divider: targetsub = 8 vs MC" "$BP8" "$(sumrow up 5)" 1e-2
# 書いたずれ [%] = 光子追跡との差
chkabs "thin divider: warned size" "$(awk -v a="$BP2" -v m="$(sumrow up 5)" -v e="${bpe:-999}" 'BEGIN {print (m / a - 1) - (e / 100)}')" 0.006
# 1 つの隅だけを照らした群落 : 暗い側は 4 x 4 より細かくしても直らないので、細かくするようには勧めない
cat > "$WORK/bpl.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.3 1.0 1.4
patchdiv = 4 4
leafscatter = on
material = d gray 0.17
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all d
led = 1.2 0.9 1.25 10 s beam 40
canopy = 0.54 0.12 1.8 0.5 leaf 0.3 0.95 0.2 0.8
target = mid 0.33 4 4 0.3 0.95 0.2 0.8
end
EOT
sed 's/^end/leafdiv = 2 4\nend/' "$WORK/bpl.ppfd" > "$WORK/bpl2.ppfd"
warned "canopy split 4 x 4: montecarlo advised" bpl.ppfd 'lit unevenly.*finer leafdiv does not help; use montecarlo' 1
warned "canopy split 4 x 4: no finer leafdiv"   bpl.ppfd 'use leafdiv' 0
warned "canopy split 2 x 4: 4 x 4 advised"      bpl2.ppfd 'lit unevenly.*use leafdiv = 4 4' 1

echo "== (bq) estimate for a canopy without leafscatter : also the light that leaves the far side =="
# 暗い部屋では群落の下の遠赤色が表示より 2 割少ない (下に葉が無く、返る光が無い)。以前の警告は
# 返る光だけを数えて向きが逆で、大きさも 1/3 だった。見積もりの値を光子追跡と比べる
cat > "$WORK/bq.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 660 730 70
chamber = 1.6 1.0 1.6
patchdiv = 6 6
targetsub = 2
material = d gray 0.1
material = leaf table 660:0.06:0.03 730:0.45:0.42
spectrum = s table 660:1 730:0.5
wall = all d
led = 0.8 0.5 1.5 10 s size 0.7 1.1 4 6
canopy = 0.45 0.2 3 0.5 leaf 0.2 1.4 0.15 0.85
target = lo 0.15 4 4 0.2 1.4 0.15 0.85
sensor = dn 0.2 0.85 0.57 1.4 0.85 0.57 0.2 0.15 0.57 4 4
end
EOT
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bq.ppfd" > "$WORK/bqm.ppfd"
run bq.ppfd
RQ=$(sumrow lo 15)
for t in lo dn; do
	sed -n 's/.*"'$t'" : light scattered back.*R:FR should be about \([0-9.]*\), not.*/\1/p' "$WORK/ppfd.log" > "$WORK/bq_$t.txt"
done
run bqm.ppfd
for t in lo dn; do
	est=$(cat "$WORK/bq_$t.txt")
	chk "no leafscatter: $t R:FR estimate vs MC" "${est:-999}" "$(sumrow $t 15)" 15e-2
done
if awk -v a="$RQ" -v b="$(sumrow lo 15)" 'BEGIN {exit !(b > 1.15 * a)}'; then echo "no leafscatter: R:FR below is higher than shown -> OK"
else echo "no leafscatter: R:FR below is higher than shown -> NG" >&2; status=1; fi

echo "== (br) uniformity : the darkest cell depends on whether its center is in the shadow =="
# 平均は 1% も変わらないのに、影の縁のマスの中心が陰に入ると最小 / 平均が 4 割低い。
# 以前は平均しか見ず黙っていた。書いた値 = マスの中を平均した光子追跡の値
cat > "$WORK/br.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 5
chamber = 2 1.4 1.2
patchdiv = 4 4
material = k gray 0
material = t gray 0.2
spectrum = g mono 555
wall = all k
led = 0.6 0.7 1.1 5 g
led = 1.4 0.7 1.1 5 g
occluder = o 0.45 0.65 0.3 0.7 0.4 0.4 t
target = crop 0.3 8 8
end
EOT
sed 's/^end/montecarlo = 6000000 5\nend/' "$WORK/br.ppfd" > "$WORK/brm.ppfd"
sed 's/^end/targetsub = 8\nend/' "$WORK/br.ppfd" > "$WORK/br8.ppfd"
run br.ppfd 2> "$WORK/br.err"
u0=$(sumrow crop 8); a0=$(sumrow crop 5)
est=$(sed -n 's/.*"crop" : min . average is .* but about \([0-9.]*\) with.*/\1/p' "$WORK/ppfd.log")
if grep -q '"crop" : min / average' "$WORK/br.err"; then echo "uniformity: warned -> OK"
else echo "uniformity: warned -> NG" >&2; status=1; fi
run brm.ppfd
chk "uniformity: warned value vs MC" "${est:-999}" "$(sumrow crop 8)" 4e-2
chk "uniformity: average is fine" "$a0" "$(sumrow crop 5)" 15e-3
um=$(sumrow crop 8)
if awk -v a="$u0" -v b="$um" 'BEGIN {exit !(a < 0.87 * b)}'; then echo "uniformity: cell centers are off -> OK"
else echo "uniformity: cell centers are off -> NG ($u0 $um)" >&2; status=1; fi
run br8.ppfd
chk "uniformity: targetsub = 8 vs MC" "$(sumrow crop 8)" "$um" 3e-2
if grep -q 'min / average is' "$WORK/ppfd.log"; then echo "uniformity: quiet with targetsub = 8 -> NG" >&2; status=1
else echo "uniformity: quiet with targetsub = 8 -> OK"; fi
# 平均が反射光でもずれるとき (2 つのベッドの下の面) : 平均に反射光の差を足さないと 1 割を超えず、
# 均斉度が 14% 高いまま黙っていた
cat > "$WORK/br5.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 400 750 10
chamber = 2.32 0.94 1.46
patchdiv = 6 6
material = w gray 0.65
material = f gray 0.42
material = leaf table 400:0.05:0.02 550:0.12:0.1 660:0.06:0.03 700:0.15:0.15 730:0.42:0.4 750:0.45:0.45
spectrum = a sum 450 20 0.3 660 20 1 730 25 0.15
wall = all w
wall = floor f
led = 1.16 0.47 1.36 10 a size 0.56 1.62 4 6 beam 2
led = 0.6 0.4 1.16 4 a dir 0.03 0.2 -1
canopy = 0.49 0.19 5.61 0.5 leaf 0.21 1.1 0.11 0.8
canopy = 0.49 0.19 3.01 0.5 leaf 1.26 2.15 0.11 0.8
target = lo 0.16 8 8 0.21 2.15 0.11 0.8
end
EOT
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/br5.ppfd" > "$WORK/br5m.ppfd"
run br5.ppfd
est=$(sed -n 's/.*"lo" : min . average is .* but about \([0-9.]*\) with.*/\1/p' "$WORK/ppfd.log")
run br5m.ppfd
chk "uniformity: reflected light counted in the average" "${est:-999}" "$(sumrow lo 8)" 8e-2
# マスの端 4% だけにかかる明部 : 以前の点の並びでは 4 x 4 でも 5 x 5 でも全部のマスで見逃した。
# 遠くの細いビームは平行光とみなせ、x < 0.9906 が板 (縁 0.9953) の陰
cat > "$WORK/br4.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 550 560 5
chamber = 2 1 2
patchdiv = 4 4
targetsub = 4
material = k gray 0
spectrum = g mono 555
wall = all k
led = 1.0 0.5 1.9 5 g
occluder = o 0 0.9953 0 1 0.95 0.95 k
target = edge 0 2 2 0.8 1.2 0.3 0.7
end
EOT
sed 's/^targetsub.*/targetsub = 32/' "$WORK/br4.ppfd" > "$WORK/br5.ppfd"
run br5.ppfd
e32=$(sumrow edge 5)
run br4.ppfd
chk "bright sliver at a cell edge: 4 vs 32" "$(sumrow edge 5)" "$e32" 2e-2

echo "== (bs) light absorbed by the canopy without leafscatter =="
# 群落の吸収は残差なので、捨てた散乱光 (最後は壁が吸収する) まで入り、光量子 2〜4%・放射束 3〜15% 大きい。
# ログに書く補正値 (葉が返す光で壁の吸収が増える分を引く) を光子追跡と比べる
cat > "$WORK/bs.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 400 750 10
chamber = 1.5 1.1 1.5
patchdiv = 6 6
material = w gray 0.75
material = f gray 0.3
material = m gray 0.05 specular 0.8
material = leaf table 400:0.05:0.02 550:0.12:0.1 660:0.06:0.03 700:0.15:0.15 730:0.42:0.4 750:0.45:0.45
spectrum = a sum 450 20 0.3 660 20 1 730 25 0.5
wall = all w
wall = floor f
led = 0.75 0.55 1.4 10 a size 0.7 1.0 4 6
canopy = 0.5 0.2 2.5 0.5 leaf 0.2 1.3 0.15 0.95
target = up 0.55 4 4
end
EOT
sed 's/^led/wall = xmin m\nspecbounce = 6\nled/' "$WORK/bs.ppfd" > "$WORK/bsx.ppfd"
logval() { sed -n "s/^$1 *= *\\([0-9.e+-]*\\).*/\\1/p" "$WORK/ppfd.log"; }
for v in bs bsx; do
	sed 's/^end/montecarlo = 3000000 5\nend/' "$WORK/$v.ppfd" > "$WORK/${v}m.ppfd"
	run $v.ppfd
	raw=$(logval 'absorbed by canopy')
	cw=$(sed -n 's/.*by the leaves : about \([0-9.e+-]*\) W, .*/\1/p' "$WORK/ppfd.log")
	cq=$(sed -n 's/.*by the leaves : about .* W, \([0-9.e+-]*\) umol.*/\1/p' "$WORK/ppfd.log")
	run ${v}m.ppfd
	mw=$(logval 'absorbed by canopy')
	chk "canopy absorption: $v corrected W vs MC" "${cw:-999}" "$mw" 6e-2
	chk "canopy absorption: $v corrected PPF vs MC" "${cq:-999}" "$(logval 'canopy PPF capture')" 2e-2
	if awk -v a="$raw" -v b="$mw" 'BEGIN {exit !(a > 1.06 * b)}'; then echo "canopy absorption: $v residual is too large -> OK"
	else echo "canopy absorption: $v residual is too large -> NG ($raw $mw)" >&2; status=1; fi
done
sed 's/^material = leaf .*/material = leaf gray 0 0/' "$WORK/bs.ppfd" > "$WORK/bsk.ppfd"
run bsk.ppfd
if grep -q 'scattered back by the leaves' "$WORK/ppfd.log"; then echo "canopy absorption: no correction for black leaves -> NG" >&2; status=1
else echo "canopy absorption: no correction for black leaves -> OK"; fi

echo "== (bt) R:FR : a narrow far-red beam between the cell centers =="
# 遠赤色の灯具だけが細いビームだと、マスの中心がビームを外して R:FR が 3 倍になる。PPFD は 1% も
# 変わらないので、以前は黙っていた。書いた値 = マスの中を平均した光子追跡の値
cat > "$WORK/bt.ppfd" <<EOT
OpenPPFD 1 0
wavelength = 400 750 10
chamber = 2 1.4 1.2
patchdiv = 4 4
material = w gray 0.3
spectrum = a sum 450 20 0.3 660 20 1
spectrum = fr gauss 730 30
wall = all w
array = 0.3 0.25 1.1 4 3 0.47 0.45 6 a
led = 1.0 0.7 0.7 2 fr beam 40
target = crop 0.2 6 6
end
EOT
sed 's/^end/montecarlo = 4000000 5\nend/' "$WORK/bt.ppfd" > "$WORK/btm.ppfd"
sed 's/^end/targetsub = 8\nend/' "$WORK/bt.ppfd" > "$WORK/bt8.ppfd"
# 同じ灯具を広い配光にすると、中心の値で足りる
sed 's/beam 40/beam 1/' "$WORK/bt.ppfd" > "$WORK/btw.ppfd"
run bt.ppfd 2> "$WORK/bt.err"
a0=$(sumrow crop 5); r0=$(sumrow crop 15)
est=$(sed -n 's/.*"crop" : R:FR is .* but about \([0-9.]*\) with.*/\1/p' "$WORK/ppfd.log")
if grep -q '"crop" : R:FR is' "$WORK/bt.err"; then echo "R:FR in the cells: warned -> OK"
else echo "R:FR in the cells: warned -> NG" >&2; status=1; fi
run btm.ppfd
rm=$(sumrow crop 15)
chk "R:FR in the cells: warned value vs MC" "${est:-999}" "$rm" 4e-2
chk "R:FR in the cells: average PPFD is fine" "$a0" "$(sumrow crop 5)" 1e-2
if awk -v a="$r0" -v b="$rm" 'BEGIN {exit !(a > 2 * b)}'; then echo "R:FR in the cells: cell centers are off -> OK"
else echo "R:FR in the cells: cell centers are off -> NG ($r0 $rm)" >&2; status=1; fi
run bt8.ppfd
chk "R:FR in the cells: targetsub = 8 vs MC" "$(sumrow crop 15)" "$rm" 2e-2
if grep -q 'light averaged inside each cell, because' "$WORK/ppfd.log"; then echo "R:FR in the cells: quiet with targetsub = 8 -> NG" >&2; status=1
else echo "R:FR in the cells: quiet with targetsub = 8 -> OK"; fi
run btw.ppfd
if grep -q 'light averaged inside each cell, because' "$WORK/ppfd.log"; then echo "R:FR in the cells: quiet for a wide beam -> NG" >&2; status=1
else echo "R:FR in the cells: quiet for a wide beam -> OK"; fi

echo
if [ "$status" -ne 0 ]; then
	echo "*** PPFD validation FAILED" >&2
else
	echo "PPFD validation passed"
fi
exit $status
