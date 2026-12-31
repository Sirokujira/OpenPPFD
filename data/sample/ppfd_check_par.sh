#!/bin/sh
# ppfd_check.sh の節を同時に <n> 個ずつ流す (判定はすべて同じ。1 つも省かない)。
#
#   sh data/sample/ppfd_check_par.sh <oppfd> <作業ディレクトリ> <n>
#
# 節は互いに独立していて、節 (a) が決める定数だけを共有するので、(a) は全部の節の
# 前に流す。空いた所へ次の節を渡す (前もって n 組に分けると、組の時間が 2 倍近く
# 偏る)。1 つの計算は 1 スレッドにする (n 個が全部のコアを取り合うとかえって遅い。
# スレッド数を比べる判定は -n で指定しているので変わらない)。
# 流れた節の数がもとの数と違えば失敗にする。
set -u

if [ $# -ne 3 ]; then
	echo "Usage : $0 <oppfd> <workdir> <n>" >&2
	exit 1
fi
bin=$1
work=$2
n=$3
src="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$work"
work="$(cd "$work" && pwd)"
OMP_NUM_THREADS=1
export OMP_NUM_THREADS

total=$(grep -c '^echo "== (' "$src/ppfd_check.sh")
list=""
c=2
while [ "$c" -le "$total" ]; do
	# 前書きと後書き (最後の "echo" から先) と節 (a) は全部に入れる
	awk -v c="$c" -v src="$src" -v total="$total" '
		/^SRC=/ {print "SRC=\"" src "\""; next}
		/^echo "== \(/ {k++}
		/^if \[ "\$status" -ne 0 \]/ {k = total + 1; tail = 1}
		(k <= 1) || tail || (k == c) {print}
	' "$src/ppfd_check.sh" > "$work/part$c.sh"
	rm -f "$work/part$c.log" "$work/part$c.ok"
	list="$list $c"
	c=$((c + 1))
done

# shellcheck disable=SC2016
printf '%s\n' $list | xargs -P "$n" -n 1 sh -c '
	mkdir -p "$2/w$3"
	sh "$2/part$3.sh" "$1" "$2/w$3" > "$2/part$3.log" 2>&1 && : > "$2/part$3.ok"
	exit 0
' sh "$bin" "$work"

status=0
ran=1
for c in $list; do
	[ -f "$work/part$c.ok" ] || status=1
	# 節 (a) の表示は 1 度だけ (落ちた分は出す)
	awk -v first="$c" '
		/^== \(/ {k++}
		(k != 1) || (first == 2) || /-> NG/ {print}
	' "$work/part$c.log"
	k=$(grep -c '^== (' "$work/part$c.log")
	[ "$k" -eq 2 ] && ran=$((ran + 1))
done
echo
if [ "$ran" -ne "$total" ]; then
	echo "*** $ran sections ran, expected $total" >&2
	status=1
fi
if [ "$status" -ne 0 ]; then
	echo "*** PPFD validation FAILED (see -> NG above)" >&2
	exit 1
fi
echo "PPFD validation passed ($total sections, $n at a time)"
