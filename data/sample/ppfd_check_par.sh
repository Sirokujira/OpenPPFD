#!/bin/sh
# ppfd_check.sh の節を <n> 組に分けて同時に流す (判定はすべて同じ。1 つも省かない)。
#
#   sh data/sample/ppfd_check_par.sh <oppfd> <作業ディレクトリ> <n>
#
# 1 スレッドのビルド (macOS の CI など) で時間を縮めるためのもの。節は互いに独立
# していて、節 (a) が決める定数だけを共有するので、(a) は全部の組に入れる。
# 分けた節の数の合計がもとの数と違えば失敗にする。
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

total=$(grep -c '^echo "== (' "$src/ppfd_check.sh")
c=0
while [ "$c" -lt "$n" ]; do
	# 前書きと後書き (最後の "echo" から先) は全部の組に入れる
	awk -v c="$c" -v n="$n" -v src="$src" -v total="$total" '
		/^SRC=/ {print "SRC=\"" src "\""; next}
		/^echo "== \(/ {k++}
		/^if \[ "\$status" -ne 0 \]/ {k = total + 1; tail = 1}
		(k <= 1) || tail || (k % n == c) {print}
	' "$src/ppfd_check.sh" > "$work/part$c.sh"
	c=$((c + 1))
done

pids=""
c=0
while [ "$c" -lt "$n" ]; do
	mkdir -p "$work/w$c"
	sh "$work/part$c.sh" "$bin" "$work/w$c" > "$work/part$c.log" 2>&1 &
	pids="$pids $!"
	c=$((c + 1))
done

status=0
for p in $pids; do
	wait "$p" || status=1
done

c=0
ran=0
while [ "$c" -lt "$n" ]; do
	cat "$work/part$c.log"
	k=$(grep -c '^== (' "$work/part$c.log")
	ran=$((ran + k))
	c=$((c + 1))
done
want=$((total + n - 1))
echo
if [ "$ran" -ne "$want" ]; then
	echo "*** $ran sections ran, expected $want" >&2
	status=1
fi
if [ "$status" -ne 0 ]; then
	echo "*** PPFD validation FAILED (see -> NG above)" >&2
	exit 1
fi
echo "PPFD validation passed ($total sections in $n parallel parts)"
