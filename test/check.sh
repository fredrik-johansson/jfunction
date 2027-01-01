#!/bin/sh
# Tests for jseries and jcoeff: Kloosterman sums, small n against the power
# series over Z, and larger n against the stored values in data/.
set -e
cd "$(dirname "$0")/.."
fail=0
./jseries -test || fail=1
for n in 1 2 3 5 7 11 24 79 100 101 1001 4096 30011; do
    ./jseries $n -c -q | tail -1 | grep -q ok || { echo "FAIL jseries n=$n (power series)"; fail=1; }
    ./jcoeff $n -c -q -t 2 | tail -1 | grep -q ok || { echo "FAIL jcoeff n=$n (power series)"; fail=1; }
done
for n in 1000 1009 10000 10007 100000 100003 1000000 1000003; do
    ref=$(tr -d ' \n' < data/j_$n.txt)
    a=$(./jseries $n -q)
    b=$(./jseries $n -q -s 30)
    c=$(./jcoeff $n -q -t 2)
    [ "$a" = "$ref" ] || { echo "FAIL jseries n=$n"; fail=1; }
    [ "$b" = "$ref" ] || { echo "FAIL jseries -s 30 n=$n"; fail=1; }
    [ "$c" = "$ref" ] || { echo "FAIL jcoeff n=$n"; fail=1; }
done
if [ $fail = 0 ]; then echo "check: PASS"; else echo "check: FAIL"; exit 1; fi
