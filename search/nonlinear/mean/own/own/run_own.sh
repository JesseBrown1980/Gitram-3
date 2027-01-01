#!/bin/sh
# usage (in the folder of response.c): own/run_own.sh B D TABLES OUT_1 OUT_2     the witness of every class goes from the first program to the second and is then deleted
B=$1; D=$2; T=$3; A=$4; O=$5; mkdir -p "$A" "$O"
one() { n=$1; w="$O/$n.witness"; ./response "$B" "$D" "$n" "$w" > "$A/$n.txt" && ./own/own_sums "$B" "$n" "$w" "$T" > "$O/$n.tmp" && mv "$O/$n.tmp" "$O/$n.txt"; rm -f "$w"; }
if [ "$6" ]; then one "$6"; exit; fi
printf '%s\n' c3 c2 c1 c0 k2 k1 k0 f2 f1 f0 s2 s1 s0 i3 i2 i1 i0 | xargs -P 2 -I{} "$0" "$B" "$D" "$T" "$A" "$O" {}
