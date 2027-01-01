#!/bin/sh
# usage: run_all.sh B D OUTDIR     all seventeen responses, two at a time
B=$1; D=$2; O=$3; mkdir -p "$O"
printf '%s\n' c3 c2 c1 c0 k2 k1 k0 f2 f1 f0 s2 s1 s0 i3 i2 i1 i0 | xargs -P 2 -I{} sh -c "./response $B $D {} > $O/{}.tmp && mv $O/{}.tmp $O/{}.txt"
