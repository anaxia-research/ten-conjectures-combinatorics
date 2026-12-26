#!/bin/sh
# File S1: computer checks for "Proof of Ten Conjectures in Algebraic and Extremal Combinatorics", Sections 21-26.
# Needs gcc, python3 and the program geng from nauty (https://pallini.di.uniroma1.it/).
set -e
gcc -O2 -o wvc_graph6 wvc_graph6.c
gcc -O2 -o wvc_edgelist wvc_edgelist.c
GENG=${GENG:-geng}
# 1. All connected graphs, n <= 20, min degree >= 2, no C3, C4, C5; keep girth >= 8; test.
for n in $(seq 8 20); do echo "== n=$n"; $GENG -cq -d2 -tfp $n | ./wvc_graph6 8; done > exhaustive_girth8_log.txt 2>&1
# 2. Same with girth >= 7 for n <= 15 (Remark 6.2).
for n in $(seq 7 15); do echo "== n=$n"; $GENG -cq -d2 -tfp $n | ./wvc_graph6 7; done > girth7_n_le_15_log.txt 2>&1
# 3. Subdivisions of small cores with girth exactly 8, at most 30 vertices.
python3 subdivisions.py 30 | ./wvc_edgelist > subdivisions_raw.txt
awk -F'|' '{print $2}' subdivisions_raw.txt | sort | uniq -c > subdivisions_summary.txt
# 4. Cycles and the graph H of Remark 6.2 by pure-Python brute force.
python3 examples.py > examples_log.txt
