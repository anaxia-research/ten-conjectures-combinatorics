#!/bin/sh
# Requires python3 with numpy, sympy, networkx, and nauty's geng on PATH.
python3 named_graphs.py > named_graphs.log
python3 ident.py > ident.log
for n in 3 4 5 6; do geng -cq $n | python3 crosscheck.py; done > crosscheck.log
for n in 4 5 6 7; do geng -cq $n | python3 mr8.py; done > largest_root.log
for n in 4 5 6; do geng -cq $n | python3 mstab.py; done > rayleigh.log
python3 checks2.py > interlacing_and_tree.log
python3 table.py > table.log
geng -cq 8 | python3 run8.py > run8_n8.log   # about 15 minutes
