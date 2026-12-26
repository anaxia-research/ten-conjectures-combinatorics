File S1. Computer checks for the paper
"Proof of Ten Conjectures in Algebraic and Extremal Combinatorics" (Deep Bhattacharjee),
Sections 21-26 (well-ve-covered graphs of girth eight).

wvc_graph6.c     reads graphs in graph6 format, keeps those of girth >= G0, and
                 enumerates all independent minimal ve-dominating sets; prints
                 the well-ve-covered graphs and a count line per input.
wvc_edgelist.c   same test for graphs given as edge lists (used for step 3).
subdivisions.py  all subdivisions of K4, K_{2,3}, theta graphs (3 and 4 paths),
                 dumbbell and figure-eight with girth exactly 8, at most 30 vertices.
examples.py      pure-Python brute force for cycles C_3..C_15 and the graph H.
run_all.sh       runs everything (needs geng from nauty).

Logs
exhaustive_girth8_log.txt  n = 8..20: 7370 connected graphs with min degree >= 2 and
                           girth >= 8; the only well-ve-covered one is C_9 (n = 9).
                           For n = 17..20 the run was split into four parts (res/mod 4).
girth7_n_le_15_log.txt     girth >= 7, n <= 15: well-ve-covered graphs are C_7, C_9 and H.
subdivisions_summary.txt   51,144 subdivided graphs of girth 8: none well-ve-covered.
subdivisions_raw.txt.gz    the 51,144 graphs with their minimal-set sizes.
examples_log.txt           C_n well-ve-covered exactly for n <= 7 and n = 9 (n <= 15);
                           H has all minimal ve-dominating sets of size 4.
