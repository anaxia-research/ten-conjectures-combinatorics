Supplementary File S1 for "Proof of Ten Conjectures in Algebraic and Extremal Combinatorics"
(Deep Bhattacharjee), Sections 46-51 (labelling averages).

Requirements: Python 3 with numpy, sympy and networkx; nauty's geng on the PATH
for the exhaustive runs. run_all.sh regenerates every log.

Programs (folder S1_code) and logs:
  abar.py           exact rational computation of the labelling average,
                    using the cycle-weight formula (tanh coefficients)
  crosscheck.py     compares abar.py with the direct average over all n!
                    labellings, for all connected graphs on 3-6 vertices
                    -> crosscheck.log (differences at rounding level)
  run8.py           real-rootedness for all 11,117 connected graphs on
                    8 vertices -> run8_n8.log ("nonreal 0")
  named_graphs.py   exact real-root isolation for C4, K4,4, Q3, K3,3, Petersen,
                    K6, 3x3 grid, Q4, K5,5 -> named_graphs.log
  ident.py          exact check of the compression identity (Lemma 48.1) with
                    random weights -> ident.log (ratio is a constant)
  mstab.py          Rayleigh inequalities for the multivariate average,
                    connected graphs on 4-6 vertices -> rayleigh.log
  checks2.py        finite label models and the tree of Theorem 46.6
                    (C4, K4, C5, N=3), interlacing under vertex deletion and
                    largest-zero data -> interlacing_and_tree.log
  table.py          the data of Table 1 (enumerates all labellings)
                    -> table.log
  mr8.py            largest zero against 2*sqrt(maxdegree-1), connected graphs
                    on 4-7 vertices -> largest_root.log
