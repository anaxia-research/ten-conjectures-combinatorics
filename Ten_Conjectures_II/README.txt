Supplementary Files for "Proof of Ten Conjectures in Algebraic and Extremal Combinatorics II"
Deep Bhattacharjee

One folder for each section of the article that uses a computation. Every program prints its own
results; the .txt and .out files are the logs of the runs reported in the article.

S02-04_Pinwheel_covering   (Part I, Sections 2-4 and Appendix A)
  horizon.c                 exact lifetimes of pinwheel instances through the rest-vector graph,
                            with a recheck of the certificate inequalities on every arc.
                            Build: gcc -O2 -o horizon horizon.c
                            ./horizon cert 3 4 5 6 7      certificate table (Appendix A)
                            ./horizon scan 4 2 8 0        first line of Table 4.1
                            ./horizon scan 5 2 16 0       second line of Table 4.1
                            ./horizon scan 6 3 35 0.95    third line of Table 4.1
  cert_3_4_5_6_7.txt        certificate for (3,4,5,6,7): lifetime 34, 222 states, 0 violations
  cert_3_4_5_6_7_35.txt     certificate for (3,4,5,6,7,35): lifetime 102, 3210 states, 0 violations
  scan4.txt scan5.txt scan6.txt   the three searches of Table 4.1
  witnesses.txt             lifetimes of (3,4,4,5), (2,3,5,9), (3,4,5,6,7), (3,4,5,6,7,34/35/36)

S05_Spanning_trees_of_dual-cubes   (Part II, Section 5)
  find.py                   finds k completely independent spanning trees of the cube Q_n (needs ortools)
  Q4_2.json Q5_2.json       two such trees in Q_4 and in Q_5
  lift.py                   builds the trees of the dual-cube F_{n+1} by the construction of Theorem 5.6
                            and checks spanning, edge-disjointness and disjoint inner sets
                            Run: python3 lift.py 4 2 ; python3 lift.py 5 2

S06_Hankel_zeros   (Part III, Section 6; needs sympy)
  base.py                   the base determinants for n = 3, 4 (Lemma 6.5)
  rec.py cyc.py             the recursion of Proposition 6.4 and exact arithmetic in Q(zeta)
  ver.py [N]                compares the recursion with the determinants for n <= N (default 13)
  zero.py d N               H(n, 2 zeta) for n <= N, compared with the set A_d
  comb.py N                 compares the run criterion C_d with the definition of A_d
  *.out                     logs

S07-09_Graffiti_domination   (Part IV, Sections 7-9; needs networkx and nauty's geng)
  graffiti_checks.py        exhaustive checks of Conjectures 318, 397c, 392d, 436c and Lemma 8.4
  graffiti_checks.out       log
