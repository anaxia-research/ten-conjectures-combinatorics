Supplementary Files for "Proof of Forty Conjectures on Hankel Determinants, Representations, Complexes and Graphs"

One folder for each section of the paper that uses a computation; the folder name starts with the section number.
The programs are written in Python 3 (standard library, with numpy, sympy or networkx where imported) and one in C
(compile with: cc -O2 -o subquorum p25_subquorum_ng.c). Run each program from inside its own folder.

S02  Two-adic and three-adic laws for binary Mahler products: exact Hankel determinants and their valuations,
     the rank of the polynomials r_1,...,r_8q over F_2, and the structure checks for the slope-two law.
S03  Self-similar continued fractions of Mahler products: the certificates (folder cert, JSON) for the cases of
     Section 3 and Appendix A, the program that builds them, and an independent checker of conditions (K1)-(K4):
         python3 cert_check.py cert/*.json
S04  Laws of period eight, nine and twenty-seven: the continued fractions over F_2 and F_3, the identities of the
     period-eight proof, and the two orbits (174,972 and 174,971 states) with their outputs g1auto.out, k1auto.out.
S05  Laws of period six and twelve: the forms of the Schur complement and their reductions modulo 2 (schur_forms.py,
     continued_fractions.py), the automaton for the three cases (python3 automaton.py c2|e|o; orbits of 5,128 states each,
     output orbits.out), the comparison of the orbit values with a direct computation (crosscheck.py), the laws checked
     against exact determinants (laws_direct.py), and polynomials outside the classes (outside_class.py).
S06  The prime in the Wronskian constants.
S07  Every gap between the two regularities: Apery sets and regularities of the glued semigroups.
S08  Principal series of general linear groups over finite chain rings: constituents for small rings.
S10  Homology of the nilpotent Lie algebra of a cycle: homology by weight.
S11  The locus of algebras with a multiplicative basis: ranks of the parametrization.
S12  Every algebra lives in a magma algebra: the embedding checked on random algebras.
S13  Dimensions of level-two membrane signature varieties.
S15  Freeness of the unicuspidal curves C_{a,b}: syzygies in small cases.
S16  Cohen-Macaulay chains of cycle edge ideals: Reisner's criterion over GF(2) for 6 <= n <= 9 and all r < n.
S17  Two questions of Ehrhart theory: h*-polynomials of preorder polytopes.
S18  The deleted square of a cone over a graph: cell complexes, Euler characteristics and Betti numbers.
S19  Sub-quorum colourings of a graph and its complement: exhaustive search for small orders.
S20  Domination in token graphs of stars.
S21  Graphs without k+1 edge-disjoint spanning trees: sizes of maximal graphs.
S23  Maximum-degree partitions near a staircase.
S24  Propelinear subgroup codes beyond subspace codes.
S25  Rectangular Mondrian partitions of bounded defect: the seven-rectangle layouts and their areas.
S26  Half twists that satisfy dihedral relations (type A): Garside normal forms and the relations.
S27  Dihedral relations in type D: signed permutations and the local identities.

These computations confirm the statements; the proofs in the paper do not depend on them, except for the finite
certificates of S03 and the orbits of S04 and S05, which are part of the proofs of Sections 3, 4 and 5.
