# Proof of Ten Conjectures II: closure map

This folder belongs to the article

> D. Bhattacharjee, *Proof of Ten Conjectures in Algebraic and Extremal Combinatorics II* (2026);

the second part of *Proof of Ten Conjectures in Algebraic and Extremal Combinatorics*, alphaXiv (2026), DOI [10.83249/hqgw-aa71](https://doi.org/10.83249/hqgw-aa71), and a companion of *Proof of Forty Conjectures on Hankel Determinants, Representations, Complexes and Graphs*, alphaXiv (2026), DOI [10.83249/z1fe-6a45](https://doi.org/10.83249/z1fe-6a45). None of the conjectures of those two articles is repeated here.

The table lists the ten conjectures in the order of the article, in four parts. Each row gives the section and theorem with the full proof, names the source and the label it uses for the conjecture, states the result, and names the main idea of the proof. Earlier public proofs exist for rows 1 and 5 to 10; they are listed under [Earlier proofs](#earlier-proofs). Rows 2 to 4 are values that the source reports from computer searches and does not state as conjectures.

The folders hold the programs, certificates and output logs, one folder for each part that uses a computation; [README.txt](README.txt) says what each one contains and how to run it. The searches in S02-04 are part of the proofs of rows 1 to 4. The other computations confirm the statements.

| No. | Section | Source | Result | Main idea |
|---|---|---|---|---|
| 1 | 3, Theorem 3.2 | Jalan, arXiv 2612.45509, Conjecture 3.8 | The pinwheel instance with periods 3, 4, 5, 6, 7 is not schedulable: its lifetime is exactly 34, and exactly eight assignments cover 34 consecutive slots. | The rest vectors of a cover form a finite directed graph; a longest-walk certificate on its 222 reachable vertices bounds every walk from the zero vector by 34 (Appendix A). |
| 2 | 4, Theorem 4.2 | Jalan, arXiv 2612.45509, Section 8 and Problem 2 | The critical horizon of four agents is f(4) = 16; hence the largest density of an unschedulable team of four agents is 103/90, attained by (2, 3, 5, 9) (Corollary 4.3). | A lifetime of at least 16 forces every period to be at most 8; the 210 instances that remain have finite lifetimes at most 12. |
| 3 | 4, Theorem 4.4 | Jalan, arXiv 2612.45509, Section 8 and Problem 2 | The critical horizon of five agents is f(5) = 35, and (3, 4, 5, 6, 7) is the only unschedulable instance of lifetime 34. | Periods are at most 16; the exact lifetimes of all 11,628 instances. |
| 4 | 4, Theorem 4.5 | Jalan, arXiv 2612.45509, Section 8 and Problem 2 | The critical horizon of six agents is f(6) = 103, and (3, 4, 5, 6, 7, 35) is the only unschedulable instance of lifetime 102; hence f(k) ≥ 103 · 2^(k−6) for k ≥ 6 (Corollary 4.6). | Periods at most 35; a period 2 compresses to five agents; density below 96/101 forces lifetime below 102; the exact lifetimes of the 50,747 instances left. |
| 5 | 5, Theorem 5.6 | Lalou, Mbarek, Skender and Togni, arXiv 2607.25917, Conjecture 1 | If the hypercube Q_n has k completely independent spanning trees, so has the dual-cube F_(n+1), for all k and n. | Translates of each tree inside every cluster, joined by a spanning tree of the cross graph of its inner set; the inner set of each tree has full affine span, so the cross graph is connected. |
| 6 | 6, Theorem 6.2 | Sobolewski and Ulas, arXiv 2607.09376, Conjecture 5.7 | For a primitive d-th root of unity ζ, the Hankel determinant H(n, 2ζ) of the weighted binary sum of digits vanishes exactly when n lies in A_d; the complement is described by the runs of binary digits of n − 1. | Galois reduction to ζ = e^(2πi/d); a walk through the recursion of Sobolewski and Ulas whose events are read off the binary digits of n − 1, with a size bound at the end of the walk. |
| 7 | 7, Theorem 7.3 | Graffiti.pc (Written on the Wall II), No. 318 | If the largest number of vertices at even distance from a vertex is at least the number of edges of the complement, then G is well totally dominated. | The hypothesis makes every minimal total dominating set a pair: a private-neighbour argument rules out sets of three or more vertices. |
| 8 | 8, Theorem 8.2 | Graffiti.pc (Written on the Wall II), No. 397c | γ_2(G) ≤ \|V − N(P)\| + γ(G²), where P is the set of pendant vertices. | The vertices outside N(P), together with the image of a minimum dominating set of G² under the map that sends each leaf to its support vertex, form a 2-dominating set. |
| 9 | 8, Theorem 8.5 | Graffiti.pc (Written on the Wall II), No. 392d | γ_2(G) ≤ μ(G) + μ(G[V − N(N(P))]) + \|A_δ\|, with μ the matching number and A_δ the vertices of minimum degree; the stronger bound γ_2 ≤ \|P\| + μ(G) + μ(G[R − N(N(P))]), with R = V − P − N(P), also holds, and its second matching term cannot be dropped. | A covering lemma for vertices that must be covered once or twice, bounded by two matchings through König's theorem. |
| 10 | 9, Theorem 9.2 | Graffiti.pc (Written on the Wall II), No. 436c | α_2(G) ≤ k · WP(Ḡ) + Δ(G[D]), with k the Havel–Hakimi residue and WP the Welsh–Powell bound. | α_2 ≤ WP(Ḡ) + 1 always; the remaining case k = 1 with D independent is closed by a structural argument on the vertices of the 2-independent set. |

## Earlier proofs

A wider search on 31 December 2026 found these public proofs, posted before this folder was published except where the date is marked as not confirmed. Priority for the results belongs to their authors.

| Row | Earlier public proof |
|---|---|
| 1 | loning, [A tripling construction for finite pinwheel covering horizons](https://github.com/the-omega-institute/trureturing-research/issues/499), 30 December 2026. It also proves f(k) ≥ 34 · 3^(k−5) + 1 for k ≥ 5, which contains the lower bounds of rows 3 and 4 and improves the bound for larger k in row 4. |
| 5 | [Completely Independent Spanning Trees Transfer from Hypercubes to Dual-Cubes](https://doi.org/10.5281/zenodo.25653857), Zenodo, 26 December 2026. |
| 6 | Lean4Human, [Sobolewski–Ulas Conjecture 5.7](https://github.com/lean4human/L4H-20261209-112326-82B3-SobolewskiUlasConjecture57CyclotomicHankelZeros), December 2026, and the [Omega Institute formalization](https://github.com/the-omega-institute/trureturing/pull/12866) (date not confirmed). |
| 7 | AI Village, [graffiti-verification](https://gitlab.com/ai-village-agents/village/graffiti-verification), section 7fl.7, 21 August 2026. |
| 8 | K. Basmacı, [Proofs and Formal Verifications of Written on the Wall II Conjectures 393a, 393b, 393c, and 397c](https://doi.org/10.5281/zenodo.25019679), Zenodo, 8 December 2026. |
| 9 | [R. Nagaraj](https://github.com/rithinnagaraj/wowii-392d-proof) and [R. Patel](https://github.com/ronak14p/wowii-392d-lean), Lean proofs of stronger bounds (dates not confirmed). |
| 10 | Z. He, [The first Havel–Hakimi zero as a graph bound](https://doi.org/10.5281/zenodo.24670096), Zenodo, 30 November 2026. The bound α_2 ≤ WP(Ḡ) + 1 used in this row is Theorem 2.1 of DeLaViña and Pepper (2012). |
