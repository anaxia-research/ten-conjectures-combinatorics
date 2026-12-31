# Ten Conjectures in Algebraic and Extremal Combinatorics

Programs, certificates, output logs and formal proofs for the article

> D. Bhattacharjee, *Proof of Ten Conjectures in Algebraic and Extremal Combinatorics*, alphaXiv (2026). DOI: [10.83249/hqgw-aa71](https://doi.org/10.83249/hqgw-aa71)

The same files are published with the article as `Supplementary_Files.zip`. Each folder holds one problem and is named by the sections of the article that treat it. A file cited as "Supplementary File S*k*" in those sections is the file whose name begins with S*k* in that folder. Inside the programs and logs, results may still carry the numbering of the first write-up of each problem. Each folder's README gives where every check sits in the article.

| Sections | Problem | Contents |
|---|---|---|
| 3–7 | Boolean algebra modulo the long element (Hallam–Machacek Conj. 3.5, 3.7, Q. 3.8) | S1 |
| 8–20 | Cut complexes and total cut complexes (Chauhan–Shukla–Vinayak Conj. 4.3–4.6; grids for k = 4) | S1–S6 |
| 21–26 | Well-ve-covered graphs of girth eight (Büyükçolak–Kuenzel) | exhaustive searches and logs |
| 27–33 | Bad pairs in cyclic binary sequences (radius ≤ 34; within 0.016 for ≤ 100) | S1–S4 |
| 34–39 | Ramsey numbers of even-linked double stars | formal proofs (Lean 4) |
| 40–45 | Unicyclic graphs with the fewest connected sets | formal proofs (Lean 4) |
| 46–51 | Labelling averages of matching matrices (Mira-Albanés Conj. 6.6) | S1 |
| 52–58 | Pattern recurrence index two (Cohen-Rider–Riehl–Wang Hu Conj. 6.1) | S1–S3 |
| 59–64 | Randomised Littlestone dimension of intervals (Daga–Ramu Conj. 31) | S1 |
| 65–71 | Free modules from primitive vectors | formal proofs (Lean 4) |
| 72–85 | Packing polynomials on sectors | formal proofs (Lean 4) |
| 86–93 | Parity bias for partitions separated by parity | formal proofs (Lean 4) |

## Proof of Forty Conjectures

The folder [Forty_Conjectures](Forty_Conjectures/README.md) belongs to the sequel article, *Proof of Forty Conjectures on Hankel Determinants, Representations, Complexes and Graphs*, alphaXiv (2026), DOI: [10.83249/z1fe-6a45](https://doi.org/10.83249/z1fe-6a45) ([alphaXiv page](https://www.alphaxiv.org/abs/2612.forty-conjectures-hankel-representations-complexes-graphs)). It holds the closure map, which lists every conjecture with its source and the main idea of the proof, and the programs, certificates and output logs, one folder for each section that uses a computation.

## Proof of Ten Conjectures II

The folder [Ten_Conjectures_II](Ten_Conjectures_II/README.md) belongs to the second part of the first article, *Proof of Ten Conjectures in Algebraic and Extremal Combinatorics II* (2026): pinwheel covering and its critical horizons for four, five and six agents, completely independent spanning trees of dual-cubes, zeros of Hankel determinants of the weighted binary sum of digits, and four Graffiti.pc conjectures on domination. It holds the closure map and the programs, certificates and output logs.

## Running the checks

- Python programs need Python 3.10 or later.
- C programs compile with any C99 compiler (`cc -O2 file.c -o file`). C++ programs need any C++17 compiler.
- Each Lean folder builds with `lake build` (Lean 4 with Mathlib, versions fixed in the folder). The axiom checks print only the standard axioms.
- Each output or log file is the output of the program with the same number.
