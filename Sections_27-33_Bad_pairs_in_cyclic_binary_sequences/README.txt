Supplementary Files for
"Proof of Ten Conjectures in Algebraic and Extremal Combinatorics"
by Deep Bhattacharjee, Sections 27-33 (bad pairs in cyclic binary sequences)

S1_exact_check/   (Section 32, Theorem 27.2)
  verify.c            For one radius k: computes z_k, runs Bellman-Ford on the de Bruijn graph of
                      k-bit words with integer edge weights den*cost - num (potentials kept equal on
                      complementary words, so only words starting with 0 are stored, 12 bits each;
                      stops on overflow), re-checks the potential on every edge of the full graph,
                      and counts the bad pairs of (0^t 1^t)^m directly.
                      Build: gcc -O2 -o verify verify.c ; run: ./verify k
                      Memory 3*2^(k-2) bytes (12 GiB for k = 34).
  verify_k1-34.log    Output for k = 1..34: every line ends with "RESULT: a_k = z_k" and
                      "certificate_violations=0".

S2_identity/      (Sections 29 and 30)
  check_identity.py   Exact checks of the run identity, the cluster splitting and the polynomial
                      form of the block functional on random words and blocks (k = 3..12).
  check_identity.log  Output.

S3_blocks/        (Section 31)
  check_blocks.py     Closed forms for blocks of 2, 3 and 4 runs (k <= 30), the discriminant used
                      for 3-run blocks (k = 3..31), exhaustive search over blocks of at most 6 runs
                      (k <= 12).
  check_blocks.log    Output.

S4_sum_of_squares/ (Section 33, Theorem 27.3)
  certificates/cert_KNNN.txt   One certificate for each radius 35 <= k <= 100: a rational vector v
                      and rational triangle weights (format described in check_cert.py).
  check_cert.py       Exact rational check of the certificates; prints the lower bound
                      Lambda_k and delta_k = z_k - Lambda_k for each file.
                      Run: python3 check_cert.py certificates/cert_K*.txt
  check_cert.log      Output for all certificates.
  find_certificates.py  How the certificates were found (semidefinite programming with numpy and
                      cvxpy); not needed for the proof.

All Python programs use only the standard library except find_certificates.py.
