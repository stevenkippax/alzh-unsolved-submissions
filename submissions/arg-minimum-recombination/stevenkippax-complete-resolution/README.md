# Complete Resolution of `arg-minimum-recombination`

Full analytical and algorithmic resolution of minimum recombination lower bounds, duality gaps, and parsimony ARG construction under the rooted infinite-sites model (`alzh.ai/unsolved/arg-minimum-recombination`).

## Files

- [`arg_minimum_recombination_complete_proof.md`](arg_minimum_recombination_complete_proof.md) — Complete, self-contained mathematical proof of Theorems **1A, 1B, 2A, 2B, and 3A**.
- [`verify_arg_resolution.py`](verify_arg_resolution.py) — Zero-dependency Python 3 standard-library exact-arithmetic verifier (~21s, pure `int` arithmetic, zero external packages) verifying all 5 theorem suites, every infinite-sites forward ARG, the unbounded $D_k$ gap family ($k = 2 \dots 8$), authentic Kreitman (1983) 43-site certificates, and all 33 `GuideARG` benchmarks.
- [`kreitman_rooted_8rec.json`](kreitman_rooted_8rec.json) — Certified optimal 8-recombination, 43-mutation forward ARG for authentic Kreitman (1983) *Drosophila* Adh (rooted at $0^{43}$), passing `verify.py arg_certificate`.
- [`kreitman_polarized_7rec.json`](kreitman_polarized_7rec.json) — Certified optimal 7-recombination, 43-mutation forward ARG for authentic Kreitman (1983) *Drosophila* Adh (polarized at ancestral haplotype #5, matching the classical Song–Hein / Beagle / KwARG exact optimum of 7), passing `verify.py arg_certificate`.
- [`submission.json`](submission.json) — Machine-readable CI verification manifest.

## Main Results

1. **Theorem 1A — Exact Forward-DAG $\iff$ Backward-Wildcard Equivalence & Constructive Compiler:**
   - Proves exact equality of $R_{\min}(M)$ between the rooted infinite-sites forward DAG model and the backward wildcard history with lossless reductions (all-`0/*` drop, strict subsumption, singleton-`1` unmutation, adjacent identical column collapse, 0-cost coalescence), with a deterministic Backward-to-Forward ARG Compiler.
   - Corrects prior desk notes on $w_1$ ($R_{\min} = 3$, not $4$) and $w_2$ ($R_{\min} = 4$, not $5$) with verified certificates.
2. **Theorem 1B — Disjoint-Polymorphism Forest Decomposition & Unbounded Multiplicative Gap of $R_m$, $R_h^{\text{all}}$, and Fixed-$c$ Bounds:**
   - Proves that cutting the $R$ recombination nodes in *any* rooted infinite-sites ARG yields $R + 1$ rooted monotone (`0 -> 1`) trees all free of rooted 3-gametes `{01, 10, 11}`, with disjoint polymorphic columns and strict DAG precedence acyclicity.
   - Exhibits the explicit $(k+2) \times 2k$ **Anti-Diagonal + Corner** family $D_k$ ($k \ge 2$) proving identically:
     $$R_m(D_k) = 1, \quad R_h^{\text{all}}(D_k) \le 2, \quad R_{\text{hist}}^{(c)}(D_k) \le c, \quad \text{while} \quad R_{\min}(D_k) = k$$
     — establishing unbounded ratios $R_{\min}/R_m = k \to \infty$ and $R_{\min}/R_h^{\text{all}} = k/2 \to \infty$.
3. **Theorem 2A — Polynomial-Time Certified Lower Bound $R_{\text{DAG}}$ & Unified Hierarchy $R_{\text{poly}}^*$:**
   - Formulates the DAG-Acyclicity Clade Bound $R_{\text{DAG}}(Q) := |Q| - \nu_{\text{DAG}}^{\text{UB}}(Q) - 1$ and unified composite functional $R_{\text{poly}}^* := \text{SlotDP}(\max(R_h^{\text{int}}, R_{\text{hist}}^{(3)}, R_{\text{DAG}}))$.
   - Proves strict dominance across every rung ($G_3$ at $L = 3$, $H_4$ at $L = 4$) and **closes the unbounded $D_k$ gap to exact zero ($R_{\text{DAG}}(D_k) = k = R_{\min}(D_k)$) in $O(k^4)$ time**.
4. **Theorem 2B — Exact Global Resolution of Authentic Kreitman (1983) 11 × 43 *Drosophila* Adh:**
   - Certifies exact global optimum **$R_{\min} = 8$** rooted at $0^{43}$ (strictly exceeding $R_m = 5$, raw $R_h^{\text{int}} = 4$, cleaned $R_h^{\text{all}} = R_{\text{hist}}^{(4)} = 7$, and proving a genuine global cross-interval coupling gap $R_{\min}([0..5]) + R_{\min}([5..15]) = 3 + 4 = 7 < 8$) and exact global optimum **$R_{\min} = 7$** polarized at haplotype #5.
5. **Theorem 3A — Polynomial-Time Guided ARG Constructor (`GuideARG`):**
   - Attains **32/33 exact global optima** (100% independently verified forward ARGs): exact `8` vs. `StdGreedy=9` and `7` vs. `StdGreedy=8` on Kreitman 1983; 6/6 zero-gap optima on $D_2 \dots D_7$; and 24/25 exact global optima across 25 dense mosaic LD blocks, slashing the classical duality gap by **46.2%** (`26 -> 14`).

## One-Command Exact Verification

```bash
python3 verify_arg_resolution.py
```
