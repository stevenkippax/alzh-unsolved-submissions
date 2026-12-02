# Disproof of Persistent Homology Completeness for Deep Protein Backbone Knots

**Problem:** [alzh.ai/unsolved/lts-protein-knotting-homology](https://alzh.ai/unsolved/lts-protein-knotting-homology) (`arXiv:2606.17366`, unformalized on `lefttosolve.com`)  
**Verdict:** **DISPROVED IN FULL** (exact rational coordinates + zero-dependency Python 3 stdlib verification)  
**Resolved & Audited:** 2026-12-02 (`@stevenkippax`, Antigravity)

## Summary of Audited Counterexamples

1. **Theorem 1 — Chiral / Isometric Disproof on $\mathbb{Z}^{80 \times 3}$ (All $H_k$, Both VR & Alpha, All Subchain Matrices):**
   - Explicit 80-vertex cubic-lattice open backbone $\gamma_1 \in \mathbb{Z}^{80 \times 3}$ (deep $5_2^R$, the knot type of UCH-L1) and its reflection $\gamma_2 = (x, y, -z)$ ($5_2^L$).
   - Exact unit bond lengths ($\|p_{i+1} - p_i\|_2^2 = 1$), exact steric clearance ($\delta_{\mathrm{vv}} = \delta_{\mathrm{seg}} = 1$).
   - Exact equality of all $\binom{80}{2} = 3,160$ pairwise squared distances $\implies$ identically equal Vietoris–Rips and Alpha persistence barcodes in **all** homological degrees $H_k$ ($k \ge 0$) and all contiguous subchain persistence matrices.
   - Across 200 Fibonacci-sphere $S^2$ closure directions, $199/200$ ($99.5\%$) separate strictly via the exact Kauffman-bracket Jones polynomial ($V_{5_2^R}(t) \neq V_{5_2^L}(t)$, $|\Delta(-1)| = 7$).

2. **Theorem 2 — Stronger Achiral / Non-Isometric Disproof in $\mathbb{Q}^{17 \times 3}$ ($3_1^L$ vs. $0_1$):**
   - Two explicit 17-vertex rational unit-bond-length chains $\gamma_{\mathrm{tref}}, \gamma_{\mathrm{unknot}} \in \mathbb{Q}^{17 \times 3}$ with strictly positive steric clearance ($\delta_{\mathrm{vv}} = 0.5004$, $\delta_{\mathrm{seg}} \ge 0.1595$).
   - Exact Vietoris–Rips $H_0, H_1, H_2$ barcode equality over $\mathbb{Q}$ ($\mathbb{F}_2$ coefficients, exact `fractions.Fraction` filtration values across all $\binom{17}{4} = 2,380$ tetrahedra), with $H_1 = H_2 = \emptyset$ in both chains.
   - Across 200 Fibonacci-sphere $S^2$ closure directions, $200/200$ ($100.0\%$) of $\gamma_{\mathrm{tref}}$ close to the trefoil $3_1^L$ ($|\Delta(-1)| = 3$, $V(t) = t^{-1} + t^{-3} - t^{-4}$) while $200/200$ ($100.0\%$) of $\gamma_{\mathrm{unknot}}$ close to the unknot $0_1$ ($|\Delta(-1)| = 1$, $V(t) = 1$).

## Reproduce in 1 Second (Zero External Dependencies)

```bash
python3 verify_protein_knotting_ph.py
```

Expected final line: `ALL CHECKS PASSED (THEOREM 1 + THEOREM 2)!`

## Files
- `protein_knotting_ph_proof.md` — Full mathematical write-up, 2-adic parity lemma, Householder construction, and exact $\mathbb{Q}^{17 \times 3}$ coordinate tables.
- `verify_protein_knotting_ph.py` — Standalone Python 3 standard-library verifier.
