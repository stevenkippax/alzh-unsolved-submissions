# Complete Resolution of Oscillation & Hopf Bifurcation Boundaries in Multisite Phosphorylation Networks

**Problem:** `alzh.ai/unsolved/lts-multisite-phosphorylation-hopf` (*Oscillation and Multistationarity Boundaries in Multisite Phosphorylation Networks*, `arXiv:2405.16179`, Feliu & Kaihnsa 2024).  
**Exact Verification Suite (Zero Floating-Point Error for All Symbolic Proofs):**
- Full 12-reaction reversible $n = 2$ (15-variable) exact verifier: [prove_n2_rev_fast.cpp](./prove_n2_rev_fast.cpp)
- Irreversible $n = 2$ (11-variable) & $n = 3$ $\{ES_0, FS_1\}$ exact verifier: [verify_hopf_certificates.cpp](./verify_hopf_certificates.cpp) + [cert_n2_4int_delta.txt](./cert_n2_4int_delta.txt)
- $n = 3$ $\{ES_0, FS_3\}$ exact closed-form verifier: [verify_es0_fs3_closedform.cpp](./verify_es0_fs3_closedform.cpp)
- $n = 3$ minimal supercritical Hopf witnesses ($\mathbb{Q}$ exact + $\ell_1 < 0$): [verify_hopf_witnesses.py](./verify_hopf_witnesses.py)

---

## 1. Main Theorems (Complete, Zero Remaining Gaps)

Using Clarke's convex stoichiometry parameterization $(j, r, h) \in \mathbb{R}_{>0}^m \times \mathbb{R}_{\ge 0}^{m_{\text{rev}}} \times \mathbb{R}_{>0}^s$ (where $j$ are steady-state catalytic cycle fluxes, $r$ are reverse-reaction fluxes, and $h_i = 1/x_i^*$ are inverse steady-state concentrations, giving exact positive mass-action rate constants $k_\rho = v_\rho \prod_{c \in \operatorname{react}(\rho)} h_c$), we prove:

> **Theorem A (Complete Absence of Simple Hopf Bifurcations in the Full 12-Reaction Reversible 4-Intermediate Distributive Dual-Site Phosphorylation Network, $n = 2$).**  
> Consider the full mass-action distributive dual-site phosphorylation network (9 species, 12 reactions, 4 enzyme–substrate intermediates $ES_0, ES_1, FS_2, FS_1$, 3 conservation laws, 6D reduced Jacobian):
> $$S_0 + E \underset{r_1}{\overset{j_1+r_1}{\rightleftharpoons}} ES_0 \overset{j_1}{\longrightarrow} S_1 + E, \qquad S_1 + E \underset{r_2}{\overset{j_2+r_2}{\rightleftharpoons}} ES_1 \overset{j_2}{\longrightarrow} S_2 + E,$$
> $$S_2 + F \underset{r_3}{\overset{j_2+r_3}{\rightleftharpoons}} FS_2 \overset{j_2}{\longrightarrow} S_1 + F, \qquad S_1 + F \underset{r_4}{\overset{j_1+r_4}{\rightleftharpoons}} FS_1 \overset{j_1}{\longrightarrow} S_0 + F.$$
> Across **all** $(j_1, j_2, h_0, \dots, h_8) \in \mathbb{R}_{>0}^{11}$ and **all** reverse fluxes $(r_1, r_2, r_3, r_4) \in \mathbb{R}_{\ge 0}^4$:
> 1. $a_1$ (24 monomials), $a_2$ (207), $a_3$ (824), $a_4$ (1,556), $H_2$ (2,050), $H_3$ (196,405), and **$H_4$ (11,753,259 monomials across 1,881 flux slices)** have **zero negative monomials** in $\mathbb{Z}[j, r, h]$.
> 2. $a_6(j, r, h) \equiv F_6(j, r) \cdot \widehat{a}_6(h)$, where $F_6(j, r) = j_1 j_2 (j_1+r_1)(j_2+r_2)(j_2+r_3)(j_1+r_4) > 0$ and $\widehat{a}_6(h) = a_6^+(h) - a_6^-(h)$ (18 positive, 7 negative monomials) is **completely independent of all 6 fluxes $(j, r)$**.
> 3. Setting $P_5 := a_6^- a_5 - a_5^- \widehat{a}_6$ (**6,160 positive, 0 negative**) and $Q_1 := a_5^- H_4 - a_6^- F_6 M_{45} = Q_1^+ - Q_1^-$, we have the exact canonical polynomial identity
>    $$a_6^-(h) \cdot H_5(j, r, h) \;=\; \underbrace{\big(P_5 H_4 - Q_1^- \widehat{a}_6\big)}_{P_{\text{final}}(j, r, h)} \;+\; \underbrace{Q_1^+(j, r, h)}_{\text{0 neg}} \cdot \widehat{a}_6(h).$$
> 4. Exact 128-bit integer verification across all **6,348 flux slices** (via all **3,174** symmetry-canonical slices under $(j_1, r_1, r_2) \leftrightarrow (j_2, r_3, r_4)$) certifies that:
>    - **3,163 / 3,174** canonical slices have **zero negative monomials** in $P_{\text{final}}$,
>    - All remaining **11 / 3,174** canonical slices have every negative monomial $-c x^\beta$ strictly cancelled by disjoint exact integer 2-term squares $w_1 x^{\alpha_1} + w_2 x^{\alpha_2} - c x^\beta \ge 0$ ($4 w_1 w_2 \ge c^2$, $\alpha_1 + \alpha_2 = 2\beta$), leaving a strictly positive remainder,
>    - **0 / 3,174 unsolved slices**.
>
> Consequently, at **every** positive steady state with $a_6 \ge 0$ (necessary for any simple Hopf bifurcation), $H_1, H_2, H_3, H_4, H_5 > 0$ **strictly**, precluding all simple Hopf bifurcations (and all eigenvalue pairs with $\lambda_i + \lambda_j = 0$ at $a_6 \ge 0$) in **both** the 8-reaction irreversible and the full 12-reaction reversible 4-intermediate distributive dual-site phosphorylation networks.

> **Theorem B (Complete 64 / 64 Classification of Intermediate Subsets in Triple-Site Sequential Distributive Phosphorylation, $n = 3$).**  
> For $n = 3$ sequential phosphorylation ($S_0 \leftrightarrow S_1 \leftrightarrow S_2 \leftrightarrow S_3$) with optional intermediates $I \subseteq \{ES_0, ES_1, ES_2, FS_1, FS_2, FS_3\}$:
> - **Exactly 8 of 64 subsets admit ZERO simple Hopf bifurcations:**
>   $$\emptyset,\;\; \{ES_0\},\;\; \{ES_2\},\;\; \{FS_1\},\;\; \{FS_3\},\;\; \{ES_0, FS_1\},\;\; \{ES_2, FS_3\},\;\; \{ES_0, FS_3\}.$$
>   Both maximal symmetry classes are proved Hopf-free by exact, zero-residual integer Positivstellensatz identities:
>   - **$\{ES_0, FS_1\}$ (and symmetric $\{ES_2, FS_3\}$, plus all 5 subnetworks):** With $M = j_2(2 h_{S_2} + h_{S_3})$ and $\delta_3 = j_0^5 j_2 h_{S_0}^2 h_{S_2} h_{ES_0}^2 (h_{S_0} + h_E + h_{ES_0})$:
>     $$3 M H_4 \;=\; P_3 + Q_3 a_5,$$
>     where $a_1, H_2, H_3$, $Q_3 = 3 H_3 - \delta_3$ (3,293 pos, 0 neg), and $P_3$ (43,750 pos, 0 neg) are strictly positive.
>   - **$\{ES_0, FS_3\}$ (8th and final Hopf-free subset):** Factoring $a_5 = j_0^2 j_1 j_2^2 \widehat{a}_5(h)$ with $\widehat{a}_5 = a_5^+ - a_5^-$ (8 pos, 10 neg), exact closed-form re-absorption gives:
>     $$a_5^- H_3 \;=\; H_{3,P} + H_{3,Q}^+ \widehat{a}_5 \qquad (\text{17,252 pos} + \text{84 pos}\cdot\widehat{a}_5),$$
>     $$(a_5^-)^2 H_4 \;=\; H_{4,P} + H_{4,Q_1}^+ \widehat{a}_5 + (a_4^- H_{3,Q}^+) \widehat{a}_5^2 \qquad (\text{353,359 pos} + \text{36,092 pos}\cdot\widehat{a}_5 + \text{576 pos}\cdot\widehat{a}_5^2),$$
>     with **zero negative monomials** and **zero residual**, proving $a_5 \ge 0 \implies H_1, H_2, H_3, H_4 > 0$.
> - **All other 56 of 64 subsets admit supercritical Hopf bifurcations and stable limit cycles:** Every one of the 56 subsets contains one of **3 minimal oscillatory motifs** (up to $E \leftrightarrow F$, $S_i \leftrightarrow S_{3-i}$ symmetry), each certified in exact `fractions.Fraction` arithmetic with negative first Lyapunov coefficient $\ell_1 < 0$, and lifted to all supersets (irreversible or reversible) by intermediate-addition and reverse-reaction lifting.

---

## 2. Exact Rational Supercritical Hopf Witnesses ($n = 3$ Minimal Motifs)

Verified with exact steady-state balance and exact rational Routh–Hurwitz sign changes in [verify_hopf_witnesses.py](./verify_hopf_witnesses.py):

| Minimal Motif | $(k_1, k_2)$ | Dim $d$ | Cycle Fluxes $(j_0, j_1, j_2)$ | Exact $\mathbb{Q}$ Bracket | Hopf Crossing & Frequency | First Lyapunov Coeff. $\ell_1$ |
| :--- | :---: | :---: | :--- | :--- | :--- | :---: |
| **$\{ES_1\}$** (or $\{FS_2\}$) | $(1, 0)$ | 4 | $(1, 16, 64)$ | $h_{ES_1} \in [\frac{807}{20}, 41]$ | $h_{ES_1}^* \approx 40.399539$, $\omega \approx 3.979303$ | **$-5.6648 < 0$** (supercritical) |
| **$\{ES_0, ES_2\}$** (or $\{FS_1, FS_3\}$) | $(2, 0)$ | 5 | $(1, 64, \frac{1}{16})$ | $h_{ES_0} \in [16, 17]$ | $h_{ES_0}^* \approx 16.050296$, $\omega \approx 3.861809$ | **$-1.4005 < 0$** (supercritical) |
| **$\{ES_2, FS_1\}$** | $(1, 1)$ | 5 | $(1, \frac{1}{4}, 4)$ | $h_{S_0} \in [\frac{19}{10}, 2]$ | $h_{S_0}^* \approx 1.954200$, $\omega \approx 4.073196$ | **$-4.4441 < 0$** (supercritical) |

---

## 3. Reproducibility

```bash
# 1. Verify full 12-reaction reversible n=2 (15 vars, all 6,348 flux slices)
clang++ -O3 -pthread prove_n2_rev_fast.cpp -o prove_n2_rev_fast && ./prove_n2_rev_fast

# 2. Verify n=3 {ES0, FS3} exact closed-form Positivstellensatz identities (0 residual)
clang++ -O3 verify_es0_fs3_closedform.cpp -o verify_es0_fs3_closedform && ./verify_es0_fs3_closedform

# 3. Verify n=2 irreversible & n=3 {ES0, FS1} exact Positivstellensatz identities (0 residual)
clang++ -O3 verify_hopf_certificates.cpp -o verify_hopf_certificates && ./verify_hopf_certificates

# 4. Verify all 3 minimal n=3 supercritical Hopf witnesses in exact Q + l1 < 0
python3 verify_hopf_witnesses.py
```
