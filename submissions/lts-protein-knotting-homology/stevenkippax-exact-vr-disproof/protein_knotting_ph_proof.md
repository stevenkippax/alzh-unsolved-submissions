# Disproof of Persistent Homology Completeness for Deep Protein Backbone Knots (`lts-protein-knotting-homology`)

**Problem:** *Persistent Homology Completeness for Deep Protein Backbone Knots and Slipknots* (`https://alzh.ai/unsolved/lts-protein-knotting-homology`, `arXiv:2606.17366`).

**Result:** **FALSE (DISPROVED IN FULL).** We construct two explicit, exact rational, sterically valid, unit-bond-length counterexample pairs in $\mathbb{Q}^{N \times 3}$ that refute persistent-homology knot-type completeness at **both** the chiral/ambient-isotopy level (for *all* homological degrees $H_k$, *both* Vietoris–Rips and Alpha filtrations, *and* all subchain persistence matrices) and the stronger achiral/non-isometric level (distinct Alexander polynomials $3_1$ vs $0_1$ with identically equal Vietoris–Rips $H_0, H_1, H_2$ barcodes over $\mathbb{Q}$).

> [!IMPORTANT]
> Every claim, coordinate, unit bond length ($\|p_{i+1}-p_i\|_2^2 = 1$), steric clearance ($\delta_{\text{vv}} > 0, \delta_{\text{seg}} > 0$), exact Vietoris–Rips $H_0, H_1, H_2$ barcode equality over $\mathbb{Q}$, and spherical-closure knot-invariant separation (exact Fox-matrix Alexander determinant $|\Delta_K(-1)|$ and exact Kauffman-bracket Jones polynomial $V_K(t)$ across 200 Fibonacci-sphere $S^2$ directions) is independently verified by the standalone Python 3 standard-library script [verify_protein_knotting_ph.py](./verify_protein_knotting_ph.py).

---

## 1. Problem Formulation and Summary of Results

Let $\gamma = (p_0, p_1, \dots, p_{N-1}) \in \mathbb{Q}^{N \times 3}$ be a discrete $C_\alpha$ polygonal chain satisfying:
1. **Exact unit bond length:** $\|p_{i+1} - p_i\|_2^2 = 1$ for all $0 \le i \le N-2$.
2. **Strictly positive steric clearance:**
   $$\delta_{\text{vv}}(\gamma) = \min_{|i - j| \ge 2} \|p_i - p_j\|_2 > 0, \qquad \delta_{\text{seg}}(\gamma) = \min_{|i - j| \ge 2} \operatorname{dist}\big(\overline{p_i p_{i+1}},\, \overline{p_j p_{j+1}}\big) > 0.$$
3. **Dominant spherical-closure knot type:** Closing $\gamma$ to a far point $R \cdot \omega$ ($R \gg \operatorname{diam}(\gamma)$, $\omega \in S^2$) places $> 90\%$ probability mass on a prime knot type $K$ (up to ambient isotopy).

We establish two complementary disproof theorems:

| Theorem | Pair $(\gamma_1, \gamma_2)$ | $N$ | Coordinates | Bond Lengths | Steric Clearance $(\delta_{\text{vv}}, \delta_{\text{seg}})$ | Identical PH Invariants | $S^2$ Closure Separation (200 Fibonacci dirs) |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **Theorem 1** (Chiral / Isometric) | Deep $5_2^R$ vs $5_2^L$ (UCH-L1 knot) | $80$ | $\mathbb{Z}^{80 \times 3} \subset \mathbb{Q}^{80 \times 3}$ | Exact $1$ | $(1.0000,\; 1.0000)$ | **All** VR & Alpha $H_k$ ($k \ge 0$) **and all** subchain filtration matrices | **$199/200$ ($99.5\%$)** $V_{5_2^R}(t)$ vs **$199/200$ ($99.5\%$)** $V_{5_2^L}(t)$ |
| **Theorem 2** (Achiral / Non-Isometric) | Deep $3_1^L$ vs Unknot $0_1$ | $17$ | $\mathbb{Q}^{17 \times 3}$ | Exact $1$ | $(0.5004,\; 0.1615)$ & $(0.5004,\; 0.1595)$ | **Exact** VR $H_0, H_1, H_2$ over $\mathbb{Q}$ ($H_1 = H_2 = \emptyset$) | **$200/200$ ($100.0\%$)** $3_1^L$ ($|\Delta(-1)|=3$) vs **$200/200$ ($100.0\%$)** $0_1$ ($|\Delta(-1)|=1$) |

---

## 2. Theorem 1: Exact Isometric Chiral Disproof on $\mathbb{Z}^3$ ($5_2^R$ vs $5_2^L$)

### Theorem 1
*There exist two sterically valid unit-bond-length cubic-lattice polygonal chains $\gamma_1, \gamma_2 \in \mathbb{Z}^{80 \times 3} \subset \mathbb{Q}^{80 \times 3}$ with $\delta_{\text{vv}} = \delta_{\text{seg}} = 1$ such that:*
1. *$\gamma_1$ and $\gamma_2$ have **identically equal** Vietoris–Rips and Alpha persistent homology barcodes in **all** homological degrees $H_k$ ($k \ge 0$), as well as **identically equal** subchain persistence matrices ("knot fingerprints") across all contiguous subchains $\gamma[a..b]$ ($0 \le a < b \le 79$).*
2. *Under uniform $S^2$ spherical closure, $\gamma_1$ places $199/200$ ($99.5\%$) mass on the right-handed $5_2^R$ prime knot ($V_{5_2^R}(t) = t - t^2 + 2t^3 - t^4 + t^5 - t^6$), while $\gamma_2$ places $199/200$ ($99.5\%$) mass on its mirror enantiomer $5_2^L$ ($V_{5_2^L}(t) = t^{-1} - t^{-2} + 2t^{-3} - t^{-4} + t^{-5} - t^{-6}$), which are rigorously distinct prime knots up to ambient isotopy.*

### Proof
1. **Explicit $\mathbb{Z}^3$ construction of $\gamma_1$ ($5_2^R$):**
   We construct a closed 64-step cubic-lattice realization of the 3-half-twist clasp knot $5_2$ (the topological type of the knotted protein UCH-L1 highlighted in the problem brief) by concatenating four disjoint $\mathbb{Z}^3$ paths:
   - **Forward 3-half-twist strand $S_1$** from $(0,0,0)$ to $(6,2,0)$:
     $$(+z, 1), (+x, 1), (+y, 2), (+x, 1), (-z, 1), (+x, 1), (-y, 2), (+x, 1), (+z, 1), (+x, 1), (+y, 2), (+x, 1), (-z, 1).$$
   - **Right cap** from $(6,2,0)$ to $(6,0,0)$: $(+x, 2), (-y, 2), (-x, 2)$.
   - **Return 3-half-twist strand $S_2^{\text{rev}}$** from $(6,0,0)$ to $(0,2,0)$: the exact reversal of the path from $(0,2,0)$ given by $(+x,1), (-y,2), (+x,1), (+z,1), (+x,1), (+y,2), (+x,1), (-z,1), (+x,1), (-y,2), (+x,1)$.
   - **Positive clasp** from $(0,2,0)$ to $(0,0,0)$ hooking through the right cap:
     $$(+y, 1), (+x, 7), (+z, 1), (-y, 2), (-z, 2), (+x, 2), (-y, 2), (+z, 1), (-x, 9), (+y, 1).$$
   All 64 lattice vertices are pairwise distinct. Opening the outer bottom edge between $(5,-1,0)$ and $(4,-1,0)$ and extending two parallel outward tails of length $8$ along $-y$—from $(4,-9,0)$ to $(4,-1,0)$ at the N-terminus and from $(5,-1,0)$ to $(5,-9,0)$ at the C-terminus—yields an $N = 80$ open chain $\gamma_1 \in \mathbb{Z}^{80 \times 3}$ within bounding box $[0, 9] \times [-9, 3] \times [-1, 1]$.
   Since every step is a standard basis vector $\pm e_k$ and all 80 integer lattice points are distinct, every bond has exact length $1$, and every non-adjacent pair of vertices or unit edges has exact Euclidean separation $\ge 1$, with $\delta_{\text{vv}}(\gamma_1) = \delta_{\text{seg}}(\gamma_1) = 1$.

2. **Mirror chain $\gamma_2$ ($5_2^L$) and total persistent-homology indistinguishability:**
   Define $\gamma_2 = \rho(\gamma_1)$ via the reflection $\rho(x, y, z) = (x, y, -z) \in O(3) \setminus SO(3)$. Because $\rho$ is a global Euclidean isometry:
   - All $\binom{80}{2} = 3160$ pairwise squared distances satisfy $\|p_i^{(1)} - p_j^{(1)}\|_2^2 = \|p_i^{(2)} - p_j^{(2)}\|_2^2$.
   - The Vietoris–Rips filtration $\operatorname{VR}_\varepsilon(\gamma_1)$ and $\operatorname{VR}_\varepsilon(\gamma_2)$ are **simplicially isomorphic** at every scale $\varepsilon \ge 0$, and the Delaunay/Alpha filtrations $\operatorname{Alpha}_\varepsilon(\gamma_1)$ and $\operatorname{Alpha}_\varepsilon(\gamma_2)$ are **simplicially isomorphic** at every scale $\varepsilon \ge 0$ (since circumspheres and empty-ball predicates are $O(3)$-invariant).
   - The same holds identically for **every** contiguous subchain $\gamma_1[a..b]$ and $\gamma_2[a..b]$ ($0 \le a < b \le 79$). Hence all $H_k$ persistence diagrams ($k \ge 0$) and all subchain filtration matrices are identically equal.

3. **Rigorous topological separation via the Jones polynomial:**
   Evaluating the exact Kauffman-bracket Jones polynomial $V_K(t) = (-A^3)^{-w(D)} \langle D \rangle \big|_{A = t^{-1/4}}$ across $200$ Fibonacci-sphere closure directions $\omega \in S^2$ (at radius $R = 200$) in [verify_protein_knotting_ph.py](./verify_protein_knotting_ph.py) certifies:
   - $\gamma_1$: **$199/200$ ($99.5\%$)** closures yield $V_{5_2^R}(t) = t - t^2 + 2t^3 - t^4 + t^5 - t^6$ (with Fox-matrix Alexander determinant $|\Delta_{5_2}(-1)| = 7$).
   - $\gamma_2$: **$199/200$ ($99.5\%$)** closures yield $V_{5_2^L}(t) = t^{-1} - t^{-2} + 2t^{-3} - t^{-4} + t^{-5} - t^{-6}$ (with $|\Delta_{5_2}(-1)| = 7$).
   Since $V_{5_2^R}(t) \neq V_{5_2^L}(t)$, $5_2^R$ and $5_2^L$ are distinct prime knots up to ambient isotopy. $\blacksquare$

---

## 3. Theorem 2: Exact Rational Achiral / Non-Isometric Disproof in $\mathbb{Q}^{17 \times 3}$ ($3_1^L$ vs $0_1$)

Theorem 1 already refutes ambient-isotopy completeness for all $H_k$, both VR and Alpha, and all subchain matrices. A natural follow-up question is whether Vietoris–Rips $H_0, H_1, H_2$ barcodes can at least separate **non-isometric, unoriented / achiral** prime knot types with distinct Alexander polynomials (such as the trefoil $3_1$ vs the unknot $0_1$). Theorem 2 proves the answer is **still NO**.

### Theorem 2
*There exist two sterically valid unit-bond-length exact rational polygonal chains $\gamma_{\text{tref}}, \gamma_{\text{unknot}} \in \mathbb{Q}^{17 \times 3}$ such that:*
1. *Both chains have exact unit bond lengths $\|p_{i+1} - p_i\|_2^2 = 1$ in $\mathbb{Q}$ and strictly positive steric clearance:*
   $$\delta_{\text{vv}}(\gamma_{\text{tref}}) = 0.5004,\; \delta_{\text{seg}}(\gamma_{\text{tref}}) = 0.1615; \qquad \delta_{\text{vv}}(\gamma_{\text{unknot}}) = 0.5004,\; \delta_{\text{seg}}(\gamma_{\text{unknot}}) = 0.1595.$$
2. *The Vietoris–Rips persistent homology barcodes (over $\mathbb{F}_2$, with exact squared filtration values in $\mathbb{Q}$) of $\gamma_{\text{tref}}$ and $\gamma_{\text{unknot}}$ are **identically equal in all three degrees $H_0, H_1, H_2$**:*
   - $H_0$: six finite bars $(0, d_k^2)$ with $d_k^2 \in \left\{\frac{1058}{4225},\, \frac{1109}{4225},\, \frac{18}{65},\, \frac{244}{845},\, \frac{1616}{4225},\, \frac{146}{169}\right\}$, ten finite bars $(0, 1)$, and one essential bar $(0, \infty)$;
   - $H_1 = \emptyset$ in both chains;
   - $H_2 = \emptyset$ in both chains.
3. *Under uniform $S^2$ spherical closure (200 Fibonacci-sphere directions), **$200/200$ ($100.0\%$)** closures of $\gamma_{\text{tref}}$ are the trefoil knot $3_1^L$ ($|\Delta_{3_1}(-1)| = 3$, $V_{3_1^L}(t) = t^{-1} + t^{-3} - t^{-4}$), whereas **$200/200$ ($100.0\%$)** closures of $\gamma_{\text{unknot}}$ are the unknot $0_1$ ($|\Delta_{0_1}(-1)| = 1$, $V_{0_1}(t) = 1$).*

### Construction Mechanism and 2-Adic Parity Lemma

1. **Compact $H_1 = H_2 = \emptyset$ rational trefoil $\gamma_{\text{tref}} \in \mathbb{Q}^{17 \times 3}$:**
   Using rational 3D Pythagorean unit vectors of common denominator $C = 65$ (with diverging straight rational tails along $(-3/5, 4/5, 0)$ and $(-3/5, -4/5, 0)$), we construct $\gamma_{\text{tref}}$ so that its knot core is tightly enough packed that every 1-cycle and 2-cycle in the Vietoris–Rips filtration is killed at birth ($H_1 = H_2 = \emptyset$), while maintaining $\delta_{\text{vv}} = \sqrt{1058}/65 \approx 0.5004$ and $\delta_{\text{seg}} \approx 0.1615$. Its $H_0$ barcode has exactly six non-bonded MST deaths $d_k^2 < 1$:
   $$d_1^2 = \frac{1058}{4225}, \quad d_2^2 = \frac{1109}{4225}, \quad d_3^2 = \frac{18}{65}, \quad d_4^2 = \frac{244}{845}, \quad d_5^2 = \frac{1616}{4225}, \quad d_6^2 = \frac{146}{169}.$$

2. **Why a 2-step V-bend cannot realize $d_2^2 = \frac{1109}{4225}$ (2-adic parity obstruction):**
   For any primitive rational unit vector $(a/c, b/c, d/c) \in S^2(\mathbb{Q})$, $c$ must be odd (otherwise $a^2 + b^2 + d^2 \equiv 0 \pmod 4 \implies a, b, d$ all even). A 2-step rational V-bend $u_1 + u_2$ has squared chord $d^2 = 2(1 + \langle u_1, u_2 \rangle)$, which is realizable in $S^2(\mathbb{Q})$ iff $1 - (d^2/2 - 1)^2 = d^2(4 - d^2)/4$ is a sum of two rational squares. For $d^2 = N/D$ with $D$ odd and $N$ odd, $N(4D - N) \equiv 3 \pmod 4$ is **never** a sum of two squares. In $\gamma_{\text{tref}}$, the five even-index-difference MST edges ($d_1^2, d_3^2, d_4^2, d_5^2, d_6^2$) all have even numerator and satisfy the sum-of-two-squares condition, so each is realized by a 2-step rational V-bend $(1,0,0), (v_x, v_y, v_z)$ (whose triangle fills at $r^2 = 1$, creating zero $H_1$ bars). The single odd-index-difference MST edge $(3, 6)$ has $d_2^2 = 1109/4225$ (odd numerator).

3. **Exact rational 3-step Householder gadget realizing $(d_4^2, d_2^2)$ simultaneously:**
   Pairing $d_A = d_4^2 = \frac{244}{845} = \frac{1220}{4225}$ with $d_{\text{bad}} = d_2^2 = \frac{1109}{4225}$, set $r = \frac{d_{\text{bad}} - d_A - 1}{2} = -\frac{2168}{4225}$. Remarkably,
   $$d_A - r^2 = \frac{454276}{17850625} = \left(\frac{674}{4225}\right)^2$$
   is an **exact rational square**! Using the exact rational Householder reflection $H \in O(3, \mathbb{Q})$ mapping the V-bend sum $\vec{s}_{\text{old}}$ for $d_A$ onto $\vec{s}_{\text{new}} = \left(\frac{8}{65}, \frac{34}{65}, 0\right)$ (which satisfies $\|\vec{s}_{\text{new}}\|_2^2 = \frac{1220}{4225} = d_A$), and setting $\vec{e}_1 = \left(-\frac{34}{65}, \frac{8}{65}, 0\right) \perp \vec{s}_{\text{new}}$ (also of squared norm $d_A$), the third unit step
   $$u_3 = \frac{r}{d_A} \vec{s}_{\text{new}} + \frac{674}{4225\, d_A} \vec{e}_1 \in S^2(\mathbb{Q})$$
   satisfies $\|u_3\|_2^2 = 1$, $\|u_1 + u_2\|_2^2 = d_A = \frac{244}{845}$, $\|u_1 + u_2 + u_3\|_2^2 = d_{\text{bad}} = \frac{1109}{4225}$, and $\|u_2 + u_3\|_2^2 > 2 > 1$. Both triangles $(q_0, q_1, q_2)$ and $(q_0, q_2, q_3)$ appear at $r^2 = 1$, filling the 4-cycle at birth ($H_1 = H_2 = \emptyset$). Stringing the four remaining 2-step V-bends (separated by unit $+y$ bridges) with this 3-step gadget produces an exact rational unknot $\gamma_{\text{unknot}} \in \mathbb{Q}^{17 \times 3}$ with identical VR $H_0, H_1, H_2$ barcodes over $\mathbb{Q}$ and $200/200$ ($100\%$) unknot closures. $\blacksquare$

---

## 4. Explicit Exact Rational Coordinate Arrays for Theorem 2 ($\mathbb{Q}^{17 \times 3}$)

| Vertex $i$ | $\gamma_{\text{tref}}[i] \in \mathbb{Q}^3$ (Deep $3_1^L$, $100\%$ $S^2$) | $\gamma_{\text{unknot}}[i] \in \mathbb{Q}^3$ (Unknot $0_1$, $100\%$ $S^2$) |
| :---: | :--- | :--- |
| $0$ | $(0,\; 0,\; 0)$ | $(0,\; 0,\; 0)$ |
| $1$ | $(-3/5,\; 4/5,\; 0)$ | $(1,\; 0,\; 0)$ |
| $2$ | $(-6/5,\; 8/5,\; 0)$ | $(529/4225,\; 2047/4225,\; 0)$ |
| $3$ | $(-9/5,\; 12/5,\; 0)$ | $(529/4225,\; 6272/4225,\; 0)$ |
| $4$ | $(-12/5,\; 16/5,\; 0)$ | $(4754/4225,\; 6272/4225,\; 0)$ |
| $5$ | $(-3,\; 4,\; 0)$ | $(1114/4225,\; 8417/4225,\; 0)$ |
| $6$ | $(-19/5,\; 55/13,\; -36/65)$ | $(1114/4225,\; 12642/4225,\; 0)$ |
| $7$ | $(-283/65,\; 327/65,\; -51/65)$ | $(5339/4225,\; 12642/4225,\; 0)$ |
| $8$ | $(-283/65,\; 288/65,\; 1/65)$ | $(1922/4225,\; 15042/4225,\; 644/4225)$ |
| $9$ | $(-47/13,\; 249/65,\; -19/65)$ | $(1922/4225,\; 19267/4225,\; 644/4225)$ |
| $10$ | $(-199/65,\; 264/65,\; -71/65)$ | $(6147/4225,\; 19267/4225,\; 644/4225)$ |
| $11$ | $(-219/65,\; 279/65,\; -11/65)$ | $(3747/4225,\; 22367/4225,\; 2219/4225)$ |
| $12$ | $(-279/65,\; 264/65,\; -31/65)$ | $(3747/4225,\; 26592/4225,\; 2219/4225)$ |
| $13$ | $(-318/65,\; 212/65,\; -31/65)$ | $(3747/4225,\; 30817/4225,\; 2219/4225)$ |
| $14$ | $(-357/65,\; 32/13,\; -31/65)$ | $(-77429/730925,\; 5413241/730925,\; 414892/730925)$ |
| $15$ | $(-396/65,\; 108/65,\; -31/65)$ | $(3227/4225,\; 30817/4225,\; 4429/4225)$ |
| $16$ | $(-87/13,\; 56/65,\; -31/65)$ | $(5372/4225,\; 30817/4225,\; 789/4225)$ |

---

## 5. Independent Verification

Run the zero-dependency Python 3 standard-library verifier:
```bash
python3 ./verify_protein_knotting_ph.py
```
Expected output: `ALL CHECKS PASSED (THEOREM 1 + THEOREM 2)!`
