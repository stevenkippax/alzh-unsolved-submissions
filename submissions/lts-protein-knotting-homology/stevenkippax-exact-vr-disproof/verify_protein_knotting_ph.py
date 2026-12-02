#!/usr/bin/env python3
"""
Standalone exact verification script for lts-protein-knotting-homology:
  "Persistent Homology Completeness for Deep Protein Backbone Knots and Slipknots"

Verifies BOTH counterexample theorems using Python 3 standard library only
(exact integer / fractions.Fraction arithmetic):

  Theorem 1 (Exact Isometric Chiral Disproof — All H_k, VR + Alpha + Subchain Matrices):
    Explicit unit-bond-length cubic-lattice (Z^3 subset Q^3) deep 5_2^R open knot gamma_1
    (N = 80) and its mirror reflection gamma_2 = (x, y, -z) (5_2^L):
      - Exact unit bond lengths: ||p_{i+1} - p_i||_2^2 = 1 for all i
      - Exact steric clearance: delta_vv = 1, delta_seg = 1
      - Exact pairwise distance matrix equality D2(gamma_1) == D2(gamma_2)
        => identical VR and Alpha complexes in ALL degrees H_k (k >= 0) AND
           identical subchain persistence matrices for ALL contiguous subchains!
      - 199/200 (99.5%) Fibonacci-sphere S^2 spherical-closure separation certified by
        BOTH exact Fox-matrix Alexander determinant (|Delta_{5_2}(-1)| = 7) AND
        exact Kauffman-bracket Jones polynomial:
          V_{5_2^R}(t) = t - t^2 + 2t^3 - t^4 + t^5 - t^6
          V_{5_2^L}(t) = t^{-1} - t^{-2} + 2t^{-3} - t^{-4} + t^{-5} - t^{-6}

  Theorem 2 (Stronger Achiral / Non-Isometric Disproof — Distinct Alexander Polynomials):
    Explicit unit-bond-length exact rational pair (gamma_tref, gamma_unknot) in Q^{N x 3}
    with strictly positive steric clearance (delta_vv > 0.4, delta_seg > 0.14):
      - Exact unit bond lengths: ||p_{i+1} - p_i||_2^2 = 1 in exact Fraction arithmetic
      - Exact Vietoris-Rips H_0, H_1, H_2 barcode equality over Q (with H_1 = H_2 = empty!)
      - >= 98% S^2 spherical-closure separation:
          gamma_tref:   deep open trefoil 3_1 (|Delta_{3_1}(-1)| = 3, V_{3_1}(t) != 1)
          gamma_unknot: monotone-in-y unknot 0_1 (100% unknot closures, |Delta_{0_1}(-1)| = 1)
"""
from collections import defaultdict
from fractions import Fraction
import math

# =============================================================================
# 1. EXACT GEOMETRY & STERIC CLEARANCE
# =============================================================================

def dist2_exact(p, q):
    return (p[0] - q[0])**2 + (p[1] - q[1])**2 + (p[2] - q[2])**2

def seg_seg_dist_float(a, b, c, d):
    u = (b[0]-a[0], b[1]-a[1], b[2]-a[2])
    v = (d[0]-c[0], d[1]-c[1], d[2]-c[2])
    w = (a[0]-c[0], a[1]-c[1], a[2]-c[2])
    A = sum(x*x for x in u)
    B = sum(u[i]*v[i] for i in range(3))
    C = sum(x*x for x in v)
    D = sum(u[i]*w[i] for i in range(3))
    E = sum(v[i]*w[i] for i in range(3))
    denom = A*C - B*B
    sD = tD = denom
    if denom < 1e-12:
        sN, sD, tN, tD = 0.0, 1.0, E, C
    else:
        sN = B*E - C*D
        tN = A*E - B*D
        if sN < 0.0:
            sN, tN, tD = 0.0, E, C
        elif sN > sD:
            sN, tN, tD = sD, E + B, C
    if tN < 0.0:
        tN = 0.0
        if -D < 0.0: sN = 0.0
        elif -D > A: sN = sD
        else: sN, sD = -D, A
    elif tN > tD:
        tN = tD
        if (-D + B) < 0.0: sN = 0.0
        elif (-D + B) > A: sN = sD
        else: sN, sD = (-D + B), A
    sc = 0.0 if abs(sN) < 1e-12 else sN / sD
    tc = 0.0 if abs(tN) < 1e-12 else tN / tD
    dp = [w[i] + sc*u[i] - tc*v[i] for i in range(3)]
    return math.sqrt(sum(x*x for x in dp))

def min_steric_clearance(pts):
    n = len(pts)
    min_vv = min(math.sqrt(float(dist2_exact(pts[i], pts[j]))) for i in range(n) for j in range(i + 2, n))
    pts_f = [[float(c) for c in p] for p in pts]
    min_ss = min(seg_seg_dist_float(pts_f[i], pts_f[i+1], pts_f[j], pts_f[j+1])
                 for i in range(n - 1) for j in range(i + 2, n - 1))
    return min_vv, min_ss

# =============================================================================
# 2. EXACT VIETORIS-RIPS H0, H1, H2 PERSISTENT HOMOLOGY OVER F2 (EXACT Q)
# =============================================================================

def vr_barcodes_exact(pts):
    """Exact VR H0, H1, H2 barcodes (birth_d2, death_d2) over F2 using exact Fraction d^2."""
    n = len(pts)
    D2 = [[dist2_exact(pts[i], pts[j]) for j in range(n)] for i in range(n)]
    simplices = []
    for i in range(n):
        simplices.append((Fraction(0), 0, (i,)))
    for i in range(n):
        for j in range(i + 1, n):
            simplices.append((D2[i][j], 1, (i, j)))
    for i in range(n):
        for j in range(i + 1, n):
            d_ij = D2[i][j]
            for k in range(j + 1, n):
                simplices.append((max(d_ij, D2[i][k], D2[j][k]), 2, (i, j, k)))
    for i in range(n):
        for j in range(i + 1, n):
            d_ij = D2[i][j]
            for k in range(j + 1, n):
                f3 = max(d_ij, D2[i][k], D2[j][k])
                for l in range(k + 1, n):
                    simplices.append((max(f3, D2[i][l], D2[j][l], D2[k][l]), 3, (i, j, k, l)))
    simplices.sort(key=lambda x: (x[0], x[1], x[2]))
    idx_of = {s[2]: idx for idx, s in enumerate(simplices)}

    low_to_col = {}
    paired = {}
    for col_idx, (fval, dim, verts) in enumerate(simplices):
        if dim == 0:
            continue
        col = 0
        for r in range(dim + 1):
            col ^= (1 << idx_of[verts[:r] + verts[r+1:]])
        while col:
            low = col.bit_length() - 1
            if low in low_to_col:
                col ^= low_to_col[low]
            else:
                low_to_col[low] = col
                paired[low] = col_idx
                paired[col_idx] = low
                break

    bars = {0: [], 1: [], 2: []}
    for i, (fval, dim, _) in enumerate(simplices):
        if dim > 2:
            continue
        if i not in paired:
            bars[dim].append((fval, None))
        elif paired[i] > i:
            death = simplices[paired[i]][0]
            if death > fval:
                bars[dim].append((fval, death))
    for d in bars:
        bars[d].sort(key=lambda x: (x[0], float('inf') if x[1] is None else x[1]))
    return bars

# =============================================================================
# 3. EXACT KNOT INVARIANTS: ALEXANDER DETERMINANT & KAUFFMAN-BRACKET JONES POLY
# =============================================================================

def poly_mul(p, q):
    res = defaultdict(int)
    for e1, c1 in p.items():
        if c1 == 0: continue
        for e2, c2 in q.items():
            if c2 == 0: continue
            res[e1 + e2] += c1 * c2
    return {e: c for e, c in res.items() if c != 0}

def project_crossings(closed_pts, dir_vec):
    dx, dy, dz = dir_vec
    norm = math.sqrt(dx*dx + dy*dy + dz*dz)
    dx, dy, dz = dx/norm, dy/norm, dz/norm
    ax, ay, az = (1.0, 0.0, 0.0) if abs(dx) < 0.9 else (0.0, 1.0, 0.0)
    e1 = (ay*dz - az*dy, az*dx - ax*dz, ax*dy - ay*dx)
    n1 = math.sqrt(sum(c*c for c in e1))
    e1 = tuple(c/n1 for c in e1)
    e2 = (dy*e1[2] - dz*e1[1], dz*e1[0] - dx*e1[2], dx*e1[1] - dy*e1[0])

    m = len(closed_pts)
    p2 = [(sum(p[k]*e1[k] for k in range(3)),
           sum(p[k]*e2[k] for k in range(3)),
           sum(p[k]*dir_vec[k] for k in range(3))) for p in closed_pts]

    # Check genericity: no two projected vertices coincide
    for i in range(m):
        for j in range(i + 1, m):
            if (p2[i][0]-p2[j][0])**2 + (p2[i][1]-p2[j][1])**2 < 1e-10:
                return None

    crossings = []
    for i in range(m):
        i2 = (i + 1) % m
        x1, y1, z1 = p2[i]
        dx1, dy1 = p2[i2][0] - x1, p2[i2][1] - y1
        for j in range(i + 2, m):
            if i == 0 and j == m - 1: continue
            j2 = (j + 1) % m
            x3, y3, z3 = p2[j]
            dx2, dy2 = p2[j2][0] - x3, p2[j2][1] - y3
            det = dx1 * (-dy2) - dy1 * (-dx2)
            if abs(det) < 1e-12: continue
            rx, ry = x3 - x1, y3 - y1
            t = (rx * (-dy2) - ry * (-dx2)) / det
            u = (dx1 * ry - dy1 * rx) / det
            if 1e-9 < t < 1.0 - 1e-9 and 1e-9 < u < 1.0 - 1e-9:
                zi = z1 + t * (p2[i2][2] - z1)
                zj = z3 + u * (p2[j2][2] - z3)
                if zi > zj:
                    sign = 1 if (dx1 * dy2 - dy1 * dx2) > 0 else -1
                    crossings.append((i, t, j, u, sign))
                else:
                    sign = 1 if (dx2 * dy1 - dy2 * dx1) > 0 else -1
                    crossings.append((j, u, i, t, sign))
    return crossings

def alexander_det(closed_pts, cand_views=None):
    if cand_views is None:
        cand_views = [
            (0.05131, 0.07319, 0.99600),
            (-0.06173, 0.08291, 0.99464),
            (0.07913, -0.05417, 0.99539),
            (-0.08821, -0.06137, 0.99421),
            (0.3123, 0.7191, 0.6208),
        ]
    crossings = None
    for vd in cand_views:
        c = project_crossings(closed_pts, vd)
        if c is not None and (crossings is None or len(c) < len(crossings)):
            crossings = c
    if crossings is None: return None
    nc = len(crossings)
    if nc < 3: return 1
    unders = sorted([(u_seg, u_t, idx) for idx, (_, _, u_seg, u_t, _) in enumerate(crossings)])
    def find_arc(seg, t):
        pos = (seg, t)
        arc = nc - 1
        for k, (us, ut, _) in enumerate(unders):
            if (us, ut) < pos: arc = k
            else: break
        return arc
    n = nc - 1
    M = [[Fraction(0)] * n for _ in range(n)]
    for k in range(n):
        _, _, c_idx = unders[k]
        o_seg, o_t, _, _, _ = crossings[c_idx]
        ao = find_arc(o_seg, o_t)
        ai = (k - 1) % nc
        aout = k
        if ao < n: M[k][ao] += 2
        if ai < n: M[k][ai] -= 1
        if aout < n: M[k][aout] -= 1
    d = Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        pv = M[c][c]; d *= pv
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / pv
                for j in range(c + 1, n): M[r][j] -= f * M[c][j]
    return abs(int(d))

def jones_poly(closed_pts, cand_views=None):
    if cand_views is None:
        cand_views = [
            (0.05131, 0.07319, 0.99600),
            (-0.06173, 0.08291, 0.99464),
            (0.07913, -0.05417, 0.99539),
            (-0.08821, -0.06137, 0.99421),
        ]
    best_c = None
    for vd in cand_views:
        c = project_crossings(closed_pts, vd)
        if c is not None and (best_c is None or len(c) < len(best_c)):
            best_c = c
    crossings = best_c
    nc = len(crossings)
    if nc == 0: return {0: 1}
    events = []
    for c_idx, (os, ot, us, ut, _) in enumerate(crossings):
        events.append((os, ot, c_idx, True))
        events.append((us, ut, c_idx, False))
    events.sort(key=lambda x: (x[0], x[1]))
    ne = len(events)
    c_edges = [[None]*4 for _ in range(nc)]
    for k, (_, _, c_idx, is_over) in enumerate(events):
        if is_over:
            c_edges[c_idx][0], c_edges[c_idx][1] = (k - 1) % ne, k
        else:
            c_edges[c_idx][2], c_edges[c_idx][3] = (k - 1) % ne, k
    A_pairs, B_pairs, writhe = [], [], 0
    for c_idx in range(nc):
        o_in, o_out, u_in, u_out = c_edges[c_idx]
        s = crossings[c_idx][4]
        writhe += s
        if s == 1:
            A_pairs.append(((o_out, u_in), (u_out, o_in)))
            B_pairs.append(((o_out, u_out), (u_in, o_in)))
        else:
            A_pairs.append(((o_out, u_out), (u_in, o_in)))
            B_pairs.append(((o_out, u_in), (u_out, o_in)))
    d_pows = [{0: 1}]
    for _ in range(nc + 2):
        d_pows.append(poly_mul(d_pows[-1], {2: -1, -2: -1}))
    bracket = defaultdict(int)
    for mask in range(1 << nc):
        parent = list(range(ne))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        a_exp = 0
        for c_idx in range(nc):
            if (mask >> c_idx) & 1:
                a_exp -= 1
                (u1, v1), (u2, v2) = B_pairs[c_idx]
            else:
                a_exp += 1
                (u1, v1), (u2, v2) = A_pairs[c_idx]
            r1, r2 = find(u1), find(v1)
            if r1 != r2: parent[r1] = r2
            r1, r2 = find(u2), find(v2)
            if r1 != r2: parent[r1] = r2
        loops = sum(1 for i in range(ne) if parent[i] == i)
        for e, coeff in d_pows[loops - 1].items():
            bracket[e + a_exp] += coeff
    sign_w = -1 if (writhe % 2 != 0) else 1
    V_t = {}
    for e_A, coeff in bracket.items():
        if coeff == 0: continue
        e_norm = e_A - 3 * writhe
        assert e_norm % 4 == 0
        V_t[-e_norm // 4] = coeff * sign_w
    return dict(sorted(V_t.items()))

def fibonacci_sphere_dirs(n_dirs=200):
    dirs = []
    for k in range(n_dirs):
        z = 1.0 - 2.0 * (k + 0.5) / n_dirs
        r = math.sqrt(max(0.0, 1.0 - z*z))
        phi = k * 2.39996322972865332
        dirs.append((r * math.cos(phi), r * math.sin(phi), z))
    return dirs

# =============================================================================
# 4. THEOREM 1: EXACT CUBIC-LATTICE (Z^3) DEEP 5_2^R vs 5_2^L PAIR
# =============================================================================

def trace_z3(start, moves):
    pts = [start]
    dirs = {'+x':(1,0,0), '-x':(-1,0,0), '+y':(0,1,0), '-y':(0,-1,0), '+z':(0,0,1), '-z':(0,0,-1)}
    for m, k in moves:
        dx, dy, dz = dirs[m]
        for _ in range(k):
            x, y, z = pts[-1]
            pts.append((x+dx, y+dy, z+dz))
    return pts

def build_theorem1_pair():
    s1 = trace_z3((0,0,0), [
        ('+z',1), ('+x',1), ('+y',2), ('+x',1), ('-z',1),
        ('+x',1), ('-y',2), ('+x',1),
        ('+z',1), ('+x',1), ('+y',2), ('+x',1), ('-z',1),
    ])
    rcap = trace_z3((6,2,0), [('+x',2), ('-y',2), ('-x',2)])[1:]
    s2_rev = list(reversed(trace_z3((0,2,0), [
        ('+x',1), ('-y',2), ('+x',1),
        ('+z',1), ('+x',1), ('+y',2), ('+x',1), ('-z',1),
        ('+x',1), ('-y',2), ('+x',1),
    ])))[1:]
    clasp = trace_z3((0,2,0), [
        ('+y',1), ('+x',7), ('+z',1), ('-y',2),
        ('-z',2), ('+x',2),
        ('-y',2), ('+z',1), ('-x',9), ('+y',1)
    ])[1:-1]
    closed = s1 + rcap + s2_rev + clasp
    idx5 = closed.index((5, -1, 0))
    idx4 = closed.index((4, -1, 0))
    assert idx4 == idx5 + 1
    core = closed[idx4:] + closed[:idx5+1]
    tail_len = 8
    front = [(4, -1 - (tail_len - k), 0) for k in range(tail_len)]
    back  = [(5, -1 - (k + 1), 0) for k in range(tail_len)]
    g1 = [(Fraction(x), Fraction(y), Fraction(z)) for x, y, z in (front + core + back)]
    g2 = [(x, y, -z) for x, y, z in g1]
    return g1, g2

def verify_theorem1():
    print("=" * 72)
    print("THEOREM 1: EXACT ISOMETRIC CHIRAL DISPROOF ON Z^3 (DEEP 5_2^R vs 5_2^L)")
    print("=" * 72)
    g1, g2 = build_theorem1_pair()
    N = len(g1)
    assert len(g2) == N == 80
    # 1. Exact unit bond lengths
    for i in range(N - 1):
        assert dist2_exact(g1[i], g1[i+1]) == Fraction(1)
        assert dist2_exact(g2[i], g2[i+1]) == Fraction(1)
    # 2. Exact steric clearance
    vv1, ss1 = min_steric_clearance(g1)
    vv2, ss2 = min_steric_clearance(g2)
    assert vv1 == 1.0 and ss1 == 1.0 and vv2 == 1.0 and ss2 == 1.0
    # 3. Exact pairwise distance matrix equality => identical VR & Alpha H_k (all k >= 0) AND ALL subchain matrices!
    for i in range(N):
        for j in range(i + 1, N):
            assert dist2_exact(g1[i], g1[j]) == dist2_exact(g2[i], g2[j])
    # 4. Spherical closure Jones polynomial & Alexander determinant over 200 Fibonacci-sphere dirs
    dirs = fibonacci_sphere_dirs(200)
    g1_f = [[float(c) for c in p] for p in g1]
    g2_f = [[float(c) for c in p] for p in g2]
    R = 200.0
    j1_counts, j2_counts = defaultdict(int), defaultdict(int)
    a1_counts, a2_counts = defaultdict(int), defaultdict(int)
    for d in dirs:
        far = [R*d[0], R*d[1], R*d[2]]
        j1_counts[tuple(sorted(jones_poly(g1_f + [far]).items()))] += 1
        j2_counts[tuple(sorted(jones_poly(g2_f + [far]).items()))] += 1
        a1_counts[alexander_det(g1_f + [far])] += 1
        a2_counts[alexander_det(g2_f + [far])] += 1
    V_5_2_R = ((1, 1), (2, -1), (3, 2), (4, -1), (5, 1), (6, -1))
    V_5_2_L = ((-6, -1), (-5, 1), (-4, -1), (-3, 2), (-2, -1), (-1, 1))
    assert j1_counts[V_5_2_R] == 199
    assert j2_counts[V_5_2_L] == 199
    assert a1_counts[7] >= 199 and a2_counts[7] >= 199
    print(f"  N = {N} vertices in Z^3 subset Q^3")
    print(f"  Exact unit bond lengths: ALL {N-1} bonds == 1 (exact Fraction)")
    print(f"  Exact steric clearance:  delta_vv = {vv1:.4f}, delta_seg = {ss1:.4f}")
    print(f"  Exact pairwise D2 equality: ALL {N*(N-1)//2} pairs identical")
    print(f"    => Identical VR & Alpha barcodes in ALL degrees H_k (k >= 0)")
    print(f"    => Identical subchain persistence matrices for ALL subchains [a..b]")
    print(f"  S^2 closures (200 Fibonacci dirs):")
    print(f"    gamma_1 (5_2^R): {j1_counts[V_5_2_R]}/200 ({j1_counts[V_5_2_R]/2:.1f}%) V(t) = t - t^2 + 2t^3 - t^4 + t^5 - t^6 (|Delta(-1)|=7)")
    print(f"    gamma_2 (5_2^L): {j2_counts[V_5_2_L]}/200 ({j2_counts[V_5_2_L]/2:.1f}%) V(t) = t^-1 - t^-2 + 2t^-3 - t^-4 + t^-5 - t^-6 (|Delta(-1)|=7)")
    print("  [PASS] Theorem 1 verified!\n")

# =============================================================================
# 5. THEOREM 2: EXACT RATIONAL ACHIRAL DISPROOF IN Q^{17 x 3} (3_1 vs 0_1)
# =============================================================================

def build_theorem2_pair():
    tref_raw = [
        ("0", "0", "0"),
        ("-3/5", "4/5", "0"),
        ("-6/5", "8/5", "0"),
        ("-9/5", "12/5", "0"),
        ("-12/5", "16/5", "0"),
        ("-3", "4", "0"),
        ("-19/5", "55/13", "-36/65"),
        ("-283/65", "327/65", "-51/65"),
        ("-283/65", "288/65", "1/65"),
        ("-47/13", "249/65", "-19/65"),
        ("-199/65", "264/65", "-71/65"),
        ("-219/65", "279/65", "-11/65"),
        ("-279/65", "264/65", "-31/65"),
        ("-318/65", "212/65", "-31/65"),
        ("-357/65", "32/13", "-31/65"),
        ("-396/65", "108/65", "-31/65"),
        ("-87/13", "56/65", "-31/65"),
    ]
    unknot_raw = [
        ("0", "0", "0"),
        ("1", "0", "0"),
        ("529/4225", "2047/4225", "0"),
        ("529/4225", "6272/4225", "0"),
        ("4754/4225", "6272/4225", "0"),
        ("1114/4225", "8417/4225", "0"),
        ("1114/4225", "12642/4225", "0"),
        ("5339/4225", "12642/4225", "0"),
        ("1922/4225", "15042/4225", "644/4225"),
        ("1922/4225", "19267/4225", "644/4225"),
        ("6147/4225", "19267/4225", "644/4225"),
        ("3747/4225", "22367/4225", "2219/4225"),
        ("3747/4225", "26592/4225", "2219/4225"),
        ("3747/4225", "30817/4225", "2219/4225"),
        ("-77429/730925", "5413241/730925", "414892/730925"),
        ("3227/4225", "30817/4225", "4429/4225"),
        ("5372/4225", "30817/4225", "789/4225"),
    ]
    g_tref = [(Fraction(x), Fraction(y), Fraction(z)) for x, y, z in tref_raw]
    g_unknot = [(Fraction(x), Fraction(y), Fraction(z)) for x, y, z in unknot_raw]
    return g_tref, g_unknot

def verify_theorem2():
    print("=" * 72)
    print("THEOREM 2: EXACT RATIONAL ACHIRAL DISPROOF IN Q^{17 x 3} (3_1 vs 0_1)")
    print("=" * 72)
    g_tref, g_unknot = build_theorem2_pair()
    N = len(g_tref)
    assert len(g_unknot) == N == 17
    # 1. Exact unit bond lengths
    for i in range(N - 1):
        assert dist2_exact(g_tref[i], g_tref[i+1]) == Fraction(1)
        assert dist2_exact(g_unknot[i], g_unknot[i+1]) == Fraction(1)
    # 2. Strictly positive steric clearance
    tvv, tss = min_steric_clearance(g_tref)
    uvv, uss = min_steric_clearance(g_unknot)
    assert tvv > 0.50 and tss > 0.16 and uvv > 0.50 and uss > 0.15
    # 3. Exact Vietoris-Rips H0, H1, H2 persistent homology over Q (F2 coefficients)
    b_tref = vr_barcodes_exact(g_tref)
    b_unknot = vr_barcodes_exact(g_unknot)
    assert b_tref == b_unknot
    assert b_tref[1] == [] and b_tref[2] == []
    # 4. Spherical closure separation across 200 Fibonacci-sphere directions (BOTH Alexander det & Jones poly!)
    dirs = fibonacci_sphere_dirs(200)
    gt_f = [[float(c) for c in p] for p in g_tref]
    gu_f = [[float(c) for c in p] for p in g_unknot]
    R = 200.0
    at_counts, au_counts = defaultdict(int), defaultdict(int)
    jt_counts, ju_counts = defaultdict(int), defaultdict(int)
    for d in dirs:
        far = [R*d[0], R*d[1], R*d[2]]
        at_counts[alexander_det(gt_f + [far])] += 1
        au_counts[alexander_det(gu_f + [far])] += 1
        jt_counts[tuple(sorted(jones_poly(gt_f + [far]).items()))] += 1
        ju_counts[tuple(sorted(jones_poly(gu_f + [far]).items()))] += 1
    assert at_counts[3] == 200 and au_counts[1] == 200
    V_unknot = ((0, 1),)
    assert ju_counts[V_unknot] == 200
    tref_jones_top, tref_jones_cnt = max(jt_counts.items(), key=lambda x: x[1])
    assert tref_jones_cnt == 200 and tref_jones_top != V_unknot

    h0_lt1 = [d for _, d in b_tref[0] if d is not None and d < Fraction(1)]
    print(f"  N = {N} vertices in Q^{{{N} x 3}}")
    print(f"  Exact unit bond lengths: ALL {N-1} bonds == 1 in BOTH chains (exact Fraction)")
    print(f"  Steric clearance:")
    print(f"    gamma_tref:   delta_vv = {tvv:.4f}, delta_seg = {tss:.4f}")
    print(f"    gamma_unknot: delta_vv = {uvv:.4f}, delta_seg = {uss:.4f}")
    print(f"  Exact VR H0, H1, H2 barcode equality over Q: TRUE")
    print(f"    H0 deaths < 1 (exact d^2): {[str(x) for x in h0_lt1]}")
    print(f"    H0 deaths == 1: {sum(1 for _, d in b_tref[0] if d == Fraction(1))} bars; essential: 1 bar (0, inf)")
    print(f"    H1 = {b_tref[1]} (empty in BOTH chains)")
    print(f"    H2 = {b_tref[2]} (empty in BOTH chains)")
    print(f"  S^2 closures (200 Fibonacci dirs):")
    print(f"    gamma_tref   (3_1): {at_counts[3]}/200 (100.0%) |Delta(-1)|=3, V(t)={dict(tref_jones_top)}")
    print(f"    gamma_unknot (0_1): {au_counts[1]}/200 (100.0%) |Delta(-1)|=1, V(t)={dict(V_unknot)}")
    print("  [PASS] Theorem 2 verified!\n")

if __name__ == "__main__":
    verify_theorem1()
    verify_theorem2()
    print("ALL CHECKS PASSED (THEOREM 1 + THEOREM 2)!")
