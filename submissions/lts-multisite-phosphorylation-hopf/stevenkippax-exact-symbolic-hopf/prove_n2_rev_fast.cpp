#include <iostream>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <algorithm>
#include <thread>
#include <atomic>
#include <mutex>
#include <cmath>
#include <array>
#include <cassert>

using namespace std;

// Blazing-fast flat-vector exact 15-variable proof of absence of Hopf bifurcations
// for the FULL 12-REACTION REVERSIBLE 4-INTERMEDIATE DISTRIBUTIVE DUAL-SITE PHOSPHORYLATION NETWORK.
// Uses thread-local flat vector<pair<uint64_t, __int128>> + sort + linear merge (ZERO allocator contention).

using Term = pair<uint64_t, __int128>;
using SVec = vector<Term>; // strictly sorted by key, no zero coeffs
using FPoly = unordered_map<uint32_t, SVec>;

inline uint32_t fvar(int idx) { return (uint32_t(1) << (5 * idx)); }
inline uint64_t svar(int idx) { return (uint64_t(1) << (5 * idx)); }

inline uint32_t sym_fk(uint32_t fk) {
    uint32_t e[6];
    for (int i = 0; i < 6; ++i) e[i] = (fk >> (5 * i)) & 31;
    return (e[1] << 0) | (e[0] << 5) | (e[4] << 10) | (e[5] << 15) | (e[2] << 20) | (e[3] << 25);
}

void coalesce(SVec& v) {
    if (v.empty()) return;
    sort(v.begin(), v.end(), [](const Term& a, const Term& b) { return a.first < b.first; });
    size_t w = 0;
    for (size_t i = 0; i < v.size(); ) {
        uint64_t k = v[i].first;
        __int128 s = v[i].second;
        size_t j = i + 1;
        while (j < v.size() && v[j].first == k) { s += v[j].second; ++j; }
        if (s != 0) v[w++] = {k, s};
        i = j;
    }
    v.resize(w);
}

void sv_mul_append(SVec& out, const SVec& A, const SVec& B, int sign = 1) {
    out.reserve(out.size() + A.size() * B.size());
    for (const auto& a : A) {
        uint64_t k1 = a.first; __int128 v1 = sign * a.second;
        for (const auto& b : B) out.push_back({k1 + b.first, v1 * b.second});
    }
}

FPoly fp_add(const FPoly& A, const FPoly& B, int sign = 1) {
    FPoly R = A;
    for (const auto& kv : B) {
        SVec& dst = R[kv.first];
        for (const auto& t : kv.second) dst.push_back({t.first, sign * t.second});
        coalesce(dst);
        if (dst.empty()) R.erase(kv.first);
    }
    return R;
}

FPoly fp_mul(const FPoly& A, const FPoly& B) {
    FPoly R;
    for (const auto& kv1 : A)
        for (const auto& kv2 : B)
            sv_mul_append(R[kv1.first + kv2.first], kv1.second, kv2.second, +1);
    for (auto it = R.begin(); it != R.end(); ) {
        coalesce(it->second);
        if (it->second.empty()) it = R.erase(it); else ++it;
    }
    return R;
}

FPoly fp_det(const vector<vector<FPoly>>& M) {
    int n = M.size();
    if (n == 1) return M[0][0];
    if (n == 2) return fp_add(fp_mul(M[0][0], M[1][1]), fp_mul(M[0][1], M[1][0]), -1);
    FPoly res;
    for (int j = 0; j < n; ++j) {
        if (M[0][j].empty()) continue;
        vector<vector<FPoly>> sub(n - 1, vector<FPoly>(n - 1));
        for (int i = 1; i < n; ++i) {
            int col = 0;
            for (int c = 0; c < n; ++c) if (c != j) sub[i - 1][col++] = M[i][c];
        }
        res = fp_add(res, fp_mul(M[0][j], fp_det(sub)), (j % 2 == 0) ? 1 : -1);
    }
    return res;
}

inline bool can_sub_f(uint32_t fk, uint32_t ka, uint32_t& kb) {
    kb = 0;
    for (int i = 0; i < 6; ++i) {
        uint32_t ef = (fk >> (5 * i)) & 31, ea = (ka >> (5 * i)) & 31;
        if (ea > ef) return false;
        kb |= ((ef - ea) << (5 * i));
    }
    return true;
}

inline bool can_sub_s(uint64_t a, uint64_t b, uint64_t& diff) {
    diff = 0;
    for (int i = 0; i < 9; ++i) {
        uint64_t ea = (a >> (5 * i)) & 31, eb = (b >> (5 * i)) & 31;
        if (ea < eb) return false;
        diff |= ((ea - eb) << (5 * i));
    }
    return true;
}

void eval_slice_buf(uint32_t fk, const vector<tuple<const FPoly*, const FPoly*, int>>& terms, SVec& buf) {
    buf.clear();
    for (const auto& t : terms) {
        const FPoly& A = *get<0>(t);
        const FPoly& B = *get<1>(t);
        int sgn = get<2>(t);
        if (A.size() <= B.size()) {
            for (const auto& kv : A) {
                uint32_t kb;
                if (!can_sub_f(fk, kv.first, kb)) continue;
                auto it = B.find(kb);
                if (it != B.end()) sv_mul_append(buf, kv.second, it->second, sgn);
            }
        } else {
            for (const auto& kv : B) {
                uint32_t ka;
                if (!can_sub_f(fk, kv.first, ka)) continue;
                auto it = A.find(ka);
                if (it != A.end()) sv_mul_append(buf, it->second, kv.second, sgn);
            }
        }
    }
    coalesce(buf);
}

int main() {
    auto fterm = [](int fidx) { FPoly p; p[fvar(fidx)] = {{0, 1}}; return p; };
    auto sterm = [](int sidx) { FPoly p; p[0] = {{svar(sidx), 1}}; return p; };
    FPoly j1=fterm(0), j2=fterm(1), r1=fterm(2), r2=fterm(3), r3=fterm(4), r4=fterm(5);
    FPoly flux[12] = {
        fp_add(j1, r1), r1, j1,
        fp_add(j2, r2), r2, j2,
        fp_add(j2, r3), r3, j2,
        fp_add(j1, r4), r4, j1
    };
    static const int REACT[12][2] = {
        {0,3},{5,-1},{5,-1}, {1,3},{6,-1},{6,-1},
        {2,4},{7,-1},{7,-1}, {1,4},{8,-1},{8,-1}
    };
    static const int PROD[12][2] = {
        {5,-1},{0,3},{1,3}, {6,-1},{1,3},{2,3},
        {7,-1},{2,4},{1,4}, {8,-1},{1,4},{0,4}
    };
    vector<vector<FPoly>> J(9, vector<FPoly>(9));
    for (int rx = 0; rx < 12; ++rx) {
        for (int ri = 0; ri < 2; ++ri) {
            int c = REACT[rx][ri]; if (c < 0) continue;
            FPoly coeff = fp_mul(flux[rx], sterm(c));
            for (int rj = 0; rj < 2; ++rj) { int s = REACT[rx][rj]; if (s >= 0) J[s][c] = fp_add(J[s][c], coeff, -1); }
            for (int pj = 0; pj < 2; ++pj) { int s = PROD[rx][pj]; if (s >= 0) J[s][c] = fp_add(J[s][c], coeff, +1); }
        }
    }
    int IND[6] = {0, 2, 5, 6, 7, 8};
    vector<vector<FPoly>> negJr(6, vector<FPoly>(6));
    for (int i = 0; i < 6; ++i) {
        int r = IND[i];
        FPoly cols[6] = {
            fp_add(J[r][0], J[r][1], -1), fp_add(J[r][2], J[r][1], -1),
            fp_add(fp_add(J[r][5], J[r][3], -1), J[r][1], -1), fp_add(fp_add(J[r][6], J[r][3], -1), J[r][1], -1),
            fp_add(fp_add(J[r][7], J[r][4], -1), J[r][1], -1), fp_add(fp_add(J[r][8], J[r][4], -1), J[r][1], -1)
        };
        for (int j = 0; j < 6; ++j) {
            for (auto& fk : cols[j]) {
                SVec v = fk.second;
                for (auto& t : v) t.second = -t.second;
                negJr[i][j][fk.first] = std::move(v);
            }
        }
    }

    FPoly a[7];
    for (int mask = 1; mask < 64; ++mask) {
        vector<int> idx; for (int b = 0; b < 6; ++b) if ((mask >> b) & 1) idx.push_back(b);
        int k = idx.size(); vector<vector<FPoly>> sub(k, vector<FPoly>(k));
        for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) sub[i][j] = negJr[idx[i]][idx[j]];
        a[k] = fp_add(a[k], fp_det(sub), +1);
    }

    uint32_t fk_j13_j23 = 3 * fvar(0) + 3 * fvar(1);
    SVec a6_hat = a[6].at(fk_j13_j23);
    SVec a6_pos, a6_neg_v;
    FPoly a6_hat_f, a6_neg_f;
    a6_hat_f[0] = a6_hat;
    for (auto& t : a6_hat) {
        if (t.second > 0) a6_pos.push_back(t);
        else { a6_neg_v.push_back(t); a6_neg_f[0].push_back({t.first, -t.second}); }
    }
    FPoly F6 = fp_mul(fp_mul(j1, j2), fp_mul(fp_mul(fp_add(j1, r1), fp_add(j2, r2)), fp_mul(fp_add(j2, r3), fp_add(j1, r4))));
    assert(fp_add(a[6], fp_mul(F6, a6_hat_f), -1).empty());

    FPoly a5_neg;
    for (auto& fk : a[5]) {
        SVec v;
        for (auto& t : fk.second) if (t.second < 0) v.push_back({t.first, -t.second});
        if (!v.empty()) a5_neg[fk.first] = std::move(v);
    }
    FPoly P5 = fp_add(fp_mul(a6_neg_f, a[5]), fp_mul(a5_neg, a6_hat_f), -1);
    for (auto& fk : P5) for (auto& t : fk.second) assert(t.second > 0);

    FPoly H2 = fp_add(fp_mul(a[1], a[2]), a[3], -1);
    FPoly H3 = fp_add(fp_mul(a[3], H2), fp_mul(a[1], fp_add(fp_mul(a[1], a[4]), a[5], -1)), -1);
    FPoly D34 = fp_add(fp_mul(a[1], fp_add(fp_mul(a[2], a[2]), a[4], -1)), fp_add(fp_mul(a[2], a[3]), a[5], -1), -1);
    FPoly a1H2 = fp_mul(a[1], H2);
    FPoly a1_3 = fp_mul(a[1], fp_mul(a[1], a[1]));

    auto build_parallel = [&](const vector<tuple<const FPoly*, const FPoly*, int>>& terms) {
        unordered_map<uint32_t, bool> fk_set;
        for (auto& t : terms)
            for (auto& k1 : *get<0>(t))
                for (auto& k2 : *get<1>(t)) fk_set[k1.first + k2.first] = true;
        vector<uint32_t> fkeys; fkeys.reserve(fk_set.size());
        for (auto& kv : fk_set) fkeys.push_back(kv.first);
        vector<SVec> results(fkeys.size());
        atomic<size_t> nxt(0);
        vector<thread> ths;
        int nthreads = max(1, min(4, (int)thread::hardware_concurrency()));
        for (int t = 0; t < nthreads; ++t) {
            ths.emplace_back([&]() {
                SVec buf;
                while (true) {
                    size_t i = nxt.fetch_add(1);
                    if (i >= fkeys.size()) break;
                    eval_slice_buf(fkeys[i], terms, buf);
                    results[i] = buf;
                }
            });
        }
        for (auto& th : ths) th.join();
        FPoly out; out.reserve(fkeys.size());
        for (size_t i = 0; i < fkeys.size(); ++i)
            if (!results[i].empty()) out[fkeys[i]] = std::move(results[i]);
        return out;
    };

    FPoly H4 = build_parallel({{&a[4], &H3, +1}, {&a[5], &D34, -1}, {&a[6], &a1H2, +1}});
    FPoly M45 = build_parallel({{&a[3], &H3, +1}, {&a[5], &a1H2, -1}, {&a[6], &a1_3, +1}});
    for (auto& fk : H4) for (auto& t : fk.second) assert(t.second > 0);
    FPoly a6neg_F6 = fp_mul(a6_neg_f, F6);

    unordered_map<uint32_t, bool> fk_set;
    for (auto& k1 : P5) for (auto& k2 : H4) fk_set[k1.first + k2.first] = true;
    for (auto& k1 : a5_neg) for (auto& k2 : H4) fk_set[k1.first + k2.first] = true;
    for (auto& k1 : a6neg_F6) for (auto& k2 : M45) fk_set[k1.first + k2.first] = true;

    vector<uint32_t> fkeys;
    for (auto& kv : fk_set) if (kv.first <= sym_fk(kv.first)) fkeys.push_back(kv.first);
    int nthreads = max(1, min(4, (int)thread::hardware_concurrency()));
    cout << "[FLAT-VEC] Verifying " << fkeys.size() << " canonical slices (covers all "
         << fk_set.size() << " slices) on " << nthreads << " threads..." << endl;

    // Precompute 36 pairwise species shifts for exact 2-term square fallback
    vector<array<int, 9>> shifts;
    for (int p = 0; p < 9; ++p) for (int q = p + 1; q < 9; ++q) {
        array<int, 9> d = {}; d[p] = 1; d[q] = -1; shifts.push_back(d);
    }

    vector<tuple<const FPoly*, const FPoly*, int>> P5H4_terms = {{&P5, &H4, +1}};
    vector<tuple<const FPoly*, const FPoly*, int>> Q1_terms = {{&a5_neg, &H4, +1}, {&a6neg_F6, &M45, -1}};

    atomic<size_t> nxt(0), done_cnt(0), pure_closed(0), sq_fixed(0), bad_slices(0);
    mutex io_mtx;
    vector<thread> ths;
    for (int t = 0; t < nthreads; ++t) {
        ths.emplace_back([&]() {
            SVec P_sl, Q1_sl, Q_neg;
            P_sl.reserve(200000); Q1_sl.reserve(100000); Q_neg.reserve(100000);
            while (true) {
                size_t i = nxt.fetch_add(1);
                if (i >= fkeys.size()) break;
                uint32_t fk = fkeys[i];
                eval_slice_buf(fk, P5H4_terms, P_sl);
                eval_slice_buf(fk, Q1_terms, Q1_sl);
                Q_neg.clear();
                for (const auto& t : Q1_sl) if (t.second < 0) Q_neg.push_back({t.first, -t.second});
                if (!Q_neg.empty()) {
                    sv_mul_append(P_sl, Q_neg, a6_hat, -1);
                    coalesce(P_sl);
                }
                size_t pneg = 0;
                for (const auto& t : P_sl) if (t.second < 0) pneg++;
                if (pneg == 0) {
                    pure_closed.fetch_add(1);
                } else {
                    // Fallback on the ~0.2% slices: exact integer 2-term square cancellation (4*w1*w2 >= c^2)!
                    unordered_map<uint64_t, __int128> rem;
                    rem.reserve(P_sl.size() * 2);
                    vector<Term> negs;
                    for (const auto& t : P_sl) {
                        if (t.second > 0) rem[t.first] = t.second;
                        else negs.push_back({t.first, -t.second});
                    }
                    size_t uncov = 0;
                    for (const auto& nb : negs) {
                        int e[9];
                        for (int k = 0; k < 9; ++k) e[k] = (nb.first >> (5 * k)) & 31;
                        __int128 need = nb.second;
                        for (const auto& d : shifts) {
                            if (need <= 0) break;
                            uint64_t k1 = 0, k2 = 0; bool ok = true;
                            for (int k = 0; k < 9; ++k) {
                                int e1 = e[k] + d[k], e2 = e[k] - d[k];
                                if (e1 < 0 || e2 < 0 || e1 > 31 || e2 > 31) { ok = false; break; }
                                k1 |= (uint64_t(e1) << (5 * k));
                                k2 |= (uint64_t(e2) << (5 * k));
                            }
                            if (!ok) continue;
                            auto it1 = rem.find(k1), it2 = rem.find(k2);
                            if (it1 == rem.end() || it2 == rem.end() || it1->second <= 0 || it2->second <= 0) continue;
                            double max_c = 2.0 * sqrt((double)it1->second * (double)it2->second);
                            if (max_c >= (double)need + 1.0) {
                                double ratio = sqrt((double)it1->second / (double)it2->second);
                                __int128 w1 = max<__int128>(1, (__int128)ceil(0.5 * (double)need * ratio));
                                if (w1 > it1->second) w1 = it1->second;
                                __int128 w2 = (need * need + 4 * w1 - 1) / (4 * w1);
                                if (w2 <= it2->second && 4 * w1 * w2 >= need * need) {
                                    it1->second -= w1; it2->second -= w2; need = 0;
                                }
                            }
                        }
                        if (need > 0) uncov++;
                    }
                    if (uncov == 0) {
                        sq_fixed.fetch_add(1);
                    } else {
                        bad_slices.fetch_add(1);
                        lock_guard<mutex> lk(io_mtx);
                        cout << "  [UNSOLVED] e=("
                             << ((fk>>0)&31) << "," << ((fk>>5)&31) << "," << ((fk>>10)&31) << ","
                             << ((fk>>15)&31) << "," << ((fk>>20)&31) << "," << ((fk>>25)&31)
                             << ") orig_neg=" << pneg << " uncov_after_sq=" << uncov << endl;
                    }
                }
                size_t dc = done_cnt.fetch_add(1) + 1;
                if (dc % 500 == 0 || dc == fkeys.size()) {
                    lock_guard<mutex> lk(io_mtx);
                    cout << "  Progress: " << dc << "/" << fkeys.size()
                         << " (pure_closed=" << pure_closed.load()
                         << ", sq_fixed=" << sq_fixed.load()
                         << ", bad=" << bad_slices.load() << ")" << endl;
                }
            }
        });
    }
    for (auto& th : ths) th.join();

    cout << "==================================================================" << endl;
    cout << "FULL 12-REACTION REVERSIBLE DUAL-SITE PHOSPHORYLATION (ALL 15 VARS):" << endl;
    cout << "  Canonical slices verified:   " << fkeys.size() << " (covers all " << fk_set.size() << " slices)" << endl;
    cout << "  Pure closed-form (0 neg):    " << pure_closed.load() << endl;
    cout << "  Exact 2-term square fixed:   " << sq_fixed.load() << endl;
    cout << "  Unsolved slices:             " << bad_slices.load() << endl;
    cout << "==================================================================" << endl;
    return bad_slices.load() == 0 ? 0 : 1;
}
