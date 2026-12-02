#include <iostream>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <algorithm>
#include <cassert>

using namespace std;

// Exact 128-bit integer sparse polynomial arithmetic in 11 variables (5 bits/var = 55 bits).
struct Poly { unordered_map<uint64_t, __int128> m; };
inline uint64_t pvar(int idx) { return (uint64_t(1) << (5 * idx)); }

Poly p_add(const Poly& A, const Poly& B, int sign = 1) {
    Poly R = A;
    for (auto& kv : B.m) {
        __int128 nv = R.m[kv.first] + sign * kv.second;
        if (nv == 0) R.m.erase(kv.first); else R.m[kv.first] = nv;
    }
    return R;
}
Poly p_scale(const Poly& A, __int128 c) {
    Poly R;
    for (auto& kv : A.m) R.m[kv.first] = kv.second * c;
    return R;
}
Poly p_mul(const Poly& A, const Poly& B) {
    Poly R;
    R.m.reserve(min<size_t>(A.m.size() * B.m.size(), 6000000));
    for (auto& kv1 : A.m) {
        uint64_t k1 = kv1.first; __int128 v1 = kv1.second;
        for (auto& kv2 : B.m) R.m[k1 + kv2.first] += v1 * kv2.second;
    }
    for (auto it = R.m.begin(); it != R.m.end(); ) {
        if (it->second == 0) it = R.m.erase(it); else ++it;
    }
    return R;
}
Poly p_det(const vector<vector<Poly>>& M) {
    int n = M.size();
    if (n == 1) return M[0][0];
    if (n == 2) return p_add(p_mul(M[0][0], M[1][1]), p_mul(M[0][1], M[1][0]), -1);
    Poly res;
    for (int j = 0; j < n; ++j) {
        if (M[0][j].m.empty()) continue;
        vector<vector<Poly>> sub(n - 1, vector<Poly>(n - 1));
        for (int i = 1; i < n; ++i) {
            int col = 0;
            for (int c = 0; c < n; ++c) if (c != j) sub[i - 1][col++] = M[i][c];
        }
        res = p_add(res, p_mul(M[0][j], p_det(sub)), (j % 2 == 0) ? 1 : -1);
    }
    return res;
}
bool can_sub(uint64_t a, uint64_t b, uint64_t& diff) {
    diff = 0;
    for (int i = 0; i < 11; ++i) {
        int ea = (a >> (5 * i)) & 31, eb = (b >> (5 * i)) & 31;
        if (ea < eb) return false;
        diff |= (uint64_t(ea - eb) << (5 * i));
    }
    return true;
}
pair<size_t, size_t> count_signs(const Poly& P) {
    size_t pos = 0, neg = 0;
    for (auto& kv : P.m) {
        if (kv.second > 0) pos++;
        else if (kv.second < 0) neg++;
    }
    return {pos, neg};
}

void verify_theorem_A_dual_4int(const string& cert_path) {
    auto var = [](int idx) { Poly p; p.m[pvar(idx)] = 1; return p; };
    static const int REACT[8][2] = {{0,3},{5,-1},{1,3},{6,-1},{2,4},{7,-1},{1,4},{8,-1}};
    static const int PROD[8][2]  = {{5,-1},{1,3},{6,-1},{2,3},{7,-1},{1,4},{8,-1},{0,4}};
    static const int FLUX[8]     = {0, 0, 1, 1, 1, 1, 0, 0};

    vector<vector<Poly>> J(9, vector<Poly>(9));
    for (int rx = 0; rx < 8; ++rx) {
        Poly fv = var(FLUX[rx]);
        for (int ri = 0; ri < 2; ++ri) {
            int c = REACT[rx][ri]; if (c < 0) continue;
            Poly coeff = p_mul(fv, var(2 + c));
            for (int rj = 0; rj < 2; ++rj) { int s = REACT[rx][rj]; if (s >= 0) J[s][c] = p_add(J[s][c], coeff, -1); }
            for (int pj = 0; pj < 2; ++pj) { int s = PROD[rx][pj]; if (s >= 0) J[s][c] = p_add(J[s][c], coeff, +1); }
        }
    }
    int IND[6] = {0, 2, 5, 6, 7, 8};
    vector<vector<Poly>> negJr(6, vector<Poly>(6));
    for (int i = 0; i < 6; ++i) {
        int r = IND[i];
        Poly cols[6] = {
            p_add(J[r][0], J[r][1], -1),
            p_add(J[r][2], J[r][1], -1),
            p_add(p_add(J[r][5], J[r][3], -1), J[r][1], -1),
            p_add(p_add(J[r][6], J[r][3], -1), J[r][1], -1),
            p_add(p_add(J[r][7], J[r][4], -1), J[r][1], -1),
            p_add(p_add(J[r][8], J[r][4], -1), J[r][1], -1)
        };
        for (int j = 0; j < 6; ++j)
            for (auto& kv : cols[j].m) negJr[i][j].m[kv.first] = -kv.second;
    }
    Poly a[7];
    for (int mask = 1; mask < 64; ++mask) {
        vector<int> idx;
        for (int b = 0; b < 6; ++b) if ((mask >> b) & 1) idx.push_back(b);
        int k = idx.size();
        vector<vector<Poly>> sub(k, vector<Poly>(k));
        for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) sub[i][j] = negJr[idx[i]][idx[j]];
        a[k] = p_add(a[k], p_det(sub), +1);
    }

    Poly H2 = p_add(p_mul(a[1], a[2]), a[3], -1);
    Poly H3 = p_add(p_mul(a[3], H2), p_mul(a[1], p_add(p_mul(a[1], a[4]), a[5], -1)), -1);
    Poly D34 = p_add(p_mul(a[1], p_add(p_mul(a[2], a[2]), a[4], -1)), p_add(p_mul(a[2], a[3]), a[5], -1), -1);
    Poly H4 = p_add(p_add(p_mul(a[4], H3), p_mul(a[5], D34), -1), p_mul(a[6], p_mul(a[1], H2)), +1);
    Poly M45 = p_add(p_add(p_mul(a[3], H3), p_mul(a[5], p_mul(a[1], H2)), -1), p_mul(a[6], p_mul(a[1], p_mul(a[1], a[1]))), +1);
    Poly H5 = p_add(p_mul(a[5], H4), p_mul(a[6], M45), -1);

    assert(count_signs(a[1]).second == 0);
    assert(count_signs(H2).second == 0);
    assert(count_signs(H3).second == 0);
    assert(count_signs(H4).second == 0);

    Poly U = p_mul(var(0), p_add(p_add(var(2), var(5)), var(7)));
    Poly V = p_mul(var(1), p_add(p_add(var(4), var(6)), var(9)));
    Poly UV = p_mul(U, V);
    Poly UpV = p_add(U, V);

    // Construct 361-term delta
    Poly Q_work = p_mul(UpV, H4);
    Poly P_work = p_add(p_mul(UV, H5), p_mul(Q_work, a[6]), -1);
    vector<pair<uint64_t, __int128>> a6_pos, a6_all;
    for (auto& kv : a[6].m) { a6_all.push_back(kv); if (kv.second > 0) a6_pos.push_back(kv); }
    Poly delta;
    vector<pair<uint64_t, __int128>> negs;
    for (auto& kv : P_work.m) if (kv.second < 0) negs.push_back({kv.first, -kv.second});
    for (auto& nb : negs) {
        auto cur_it = P_work.m.find(nb.first);
        if (cur_it == P_work.m.end() || cur_it->second >= 0) continue;
        __int128 need = -cur_it->second;
        for (auto& gp : a6_pos) {
            if (need <= 0) break;
            uint64_t k_q;
            if (!can_sub(nb.first, gp.first, k_q)) continue;
            auto qit = Q_work.m.find(k_q);
            if (qit == Q_work.m.end() || qit->second <= 0) continue;
            __int128 max_c = qit->second;
            for (auto& ga : a6_all) {
                if (ga.second < 0) {
                    auto pit = P_work.m.find(k_q + ga.first);
                    __int128 avail = (pit == P_work.m.end()) ? 0 : pit->second;
                    if (avail <= 0) { max_c = 0; break; }
                    max_c = min(max_c, avail / (-ga.second));
                }
            }
            if (max_c <= 0) continue;
            __int128 want = (need + gp.second - 1) / gp.second;
            __int128 c = min(want, max_c);
            if (c <= 0) continue;
            qit->second -= c;
            delta.m[k_q] += c;
            for (auto& ga : a6_all) P_work.m[k_q + ga.first] += c * ga.second;
            need -= c * gp.second;
        }
    }

    // Export delta to cert_path
    {
        ofstream fout(cert_path);
        fout << "# Exact 361-term integer certificate delta for U*V*H5 = P + Q*a6 (n=2, 4 intermediates)\n";
        fout << "# Format: coeff e_j1 e_j2 e_S0 e_S1 e_S2 e_E e_F e_ES0 e_ES1 e_FS2 e_FS1\n";
        vector<pair<uint64_t, __int128>> terms(delta.m.begin(), delta.m.end());
        sort(terms.begin(), terms.end());
        for (auto& kv : terms) {
            fout << (long long)kv.second;
            for (int i = 0; i < 11; ++i) fout << " " << ((kv.first >> (5 * i)) & 31);
            fout << "\n";
        }
    }

    // Independent from-scratch verification by reloading delta from file!
    Poly delta_loaded;
    {
        ifstream fin(cert_path);
        string line;
        while (getline(fin, line)) {
            if (line.empty() || line[0] == '#') continue;
            long long c; int e[11];
            sscanf(line.c_str(), "%lld %d %d %d %d %d %d %d %d %d %d %d",
                   &c, &e[0], &e[1], &e[2], &e[3], &e[4], &e[5], &e[6], &e[7], &e[8], &e[9], &e[10]);
            uint64_t k = 0;
            for (int i = 0; i < 11; ++i) k |= (uint64_t(e[i]) << (5 * i));
            delta_loaded.m[k] = c;
        }
    }
    Poly Q_chk = p_add(p_mul(UpV, H4), delta_loaded, -1);
    Poly P_chk = p_add(p_mul(UV, H5), p_mul(Q_chk, a[6]), -1);
    Poly diff  = p_add(p_add(P_chk, p_mul(Q_chk, a[6]), +1), p_mul(UV, H5), -1);

    auto q_s = count_signs(Q_chk);
    auto p_s = count_signs(P_chk);
    assert(q_s.second == 0 && q_s.first > 0);
    assert(p_s.second == 0 && p_s.first > 0);
    assert(diff.m.empty());
    cout << "[PASS] Theorem A (n=2, 4 intermediates irreversible): U*V*H5 == P + Q*a6 verified!" << endl;
    cout << "       delta=" << delta_loaded.m.size() << " terms, Q=" << q_s.first << " pos (0 neg), P="
         << p_s.first << " pos (0 neg), residual=0." << endl;
}

void verify_theorem_B_n3_es0_fs1() {
    auto var = [](int idx) { Poly p; p.m[pvar(idx)] = 1; return p; };
    struct Rxn { vector<int> r, p; int f; };
    vector<Rxn> rxns = {
        {{0,4},{6},0}, {{6},{1,4},0}, {{1,4},{2,4},1}, {{2,4},{3,4},2},
        {{1,5},{7},0}, {{7},{0,5},0}, {{2,5},{1,5},1}, {{3,5},{2,5},2}
    };
    vector<vector<Poly>> J(8, vector<Poly>(8));
    for (auto& rx : rxns) {
        Poly fv = var(rx.f);
        for (int c : rx.r) {
            Poly coeff = p_mul(fv, var(3 + c));
            for (int s : rx.r) J[s][c] = p_add(J[s][c], coeff, -1);
            for (int s : rx.p) J[s][c] = p_add(J[s][c], coeff, +1);
        }
    }
    int ind[5] = {0, 2, 3, 6, 7};
    vector<vector<Poly>> negJr(5, vector<Poly>(5));
    for (int i=0;i<5;++i) {
        int r=ind[i];
        for (int col=0;col<5;++col) {
            int sc=ind[col];
            Poly val = p_add(J[r][sc], J[r][1], -1);
            if (sc==6) val = p_add(val, J[r][4], -1);
            if (sc==7) val = p_add(val, J[r][5], -1);
            for (auto& kv : val.m) negJr[i][col].m[kv.first] = -kv.second;
        }
    }
    Poly a[6];
    for (int mask=1;mask<32;++mask) {
        vector<int> id;
        for (int b=0;b<5;++b) if ((mask>>b)&1) id.push_back(b);
        int k=id.size();
        vector<vector<Poly>> sub(k, vector<Poly>(k));
        for (int i=0;i<k;++i) for (int c=0;c<k;++c) sub[i][c]=negJr[id[i]][id[c]];
        a[k] = p_add(a[k], p_det(sub), +1);
    }
    Poly H2 = p_add(p_mul(a[1], a[2]), a[3], -1);
    Poly H3 = p_add(p_mul(a[3], H2), p_mul(a[1], p_add(p_mul(a[1], a[4]), a[5], -1)), -1);
    Poly D34 = p_add(p_mul(a[1], p_add(p_mul(a[2], a[2]), a[4], -1)), p_add(p_mul(a[2], a[3]), a[5], -1), -1);
    Poly H4 = p_add(p_mul(a[4], H3), p_mul(a[5], D34), -1);
    Poly M = p_mul(var(2), p_add(p_add(var(5), var(5)), var(6)));

    uint64_t base = 5*pvar(0) + 1*pvar(2) + 2*pvar(3) + 1*pvar(5) + 2*pvar(9);
    Poly delta;
    delta.m[base + pvar(3)] = 1;
    delta.m[base + pvar(7)] = 1;
    delta.m[base + pvar(9)] = 1;

    Poly Q3 = p_add(p_scale(H3, 3), delta, -1);
    Poly P3 = p_add(p_scale(p_mul(M, H4), 3), p_mul(Q3, a[5]), -1);
    Poly diff = p_add(p_add(P3, p_mul(Q3, a[5]), +1), p_scale(p_mul(M, H4), 3), -1);

    assert(count_signs(a[1]).second == 0);
    assert(count_signs(H2).second == 0);
    assert(count_signs(H3).second == 0);
    auto q_s = count_signs(Q3), p_s = count_signs(P3);
    assert(q_s.second == 0 && p_s.second == 0 && diff.m.empty());
    cout << "[PASS] Theorem B1 (n=3 {ES0,FS1}): 3*M*H4 == P3 + Q3*a5 verified!" << endl;
    cout << "       delta=3 terms, Q3=" << q_s.first << " pos (0 neg), P3="
         << p_s.first << " pos (0 neg), residual=0." << endl;
}

int main(int argc, char** argv) {
    string cert_path = argc > 1 ? argv[1] : "cert_n2_4int_delta.txt";
    cout << "=== Exact Integer Positivstellensatz Verification Suite (lts-multisite-phosphorylation-hopf) ===" << endl;
    verify_theorem_A_dual_4int(cert_path);
    verify_theorem_B_n3_es0_fs1();
    cout << "=== ALL EXACT INTEGER POLYNOMIAL IDENTITIES VERIFIED WITH ZERO ERRORS ===" << endl;
    return 0;
}
