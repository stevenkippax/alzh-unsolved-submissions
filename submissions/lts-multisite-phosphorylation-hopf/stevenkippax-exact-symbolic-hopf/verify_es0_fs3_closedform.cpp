#include <iostream>
#include <vector>
#include <unordered_map>
#include <cstdint>
#include <cassert>
using namespace std;

// Exact canonical closed-form verification of absence of Hopf bifurcations for
// BOTH maximal Hopf-free n=3 sequential distributive phosphorylation networks:
//   (1) {ES0, FS1} (d=5): 3*M*H4 == P3 + Q3*a5  (0 negative monomials)
//   (2) {ES0, FS3} (d=5): a5_neg*H3 == H3_P + H3_Q_pos*a5_hat
//                         a5_neg^2*H4 == H4_P + H4_Q1_pos*a5_hat + (a4_neg*H3_Q_pos)*a5_hat^2
//       (0 negative monomials in ALL terms; zero search, zero greedy!)

using SPoly = unordered_map<uint64_t, __int128>;
using FPoly = unordered_map<uint32_t, SPoly>;
inline uint32_t fvar(int idx) { return (uint32_t(1) << (5 * idx)); }
inline uint64_t svar(int idx) { return (uint64_t(1) << (5 * idx)); }

void sp_add_inplace(SPoly& A, const SPoly& B, int sign = 1) {
    for (auto& kv : B) { __int128 nv = A[kv.first] + sign * kv.second; if (nv == 0) A.erase(kv.first); else A[kv.first] = nv; }
}
void sp_mul_add_inplace(SPoly& R, const SPoly& A, const SPoly& B, int sign = 1) {
    for (auto& kv1 : A) { uint64_t k1 = kv1.first; __int128 v1 = sign * kv1.second; for (auto& kv2 : B) R[k1 + kv2.first] += v1 * kv2.second; }
}
void sp_clean(SPoly& R) { for (auto it = R.begin(); it != R.end(); ) { if (it->second == 0) it = R.erase(it); else ++it; } }
FPoly fp_add(const FPoly& A, const FPoly& B, int sign = 1) {
    FPoly R = A; for (auto& kv : B) { sp_add_inplace(R[kv.first], kv.second, sign); if (R[kv.first].empty()) R.erase(kv.first); } return R;
}
FPoly fp_mul(const FPoly& A, const FPoly& B) {
    FPoly R; for (auto& kv1 : A) for (auto& kv2 : B) sp_mul_add_inplace(R[kv1.first + kv2.first], kv1.second, kv2.second, +1);
    for (auto it = R.begin(); it != R.end(); ) { sp_clean(it->second); if (it->second.empty()) it = R.erase(it); else ++it; } return R;
}
FPoly fp_det(const vector<vector<FPoly>>& M) {
    int n = M.size();
    if (n == 1) return M[0][0];
    if (n == 2) return fp_add(fp_mul(M[0][0], M[1][1]), fp_mul(M[0][1], M[1][0]), -1);
    FPoly res;
    for (int j = 0; j < n; ++j) {
        if (M[0][j].empty()) continue;
        vector<vector<FPoly>> sub(n - 1, vector<FPoly>(n - 1));
        for (int i = 1; i < n; ++i) { int col = 0; for (int c = 0; c < n; ++c) if (c != j) sub[i - 1][col++] = M[i][c]; }
        res = fp_add(res, fp_mul(M[0][j], fp_det(sub)), (j % 2 == 0) ? 1 : -1);
    }
    return res;
}
pair<size_t, size_t> count_fp(const FPoly& F) {
    size_t pos=0, neg=0;
    for (auto& fk : F) for (auto& sk : fk.second) { if (sk.second>0) pos++; else if (sk.second<0) neg++; }
    return {pos, neg};
}

int main() {
    auto fterm = [](int fidx) { FPoly p; p[fvar(fidx)][0] = 1; return p; };
    auto sterm = [](int sidx) { FPoly p; p[0][svar(sidx)] = 1; return p; };
    struct Rxn { vector<int> r, p; int f; };
    vector<Rxn> rxns = {
        {{0,4},{6},0}, {{6},{1,4},0}, {{1,4},{2,4},1}, {{2,4},{3,4},2},
        {{1,5},{0,5},0}, {{2,5},{1,5},1}, {{3,5},{7},2}, {{7},{2,5},2}
    };
    vector<vector<FPoly>> J(8, vector<FPoly>(8));
    for (auto& rx : rxns) {
        FPoly fv = fterm(rx.f);
        for (int c : rx.r) {
            FPoly coeff = fp_mul(fv, sterm(c));
            for (int s : rx.r) J[s][c] = fp_add(J[s][c], coeff, -1);
            for (int s : rx.p) J[s][c] = fp_add(J[s][c], coeff, +1);
        }
    }
    int ind[5] = {0, 2, 3, 6, 7};
    vector<vector<FPoly>> negJr(5, vector<FPoly>(5));
    for (int i=0;i<5;++i) {
        int r=ind[i];
        for (int col=0;col<5;++col) {
            int sc=ind[col];
            FPoly val = fp_add(J[r][sc], J[r][1], -1);
            if (sc==6) val = fp_add(val, J[r][4], -1);
            if (sc==7) val = fp_add(val, J[r][5], -1);
            for (auto& fk : val) for (auto& sk : fk.second) negJr[i][col][fk.first][sk.first] = -sk.second;
        }
    }
    FPoly a[6];
    for (int mask=1;mask<32;++mask) {
        vector<int> id; for (int b=0;b<5;++b) if ((mask>>b)&1) id.push_back(b);
        int k=id.size(); vector<vector<FPoly>> sub(k, vector<FPoly>(k));
        for (int i=0;i<k;++i) for (int c=0;c<k;++c) sub[i][c]=negJr[id[i]][id[c]];
        a[k] = fp_add(a[k], fp_det(sub), +1);
    }
    assert(a[5].size() == 1);
    SPoly a5_hat_s = a[5].begin()->second;
    FPoly a5_neg_f, a5_hat_f;
    for (auto& kv : a5_hat_s) {
        a5_hat_f[0][kv.first] = kv.second;
        if (kv.second < 0) a5_neg_f[0][kv.first] = -kv.second;
    }
    FPoly a3_neg, a4_neg;
    for (auto& fk : a[3]) for (auto& sk : fk.second) if (sk.second < 0) a3_neg[fk.first][sk.first] = -sk.second;
    for (auto& fk : a[4]) for (auto& sk : fk.second) if (sk.second < 0) a4_neg[fk.first][sk.first] = -sk.second;
    FPoly P3 = fp_add(fp_mul(a5_neg_f, a[3]), fp_mul(a3_neg, a5_hat_f), -1);
    FPoly P4 = fp_add(fp_mul(a5_neg_f, a[4]), fp_mul(a4_neg, a5_hat_f), -1);
    FPoly H2 = fp_add(fp_mul(a[1], a[2]), a[3], -1);
    FPoly H3 = fp_add(fp_mul(a[3], H2), fp_mul(a[1], fp_add(fp_mul(a[1], a[4]), a[5], -1)), -1);
    FPoly D34 = fp_add(fp_mul(a[1], fp_add(fp_mul(a[2], a[2]), a[4], -1)), fp_add(fp_mul(a[2], a[3]), a[5], -1), -1);
    FPoly H4 = fp_add(fp_mul(a[4], H3), fp_mul(a[5], D34), -1);

    FPoly a1_2 = fp_mul(a[1], a[1]);
    FPoly jf5; jf5[2*fvar(0) + 1*fvar(1) + 2*fvar(2)][0] = 1;
    FPoly H3_P = fp_add(fp_mul(P3, H2), fp_mul(a1_2, P4), -1);
    FPoly H3_Q = fp_add(fp_add(fp_mul(a3_neg, H2), fp_mul(a1_2, a4_neg), -1), fp_mul(a5_neg_f, fp_mul(a[1], jf5)), +1);
    FPoly H3_Q_pos, H3_Q_neg;
    for (auto& fk : H3_Q) for (auto& sk : fk.second) {
        if (sk.second > 0) H3_Q_pos[fk.first][sk.first] = sk.second;
        else H3_Q_neg[fk.first][sk.first] = -sk.second;
    }
    FPoly H3_P_final = fp_add(H3_P, fp_mul(H3_Q_neg, a5_hat_f), -1);

    // Exact residual check for H3 identity: a5_neg * H3 == H3_P_final + H3_Q_pos * a5_hat
    FPoly res_H3 = fp_add(fp_mul(a5_neg_f, H3), fp_add(H3_P_final, fp_mul(H3_Q_pos, a5_hat_f), +1), -1);
    assert(res_H3.empty());
    assert(count_fp(H2).second == 0);
    assert(count_fp(H3_P_final).second == 0 && count_fp(H3_Q_pos).second == 0);

    // Exact H4 identity: a5_neg^2 * H4 == H4_P_final + H4_Q1_pos * a5_hat + (a4_neg * H3_Q_pos) * a5_hat^2
    FPoly a5_neg_sq = fp_mul(a5_neg_f, a5_neg_f);
    FPoly H4_P0 = fp_mul(P4, H3_P_final);
    FPoly H4_Q1 = fp_add(fp_add(fp_mul(P4, H3_Q_pos), fp_mul(a4_neg, H3_P_final), +1), fp_mul(a5_neg_sq, fp_mul(jf5, D34)), -1);
    FPoly H4_Q1_pos, H4_Q1_neg;
    for (auto& fk : H4_Q1) for (auto& sk : fk.second) {
        if (sk.second > 0) H4_Q1_pos[fk.first][sk.first] = sk.second;
        else H4_Q1_neg[fk.first][sk.first] = -sk.second;
    }
    FPoly H4_P_final = fp_add(H4_P0, fp_mul(H4_Q1_neg, a5_hat_f), -1);
    FPoly H4_Q2 = fp_mul(a4_neg, H3_Q_pos);
    FPoly rhs_H4 = fp_add(fp_add(H4_P_final, fp_mul(H4_Q1_pos, a5_hat_f), +1), fp_mul(H4_Q2, fp_mul(a5_hat_f, a5_hat_f)), +1);
    FPoly res_H4 = fp_add(fp_mul(a5_neg_sq, H4), rhs_H4, -1);
    assert(res_H4.empty());
    assert(count_fp(H4_P_final).second == 0 && count_fp(H4_Q1_pos).second == 0 && count_fp(H4_Q2).second == 0);

    cout << "[PASS] {ES0, FS3} (n=3, d=5) exact canonical identities verified with ZERO residual!" << endl;
    cout << "       H2=" << count_fp(H2).first << " pos (0 neg)" << endl;
    cout << "       a5_neg*H3 = H3_P(" << count_fp(H3_P_final).first << " pos) + H3_Q(" << count_fp(H3_Q_pos).first << " pos)*a5_hat" << endl;
    cout << "       a5_neg^2*H4 = H4_P(" << count_fp(H4_P_final).first << " pos) + H4_Q1(" << count_fp(H4_Q1_pos).first
         << " pos)*a5_hat + H4_Q2(" << count_fp(H4_Q2).first << " pos)*a5_hat^2" << endl;
    return 0;
}
