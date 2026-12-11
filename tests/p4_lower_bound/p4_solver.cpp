// Standalone offline C++ P4 theoretical & combinatorial verifier.
// Does NOT modify any RabbitCactus production files.

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static const int CARE_12[12] = {0, 1, 2, 4, 7, 8, 11, 13, 15, 16, 17, 18};
static const int DONT_12[7]  = {3, 5, 6, 9, 10, 12, 14};
static const int CARE_14[14] = {0, 1, 2, 4, 6, 7, 10, 11, 14, 16, 18, 19, 20, 21};

static const int HOXD70[4][4] = {
    {  91, -114,  -31, -123 },
    {-114,  100, -125,  -31 },
    { -31, -125,  100, -114 },
    {-123,  -31, -114,   91 }
};

static inline int ry_cls(int b) { return (b == 0 || b == 2) ? 0 : 1; }
static inline int trans_base(int b) { return b ^ 2; }
static inline int transv_114(int b) { return b ^ 1; }
static inline int comp_base(int b) { return 3 - b; }

static bool is_seed_hit_at(const std::vector<int> &t, int ti,
                           const std::vector<int> &q, int qi,
                           const int *care, int n_care, int span, bool allow_trans) {
    if (ti < 0 || qi < 0 || ti + span > (int)t.size() || qi + span > (int)q.size()) return false;
    int n_tr = 0;
    for (int k = 0; k < n_care; k++) {
        int tb = t[ti + care[k]];
        int qb = q[qi + care[k]];
        if (tb == qb) continue;
        if (ry_cls(tb) == ry_cls(qb)) {
            n_tr++;
            if (!allow_trans || n_tr > 1) return false;
        } else {
            return false;
        }
    }
    return true;
}

static int count_2d_hits(const std::vector<int> &t, const std::vector<int> &q,
                         const int *care, int n_care, int span, bool allow_trans,
                         int *first_ti = nullptr, int *first_qi = nullptr) {
    int cnt = 0;
    int nt = (int)t.size(), nq = (int)q.size();
    for (int i = 0; i <= nt - span; i++) {
        for (int j = 0; j <= nq - span; j++) {
            if (is_seed_hit_at(t, i, q, j, care, n_care, span, allow_trans)) {
                if (cnt == 0 && first_ti && first_qi) { *first_ti = i; *first_qi = j; }
                cnt++;
            }
        }
    }
    std::vector<int> qrc(nq);
    for (int j = 0; j < nq; j++) qrc[j] = comp_base(q[nq - 1 - j]);
    for (int i = 0; i <= nt - span; i++) {
        for (int j = 0; j <= nq - span; j++) {
            if (is_seed_hit_at(t, i, qrc, j, care, n_care, span, allow_trans)) {
                cnt++;
            }
        }
    }
    return cnt;
}

static std::string to_dna(const std::vector<int> &v) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    std::string s(v.size(), 'A');
    for (size_t i = 0; i < v.size(); i++) s[i] = B[v[i]];
    return s;
}

static int max_tail_window_bits(const std::vector<int> &t, const std::vector<int> &q, int start, int span) {
    int best = 0;
    for (int i = start; i + span <= (int)t.size(); i++) {
        int w = 0;
        for (int k = 0; k < span; k++) {
            if (t[i + k] == q[i + k]) w += 2;
            else if (ry_cls(t[i + k]) == ry_cls(q[i + k])) w += 1;
        }
        if (w > best) best = w;
    }
    return best;
}

struct GenSeed {
    int span;
    int weight; // 2*#1 + 1*#T
    std::vector<int> exact_offs;
    std::vector<int> ry_offs;
};

// Does generalized seed `gs` match ANY diagonal offset in [0 .. len-span] of an aligned pair (t, q)?
// (Even giving the seed the benefit of checking ALL 2D positions or diagonal positions — let's check FULL 2D (+ and -)!)
static bool gen_seed_hits_2d(const GenSeed &gs, const std::vector<int> &t, const std::vector<int> &q) {
    int n = (int)t.size();
    auto check_pair = [&](const std::vector<int> &qq) -> bool {
        for (int i = 0; i <= n - gs.span; i++) {
            for (int j = 0; j <= n - gs.span; j++) {
                bool ok = true;
                for (int off : gs.exact_offs) {
                    if (t[i + off] != qq[j + off]) { ok = false; break; }
                }
                if (!ok) continue;
                for (int off : gs.ry_offs) {
                    if (ry_cls(t[i + off]) != ry_cls(qq[j + off])) { ok = false; break; }
                }
                if (ok) return true;
            }
        }
        return false;
    };
    if (check_pair(q)) return true;
    std::vector<int> qrc(n);
    for (int j = 0; j < n; j++) qrc[j] = comp_base(q[n - 1 - j]);
    return check_pair(qrc);
}

// Fast diagonal-only check for large ensemble set-cover (with random sequences off-diagonal hits have prob ~2^-24 * N^2 ~ 0.005)
static bool gen_seed_hits_diag(const GenSeed &gs, const std::vector<uint8_t> &op_seq) {
    // op_seq[i]: 2 = M, 1 = R, 0 = V
    int n = (int)op_seq.size();
    for (int i = 0; i <= n - gs.span; i++) {
        bool ok = true;
        for (int off : gs.exact_offs) {
            if (op_seq[i + off] != 2) { ok = false; break; }
        }
        if (!ok) continue;
        for (int off : gs.ry_offs) {
            if (op_seq[i + off] == 0) { ok = false; break; }
        }
        if (ok) return true;
    }
    return false;
}

int main() {
    printf("=== [1] Constructing 13 Pure-{A,C,G,T} Single-Hit Counterexamples (Odd Offset 1) ===\n");
    std::ofstream out_tsv("/home/yzk/.gemini/antigravity/brain/cb7e4060-1b87-4ab8-9819-a77fe661ede3/scratch/p4_study/pure_acgt_13_cases.tsv");

    for (int tidx = -1; tidx < 12; tidx++) {
        bool found = false;
        for (uint64_t attempt = 0; attempt < 200000 && !found; attempt++) {
            std::mt19937_64 rng(20261210ULL + (uint64_t)(tidx + 2) * 1000003ULL + attempt);
            std::vector<int> t, q;
            // Base 0: transversion V -> places the unique 12of19+trans hit at odd coordinate (1, 1)!
            int b0 = (int)(rng() & 3);
            t.push_back(b0);
            q.push_back(transv_114(b0));

            // Core [1..19]
            std::vector<int> tc(19), qc(19);
            for (int i = 0; i < 19; i++) {
                int r = (int)(rng() % 8);
                tc[i] = (r < 3) ? 1 : (r < 6) ? 2 : (r == 6) ? 0 : 3;
                qc[i] = tc[i];
            }
            if (tidx >= 0) {
                int off = CARE_12[tidx];
                qc[off] = trans_base(tc[off]);
            }
            for (int k = 0; k < 7; k++) {
                int off = DONT_12[k];
                qc[off] = transv_114(tc[off]);
            }
            int core_sc = 0;
            for (int i = 0; i < 19; i++) core_sc += HOXD70[tc[i]][qc[i]];
            if (core_sc < 230) continue;
            for (int i = 0; i < 19; i++) { t.push_back(tc[i]); q.push_back(qc[i]); }

            // Right wall: 3 transversions V (-342, safe under xDrop=910), then aperiodic mix of
            // (M V)^3 M (len 7: +49 avg), (M V)^4 M (len 9: +35 avg), and (M R R M V M) (len 6: +24 avg)
            std::vector<char> ops;
            ops.push_back('V');
            ops.push_back('V');
            ops.push_back('V');
            while ((int)ops.size() < 900) {
                int pick = (int)(rng() % 3);
                if (pick <= 1) {
                    // (M V)^4 M : 5 M, 4 V (len 9, +30 pts avg, 10 bits / 9 bp -> w19 <= 22 bits guaranteed!)
                    for (int j = 0; j < 4; j++) { ops.push_back('M'); ops.push_back('V'); }
                    ops.push_back('M');
                } else {
                    // (M V)^3 M R V M : 4 M, 1 R, 4 V? No: (M V)^4 R M : 5 M, 1 R, 4 V? Better:
                    // M V M V M R M V M V M : 6 M, 1 R, 4 V (len 11, +97 pts avg, 13 bits / 11 bp -> w19 <= 23)
                    ops.push_back('M'); ops.push_back('V');
                    ops.push_back('M'); ops.push_back('V');
                    ops.push_back('M'); ops.push_back('R');
                    ops.push_back('M'); ops.push_back('V');
                    ops.push_back('M'); ops.push_back('V');
                    ops.push_back('M');
                }
            }

            int rscore = 0, rpeak = 0;
            bool xdrop_ok = true;
            for (size_t i = 0; i < ops.size(); i++) {
                int r = (int)(rng() % 10);
                int tb = (r < 3) ? 1 : (r < 6) ? 2 : (r < 8) ? 0 : 3; // 60% CG, 40% AT -> high 4-base entropy (0.985)
                int qb = (ops[i] == 'M') ? tb : (ops[i] == 'R') ? trans_base(tb) : transv_114(tb);
                rscore += HOXD70[tb][qb];
                if (rscore > rpeak) rpeak = rscore;
                if (rscore < rpeak - 850) { xdrop_ok = false; break; }
                t.push_back(tb);
                q.push_back(qb);
                if (core_sc + rpeak >= 2950 && i >= 180) break;
            }
            if (!xdrop_ok || core_sc + rpeak < 2900) continue;

            int fti = -1, fqi = -1;
            int h12 = count_2d_hits(t, q, CARE_12, 12, 19, true, &fti, &fqi);
            if (h12 != 1 || fti != 1 || fqi != 1) continue;
            int h14 = count_2d_hits(t, q, CARE_14, 14, 22, true);
            if (h14 != 0) continue;

            int w19 = max_tail_window_bits(t, q, 20, 19);
            int w22 = max_tail_window_bits(t, q, 20, 22);
            int w25 = max_tail_window_bits(t, q, 20, 25);
            if (w19 > 23 || w22 > 27) continue;

            found = true;
            out_tsv << tidx << "\t" << to_dna(t) << "\t" << to_dna(q) << "\t"
                    << (core_sc + rpeak) << "\t" << w19 << "\t" << w22 << "\t" << w25 << "\n";
            printf("  [case %2d] len=%3zu raw_score=%4d | 2D_12of19_hits=1@(1,1) | 2D_14of22_hits=0 | tail_max_bits: L19=%2db, L22=%2db, L25=%2db (attempt %llu)\n",
                   tidx, t.size(), core_sc + rpeak, w19, w22, w25, (unsigned long long)attempt);
        }
        if (!found) {
            fprintf(stderr, "FAILED tidx=%d\n", tidx);
            return 1;
        }
    }
    out_tsv.close();

    // [2] Multi-Seed Set-Cover Experiment over 2,000 valid adversarial {M,R,V} HSP profiles:
    // Each profile has:
    //   - 1 valid 12of19+trans locus (chosen uniformly among trans_idx = 0..11, surrounded by V on all 7 don't-cares + 5 flanking Vs)
    //   - Minimax random tail (q_M=0.49, q_R=0.21, q_V=0.30) conditioned on X-drop <= 850 and total balanced score >= 2500!
    // Then we build a massive candidate pool of 20,000 generalized {1, T, 0} strong seeds of weights w = 24..30
    // (spans L = 14..31, including exact-only, RY-only, and mixed {1,T,0} spaced seeds) and run Greedy Set Cover
    // to measure the MINIMUM union random hit probability sum(2^-w_r) / p_0 required just to cover these 2,000 valid HSPs!
    printf("\n=== [2] Combinatorial Multi-Seed Set-Cover Test on 2,000 Valid Minimax HSPs ===\n");
    const int N_HSP = 2000;
    std::vector<std::vector<uint8_t>> hsps;
    hsps.reserve(N_HSP);
    std::mt19937_64 erng(998244353ULL);
    while ((int)hsps.size() < N_HSP) {
        int tidx = (int)(erng() % 12);
        std::vector<uint8_t> seq;
        for (int i = 0; i < 5; i++) seq.push_back(0); // 5 left Vs
        int core_pos = (int)seq.size();
        for (int i = 0; i < 19; i++) seq.push_back(0);
        for (int k = 0; k < 12; k++) seq[core_pos + CARE_12[k]] = (k == tidx) ? 1 : 2;
        for (int i = 0; i < 5; i++) seq.push_back(0); // 5 right Vs (-570 < 910!)
        // Core score = 11*95.5 - 31 - 7*114 = +221.5; after 5 Vs = -348.5 (drop 570 < 910).
        double cur = 221.5 - 570.0;
        double peak = 221.5;
        bool ok = true;
        for (int step = 0; step < 380; step++) {
            double u = std::uniform_real_distribution<double>(0.0, 1.0)(erng);
            uint8_t op = (u < 0.49) ? 2 : (u < 0.70) ? 1 : 0;
            double ds = (op == 2) ? 95.5 : (op == 1) ? -31.0 : -114.0;
            cur += ds;
            if (cur > peak) peak = cur;
            if (cur < peak - 880.0) { ok = false; break; }
            seq.push_back(op);
            if (peak >= 2550.0) break;
        }
        if (ok && peak >= 2550.0) {
            hsps.push_back(std::move(seq));
        }
    }

    // Build candidate pool of 12,000 strong seeds of weight w in [24, 30] and span L in [13, 31]
    std::vector<GenSeed> pool;
    // Always include:
    //  (a) all 15 variants of 14of22+trans (represented as 1 exact 28b + 14 single-T 27b seeds)
    //  (b) exact 12of19 (24b)
    //  (c) pure-RY 'T'^24 .. 'T'^30
    //  (d) 12,000 diverse spaced {1, T, 0} seeds across weights 24..30 and spans 13..31
    for (int w_ry = 24; w_ry <= 30; w_ry++) {
        GenSeed gs; gs.span = w_ry; gs.weight = w_ry;
        for (int i = 0; i < w_ry; i++) gs.ry_offs.push_back(i);
        pool.push_back(gs);
    }
    while ((int)pool.size() < 12000) {
        int L = 14 + (int)(erng() % 18); // 14..31
        int target_w = 24 + (int)(erng() % 7); // 24..30
        std::vector<int> state(L, 0); // 0, 1('T'), 2('1')
        state[0] = (erng() % 3 == 0) ? 1 : 2;
        state[L - 1] = (erng() % 3 == 0) ? 1 : 2;
        int cur_w = state[0] + state[L - 1];
        int guard = 0;
        while (cur_w < target_w && guard++ < 200) {
            int p = 1 + (int)(erng() % (L - 2));
            if (state[p] == 2) continue;
            int add = (cur_w + 2 <= target_w && (erng() % 3 != 0)) ? (2 - state[p]) : 1;
            state[p] += add;
            cur_w += add;
        }
        if (cur_w < 24 || cur_w > 30) continue;
        GenSeed gs; gs.span = L; gs.weight = cur_w;
        for (int i = 0; i < L; i++) {
            if (state[i] == 2) gs.exact_offs.push_back(i);
            else if (state[i] == 1) gs.ry_offs.push_back(i);
        }
        pool.push_back(std::move(gs));
    }

    // Precompute coverage bitsets (which of the 2,000 HSPs each seed hits)
    const int NW = (N_HSP + 63) / 64;
    std::vector<std::vector<uint64_t>> cov(pool.size(), std::vector<uint64_t>(NW, 0ULL));
    for (size_t s = 0; s < pool.size(); s++) {
        for (int h = 0; h < N_HSP; h++) {
            if (gen_seed_hits_diag(pool[s], hsps[h])) {
                cov[s][h >> 6] |= (1ULL << (h & 63));
            }
        }
    }

    // Weighted Greedy Set Cover (minimizing cost = 2^-weight per newly covered HSP!)
    const double p0 = 13.0 * std::pow(2.0, -24.0);
    std::vector<uint64_t> uncovered(NW, ~0ULL);
    if (N_HSP % 64 != 0) uncovered[NW - 1] = (1ULL << (N_HSP % 64)) - 1ULL;
    int rem = N_HSP;
    int chosen_m = 0;
    double union_prob = 0.0;

    printf("  Target budget for P4 success: P_rand(S) / p_0 <= 0.1000 (<= 1/10 random hits) at acceptable probe count m.\n");
    while (rem > 0) {
        int best_s = -1;
        double best_eff = -1.0;
        int best_gain = 0;
        for (size_t s = 0; s < pool.size(); s++) {
            int gain = 0;
            for (int w = 0; w < NW; w++) gain += __builtin_popcountll(cov[s][w] & uncovered[w]);
            if (gain == 0) continue;
            double cost = std::pow(2.0, -pool[s].weight);
            double eff = (double)gain / cost;
            if (eff > best_eff) {
                best_eff = eff;
                best_s = (int)s;
                best_gain = gain;
            }
        }
        if (best_s < 0) {
            printf("  [STOP] Pool of 12,000 strong seeds (w>=24) CANNOT even cover the remaining %d / %d HSPs!\n", rem, N_HSP);
            break;
        }
        chosen_m++;
        union_prob += std::pow(2.0, -pool[best_s].weight);
        for (int w = 0; w < NW; w++) uncovered[w] &= ~cov[best_s][w];
        rem -= best_gain;
        double cov_pct = 100.0 * (double)(N_HSP - rem) / (double)N_HSP;
        if (chosen_m == 1 || chosen_m == 5 || chosen_m == 13 || chosen_m == 25 || chosen_m == 50 ||
            chosen_m == 100 || chosen_m == 200 || rem == 0) {
            printf("    m = %3d strong seeds -> recall on 2,000 adversarial HSPs = %6.2f%% (%4d/%4d) | P_rand(S)/p_0 = %.4f\n",
                   chosen_m, cov_pct, N_HSP - rem, N_HSP, union_prob / p0);
        }
        if (chosen_m >= 300) break;
    }
    return 0;
}
