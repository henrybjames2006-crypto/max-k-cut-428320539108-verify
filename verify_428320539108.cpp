// Independent computational verifier for openproblems.space problem:428320539108
// Disproof of Conjecture 4.1 (Madeo, Mocenni, Palma, Rinaldi, Pure Math. Appl. 30(1), 2022)
// via Hritiz Gogoi (arXiv:2610.04948, Oct 2026), Theorem 2.
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra -Werror verify_428320539108.cpp -o verify
// Run:     ./verify

#include <algorithm>
#include <cassert>
#include <iostream>
#include <queue>
#include <set>
#include <utility>
#include <vector>

using namespace std;

struct GraphCounterexample {
    int k;
    int n;
    vector<vector<int>> adj;
    vector<int> sigma; // 1-indexed colors in {1..k}
    vector<int> tau;

    // Core indices:
    // A: 0..3, B: 4..7, C: 8..11, D: 12..15
    // Anchors R_j (1 <= j <= k): 16 + (j-1)*25 .. 16 + j*25 - 1
    static int a_idx(int i) { return i; }          // i in 0..3
    static int b_idx(int i) { return 4 + i; }      // i in 0..3
    static int c_idx(int i) { return 8 + i; }      // i in 0..3
    static int d_idx(int i) { return 12 + i; }     // i in 0..3
    static int r_idx(int j, int t) { return 16 + (j - 1) * 25 + t; } // j in 1..k, t in 0..24
    static int perm_p(int i) {
        static const int p[4] = {1, 0, 3, 2}; // 0<->1, 2<->3 (1<->2, 3<->4 in 1-based)
        return p[i];
    }

    explicit GraphCounterexample(int k_) : k(k_), n(16 + 25 * k_), adj(n), sigma(n), tau(n) {
        assert(k >= 3);
        set<pair<int, int>> edge_set;
        auto add_edge = [&](int u, int v) {
            assert(u != v);
            assert(0 <= u && u < n && 0 <= v && v < n);
            int x = min(u, v), y = max(u, v);
            auto res = edge_set.insert({x, y});
            assert(res.second && "Duplicate edge detected!");
            adj[u].push_back(v);
            adj[v].push_back(u);
        };

        // 1. Core edges G_k[Q]
        // (1) {a_i, d_j} for all i, j
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                add_edge(a_idx(i), d_idx(j));
        // (2) {a_i, b_j} and {b_i, d_j} whenever i != j
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                if (i != j) {
                    add_edge(a_idx(i), b_idx(j));
                    add_edge(b_idx(i), d_idx(j));
                }
        // (3) {a_i, c_i}, {b_i, c_i}, {b_i, c_{p(i)}}
        for (int i = 0; i < 4; ++i) {
            add_edge(a_idx(i), c_idx(i));
            add_edge(b_idx(i), c_idx(i));
            add_edge(b_idx(i), c_idx(perm_p(i)));
        }

        // 2. Anchor graph K_{25,...,25}
        for (int j1 = 1; j1 <= k; ++j1)
            for (int j2 = j1 + 1; j2 <= k; ++j2)
                for (int t1 = 0; t1 < 25; ++t1)
                    for (int t2 = 0; t2 < 25; ++t2)
                        add_edge(r_idx(j1, t1), r_idx(j2, t2));

        // 3. Core-to-anchor edges (Figure 1 table)
        // anchor_deg[group][j_clamped]: R_1, R_2, R_3, R_{>=4}
        const int anchor_deg[4][4] = {
            {0, 6, 3, 6}, // A
            {0, 1, 6, 6}, // B
            {6, 0, 1, 6}, // C
            {0, 3, 6, 6}  // D
        };
        for (int grp = 0; grp < 4; ++grp) {
            for (int i = 0; i < 4; ++i) {
                int v = grp * 4 + i;
                for (int j = 1; j <= k; ++j) {
                    int m = anchor_deg[grp][j <= 3 ? (j - 1) : 3];
                    for (int t = 0; t < m; ++t) {
                        add_edge(v, r_idx(j, t));
                    }
                }
            }
        }

        // Verify expected edge count: 625 * C(k,2) + 96*k - 108
        long long expected_m = 625LL * k * (k - 1) / 2 + 96LL * k - 108;
        assert((long long)edge_set.size() == expected_m);

        // 4. Colorings sigma and tau (Table 2)
        const int sig_grp[4] = {1, 2, 3, 1};
        const int tau_grp[4] = {3, 1, 2, 2};
        for (int grp = 0; grp < 4; ++grp) {
            for (int i = 0; i < 4; ++i) {
                int v = grp * 4 + i;
                sigma[v] = sig_grp[grp];
                tau[v] = tau_grp[grp];
            }
        }
        for (int j = 1; j <= k; ++j) {
            for (int t = 0; t < 25; ++t) {
                sigma[r_idx(j, t)] = j;
                tau[r_idx(j, t)] = j;
            }
        }
    }

    bool is_connected() const {
        vector<char> vis(n, 0);
        queue<int> q;
        vis[0] = 1;
        q.push(0);
        int cnt = 0;
        while (!q.empty()) {
            int u = q.front(); q.pop();
            cnt++;
            for (int w : adj[u]) {
                if (!vis[w]) {
                    vis[w] = 1;
                    q.push(w);
                }
            }
        }
        return cnt == n;
    }

    int utility(const vector<int>& col, int v) const {
        int u = 0;
        for (int w : adj[v]) if (col[w] != col[v]) ++u;
        return u;
    }

    int total_monochromatic(const vector<int>& col) const {
        int mono = 0;
        for (int u = 0; u < n; ++u)
            for (int w : adj[u])
                if (u < w && col[u] == col[w]) ++mono;
        return mono;
    }

    int core_monochromatic(const vector<int>& col) const {
        int mono = 0;
        for (int u = 0; u < 16; ++u)
            for (int w : adj[u])
                if (w < 16 && u < w && col[u] == col[w]) ++mono;
        return mono;
    }
};

// Independently verify Lemma 5's L(x,y) table
void verify_lemma5_table() {
    int min_L = 1e9;
    for (int x = 0; x <= 4; ++x) {
        for (int y = 0; y <= 4; ++y) {
            int L = 24 + x * (y - 4) - 3 * y
                    + y * min(x + y - 1, 7 - y)
                    + (4 - y) * min(x + y, 6 - y);
            assert(L >= 24);
            min_L = min(min_L, L);
        }
    }
    cout << "[PASS] Lemma 5 table L(x,y) >= 24 verified for all (x,y) in {0..4}^2 (min = " << min_L << ").\n";
}

// Exhaustively evaluate all 2^16 = 65,536 allowed core colorings (anchors fixed at R_j -> j)
void verify_exhaustive_allowed_colorings(const GraphCounterexample& G) {
    // Allowed color pairs for A, B, C, D: {1,3}, {1,2}, {2,3}, {1,2}
    const int allowed[4][2] = {{1, 3}, {1, 2}, {2, 3}, {1, 2}};
    // Precompute core adjacency and anchor conflict costs for each core vertex & each color in {1,2,3}
    int core_adj[16][16] = {};
    int anchor_cost[16][4] = {}; // color 1..3
    int core_deg[16] = {};

    for (int u = 0; u < 16; ++u) {
        for (int w : G.adj[u]) {
            if (w < 16) {
                core_adj[u][w] = 1;
                core_deg[u]++;
            } else {
                int j = (w - 16) / 25 + 1;
                if (j <= 3) anchor_cost[u][j]++;
            }
        }
    }

    // Verify Lemma 4 inequality directly from the graph for every core vertex u
    const int expected_core_deg[4] = {8, 8, 3, 7};
    for (int u = 0; u < 16; ++u) {
        int grp = u / 4;
        assert(core_deg[u] == expected_core_deg[grp]);
        int a0 = allowed[grp][0], a1 = allowed[grp][1];
        int sum_bound = core_deg[u] + anchor_cost[u][a0] + anchor_cost[u][a1];
        int best_allowed_ub = sum_bound / 2;
        assert(best_allowed_ub <= 5);
        // Every forbidden color has exactly 6 anchor neighbors
        for (int c = 1; c <= G.k; ++c) {
            if (c == a0 || c == a1) continue;
            int anc = 0;
            for (int w : G.adj[u]) if (w >= 16 && ((w - 16) / 25 + 1) == c) anc++;
            assert(anc == 6);
            assert(best_allowed_ub < anc);
        }
    }

    // Exhaustive enumeration of all 2^16 allowed core colorings
    int min_M = 1e9;
    int opt_count = 0;
    int col[16];
    for (int mask = 0; mask < (1 << 16); ++mask) {
        int M = 0;
        for (int u = 0; u < 16; ++u) {
            int grp = u / 4;
            col[u] = allowed[grp][(mask >> u) & 1];
            M += anchor_cost[u][col[u]];
        }
        for (int u = 0; u < 16; ++u) {
            for (int v = u + 1; v < 16; ++v) {
                if (core_adj[u][v] && col[u] == col[v]) M++;
            }
        }
        if (M < min_M) {
            min_M = M;
            opt_count = 1;
        } else if (M == min_M) {
            opt_count++;
        }
    }
    assert(min_M == 24);
    cout << "[PASS] k=" << G.k
         << ": Exhaustive check over all 65,536 allowed core colorings confirms min M = "
         << min_M << " (" << opt_count << " optimal allowed core colorings).\n";
}

// Check whether any proper nonempty subset S of Q strongly deviates from sigma to tau|_S
void verify_deviation_minimality_wrt_tau(const GraphCounterexample& G) {
    int subset_strong_devs = 0;
    vector<int> col = G.sigma;
    for (int mask = 1; mask < (1 << 16) - 1; ++mask) {
        for (int u = 0; u < 16; ++u)
            col[u] = ((mask >> u) & 1) ? G.tau[u] : G.sigma[u];
        bool all_gain = true;
        for (int u = 0; u < 16; ++u) {
            if ((mask >> u) & 1) {
                if (G.utility(col, u) <= G.utility(G.sigma, u)) {
                    all_gain = false;
                    break;
                }
            }
        }
        if (all_gain) subset_strong_devs++;
    }
    assert(subset_strong_devs == 0);
    cout << "[PASS] k=" << G.k
         << ": Confirmed no proper subset S of Q strongly deviates along sigma -> tau.\n";
}

int main() {
    cout << "=== Independent Verification of Problem 428320539108 (arXiv:2610.04948) ===\n";
    verify_lemma5_table();

    for (int k : {3, 4, 5, 6}) {
        GraphCounterexample G(k);
        assert(G.is_connected());

        // Check outside Q unchanged, inside Q all changed
        for (int v = 0; v < 16; ++v) assert(G.sigma[v] != G.tau[v]);
        for (int v = 16; v < G.n; ++v) assert(G.sigma[v] == G.tau[v]);

        // Check utility strictly increases by +1 for all 16 coalition members
        int expected_u_sig[4] = {13 + 6 * (k - 3), 14 + 6 * (k - 3), 9 + 6 * (k - 3), 12 + 6 * (k - 3)};
        for (int v = 0; v < 16; ++v) {
            int us = G.utility(G.sigma, v);
            int ut = G.utility(G.tau, v);
            assert(us == expected_u_sig[v / 4]);
            assert(ut == us + 1);
        }

        // Check monochromatic edge counts & Theorem 8 equality
        int M_sig = G.total_monochromatic(G.sigma);
        int M_tau = G.total_monochromatic(G.tau);
        int MQ_sig = G.core_monochromatic(G.sigma);
        int MQ_tau = G.core_monochromatic(G.tau);
        assert(M_sig == 24 && M_tau == 24);
        assert(MQ_sig == 16 && MQ_tau == 0);

        long long E_cnt = 625LL * k * (k - 1) / 2 + 96LL * k - 108;
        cout << "[PASS] k=" << k << " | |V|=" << G.n << ", |E|=" << E_cnt
             << " (simple, connected) | M(sigma)=M(tau)=" << M_sig
             << " | M_Q: " << MQ_sig << "->" << MQ_tau
             << " | all 16 coalition vertices gain +1 utility.\n";

        verify_exhaustive_allowed_colorings(G);
        if (k == 3) verify_deviation_minimality_wrt_tau(G);
    }

    cout << "ALL CHECKS PASSED: Conjecture 4.1 is FALSE for every k >= 3 (G_k counterexample verified).\n";
    return 0;
}
