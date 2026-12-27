#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

// Multi-threaded C++20 simulated annealing solver for K-colorings of K_N (6 <= N <= 64, 2 <= K <= 16)
// avoiding monochromatic C_6. A solution proves R_K(C_6) >= N + 1 (Erdos Problem #555).

struct Config {
    int N = 18;
    int K = 4;
    int threads = 16;
    int seconds = 20;
    uint64_t seed = 5552026;
    std::string out_file = "";
};

static std::mutex g_mtx;
static std::atomic<bool> g_found{false};
static std::atomic<int64_t> g_best_c6{1000000000};

void save_coloring(int N, int K, const uint8_t col[64][64], const std::string& path) {
    if (path.empty()) return;
    std::ofstream f(path);
    f << "# SOLVED R_" << K << "(C_6) >= " << (N + 1) << " (N=" << N << ", K=" << K << ")\n";
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (j) f << " ";
            f << (i == j ? -1 : (int)col[i][j]);
        }
        f << "\n";
    }
}

// Exact count of C_6s containing edge (u, v) in graph adj[]
// A C_6 through (u,v) is u - a - c - d - b - v - u with a,b,c,d distinct and not in {u,v}.
static inline int count_c6_edge(const uint64_t adj[64], int u, int v) {
    uint64_t forbid_uv = (1ULL << u) | (1ULL << v);
    uint64_t nu = adj[u] & ~forbid_uv;
    uint64_t nv = adj[v] & ~forbid_uv;
    int cnt = 0;
    uint64_t ta = nu;
    while (ta) {
        int a = __builtin_ctzll(ta);
        ta &= ta - 1;
        uint64_t na = adj[a] & ~forbid_uv;
        uint64_t tb = nv & ~(1ULL << a);
        while (tb) {
            int b = __builtin_ctzll(tb);
            tb &= tb - 1;
            uint64_t forbid4 = forbid_uv | (1ULL << a) | (1ULL << b);
            uint64_t tc = na & ~(1ULL << b);
            uint64_t nb = adj[b] & ~forbid4;
            while (tc) {
                int c = __builtin_ctzll(tc);
                tc &= tc - 1;
                cnt += __builtin_popcountll((adj[c] & nb) & ~(1ULL << c));
            }
        }
    }
    return cnt;
}

static int64_t total_c6_color(const uint64_t adj[64], int N) {
    int64_t sum = 0;
    for (int u = 0; u < N - 1; ++u) {
        uint64_t nb = adj[u] >> (u + 1);
        while (nb) {
            int tz = __builtin_ctzll(nb);
            int v = u + 1 + tz;
            sum += count_c6_edge(adj, u, v);
            nb &= nb - 1;
        }
    }
    return sum / 6;
}

void worker(int tid, const Config& cfg) {
    const int N = cfg.N;
    const int K = cfg.K;
    std::mt19937_64 rng(cfg.seed + (uint64_t)tid * 0x9e3779b97f4a7c15ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    struct State {
        uint64_t adj[16][64];
        uint8_t col[64][64];
    };
    auto st = std::make_unique<State>();
    auto& adj = st->adj;
    auto& col = st->col;

    std::vector<std::pair<int, int>> all_edges;
    all_edges.reserve(N * (N - 1) / 2);
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j)
            all_edges.emplace_back(i, j);
    const int NE = (int)all_edges.size();

    auto start_time = std::chrono::steady_clock::now();
    uint64_t restarts = 0;

    while (!g_found.load(std::memory_order_relaxed)) {
        auto now = std::chrono::steady_clock::now();
        if (std::chrono::duration_cast<std::chrono::seconds>(now - start_time).count() >= cfg.seconds) break;
        restarts++;

        std::memset(adj, 0, sizeof(adj));
        std::memset(col, 0, sizeof(col));

        for (auto [u, v] : all_edges) {
            int c = (int)(rng() % K);
            adj[c][u] |= (1ULL << v);
            adj[c][v] |= (1ULL << u);
            col[u][v] = col[v][u] = (uint8_t)c;
        }

        int64_t tot_c6 = 0;
        for (int c = 0; c < K; ++c) tot_c6 += total_c6_color(adj[c], N);

        const uint32_t max_steps = 800000;
        double T_start = 2.2 + 0.5 * (tid % 8);
        double T_end = 0.05;
        double decay = std::pow(T_end / T_start, 1.0 / (double)max_steps);
        double T = T_start;

        std::vector<int> viol_e;
        viol_e.reserve(NE);

        for (uint32_t step = 1; step <= max_steps; ++step) {
            if ((step & 2047) == 0) {
                if (g_found.load(std::memory_order_relaxed)) return;
                auto now2 = std::chrono::steady_clock::now();
                if (std::chrono::duration_cast<std::chrono::seconds>(now2 - start_time).count() >= cfg.seconds) break;
            }

            // Refresh focused violating-edge list when tot_c6 is small!
            if (tot_c6 <= 20 && ((step & 63) == 1 || viol_e.empty())) {
                viol_e.clear();
                for (int i = 0; i < NE; ++i) {
                    auto [eu, ev] = all_edges[i];
                    if (count_c6_edge(adj[col[eu][ev]], eu, ev) > 0) viol_e.push_back(i);
                }
            }

            int eidx;
            if (tot_c6 <= 20 && !viol_e.empty() && (rng() % 5) != 0) {
                eidx = viol_e[rng() % viol_e.size()];
            } else {
                eidx = (int)(rng() % NE);
            }
            auto [u, v] = all_edges[eidx];
            int c1 = col[u][v];
            int cur_c6 = count_c6_edge(adj[c1], u, v);
            if (cur_c6 == 0 && (rng() & 3) != 0) continue;

            int best_c2 = -1, best_d = 1000000, ties = 0;
            for (int c2 = 0; c2 < K; ++c2) {
                if (c2 == c1) continue;
                int ac6 = count_c6_edge(adj[c2], u, v);
                int d = ac6 - cur_c6;
                if (d < best_d) { best_d = d; best_c2 = c2; ties = 1; }
                else if (d == best_d && (rng() % (++ties)) == 0) best_c2 = c2;
            }

            if (best_d <= 0 || u01(rng) < std::exp(-(double)best_d / T)) {
                adj[c1][u] &= ~(1ULL << v); adj[c1][v] &= ~(1ULL << u);
                adj[best_c2][u] |= (1ULL << v); adj[best_c2][v] |= (1ULL << u);
                col[u][v] = col[v][u] = (uint8_t)best_c2;
                tot_c6 += best_d;

                if (tot_c6 == 0) {
                    int64_t chk = 0;
                    for (int c = 0; c < K; ++c) chk += total_c6_color(adj[c], N);
                    if (chk == 0) {
                        std::lock_guard<std::mutex> lk(g_mtx);
                        if (!g_found.load(std::memory_order_relaxed)) {
                            g_found.store(true, std::memory_order_relaxed);
                            g_best_c6.store(0, std::memory_order_relaxed);
                            std::printf("[T%02d] *** SOLVED! R_%d(C_6) >= %d (N=%d) r=%llu step=%u ***\n",
                                        tid, K, N + 1, N, (unsigned long long)restarts, step);
                            std::fflush(stdout);
                            save_coloring(N, K, col, cfg.out_file);
                        }
                        return;
                    } else {
                        tot_c6 = chk;
                    }
                }
                if (tot_c6 < g_best_c6.load(std::memory_order_relaxed)) {
                    std::lock_guard<std::mutex> lk(g_mtx);
                    if (tot_c6 < g_best_c6.load(std::memory_order_relaxed)) {
                        g_best_c6.store(tot_c6, std::memory_order_relaxed);
                        std::printf("[T%02d] N=%d K=%d best_c6=%lld (r=%llu step=%u)\n",
                                    tid, N, K, (long long)tot_c6, (unsigned long long)restarts, step);
                        std::fflush(stdout);
                    }
                }
            }
            T *= decay;
        }
    }
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-N" && i + 1 < argc) cfg.N = std::atoi(argv[++i]);
        else if (a == "-K" && i + 1 < argc) cfg.K = std::atoi(argv[++i]);
        else if (a == "-t" && i + 1 < argc) cfg.threads = std::atoi(argv[++i]);
        else if (a == "-s" && i + 1 < argc) cfg.seconds = std::atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) cfg.seed = std::strtoull(argv[++i], nullptr, 10);
        else if (a == "-o" && i + 1 < argc) cfg.out_file = argv[++i];
    }
    if (cfg.N < 6 || cfg.N > 64 || cfg.K < 2 || cfg.K > 16 || cfg.threads < 1 || cfg.seconds < 1) {
        std::fprintf(stderr, "Invalid parameters: require 6 <= N <= 64, 2 <= K <= 16, threads >= 1, seconds >= 1\n");
        return 2;
    }
    std::printf("Searching K=%d coloring of K_%d avoiding C_6 (proves R_%d(C_6) >= %d), threads=%d, sec=%d\n",
                cfg.K, cfg.N, cfg.K, cfg.N + 1, cfg.threads, cfg.seconds);
    std::fflush(stdout);

    std::vector<std::thread> pool;
    for (int t = 0; t < cfg.threads; ++t) pool.emplace_back(worker, t, std::cref(cfg));
    for (auto& th : pool) th.join();

    if (g_found.load(std::memory_order_relaxed)) return 0;
    std::printf("NO SOLUTION for N=%d K=%d (best_c6=%lld)\n",
                cfg.N, cfg.K, (long long)g_best_c6.load(std::memory_order_relaxed));
    return 1;
}
