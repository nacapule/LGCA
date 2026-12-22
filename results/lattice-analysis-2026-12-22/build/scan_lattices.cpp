// scan_lattices.cpp — Fast multi-threaded exact analyzer over all saved LGCA lattices.
//
// Reads a TSV manifest of saved lattice checkpoints (built from trace.json files),
// verifies SHA-256 + (N, occupied, nmax) against trace.json for every checkpoint, and
// computes:
//   1. Global order parameters: P, theta_P, Q, localPolar, weightedLocalPolar, S,
//      ln(A)-S, effectiveArea, and all-six-channel band score (exact match to Lgca).
//   2. Site-occupancy P(n) summary statistics & exact divergences vs Binomial(N, 1/A)
//      and Poisson(N/A): Fano factor, skewness, excess kurtosis, TVD, KL, P(0), P(1),
//      top-5 site occupancies, and gap/detachment indicators.
//   3. At selected time slices: exact sparse site-occupancy histogram {(n, count)} and
//      exact periodic connected-component island inventory (mass, area, wraps).
//
// Compile:
//   c++ -std=c++17 -O2 -ffp-contract=off -Inative \
//       results/lattice-analysis-2026-12-22/build/scan_lattices.cpp \
//       native/file_io.cpp native/sha256.cpp \
//       -lz -pthread -o results/lattice-analysis-2026-12-22/build/scan_lattices

#include "file_io.hpp"
#include "sha256.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

constexpr int NB[6][2] = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, -1}, {-1, 1}};
constexpr int BAND_DIR[6][2] = {{1, 0}, {1, -1}, {0, -1}, {-1, 0}, {-1, 1}, {0, 1}};

struct Task {
    std::string source;
    std::string job;
    std::string alpha_str;
    int L = 0;
    std::string seed_str;
    long long t = 0;
    std::string path;
    std::string sha256;
    long long expect_N = 0;
    long long expect_occ = 0;
    long long expect_nmax = 0;
    std::string island_polar;
    std::string island_mass;
    std::string island_area;
    std::string wraps;
    int want_slice = 0;
};

struct Result {
    std::string tsv_row;
    std::string slice_json;
    std::string error;
};

inline double log_binom_pmf(long long N, long long A, long long n) {
    if (n < 0 || n > N) return -INFINITY;
    const double p = 1.0 / static_cast<double>(A);
    return std::lgamma(static_cast<double>(N) + 1.0)
         - std::lgamma(static_cast<double>(n) + 1.0)
         - std::lgamma(static_cast<double>(N - n) + 1.0)
         + static_cast<double>(n) * std::log(p)
         + static_cast<double>(N - n) * std::log1p(-p);
}

inline double log_poisson_pmf(double rho, long long n) {
    if (n < 0) return -INFINITY;
    if (rho <= 0.0) return (n == 0) ? 0.0 : -INFINITY;
    return static_cast<double>(n) * std::log(rho) - rho
         - std::lgamma(static_cast<double>(n) + 1.0);
}

struct WorkerScratch {
    std::vector<unsigned char> raw;
    std::vector<int32_t> n;
    std::vector<uint8_t> seen;
    std::vector<int32_t> q;
    std::vector<int32_t> ui;
    std::vector<int32_t> uj;
    std::vector<int64_t> hist_lo;
};

Result process_one(const Task& task, WorkerScratch& ws) {
    Result out;
    const int L = task.L;
    const int64_t A = static_cast<int64_t>(L) * static_cast<int64_t>(L);
    const std::size_t expected_bytes = static_cast<std::size_t>(A) * 6 * 4;

    std::string err;
    if (!lgca::read_file(task.path, expected_bytes + 4096, ws.raw, err)) {
        out.error = task.job + " t=" + std::to_string(task.t) + ": read_file failed: " + err;
        return out;
    }
    if (ws.raw.size() != expected_bytes) {
        out.error = task.job + " t=" + std::to_string(task.t) + ": byte length "
                  + std::to_string(ws.raw.size()) + " != " + std::to_string(expected_bytes);
        return out;
    }
    if (!task.sha256.empty()) {
        const std::string got_sha = lgca::sha256_hex(ws.raw.data(), ws.raw.size());
        if (got_sha != task.sha256) {
            out.error = task.job + " t=" + std::to_string(task.t) + ": SHA-256 mismatch";
            return out;
        }
    }

    const int32_t* occ = reinterpret_cast<const int32_t*>(ws.raw.data());
    if (static_cast<int64_t>(ws.n.size()) < A) ws.n.resize(static_cast<std::size_t>(A));

    const double h = std::sqrt(3.0) / 2.0;
    const double cx[6] = {1.0, 0.5, -0.5, -1.0, -0.5, 0.5};
    const double cy[6] = {0.0, h, h, 0.0, -h, -h};
    double c2x[6], c2y[6];
    for (int k = 0; k < 6; ++k) {
        c2x[k] = 2.0 * cx[k] * cx[k] - 1.0;
        c2y[k] = 2.0 * cx[k] * cy[k];
    }

    constexpr int HIST_LO_MAX = 4096;
    ws.hist_lo.assign(HIST_LO_MAX, 0);
    std::map<int32_t, int64_t> hist_hi;

    int64_t Nk[6] = {0, 0, 0, 0, 0, 0};
    int64_t N = 0;
    int64_t occupied = 0;
    int32_t nmax = 0;
    int32_t kmax = 0;
    double sum_n2 = 0.0;
    double sum_local_polar = 0.0;
    double sum_weighted_local_polar = 0.0;
    int32_t top5[5] = {0, 0, 0, 0, 0};

    for (int64_t x = 0; x < A; ++x) {
        const int32_t* s = occ + 6 * x;
        int32_t nx = 0;
        double px = 0.0, py = 0.0;
        for (int k = 0; k < 6; ++k) {
            const int32_t v = s[k];
            if (v < 0) {
                out.error = task.job + " t=" + std::to_string(task.t) + ": negative channel count";
                return out;
            }
            nx += v;
            Nk[k] += v;
            if (v > kmax) kmax = v;
            px += static_cast<double>(v) * cx[k];
            py += static_cast<double>(v) * cy[k];
        }
        ws.n[static_cast<std::size_t>(x)] = nx;
        N += nx;
        if (nx > nmax) nmax = nx;
        if (nx > 0) {
            ++occupied;
            const double pmag = std::hypot(px, py);
            sum_local_polar += pmag / static_cast<double>(nx);
            sum_weighted_local_polar += pmag;
            const double nd = static_cast<double>(nx);
            sum_n2 += nd * nd;
            if (nx > top5[4]) {
                top5[4] = nx;
                for (int r = 4; r > 0 && top5[r] > top5[r - 1]; --r) {
                    std::swap(top5[r], top5[r - 1]);
                }
            }
        }
        if (nx < HIST_LO_MAX) {
            ws.hist_lo[static_cast<std::size_t>(nx)]++;
        } else {
            hist_hi[nx]++;
        }
    }

    if (N != task.expect_N || occupied != task.expect_occ || nmax != task.expect_nmax) {
        std::ostringstream oss;
        oss << task.job << " t=" << task.t << ": trace (N,occ,nmax)=("
            << task.expect_N << "," << task.expect_occ << "," << task.expect_nmax
            << ") != lattice (" << N << "," << occupied << "," << nmax << ")";
        out.error = oss.str();
        return out;
    }

    // Global polar P, angle theta_P, global nematic Q
    double x1 = 0.0, y1 = 0.0, x2 = 0.0, y2 = 0.0;
    for (int k = 0; k < 6; ++k) {
        const double nk = static_cast<double>(Nk[k]);
        x1 += nk * cx[k];
        y1 += nk * cy[k];
        x2 += nk * c2x[k];
        y2 += nk * c2y[k];
    }
    const double P = (N > 0) ? std::sqrt(x1 * x1 + y1 * y1) / static_cast<double>(N) : 0.0;
    const double theta_P = (N > 0) ? std::atan2(y1, x1) : 0.0;
    const double Q = (N > 0) ? std::sqrt(x2 * x2 + y2 * y2) / static_cast<double>(N) : 0.0;
    const double local_polar = (occupied > 0) ? sum_local_polar / static_cast<double>(occupied) : 0.0;
    const double weighted_local_polar = (N > 0) ? sum_weighted_local_polar / static_cast<double>(N) : 0.0;
    const double eff_area = (sum_n2 > 0.0) ? (static_cast<double>(N) * static_cast<double>(N)) / sum_n2 : 0.0;

    // Spatial entropy S = -sum p_x ln(p_x), computed directly from exact histogram
    double S = 0.0;
    const double Nd = static_cast<double>(N);
    const double Ad = static_cast<double>(A);
    const double rho = Nd / Ad;

    // Gather exact sparse histogram as sorted vector of (n, count)
    std::vector<std::pair<int32_t, int64_t>> hist;
    hist.reserve(256);
    for (int32_t v = 0; v < HIST_LO_MAX; ++v) {
        if (ws.hist_lo[static_cast<std::size_t>(v)] > 0) {
            hist.emplace_back(v, ws.hist_lo[static_cast<std::size_t>(v)]);
        }
    }
    for (const auto& kv : hist_hi) {
        hist.emplace_back(kv.first, kv.second);
    }

    // Moments + entropy + KL + TVD vs Binomial(N, 1/A) and Poisson(N/A)
    double m2 = 0.0, m3 = 0.0, m4 = 0.0;
    double kl_binom = 0.0, kl_poisson = 0.0;
    double tvd_binom = 0.0, tvd_poisson = 0.0;

    // Exact sum for n in 0..64 (captures > 1 - 1e-35 of Binomial/Poisson mass at rho ~ 2.4)
    constexpr int REF_CUT = 64;
    double ref_b_sum = 0.0, ref_p_sum = 0.0;
    for (int v = 0; v <= REF_CUT; ++v) {
        const double pb = (v <= N) ? std::exp(log_binom_pmf(N, A, v)) : 0.0;
        const double pp = std::exp(log_poisson_pmf(rho, v));
        ref_b_sum += pb;
        ref_p_sum += pp;
        const double pe = static_cast<double>(ws.hist_lo[static_cast<std::size_t>(v)]) / Ad;
        tvd_binom += std::abs(pe - pb);
        tvd_poisson += std::abs(pe - pp);
    }
    // Add any empirical mass at v > REF_CUT (where reference PMF is negligible, still subtract exact)
    for (const auto& kv : hist) {
        const int32_t v = kv.first;
        const int64_t cnt = kv.second;
        const double pe = static_cast<double>(cnt) / Ad;
        const double diff = static_cast<double>(v) - rho;
        const double d2 = diff * diff;
        m2 += pe * d2;
        m3 += pe * d2 * diff;
        m4 += pe * d2 * d2;
        if (v > 0 && N > 0) {
            const double px_mass = static_cast<double>(v) / Nd;
            S -= static_cast<double>(cnt) * px_mass * std::log(px_mass);
        }
        const double lpb = log_binom_pmf(N, A, v);
        const double lpp = log_poisson_pmf(rho, v);
        kl_binom += pe * (std::log(pe) - lpb);
        kl_poisson += pe * (std::log(pe) - lpp);
        if (v > REF_CUT) {
            const double pb = (v <= N) ? std::exp(lpb) : 0.0;
            const double pp = std::exp(lpp);
            tvd_binom += std::abs(pe - pb);
            tvd_poisson += std::abs(pe - pp);
        }
    }
    // Any residual reference tail beyond REF_CUT (essentially 0 for rho ~ 2.4, guard anyway)
    if (ref_b_sum < 1.0) tvd_binom += (1.0 - ref_b_sum);
    if (ref_p_sum < 1.0) tvd_poisson += (1.0 - ref_p_sum);
    tvd_binom *= 0.5;
    tvd_poisson *= 0.5;

    const double lnA_minus_S = std::log(Ad) - S;
    const double fano = (rho > 0.0) ? (m2 / rho) : 0.0;
    const double sd = std::sqrt(std::max(0.0, m2));
    const double skew = (sd > 0.0) ? (m3 / (sd * sd * sd)) : 0.0;
    const double ex_kurt = (m2 > 0.0) ? (m4 / (m2 * m2) - 3.0) : 0.0;
    const double p0 = static_cast<double>(ws.hist_lo[0]) / Ad;
    const double p1 = static_cast<double>(ws.hist_lo[1]) / Ad;

    // Largest relative gap (ratio u_{k+1}/u_k) among occupied site values u_k >= 1
    // with u_{k+1} - u_k >= 2, and detached mass above the gap.
    int32_t best_gap_lo = 0, best_gap_hi = 0;
    double best_log_ratio = 0.0;
    int32_t first_zero_n = nmax + 1;
    {
        std::vector<int32_t> vals;
        vals.reserve(hist.size());
        for (const auto& kv : hist) {
            if (kv.first >= 1) vals.push_back(kv.first);
        }
        int32_t expect = 1;
        for (int32_t v : vals) {
            if (v > expect) { first_zero_n = expect; break; }
            expect = v + 1;
        }
        for (std::size_t idx = 0; idx + 1 < vals.size(); ++idx) {
            const int32_t lo = vals[idx];
            const int32_t hi = vals[idx + 1];
            if (hi - lo >= 2) {
                const double lr = std::log(static_cast<double>(hi) / static_cast<double>(lo));
                if (lr > best_log_ratio) {
                    best_log_ratio = lr;
                    best_gap_lo = lo;
                    best_gap_hi = hi;
                }
            }
        }
    }
    int64_t detached_sites = 0;
    int64_t detached_mass = 0;
    if (best_gap_hi > 0) {
        for (const auto& kv : hist) {
            if (kv.first >= best_gap_hi) {
                detached_sites += kv.second;
                detached_mass += static_cast<int64_t>(kv.first) * kv.second;
            }
        }
    }
    const double detached_mass_frac = (N > 0) ? static_cast<double>(detached_mass) / Nd : 0.0;

    // Exact all-six-channel band score (matching Lgca::band(), summing channels first)
    double preband = 0.0;
    for (int j = 0; j < L; ++j) {
        const int64_t row_off = static_cast<int64_t>(j) * L;
        for (int i = 0; i < L; ++i) {
            const int32_t nsite = ws.n[static_cast<std::size_t>(row_off + i)];
            if (nsite == 0) continue;
            double x3 = 0.0, y3 = 0.0;
            int64_t nband = 0;
            for (int k = 1; k <= 4; ++k) {
                int ip = i + k; if (ip >= L) ip -= L;
                int im = i - k; if (im < 0) im += L;
                int jp = j + k; if (jp >= L) jp -= L;
                int jm = j - k; if (jm < 0) jm += L;
                const int32_t m0 = ws.n[static_cast<std::size_t>(j) * L + ip];
                const int32_t m1 = ws.n[static_cast<std::size_t>(jm) * L + ip];
                const int32_t m2v = ws.n[static_cast<std::size_t>(jm) * L + i];
                const int32_t m3v = ws.n[static_cast<std::size_t>(j) * L + im];
                const int32_t m4v = ws.n[static_cast<std::size_t>(jp) * L + im];
                const int32_t m5 = ws.n[static_cast<std::size_t>(jp) * L + i];
                // c2x: d=0,3 -> +1; d=1,2,4,5 -> -0.5
                // c2y: d=0,3 -> 0; d=1,4 -> +h; d=2,5 -> -h
                x3 += static_cast<double>(m0 + m3v) - 0.5 * static_cast<double>(m1 + m2v + m4v + m5);
                y3 += h * static_cast<double>((m1 + m4v) - (m2v + m5));
                nband += static_cast<int64_t>(m0) + m1 + m2v + m3v + m4v + m5;
            }
            if (nband > 0) {
                preband += static_cast<double>(nsite) * std::sqrt(x3 * x3 + y3 * y3)
                         / static_cast<double>(nband);
            }
        }
    }
    const double band = (N > 0) ? (preband / Nd) : 0.0;

    // Build TSV row
    std::ostringstream tsv;
    tsv << std::setprecision(10);
    tsv << task.source << '\t' << task.job << '\t' << task.alpha_str << '\t'
        << task.L << '\t' << task.seed_str << '\t' << task.t << '\t'
        << N << '\t' << nmax << '\t' << kmax << '\t' << occupied << '\t'
        << P << '\t' << theta_P << '\t' << Q << '\t'
        << local_polar << '\t' << weighted_local_polar << '\t'
        << S << '\t' << lnA_minus_S << '\t' << band << '\t' << eff_area << '\t'
        << task.island_polar << '\t' << task.island_mass << '\t'
        << task.island_area << '\t' << task.wraps << '\t'
        << fano << '\t' << skew << '\t' << ex_kurt << '\t'
        << tvd_binom << '\t' << tvd_poisson << '\t'
        << kl_binom << '\t' << kl_poisson << '\t'
        << p0 << '\t' << p1 << '\t' << first_zero_n << '\t'
        << best_gap_lo << '\t' << best_gap_hi << '\t'
        << detached_sites << '\t' << detached_mass_frac << '\t'
        << top5[0] << '\t' << top5[1] << '\t' << top5[2] << '\t' << top5[3] << '\t' << top5[4]
        << '\n';
    out.tsv_row = tsv.str();

    // If this step is a target slice, also emit exact sparse histogram + exact island inventory
    if (task.want_slice) {
        if (static_cast<int64_t>(ws.seen.size()) < A) {
            ws.seen.resize(static_cast<std::size_t>(A));
            ws.q.resize(static_cast<std::size_t>(A));
            ws.ui.resize(static_cast<std::size_t>(A));
            ws.uj.resize(static_cast<std::size_t>(A));
        }
        std::fill(ws.seen.begin(), ws.seen.begin() + A, 0);

        std::map<int64_t, int64_t> single_site_islands; // mass -> count
        struct MultiIsland { int64_t mass; int64_t area; int wraps; };
        std::vector<MultiIsland> multi_islands;
        int64_t total_components = 0;

        for (int32_t start = 0; start < A; ++start) {
            if (ws.seen[static_cast<std::size_t>(start)] || ws.n[static_cast<std::size_t>(start)] == 0)
                continue;
            ++total_components;
            int32_t head = 0, tail = 1;
            ws.q[0] = start;
            ws.seen[static_cast<std::size_t>(start)] = 1;
            ws.ui[static_cast<std::size_t>(start)] = start % L;
            ws.uj[static_cast<std::size_t>(start)] = start / L;
            int64_t mass = 0;
            int wraps = 0;
            while (head < tail) {
                const int32_t v = ws.q[static_cast<std::size_t>(head++)];
                mass += ws.n[static_cast<std::size_t>(v)];
                const int32_t i = v % L, j = v / L;
                const int32_t uiv = ws.ui[static_cast<std::size_t>(v)];
                const int32_t ujv = ws.uj[static_cast<std::size_t>(v)];
                for (int d = 0; d < 6; ++d) {
                    int32_t zi = i + NB[d][0];
                    if (zi < 0) zi += L; else if (zi >= L) zi -= L;
                    int32_t zj = j + NB[d][1];
                    if (zj < 0) zj += L; else if (zj >= L) zj -= L;
                    const int32_t z = zj * L + zi;
                    if (ws.n[static_cast<std::size_t>(z)] == 0) continue;
                    const int32_t nui = uiv + NB[d][0];
                    const int32_t nuj = ujv + NB[d][1];
                    if (!ws.seen[static_cast<std::size_t>(z)]) {
                        ws.seen[static_cast<std::size_t>(z)] = 1;
                        ws.ui[static_cast<std::size_t>(z)] = nui;
                        ws.uj[static_cast<std::size_t>(z)] = nuj;
                        ws.q[static_cast<std::size_t>(tail++)] = z;
                    } else if (ws.ui[static_cast<std::size_t>(z)] != nui ||
                               ws.uj[static_cast<std::size_t>(z)] != nuj) {
                        wraps = 1;
                    }
                }
            }
            if (tail == 1) {
                single_site_islands[mass]++;
            } else {
                multi_islands.push_back({mass, tail, wraps});
            }
        }
        std::sort(multi_islands.begin(), multi_islands.end(),
                  [](const MultiIsland& a, const MultiIsland& b) {
                      return a.mass != b.mass ? a.mass > b.mass : a.area > b.area;
                  });

        std::ostringstream js;
        js << "{\"source\":\"" << task.source << "\",\"job\":\"" << task.job
           << "\",\"alpha\":" << task.alpha_str << ",\"L\":" << task.L
           << ",\"seed\":" << task.seed_str << ",\"t\":" << task.t
           << ",\"N\":" << N << ",\"occupied\":" << occupied
           << ",\"nmax\":" << nmax << ",\"P\":" << std::setprecision(7) << P
           << ",\"Q\":" << Q << ",\"components\":" << total_components
           << ",\"hist\":[";
        for (std::size_t idx = 0; idx < hist.size(); ++idx) {
            if (idx) js << ',';
            js << '[' << hist[idx].first << ',' << hist[idx].second << ']';
        }
        js << "],\"islands1\":[";
        bool first1 = true;
        for (const auto& kv : single_site_islands) {
            if (!first1) js << ',';
            first1 = false;
            js << '[' << kv.first << ',' << kv.second << ']';
        }
        js << "],\"islandsM\":[";
        for (std::size_t idx = 0; idx < multi_islands.size(); ++idx) {
            if (idx) js << ',';
            js << '[' << multi_islands[idx].mass << ',' << multi_islands[idx].area
               << ',' << multi_islands[idx].wraps << ']';
        }
        js << "]}\n";
        out.slice_json = js.str();
    }

    return out;
}

std::vector<Task> read_manifest(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open manifest: " + path);
    std::vector<Task> tasks;
    std::string line;
    std::getline(in, line); // skip header
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::vector<std::string> cols;
        std::size_t start = 0;
        while (true) {
            std::size_t tab = line.find('\t', start);
            if (tab == std::string::npos) {
                cols.push_back(line.substr(start));
                break;
            }
            cols.push_back(line.substr(start, tab - start));
            start = tab + 1;
        }
        if (cols.size() < 16) throw std::runtime_error("Bad manifest row: " + line);
        Task t;
        t.source = cols[0];
        t.job = cols[1];
        t.alpha_str = cols[2];
        t.L = std::stoi(cols[3]);
        t.seed_str = cols[4];
        t.t = std::stoll(cols[5]);
        t.path = cols[6];
        t.sha256 = cols[7];
        t.expect_N = std::stoll(cols[8]);
        t.expect_occ = std::stoll(cols[9]);
        t.expect_nmax = std::stoll(cols[10]);
        t.island_polar = cols[11];
        t.island_mass = cols[12];
        t.island_area = cols[13];
        t.wraps = cols[14];
        t.want_slice = std::stoi(cols[15]);
        tasks.push_back(std::move(t));
    }
    return tasks;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: scan_lattices <manifest.tsv> <out_global.tsv> <out_slices.jsonl> [threads]\n";
        return 2;
    }
    const std::string manifest_path = argv[1];
    const std::string out_tsv_path = argv[2];
    const std::string out_slices_path = argv[3];
    unsigned nthreads = (argc >= 5) ? static_cast<unsigned>(std::stoul(argv[4]))
                                    : std::max(1u, std::thread::hardware_concurrency());

    auto tasks = read_manifest(manifest_path);
    const std::size_t total = tasks.size();
    std::cerr << "Scanning " << total << " lattices on " << nthreads << " threads...\n";

    std::vector<Result> results(total);
    std::atomic<std::size_t> next_idx{0};
    std::atomic<std::size_t> done_cnt{0};
    std::atomic<bool> failed{false};

    std::vector<std::thread> pool;
    pool.reserve(nthreads);
    for (unsigned tid = 0; tid < nthreads; ++tid) {
        pool.emplace_back([&]() {
            WorkerScratch ws;
            while (!failed.load(std::memory_order_relaxed)) {
                const std::size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= total) break;
                results[idx] = process_one(tasks[idx], ws);
                if (!results[idx].error.empty()) {
                    failed.store(true, std::memory_order_relaxed);
                    break;
                }
                const std::size_t done = done_cnt.fetch_add(1, std::memory_order_relaxed) + 1;
                if (done % 5000 == 0 || done == total) {
                    std::cerr << "  " << done << " / " << total << "\n";
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    for (const auto& r : results) {
        if (!r.error.empty()) {
            std::cerr << "ERROR: " << r.error << "\n";
            return 1;
        }
    }

    {
        std::ofstream tsv(out_tsv_path);
        if (!tsv) {
            std::cerr << "Cannot write " << out_tsv_path << "\n";
            return 1;
        }
        tsv << "source\tjob\talpha\tL\tseed\tt\tN\tnmax\tkmax\toccupied\t"
               "P\ttheta_P\tQ\tlocalPolar\tweightedLocalPolar\t"
               "S\tlnA_minus_S\tband\teffArea\t"
               "islandPolar\tislandMass\tislandArea\twraps\t"
               "fano\tskew\tex_kurt\t"
               "tvd_binom\ttvd_poisson\tkl_binom\tkl_poisson\t"
               "p0\tp1\tfirst_zero_n\tgap_lo\tgap_hi\tdetached_sites\tdetached_mass_frac\t"
               "top1\ttop2\ttop3\ttop4\ttop5\n";
        for (const auto& r : results) tsv << r.tsv_row;
    }

    {
        std::ofstream js(out_slices_path);
        if (!js) {
            std::cerr << "Cannot write " << out_slices_path << "\n";
            return 1;
        }
        std::size_t slice_cnt = 0;
        for (const auto& r : results) {
            if (!r.slice_json.empty()) {
                js << r.slice_json;
                ++slice_cnt;
            }
        }
        std::cerr << "Done: wrote " << total << " rows to " << out_tsv_path
                  << " and " << slice_cnt << " slices to " << out_slices_path << "\n";
    }
    return 0;
}
