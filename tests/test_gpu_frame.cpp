// gpu_frame_equivalence (built with -DQPUFORGE_GPU=ON only): the GPU frame sampler against the CPU one, bit for bit.
//   1. shot by shot: for every shot, the device's flips, leakage injections and leaked-time sums (replayed on the host)
//      equal those of frame_detail::sample_shot with the same (seed, shot);
//   2. end to end: run_memory_frame with opt.gpu = 1 returns the same MemoryResult as with opt.gpu = 0, every field
//      compared exactly except the wall-clock decode time.
// Cases cover the Alpha-1 v1.1 leakage variants (off, no removal, leakage-removing reset, DQLR, DQLR with transfer),
// the X basis, long experiments (50 rounds, where leaked runs are long enough to overflow the device's run list and
// exercise the CPU fallback), Beta-1 at d = 5 and Gamma-1 at d = 7. Prints the sampler times as information.
#include "qpuforge/qpuforge.hpp"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>

using namespace qpuforge;
using clk = std::chrono::steady_clock;

static int g_pass = 0, g_fail = 0;
#define CHECK(cond, ...) do { if (cond) ++g_pass; else { ++g_fail; std::printf("FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

static bool same(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
static bool same(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i) if (!same(a[i], b[i])) return false;
    return true;
}

int main() {
    // a private copy of the committed CZ cache: calibrating a pair that is missing would rewrite the cache file
    const std::string cache = "gpu_frame_cz_cache.json";
    { std::ifstream in(std::string(QPUFORGE_SOURCE_DIR) + "/results/cz_cache.json", std::ios::binary); std::ofstream out(cache, std::ios::binary); out << in.rdbuf(); }
    const std::string dev = frame_gpu::device_info();
    if (dev.empty()) { std::printf("gpu_frame_equivalence: skipped (no usable CUDA device)\n"); return 0; }
    std::printf("device: %s\n", dev.c_str());

    struct Case { std::string name; ChipDesign D; int rounds; char basis; long shots; };
    auto v11 = [](bool model, bool lrr, bool dqlr, bool transfer) {
        ChipDesign D = alpha1_v11(3); D.leakage.model = model; D.leakage.reset_removes_leakage = lrr; D.leakage.dqlr = dqlr;
        if (transfer) D.leakage.dqlr_transfer = true;
        return D;
    };
    std::vector<Case> cases = {
        {"Alpha-1 v1.1 d=3, 25 rounds, LRR", alpha1_v11(3), 25, 'Z', 20000},
        {"Alpha-1 v1.1 d=3, 25 rounds, leakage off", v11(false, false, false, false), 25, 'Z', 20000},
        {"Alpha-1 v1.1 d=3, 50 rounds, no leakage removal", v11(true, false, false, false), 50, 'Z', 20000},
        {"Alpha-1 v1.1 d=3, 50 rounds, LRR + DQLR", v11(true, true, true, false), 50, 'Z', 20000},
        {"Alpha-1 v1.1 d=3, 25 rounds, DQLR transfer", v11(true, true, true, true), 25, 'Z', 20000},
        {"Alpha-1 v1.1 d=3, 25 rounds, memory X", alpha1_v11(3), 25, 'X', 20000},
        {"Beta-1 d=5, 20 rounds", beta1(5), 20, 'Z', 10000},
        {"Gamma-1 d=7, 9 rounds", gamma1(7), 9, 'Z', 5000},
    };
    for (const auto& c : cases) {
        auto R = analyze(c.D);
        if (c.D.coupler.physical) calibrate_chip_cz(c.D, R, false, cache);
        const auto nm = noise_model(c.D, R);
        const MemorySetup M = prepare_memory(c.D, R, nm, c.rounds, c.basis);
        const auto& F = M.frame;
        const std::uint64_t seed = 1000 + std::uint64_t(c.rounds);

        // 1. shot by shot
        frame_gpu::Samples S; std::string why;
        auto t = clk::now();
        const bool ok = frame_gpu::sample(F, M.is_data, seed, c.shots, S, why);
        const double t_gpu = std::chrono::duration<double>(clk::now() - t).count();
        CHECK(ok, "%s: device sampling failed (%s)", c.name.c_str(), why.c_str());
        if (!ok) continue;
        std::vector<std::uint8_t> x(F.n), z(F.n), fc(std::max(F.nclbits, 1)), L(F.n), fg(fc.size());
        long bad_flips = 0, bad_ev = 0, bad_leak = 0, overflow = 0, leaked_shots = 0;
        t = clk::now();
        for (long s = 0; s < c.shots; ++s) {
            Xoshiro256 rng(frame_shot_seed(seed, std::uint64_t(s)));
            std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(fc.begin(), fc.end(), 0); std::fill(L.begin(), L.end(), 0);
            long ev_c = 0; double ld_c = 0, lm_c = 0;
            frame_detail::sample_shot(F, M.is_data, rng, x, z, fc, L, ev_c, ld_c, lm_c);
            long ev_g = 0; double ld_g = 0, lm_g = 0;
            if (!S.replay(s, fg, ev_g, ld_g, lm_g)) { ++overflow; continue; }
            if (fg != fc) ++bad_flips;
            if (ev_g != ev_c) ++bad_ev;
            if (!same(ld_g, ld_c) || !same(lm_g, lm_c)) ++bad_leak;
            if (ld_c > 0 || lm_c > 0) ++leaked_shots;
        }
        const double t_cpu = std::chrono::duration<double>(clk::now() - t).count();
        CHECK(bad_flips == 0, "%s: %ld of %ld shots have different measurement flips", c.name.c_str(), bad_flips, c.shots);
        CHECK(bad_ev == 0, "%s: %ld shots have a different leakage-injection count", c.name.c_str(), bad_ev);
        CHECK(bad_leak == 0, "%s: %ld shots have different leaked-time sums", c.name.c_str(), bad_leak);
        if (!std::getenv("QPUFORGE_FRAME_GPU_RUN_CAP"))
            CHECK(overflow < c.shots / 10, "%s: %ld of %ld shots overflowed the device run list", c.name.c_str(), overflow, c.shots);

        // 2. end to end
        FrameRunOptions cpu, gpu; cpu.gpu = 0; gpu.gpu = 1;
        const MemoryResult a = run_memory_frame(M, c.shots, seed, cpu);
        const MemoryResult b = run_memory_frame(M, c.shots, seed, gpu);
        CHECK(a.logical_errors == b.logical_errors && same(a.p_logical, b.p_logical) && same(a.eps_per_round, b.eps_per_round),
              "%s: logical errors %ld vs %ld", c.name.c_str(), a.logical_errors, b.logical_errors);
        CHECK(same(a.detection_rate, b.detection_rate) && same(a.detection_by_round, b.detection_by_round) && same(a.mean_defects, b.mean_defects) &&
              a.max_defects == b.max_defects && same(a.frac_over_22, b.frac_over_22),
              "%s: detection statistics differ (%a vs %a)", c.name.c_str(), a.detection_rate, b.detection_rate);
        CHECK(same(a.leak_frac_data, b.leak_frac_data) && same(a.leak_frac_meas, b.leak_frac_meas) && same(a.leak_events_per_shot, b.leak_events_per_shot),
              "%s: leakage tallies differ (data %a vs %a, measure %a vs %a)", c.name.c_str(), a.leak_frac_data, b.leak_frac_data, a.leak_frac_meas, b.leak_frac_meas);
        std::printf("  %-48s %6ld shots: identical=%s; %ld shots with leakage, %ld re-sampled on the CPU (run list full); "
                    "sampling CPU 1 thread %.3f s, GPU %.3f s (incl. transfer) -> %.0fx\n",
                    c.name.c_str(), c.shots, (bad_flips | bad_ev | bad_leak) == 0 ? "yes" : "NO", leaked_shots, overflow, t_cpu, t_gpu,
                    t_gpu > 0 ? t_cpu / t_gpu : 0.0);
        std::fflush(stdout);
    }
    std::printf("gpu_frame_equivalence: %d checks passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
