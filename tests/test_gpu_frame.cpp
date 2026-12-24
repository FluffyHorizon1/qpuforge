// gpu_frame_equivalence (built with -DQPUFORGE_GPU=ON only): the GPU frame sampler against the CPU one, bit for bit.
//   1. shot by shot: for every shot, the device's flips, leakage injections, leaked-time sums (replayed on the host)
//      and, where the run has them, heralded bits (in order) and herald counts equal those of frame_detail::sample_shot
//      with the same (seed, shot) and the same hooks;
//   2. end to end: run_memory_frame with opt.gpu = 1 returns the same MemoryResult as with opt.gpu = 0, every field
//      compared exactly except the wall-clock decode times, and the same per-shot record; run_surgery_decoders with
//      gpu = 1 returns the same SurgeryResult as with gpu = 0 for every decoder, every field except decode_ns.
// Memory cases cover the Alpha-1 v1.1 leakage variants (off, no removal, leakage-removing reset, DQLR, DQLR with
// transfer), the X basis, long experiments (50 rounds, where leaked runs are long enough to overflow the device's run
// list and exercise the CPU fallback), Beta-1 at d = 5 and Gamma-1 at d = 7; heralded leakage (footprint, detector and
// derived weights, with DQLR transfer); impact injection (local and chip-wide, decay and dephasing, with a calibrated
// veto) and both together. Surgery cases: a d = 3 ZZ measurement and a d = 3 three-patch CNOT with leakage on, and an
// XX measurement through a routing strip. Prints the sampler times as information.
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

// 1. shot by shot, with the run's herald and impact hooks
static void shot_by_shot(const std::string& name, const FrameProgram& F, const std::vector<char>& is_data,
                         const std::vector<std::pair<double, double>>& sim_xy, std::uint64_t seed, long shots,
                         const HeraldSpec* herald, const ImpactSpec* impact) {
    frame_gpu::Hooks hk;
    hk.herald = herald;
    if (impact) { hk.impact = impact; hk.sim_xy = &sim_xy; }
    frame_gpu::Samples S; std::string why;
    auto t = clk::now();
    const bool ok = frame_gpu::sample(F, is_data, seed, shots, S, why, hk);
    const double t_gpu = std::chrono::duration<double>(clk::now() - t).count();
    CHECK(ok, "%s: device sampling failed (%s)", name.c_str(), why.c_str());
    if (!ok) return;
    std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), fc(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n)), fg(fc.size());
    std::vector<double> t_start(F.moments.size(), 0.0);
    for (std::size_t m = 1; m < F.moments.size(); ++m) t_start[m] = t_start[m - 1] + F.moments[m - 1].duration_ns;
    std::vector<double> g(std::size_t(F.n));
    std::vector<int> hc, hgv;
    long bad_flips = 0, bad_ev = 0, bad_leak = 0, bad_herald = 0, overflow = 0, leaked_shots = 0, hits = 0, heralded_shots = 0;
    t = clk::now();
    for (long s = 0; s < shots; ++s) {
        Xoshiro256 rng(frame_shot_seed(seed, std::uint64_t(s))), irng(0);
        std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(fc.begin(), fc.end(), 0); std::fill(L.begin(), L.end(), 0);
        hc.clear(); hgv.clear();
        long ev_c = 0, nh_c = 0, nht_c = 0; double ld_c = 0, lm_c = 0;
        frame_detail::ShotHooks h;
        if (herald) { h.herald = herald; h.heralded = &hc; h.heralds = &nh_c; h.heralds_true = &nht_c; }
        double t_hit = 0;
        if (impact && frame_detail::impact_onset(*impact, F, sim_xy, seed, s, irng, t_hit, g)) {
            ++hits;
            h.hit = true; h.t_hit = t_hit; h.t_start = t_start.data(); h.impact = impact; h.g = &g; h.irng = &irng;
        }
        frame_detail::sample_shot(F, is_data, rng, x, z, fc, L, ev_c, ld_c, lm_c, h);
        long ev_g = 0, nh_g = 0, nht_g = 0; double ld_g = 0, lm_g = 0;
        if (!S.replay(s, fg, ev_g, ld_g, lm_g, &hgv, &nh_g, &nht_g)) { ++overflow; continue; }
        if (fg != fc) ++bad_flips;
        if (ev_g != ev_c) ++bad_ev;
        if (!same(ld_g, ld_c) || !same(lm_g, lm_c)) ++bad_leak;
        if (herald && (hgv != hc || nh_g != nh_c || nht_g != nht_c)) ++bad_herald;
        if (ld_c > 0 || lm_c > 0) ++leaked_shots;
        if (!hc.empty()) ++heralded_shots;
    }
    const double t_cpu = std::chrono::duration<double>(clk::now() - t).count();
    CHECK(bad_flips == 0, "%s: %ld of %ld shots have different measurement flips", name.c_str(), bad_flips, shots);
    CHECK(bad_ev == 0, "%s: %ld shots have a different leakage-injection count", name.c_str(), bad_ev);
    CHECK(bad_leak == 0, "%s: %ld shots have different leaked-time sums", name.c_str(), bad_leak);
    if (herald) CHECK(bad_herald == 0, "%s: %ld shots have different heralds", name.c_str(), bad_herald);
    if (impact) CHECK(hits > 0 && S.impacts > 0, "%s: no impacts sampled", name.c_str());
    if (!std::getenv("QPUFORGE_FRAME_GPU_RUN_CAP"))
        CHECK(overflow < shots / 10, "%s: %ld of %ld shots overflowed the device run list", name.c_str(), overflow, shots);
    std::printf("  %-52s %6ld shots: identical=%s; %ld with leakage, %ld heralded, %ld impacts; %ld re-sampled on the CPU (run list full); "
                "sampling CPU 1 thread %.3f s, GPU %.3f s (incl. transfer) -> %.0fx\n",
                name.c_str(), shots, (bad_flips | bad_ev | bad_leak | bad_herald) == 0 ? "yes" : "NO", leaked_shots, heralded_shots, hits, overflow,
                t_cpu, t_gpu, t_gpu > 0 ? t_cpu / t_gpu : 0.0);
    std::fflush(stdout);
}

// 2. end to end: run_memory_frame on the CPU and the GPU
static void memory_end_to_end(const std::string& name, const MemorySetup& M, long shots, std::uint64_t seed, FrameRunOptions o) {
    ShotRecord ra, rb;
    FrameRunOptions cpu = o, gpu = o; cpu.gpu = 0; gpu.gpu = 1; cpu.record = &ra; gpu.record = &rb;
    const MemoryResult a = run_memory_frame(M, shots, seed, cpu);
    const MemoryResult b = run_memory_frame(M, shots, seed, gpu);
    CHECK(a.logical_errors == b.logical_errors && same(a.p_logical, b.p_logical) && same(a.eps_per_round, b.eps_per_round),
          "%s: logical errors %ld vs %ld", name.c_str(), a.logical_errors, b.logical_errors);
    CHECK(same(a.detection_rate, b.detection_rate) && same(a.detection_by_round, b.detection_by_round) && same(a.mean_defects, b.mean_defects) &&
          a.max_defects == b.max_defects && same(a.frac_over_22, b.frac_over_22),
          "%s: detection statistics differ (%a vs %a)", name.c_str(), a.detection_rate, b.detection_rate);
    CHECK(same(a.leak_frac_data, b.leak_frac_data) && same(a.leak_frac_meas, b.leak_frac_meas) && same(a.leak_events_per_shot, b.leak_events_per_shot),
          "%s: leakage tallies differ (data %a vs %a, measure %a vs %a)", name.c_str(), a.leak_frac_data, b.leak_frac_data, a.leak_frac_meas, b.leak_frac_meas);
    CHECK(ra.failed == rb.failed && ra.syndrome == rb.syndrome && ra.leaked == rb.leaked, "%s: per-shot records differ", name.c_str());
    if (o.herald.on)
        CHECK(same(a.heralds_per_shot, b.heralds_per_shot) && same(a.herald_true_frac, b.herald_true_frac),
              "%s: herald tallies differ (%a vs %a)", name.c_str(), a.heralds_per_shot, b.heralds_per_shot);
    if (o.impact.p_shot > 0 || o.veto.on)
        CHECK(a.impacts == b.impacts && a.impacts_vetoed == b.impacts_vetoed && a.errors_impacted == b.errors_impacted &&
              a.errors_impacted_kept == b.errors_impacted_kept && a.discarded == b.discarded && a.errors_kept == b.errors_kept &&
              same(a.p_logical_kept, b.p_logical_kept) && same(a.eps_kept, b.eps_kept) && a.veto_hist == b.veto_hist,
              "%s: impact / veto tallies differ (impacts %ld vs %ld, discarded %ld vs %ld)", name.c_str(), a.impacts, b.impacts, a.discarded, b.discarded);
    std::printf("  %-52s end to end: %ld logical errors, %.3f heralds/shot, %ld impacts, %ld discarded\n", name.c_str(), b.logical_errors,
                b.heralds_per_shot, b.impacts, b.discarded);
    std::fflush(stdout);
}

// surgery chips with leakage on, as in test_determinism
static NoiseModel leaky(const ChipDesign& D, const ChipReport& R) {
    NoiseModel nm = noise_model(D, R);
    nm.leakage = true; nm.leak_1q = 1e-3; nm.leak_transport = 0.2;
    for (const auto& p : R.pairs) if (p.designed) {
        const int a = D.index_of(p.a), b = D.index_of(p.b);
        const int mover = D.qubits[std::size_t(a)].role == "data" ? b : a;
        nm.leak_cz[{std::min(a, b), std::max(a, b)}] = {mover, 2e-3};
    }
    return nm;
}

static void surgery_case(const std::string& name, const SurgeryExperiment& E, long shots, std::uint64_t seed, bool correlated) {
    const ChipDesign D = surgery_chip(E.sched.lat, "alpha1_v11");
    const ChipReport R = analyze(D);
    const SurgerySetup M = prepare_surgery(D, R, leaky(D, R), E, surgery_decode_basis(E), correlated);
    shot_by_shot(name, M.frame, M.is_data, {}, seed, shots, nullptr, nullptr);
    std::vector<SurgeryDecoder> modes = {SurgeryDecoder::Separate, SurgeryDecoder::Joint, SurgeryDecoder::SeparateUF, SurgeryDecoder::JointUF};
    if (correlated) { modes.push_back(SurgeryDecoder::Correlated); modes.push_back(SurgeryDecoder::CorrelatedUF); }
    const auto a = run_surgery_decoders(M, shots, seed, modes, 0);
    const auto b = run_surgery_decoders(M, shots, seed, modes, 1);
    CHECK(a.size() == b.size(), "%s: result counts differ", name.c_str());
    for (std::size_t m = 0; m < std::min(a.size(), b.size()); ++m) {
        const SurgeryResult &x = a[m], &y = b[m];
        CHECK(x.errors == y.errors && x.any_errors == y.any_errors && same(x.p, y.p) && same(x.p_any, y.p_any) && same(x.p_sem, y.p_sem),
              "%s, decoder %zu: logical errors differ (any %ld vs %ld)", name.c_str(), m, x.any_errors, y.any_errors);
        CHECK(x.differ == y.differ && x.any_fixed == y.any_fixed && x.any_broken == y.any_broken && x.differ_with == y.differ_with &&
              x.worse_than == y.worse_than,
              "%s, decoder %zu: decoder comparisons differ", name.c_str(), m);
        CHECK(same(x.mean_defects, y.mean_defects) && same(x.detection_rate, y.detection_rate) && x.max_defects == y.max_defects &&
              same(x.leak_events_per_shot, y.leak_events_per_shot),
              "%s, decoder %zu: detection / leakage statistics differ", name.c_str(), m);
    }
    if (!b.empty()) std::printf("  %-52s end to end: %zu decoders, any-error counts", name.c_str(), b.size());
    for (const auto& r : b) std::printf(" %ld", r.any_errors);
    std::printf("\n");
    std::fflush(stdout);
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
    std::printf("memory, no hooks:\n");
    for (const auto& c : cases) {
        auto R = analyze(c.D);
        if (c.D.coupler.physical) calibrate_chip_cz(c.D, R, false, cache);
        const auto nm = noise_model(c.D, R);
        const MemorySetup M = prepare_memory(c.D, R, nm, c.rounds, c.basis);
        const std::uint64_t seed = 1000 + std::uint64_t(c.rounds);
        shot_by_shot(c.name, M.frame, M.is_data, M.sim_xy, seed, c.shots, nullptr, nullptr);
        memory_end_to_end(c.name, M, c.shots, seed, {});
    }

    // heralded leakage and impact injection (sample_shot's hooks)
    std::printf("memory, heralds and impact injection:\n");
    {
        auto prep = [&](const ChipDesign& D, int rounds) {
            auto R = analyze(D);
            if (D.coupler.physical) calibrate_chip_cz(D, R, false, cache);
            return prepare_memory(D, R, noise_model(D, R), rounds, 'Z');
        };
        MemorySetup M = prep(alpha1_v11(3), 25);
        prepare_herald_model(M);
        MemorySetup Mt = prep(v11(true, true, true, true), 25);   // DQLR transfer: leaked measure qubits
        prepare_herald_model(Mt);
        const MemorySetup Mb = prep(beta1(5), 10);
        const long shots = 20000;

        FrameRunOptions hf; hf.herald.on = true;                                  // footprint weights
        FrameRunOptions hdet = hf; hdet.herald.footprint = false;                 // detector rule
        FrameRunOptions hder = hf; hder.herald.derived = true;                    // derived weights
        FrameRunOptions hlow = hf; hlow.herald.fidelity = 0.6; hlow.herald.false_rate = 0.02; hlow.herald.use_in_decoder = false;
        FrameRunOptions il; il.impact.p_shot = 0.1; il.impact.burst.radius = 1.5;                       // local decay
        FrameRunOptions iw; iw.impact.p_shot = 0.5; iw.impact.burst.t1_peak_us = 2; iw.impact.burst.tphi_peak_us = 1.5;   // chip-wide, dephasing too
        iw.impact.burst.tau_ms = 0.002;                                           // decays within the shot (tables end in kind 0)
        VetoSpec V; V.threshold = calibrate_veto(M, 5000, 31, 5e-3, V).threshold; V.on = true;
        FrameRunOptions iv = il; iv.veto = V;
        FrameRunOptions both = hder; both.impact = il.impact; both.veto = V;     // heralds + impacts + veto

        struct HC { std::string name; const MemorySetup* M; FrameRunOptions o; std::uint64_t seed; };
        const std::vector<HC> hcases = {
            {"Alpha-1 v1.1 d=3 heralds, footprint", &M, hf, 2001},
            {"Alpha-1 v1.1 d=3 heralds, detector rule", &M, hdet, 2002},
            {"Alpha-1 v1.1 d=3 heralds, derived weights", &M, hder, 2003},
            {"Alpha-1 v1.1 d=3 heralds, low fidelity, not decoded", &M, hlow, 2004},
            {"Alpha-1 v1.1 d=3 DQLR transfer, derived heralds", &Mt, hder, 2005},
            {"Alpha-1 v1.1 d=3 impacts, local", &M, il, 2006},
            {"Alpha-1 v1.1 d=3 impacts, chip-wide decay + dephasing", &M, iw, 2007},
            {"Alpha-1 v1.1 d=3 impacts + veto", &M, iv, 2008},
            {"Alpha-1 v1.1 d=3 heralds + impacts + veto", &M, both, 2009},
            {"Beta-1 d=5 heralds + impacts", &Mb, [&] { FrameRunOptions o = hf; o.impact = il.impact; return o; }(), 2010},
        };
        for (const auto& c : hcases) {
            const long n = c.M == &Mb ? shots / 2 : shots;
            shot_by_shot(c.name, c.M->frame, c.M->is_data, c.M->sim_xy, c.seed, n, c.o.herald.on ? &c.o.herald : nullptr,
                         c.o.impact.p_shot > 0 ? &c.o.impact : nullptr);
            memory_end_to_end(c.name, *c.M, n, c.seed, c.o);
        }
    }

    // run_surgery_frame / run_surgery_decoders
    std::printf("surgery:\n");
    surgery_case("surgery d=3 ZZ parity, leakage on", surgery_parity(3, 'Z', '0', '1'), 5000, 3001, true);
    surgery_case("surgery d=3 CNOT, leakage on", surgery_cnot(3, '0', '0'), 5000, 3002, false);
    surgery_case("surgery d=3 XX parity through a strip of 3", surgery_parity(3, 'X', '0', '1', {}, 3), 5000, 3003, false);

    std::printf("gpu_frame_equivalence: %d checks passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
