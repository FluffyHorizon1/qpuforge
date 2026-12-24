// Thread-count determinism guard (not one of the validation checks): the Monte Carlo must give bit-identical results
// whatever the OpenMP thread count. See docs/design/deterministic-mc.md.
//
//   test_determinism            run every workload at 1, 2, 3, 4 and 8 threads in-process (omp_set_num_threads) and
//                               compare the results bit for bit; exit 1 on any difference
//   test_determinism --digest   print one line of hex-float results at the current OMP_NUM_THREADS (used by
//                               tests/compare_thread_digests.cmake, which runs it under OMP_NUM_THREADS=1,2,4,8)
//
// Workloads: run_memory_frame on a distance-3 memory with leakage on (exercises the leaked-time double sums) and a shot
// count that is not a multiple of the block size, in both memory bases and with two decode methods, including the setup
// (parallel fault enumeration -> DEM) and the 0.4 syndrome statistics; the same memory decoded with union-find (batch and
// streaming), with heralded leakage (fixed factors, weights derived from the leakage model, DQLR with heralding), with
// the leakage prior of the detector error model (blind and herald-aware, and the excitation model behind it), with
// the streaming decoder's operation profile (two of these runs also with their per-shot records), with parallel windows
// (decoded, and profiled on one and two decoder units), and with per-shot
// impact injection and a calibrated veto; run_surgery_frame on a d = 3 lattice-surgery ZZ measurement and a d = 3
// three-patch CNOT with leakage on (each observable has its own decoder), with their setups (parallel fault enumeration,
// just-in-time schedule, joint model) rebuilt at every thread count; the ZZ shots again through run_surgery_decoders with
// every surgery decoder (joint matching, union-find, two-pass correlated with a matching and with a union-find second
// pass; the two-pass ones also with unfiltered hints, with four passes and with options per decoder), the operation
// counts and model cycles of the union-find decoders (run_correlated_profile, run_surgery_uf_profile), the fault sweeps
// of the two-pass decoders (every single fault, and pairs of faults drawn in parallel), a ZZ measurement through a bus (a
// route with bends), and an XX measurement through a routing strip decoded jointly; and the trajectory emulator's
// sampled XEB (a double reduction).
#include "qpuforge/qpuforge.hpp"
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace qpuforge;

static std::string hex(double v) { char b[64]; std::snprintf(b, sizeof b, "%a", v); return b; }
// the per-shot record of a run (outcome, syndrome hash and leakage excitations of every shot), folded into one word
static std::string record_hex(const ShotRecord& r) {
    std::uint64_t h = splitmix64_mix(r.failed.size());
    for (std::size_t s = 0; s < r.failed.size(); ++s) h = splitmix64_mix(h ^ r.syndrome[s] ^ std::uint64_t(r.failed[s]) ^ (std::uint64_t(r.leaked[s]) << 8));
    char b[32]; std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(h)); return b;
}

static std::string frame_digest() {
    GenSpec s; s.topology = "surface"; s.distance = 3; s.architecture = "tunable-coupler-cz"; s.f_hi = 5.9; s.f_lo = 5.2; s.g = 0.004;
    s.feedlines = 3; s.kappa_MHz = 4; s.chi_MHz = 4; s.purcell_filter = 100;
    auto D = generate(s);
    D.t_readout_ns = 500; D.active_reset = true; D.reset_err = 0.003; D.t_reset_ns = 200;
    const auto R = analyze(D);
    auto nm = noise_model(D, R);
    nm.leakage = true; nm.leak_1q = 1e-3; nm.leak_transport = 0.2;
    for (const auto& p : R.pairs) if (p.designed) {
        const int a = D.index_of(p.a), b = D.index_of(p.b);
        const int mover = D.qubits[std::size_t(a)].role == "data" ? b : a;
        nm.leak_cz[{std::min(a, b), std::max(a, b)}] = {mover, 2e-3};
    }
    std::string out;
    // Both memory bases, the default (Auto) and an explicit decode method, and the 0.4 syndrome statistics. The DEM is
    // included because setup (enumerate_faults) runs in parallel: its output must not depend on the thread count either.
    for (int rounds : {2, 5})
        for (char basis : {'Z', 'X'}) {
            auto M = prepare_memory(D, R, nm, rounds, basis);
            FrameRunOptions fo;
            if (rounds == 5) fo.method = DecodeMethod::Blossom;
            const auto r = run_memory_frame(M, 5000, 17 + unsigned(rounds), fo);   // 5000 = 4 full blocks + a partial one
            double pe = 0; for (const auto& e : M.dem.edges) pe += e.p;
            out += std::string("r") + std::to_string(rounds) + basis + " err=" + std::to_string(r.logical_errors) +
                   " det=" + hex(r.detection_rate) + " ld=" + hex(r.leak_frac_data) + " lm=" + hex(r.leak_frac_meas) +
                   " lev=" + hex(r.leak_events_per_shot) + " md=" + hex(r.mean_defects) + " mx=" + std::to_string(r.max_defects) +
                   " o22=" + hex(r.frac_over_22) + " dem=" + std::to_string(M.dem.edges.size()) + ":" + hex(pe) + " byr=";
            for (double v : r.detection_by_round) out += hex(v) + ",";
            out += " ";
            if (basis != 'Z') continue;
            FrameRunOptions uf; uf.method = DecodeMethod::UnionFind;                          // union-find decoder
            out += "uf=" + std::to_string(run_memory_frame(M, 3000, 23 + unsigned(rounds), uf).logical_errors) + " ";
            const StreamingUnionFind S(int(M.exp.detectors.size()), M.dem.edges, M.exp.detector_round, 2, 1);   // streaming
            FrameRunOptions so; so.stream = &S;
            out += "suf=" + std::to_string(run_memory_frame(M, 3000, 23 + unsigned(rounds), so).logical_errors) + " ";
            FrameRunOptions h; h.herald.on = true;                                             // heralded leakage
            const auto rh = run_memory_frame(M, 3000, 29 + unsigned(rounds), h);
            out += "her=" + std::to_string(rh.logical_errors) + "/" + hex(rh.heralds_per_shot) + "/" + hex(rh.herald_true_frac) + " ";
            // herald weights derived from the leakage model (its signatures are computed in parallel), also through the
            // streaming decoder; DQLR that leaves the leakage on the measure qubit (its own sampling path)
            prepare_herald_model(M);
            double hm = 0; for (const auto& v : M.herald_model.cond) for (const auto& ep : v) hm += ep.second;
            FrameRunOptions hd = h; hd.herald.derived = true;
            FrameRunOptions hs = hd; hs.stream = &S;
            ShotRecord hrec; FrameRunOptions hdr = hd; hdr.record = &hrec;                   // with the per-shot record
            // the run in its own statement: the operands of + are evaluated in no fixed order, and record_hex(hrec)
            // must see the record filled
            const long hder = run_memory_frame(M, 3000, 29 + unsigned(rounds), hdr).logical_errors;
            out += "hder=" + hex(hm) + "/" + std::to_string(hder) + "/" +
                   std::to_string(run_memory_frame(M, 3000, 29 + unsigned(rounds), hs).logical_errors) + "/" + record_hex(hrec) + " ";
            {
                auto nt = nm; nt.reset_removes_leakage = true; nt.dqlr = true; nt.dqlr_eff = 0.98; nt.dqlr_err = 5e-4; nt.dqlr_transfer = true;
                auto Mt = prepare_memory(D, R, nt, rounds, basis);
                prepare_herald_model(Mt);
                const auto rt = run_memory_frame(Mt, 3000, 41 + unsigned(rounds), hd);
                out += "dqh=" + std::to_string(rt.logical_errors) + "/" + hex(rt.heralds_per_shot) + "/" + hex(rt.leak_frac_meas) + " ";
            }
            // leakage faults in the detector error model (their signatures are computed in parallel): the blind prior
            // and the herald-aware one, each decoded, and the excitation model's detection events
            {
                auto Mp = prepare_memory(D, R, nm, rounds, basis), Ma = prepare_memory(D, R, nm, rounds, basis);
                apply_leakage_prior(Mp); apply_leakage_prior(Ma, &hd.herald);
                double pb = 0, pa = 0;
                for (double v : Mp.leak_prior.held) pb += v;
                for (double v : Ma.leak_prior.held) pa += v;
                ShotRecord prec; FrameRunOptions po; po.record = &prec;
                const long blind = run_memory_frame(Mp, 3000, 47 + unsigned(rounds), po).logical_errors;   // fills prec
                out += "lp=" + hex(pb) + "/" + hex(pa) + "/" + hex(leakage_defects(M.frame, M.exp).defects) + "/" + std::to_string(blind) + "/" +
                       std::to_string(run_memory_frame(Ma, 3000, 47 + unsigned(rounds), hd).logical_errors) + "/" + record_hex(prec) + " ";
            }
            // operation profile of the streaming decoder (integer histograms merged across threads), with the pre-decoder
            {
                UFCostModel cm; cm.fixed = 3; for (long& v : cm.per) v = 1;
                ShotRecord prec;
                const auto P = run_stream_profile(M, S, 3000, 23 + unsigned(rounds), true, {cm}, &prec);
                out += "prof=" + std::to_string(P.logical_errors) + "/" + std::to_string(P.windows_cleared) + "/" + hex(StreamProfile::mean(P.cycles_hist[0])) + "/" +
                       std::to_string(StreamProfile::quantile(P.round_hist[0], 0.999)) + "/" + std::to_string(StreamProfile::max(P.latency_hist[0])) + "/" +
                       hex(StreamProfile::mean(P.stream_latency_hist[0])) + "/" + std::to_string(StreamProfile::max(P.stream_late_hist[0])) + "/" + record_hex(prec) + " ";
            }
            // parallel windows (sandwich layout): decoded, and profiled with two cost models on one and two decoder units
            {
                const StreamingUnionFind PW(int(M.exp.detectors.size()), M.dem.edges, M.exp.detector_round, ParallelWindows{1, 1, 1});
                FrameRunOptions po; po.stream = &PW;
                UFCostModel cm; cm.fixed = 3; for (long& v : cm.per) v = 1;
                const auto P = run_stream_profile(M, PW, 3000, 43 + unsigned(rounds), false, {cm, UFCostModel::serial_bram()}, nullptr, {1, 2});
                out += "pw=" + std::to_string(run_memory_frame(M, 3000, 43 + unsigned(rounds), po).logical_errors) + "/" + std::to_string(P.logical_errors) + "/" +
                       hex(StreamProfile::mean(P.stream_decision_hist[P.at(1, 1)])) + "/" + std::to_string(StreamProfile::max(P.stream_decision_late_hist[P.at(0, 1)])) + "/" +
                       hex(StreamProfile::mean(P.reaction_hist[P.at(1, 0)])) + "/" + std::to_string(StreamProfile::quantile(P.latency_hist[P.at(0, 1)], 0.999)) + "/" +
                       hex(StreamProfile::mean(P.stream_latency_hist[P.at(1, 0)])) + " ";
            }
            VetoSpec V; V.threshold = calibrate_veto(M, 3000, 31 + unsigned(rounds), 5e-3, V).threshold; V.on = true;   // impacts + veto
            FrameRunOptions iv; iv.impact.p_shot = 0.1; iv.impact.burst.radius = 1.5; iv.veto = V;
            const auto ri = run_memory_frame(M, 3000, 37 + unsigned(rounds), iv);
            out += "imp=" + std::to_string(V.threshold) + "/" + std::to_string(ri.impacts) + "/" + std::to_string(ri.impacts_vetoed) + "/" +
                   std::to_string(ri.discarded) + "/" + std::to_string(ri.errors_kept) + "/" + std::to_string(ri.errors_impacted) + " ";
        }
    return out;
}

static std::string xeb_digest() {
    GenSpec s; s.rows = 2; s.cols = 3; s.g = 0.012;
    auto D = generate(s); D.Q_dielectric = 1e6;
    const auto R = analyze(D);
    const auto G = chip_graph(D, R);
    const auto nm = noise_model(D, R);
    std::vector<std::pair<int, int>> edges;
    for (const auto& p : R.pairs) if (p.designed) edges.push_back({D.index_of(p.a), D.index_of(p.b)});
    CompileOptions co; co.layout = "trivial";
    const auto P = compile(random_xeb(6, edges, 8, 42), G, co);
    RunOptions o; o.trajectories = 300; o.shots_per_traj = 20; o.seed = 9;
    const auto r = run(P, nm, o);
    return "xeb=" + hex(r.xeb) + " F=" + hex(r.fidelity) + " sem=" + hex(r.fidelity_sem) + " top=" + hex(r.p_ideal_top) +
           " shots=" + std::to_string(r.shots);
}

// the chip and noise model of the surgery digests: Alpha-1 v1.1 physics with leakage on (built once per process: no
// parallel code); prepare_surgery, whose fault enumeration runs in parallel, is called again in every digest
struct SurgeryChip { SurgeryExperiment E; ChipDesign D; ChipReport R; NoiseModel nm; };
static std::shared_ptr<SurgeryChip> surgery_chip_for(const SurgeryExperiment& E) {
    auto C = std::make_shared<SurgeryChip>();
    C->E = E; C->D = surgery_chip(E.sched.lat, "alpha1_v11"); C->R = analyze(C->D);
    auto& nm = C->nm;
    nm = noise_model(C->D, C->R);
    nm.leakage = true; nm.leak_1q = 1e-3; nm.leak_transport = 0.2;
    for (const auto& p : C->R.pairs) if (p.designed) {
        const int a = C->D.index_of(p.a), b = C->D.index_of(p.b);
        const int mover = C->D.qubits[std::size_t(a)].role == "data" ? b : a;
        nm.leak_cz[{std::min(a, b), std::max(a, b)}] = {mover, 2e-3};
    }
    return C;
}
static SurgerySetup surgery_setup(const SurgeryChip& C, bool correlated = false) {
    return prepare_surgery(C.D, C.R, C.nm, C.E, surgery_decode_basis(C.E), correlated);
}
// the setup itself: fault count, the just-in-time schedule, the joint model
static std::string surgery_setup_line(const SurgerySetup& M) {
    double pj = 0; for (const auto& e : M.jdem.edges) pj += e.p;
    return "setup=" + std::to_string(M.n_faults) + "/" + std::to_string(M.timing.moved) + "/" + hex(M.timing.ahead_asap_ns) + "/" + hex(M.prog.duration_ns) + "/" +
           std::to_string(M.jdem.edges.size()) + ":" + hex(pj) + " ";
}

static std::string surgery_line(const char* name, const SurgerySetup& setup) {
    const auto r = run_surgery_frame(setup, 3000, 23);   // 2 full blocks + a partial one
    std::string out = name;
    for (std::size_t k = 0; k < r.names.size(); ++k) out += " " + std::to_string(r.errors[k]);
    out += " any=" + std::to_string(r.any_errors) + " def=" + hex(r.mean_defects) + " lev=" + hex(r.leak_events_per_shot) + " ";
    return out;
}

// every surgery decoder on the same shots (decode_ns is wall time and is left out), with the setup's joint model; the
// two-pass decoders again with the rule before the hint filters, with four passes and with options per decoder; the
// cost profile of the two passes; and their fault sweeps: every single fault (enumerated in parallel, decoded in
// order) and pairs of faults (drawn and decoded in parallel)
static std::string surgery_decoders_line(SurgerySetup& setup) {
    double pj = 0; for (const auto& e : setup.jdem.edges) pj += e.p;
    std::string out = "jdem=" + std::to_string(setup.jdem.edges.size()) + ":" + hex(pj) + ":" + std::to_string(setup.correlated_pairs) + ":" + std::to_string(setup.correlated_back_pairs) + " dec=";
    auto add = [&out](const std::vector<SurgeryResult>& rs) {
        for (const auto& q : rs) {
            for (long e : q.errors) out += std::to_string(e) + ",";
            out += std::to_string(q.any_errors) + "/" + std::to_string(q.differ) + "/" + std::to_string(q.any_fixed) + "/" + std::to_string(q.any_broken) + "/";
            for (long v : q.differ_with) out += std::to_string(v) + ",";
            out += "/";
            for (long v : q.worse_than) out += std::to_string(v) + ",";
            out += ";";
        }
    };
    add(run_surgery_decoders(setup, 3000, 29, {SurgeryDecoder::Separate, SurgeryDecoder::Joint, SurgeryDecoder::SeparateUF, SurgeryDecoder::JointUF, SurgeryDecoder::Correlated,
                                               SurgeryDecoder::CorrelatedUF}));
    out += " unfiltered=";
    add(run_surgery_decoders(setup, 3000, 29, {SurgeryDecoder::Correlated, SurgeryDecoder::CorrelatedUF}, -1, CorrelatedOptions::unfiltered()));
    CorrelatedOptions four;
    four.passes = 4;
    out += " four=";
    add(run_surgery_decoders(setup, 3000, 29, {SurgeryDecoder::JointUF, SurgeryDecoder::CorrelatedUF}, -1, four));
    // options per decoder in one run, and the cost profile of the two passes (integer histograms, added up per thread)
    out += " mixed=";
    add(run_surgery_decoders(setup, 3000, 29, std::vector<SurgeryDecoderSpec>{{SurgeryDecoder::CorrelatedUF, {}}, {SurgeryDecoder::CorrelatedUF, CorrelatedOptions::unfiltered()},
                                                                               {SurgeryDecoder::Correlated, {}}}));
    {
        const auto P = run_correlated_profile(setup, 3000, 29, {UFCostModel::serial_bram(), UFCostModel::parallel_growth()});
        out += " profile=" + std::to_string(P.decoded) + "/" + std::to_string(P.both) + "/" + std::to_string(P.any_plain) + "/" + std::to_string(P.any_correlated) + "/" +
               std::to_string(P.counts.hint_pairs) + "/" + std::to_string(P.counts.hint_fallback_pairs) + "/" + std::to_string(P.counts.hint_dropped) + "/" +
               std::to_string(P.counts.hint_edges) + "/";
        for (int i = 0; i < UFOpCounts::kFields; ++i) out += std::to_string(P.plain.get(i)) + "," + std::to_string(P.counts.other.get(i)) + "," + std::to_string(P.counts.joint.get(i)) + ",";
        for (const auto* hs : {&P.plain_cycles, &P.first_cycles, &P.hint_cycles, &P.second_cycles, &P.correlated_cycles})
            for (const auto& h : *hs) {
                std::uint64_t x = splitmix64_mix(h.size());
                for (const auto& vk : h) x = splitmix64_mix(x ^ splitmix64_mix(std::uint64_t(vk.first)) ^ std::uint64_t(vk.second));
                char b[32]; std::snprintf(b, sizeof b, "%016llx", static_cast<unsigned long long>(x));
                out += std::string("/") + b;
            }
    }
    const auto faults = surgery_faults(setup, true);
    auto sweep = [&out](const FaultSweep& w) {
        out += std::to_string(w.drawn) + "/" + std::to_string(w.cases) + "/" + std::to_string(w.wrong) + "/" + std::to_string(w.wrong_plain) + "/" + std::to_string(w.broken) + "/" + std::to_string(w.repaired) + "/" +
               hex(w.total_p) + "/" + hex(w.wrong_p) + "/" + hex(w.broken_p) + ";";
    };
    out += " sweep=";
    sweep(sweep_single_faults(setup, faults));
    sweep(sweep_single_faults(setup, faults, DecodeMethod::Auto, CorrelatedOptions::unfiltered()));
    sweep(sweep_fault_pairs(setup, faults, 20003, 37));   // a multiple of none of the thread counts above 1
    sweep(sweep_fault_pairs(setup, faults, 20003, 37, DecodeMethod::Auto, CorrelatedOptions::unfiltered()));
    return out + " ";
}

// the union-find cost profile: every histogram, value by value
static std::string surgery_profile_line(const SurgerySetup& setup) {
    const auto P = run_surgery_uf_profile(setup, 3000, 37, {UFCostModel::serial_bram(), UFCostModel::parallel_growth()});
    std::uint64_t h = 1469598103934665603ULL;
    auto mix = [&](long v) { for (int k = 0; k < 8; ++k) { h ^= (std::uint64_t(v) >> (8 * k)) & 0xff; h *= 1099511628211ULL; } };
    auto hist = [&](const SurgeryUFProfile::Hist& m) { mix(long(m.size())); for (const auto& [v, n] : m) { mix(v); mix(n); } };
    for (const auto* v : {&P.joint_counts, &P.pass1_counts, &P.pass2_counts, &P.joint_cycles, &P.corr_cycles, &P.joint_stream, &P.corr_stream})
        for (const auto& m : *v) hist(m);
    hist(P.reweights);
    char b[32]; std::snprintf(b, sizeof b, "%016llx", (unsigned long long)h);
    return "ufprof=" + std::to_string(P.joint_any_errors) + "/" + std::to_string(P.corr_any_errors) + "/" + b + " ";
}

static std::string surgery_digest() {
    // the chips are built once per process; the setups (fault enumeration, just-in-time schedule, decoders) and the
    // Monte Carlo are repeated per thread count. The ZZ measurement has three observables; the three-patch CNOT has
    // hyperedges in its DEM and a different observable count. The ZZ setup also carries the tables of the two-pass
    // decoders, which do not change the separate decoders.
    static const auto czz = surgery_chip_for(surgery_parity(3, 'Z', '0', '1'));
    static const auto ccnot = surgery_chip_for(surgery_cnot(3, '0', '0'));
    // routing strip: XX through a strip of length 3 on Z-basis inputs (the conserved Z_A Z_B crosses the strip), joint decoder
    static const auto crouted = surgery_chip_for(surgery_parity(3, 'X', '0', '1', {}, 3));
    // a route with bends: ZZ through a bus 3 deep below two side-by-side patches (one notched corner, weight-3 faces)
    static const auto cbus = surgery_chip_for(surgery_parity_bus(3, 'Z', '0', '1', {}, 1, 3));
    auto zz = surgery_setup(*czz, true);
    const auto cnot = surgery_setup(*ccnot), routed = surgery_setup(*crouted), bus = surgery_setup(*cbus);
    const auto rr = run_surgery_frame(routed, 3000, 31, SurgeryDecoder::Joint);
    const auto rb = run_surgery_frame(bus, 3000, 41, SurgeryDecoder::Joint);
    std::string sb = "bus=";
    for (long e : rb.errors) sb += std::to_string(e) + ",";
    sb += std::to_string(rb.any_errors) + "/" + hex(rb.mean_defects) + " ";
    return surgery_setup_line(zz) + surgery_line("surgery", zz) + surgery_decoders_line(zz) + surgery_profile_line(zz) + surgery_setup_line(cnot) +
           surgery_line("cnot", cnot) + surgery_setup_line(routed) + "strip=" + std::to_string(rr.errors[0]) + "/" + std::to_string(rr.any_errors) + "/" +
           hex(rr.mean_defects) + " " + surgery_setup_line(bus) + sb;
}

static std::string digest() { return frame_digest() + surgery_digest() + xeb_digest(); }

int main(int argc, char** argv) {
    if (argc > 1 && std::strcmp(argv[1], "--digest") == 0) { std::printf("%s\n", digest().c_str()); return 0; }
#ifndef _OPENMP
    std::printf("determinism: built without OpenMP, nothing to compare (serial build is trivially deterministic)\n");
    return 0;
#else
    std::string ref; int fails = 0;
    for (int nth : {1, 2, 3, 4, 8}) {
        omp_set_num_threads(nth);
        const std::string d = digest();
        if (ref.empty()) { ref = d; std::printf("  1 thread : %s\n", d.c_str()); continue; }
        if (d != ref) { ++fails; std::printf("FAIL determinism: %d threads differ from 1 thread:\n  %s\n", nth, d.c_str()); }
        else std::printf("  %d threads: identical\n", nth);
    }
    if (fails) return 1;
    std::printf("determinism: ok (bit-identical at 1, 2, 3, 4, 8 threads)\n");
    return 0;
#endif
}
