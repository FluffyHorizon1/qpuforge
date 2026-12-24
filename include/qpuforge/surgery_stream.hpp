// qpuforge — windowed (streaming) decoding of lattice-surgery operations
//
// surgery.hpp decodes an operation in one piece, after its last round. Here the same joint graph (every decoded
// observable on one graph, each edge carrying an observable mask) goes through the sliding-window and the
// parallel-window union-find of unionfind.hpp, so that the early rounds are final while later ones are still being
// measured. What this adds to those decoders:
//
//   graph      surgery_stream_decoder builds the windows from SurgerySetup::jdem and the rounds of its detectors. The
//              window graphs keep the observable masks, so one pass predicts every decoded observable.
//   time       surgery_arrival reads from the compiled program when each classical bit, detector and round has been
//              measured. Rounds of a surgery program are not equally long: patches run as soon as possible, and the
//              qubits that join at a merge are prepared just in time.
//   finality   an observable's prediction is the XOR of the masks of the committed edges, so it can only change while
//              a window that commits an edge carrying that observable is still to be decoded. surgery_stream_info
//              finds those windows: a merge outcome is carried by edges up to the start of its merge only, and is
//              final long before the patches are read out. surgery_stream_offset places the commit boundaries for that.
//   runs       run_surgery_stream decodes the shots of run_surgery_decoders (same seeds, same draws) with any number of
//              window layouts, compares each with batch union-find on the same shots, and, given cost models, times
//              the windows on a decoder schedule (UFCostModel, ListSchedule) to give the time at which each
//              observable's prediction is final.
//
// The decision time is what a logical gate that depends on an outcome would have to wait for. Nothing here applies such a
// gate: the only operations that depend on an outcome in the protocols of surgery.hpp are Pauli corrections, which never
// need to be applied (they are tracked in the frame, and a later decode can still revise them).
// See docs/design/windowed-surgery-decoding.md.
#pragma once
#include "surgery.hpp"

namespace qpuforge {

// When the syndrome of a surgery experiment exists, in ns from the start of the compiled program.
struct SurgeryArrival {
    std::vector<double> bit_ns;          // per classical bit: the end of its measurement
    std::vector<double> detector_ns;     // per decoded detector: when the last of its bits has been measured
    std::vector<double> round_ns;        // per round r = 0 .. total_rounds: when every decoded detector of rounds 0 .. r is complete
    std::vector<double> observable_ns;   // per decoded observable: when the last of its own bits has been measured
};

// t_readout_ns: the duration of a measurement on the chip the program was compiled for (ChipDesign::t_readout_ns).
// It is checked against the program, whose last measurement must end with it.
inline SurgeryArrival surgery_arrival(const SurgerySetup& M, double t_readout_ns) {
    SurgeryArrival A;
    A.bit_ns.assign(std::size_t(std::max(M.prog.nclbits, 0)), -1.0);
    double t = 0, last = 0;
    for (const auto& m : M.prog.moments) {
        for (const auto& g : m.ops)
            if (g.op == Op::MEASURE && g.cbit >= 0 && std::size_t(g.cbit) < A.bit_ns.size()) {
                A.bit_ns[std::size_t(g.cbit)] = t + t_readout_ns;
                last = std::max(last, t + t_readout_ns);
            }
        t += m.duration_ns;
    }
    if (!(t_readout_ns > 0) || std::abs(last - M.prog.duration_ns) > 1e-6)
        throw std::runtime_error("surgery_arrival: a readout of " + std::to_string(t_readout_ns) + " ns does not match the compiled program (its last measurement ends at " +
                                 std::to_string(last) + " ns, the program at " + std::to_string(M.prog.duration_ns) + " ns)");
    auto latest = [&](const std::vector<int>& bits) {
        double v = 0;
        for (int c : bits) {
            if (c < 0 || std::size_t(c) >= A.bit_ns.size() || A.bit_ns[std::size_t(c)] < 0) throw std::runtime_error("surgery_arrival: a classical bit is never measured");
            v = std::max(v, A.bit_ns[std::size_t(c)]);
        }
        return v;
    };
    const std::size_t nd = M.view.detectors.size();
    A.detector_ns.resize(nd);
    A.round_ns.assign(std::size_t(M.exp.total_rounds) + 1, 0.0);
    for (std::size_t d = 0; d < nd; ++d) {
        A.detector_ns[d] = latest(M.view.detectors[d]);
        const int r = M.view.detector_round[d];
        if (r < 0 || r > M.exp.total_rounds) throw std::runtime_error("surgery_arrival: detector round out of range");
        A.round_ns[std::size_t(r)] = std::max(A.round_ns[std::size_t(r)], A.detector_ns[d]);
    }
    // running maximum: a region can finish its last round after another has been read out (the CNOT's ancilla), and a round
    // may have no decoded detector
    for (std::size_t r = 1; r < A.round_ns.size(); ++r) A.round_ns[r] = std::max(A.round_ns[r], A.round_ns[r - 1]);
    for (int k : M.obs) A.observable_ns.push_back(latest(M.exp.observables[std::size_t(k)].bits));
    return A;
}

// The windowed decoder of a surgery setup: its joint graph in sliding windows (window, commit and offset in rounds, as
// StreamingUnionFind) or in parallel windows. decode() returns the mask of the decoded observables.
inline StreamingUnionFind surgery_stream_decoder(const SurgerySetup& M, int window, int commit, int offset = 0) {
    return StreamingUnionFind(M.jdem.n_det, M.jdem.edges, M.view.detector_round, window, commit, offset);
}
inline StreamingUnionFind surgery_stream_decoder(const SurgerySetup& M, const ParallelWindows& p) {
    return StreamingUnionFind(M.jdem.n_det, M.jdem.edges, M.view.detector_round, p);
}
// The offset with which sliding windows of `window` rounds that commit `commit` settle a merge outcome soonest: a commit
// boundary falls right after the last round in which an edge that carries it begins (the round after its merge starts). Of
// several observables that can be final before the readout, the one whose edges end first decides. 0 if none can.
inline int surgery_stream_offset(const SurgerySetup& M, int window, int commit) {
    if (commit < 1 || window <= commit) throw std::runtime_error("surgery_stream_offset: needs 1 <= commit < window");
    const auto& rd = M.view.detector_round;
    int first = -1;
    for (std::size_t k = 0; k < M.obs.size(); ++k) {
        int last = -1;   // an edge is committed by the window that owns its earlier end
        for (const auto& e : M.jdem.edges)
            if ((e.obs >> k) & 1) last = std::max(last, e.b >= 0 ? std::min(rd[std::size_t(e.a)], rd[std::size_t(e.b)]) : rd[std::size_t(e.a)]);
        // with the boundary right after that round, the window still holds window - commit rounds more
        if (last >= 0 && last + window - commit < M.exp.total_rounds) first = first < 0 ? last : std::min(first, last);
    }
    return first < 0 ? 0 : (commit - (first + 1) % commit) % commit;
}
// "10/5" (window/commit), "10/5+2" (with an offset), "par 5/5/5" (commit/buffer/gap)
inline std::string surgery_stream_name(const StreamingUnionFind& S) {
    if (S.parallel()) return "par " + std::to_string(S.commit()) + "/" + std::to_string(S.buffer()) + "/" + std::to_string(S.gap());
    return std::to_string(S.window()) + "/" + std::to_string(S.commit()) + (S.offset() ? "+" + std::to_string(S.offset()) : std::string());
}

// What a window layout means for each decoded observable of a setup. Observable k is carried by the edges whose mask
// has bit k. Its prediction is final once every window that commits such an edge has been decoded, and a window can be
// decoded once its own rounds, and those of the windows it depends on, have been measured.
struct SurgeryStreamInfo {
    int n_windows{0}, rounds{0};                 // rounds = total_rounds: the final readout is round `rounds`
    std::vector<int> ready_round;                // per window: the last round that must have been measured before it can be decoded
    std::vector<double> arrive_ns, ready_ns;     // per window, with a SurgeryArrival: its last detector complete; the same with the
                                                 // windows it depends on, i.e. the end of its decode on a decoder that takes no time
    // per decoded observable, in the order of SurgerySetup::obs
    std::vector<int> first_edge_round, last_edge_round;   // the earliest and the latest round with a detector on an edge that carries it
    std::vector<std::vector<char>> commits;      // [k][window]: the window commits at least one edge that carries it
    std::vector<int> final_round;                // its prediction is final once this round has been measured and the windows decoded
    std::vector<double> final_ns;                // with a SurgeryArrival: when the decoded value is final on a decoder that takes
                                                 // no time, i.e. those rounds and the observable's own bits have been measured
};

inline SurgeryStreamInfo surgery_stream_info(const SurgerySetup& M, const StreamingUnionFind& S, const SurgeryArrival* A = nullptr) {
    const int N = M.jdem.n_det, nw = S.n_windows();
    // the decoder must hold this setup's joint graph and rounds (its priors may be those of another noise model), and the
    // arrival times must be those of its program: sizes alone do not tell apart the inputs of one operation, or ZZ and XX
    int end = 0; for (int i = 0; i < nw; ++i) end = std::max(end, S.window_end(i));
    bool same = S.global().n_detectors() == N && S.global().edge.size() == M.jdem.edges.size() && end == M.exp.total_rounds + 1;
    for (std::size_t e = 0; same && e < M.jdem.edges.size(); ++e) {
        const int g = S.global().edge_index(M.jdem.edges[e].a, M.jdem.edges[e].b);
        same = g >= 0 && S.global().edge[std::size_t(g)].obs == M.jdem.edges[e].obs;
    }
    if (!same) throw std::runtime_error("surgery_stream_info: the decoder was built for another setup");
    if (A) {
        double last = 0; for (double t : A->bit_ns) last = std::max(last, t);
        bool mine = A->detector_ns.size() == std::size_t(N) && M.view.detectors.size() == std::size_t(N) && A->observable_ns.size() == M.obs.size() && std::abs(last - M.prog.duration_ns) <= 1e-6;
        for (std::size_t d = 0; mine && d < std::size_t(N); ++d) {
            double t = 0;
            for (int c : M.view.detectors[d]) { mine = mine && c >= 0 && std::size_t(c) < A->bit_ns.size(); if (mine) t = std::max(t, A->bit_ns[std::size_t(c)]); }
            mine = mine && t == A->detector_ns[d];
        }
        if (!mine) throw std::runtime_error("surgery_stream_info: the arrival times belong to another setup");
    }
    const auto& rd = M.view.detector_round;
    SurgeryStreamInfo I;
    I.n_windows = nw; I.rounds = M.exp.total_rounds;
    I.ready_round.assign(std::size_t(nw), 0);
    if (A) { I.arrive_ns.assign(std::size_t(nw), 0.0); I.ready_ns.assign(std::size_t(nw), 0.0); }
    for (int i = 0; i < nw; ++i) {
        I.ready_round[std::size_t(i)] = S.window_end(i) - 1;
        if (A) {
            double t = 0;
            for (int d = 0; d < N; ++d) if (rd[std::size_t(d)] >= S.window_first(i) && rd[std::size_t(d)] < S.window_end(i)) t = std::max(t, A->detector_ns[std::size_t(d)]);
            I.arrive_ns[std::size_t(i)] = I.ready_ns[std::size_t(i)] = t;
        }
        const auto dep = S.depends_on(i);
        for (int j : {dep.first, dep.second}) {
            if (j < 0) continue;
            if (j >= i) throw std::runtime_error("surgery_stream_info: a window depends on a later one");
            I.ready_round[std::size_t(i)] = std::max(I.ready_round[std::size_t(i)], I.ready_round[std::size_t(j)]);
            if (A) I.ready_ns[std::size_t(i)] = std::max(I.ready_ns[std::size_t(i)], I.ready_ns[std::size_t(j)]);
        }
    }
    const std::size_t no = M.obs.size();
    I.first_edge_round.assign(no, -1); I.last_edge_round.assign(no, -1);
    I.commits.assign(no, std::vector<char>(std::size_t(nw), 0));
    const auto& ge = S.global().edge;
    for (std::size_t g = 0; g < ge.size(); ++g) {
        if (!ge[g].obs) continue;
        const int ru = rd[std::size_t(ge[g].u)], rv = ge[g].v < N ? rd[std::size_t(ge[g].v)] : ru;
        const int w = S.committing_window(int(g));
        for (std::size_t k = 0; k < no; ++k) {
            if (!((ge[g].obs >> k) & 1)) continue;
            I.first_edge_round[k] = I.first_edge_round[k] < 0 ? std::min(ru, rv) : std::min(I.first_edge_round[k], std::min(ru, rv));
            I.last_edge_round[k] = std::max(I.last_edge_round[k], std::max(ru, rv));
            if (w >= 0) I.commits[k][std::size_t(w)] = 1;
        }
    }
    I.final_round.assign(no, -1);
    if (A) I.final_ns = A->observable_ns;
    for (std::size_t k = 0; k < no; ++k)
        for (int i = 0; i < nw; ++i) {
            if (!I.commits[k][std::size_t(i)]) continue;
            I.final_round[k] = std::max(I.final_round[k], I.ready_round[std::size_t(i)]);
            if (A) I.final_ns[k] = std::max(I.final_ns[k], I.ready_ns[std::size_t(i)]);
        }
    return I;
}

// Timing of run_surgery_stream (optional). With cost models, every window of every shot is decoded with the operation
// counters on, its cycles are models[m].cycles(counts) (docs/design/streaming-union-find-fpga.md), and for each entry K
// of `units` the windows of the shot are placed on K identical decoder units that are idle at the start of the shot
// (ListSchedule): a window is released when its last detector has been measured (SurgeryArrival) and the windows it
// depends on are done. A model whose costs are all zero is the decoder that takes no time.
// The times are those of the program. The patches are read out while the last syndrome round is, so the final readout
// (round total_rounds) adds no round of time, and the last windows arrive together. run_stream_profile (qec.hpp) counts the
// readout of a memory experiment as one more round of time: its waits are not comparable with these.
struct SurgeryStreamOptions {
    std::vector<UFCostModel> models;
    const SurgeryArrival* arrival{nullptr};   // needed with models
    std::vector<int> units{1};
};

struct SurgeryStreamResult {
    // the layout
    bool parallel{false};
    int window{0}, commit{0}, offset{0}, buffer{0}, gap{0}, n_windows{0};
    long shots{0};
    std::vector<std::string> names;        // decoded observables
    std::vector<long> errors;              // per observable
    long any_errors{0};                    // shots with at least one decoded observable wrong
    // batch union-find on the joint graph (SurgeryDecoder::JointUF), the same shots
    std::vector<long> batch_errors;
    long batch_any{0};
    std::vector<long> worse, better;       // per observable: shots this layout gets wrong and batch right; the reverse
    long any_worse{0}, any_better{0};      // the same for "at least one observable wrong"
    long differ{0};                        // shots whose prediction differs from batch in any observable
    long residual_shots{0};                // shots whose committed correction left a detector uncleared. 0 if every part of every
                                           // window's graph reaches a boundary, as with the full noise models; the constructor
                                           // checks that for parallel windows only (with reset errors alone, sliding windows can fail it)
    long windows{0}, windows_empty{0};     // window decodes; those without a defect (counted only with cost models)
    // with cost models. window_cycles[m]: cycles of each window decode. decision_cycles[at(m, u, k)]: per shot, cycles from
    // the start of the program until the decoded value of observable k is final on units[u] decoder units: its own bits
    // measured and every window that commits an edge carrying it decoded (value -> shots)
    std::vector<int> units;
    std::vector<StreamProfile::Hist> window_cycles, decision_cycles;
    std::size_t at(std::size_t model, std::size_t u, std::size_t k) const { return (model * units.size() + u) * names.size() + k; }
};

// Pauli-frame Monte Carlo of a surgery experiment, each shot decoded with batch union-find on the joint graph and with
// every layout of `layouts` (built by surgery_stream_decoder for this setup). The shots are those of
// run_surgery_decoders(M, shots, seed, ...): per-shot generator from frame_shot_seed(seed, shot), the same draws, sampled
// on the CPU. Every tally is an integer count, so the result does not depend on the thread count.
inline std::vector<SurgeryStreamResult> run_surgery_stream(const SurgerySetup& M, const std::vector<const StreamingUnionFind*>& layouts, long shots,
                                                           std::uint64_t seed, const SurgeryStreamOptions& opt = {}) {
    const auto& F = M.frame;
    const std::size_t no = M.obs.size(), NL = layouts.size(), NM = opt.models.size(), NU = opt.units.size();
    const bool timing = NM > 0;
    if (timing && !opt.arrival) throw std::runtime_error("run_surgery_stream: cost models need the arrival times (surgery_arrival)");
    if (timing && NU == 0) throw std::runtime_error("run_surgery_stream: needs at least one number of units");
    if (timing) for (int u : opt.units) if (u < 1) throw std::runtime_error("run_surgery_stream: a schedule needs at least one unit");
    std::vector<SurgeryStreamInfo> info;
    std::vector<std::vector<std::pair<int, int>>> deps(NL);
    for (std::size_t l = 0; l < NL; ++l) {
        if (!layouts[l]) throw std::runtime_error("run_surgery_stream: null layout");
        info.push_back(surgery_stream_info(M, *layouts[l], opt.arrival));   // also checks that the layout belongs to this setup
        for (int i = 0; i < layouts[l]->n_windows(); ++i) deps[l].push_back(layouts[l]->depends_on(i));
    }
    std::vector<std::vector<int>> obs_bits;
    for (int k : M.obs) obs_bits.push_back(M.exp.observables[std::size_t(k)].bits);
    struct Tally {
        std::vector<long> err, worse, better, any, any_worse, any_better, differ, residual, windows, empty, batch_err;
        long batch_any{0};
        std::vector<StreamProfile::Hist> wcyc, dcyc;
        void init(std::size_t NL, std::size_t no, std::size_t NM, std::size_t NU) {
            err.assign(NL * no, 0); worse.assign(NL * no, 0); better.assign(NL * no, 0);
            for (auto* v : {&any, &any_worse, &any_better, &differ, &residual, &windows, &empty}) v->assign(NL, 0);
            batch_err.assign(no, 0); wcyc.assign(NL * NM, {}); dcyc.assign(NL * NM * NU * no, {});
        }
    };
    Tally tot; tot.init(NL, no, NM, NU);
#pragma omp parallel
    {
        Xoshiro256 rng(0);
        std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n));
        std::vector<int> fired;
        DecodeScratch bws;
        std::vector<StreamScratch> sws(NL);
        StreamOptions so; so.count = timing;
        ListSchedule LS;
        std::vector<double> arrive; std::vector<long> cost;
        Tally T; T.init(NL, no, NM, NU);
#pragma omp for schedule(dynamic, 64)
        for (long s = 0; s < shots; ++s) {
            rng = Xoshiro256(frame_shot_seed(seed, std::uint64_t(s)));
            std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0);
            std::fill(L.begin(), L.end(), 0);
            long leak_ev = 0; double leak_d = 0, leak_m = 0;
            frame_detail::sample_shot(F, M.is_data, rng, x, z, flips, L, leak_ev, leak_d, leak_m);
            fired.clear();
            for (std::size_t d = 0; d < M.view.detectors.size(); ++d) {
                std::uint8_t v = 0; for (int c : M.view.detectors[d]) v ^= flips[std::size_t(c)];
                if (v) fired.push_back(int(d));
            }
            unsigned truth = 0;
            for (std::size_t k = 0; k < no; ++k) {
                std::uint8_t ob = 0; for (int c : obs_bits[k]) ob ^= flips[std::size_t(c)];
                truth |= unsigned(ob) << k;
            }
            const unsigned wrong_b = unsigned(M.joint->decode(fired, bws, DecodeMethod::UnionFind)) ^ truth;
            for (std::size_t k = 0; k < no; ++k) T.batch_err[k] += (wrong_b >> k) & 1;
            T.batch_any += wrong_b != 0;
            for (std::size_t l = 0; l < NL; ++l) {
                const StreamingUnionFind& S = *layouts[l];
                const unsigned wrong = unsigned(S.decode(fired, sws[l], so)) ^ truth;
                for (std::size_t k = 0; k < no; ++k) {
                    const unsigned a = (wrong >> k) & 1, b = (wrong_b >> k) & 1;
                    T.err[l * no + k] += a; T.worse[l * no + k] += a & ~b & 1u; T.better[l * no + k] += b & ~a & 1u;
                }
                T.any[l] += wrong != 0; T.any_worse[l] += wrong != 0 && wrong_b == 0; T.any_better[l] += wrong == 0 && wrong_b != 0;
                T.differ[l] += wrong != wrong_b;
                T.residual[l] += sws[l].residual != 0;
                if (!timing) continue;
                const std::size_t nw = std::size_t(S.n_windows());
                T.windows[l] += long(nw);
                for (std::size_t i = 0; i < nw; ++i) T.empty[l] += sws[l].cleared[i] == 0;
                arrive.resize(nw); cost.resize(nw);
                for (std::size_t m = 0; m < NM; ++m) {
                    const UFCostModel& cm = opt.models[m];
                    for (std::size_t i = 0; i < nw; ++i) {
                        arrive[i] = info[l].arrive_ns[i] * cm.clock_mhz * 1e-3;
                        cost[i] = cm.cycles(sws[l].counts[i], sws[l].cleared[i]);
                        T.wcyc[l * NM + m][cost[i]] += 1;
                    }
                    for (std::size_t u = 0; u < NU; ++u) {
                        LS.run(arrive, cost, deps[l], opt.units[u]);
                        for (std::size_t k = 0; k < no; ++k) {
                            double done = opt.arrival->observable_ns[k] * cm.clock_mhz * 1e-3;
                            for (std::size_t i = 0; i < nw; ++i) if (info[l].commits[k][i]) done = std::max(done, LS.finish[i]);
                            T.dcyc[((l * NM + m) * NU + u) * no + k][std::lround(done)] += 1;
                        }
                    }
                }
            }
        }
#pragma omp critical(qpuforge_surgery_stream)
        {
            auto add = [](std::vector<long>& a, const std::vector<long>& b) { for (std::size_t i = 0; i < a.size(); ++i) a[i] += b[i]; };
            add(tot.err, T.err); add(tot.worse, T.worse); add(tot.better, T.better); add(tot.any, T.any); add(tot.any_worse, T.any_worse);
            add(tot.any_better, T.any_better); add(tot.differ, T.differ); add(tot.residual, T.residual); add(tot.windows, T.windows);
            add(tot.empty, T.empty); add(tot.batch_err, T.batch_err);
            tot.batch_any += T.batch_any;
            for (std::size_t i = 0; i < tot.wcyc.size(); ++i) for (const auto& [v, n] : T.wcyc[i]) tot.wcyc[i][v] += n;
            for (std::size_t i = 0; i < tot.dcyc.size(); ++i) for (const auto& [v, n] : T.dcyc[i]) tot.dcyc[i][v] += n;
        }
    }
    std::vector<SurgeryStreamResult> out(NL);
    for (std::size_t l = 0; l < NL; ++l) {
        const StreamingUnionFind& S = *layouts[l];
        SurgeryStreamResult& r = out[l];
        r.parallel = S.parallel(); r.commit = S.commit(); r.n_windows = S.n_windows();
        if (r.parallel) { r.buffer = S.buffer(); r.gap = S.gap(); } else { r.window = S.window(); r.offset = S.offset(); }
        r.shots = shots;
        for (std::size_t k = 0; k < no; ++k) {
            r.names.push_back(M.exp.observables[std::size_t(M.obs[k])].name);
            r.errors.push_back(tot.err[l * no + k]); r.worse.push_back(tot.worse[l * no + k]); r.better.push_back(tot.better[l * no + k]);
        }
        r.batch_errors = tot.batch_err; r.batch_any = tot.batch_any;
        r.any_errors = tot.any[l]; r.any_worse = tot.any_worse[l]; r.any_better = tot.any_better[l];
        r.differ = tot.differ[l]; r.residual_shots = tot.residual[l]; r.windows = tot.windows[l]; r.windows_empty = tot.empty[l];
        if (timing) r.units = opt.units;
        for (std::size_t m = 0; m < NM; ++m) {
            r.window_cycles.push_back(tot.wcyc[l * NM + m]);
            for (std::size_t j = 0; j < NU * no; ++j) r.decision_cycles.push_back(tot.dcyc[(l * NM + m) * NU * no + j]);
        }
    }
    return out;
}

} // namespace qpuforge
