// qpuforge — quantum error correction on an emulated chip
//
//   memory_experiment   : rotated surface-code memory in the Z or the X basis (prepare |0>_L or |+>_L, R rounds of
//                         stabiliser measurement with mid-circuit measurement + reset of the measure qubits, final
//                         data readout in the same basis)
//   FrameProgram        : Pauli-frame model of the compiled (Clifford) schedule with physics-derived Pauli noise
//                         (Pauli-twirled T1/T_phi, control errors, ZZ crosstalk, readout flips, reset errors)
//   enumerate_faults    : every single fault location -> which detectors / the logical it flips
//   build_dem           : detector error model (graph with fault-probability weights) from those signatures
//   MatchingDecoder     : exact minimum-weight perfect matching for any number of defects (bitmask DP for a few
//                         defects, Edmonds' blossom algorithm beyond; all-pairs shortest paths in the detector graph)
//   run_memory_frame    : fast Monte Carlo of logical error rate (Pauli frames)
//   run_memory_statevector : the same experiment with the exact non-Pauli noise (amplitude damping, coherent ZZ),
//                         one statevector trajectory per shot — used to validate the Pauli-frame approximation
#pragma once
#include "emulator.hpp"
#include "matching.hpp"
#include "surface.hpp"
#include "unionfind.hpp"
#include <chrono>
#include <cstdio>
#include <iterator>
#include <limits>
#include <map>
#include <unordered_map>
#ifdef QPUFORGE_GPU   // opt-in GPU frame sampler (CMake -DQPUFORGE_GPU=ON; docs/design/gpu-frame-sampler.md)
#include "frame_gpu_abi.h"
#include <cstdlib>
#include <mutex>
#endif

namespace qpuforge {

// ================================================================== memory experiment
struct MemoryExperiment {
    Circuit circuit;
    std::vector<std::vector<int>> detectors;   // decoded detectors (stabilisers of the memory basis): XOR of these bits
    std::vector<int> observable;               // the logical operator of the memory basis = XOR of these classical bits
    std::vector<std::string> detector_label;
    std::vector<int> detector_round;           // syndrome round of each detector (rounds = the final data readout)
    std::vector<int> reference;                // noiseless value of each classical bit: 0/1 if deterministic, -1 if random
    int rounds{0}, d{0};
    char basis{'Z'};
};

// basis 'Z': |0>_L, Z-type detectors, logical Z (sensitive to bit flips).
// basis 'X': |+>_L, X-type detectors, logical X (sensitive to phase flips).
inline MemoryExperiment memory_experiment(const SurfaceCode& S, int rounds, char basis = 'Z') {
    if (rounds < 1) throw std::runtime_error("memory experiment needs >= 1 round");
    if (basis != 'Z' && basis != 'X') throw std::runtime_error("memory basis must be 'Z' or 'X'");
    MemoryExperiment E; E.rounds = rounds; E.d = S.d; E.basis = basis;
    Circuit& C = E.circuit;
    C.n = S.n_qubits();
    C.name = std::string("memory-") + basis + " d=" + std::to_string(S.d) + " R=" + std::to_string(rounds);
    for (int q = 0; q < C.n; ++q) C.reset(q);
    if (basis == 'X') for (const auto& dq : S.data) C.h(dq.qubit);
    std::vector<std::vector<int>> mb(S.stabs.size());
    int cb = 0;
    for (int r = 0; r < rounds; ++r) {
        for (const auto& st : S.stabs) C.h(st.qubit);
        for (int step = 0; step < 4; ++step) {
            for (const auto& st : S.stabs) if (st.type == 'X' && st.order[step] >= 0) C.h(S.data[std::size_t(st.order[step])].qubit);
            for (const auto& st : S.stabs) if (st.order[step] >= 0) C.cz(st.qubit, S.data[std::size_t(st.order[step])].qubit);
            for (const auto& st : S.stabs) if (st.type == 'X' && st.order[step] >= 0) C.h(S.data[std::size_t(st.order[step])].qubit);
        }
        for (const auto& st : S.stabs) C.h(st.qubit);
        for (std::size_t s = 0; s < S.stabs.size(); ++s) { C.measure(S.stabs[s].qubit, cb); mb[s].push_back(cb++); }
        if (r + 1 < rounds) for (const auto& st : S.stabs) C.reset(st.qubit);
    }
    std::vector<int> db(S.data.size());
    if (basis == 'X') for (const auto& dq : S.data) C.h(dq.qubit);
    for (std::size_t k = 0; k < S.data.size(); ++k) { C.measure(S.data[k].qubit, cb); db[k] = cb++; }
    // stabilisers of the memory basis are deterministic (+1 -> bit 0); the other type and the data outcomes are random
    E.reference.assign(std::size_t(cb), -1);
    for (std::size_t s = 0; s < S.stabs.size(); ++s) if (S.stabs[s].type == basis) for (int c : mb[s]) E.reference[std::size_t(c)] = 0;
    for (std::size_t s = 0; s < S.stabs.size(); ++s) {
        if (S.stabs[s].type != basis) continue;
        const std::string nm = std::string(1, basis) + "@(" + std::to_string(S.stabs[s].x) + "," + std::to_string(S.stabs[s].y) + ")";
        E.detectors.push_back({mb[s][0]}); E.detector_label.push_back(nm + " r0"); E.detector_round.push_back(0);
        for (int r = 1; r < rounds; ++r) {
            E.detectors.push_back({mb[s][std::size_t(r)], mb[s][std::size_t(r - 1)]});
            E.detector_label.push_back(nm + " r" + std::to_string(r)); E.detector_round.push_back(r);
        }
        std::vector<int> fin{mb[s][std::size_t(rounds - 1)]};
        for (int k : S.stabs[s].support) fin.push_back(db[std::size_t(k)]);
        E.detectors.push_back(fin); E.detector_label.push_back(nm + " final"); E.detector_round.push_back(rounds);
    }
    for (int k : (basis == 'Z' ? S.logical_z : S.logical_x)) E.observable.push_back(db[std::size_t(k)]);
    return E;
}
inline MemoryExperiment memory_z_experiment(const SurfaceCode& S, int rounds) { return memory_experiment(S, rounds, 'Z'); }

// ================================================================== fast RNG for frame sampling
struct Xoshiro256 {
    std::uint64_t s[4];
    explicit Xoshiro256(std::uint64_t seed) {
        for (auto& v : s) { seed += 0x9E3779B97F4A7C15ULL; std::uint64_t z = seed; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; v = z ^ (z >> 31); }
    }
    static std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    std::uint64_t next() {
        const std::uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    double uniform() { return double(next() >> 11) * 0x1.0p-53; }
};

// Counter-based seeding for the frame Monte Carlo (thread-count independent).
//   splitmix64_mix: the SplitMix64 finaliser, a bijection on 64-bit words.
//   frame_shot_seed(seed, shot): the Xoshiro256 seed for one shot. A frame's stream is keyed by mix(seed), so adjacent
//   frame seeds (the review programs use seed + rounds) get unrelated keys; shot k then takes SplitMix64 outputs
//   4k+1 .. 4k+4 of that key's sequence (Xoshiro256's constructor consumes four, one golden-ratio step each). Shots of
//   one frame therefore never share state, and every shot's draws depend only on (seed, shot), not on which thread
//   ran it or in what order. See docs/design/deterministic-mc.md.
inline std::uint64_t splitmix64_mix(std::uint64_t z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31);
}
inline std::uint64_t frame_shot_seed(std::uint64_t seed, std::uint64_t shot) {
    return splitmix64_mix(seed ^ 0x6A09E667F3BCC909ULL) + shot * (4 * 0x9E3779B97F4A7C15ULL);
}
// The impact-injection stream of one shot (ImpactSpec): keyed like frame_shot_seed but on a different constant, so it
// never overlaps the shot's noise stream.
inline std::uint64_t impact_shot_seed(std::uint64_t seed, std::uint64_t shot) {
    return splitmix64_mix(seed ^ 0xBB67AE8584CAA73BULL) + shot * (4 * 0x9E3779B97F4A7C15ULL);
}

// ================================================================== Pauli-frame program
struct FrameProgram {
    // p: readout flip / reset error; ref: noiseless outcome (-1 random); mover/pleak: CZ leakage injection
    struct FOp { Op op; int a{-1}, b{-1}; int quarter{0}; int cbit{-1}; double p{0}; int ref{-1}; int mover{-1}; double pleak{0}; };
    struct Ctrl2 { int a, b; double p; };
    struct ZZTwirl { int a, b; double pa, pb, pab; };                                    // Z_a, Z_b, Z_aZ_b probabilities
    struct Pauli1 { int q; double px, py, pz; };
    struct FMoment {
        std::vector<FOp> ops;
        std::vector<int> ctrl1;
        std::vector<Ctrl2> ctrl2;
        std::vector<int> dqlr;            // data qubits whose leakage-removal pulse follows this slice
        std::vector<int> dqlr_to;         // the measure qubit each of those pulses couples to (same order)
        std::vector<ZZTwirl> zz;
        std::vector<Pauli1> deco;
        std::vector<std::uint8_t> known;  // per qubit during this slice: 0 |0>, 1 |1>, 2 unknown (impact injection)
        double duration_ns{0};
    };
    int n{0}, nclbits{0};
    double p1{0}, p2{0};
    std::vector<FMoment> moments;
    int ignored_exchange_pairs{0};
    double duration_ns{0};
    // leakage model
    bool leakage{false}, reset_removes_leakage{false};
    bool dqlr_transfer{false};            // DQLR moves the leakage onto the measure qubit instead of dumping it
    double leak_1q{0}, transport{0}, dqlr_eff{0}, dqlr_err{0};
    std::vector<double> seep_rate;        // per sim qubit, 1/ns (|2> -> |1> decay, ~2/T1 for a transmon)
};

// reference[cbit] (optional): noiseless outcome if deterministic, used to pick the asymmetric readout flip
// probability P(1|0) or P(0|1); random outcomes use the average.
inline FrameProgram build_frame_program(const Compiled& prog, const NoiseModel& nm, bool noisy = true,
                                        const std::vector<int>& reference = {},
                                        const std::map<int, std::vector<int>>& dqlr_partners = {}) {
    // Noise is converted to Pauli channels with two refinements that matter for QEC circuits:
    //  * state-aware decoherence: while a qubit is in a known computational basis state of the noiseless circuit
    //    (after RESET, before its next non-diagonal gate), amplitude damping is exactly a classical bit flip
    //    (decay from |1>, thermal excitation from |0>) and dephasing does nothing;
    //  * coherent ZZ windows: conditional phases commute with CZ and RZ, so each pair's phase is accumulated until a
    //    non-commuting op (SX, X, MEASURE, RESET) on either qubit and only then Pauli-twirled. A spectator known to be
    //    in |0> makes the phase vanish; one known in |1> turns it into a Z rotation of its partner.
    emu_detail::require_cbits("build_frame_program", prog);
    FrameProgram F;
    const auto sim = sim_index(prog);
    {   // the model has to fit the chip in what is read below
        emu_detail::NoiseReads reads;
        reads.T1 = noisy && (nm.T1 || nm.leakage);   // leakage reads T1 for the seepage rate
        reads.p_thermal = noisy && nm.thermal;
        reads.Tphi = noisy && nm.Tphi;
        reads.readout = noisy && nm.readout;
        reads.zz = noisy && nm.zz;
        reads.exchange = noisy && nm.exchange_on;
        reads.leak_cz = noisy && nm.leakage;
        emu_detail::require_noise_model("build_frame_program", nm, sim.size(), reads);
    }
    F.n = int(prog.active.size());
    F.nclbits = prog.nclbits;
    F.p1 = (noisy && nm.control) ? 1.5 * nm.err_1q_ctrl : 0.0;
    F.p2 = (noisy && nm.control) ? 1.25 * nm.err_2q_ctrl : 0.0;
    F.leakage = noisy && nm.leakage;
    if (F.leakage) {
        F.leak_1q = nm.leak_1q; F.transport = nm.leak_transport; F.reset_removes_leakage = nm.reset_removes_leakage;
        F.dqlr_eff = nm.dqlr ? nm.dqlr_eff : 0.0; F.dqlr_err = nm.dqlr ? nm.dqlr_err : 0.0;
        F.dqlr_transfer = nm.dqlr && nm.dqlr_transfer;
        F.seep_rate.assign(std::size_t(F.n), 0.0);
        for (int k = 0; k < F.n; ++k) {
            const double T1 = nm.T1_ns[std::size_t(prog.active[std::size_t(k)])];
            F.seep_rate[std::size_t(k)] = std::isfinite(T1) ? 2.0 / T1 : 0.0;
        }
    }
    struct ZZPair { int a, b; double rate, phi; };
    std::vector<ZZPair> zz;
    if (noisy && nm.zz)
        for (const auto& [pr, rate] : nm.zz_GHz) {
            const int a = sim[pr.first], b = sim[pr.second];
            if (a >= 0 && b >= 0 && rate != 0) zz.push_back({std::min(a, b), std::max(a, b), rate, 0.0});
        }
    if (noisy && nm.exchange_on)
        for (const auto& [pr, v] : nm.exchange) if (sim[pr.first] >= 0 && sim[pr.second] >= 0) ++F.ignored_exchange_pairs;
    std::vector<std::uint8_t> kn(std::size_t(F.n), 0);   // 0: |0>, 1: |1>, 2: superposition / unknown
    auto twirl_zz = [&](const ZZPair& z, std::vector<FrameProgram::ZZTwirl>& out) {
        if (z.phi == 0) return;
        const double s2 = std::pow(std::sin(z.phi / 2), 2);
        const int ka = kn[std::size_t(z.a)], kb = kn[std::size_t(z.b)];
        if (ka == 0 || kb == 0) return;                                        // conditional phase is the identity
        if (ka == 1 && kb == 1) return;                                        // global phase
        if (ka == 1) { out.push_back({z.a, z.b, 0.0, s2, 0.0}); return; }      // Z rotation of b
        if (kb == 1) { out.push_back({z.a, z.b, s2, 0.0, 0.0}); return; }      // Z rotation of a
        out.push_back({z.a, z.b, s2 / 4, s2 / 4, s2 / 4});
    };
    auto non_diagonal = [](Op op) { return op == Op::SX || op == Op::X || op == Op::MEASURE || op == Op::RESET; };
    for (const auto& m : prog.moments) {
        FrameProgram::FMoment fm;
        fm.duration_ns = m.duration_ns;
        F.duration_ns += m.duration_ns;
        // close ZZ windows of pairs touched by a non-commuting op at the start of this slice
        std::vector<char> touched(std::size_t(F.n), 0);
        for (const auto& g : m.ops) if (non_diagonal(g.op)) touched[std::size_t(sim[g.q[0]])] = 1;
        for (auto& z : zz)
            if (touched[std::size_t(z.a)] || touched[std::size_t(z.b)]) {
                if (!F.moments.empty()) twirl_zz(z, F.moments.back().zz);
                z.phi = 0;
            }
        std::vector<std::pair<int, int>> busy;
        for (auto [a, b] : m.busy) busy.push_back({std::min(sim[a], sim[b]), std::max(sim[a], sim[b])});
        for (const auto& g : m.ops) {
            FrameProgram::FOp o; o.op = g.op; o.a = sim[g.q[0]];
            switch (g.op) {
            case Op::RZ: {
                const double qt = g.theta / (PI / 2);
                const long k = std::lround(qt);
                if (std::abs(qt - double(k)) > 1e-6) throw std::runtime_error("Pauli-frame simulation needs a Clifford circuit (RZ angle not a multiple of pi/2)");
                o.quarter = int(((k % 4) + 4) % 4);
                break;
            }
            case Op::SX: if (noisy) fm.ctrl1.push_back(o.a); kn[std::size_t(o.a)] = 2; break;
            case Op::X: if (noisy) fm.ctrl1.push_back(o.a); if (kn[std::size_t(o.a)] < 2) kn[std::size_t(o.a)] ^= 1; break;
            case Op::CZ:
                o.b = sim[g.q[1]];
                if (noisy) fm.ctrl2.push_back({o.a, o.b, nm.control ? 1.25 * nm.err_2q(g.q[0], g.q[1]) : 0.0});
                if (F.leakage) {
                    auto it = nm.leak_cz.find({std::min(g.q[0], g.q[1]), std::max(g.q[0], g.q[1])});
                    if (it != nm.leak_cz.end()) { o.mover = sim[it->second.first]; o.pleak = it->second.second; }
                }
                if (std::find(busy.begin(), busy.end(), std::make_pair(std::min(o.a, o.b), std::max(o.a, o.b))) == busy.end())
                    busy.push_back({std::min(o.a, o.b), std::max(o.a, o.b)});
                break;
            case Op::MEASURE:
                o.cbit = g.cbit >= 0 ? g.cbit : F.nclbits++;   // -1: a measurement that is not recorded gets a bit of its own
                if (noisy && nm.readout) {
                    const int ref = (g.cbit >= 0 && std::size_t(g.cbit) < reference.size()) ? reference[std::size_t(g.cbit)] : -1;
                    const double p01 = nm.ro01[std::size_t(g.q[0])], p10 = nm.ro10[std::size_t(g.q[0])];
                    o.p = ref == 0 ? p01 : (ref == 1 ? p10 : 0.5 * (p01 + p10));
                }
                o.ref = (g.cbit >= 0 && std::size_t(g.cbit) < reference.size()) ? reference[std::size_t(g.cbit)] : -1;
                break;
            case Op::RESET: {
                o.p = (noisy && nm.reset) ? nm.reset_err : 0.0; kn[std::size_t(o.a)] = 0;
                auto it = dqlr_partners.find(g.q[0]);
                if (F.leakage && nm.dqlr && it != dqlr_partners.end()) for (int dq : it->second) if (sim[dq] >= 0) { fm.dqlr.push_back(sim[dq]); fm.dqlr_to.push_back(o.a); }
                break;
            }
            default: throw std::runtime_error("frame program: unexpected op");
            }
            fm.ops.push_back(o);
        }
        fm.known.assign(kn.begin(), kn.end());
        if (noisy && m.duration_ns > 0) {
            const double tau = m.duration_ns;
            for (auto& z : zz) {
                if (std::find(busy.begin(), busy.end(), std::make_pair(z.a, z.b)) != busy.end()) continue;
                z.phi += 2 * PI * z.rate * tau;
            }
            for (int k = 0; k < F.n; ++k) {
                const int p = prog.active[std::size_t(k)];
                const bool hasT1 = nm.T1 && std::isfinite(nm.T1_ns[std::size_t(p)]);
                const double gamma = hasT1 ? 1 - std::exp(-tau / nm.T1_ns[std::size_t(p)]) : 0.0;
                const double pdown = nm.thermal ? 1 - nm.p_thermal[std::size_t(p)] : 1.0;
                if (kn[std::size_t(k)] == 0) { if (gamma * (1 - pdown) > 0) fm.deco.push_back({k, gamma * (1 - pdown), 0.0, 0.0}); continue; }
                if (kn[std::size_t(k)] == 1) { if (gamma * pdown > 0) fm.deco.push_back({k, gamma * pdown, 0.0, 0.0}); continue; }
                double rate2 = hasT1 ? 0.5 / nm.T1_ns[std::size_t(p)] : 0.0;
                if (nm.Tphi && std::isfinite(nm.Tphi_ns[std::size_t(p)])) rate2 += 1.0 / nm.Tphi_ns[std::size_t(p)];
                const double px = gamma / 4;
                const double pz = std::max(0.0, (1 - std::exp(-tau * rate2)) / 2 - px);
                if (px > 0 || pz > 0) fm.deco.push_back({k, px, px, pz});
            }
        }
        F.moments.push_back(std::move(fm));
    }
    if (!F.moments.empty()) for (auto& z : zz) { twirl_zz(z, F.moments.back().zz); z.phi = 0; }
    return F;
}

namespace frame_detail {
inline void apply_op(const FrameProgram::FOp& o, std::uint8_t* x, std::uint8_t* z, std::uint8_t* flips) {
    switch (o.op) {
    case Op::RZ: if (o.quarter & 1) z[o.a] ^= x[o.a]; break;
    case Op::SX: x[o.a] ^= z[o.a]; break;
    case Op::CZ: { const std::uint8_t xa = x[o.a], xb = x[o.b]; z[o.a] ^= xb; z[o.b] ^= xa; break; }
    case Op::MEASURE: flips[o.cbit] ^= x[o.a]; z[o.a] = 0; break;
    case Op::RESET: x[o.a] = 0; z[o.a] = 0; break;
    default: break;   // X: Pauli frame unchanged
    }
}
inline void apply_pauli(int P, int q, std::uint8_t* x, std::uint8_t* z) {   // 1=X 2=Y 3=Z
    if (P == 1 || P == 2) x[q] ^= 1;
    if (P == 2 || P == 3) z[q] ^= 1;
}
} // namespace frame_detail

// ================================================================== single-fault signatures and detector error model
struct FaultSignature {
    std::vector<int> dets;
    bool obs{false};
    double p{0};
    int moment{0};
    std::string what;
    int channel{-1};   // number of the noise channel (one location of the circuit) that this is an outcome of; a shot has
                       // at most one outcome of a channel. -1: a mechanism made by hand, on its own
};

// Straightforward version: every fault is propagated through every later operation of the whole chip. Kept as the
// reference that the fast enumeration below is tested against.
inline std::vector<FaultSignature> enumerate_faults_reference(const FrameProgram& F, const MemoryExperiment& E) {
    std::vector<FaultSignature> out;
    std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1)));
    auto evaluate = [&](FaultSignature& s) {
        for (std::size_t d = 0; d < E.detectors.size(); ++d) {
            std::uint8_t v = 0; for (int c : E.detectors[d]) v ^= flips[std::size_t(c)];
            if (v) s.dets.push_back(int(d));
        }
        std::uint8_t o = 0; for (int c : E.observable) o ^= flips[std::size_t(c)];
        s.obs = o;
    };
    auto propagate = [&](std::size_t from_moment) {   // inject already placed in x/z after the ops of from_moment
        for (std::size_t m = from_moment + 1; m < F.moments.size(); ++m)
            for (const auto& o : F.moments[m].ops) frame_detail::apply_op(o, x.data(), z.data(), flips.data());
    };
    int channel = -1;
    auto inject = [&](std::size_t m, const std::vector<std::pair<int, int>>& paulis, double p, const std::string& what) {
        if (p <= 0) return;
        std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0);
        for (auto [P, q] : paulis) frame_detail::apply_pauli(P, q, x.data(), z.data());
        propagate(m);
        FaultSignature s; s.p = p; s.moment = int(m); s.what = what; s.channel = channel;
        evaluate(s);
        out.push_back(std::move(s));
    };
    for (std::size_t m = 0; m < F.moments.size(); ++m) {
        const auto& fm = F.moments[m];
        for (const auto& o : fm.ops) {
            if (o.op == Op::MEASURE && o.p > 0) {
                std::fill(flips.begin(), flips.end(), 0);
                flips[std::size_t(o.cbit)] = 1;
                FaultSignature s; s.p = o.p; s.moment = int(m); s.what = "readout flip q" + std::to_string(o.a); s.channel = ++channel;
                evaluate(s);
                out.push_back(std::move(s));
            }
            if (o.op == Op::RESET) { ++channel; inject(m, {{1, o.a}}, o.p, "reset error q" + std::to_string(o.a)); }
        }
        for (int q : fm.ctrl1) { ++channel; for (int P = 1; P <= 3; ++P) inject(m, {{P, q}}, F.p1 / 3, "1q control q" + std::to_string(q)); }
        for (const auto& c2 : fm.ctrl2) {
            ++channel;
            for (int k = 1; k < 16; ++k) {
                std::vector<std::pair<int, int>> ps;
                if (k % 4) ps.push_back({k % 4, c2.a});
                if (k / 4) ps.push_back({k / 4, c2.b});
                inject(m, ps, c2.p / 15, "CZ control q" + std::to_string(c2.a) + ",q" + std::to_string(c2.b));
            }
        }
        if (F.dqlr_err > 0) for (int q : fm.dqlr) { ++channel; for (int P = 1; P <= 3; ++P) inject(m, {{P, q}}, F.dqlr_err / 3, "DQLR q" + std::to_string(q)); }
        for (const auto& t : fm.zz) {
            ++channel;
            inject(m, {{3, t.a}}, t.pa, "ZZ");
            inject(m, {{3, t.b}}, t.pb, "ZZ");
            inject(m, {{3, t.a}, {3, t.b}}, t.pab, "ZZ");
        }
        for (const auto& dq : fm.deco) {
            ++channel;
            inject(m, {{1, dq.q}}, dq.px, "decoherence q" + std::to_string(dq.q));
            inject(m, {{2, dq.q}}, dq.py, "decoherence q" + std::to_string(dq.q));
            inject(m, {{3, dq.q}}, dq.pz, "decoherence q" + std::to_string(dq.q));
        }
    }
    return out;
}

namespace frame_detail {
// One single-fault mechanism: Paulis placed after the operations of `moment` (kind 0) or a readout flip (kind 1).
// owner: the qubits of the operation the fault belongs to (both qubits of a CZ, even for a Pauli on one of them).
// channel: as in FaultSignature.
struct FaultDesc { int moment; int kind; int cbit; int np; int P[2]; int q[2]; double p; std::string what; int owner[2]{-1, -1}; int channel{-1}; };

// Every fault mechanism of the program, in the order of enumerate_faults_reference.
inline std::vector<FaultDesc> list_faults(const FrameProgram& F) {
    std::vector<FaultDesc> list;
    int channel = -1;   // the channel whose outcomes are being listed
    auto pauli = [&](std::size_t m, std::initializer_list<std::pair<int, int>> ps, double p, std::string what, int oa = -1, int ob = -1) {
        if (p <= 0) return;
        FaultDesc d{int(m), 0, -1, 0, {0, 0}, {0, 0}, p, std::move(what)};
        for (auto [P, q] : ps) { d.P[d.np] = P; d.q[d.np] = q; ++d.np; }
        d.owner[0] = oa >= 0 ? oa : d.q[0]; d.owner[1] = oa >= 0 ? ob : (d.np > 1 ? d.q[1] : -1);
        d.channel = channel;
        list.push_back(std::move(d));
    };
    for (std::size_t m = 0; m < F.moments.size(); ++m) {
        const auto& fm = F.moments[m];
        for (const auto& o : fm.ops) {
            if (o.op == Op::MEASURE && o.p > 0) list.push_back({int(m), 1, o.cbit, 0, {0, 0}, {0, 0}, o.p, "readout flip q" + std::to_string(o.a), {o.a, -1}, ++channel});
            if (o.op == Op::RESET) { ++channel; pauli(m, {{1, o.a}}, o.p, "reset error q" + std::to_string(o.a)); }
        }
        for (int q : fm.ctrl1) { ++channel; for (int P = 1; P <= 3; ++P) pauli(m, {{P, q}}, F.p1 / 3, "1q control q" + std::to_string(q)); }
        for (const auto& c2 : fm.ctrl2) {
            ++channel;
            for (int k = 1; k < 16; ++k) {
                const std::string what = "CZ control q" + std::to_string(c2.a) + ",q" + std::to_string(c2.b);
                if (k % 4 && k / 4) pauli(m, {{k % 4, c2.a}, {k / 4, c2.b}}, c2.p / 15, what, c2.a, c2.b);
                else if (k % 4) pauli(m, {{k % 4, c2.a}}, c2.p / 15, what, c2.a, c2.b);
                else pauli(m, {{k / 4, c2.b}}, c2.p / 15, what, c2.a, c2.b);
            }
        }
        if (F.dqlr_err > 0) for (int q : fm.dqlr) { ++channel; for (int P = 1; P <= 3; ++P) pauli(m, {{P, q}}, F.dqlr_err / 3, "DQLR q" + std::to_string(q)); }
        for (const auto& t : fm.zz) {
            ++channel;
            pauli(m, {{3, t.a}}, t.pa, "ZZ");
            pauli(m, {{3, t.b}}, t.pb, "ZZ");
            pauli(m, {{3, t.a}, {3, t.b}}, t.pab, "ZZ");
        }
        for (const auto& dq : fm.deco) {
            ++channel;
            pauli(m, {{1, dq.q}}, dq.px, "decoherence q" + std::to_string(dq.q));
            pauli(m, {{2, dq.q}}, dq.py, "decoherence q" + std::to_string(dq.q));
            pauli(m, {{3, dq.q}}, dq.pz, "decoherence q" + std::to_string(dq.q));
        }
    }
    return list;
}

// Index of a program for sparse propagation: operations of each moment by qubit (in program order), the moments in
// which each qubit has an operation, detectors of each classical bit, observable membership.
struct SparseIndex {
    std::size_t nq{0}, nm{0}, ncl{0}, ndet{0};
    std::vector<std::vector<std::vector<int>>> ops_of;
    std::vector<std::vector<int>> active, dets_of;
    std::vector<char> in_obs;
    SparseIndex(const FrameProgram& F, const MemoryExperiment& E)
        : nq(std::size_t(F.n)), nm(F.moments.size()), ncl(std::size_t(std::max(F.nclbits, 1))), ndet(E.detectors.size()) {
        ops_of.assign(nm, std::vector<std::vector<int>>(nq));
        for (std::size_t m = 0; m < nm; ++m)
            for (std::size_t k = 0; k < F.moments[m].ops.size(); ++k) {
                const auto& o = F.moments[m].ops[k];
                ops_of[m][std::size_t(o.a)].push_back(int(k));
                if (o.op == Op::CZ) ops_of[m][std::size_t(o.b)].push_back(int(k));
            }
        dets_of.assign(ncl, {});
        for (std::size_t d = 0; d < E.detectors.size(); ++d) for (int c : E.detectors[d]) dets_of[std::size_t(c)].push_back(int(d));
        in_obs.assign(ncl, 0);
        for (int c : E.observable) in_obs[std::size_t(c)] ^= 1;
        active.assign(nq, {});
        for (std::size_t m = 0; m < nm; ++m) for (std::size_t q = 0; q < nq; ++q) if (!ops_of[m][q].empty()) active[q].push_back(int(m));
    }
};

// Per-thread workspace: a sparse Pauli frame. Only the operations on qubits that carry a Pauli are applied, and
// moments without an operation on those qubits are skipped altogether.
struct SparseFrame {
    const FrameProgram* F;
    const SparseIndex* I;
    std::vector<std::uint8_t> x, z, flips, dpar;
    std::vector<char> in_sup;
    std::vector<std::size_t> next_of;                        // per qubit: index into active[q] of its next moment
    std::vector<int> sup, cb_touched, det_touched, pending, extra;
    int cur{0};                                              // the last moment processed
    std::uint8_t obs{0};
    long steps{0};                                           // moments processed (a work count for tests)
    SparseFrame(const FrameProgram& F_, const SparseIndex& I_)
        : F(&F_), I(&I_), x(I_.nq, 0), z(I_.nq, 0), flips(I_.ncl, 0), dpar(I_.ndet, 0), in_sup(I_.nq, 0), next_of(I_.nq, 0) {}
    void add(int q) {
        if (in_sup[std::size_t(q)]) return;
        in_sup[std::size_t(q)] = 1; sup.push_back(q);
        const auto& a = I->active[std::size_t(q)];
        next_of[std::size_t(q)] = std::size_t(std::upper_bound(a.begin(), a.end(), cur) - a.begin());
    }
    void place(int P, int q) { apply_pauli(P, q, x.data(), z.data()); add(q); }
    // apply the moments cur+1 .. stop (inclusive)
    void run(int stop) {
        const int none = std::numeric_limits<int>::max();
        for (;;) {
            // the next moment with an operation on a qubit that carries a Pauli
            int nxt = none;
            for (int q : sup) {
                if (!(x[std::size_t(q)] | z[std::size_t(q)])) continue;
                const auto& a = I->active[std::size_t(q)];
                std::size_t& p = next_of[std::size_t(q)];
                while (p < a.size() && a[p] <= cur) ++p;
                if (p < a.size()) nxt = std::min(nxt, a[p]);
            }
            if (nxt == none || nxt > stop) { cur = std::max(cur, stop); return; }
            cur = nxt;
            ++steps;
            const std::size_t m = std::size_t(cur);
            // operations of this moment on the qubits that carry a Pauli, in program order; a CZ can bring its
            // partner in, whose later operations in the same moment then join the list
            pending.clear();
            for (int q : sup) if (x[std::size_t(q)] | z[std::size_t(q)]) for (int k : I->ops_of[m][std::size_t(q)]) pending.push_back(k);
            std::sort(pending.begin(), pending.end());
            pending.erase(std::unique(pending.begin(), pending.end()), pending.end());
            for (std::size_t n = 0; n < pending.size(); ++n) {
                const int k = pending[n];
                const auto& o = F->moments[m].ops[std::size_t(k)];
                if (o.op == Op::CZ) {
                    for (int q : {o.a, o.b}) {
                        add(q);
                        extra.clear();
                        for (int k2 : I->ops_of[m][std::size_t(q)])
                            if (k2 > k && !std::binary_search(pending.begin() + std::ptrdiff_t(n) + 1, pending.end(), k2)) extra.push_back(k2);
                        if (!extra.empty()) {
                            pending.insert(pending.end(), extra.begin(), extra.end());
                            std::sort(pending.begin() + std::ptrdiff_t(n) + 1, pending.end());
                        }
                    }
                } else if (o.op == Op::MEASURE) cb_touched.push_back(o.cbit);
                apply_op(o, x.data(), z.data(), flips.data());
            }
        }
    }
    void flip_bit(int c) { flips[std::size_t(c)] ^= 1; cb_touched.push_back(c); }
    void toggle_det(int d) { if (!dpar[std::size_t(d)]) det_touched.push_back(d); dpar[std::size_t(d)] ^= 1; }
    // fold the flipped classical bits into detector parities and the observable
    void fold_bits() {
        for (int c : cb_touched) if (flips[std::size_t(c)]) {
            flips[std::size_t(c)] = 0;                                   // also clears duplicates in cb_touched
            obs ^= std::uint8_t(I->in_obs[std::size_t(c)]);
            for (int dt : I->dets_of[std::size_t(c)]) toggle_det(dt);
        }
        cb_touched.clear();
    }
    // the fired detectors (ascending); clears the detector parities
    void take_dets(std::vector<int>& out) {
        std::sort(det_touched.begin(), det_touched.end());
        det_touched.erase(std::unique(det_touched.begin(), det_touched.end()), det_touched.end());
        for (int dt : det_touched) { if (dpar[std::size_t(dt)]) out.push_back(dt); dpar[std::size_t(dt)] = 0; }
        det_touched.clear();
    }
    void clear_frame() {
        for (int q : sup) { x[std::size_t(q)] = 0; z[std::size_t(q)] = 0; in_sup[std::size_t(q)] = 0; }
        sup.clear();
    }
};
} // namespace frame_detail

// Sparse version, same output in the same order. A single fault touches a handful of qubits, so only the operations
// on the qubits that currently carry a Pauli are applied, and only the detectors of the classical bits it flipped are
// evaluated. Moments without an operation on those qubits are skipped altogether: a chip with per-pair CZ durations
// is cut into several times more time slices than it has gate layers, and most of them only carry idle noise.
// A data-qubit Pauli survives every later round, so each fault still costs time proportional to the rounds after it
// and the whole enumeration is quadratic in the number of rounds. Kept for timing comparisons (enumerate_faults is
// the linear-time version).
// steps (optional): total time slices processed, a deterministic work count.
inline std::vector<FaultSignature> enumerate_faults_direct(const FrameProgram& F, const MemoryExperiment& E, long* steps = nullptr) {
    const auto list = frame_detail::list_faults(F);
    const frame_detail::SparseIndex I(F, E);
    std::vector<FaultSignature> out(list.size());
    long total = 0;
#pragma omp parallel reduction(+ : total)
    {
        frame_detail::SparseFrame S(F, I);
#pragma omp for schedule(dynamic, 256)
        for (long i = 0; i < long(list.size()); ++i) {
            const auto& d = list[std::size_t(i)];
            S.cur = d.moment;
            if (d.kind == 1) S.flip_bit(d.cbit);
            else {
                for (int k = 0; k < d.np; ++k) S.place(d.P[k], d.q[k]);
                S.run(int(I.nm) - 1);
            }
            S.fold_bits();
            FaultSignature s; s.p = d.p; s.moment = d.moment; s.what = d.what; s.channel = d.channel;
            S.take_dets(s.dets);
            s.obs = S.obs != 0;
            S.obs = 0;
            S.clear_frame();
            out[std::size_t(i)] = std::move(s);
        }
        total += S.steps;
    }
    if (steps) *steps = total;
    return out;
}

// Linear-time version, same output in the same order (docs/design/linear-fault-enumeration.md).
// Pauli-frame propagation is linear over GF(2), so the effect of a frame on the rest of the circuit is the XOR of the
// effects of its single-qubit X and Z components. The program is cut after every moment that contains a measurement.
// For each cut c and each qubit q, tail[c][q][X or Z] holds the detectors and the logical flipped by that one Pauli,
// placed after cut c, from there to the end of the program. The tails are built backwards: propagate the Pauli to the
// next cut, collect the bits it flips there, and XOR in the tails of whatever frame is left. A fault is then
// propagated only to the first cut at or after it and finished with tails. Each propagation spans one segment (about
// one QEC round), so the enumeration costs O(rounds x faults per round) instead of O(rounds^2 x faults per round).
// steps (optional): total time slices processed (tails and faults), a deterministic work count.
// fault_signatures: the same computation for any list of mechanisms (enumerate_faults passes list_faults(F); the
// derived herald weights add single Paulis at the places where a leaked qubit acts).
inline std::vector<FaultSignature> fault_signatures(const FrameProgram& F, const MemoryExperiment& E,
                                                    const std::vector<frame_detail::FaultDesc>& list, long* steps = nullptr) {
    const frame_detail::SparseIndex I(F, E);
    std::vector<int> cuts;                                       // moments that contain a measurement
    for (std::size_t m = 0; m < I.nm; ++m)
        for (const auto& o : F.moments[m].ops) if (o.op == Op::MEASURE) { cuts.push_back(int(m)); break; }
    const std::size_t nc = cuts.size();
    std::vector<int> cut_at(I.nm, -1);                           // index of the first cut at or after moment m
    for (std::size_t m = 0, k = 0; m < I.nm; ++m) { while (k < nc && cuts[k] < int(m)) ++k; cut_at[m] = k < nc ? int(k) : -1; }
    struct Tail { std::vector<int> dets; std::uint8_t obs{0}; };
    std::vector<Tail> tail(nc * I.nq * 2);
    auto tail_of = [&](std::size_t c, int q, int t) -> Tail& { return tail[(c * I.nq + std::size_t(q)) * 2 + std::size_t(t)]; };
    // finish a frame that has been propagated up to cut c: XOR in the tails of its remaining Paulis
    auto finish = [&](frame_detail::SparseFrame& S, int c) {
        if (c < 0) return;
        for (int q : S.sup)
            for (int t = 0; t < 2; ++t) {
                if (!(t == 0 ? S.x[std::size_t(q)] : S.z[std::size_t(q)])) continue;
                const Tail& T = tail_of(std::size_t(c), q, t);
                S.obs ^= T.obs;
                for (int dt : T.dets) S.toggle_det(dt);
            }
    };
    // propagate the frame in S from moment `from` to the first cut after it (or the end), fold, finish with tails
    auto segment = [&](frame_detail::SparseFrame& S, int next_cut) {
        S.run(next_cut >= 0 ? cuts[std::size_t(next_cut)] : int(I.nm) - 1);
        S.fold_bits();
        finish(S, next_cut);
    };
    // one workspace per thread for all levels (allocating it per level would cost O(rounds^2)); the implicit barrier
    // at the end of each omp for orders the levels
    long total = 0;
#pragma omp parallel reduction(+ : total)
    {
        frame_detail::SparseFrame S(F, I);
        for (std::size_t c = nc; c-- > 0;) {
            const int next = c + 1 < nc ? int(c + 1) : -1;
#pragma omp for schedule(dynamic, 8)
            for (long j = 0; j < long(I.nq * 2); ++j) {
                const int q = int(j / 2), t = int(j % 2);
                S.cur = cuts[c];
                S.place(t == 0 ? 1 : 3, q);
                segment(S, next);
                Tail& T = tail_of(c, q, t);
                S.take_dets(T.dets);
                T.obs = S.obs; S.obs = 0;
                S.clear_frame();
            }
        }
        total += S.steps;
    }
    std::vector<FaultSignature> out(list.size());
#pragma omp parallel reduction(+ : total)
    {
        frame_detail::SparseFrame S(F, I);
#pragma omp for schedule(dynamic, 256)
        for (long i = 0; i < long(list.size()); ++i) {
            const auto& d = list[std::size_t(i)];
            S.cur = d.moment;
            if (d.kind == 1) { S.flip_bit(d.cbit); S.fold_bits(); }
            else {
                for (int k = 0; k < d.np; ++k) S.place(d.P[k], d.q[k]);
                const int c = cut_at[std::size_t(d.moment)];
                if (c >= 0 && cuts[std::size_t(c)] == d.moment) finish(S, c);   // placed right after a cut
                else segment(S, c);
            }
            FaultSignature s; s.p = d.p; s.moment = d.moment; s.what = d.what; s.channel = d.channel;
            S.take_dets(s.dets);
            s.obs = S.obs != 0;
            S.obs = 0;
            S.clear_frame();
            out[std::size_t(i)] = std::move(s);
        }
        total += S.steps;
    }
    if (steps) *steps = total;
    return out;
}
inline std::vector<FaultSignature> enumerate_faults(const FrameProgram& F, const MemoryExperiment& E, long* steps = nullptr) {
    return fault_signatures(F, E, frame_detail::list_faults(F), steps);
}

struct DEMEdge { int a, b; bool obs; double p; };   // b = -1: boundary
struct DetectorErrorModel {
    int n_det{0};
    std::vector<DEMEdge> edges;
    int hyperedge_faults{0};          // faults flipping > 2 decoded detectors (dropped from the graph)
    double hyperedge_p{0};            // their summed probability (error mass the decoder cannot see)
    int undetectable_logical{0};      // faults flipping the logical but no detector (distance-killing; must be 0)
};

inline DetectorErrorModel build_dem(const std::vector<FaultSignature>& faults, int n_det) {
    DetectorErrorModel M; M.n_det = n_det;
    std::map<std::tuple<int, int, int>, double> acc;
    for (const auto& f : faults) {
        if (f.dets.empty()) { if (f.obs) ++M.undetectable_logical; continue; }
        if (f.dets.size() > 2) { ++M.hyperedge_faults; M.hyperedge_p += f.p; continue; }
        const int a = f.dets[0], b = f.dets.size() == 2 ? f.dets[1] : -1;
        auto key = std::make_tuple(a, b, int(f.obs));
        double& p = acc[key];
        p = p * (1 - f.p) + f.p * (1 - p);
    }
    for (const auto& [k, p] : acc) M.edges.push_back({std::get<0>(k), std::get<1>(k), std::get<2>(k) != 0, p});
    return M;
}

// ================================================================== minimum-weight perfect matching decoder
// Defects are matched to each other or to the boundary along all-pairs shortest paths of the detector graph (the
// boundary is a node of that graph, so "both to the boundary" is one of the paths between two defects).
//   DP       exact bitmask dynamic programme, O(2^k k): fastest for a few defects
//   Blossom  exact for any number of defects (matching.hpp), O(k^3)
//   Auto     DP up to dp_max defects, blossom beyond
//   Greedy   closest-pair heuristic (not exact)
//   Legacy   the v0.3 behaviour, DP up to 22 defects and greedy beyond; kept for regression comparisons
//   UnionFind  weighted union-find (unionfind.hpp): almost-linear time, not exact; the real-time candidate
enum class DecodeMethod { Auto, DP, Blossom, Greedy, Legacy, UnionFind };

struct DecodeScratch {
    std::vector<double> cost;
    std::vector<int> choice, nodes;
    BlossomMatcher bm;
    std::vector<BlossomMatcher::W> w;
    UFScratch uf;
    StreamScratch stream;
    struct Herald { std::vector<std::pair<int, double>> scaled; std::vector<int> term; std::vector<double> d; std::vector<std::uint8_t> p; } herald;
    double weight{0};                          // total weight of the last matching
    DecodeMethod used{DecodeMethod::Auto};     // what the last call ran
};

class MatchingDecoder {
public:
    explicit MatchingDecoder(const DetectorErrorModel& M) : MatchingDecoder(M.n_det, M.edges) {}
    // From an edge list (a, b or -1 for the boundary, obs, p). obs may be a mask of up to 8 observables instead of one
    // flag: decode() then returns the XOR of the masks along the matching, one bit per observable (surgery.hpp).
    template <class EdgeList>
    MatchingDecoder(int n_det, const EdgeList& edges) : N_(n_det), V_(n_det + 1), uf_(n_det, edges) {
        const double INF = 1e300;
        dist_.assign(std::size_t(V_) * V_, INF);
        par_.assign(std::size_t(V_) * V_, 0);
        for (int i = 0; i < V_; ++i) dist_[idx(i, i)] = 0;
        for (const auto& e : edges) {
            const double p = std::clamp(e.p, 1e-15, 0.5 - 1e-12);
            const double w = std::log((1 - p) / p);
            const int u = e.a, v = e.b < 0 ? N_ : e.b;
            if (w < dist_[idx(u, v)]) { dist_[idx(u, v)] = dist_[idx(v, u)] = w; par_[idx(u, v)] = par_[idx(v, u)] = std::uint8_t(e.obs); }
        }
        for (int k = 0; k < V_; ++k) for (int i = 0; i < V_; ++i) {
            const double dik = dist_[idx(i, k)];
            if (dik >= INF) continue;
            for (int j = 0; j < V_; ++j) {
                const double c = dik + dist_[idx(k, j)];
                if (c < dist_[idx(i, j)]) { dist_[idx(i, j)] = c; par_[idx(i, j)] = par_[idx(i, k)] ^ par_[idx(k, j)]; }
            }
        }
        double mx = 1;
        for (double v : dist_) if (v < INF) mx = std::max(mx, v);
        cap_ = 4 * mx + 16;                    // stands in for "unreachable" in the integer matching
    }
    int n_detectors() const { return N_; }
    double dist(int a, int b) const { return dist_[idx(a, b < 0 ? N_ : b)]; }   // b = -1: the boundary
    void set_dp_max(int k) { dp_max_ = std::clamp(k, 0, 24); }
    const UnionFindDecoder& union_find() const { return uf_; }
    int dp_max() const { return dp_max_; }

    // predicted logical flip for a set of fired detectors
    int decode(const std::vector<int>& def, DecodeScratch& ws, DecodeMethod method = DecodeMethod::Auto) const {
        const int k = int(def.size());
        ws.weight = 0; ws.used = method;
        if (method == DecodeMethod::UnionFind) {
            const int parity = uf_.decode(def, ws.uf);
            for (int e : ws.uf.correction) ws.weight += uf_.edge[std::size_t(e)].w;
            return parity;
        }
        if (k == 0) return 0;
        auto D = [&](int i, int j) { return dist_[idx(i < k ? def[std::size_t(i)] : N_, j < k ? def[std::size_t(j)] : N_)]; };
        auto P = [&](int i, int j) { return int(par_[idx(i < k ? def[std::size_t(i)] : N_, j < k ? def[std::size_t(j)] : N_)]); };
        return match(k, D, P, ws, method);
    }

    // Edges touched by heralds in the "detector" rule: for each heralded bit, given as the detectors built from it (one
    // or two; -1 for none), the edge joining them (that bit's measurement error) gets `erase_factor`, every other edge
    // touching one of them `touch_factor`. Appends (edge, factor) to out.
    void herald_touch_edges(const std::vector<std::pair<int, int>>& heralded, double erase_factor, double touch_factor,
                            std::vector<std::pair<int, double>>& out) const {
        for (auto [a, b] : heralded) {
            const int ro = b >= 0 ? uf_.edge_index(a, b) : uf_.edge_index(a, -1);
            for (int h : {a, b}) {
                if (h < 0) continue;
                for (int e : uf_.incident(h)) out.push_back({e, e == ro ? erase_factor : touch_factor});
            }
        }
    }

    // Decoding with modified edge weights, for heralds (leakage seen by 3-state readout, docs/design/heralded-leakage.md):
    // scaled lists (edge index of union_find().edge, factor); each edge's weight is multiplied by its smallest listed
    // factor (0: erased, the edge is free). Shortest paths of the modified graph between the defects are the closure of
    // the static all-pairs distances and the modified edges, taken over the defects, the modified edges' ends and the
    // boundary (Floyd-Warshall on that small set), so the matching stays exact on the modified graph. The union-find
    // decoder takes the modified lengths directly.
    int decode_scaled(const std::vector<int>& def, const std::vector<std::pair<int, double>>& scaled, DecodeScratch& ws,
                      DecodeMethod method = DecodeMethod::Auto) const {
        if (scaled.empty()) return decode(def, ws, method);
        ws.weight = 0; ws.used = method;
        auto& H = ws.herald;
        H.scaled = scaled;
        std::sort(H.scaled.begin(), H.scaled.end());
        {
            std::size_t w = 0;
            for (std::size_t i = 0; i < H.scaled.size(); ++i)
                if (w > 0 && H.scaled[w - 1].first == H.scaled[i].first) H.scaled[w - 1].second = std::min(H.scaled[w - 1].second, H.scaled[i].second);
                else H.scaled[w++] = H.scaled[i];
            H.scaled.resize(w);
            // edges left at their own weight need no work
            w = 0;
            for (std::size_t i = 0; i < H.scaled.size(); ++i) if (H.scaled[i].second < 1.0) H.scaled[w++] = H.scaled[i];
            H.scaled.resize(w);
        }
        if (H.scaled.empty()) return decode(def, ws, method);
        if (method == DecodeMethod::UnionFind) {
            const int parity = uf_.decode(def, ws.uf, &H.scaled);
            for (int e : ws.uf.correction) ws.weight += uf_.edge[std::size_t(e)].w;
            return parity;
        }
        const int k = int(def.size());
        if (k == 0) return 0;
        // terminals: the defects (0..k-1), the boundary (k), then the ends of the modified edges
        H.term.assign(def.begin(), def.end());
        H.term.push_back(N_);
        for (const auto& ef : H.scaled) for (int v : {uf_.edge[std::size_t(ef.first)].u, uf_.edge[std::size_t(ef.first)].v}) H.term.push_back(v);
        std::sort(H.term.begin() + k + 1, H.term.end());
        H.term.erase(std::unique(H.term.begin() + k + 1, H.term.end()), H.term.end());
        // drop extra terminals that are defects or the boundary already
        {
            std::size_t w = std::size_t(k) + 1;
            for (std::size_t i = w; i < H.term.size(); ++i) {
                const int v = H.term[i];
                if (v == N_ || std::find(def.begin(), def.end(), v) != def.end()) continue;
                H.term[w++] = v;
            }
            H.term.resize(w);
        }
        const std::size_t T = H.term.size();
        H.d.assign(T * T, 0.0); H.p.assign(T * T, 0);
        for (std::size_t i = 0; i < T; ++i) for (std::size_t j = 0; j < T; ++j) { H.d[i * T + j] = dist_[idx(H.term[i], H.term[j])]; H.p[i * T + j] = par_[idx(H.term[i], H.term[j])]; }
        auto pos = [&](int v) { return std::size_t(std::find(H.term.begin(), H.term.end(), v) - H.term.begin()); };
        for (const auto& ef : H.scaled) {
            const auto& E = uf_.edge[std::size_t(ef.first)];
            const std::size_t i = pos(E.u), j = pos(E.v);
            const double w = ef.second * E.w;
            if (w < H.d[i * T + j]) { H.d[i * T + j] = H.d[j * T + i] = w; H.p[i * T + j] = H.p[j * T + i] = E.obs; }
        }
        for (std::size_t m = 0; m < T; ++m) for (std::size_t i = 0; i < T; ++i) {
            const double dim = H.d[i * T + m];
            for (std::size_t j = 0; j < T; ++j) {
                const double c = dim + H.d[m * T + j];
                if (c < H.d[i * T + j]) { H.d[i * T + j] = c; H.p[i * T + j] = H.p[i * T + m] ^ H.p[m * T + j]; }
            }
        }
        auto D = [&](int i, int j) { return H.d[std::size_t(i) * T + std::size_t(j)]; };
        auto P = [&](int i, int j) { return int(H.p[std::size_t(i) * T + std::size_t(j)]); };
        return match(k, D, P, ws, method);
    }

private:
    int N_, V_, dp_max_{8};        // measured crossover: the DP wins only up to about 8 defects
    double cap_{0};
    UnionFindDecoder uf_;
    std::vector<double> dist_;
    std::vector<std::uint8_t> par_;
    std::size_t idx(int i, int j) const { return std::size_t(i) * std::size_t(V_) + std::size_t(j); }

    // Matching of k defects on a distance oracle D(i, j) and parity oracle P(i, j) over local indices 0..k-1, with k
    // the boundary.
    template <class Dist, class Par>
    int match(int k, const Dist& D, const Par& P, DecodeScratch& ws, DecodeMethod method) const {
        if (method == DecodeMethod::Legacy) method = k > 22 ? DecodeMethod::Greedy : DecodeMethod::DP;
        if (method == DecodeMethod::Auto) method = k <= dp_max_ ? DecodeMethod::DP : DecodeMethod::Blossom;
        if (method == DecodeMethod::DP && k > 24) method = DecodeMethod::Blossom;   // the DP table would not fit
        ws.used = method;
        if (method == DecodeMethod::Greedy) return greedy(k, D, P, ws.weight);
        if (method == DecodeMethod::Blossom) return blossom(k, D, P, ws);
        return dp(k, D, P, ws);
    }
    template <class Dist, class Par>
    int dp(int k, const Dist& D, const Par& P, DecodeScratch& ws) const {
        auto& cost = ws.cost; auto& choice = ws.choice;
        const std::size_t full = (std::size_t(1) << k) - 1;
        cost.assign(full + 1, 0.0);
        choice.assign(full + 1, -1);
        for (std::size_t mask = 1; mask <= full; ++mask) {
            int i = 0; while (!((mask >> i) & 1)) ++i;
            const std::size_t rest = mask & ~(std::size_t(1) << i);
            double best = D(i, k) + cost[rest];
            int ch = -1;
            for (int j = i + 1; j < k; ++j) {
                if (!((rest >> j) & 1)) continue;
                const double c = D(i, j) + cost[rest & ~(std::size_t(1) << j)];
                if (c < best) { best = c; ch = j; }
            }
            cost[mask] = best; choice[mask] = ch;
        }
        ws.weight = cost[full];
        int parity = 0;
        std::size_t mask = full;
        while (mask) {
            int i = 0; while (!((mask >> i) & 1)) ++i;
            const int ch = choice[mask];
            if (ch < 0) { parity ^= P(i, k); mask &= ~(std::size_t(1) << i); }
            else { parity ^= P(i, ch); mask &= ~((std::size_t(1) << i) | (std::size_t(1) << ch)); }
        }
        return parity;
    }
    // Perfect matching of the defects (plus the boundary node when their number is odd) on the complete graph of
    // shortest-path distances. Distances are scaled to integers; subtracting them from a constant larger than any
    // matching's total turns "minimum-weight perfect" into "maximum-weight".
    template <class Dist, class Par>
    int blossom(int k, const Dist& D, const Par& P, DecodeScratch& ws) const {
        using W = BlossomMatcher::W;
        ws.nodes.resize(std::size_t(k));
        for (int i = 0; i < k; ++i) ws.nodes[std::size_t(i)] = i;
        if (k % 2) ws.nodes.push_back(k);
        const int n = int(ws.nodes.size());
        const std::size_t sn = std::size_t(n);
        const double scale = 1048576.0;
        ws.w.assign(sn * sn, 0);
        W wmax = 0;
        for (std::size_t i = 0; i < sn; ++i) for (std::size_t j = i + 1; j < sn; ++j) {
            const W wi = static_cast<W>(std::llround(std::min(D(ws.nodes[i], ws.nodes[j]), cap_) * scale));
            ws.w[i * sn + j] = ws.w[j * sn + i] = wi;
            wmax = std::max(wmax, wi);
        }
        const W big = (static_cast<W>(n) / 2 + 1) * wmax + 1;
        for (std::size_t i = 0; i < sn; ++i) for (std::size_t j = 0; j < sn; ++j) if (i != j) ws.w[i * sn + j] = big - ws.w[i * sn + j];
        const auto& mate = ws.bm.solve(n, ws.w);
        int parity = 0;
        for (std::size_t i = 0; i < sn; ++i) {
            const int j = mate[i];
            if (j < 0) { ws.used = DecodeMethod::Greedy; return greedy(k, D, P, ws.weight); }   // cannot happen on a complete graph
            if (int(i) < j) { parity ^= P(ws.nodes[i], ws.nodes[std::size_t(j)]); ws.weight += D(ws.nodes[i], ws.nodes[std::size_t(j)]); }
        }
        return parity;
    }
    template <class Dist, class Par>
    int greedy(int k, const Dist& D, const Par& P, double& weight) const {
        std::vector<int> def(static_cast<std::size_t>(k));
        for (int i = 0; i < k; ++i) def[std::size_t(i)] = i;
        int parity = 0;
        weight = 0;
        while (!def.empty()) {
            double best = 1e300; int bi = 0, bj = -1;
            for (std::size_t i = 0; i < def.size(); ++i) {
                if (D(def[i], k) < best) { best = D(def[i], k); bi = int(i); bj = -1; }
                for (std::size_t j = i + 1; j < def.size(); ++j) if (D(def[i], def[j]) < best) { best = D(def[i], def[j]); bi = int(i); bj = int(j); }
            }
            weight += best;
            if (bj < 0) { parity ^= P(def[std::size_t(bi)], k); def.erase(def.begin() + bi); }
            else { parity ^= P(def[std::size_t(bi)], def[std::size_t(bj)]); def.erase(def.begin() + bj); def.erase(def.begin() + bi); }
        }
        return parity;
    }
};

// ================================================================== experiment runners
struct MemoryResult {
    int d{0}, rounds{0};
    long shots{0}, logical_errors{0};
    double p_logical{0}, p_logical_sem{0};
    double eps_per_round{0};          // from P_L(R) = (1 - (1 - 2 eps)^R) / 2
    double detection_rate{0};         // mean fraction of detectors that fire
    double round_ns{0}, total_ns{0};
    int hyperedge_faults{0}, undetectable_logical{0}, ignored_exchange_pairs{0};
    double hyperedge_p{0};
    double leak_frac_data{0}, leak_frac_meas{0};   // time-averaged fraction of leaked qubits (frame model with leakage)
    double leak_events_per_shot{0};                // leakage injections per shot
    std::vector<double> detection_by_round;        // detection fraction per syndrome round (last entry: final data readout)
    double mean_defects{0};                        // fired detectors per shot
    int max_defects{0};
    double frac_over_22{0};                        // shots with more than 22 defects (decoded greedily before v0.4)
    double decode_us_per_shot{0};                  // software decoding time per shot on one core
    double stream_window_us_mean{0}, stream_window_us_max{0};   // streaming union-find: time per window (wall clock)
    double heralds_per_shot{0};                    // heralded measure-qubit readouts per shot (HeraldSpec)
    double herald_true_frac{0};                    // fraction of those that were leaked
    // impact injection and veto (ImpactSpec, VetoSpec); logical_errors counts every shot, kept or not
    long impacts{0}, impacts_vetoed{0}, errors_impacted{0}; // shots with an impact; those discarded; their failures
    long errors_impacted_kept{0};                  // failures of impacted shots that the veto kept (silent impact failures)
    long discarded{0}, errors_kept{0};             // shots discarded by the veto; failures among the kept shots
    double p_logical_kept{0}, eps_kept{0};         // over the kept shots
    std::vector<long> veto_hist;                   // shots by burst statistic (VetoSpec), index = statistic
};

// ================================================================== correlated error bursts (high-energy impacts)
// A cosmic-ray or gamma impact fills the chip with quasiparticles: every qubit gains an excess decay (and/or
// dephasing) rate that then relaxes exponentially. The burst lasts for thousands of QEC rounds, so it is treated as a
// slowly varying severity s(t) = exp(-t / tau) on top of the normal noise:
//     1/T1(t) = 1/T1 + s(t) / t1_peak,      1/T_phi(t) = 1/T_phi + s(t) / tphi_peak.
// The decoder is not told: it keeps the priors of the quiet chip. The logical error per round is sampled at a ladder
// of severities and integrated over the burst.
struct BurstSpec {
    double rate_hz{0.1};        // impacts per second on the chip
    double tau_ms{25};          // recovery time constant of the excess error rates
    double t1_peak_us{1.0};     // excess energy-decay time at the peak of the burst (<= 0: T1 unaffected)
    double tphi_peak_us{0.0};   // excess pure-dephasing time at the peak (<= 0: dephasing unaffected)
    double radius{0.0};         // per-shot injection only: spatial extent, Gaussian sigma in lattice units (<= 0: whole chip)
};

// Per-shot impact injection (docs/design/impact-veto.md). With probability p_shot a shot contains an impact: its onset
// time is uniform over the shot and its centre is a uniformly chosen qubit. From the onset, every qubit q gains the
// excess rates of BurstSpec at severity s = exp(-(t - t0) / tau) * g(q), with g = exp(-r^2 / (2 radius^2)) of its
// lattice distance r from the centre (g = 1 for radius <= 0). The excess decay and dephasing are applied as Pauli
// channels with the same state-aware rule as the quiet noise (a qubit known to be in |1> decays as a bit flip, one in
// |0> is untouched). Every draw of the impact uses its own generator keyed on (seed, shot) (impact_shot_seed), so a
// shot without an impact is bit for bit the same shot as in a run without injection.
struct ImpactSpec {
    BurstSpec burst;
    double p_shot{0};
};

// Impact veto: the largest number of detection events in a sliding space-time window (detectors whose stabilisers lie
// within `radius` lattice units of a centre stabiliser, Chebyshev distance, over `window_rounds` consecutive rounds) is
// the shot's burst statistic. A shot whose statistic reaches `threshold` is discarded (post-selection).
// calibrate_veto picks the threshold for a target false-veto rate on burst-free shots.
struct VetoSpec {
    bool on{false};
    int window_rounds{3};
    double radius{2.0};
    int threshold{std::numeric_limits<int>::max()};   // max(): record the statistic only
};

// Heralded leakage (docs/design/heralded-leakage.md): 3-state readout of the measure qubits. A leaked measure qubit is
// reported as |2> with probability `fidelity`; an unleaked one is misreported as |2> with probability `false_rate`.
// The bit value passed to the detectors is unchanged (a leaked qubit still reads as |1>). The decoder lowers the
// weights of the graph edges a heralded bit points at (factors in [0, 1]; 0 erases the edge), by one of two rules:
//   footprint (default)  the edges of every single fault on that measure qubit's operations in the round that ended
//                        with the heralded measurement (its CZs, both qubits; its single-qubit gates and idling) get
//                        `footprint_factor`; that bit's own measurement-error edge gets `erase_factor`. This is where
//                        a leaked measure qubit puts its errors, including the data errors that a leaked X-type
//                        measure qubit causes in a Z memory, whose bits feed no detector there.
//   detector             the edge between the two detectors built from the heralded bit gets `erase_factor`, every
//                        other edge touching them `touch_factor`.
// use_in_decoder = false samples the same heralds (same random draws, so the same syndromes) and ignores them.
struct HeraldSpec {
    bool on{false};
    double fidelity{0.95};
    double false_rate{1e-3};
    bool footprint{true};
    double erase_factor{0.0};
    double footprint_factor{0.4};
    double touch_factor{1.0};
    bool use_in_decoder{true};
    // Weights derived from the leakage model instead of the fixed factors (docs/design/derived-herald-weights.md): each
    // heralded bit adds, to every edge a leaked qubit can have put a fault on, the posterior probability of that fault
    // (MemorySetup::herald_model, built by prepare_herald_model). The edge's weight becomes the log-likelihood ratio of
    // its combined probability; an edge that is then more likely than not is applied and re-weighted with the
    // complement. `footprint` and the three factors are not used.
    bool derived{false};
};

// The leakage model's answer to "this measure-qubit readout was leaked: which faults did that leakage cause?", for
// HeraldSpec::derived. Per classical bit of a measure-qubit measurement:
//   prior[c]  probability that the qubit is leaked at that measurement
//   cond[c]   (decoder-graph edge, probability of a fault on it given the qubit is leaked there)
// built from a first-order model of one leakage excitation moving through the circuit (frame_detail::leak_chain).
// The heralded readout is an assignment, as in the sampler: a leaked qubit reads |1> whatever the frame says. So the
// bit's own flip is certain if its noiseless value is 0 and impossible if it is 1, and a consequence that would flip
// the bit in a circuit without leakage does not flip it: cond[c] holds it without that flip (with a leakage-removing
// reset; frame_detail::LeakedReadout has the rule).
struct HeraldModel {
    std::vector<double> prior;
    std::vector<std::vector<std::pair<int, double>>> cond;
    int max_rounds{0};
    double cutoff{0}, min_prob{0};
    double pruned_mass{0};           // conditional fault probability on edges left out as below min_prob, summed
    double worst_unexplained{0};     // largest posterior probability that the leakage began before the look-back window
    double dropped_mass{0};          // conditional fault probability with no graph edge (hyperedges, undetected), summed
    double kept_mass{0};             // ... and with one
    double unmoved_mass{0};          // of the probability with a graph edge, before pruning: consequences that have none without
                                     // their flip of the heralded bit (or whose reset does not remove leakage) and are left on
                                     // the edge that they have with it
    long requests{0};                // single-Pauli signatures computed
    bool empty() const { return cond.empty(); }
};

// The leakage prior of a detector error model (docs/design/leakage-prior.md): the faults that leakage causes, as
// edge probabilities. The Pauli fault enumeration knows nothing of leakage, so without it a decoder takes every
// detection event that leakage causes for a Pauli fault of the wrong probability. apply_leakage_prior(M) adds, to
// every edge, the probability that leakage puts a fault on it, from the first-order model of one excitation
// (frame_detail::leak_faults).
//   blind         every excitation counts in full
//   herald-aware  for a decoder that uses heralds: the probability that the fault happens and no readout on the
//                 excitation's course heralds it, given that all readouts are silent. Every measure-qubit readout at
//                 which the qubit is leaked multiplies it by (1 - f) / (1 - r), f the herald fidelity and r its false
//                 rate. What no readout sees (data-qubit leakage that ends before it reaches a measure qubit) stays
//                 in full.
// A herald on readout c then replaces the probability that the weights hold for leakage there (the herald model's
// Z_c, or rho[c] of a herald-aware prior) by the posterior of a herald (HeraldSpec::derived). It finds that probability
// on the edges that it re-weights: a consequence that would flip bit c is held, for the part with which the qubit is
// leaked when c is read, on the edge that the herald model has it on (frame_detail::LeakedReadout).
// What an edge model can hold of leakage is limited. Every consequence becomes an independent fault, at the probability
// that it happens. The consequences of one excitation happen together, and a leaked qubit's readout does not show the
// Pauli faults that its bit would have shown, so the model with the prior predicts more detection events than the leakage
// causes (leakage_defects() gives the number that one excitation at a time does cause; tests/test_qpuforge.cpp, group
// leak_prior, compares both to the sampler).
struct LeakagePrior {
    std::vector<double> edge;        // per DetectorErrorModel edge: fault probability from leakage, every excitation in full
    std::vector<double> held;        // ... and what apply_leakage_prior adds: the same (blind), or what silent readouts leave (herald-aware)
    int new_edges{0};                // edges that leakage has and no Pauli fault does (appended to the model)
    double mass{0};                  // expected leakage consequences per shot on graph edges (sum of probabilities)
    double dropped_mass{0};          // ... that are not graph edges (more than two detectors, or the logical alone)
    double moved_mass{0};            // of mass: on another edge than without leakage, because a leaked readout replaced their flip of its bit
    double unmoved_mass{0};          // ... that would have to move too, but are no graph edge without that flip and stay
    double events{0};                // expected leakage injections per shot (first order)
    long requests{0};                // single-fault signatures computed
    bool herald_aware{false};
    double fidelity{0}, false_rate{0};
    std::vector<double> rho;         // per classical bit (herald-aware only): the probability of leakage there that the weights hold
    bool empty() const { return edge.empty(); }
};

// Per-shot outcome of a Monte Carlo run, for paired comparisons. Runs with the same seed on the same circuit sample
// the same syndromes, so their failures can be compared shot by shot. Runs on circuits that differ only in a few draws
// (DQLR that dumps the leakage against DQLR that transfers it) share the random stream of each shot, and the syndrome
// hash shows on which shots they saw the same detection events. Filled by shot index, so it does not depend on the
// thread count.
struct ShotRecord {
    std::vector<std::uint8_t> failed;       // 1 where the decoder's prediction differed from the observable (veto ignored)
    std::vector<std::uint64_t> syndrome;    // syndrome_hash of the shot's detection events and observable
    std::vector<std::uint8_t> leaked;       // leakage excitations that started in the shot (at most 255 are counted)
    void resize(long shots) { const std::size_t n = std::size_t(std::max(shots, 0L)); failed.assign(n, 0); syndrome.assign(n, 0); leaked.assign(n, 0); }
};
// A 64-bit hash of a syndrome: the detection events (ascending detector indices) and the observable's flip.
inline std::uint64_t syndrome_hash(const std::vector<int>& fired, std::uint8_t obs) {
    std::uint64_t h = splitmix64_mix(0x3C6EF372FE94F82BULL ^ std::uint64_t(fired.size()));
    for (int f : fired) h = splitmix64_mix(h ^ std::uint64_t(std::uint32_t(f)));
    return splitmix64_mix(h ^ (obs ? 0xA54FF53A5F1D36F1ULL : 0x510E527FADE682D1ULL));
}

struct FrameRunOptions {
    const MatchingDecoder* decoder{nullptr};         // decode with this instead of the setup's own (model-mismatch studies)
    DecodeMethod method{DecodeMethod::Auto};
    const StreamingUnionFind* stream{nullptr};       // decode with this streaming union-find instead (method ignored)
    HeraldSpec herald;
    ImpactSpec impact;
    VetoSpec veto;
    // Frame sampling on the GPU (builds with -DQPUFORGE_GPU=ON only; ignored otherwise): 1 on, 0 off, -1 on if the
    // environment variable QPUFORGE_FRAME_GPU is 1. The result is the same bit for bit either way
    // (docs/design/gpu-frame-sampler.md), heralds and impact injection included. Decoding stays on the CPU.
    int gpu{-1};
    ShotRecord* record{nullptr};                     // if set, filled with every shot's outcome and syndrome hash
};

inline double eps_from_PL(double PL, int R) { return PL < 0.5 ? 0.5 * (1 - std::pow(1 - 2 * PL, 1.0 / R)) : 0.5; }

struct MemorySetup {
    SurfaceCode code;
    MemoryExperiment exp;
    Compiled prog;
    FrameProgram frame;
    DetectorErrorModel dem;
    std::unique_ptr<MatchingDecoder> decoder;
    std::vector<char> is_data;                 // by sim index
    std::vector<std::pair<double, double>> sim_xy;   // lattice position of each sim qubit (unit: the data-qubit pitch)
    std::vector<std::pair<double, double>> det_xy;   // lattice position of each detector's stabiliser
    // herald footprints (HeraldSpec::footprint), by classical bit of a measure-qubit measurement: the decoder-graph
    // edges (union_find().edge index) of the single faults in that qubit's round, flagged 1 for the bit's own
    // measurement-error edge. Built with the decoder, and again by apply_leakage_prior.
    std::vector<std::vector<std::pair<int, char>>> herald_edges;
    HeraldModel herald_model;                  // for HeraldSpec::derived; empty until prepare_herald_model(M)
    LeakagePrior leak_prior;                   // empty until apply_leakage_prior(M): the model then holds leakage faults
};

// Footprint of each measure-qubit measurement in the decoder graph (see HeraldSpec): every single fault owned by the
// measure qubit (a fault on one of its operations, or on either qubit of one of its CZs) after its previous
// measurement and up to this one, plus this bit's readout flip. faults[i] is the signature of list[i].
inline std::vector<std::vector<std::pair<int, char>>> herald_footprints(const FrameProgram& F, const std::vector<char>& is_data, const std::vector<frame_detail::FaultDesc>& list,
                                                                        const std::vector<FaultSignature>& faults, const MatchingDecoder& dec) {
    std::vector<std::vector<std::pair<int, char>>> out(std::size_t(std::max(F.nclbits, 1)));
    if (list.size() != faults.size()) throw std::runtime_error("herald_footprints: the signatures do not match the fault list");
    // measurements of each measure qubit: (moment, cbit), ascending
    std::vector<std::vector<std::pair<int, int>>> meas(std::size_t(F.n));
    for (std::size_t m = 0; m < F.moments.size(); ++m)
        for (const auto& o : F.moments[m].ops)
            if (o.op == Op::MEASURE && !is_data[std::size_t(o.a)]) meas[std::size_t(o.a)].push_back({int(m), o.cbit});
    const auto& uf = dec.union_find();
    for (std::size_t i = 0; i < list.size(); ++i) {
        const auto& f = faults[i];
        if (f.dets.empty() || f.dets.size() > 2) continue;
        const int e = uf.edge_index(f.dets[0], f.dets.size() > 1 ? f.dets[1] : -1);
        if (e < 0) continue;
        const auto& d = list[i];
        if (d.kind == 1) { out[std::size_t(d.cbit)].push_back({e, 1}); continue; }
        for (int q : d.owner) {
            if (q < 0 || is_data[std::size_t(q)]) continue;
            const auto& mq = meas[std::size_t(q)];
            // the first measurement of q after the fault (a fault placed after a measurement belongs to the next round)
            auto it = std::upper_bound(mq.begin(), mq.end(), std::make_pair(d.moment, std::numeric_limits<int>::max()));
            if (it != mq.end()) out[std::size_t(it->second)].push_back({e, 0});
        }
    }
    for (auto& v : out) {
        std::sort(v.begin(), v.end());
        // keep each edge once; the readout flag wins
        std::vector<std::pair<int, char>> u;
        for (const auto& x : v) { if (!u.empty() && u.back().first == x.first) u.back().second |= x.second; else u.push_back(x); }
        v.swap(u);
    }
    return out;
}


namespace frame_detail {
// One leakage excitation followed through the circuit, to first order in the leakage probabilities (never two leaked
// qubits at once), with the transitions of sample_shot:
//   injection   a CZ leaks its moving qubit with the pair's probability (the partner is randomised); a single-qubit
//               gate leaks with leak_1q
//   CZ          with probability `transport` a leaked qubit hands the leakage over and returns randomised; otherwise it
//               stays leaked and puts Z on its partner with probability 1/2. sample_shot draws that Z in both cases,
//               but when the partner takes the leakage over it has no effect: the partner's frame is not read again
//               before the partner is reset or randomised
//   MEASURE     a leaked qubit reads |1>: the bit is flipped if the noiseless outcome is 0, unchanged if it is 1, and
//               random if it is not deterministic, whatever the frame says
//   RESET       ends the leakage if the reset removes leakage
//   DQLR        ends a data qubit's leakage with probability dqlr_eff (the qubit returns randomised); with
//               dqlr_transfer the leakage continues on the measure qubit
//   seepage     ends it at the qubit's rate, randomised
// For every measure-qubit measurement c the result holds the probability that the qubit is leaked there (prior) and,
// given that it is, the probability of each consequence: a Pauli X or Z on a qubit after a moment, or a flipped
// readout bit. Consequences before the measurement come from the backward (smoothing) pass over at most `max_rounds`
// rounds; those after it from following the excitation forward for as long. The backward pass also carries the
// measured operator back through the circuit: it says which Paulis would flip bit c itself if the qubit were not
// leaked. The readout of the leaked qubit is an assignment, so those consequences are marked `replaced`: what they do
// to bit c does not happen (LeakedReadout). replaced_only: only these are recorded, without the forward pass, which
// has none of them; over a long look-back they are a few per cent of all.
struct LeakChain {
    struct Consequence { int req; double p; bool replaced; };    // req: index into req; p: its probability given the leak
    std::vector<FaultDesc> req;                                  // the distinct consequences, as fault mechanisms
    std::vector<double> prior;                                   // per classical bit
    std::vector<std::vector<Consequence>> cons;                  // per classical bit
    double worst_unexplained{0};
};
// apply_op, backwards. x[q] and z[q] say whether an X / a Z on qubit q flips a given classical bit: on entry a Pauli
// placed just after the operation, on return one placed just before it.
inline void pull_back_op(const FrameProgram::FOp& o, std::uint8_t* x, std::uint8_t* z) {
    switch (o.op) {
    case Op::RZ: if (o.quarter & 1) x[o.a] ^= z[o.a]; break;
    case Op::SX: z[o.a] ^= x[o.a]; break;
    case Op::CZ: { const std::uint8_t za = z[o.a], zb = z[o.b]; x[o.a] ^= zb; x[o.b] ^= za; break; }
    case Op::MEASURE: z[o.a] = 0; break;                         // (of another bit)
    case Op::RESET: x[o.a] = 0; z[o.a] = 0; break;
    default: break;   // X: Pauli frame unchanged
    }
}
inline LeakChain leak_chain(const FrameProgram& F, const std::vector<char>& is_data, int max_rounds, double cutoff, bool replaced_only = false) {
    LeakChain out;
    const std::size_t nq = std::size_t(F.n), nm = F.moments.size(), ncl = std::size_t(std::max(F.nclbits, 1));
    out.prior.assign(ncl, 0.0); out.cons.assign(ncl, {});
    if (!F.leakage) return out;
    const double t = F.transport;
    // forward pass: the probability that each qubit is leaked just before each of its operations
    std::vector<std::size_t> op_off(nm + 1, 0), dq_off(nm + 1, 0);
    for (std::size_t m = 0; m < nm; ++m) { op_off[m + 1] = op_off[m] + F.moments[m].ops.size(); dq_off[m + 1] = dq_off[m] + F.moments[m].dqlr.size(); }
    std::vector<double> a_op(2 * op_off[nm], 0.0), a_dq(dq_off[nm], 0.0), keep(nm * nq, 1.0);
    std::vector<int> cuts;                                       // moments that contain a measure-qubit measurement
    std::vector<std::vector<int>> meas_at(nq);                   // per qubit: the moments of its measurements
    {
        std::vector<double> al(nq, 0.0);
        for (std::size_t m = 0; m < nm; ++m) {
            const auto& fm = F.moments[m];
            bool cut = false;
            for (std::size_t k = 0; k < fm.ops.size(); ++k) {
                const auto& o = fm.ops[k];
                double* rec = &a_op[2 * (op_off[m] + k)];
                rec[0] = al[std::size_t(o.a)];
                if (o.op == Op::CZ) {
                    const double aa = al[std::size_t(o.a)], ab = al[std::size_t(o.b)];
                    rec[1] = ab;
                    al[std::size_t(o.a)] = (1 - t) * aa + t * ab; al[std::size_t(o.b)] = (1 - t) * ab + t * aa;
                    if (o.pleak > 0) al[std::size_t(o.mover)] += o.pleak;
                } else if (o.op == Op::MEASURE) {
                    meas_at[std::size_t(o.a)].push_back(int(m));
                    if (!is_data[std::size_t(o.a)]) { cut = true; out.prior[std::size_t(o.cbit)] = std::min(1.0, al[std::size_t(o.a)]); }
                } else if (o.op == Op::RESET) { if (F.reset_removes_leakage) al[std::size_t(o.a)] = 0; }
                else if (o.op == Op::SX || o.op == Op::X) al[std::size_t(o.a)] += F.leak_1q;
            }
            if (cut) cuts.push_back(int(m));
            for (std::size_t i = 0; i < fm.dqlr.size(); ++i) {
                const std::size_t d = std::size_t(fm.dqlr[i]);
                a_dq[dq_off[m] + i] = al[d];
                if (F.dqlr_transfer) al[std::size_t(fm.dqlr_to[i])] += F.dqlr_eff * al[d];
                al[d] *= 1 - F.dqlr_eff;
            }
            for (std::size_t q = 0; q < nq; ++q) {
                const double kq = std::exp(-fm.duration_ns * F.seep_rate[q]);
                keep[m * nq + q] = kq; al[q] *= kq;
            }
        }
    }
    std::map<std::tuple<int, int, int>, int> req_id;             // (moment, qubit, Pauli) or (-1, cbit, 0)
    auto pauli_req = [&](int m, int q, int P) {
        auto [it, fresh] = req_id.try_emplace(std::make_tuple(m, q, P), int(out.req.size()));
        if (fresh) { FaultDesc d{m, 0, -1, 1, {P, 0}, {q, 0}, 1.0, "leakage"}; d.owner[0] = q; out.req.push_back(std::move(d)); }
        return it->second;
    };
    auto flip_req = [&](int m, int cbit, int q) {
        auto [it, fresh] = req_id.try_emplace(std::make_tuple(-1, cbit, 0), int(out.req.size()));
        if (fresh) { FaultDesc d{m, 1, cbit, 0, {0, 0}, {0, 0}, 1.0, "leakage"}; d.owner[0] = q; out.req.push_back(std::move(d)); }
        return it->second;
    };
    auto flip_prob = [](int ref) { return ref == 0 ? 1.0 : ref == 1 ? 0.0 : 0.5; };
    const double tiny = 1e-9;
    std::vector<double> be(nq, 0.0), ga(nq, 0.0), seep(nq, 0.0);
    // would an X / a Z on each qubit flip the heralded bit? hx, hz: at the point the backward pass has reached;
    // ex, ez: at the end of the time slice it is in, where the slice's consequences are placed
    std::vector<std::uint8_t> hx(nq, 0), hz(nq, 0), ex(nq, 0), ez(nq, 0);
    std::vector<int> act;
    std::vector<char> in_act(nq, 0);
    for (std::size_t ci = 0; ci < cuts.size(); ++ci) {
        const int mT = cuts[ci];
        const auto& fT = F.moments[std::size_t(mT)];
        for (std::size_t kT = 0; kT < fT.ops.size(); ++kT) {
            const auto& oT = fT.ops[kT];
            if (oT.op != Op::MEASURE || is_data[std::size_t(oT.a)]) continue;
            // the window: max_rounds of this qubit's own measurements back and forward
            const auto& ma = meas_at[std::size_t(oT.a)];
            const std::size_t at = std::size_t(std::lower_bound(ma.begin(), ma.end(), mT) - ma.begin());
            const int m_lo = at >= std::size_t(max_rounds) ? ma[at - std::size_t(max_rounds)] : 0;
            const int m_hi = at + std::size_t(max_rounds) < ma.size() ? ma[at + std::size_t(max_rounds)] : int(nm) - 1;
            const double Z = out.prior[std::size_t(oT.cbit)];
            if (Z <= 0) continue;
            auto& cons = out.cons[std::size_t(oT.cbit)];
            auto pauli = [&](int m, int q, int P, double p) {
                const bool replaced = (P == 1 ? ex : ez)[std::size_t(q)] != 0;
                if (replaced || !replaced_only) cons.push_back({pauli_req(m, q, P), p, replaced});
            };
            auto z_on = [&](int m, int q, double p) { if (p > tiny) pauli(m, q, 3, p); };
            auto both = [&](int m, int q, double p) { if (p > tiny) { pauli(m, q, 1, p / 2); pauli(m, q, 3, p / 2); } };
            auto flip = [&](int m, int cbit, int q, double p) { if (p > tiny && !replaced_only) cons.push_back({flip_req(m, cbit, q), p, false}); };
            auto touch = [&](int q) { if (!in_act[std::size_t(q)]) { in_act[std::size_t(q)] = 1; act.push_back(q); } };
            // ---- backward: be[q] = probability that an excitation on q reaches the heralded measurement
            be[std::size_t(oT.a)] = 1; touch(oT.a);
            for (auto* v : {&hx, &hz, &ex, &ez}) std::fill(v->begin(), v->end(), std::uint8_t(0));
            hx[std::size_t(oT.a)] = 1;                           // an X on the qubit just before the measurement flips its bit
            double found = 0;                                    // posterior of the injections seen so far
            for (int m = mT; m >= m_lo && found < 1 - cutoff; --m) {
                const auto& fm = F.moments[std::size_t(m)];
                if (m != mT) {
                    ex = hx; ez = hz;
                    for (int q : act) be[std::size_t(q)] *= keep[std::size_t(m) * nq + std::size_t(q)];
                    for (std::size_t i = fm.dqlr.size(); i-- > 0;) {
                        const int d = fm.dqlr[i], to = fm.dqlr_to[i];
                        const double bto = F.dqlr_transfer ? be[std::size_t(to)] : 0.0;
                        if (be[std::size_t(d)] == 0 && bto == 0) continue;
                        both(m, d, a_dq[dq_off[std::size_t(m)] + i] * F.dqlr_eff * bto / Z);
                        be[std::size_t(d)] = (1 - F.dqlr_eff) * be[std::size_t(d)] + F.dqlr_eff * bto; touch(d);
                    }
                }
                for (std::size_t k = (m == mT ? kT : fm.ops.size()); k-- > 0;) {
                    const auto& o = fm.ops[k];
                    const double* rec = &a_op[2 * (op_off[std::size_t(m)] + k)];
                    pull_back_op(o, hx.data(), hz.data());
                    if (o.op == Op::CZ) {
                        const double ba = be[std::size_t(o.a)], bb = be[std::size_t(o.b)];
                        if (ba == 0 && bb == 0) continue;
                        if (o.pleak > 0) {
                            const double post = o.pleak * be[std::size_t(o.mover)] / Z;
                            found += post;
                            both(m, o.mover == o.a ? o.b : o.a, post);
                        }
                        z_on(m, o.b, 0.5 * rec[0] * (1 - t) * ba / Z);          // a was leaked and stayed so: Z on b
                        z_on(m, o.a, 0.5 * rec[1] * (1 - t) * bb / Z);
                        both(m, o.a, rec[0] * t * bb / Z);                      // a handed the leakage to b
                        both(m, o.b, rec[1] * t * ba / Z);
                        be[std::size_t(o.a)] = (1 - t) * ba + t * bb; be[std::size_t(o.b)] = (1 - t) * bb + t * ba; touch(o.a); touch(o.b);
                    } else if (be[std::size_t(o.a)] == 0) continue;
                    else if (o.op == Op::MEASURE) flip(m, o.cbit, o.a, flip_prob(o.ref) * rec[0] * be[std::size_t(o.a)] / Z);
                    else if (o.op == Op::RESET) { if (F.reset_removes_leakage) be[std::size_t(o.a)] = 0; }
                    else if (o.op == Op::SX || o.op == Op::X) found += F.leak_1q * be[std::size_t(o.a)] / Z;
                }
            }
            out.worst_unexplained = std::max(out.worst_unexplained, 1 - found);
            for (int q : act) { be[std::size_t(q)] = 0; in_act[std::size_t(q)] = 0; }
            act.clear();
            if (replaced_only) continue;
            // ---- forward: ga[q] = probability that the excitation is on q, given it was on the heralded qubit
            for (auto* v : {&ex, &ez}) std::fill(v->begin(), v->end(), std::uint8_t(0));   // nothing placed later flips it
            flip(mT, oT.cbit, oT.a, flip_prob(oT.ref));
            ga[std::size_t(oT.a)] = 1; touch(oT.a);
            auto flush = [&](int m, int q) {                     // seepage since the qubit's last operation
                if (seep[std::size_t(q)] > tiny && m > 0) both(m - 1, q, seep[std::size_t(q)]);
                seep[std::size_t(q)] = 0;
            };
            double alive = 1;
            int m_end = mT;
            for (int m = mT; m <= m_hi && alive > cutoff; ++m) {
                const auto& fm = F.moments[std::size_t(m)];
                m_end = m;
                for (std::size_t k = (m == mT ? kT + 1 : 0); k < fm.ops.size(); ++k) {
                    const auto& o = fm.ops[k];
                    if (o.op == Op::CZ) {
                        const double xa = ga[std::size_t(o.a)], xb = ga[std::size_t(o.b)];
                        if (xa == 0 && xb == 0) continue;
                        flush(m, o.a); flush(m, o.b);
                        z_on(m, o.b, 0.5 * (1 - t) * xa); z_on(m, o.a, 0.5 * (1 - t) * xb);   // it stays: Z on the partner
                        both(m, o.a, t * xa); both(m, o.b, t * xb);
                        ga[std::size_t(o.a)] = (1 - t) * xa + t * xb; ga[std::size_t(o.b)] = (1 - t) * xb + t * xa; touch(o.a); touch(o.b);
                    } else if (ga[std::size_t(o.a)] == 0) continue;
                    else if (o.op == Op::MEASURE) { flush(m, o.a); flip(m, o.cbit, o.a, flip_prob(o.ref) * ga[std::size_t(o.a)]); }
                    else if (o.op == Op::RESET) { flush(m, o.a); if (F.reset_removes_leakage) ga[std::size_t(o.a)] = 0; }
                    else flush(m, o.a);
                }
                for (std::size_t i = 0; i < fm.dqlr.size(); ++i) {
                    const int d = fm.dqlr[i];
                    const double xd = ga[std::size_t(d)];
                    if (xd == 0) continue;
                    flush(m + 1, d);
                    both(m, d, F.dqlr_eff * xd);
                    if (F.dqlr_transfer) { ga[std::size_t(fm.dqlr_to[i])] += F.dqlr_eff * xd; touch(fm.dqlr_to[i]); }
                    ga[std::size_t(d)] = (1 - F.dqlr_eff) * xd;
                }
                alive = 0;
                for (int q : act) {
                    const double kq = keep[std::size_t(m) * nq + std::size_t(q)];
                    seep[std::size_t(q)] += ga[std::size_t(q)] * (1 - kq);
                    ga[std::size_t(q)] *= kq;
                    alive += ga[std::size_t(q)];
                }
            }
            for (int q : act) { flush(m_end + 1, q); ga[std::size_t(q)] = 0; in_act[std::size_t(q)] = 0; }
            act.clear();
        }
    }
    return out;
}

// The same excitation without conditioning: every consequence of leakage with the probability that it happens in a
// shot (first order: one excitation at a time), from the forward pass alone. These are the leakage faults of the
// detector error model (LeakagePrior). The transitions and the placement of the consequences are those of leak_chain:
// a consequence of a CZ is a Pauli after its moment, the seepage of an idle qubit is collected and placed just before
// the qubit's next operation (seepage after a qubit's last operation flips nothing and is left out). Consequences
// that fall on the same place are combined as independent faults. If is_data is given, `silent` holds the same
// probabilities for the excitations that no measure-qubit readout on their course heralds: `silence`, the ratio
// (1 - f) / (1 - r) of a silent readout's probability with and without leakage, multiplies the excitation at every such
// readout. The readouts before a consequence are in the forward pass; those after it come from a backward sweep first
// (ahead: the expected product over the rest of the course).
struct LeakFaults {
    std::vector<FaultDesc> req;      // the distinct consequences as fault mechanisms, p = probability per shot
    std::vector<double> silent;      // per consequence, if asked for: its probability if every readout is silent
    std::vector<double> rho;         // per classical bit of a measure qubit, if asked for: the qubit is leaked there although every readout is silent
    double events{0};                // expected injections per shot
};
inline LeakFaults leak_faults(const FrameProgram& F, const std::vector<char>* is_data = nullptr, double silence = 1.0) {
    LeakFaults out;
    if (is_data) out.rho.assign(std::size_t(std::max(F.nclbits, 1)), 0.0);
    if (!F.leakage) return out;
    const std::size_t nq = std::size_t(F.n), nm = F.moments.size();
    const double t = F.transport, tiny = 1e-15;
    // ahead_op, per operation: the expected product of `silence` over the readouts still ahead of an excitation that is
    // on the operation's qubit(s) right after it; ahead_dq, per DQLR pulse: the same for the excitation that the pulse moves
    std::vector<std::size_t> op_off(nm + 1, 0), dq_off(nm + 1, 0);
    for (std::size_t m = 0; m < nm; ++m) { op_off[m + 1] = op_off[m] + F.moments[m].ops.size(); dq_off[m + 1] = dq_off[m] + F.moments[m].dqlr.size(); }
    std::vector<double> ahead_op(2 * op_off[nm], 1.0), ahead_dq(dq_off[nm], 1.0);
    if (is_data) {
        std::vector<double> ahead(nq, 1.0);
        for (std::size_t m = nm; m-- > 0;) {
            const auto& fm = F.moments[m];
            for (std::size_t q = 0; q < nq; ++q) { const double kq = std::exp(-fm.duration_ns * F.seep_rate[q]); ahead[q] = kq * ahead[q] + (1 - kq); }
            for (std::size_t i = fm.dqlr.size(); i-- > 0;) {
                double& d = ahead[std::size_t(fm.dqlr[i])];
                const double moved = F.dqlr_transfer ? ahead[std::size_t(fm.dqlr_to[i])] : 1.0;
                ahead_dq[dq_off[m] + i] = moved;
                d = (1 - F.dqlr_eff) * d + F.dqlr_eff * moved;
            }
            for (std::size_t k = fm.ops.size(); k-- > 0;) {
                const auto& o = fm.ops[k];
                double& a = ahead[std::size_t(o.a)];
                double* rec = &ahead_op[2 * (op_off[m] + k)];
                rec[0] = a;
                if (o.op == Op::CZ) {
                    double& b = ahead[std::size_t(o.b)];
                    rec[1] = b;
                    a = (1 - t) * rec[0] + t * rec[1]; b = (1 - t) * rec[1] + t * rec[0];
                } else if (o.op == Op::MEASURE) { if (!(*is_data)[std::size_t(o.a)]) a *= silence; }
                else if (o.op == Op::RESET) { if (F.reset_removes_leakage) a = 1; }
            }
        }
    }
    std::map<std::tuple<int, int, int>, int> req_id;             // (moment, qubit, Pauli) or (-1, cbit, 0)
    // a consequence with its probability p, and s if every readout is silent
    auto put = [&](const std::tuple<int, int, int>& key, const FaultDesc& d, double p, double s) {
        auto [it, fresh] = req_id.try_emplace(key, int(out.req.size()));
        if (fresh) { out.req.push_back(d); if (is_data) out.silent.push_back(0.0); }
        double& acc = out.req[std::size_t(it->second)].p;
        acc = acc * (1 - p) + p * (1 - acc);
        if (is_data) { double& q = out.silent[std::size_t(it->second)]; q = q * (1 - s) + s * (1 - q); }
    };
    // on qubit q after moment m; other: the second qubit of the CZ it comes from, if any (it owns the fault too)
    auto pauli = [&](int m, int q, int P, double p, double s, int other = -1) {
        if (p <= tiny) return;
        FaultDesc d{m, 0, -1, 1, {P, 0}, {q, 0}, 0.0, "leakage"}; d.owner[0] = q; d.owner[1] = other;
        put(std::make_tuple(m, q, P), d, p, s);
    };
    auto both = [&](int m, int q, double p, double s, int other = -1) { pauli(m, q, 1, p / 2, s / 2, other); pauli(m, q, 3, p / 2, s / 2, other); };
    auto flip = [&](int m, int cbit, int q, double p, double s) {
        if (p <= tiny) return;
        FaultDesc d{m, 1, cbit, 0, {0, 0}, {0, 0}, 0.0, "leakage"}; d.owner[0] = q;
        put(std::make_tuple(-1, cbit, 0), d, p, s);
    };
    // leaked before the next operation; returned by seepage since the last. ql, qseep: the same times the silence so far
    std::vector<double> al(nq, 0.0), seep(nq, 0.0), ql(nq, 0.0), qseep(nq, 0.0);
    auto flush = [&](int m, int q) {
        if (seep[std::size_t(q)] > tiny && m > 0) both(m - 1, q, seep[std::size_t(q)], qseep[std::size_t(q)]);
        seep[std::size_t(q)] = 0; qseep[std::size_t(q)] = 0;
    };
    for (std::size_t mi = 0; mi < nm; ++mi) {
        const auto& fm = F.moments[mi];
        const int m = int(mi);
        for (std::size_t k = 0; k < fm.ops.size(); ++k) {
            const auto& o = fm.ops[k];
            const double on_a = ahead_op[2 * (op_off[mi] + k)], on_b = ahead_op[2 * (op_off[mi] + k) + 1];   // silence ahead of an excitation on a / on b
            double &la = al[std::size_t(o.a)], &sa = ql[std::size_t(o.a)];
            if (o.op == Op::CZ) {
                double &lb = al[std::size_t(o.b)], &sb = ql[std::size_t(o.b)];
                const double aa = la, ab = lb, qa = sa, qb = sb;
                flush(m, o.a); flush(m, o.b);
                pauli(m, o.b, 3, 0.5 * (1 - t) * aa, 0.5 * (1 - t) * qa * on_a, o.a);   // it stays: Z on the partner
                pauli(m, o.a, 3, 0.5 * (1 - t) * ab, 0.5 * (1 - t) * qb * on_b, o.b);
                both(m, o.a, t * aa, t * qa * on_b, o.b); both(m, o.b, t * ab, t * qb * on_a, o.a);   // it hands the leakage over and returns
                la = (1 - t) * aa + t * ab; lb = (1 - t) * ab + t * aa;
                sa = (1 - t) * qa + t * qb; sb = (1 - t) * qb + t * qa;
                if (o.pleak > 0) {                                               // injection: the partner is randomised
                    const bool a_leaks = o.mover == o.a;
                    both(m, a_leaks ? o.b : o.a, o.pleak, o.pleak * (a_leaks ? on_a : on_b), o.mover);
                    (a_leaks ? la : lb) += o.pleak; (a_leaks ? sa : sb) += o.pleak; out.events += o.pleak;
                }
                continue;
            }
            flush(m, o.a);
            if (o.op == Op::MEASURE) {
                const double pf = o.ref == 0 ? 1.0 : o.ref == 1 ? 0.0 : 0.5;
                if (is_data && !(*is_data)[std::size_t(o.a)]) { sa *= silence; out.rho[std::size_t(o.cbit)] = sa * on_a; }
                flip(m, o.cbit, o.a, pf * la, pf * sa * on_a);
            } else if (o.op == Op::RESET) { if (F.reset_removes_leakage) la = sa = 0; }
            else if (o.op == Op::SX || o.op == Op::X) { la += F.leak_1q; sa += F.leak_1q; out.events += F.leak_1q; }
        }
        for (std::size_t i = 0; i < fm.dqlr.size(); ++i) {
            const int d = fm.dqlr[i];
            const double xd = al[std::size_t(d)], qd = ql[std::size_t(d)];
            if (xd <= 0) continue;
            flush(m + 1, d);
            both(m, d, F.dqlr_eff * xd, F.dqlr_eff * qd * ahead_dq[dq_off[mi] + i]);
            if (F.dqlr_transfer) { al[std::size_t(fm.dqlr_to[i])] += F.dqlr_eff * xd; ql[std::size_t(fm.dqlr_to[i])] += F.dqlr_eff * qd; }
            al[std::size_t(d)] = (1 - F.dqlr_eff) * xd; ql[std::size_t(d)] = (1 - F.dqlr_eff) * qd;
        }
        for (std::size_t q = 0; q < nq; ++q) {
            if (al[q] <= 0) continue;
            const double kq = std::exp(-fm.duration_ns * F.seep_rate[q]);
            seep[q] += al[q] * (1 - kq); al[q] *= kq;
            qseep[q] += ql[q] * (1 - kq); ql[q] *= kq;
        }
    }
    return out;
}

// The excitations one by one. For every place where an excitation can start: its course from there as a list of steps
// in program order, until it has ended and acted with probability 1 - cutoff or the program ends (a part of it below
// cutoff / 10 on one qubit is not followed further). leak_faults holds only how often each consequence happens. The
// steps keep what belongs together: a consequence comes with a branch of the excitation (it stays on its qubit, moves
// to another, or ends), and the branches exclude each other.
//   Coin      the part on qubit a causes consequence c[0] and, independently, c[1], each with probability p
//   Read      qubit a is measured while it holds the excitation: classical bit b reads |1>, which is a flip with
//             probability p (1, 0, or 1/2 if the noiseless outcome is random), whatever the frame says; c[0] is the
//             flip as a consequence (-1 if p = 0)
//   Exchange  a CZ of a and b. The part on a stays with probability 1 - transport and puts Z on b (c[3]) with
//             probability 1/2; or it moves to b, and a returns randomised (X c[0], Z c[1], each with probability
//             1/2). The part on b likewise: Z on a (c[1]), or b returns randomised (c[2], c[3]).
//   End       the fraction p of the part on a ends; the qubit returns randomised (c[0], c[1]) unless c[0] < 0
//   Move      the fraction p of the part on a moves to b, and a returns randomised (c[0], c[1])
//   Seep      the fraction p of the part on a ends by seepage; the qubit returns randomised at its next Flush. One
//             step holds the seepage of all the time slices since the last step that involved the qubit.
//   Flush     what has seeped from a since its last operation returns randomised (c[0], c[1])
// A consequence c is an index into LeakEvents::req (-1: none). The Z on the partner belongs to the staying branch
// only, as in leak_chain and leak_faults.
struct LeakStep {
    enum Kind { Coin, Read, Exchange, End, Move, Seep, Flush };
    Kind kind;
    int a, b;
    double p;
    int c[4];
};
struct LeakEvents {
    std::vector<FaultDesc> req;                                  // the distinct consequences; p: probability per shot over all excitations
    std::vector<double> weight;                                  // per excitation: its probability per shot
    std::vector<int> start;                                      // per excitation: the qubit that leaks
    long steps{0};                                               // over all excitations
    double transport{0};
};
// Run the steps of one excitation over weights of type W (a probability, or a SignedWeight). on[q]: the part of the
// excitation on qubit q; seeped[q]: what has seeped from q since its last operation; done: the part that has ended.
// coin(part, c, p) is called for every consequence c of a part, with the probability p of c given that part;
// read(part, step) for a Read step.
template <class W, class Coin, class Read>
inline void replay_leak_steps(const std::vector<LeakStep>& steps, double t, std::vector<W>& on, std::vector<W>& seeped, W& done, Coin&& coin, Read&& read) {
    for (const auto& s : steps) {
        W& A = on[std::size_t(s.a)];
        switch (s.kind) {
        case LeakStep::Coin: coin(A, s.c[0], s.p); coin(A, s.c[1], s.p); break;
        case LeakStep::Read: read(A, s); break;
        case LeakStep::Exchange: {
            W& B = on[std::size_t(s.b)];
            W stay_a = A * (1 - t), move_a = A * t, stay_b = B * (1 - t), move_b = B * t;
            coin(stay_a, s.c[3], 0.5); coin(move_a, s.c[0], 0.5); coin(move_a, s.c[1], 0.5);
            coin(stay_b, s.c[1], 0.5); coin(move_b, s.c[2], 0.5); coin(move_b, s.c[3], 0.5);
            stay_a += move_b; stay_b += move_a;
            A = std::move(stay_a); B = std::move(stay_b);
            break;
        }
        case LeakStep::End: case LeakStep::Move: {
            W part = A * s.p;
            A = A * (1 - s.p);
            coin(part, s.c[0], 0.5); coin(part, s.c[1], 0.5);
            if (s.kind == LeakStep::Move) on[std::size_t(s.b)] += part; else done += part;
            break;
        }
        case LeakStep::Seep: seeped[std::size_t(s.a)] += A * s.p; A = A * (1 - s.p); break;
        case LeakStep::Flush: {
            W& S = seeped[std::size_t(s.a)];
            coin(S, s.c[0], 0.5); coin(S, s.c[1], 0.5);
            done += S; S = W();
            break;
        }
        }
    }
}
// A probability and, per detector, that probability times the mean sign of the detector over the consequences so far
// (+1: not flipped, -1: flipped). A detector that is not listed has had no consequence: its value is w.
struct SignedWeight {
    double w{0};
    std::vector<std::pair<int, double>> s;                       // sorted by detector
    std::vector<std::pair<int, double>>::iterator find(int d) {
        return std::lower_bound(s.begin(), s.end(), d, [](const std::pair<int, double>& e, int v) { return e.first < v; });
    }
    void flip(int d, double f) {                                 // a consequence with probability p on detector d: f = 1 - 2 p
        if (w == 0 && s.empty()) return;
        auto it = find(d);
        if (it != s.end() && it->first == d) it->second *= f; else s.insert(it, {d, w * f});
    }
    double at(int d) { auto it = find(d); return it != s.end() && it->first == d ? it->second : w; }
    void set(int d, double v) {
        if (w == 0 && s.empty()) return;
        auto it = find(d);
        if (it != s.end() && it->first == d) it->second = v; else s.insert(it, {d, v});
    }
    SignedWeight operator*(double f) const {
        SignedWeight r;
        if (f == 0) return r;
        r.w = w * f; r.s = s;
        for (auto& e : r.s) e.second *= f;
        return r;
    }
    SignedWeight& operator+=(const SignedWeight& o) {
        if (o.w == 0 && o.s.empty()) return *this;
        std::vector<std::pair<int, double>> m;
        m.reserve(s.size() + o.s.size());
        std::size_t i = 0, j = 0;
        while (i < s.size() || j < o.s.size()) {
            if (j == o.s.size() || (i < s.size() && s[i].first < o.s[j].first)) { m.push_back({s[i].first, s[i].second + o.w}); ++i; }
            else if (i == s.size() || o.s[j].first < s[i].first) { m.push_back({o.s[j].first, w + o.s[j].second}); ++j; }
            else { m.push_back({s[i].first, s[i].second + o.s[j].second}); ++i; ++j; }
        }
        s.swap(m); w += o.w;
        return *this;
    }
};
// visit(e, steps) is called for every excitation e, in program order, with its steps (they are not kept: a long
// program has many). The consequences get the same indices in every call for the same program and cutoff, so a
// second call can use what was computed from the first call's req (their detector signatures, for one).
template <class Visit>
inline LeakEvents leak_events(const FrameProgram& F, double cutoff, Visit&& visit) {
    LeakEvents out;
    out.transport = F.transport;
    if (!F.leakage) return out;
    const std::size_t nq = std::size_t(F.n);
    const int nm = int(F.moments.size());
    const double t = F.transport, drop = 0.1 * cutoff;
    std::map<std::tuple<int, int, int>, int> req_id;             // (moment, qubit, Pauli) or (-1, cbit, 0)
    auto pauli_req = [&](int m, int q, int P) {
        auto [it, fresh] = req_id.try_emplace(std::make_tuple(m, q, P), int(out.req.size()));
        if (fresh) { FaultDesc d{m, 0, -1, 1, {P, 0}, {q, 0}, 0.0, "leakage"}; d.owner[0] = q; out.req.push_back(std::move(d)); }
        return it->second;
    };
    auto flip_req = [&](int m, int cbit, int q) {
        auto [it, fresh] = req_id.try_emplace(std::make_tuple(-1, cbit, 0), int(out.req.size()));
        if (fresh) { FaultDesc d{m, 1, cbit, 0, {0, 0}, {0, 0}, 0.0, "leakage"}; d.owner[0] = q; out.req.push_back(std::move(d)); }
        return it->second;
    };
    std::vector<double> ga(nq, 0.0), seep(nq, 0.0);              // as in leak_chain: they decide where the excitation can be
    std::vector<double> kept(nq, 1.0);                           // per qubit: survival of seepage over the slices not yet in a Seep step
    std::vector<double> on(nq, 0.0), sp(nq, 0.0);                // the same by replay_leak_steps, for the probabilities of req
    std::vector<int> act;
    std::vector<char> in_act(nq, 0);
    std::vector<LeakStep> steps;
    auto touch = [&](int q) { if (!in_act[std::size_t(q)]) { in_act[std::size_t(q)] = 1; act.push_back(q); } };
    // the seepage of the slices since the last step on q, as one step: to be called before any other step on q
    auto settle = [&](int q) {
        if (kept[std::size_t(q)] < 1) steps.push_back({LeakStep::Seep, q, -1, 1 - kept[std::size_t(q)], {-1, -1, -1, -1}});
        kept[std::size_t(q)] = 1;
    };
    auto flush = [&](int m, int q) {                             // seepage since the qubit's last operation
        settle(q);
        if (seep[std::size_t(q)] > 0 && m > 0) steps.push_back({LeakStep::Flush, q, -1, 0.0, {pauli_req(m - 1, q, 1), pauli_req(m - 1, q, 3), -1, -1}});
        seep[std::size_t(q)] = 0;
    };
    // the excitation is on qubit q0 right after operation k0 of moment m0 (`steps` holds what the injection itself did)
    auto follow = [&](int m0, std::size_t k0, int q0, double w) {
        ga[std::size_t(q0)] = 1; touch(q0);
        double alive = 1;                                        // still leaked, or seeped and not yet acted
        for (int m = m0; m < nm && alive > cutoff; ++m) {
            const auto& fm = F.moments[std::size_t(m)];
            for (std::size_t k = (m == m0 ? k0 + 1 : 0); k < fm.ops.size(); ++k) {
                const auto& o = fm.ops[k];
                flush(m, o.a);
                if (o.op == Op::CZ) {
                    flush(m, o.b);
                    const double xa = ga[std::size_t(o.a)], xb = ga[std::size_t(o.b)];
                    if (xa == 0 && xb == 0) continue;
                    const bool ra = t > 0 && xa > 0, rb = t > 0 && xb > 0;       // a / b can return here
                    steps.push_back({LeakStep::Exchange, o.a, o.b, t,
                                     {ra ? pauli_req(m, o.a, 1) : -1, ra || xb > 0 ? pauli_req(m, o.a, 3) : -1,
                                      rb ? pauli_req(m, o.b, 1) : -1, rb || xa > 0 ? pauli_req(m, o.b, 3) : -1}});
                    const double na = (1 - t) * xa + t * xb, nb = (1 - t) * xb + t * xa;
                    ga[std::size_t(o.a)] = na < drop ? 0.0 : na; ga[std::size_t(o.b)] = nb < drop ? 0.0 : nb; touch(o.a); touch(o.b);
                } else if (ga[std::size_t(o.a)] == 0) continue;
                else if (o.op == Op::MEASURE) {
                    const double q = o.ref == 0 ? 1.0 : o.ref == 1 ? 0.0 : 0.5;
                    steps.push_back({LeakStep::Read, o.a, o.cbit, q, {q > 0 ? flip_req(m, o.cbit, o.a) : -1, -1, -1, -1}});
                } else if (o.op == Op::RESET && F.reset_removes_leakage) {
                    steps.push_back({LeakStep::End, o.a, -1, 1.0, {-1, -1, -1, -1}});
                    ga[std::size_t(o.a)] = 0;
                }
            }
            for (std::size_t i = 0; i < fm.dqlr.size(); ++i) {
                const int d = fm.dqlr[i];
                const double xd = ga[std::size_t(d)];
                if (xd == 0) continue;                           // what seeped before waits for the next operation
                flush(m + 1, d);
                if (F.dqlr_eff <= 0) continue;
                const int to = F.dqlr_transfer ? fm.dqlr_to[i] : -1;
                if (to >= 0) settle(to);
                steps.push_back({to >= 0 ? LeakStep::Move : LeakStep::End, d, to, F.dqlr_eff, {pauli_req(m, d, 1), pauli_req(m, d, 3), -1, -1}});
                if (to >= 0) { ga[std::size_t(to)] += F.dqlr_eff * xd; touch(to); }
                ga[std::size_t(d)] = (1 - F.dqlr_eff) * xd < drop ? 0.0 : (1 - F.dqlr_eff) * xd;
            }
            alive = 0;
            for (int q : act) {
                const double xq = ga[std::size_t(q)];
                if (xq > 0) {
                    const double kq = std::exp(-fm.duration_ns * F.seep_rate[std::size_t(q)]);
                    if (kq < 1) {
                        kept[std::size_t(q)] *= kq;
                        seep[std::size_t(q)] += xq * (1 - kq); ga[std::size_t(q)] = xq * kq < drop ? 0.0 : xq * kq;
                    }
                }
                alive += ga[std::size_t(q)] + seep[std::size_t(q)];
            }
        }
        // what is still leaked, and what seeped after a qubit's last operation, has no further consequence here
        for (int q : act) { ga[std::size_t(q)] = 0; seep[std::size_t(q)] = 0; kept[std::size_t(q)] = 1; in_act[std::size_t(q)] = 0; }
        act.clear();
        // how often each consequence happens
        double done = 0;
        on[std::size_t(q0)] = 1;
        auto count = [&](double& part, int c, double p) { if (c >= 0) out.req[std::size_t(c)].p += w * p * part; };
        replay_leak_steps(steps, t, on, sp, done, count, [&](double& part, const LeakStep& s) { count(part, s.c[0], s.p); });
        on[std::size_t(q0)] = 0;
        for (const auto& s : steps) {
            on[std::size_t(s.a)] = 0; sp[std::size_t(s.a)] = 0;
            if (s.b >= 0 && s.kind != LeakStep::Read) on[std::size_t(s.b)] = 0;
        }
        visit(out.weight.size(), steps);
        out.weight.push_back(w); out.start.push_back(q0); out.steps += long(steps.size());
        steps.clear();
    };
    for (int m0 = 0; m0 < nm; ++m0) {
        const auto& fm = F.moments[std::size_t(m0)];
        for (std::size_t k0 = 0; k0 < fm.ops.size(); ++k0) {
            const auto& o = fm.ops[k0];
            if (o.op == Op::CZ && o.pleak > 0) {
                const int other = o.mover == o.a ? o.b : o.a;    // the partner is randomised
                steps.push_back({LeakStep::Coin, o.mover, -1, 0.5, {pauli_req(m0, other, 1), pauli_req(m0, other, 3), -1, -1}});
                follow(m0, k0, o.mover, o.pleak);
            } else if ((o.op == Op::SX || o.op == Op::X) && F.leak_1q > 0) follow(m0, k0, o.a, F.leak_1q);
        }
    }
    return out;
}
inline LeakEvents leak_events(const FrameProgram& F, double cutoff = 1e-6) {
    return leak_events(F, cutoff, [](std::size_t, const std::vector<LeakStep>&) {});
}

// Where a consequence of the leakage goes that would flip classical bit c, if the qubit is leaked when c is read. The
// readout is then an assignment: the bit reads |1> whatever the frame says, so the consequence keeps everything but its
// flip of c. In its signature the detectors that c feeds are toggled, and the logical bit if the observable holds c.
// The herald model (build_herald_model) and the leakage prior (build_leakage_prior) both take the edge from here: a
// herald replaces what the weights hold of the leakage at its readout, so it must find it on the edge that it re-weights.
// This is for a leakage-removing reset, which ends the leakage after the readout: an excitation is leaked at one
// measure-qubit readout at most. A plain reset does not end it. The qubit is read again in the rounds that follow, each
// of these readouts replaces a flip, and where that leaves the consequence depends on how long the leakage lasts, which
// a model of one readout does not know. There the consequence stays where it is without leakage, in both models.
// The readouts of the data qubits at the end need no such rule: their outcome is random, so a leaked one is flipped with
// probability 1/2 whatever a consequence did to it.
struct LeakedReadout {
    std::vector<std::vector<int>> dets_of;                       // per classical bit: the detectors that it feeds
    std::vector<char> in_obs;                                    // ... and whether it feeds the observable
    bool read_once;
    LeakedReadout(const FrameProgram& F, const MemoryExperiment& E)
        : dets_of(std::size_t(std::max(F.nclbits, 1))), in_obs(std::size_t(std::max(F.nclbits, 1)), 0), read_once(F.reset_removes_leakage) {
        // a detector is the parity of its bits: a bit that it lists an even number of times does not feed it
        for (std::size_t d = 0; d < E.detectors.size(); ++d) for (int c : E.detectors[d]) {
            auto& of = dets_of[std::size_t(c)];
            if (!of.empty() && of.back() == int(d)) of.pop_back(); else of.push_back(int(d));
        }
        for (int c : E.observable) in_obs[std::size_t(c)] ^= 1;
    }
    // The edge of the consequence with signature f (its signature without leakage, detectors ascending) without its flip
    // of bit c. edge_for(detectors, logical) is the graph: an edge, -1 if it has none for them, -2 if nothing is flipped.
    // -2 here: flipping c was all that it did. -1: it stays on the edge of f, which stands for the same Pauli and so for
    // the same correction.
    template <class EdgeFor>
    int edge(const FaultSignature& f, int c, EdgeFor&& edge_for) const {
        if (!read_once) return -1;
        const auto& of = dets_of[std::size_t(c)];
        std::vector<int> rest;
        std::set_symmetric_difference(f.dets.begin(), f.dets.end(), of.begin(), of.end(), std::back_inserter(rest));
        return edge_for(rest, f.obs != (in_obs[std::size_t(c)] != 0));
    }
};
} // namespace frame_detail

// Build MemorySetup::herald_model (HeraldSpec::derived): follow the leakage through the circuit (leak_chain), compute
// the detector signature of every consequence with the fault enumeration, and collect, per heralded bit, the
// probability of a fault on each decoder-graph edge given that the bit's qubit was leaked. Consequences that share an
// edge are combined as independent faults. A consequence whose signature is not a graph edge (more than two
// detectors, or a logical flip the edge does not carry) is dropped and its probability reported in dropped_mass.
// The heralded readout is an assignment (HeraldModel): a consequence that would flip the bit in a circuit without
// leakage loses that flip (frame_detail::LeakedReadout). If nothing is left, the flip was its only effect and it is
// skipped. If what is left is not a graph edge, or the reset does not remove leakage, it stays on the edge of its full
// signature (unmoved_mass).
// max_rounds: how many rounds back and forward an excitation is followed; cutoff: the search also stops once the
// unexplained (backward) or surviving (forward) probability falls below it. min_prob: an edge whose combined
// conditional probability is below it is left out (pruned_mass); such edges would barely move a weight, and every
// re-weighted edge costs the exact decoder two terminals.
inline HeraldModel build_herald_model(const FrameProgram& F, const MemoryExperiment& E, const std::vector<char>& is_data, const MatchingDecoder& dec,
                                      int max_rounds = 8, double cutoff = 1e-3, double min_prob = 5e-3) {
    HeraldModel H; H.max_rounds = max_rounds; H.cutoff = cutoff; H.min_prob = min_prob;
    const auto LC = frame_detail::leak_chain(F, is_data, max_rounds, cutoff);
    const auto sig = fault_signatures(F, E, LC.req);
    const auto& uf = dec.union_find();
    // the graph edge of a signature; -1: not a graph edge; -2: flips nothing the decoder sees
    auto edge_for = [&](const std::vector<int>& dets, bool obs) {
        if (dets.empty()) return obs ? -1 : -2;
        if (dets.size() > 2) return -1;
        const int e = uf.edge_index(dets[0], dets.size() > 1 ? dets[1] : -1);
        return e >= 0 && (uf.edge[std::size_t(e)].obs != 0) == obs ? e : -1;
    };
    std::vector<int> edge_of(sig.size());
    for (std::size_t i = 0; i < sig.size(); ++i) edge_of[i] = edge_for(sig[i].dets, sig[i].obs);
    const frame_detail::LeakedReadout readout(F, E);
    H.prior = LC.prior; H.worst_unexplained = LC.worst_unexplained; H.requests = long(sig.size());
    H.cond.assign(LC.cons.size(), {});
    std::vector<std::pair<int, double>> v;
    for (std::size_t c = 0; c < LC.cons.size(); ++c) {
        v.clear();
        for (const auto& [id, p, replaced] : LC.cons[c]) {
            int e = edge_of[std::size_t(id)];
            if (replaced) {                                      // without its flip of bit c
                const int moved = readout.edge(sig[std::size_t(id)], int(c), edge_for);
                if (moved == -1 && e >= 0) H.unmoved_mass += p; else e = moved;
            }
            if (e == -2) continue;
            if (e < 0) { H.dropped_mass += p; continue; }
            H.kept_mass += p;
            v.push_back({e, p});
        }
        std::sort(v.begin(), v.end());
        auto& out = H.cond[c];
        for (const auto& [e, p] : v) {
            if (!out.empty() && out.back().first == e) out.back().second = out.back().second * (1 - p) + p * (1 - out.back().second);
            else out.push_back({e, p});
        }
        std::size_t w = 0;
        for (std::size_t i = 0; i < out.size(); ++i) { if (out[i].second >= min_prob) out[w++] = out[i]; else { H.pruned_mass += out[i].second; H.kept_mass -= out[i].second; } }
        out.resize(w);
    }
    return H;
}

// build_decoder = false skips the fault enumeration, the detector error model and the decoder (the expensive part):
// for runs that are decoded with another setup's decoder.
inline MemorySetup prepare_memory(const ChipDesign& D, const ChipReport& R, const NoiseModel& nm, int rounds, char basis = 'Z', bool build_decoder = true) {
    if (D.surface_d <= 0) throw std::runtime_error("chip is not a surface-code layout (generate it with topology 'surface')");
    MemorySetup M;
    M.code = rotated_surface_code(D.surface_d);
    M.exp = memory_experiment(M.code, rounds, basis);
    CompileOptions co; co.layout = "trivial";
    M.prog = compile(M.exp.circuit, chip_graph(D, R), co);
    if (M.prog.n_swaps) throw std::runtime_error("surface-code circuit needed SWAPs: couplers do not match the code layout");
    // data-qubit leakage removal: each data qubit is paired with a neighbouring measure qubit (least-loaded first)
    std::map<int, std::vector<int>> partners;
    if (nm.leakage && nm.dqlr) {
        std::map<int, int> load;
        for (std::size_t k = 0; k < M.code.data.size(); ++k) {
            int best = -1;
            for (const auto& st : M.code.stabs)
                if (std::find(st.support.begin(), st.support.end(), int(k)) != st.support.end())
                    if (best < 0 || load[st.qubit] < load[best]) best = st.qubit;
            if (best >= 0) { ++load[best]; partners[D.index_of(best)].push_back(D.index_of(M.code.data[k].qubit)); }
        }
    }
    M.frame = build_frame_program(M.prog, nm, true, M.exp.reference, partners);
    {
        const auto sim = sim_index(M.prog);
        M.is_data.assign(std::size_t(M.frame.n), 0);
        for (const auto& dq : M.code.data) { const int s = sim[std::size_t(D.index_of(dq.qubit))]; if (s >= 0) M.is_data[std::size_t(s)] = 1; }
        M.sim_xy.assign(std::size_t(M.frame.n), {0.0, 0.0});
        for (const auto& dq : M.code.data) { const int s = sim[std::size_t(D.index_of(dq.qubit))]; if (s >= 0) M.sim_xy[std::size_t(s)] = {0.5 * dq.x, 0.5 * dq.y}; }
        for (const auto& st : M.code.stabs) { const int s = sim[std::size_t(D.index_of(st.qubit))]; if (s >= 0) M.sim_xy[std::size_t(s)] = {0.5 * st.x, 0.5 * st.y}; }
        // detectors come in blocks of rounds + 1 per stabiliser of the memory basis (memory_experiment)
        for (const auto& st : M.code.stabs)
            if (st.type == basis) for (int r = 0; r <= rounds; ++r) M.det_xy.push_back({0.5 * st.x, 0.5 * st.y});
        if (M.det_xy.size() != M.exp.detectors.size()) throw std::runtime_error("prepare_memory: detector layout mismatch");
    }
    if (build_decoder) {
        const auto faults = enumerate_faults(M.frame, M.exp);
        M.dem = build_dem(faults, int(M.exp.detectors.size()));
        M.decoder = std::make_unique<MatchingDecoder>(M.dem);
        M.herald_edges = herald_footprints(M.frame, M.is_data, frame_detail::list_faults(M.frame), faults, *M.decoder);
    }
    return M;
}

// Fill M.herald_model for HeraldSpec::derived (not done by prepare_memory: it costs a second pass of signatures).
inline void prepare_herald_model(MemorySetup& M, int max_rounds = 8, double cutoff = 1e-3, double min_prob = 5e-3) {
    if (!M.decoder) throw std::runtime_error("prepare_herald_model: the setup has no decoder");
    M.herald_model = build_herald_model(M.frame, M.exp, M.is_data, *M.decoder, max_rounds, cutoff, min_prob);
}

// Expected number of detection events per shot of a detector error model whose faults are independent: a detector
// fires when an odd number of its edges do. Hyperedge faults are not in the model, so this is a lower bound.
inline double expected_defects(const DetectorErrorModel& dem) {
    std::vector<double> x(std::size_t(std::max(dem.n_det, 0)), 1.0);
    for (const auto& e : dem.edges) { x[std::size_t(e.a)] *= 1 - 2 * e.p; if (e.b >= 0) x[std::size_t(e.b)] *= 1 - 2 * e.p; }
    double s = 0; for (double v : x) s += 0.5 * (1 - v);
    return s;
}

// Detection events that leakage adds per shot, excitation by excitation (first order: the excitations of a shot are
// taken not to overlap). For one excitation the result follows the transitions of sample_shot branch by branch
// (frame_detail::leak_events): every branch of its course carries its own consequences, so a detector that two
// consequences of the same branch flip does not fire, and consequences of branches that exclude each other are not
// combined. A readout of a leaked qubit is an assignment, as in the sampler: the bit reads |1> (up to the readout
// error) whatever the frame says, so what earlier consequences and Pauli faults did to that bit is replaced. For this
// the model keeps, next to every detector, the sign of the detector without the bits the excitation can be read at.
// The Pauli noise of the circuit enters as the mean sign of each of these sets of bits; a detector that fires for
// another reason is un-fired by a flip. An edge model holds every consequence as an independent fault. Of all this it
// can express one thing, the flip that a consequence loses at a leaked readout (LeakagePrior), so expected_defects() of
// a model with a leakage prior is larger; the ratio says how far the edge model is from the leakage it describes.
// Consequences that flip more than two detectors are counted here. by_detector (optional): the extra firing
// probability of every detector. Two limits keep the work bounded: the course of an excitation is followed down to
// `cutoff` (leak_events), and a readout is treated as an assignment only where at least assign_min of the excitation
// is on the qubit (a smaller part flips the bit like any other consequence). On Gamma-1 at d = 5 the defaults move
// the result by 2e-5 of its value against limits a hundred times smaller, far below what a comparison with a sampler
// resolves.
struct LeakageDefects {
    double events{0};                // expected injections per shot
    double defects{0};               // expected extra detection events per shot
    long injections{0};              // places where an excitation can start
};
inline LeakageDefects leakage_defects(const FrameProgram& F, const MemoryExperiment& E, double cutoff = 1e-4,
                                      std::vector<double>* by_detector = nullptr, double assign_min = 1e-3) {
    LeakageDefects out;
    const int n_det = int(E.detectors.size());
    if (by_detector) by_detector->assign(std::size_t(n_det), 0.0);
    const auto LE = frame_detail::leak_events(F, cutoff);        // first pass: the consequences, for their signatures
    out.injections = long(LE.weight.size());
    for (double w : LE.weight) out.events += w;
    if (LE.weight.empty()) return out;                           // (without consequences a leaked readout still replaces Pauli faults)
    // what every consequence flips as a Pauli in the circuit without leakage: detectors, and classical bits
    auto sig = fault_signatures(F, E, LE.req);
    const std::size_t ncl = std::size_t(std::max(F.nclbits, 1));
    MemoryExperiment bitwise;
    bitwise.detectors.resize(ncl);
    for (std::size_t c = 0; c < ncl; ++c) bitwise.detectors[c] = {int(c)};
    auto bits = fault_signatures(F, bitwise, LE.req);
    for (auto& f : sig) std::sort(f.dets.begin(), f.dets.end());
    for (auto& f : bits) std::sort(f.dets.begin(), f.dets.end());
    std::vector<std::vector<int>> dets_of(ncl);
    for (int d = 0; d < n_det; ++d) for (int c : E.detectors[std::size_t(d)]) dets_of[std::size_t(c)].push_back(d);
    // the circuit's Pauli noise: the mean sign of a set of bits is the product of 1 - 2 p over the faults that flip an
    // odd number of them
    std::vector<std::vector<int>> faults_of(ncl);                // per bit: the faults that flip it
    std::vector<double> fault_sign;                              // per fault: 1 - 2 p
    for (const auto& f : fault_signatures(F, bitwise, frame_detail::list_faults(F))) {
        if (f.dets.empty()) continue;
        for (int c : f.dets) faults_of[std::size_t(c)].push_back(int(fault_sign.size()));
        fault_sign.push_back(1 - 2 * f.p);
    }
    std::map<std::vector<int>, double> known_sign;
    std::vector<char> odd_flips(fault_sign.size(), 0);
    auto quiet_sign = [&](const std::vector<int>& set) {         // of a sorted set of bits
        auto [it, fresh] = known_sign.try_emplace(set, 1.0);
        if (!fresh) return it->second;
        double x = 1;
        for (int c : set) for (int f : faults_of[std::size_t(c)]) odd_flips[std::size_t(f)] ^= 1;
        for (int c : set) for (int f : faults_of[std::size_t(c)]) if (odd_flips[std::size_t(f)]) { x *= fault_sign[std::size_t(f)]; odd_flips[std::size_t(f)] = 0; }
        return it->second = x;
    };
    std::vector<std::vector<int>> det_bits = E.detectors;
    std::vector<double> xq;                                      // the same for every detector
    for (auto& v : det_bits) { std::sort(v.begin(), v.end()); xq.push_back(quiet_sign(v)); }
    std::vector<double> read_sign(ncl, 1.0);                     // per bit: 1 - 2 x its readout error, which also acts on a leaked qubit's bit
    for (const auto& fm : F.moments) for (const auto& o : fm.ops) if (o.op == Op::MEASURE) read_sign[std::size_t(o.cbit)] = 1 - 2 * o.p;
    std::vector<frame_detail::SignedWeight> on(std::size_t(F.n)), seeped(std::size_t(F.n));
    std::vector<double> on_p(std::size_t(F.n), 0.0), seeped_p(std::size_t(F.n), 0.0);
    // per excitation: the bits it can be read at (K), and for every detector that holds some of them the detector
    // without each subset of them. Such a reduced detector has the index n_det + its place in `reduced`.
    struct Reduced { int det; std::vector<int> without; double quiet; };
    std::vector<int> K, dets, in_det, id_of, rest_bits;
    std::vector<char> assigns;                                   // per step: a Read that is treated as an assignment
    std::vector<Reduced> reduced;
    std::vector<std::vector<std::pair<int, int>>> assign;       // per bit of K: (set that holds the bit, the same set without it or -1 if empty)
    frame_detail::leak_events(F, cutoff, [&](std::size_t s, const std::vector<frame_detail::LeakStep>& steps) {
        K.clear(); dets.clear(); reduced.clear();
        // how much of the excitation is on the qubit at each readout
        assigns.assign(steps.size(), 0);
        {
            double done = 0;
            on_p[std::size_t(LE.start[s])] = 1;
            frame_detail::replay_leak_steps(steps, LE.transport, on_p, seeped_p, done, [](double&, int, double) {}, [&](double& part, const frame_detail::LeakStep& st) {
                if (st.p != 0.5 && part >= assign_min) { assigns[std::size_t(&st - steps.data())] = 1; K.push_back(st.b); }
            });
            on_p[std::size_t(LE.start[s])] = 0;
            for (const auto& st : steps) {
                on_p[std::size_t(st.a)] = 0; seeped_p[std::size_t(st.a)] = 0;
                if (st.b >= 0 && st.kind != frame_detail::LeakStep::Read) on_p[std::size_t(st.b)] = 0;
            }
        }
        std::sort(K.begin(), K.end()); K.erase(std::unique(K.begin(), K.end()), K.end());
        assign.assign(K.size(), {});
        for (int k : K) for (int d : dets_of[std::size_t(k)]) dets.push_back(d);
        std::sort(dets.begin(), dets.end()); dets.erase(std::unique(dets.begin(), dets.end()), dets.end());
        for (int d : dets) {
            in_det.clear();                                      // places in K of the bits of detector d
            for (int c : E.detectors[std::size_t(d)]) { auto it = std::lower_bound(K.begin(), K.end(), c); if (it != K.end() && *it == c) in_det.push_back(int(it - K.begin())); }
            const std::size_t n = in_det.size();
            if (n > 12) throw std::runtime_error("leakage_defects: a detector holds more than 12 bits that one excitation can be read at");
            id_of.assign(std::size_t(1) << n, -1);               // per subset of those bits: the index of the detector without them
            id_of[0] = d;
            for (std::size_t mask = 1; mask < id_of.size(); ++mask) {
                if (mask + 1 == id_of.size() && n == E.detectors[std::size_t(d)].size()) continue;   // nothing left
                id_of[mask] = n_det + int(reduced.size());
                Reduced r; r.det = d;
                for (std::size_t i = 0; i < n; ++i) if (mask >> i & 1) r.without.push_back(K[std::size_t(in_det[i])]);
                std::sort(r.without.begin(), r.without.end());
                rest_bits.clear();
                std::set_difference(det_bits[std::size_t(d)].begin(), det_bits[std::size_t(d)].end(), r.without.begin(), r.without.end(), std::back_inserter(rest_bits));
                r.quiet = quiet_sign(rest_bits);
                reduced.push_back(std::move(r));
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t mask = 0; mask < id_of.size(); ++mask)
                    if (!(mask >> i & 1)) assign[std::size_t(in_det[i])].push_back({id_of[mask], id_of[mask | (std::size_t(1) << i)]});
        }
        auto coin = [&](frame_detail::SignedWeight& part, int c, double p) {
            if (c < 0 || p <= 0) return;
            const double f = 1 - 2 * p;
            const auto& fd = sig[std::size_t(c)].dets; const auto& fb = bits[std::size_t(c)].dets;
            for (int d : fd) part.flip(d, f);
            for (std::size_t x = 0; x < reduced.size(); ++x) {
                bool odd = std::binary_search(fd.begin(), fd.end(), reduced[x].det);
                for (int k : reduced[x].without) odd ^= std::binary_search(fb.begin(), fb.end(), k);
                if (odd) part.flip(n_det + int(x), f);
            }
        };
        auto read = [&](frame_detail::SignedWeight& part, const frame_detail::LeakStep& st) {
            // a random outcome stays random; a part too small for an assignment flips the bit as a consequence
            if (!assigns[std::size_t(&st - steps.data())]) { coin(part, st.c[0], st.p); return; }
            // the bit is flipped (p = 1) or not (p = 0), up to the readout error: every set that holds it takes the
            // sign of the rest of the set
            const std::size_t i = std::size_t(std::lower_bound(K.begin(), K.end(), st.b) - K.begin());
            const double c = (1 - 2 * st.p) * read_sign[std::size_t(st.b)];
            for (const auto& [with, rest] : assign[i]) part.set(with, c * (rest < 0 ? part.w : part.at(rest)));
        };
        // The sets that an assignment reads or writes start from their own Pauli noise and are listed from the start, so
        // that every part of the excitation holds them; every other detector is kept relative to its noise.
        frame_detail::SignedWeight all;
        auto& first = on[std::size_t(LE.start[s])];
        first.w = 1;
        for (int d : dets) first.s.push_back({d, xq[std::size_t(d)]});
        for (std::size_t x = 0; x < reduced.size(); ++x) first.s.push_back({n_det + int(x), reduced[x].quiet});
        frame_detail::replay_leak_steps(steps, LE.transport, on, seeped, all, coin, read);
        auto collect = [&](int q) {
            all += on[std::size_t(q)]; all += seeped[std::size_t(q)];
            on[std::size_t(q)] = {}; seeped[std::size_t(q)] = {};
        };
        collect(LE.start[s]);
        for (const auto& st : steps) { collect(st.a); if (st.b >= 0 && st.kind != frame_detail::LeakStep::Read) collect(st.b); }
        // all.w = 1; a detector's value is its mean sign given the excitation
        double extra = 0;
        for (const auto& [d, v] : all.s) {
            if (d >= n_det) break;                               // the reduced detectors
            const double noise = xq[std::size_t(d)];
            const double x = std::binary_search(dets.begin(), dets.end(), d) ? 0.5 * (noise * all.w - v) : 0.5 * noise * (all.w - v);
            extra += x;
            if (by_detector) (*by_detector)[std::size_t(d)] += LE.weight[s] * x;
        }
        out.defects += LE.weight[s] * extra;
    });
    return out;
}

// The leakage faults of a program as edge probabilities of `dem` (LeakagePrior). heralds = nullptr: blind. Otherwise
// herald-aware, for heralds of that fidelity and false rate on the readouts of the measure qubits (is_data: which
// qubits are data qubits). A consequence whose signature is not an edge of the model becomes a new edge if it flips one
// or two detectors (returned in `extra`, in the order they are to be appended) and is dropped otherwise.
// A consequence that would flip the bit of a measure qubit's readout is split: the part with which the qubit is leaked at
// that readout goes where the assignment leaves it (frame_detail::LeakedReadout), on an edge of the model or of the new
// ones above; the rest has its signature in a circuit without leakage. The parts are the herald model's: the
// probability Z_c that the qubit is leaked at readout c (what silent readouts leave of it, rho[c], for a herald-aware
// prior) times that of the consequence given that it is, from leak_chain over the whole program.
inline LeakagePrior build_leakage_prior(const FrameProgram& F, const MemoryExperiment& E, const DetectorErrorModel& dem, const std::vector<char>& is_data,
                                        std::vector<DEMEdge>* extra = nullptr, const HeraldSpec* heralds = nullptr) {
    LeakagePrior P;
    P.edge.assign(dem.edges.size(), 0.0);
    // a readout that always heralds has no silence to learn from, and one that heralds a leaked qubit less often than
    // another qubit is not evidence of leakage by its silence: both count as no herald
    const double silence = heralds && heralds->false_rate < 1 ? std::min(1.0, (1 - heralds->fidelity) / (1 - heralds->false_rate)) : 1.0;
    const auto LF = frame_detail::leak_faults(F, heralds ? &is_data : nullptr, silence);
    if (heralds) { P.herald_aware = true; P.fidelity = heralds->fidelity; P.false_rate = heralds->false_rate; P.rho = LF.rho; P.held = P.edge; }
    P.events = LF.events; P.requests = long(LF.req.size());
    const auto sig = LF.req.empty() ? std::vector<FaultSignature>{} : fault_signatures(F, E, LF.req);
    std::map<std::tuple<int, int, int>, int> at;
    for (std::size_t i = 0; i < dem.edges.size(); ++i) at[std::make_tuple(dem.edges[i].a, dem.edges[i].b, int(dem.edges[i].obs))] = int(i);
    auto edge_for = [&](const std::vector<int>& dets, bool obs) {   // -1: not an edge; -2: flips nothing
        if (dets.empty()) return obs ? -1 : -2;
        if (dets.size() > 2) return -1;
        const auto it = at.find(std::make_tuple(dets[0], dets.size() == 2 ? dets[1] : -1, int(obs)));
        return it == at.end() ? -1 : it->second;
    };
    // the edge of every consequence without leakage, and the probability that it is there: at first all of it
    std::vector<DEMEdge> fresh;
    std::vector<int> home(sig.size());
    std::vector<double> there(sig.size()), quiet = LF.silent;
    for (std::size_t i = 0; i < sig.size(); ++i) {
        const auto& f = sig[i];
        there[i] = LF.req[i].p;
        home[i] = edge_for(f.dets, f.obs);
        if (home[i] != -1 || f.dets.empty() || f.dets.size() > 2) continue;
        home[i] = int(dem.edges.size() + fresh.size());
        fresh.push_back({f.dets[0], f.dets.size() == 2 ? f.dets[1] : -1, f.obs, 0.0});
        at[std::make_tuple(fresh.back().a, fresh.back().b, int(f.obs))] = home[i];
    }
    P.edge.resize(dem.edges.size() + fresh.size(), 0.0);
    if (heralds) P.held.resize(P.edge.size(), 0.0);
    // the parts that a leaked readout moves to another edge
    struct Part { int edge; double p, silent; };
    std::vector<Part> moved;
    if (F.reset_removes_leakage && !sig.empty()) {
        const auto LC = frame_detail::leak_chain(F, is_data, std::numeric_limits<int>::max(), 1e-6, true);
        const frame_detail::LeakedReadout readout(F, E);
        std::map<std::tuple<int, int, int>, std::size_t> index;  // (moment, qubit, Pauli) -> consequence
        for (std::size_t i = 0; i < sig.size(); ++i) if (LF.req[i].kind == 0) index[std::make_tuple(LF.req[i].moment, LF.req[i].q[0], LF.req[i].P[0])] = i;
        for (std::size_t c = 0; c < LC.cons.size(); ++c) for (const auto& k : LC.cons[c]) {
            const auto& d = LC.req[std::size_t(k.req)];
            const auto it = index.find(std::make_tuple(d.moment, d.q[0], d.P[0]));
            if (it == index.end()) continue;                     // below what leak_faults records
            const std::size_t i = it->second;
            const int to = readout.edge(sig[i], int(c), edge_for);
            const double p = LC.prior[c] * k.p;
            if (to == -1 && home[i] >= 0) P.unmoved_mass += p;
            if (to == -1 || to == home[i]) continue;             // (the same edge: a bit that feeds no detector)
            const double silent = heralds ? LF.rho[c] * k.p : p;
            there[i] -= p;
            if (heralds) quiet[i] -= silent;
            if (to >= 0) { moved.push_back({to, p, silent}); P.moved_mass += p; }
        }
        // what is left is a difference of two sums that agree to first order: not below zero
        for (std::size_t i = 0; i < sig.size(); ++i) {
            if (there[i] == LF.req[i].p) continue;
            there[i] = std::max(0.0, there[i]);
            if (heralds) quiet[i] = std::clamp(quiet[i], 0.0, there[i]);
        }
    }
    auto combine = [](double& acc, double p) { acc = acc * (1 - p) + p * (1 - acc); };
    auto put = [&](int e, double p, double silent) {
        combine(P.edge[std::size_t(e)], p);
        if (heralds) combine(P.held[std::size_t(e)], silent);
        P.mass += p;
    };
    for (std::size_t i = 0; i < sig.size(); ++i) {
        if (home[i] >= 0) put(home[i], there[i], heralds ? quiet[i] : 0.0);
        else if (home[i] == -1) P.dropped_mass += there[i];
    }
    for (const auto& m : moved) put(m.edge, m.p, m.silent);
    if (!heralds) P.held = P.edge;
    P.new_edges = int(fresh.size());
    if (extra) *extra = std::move(fresh);
    return P;
}

// Add the leakage faults to the setup's detector error model and rebuild its decoder (LeakagePrior). heralds = nullptr:
// blind. Otherwise herald-aware, for a decoder that uses the heralds of a readout with that fidelity and false rate
// (HeraldSpec::fidelity, false_rate). The edges of the decoder graph keep their indices: the model keeps its edges in
// place and new ones go to the end, and the decoder numbers edges in the order they come. The herald model therefore
// stays valid, unless leakage brings new edges or changes which of two parallel edges the decoder keeps: it is then
// built again. A herald-aware prior for derived weights builds it if the setup has none. The herald footprints are built
// again with the faults of leakage among those of a measure qubit's round. A streaming decoder or a pointer to the
// setup's decoder taken before this call is out of date after it.
inline void apply_leakage_prior(MemorySetup& M, const HeraldSpec* heralds = nullptr) {
    if (!M.decoder) throw std::runtime_error("apply_leakage_prior: the setup has no decoder");
    if (!M.leak_prior.empty()) throw std::runtime_error("apply_leakage_prior: the setup already holds a leakage prior");
    if (!M.frame.leakage) return;                                // no leakage model: nothing to add
    std::vector<DEMEdge> extra;
    LeakagePrior P = build_leakage_prior(M.frame, M.exp, M.dem, M.is_data, &extra, heralds);
    DetectorErrorModel dem = M.dem;
    for (std::size_t i = 0; i < M.dem.edges.size(); ++i) { double& p = dem.edges[i].p; const double h = P.held[i]; p = p * (1 - h) + h * (1 - p); }
    for (std::size_t j = 0; j < extra.size(); ++j) { extra[j].p = P.held[M.dem.edges.size() + j]; dem.edges.push_back(extra[j]); }
    auto dec = std::make_unique<MatchingDecoder>(dem);
    const auto& was = M.decoder->union_find().edge; const auto& now = dec->union_find().edge;
    bool same_graph = was.size() == now.size();
    for (std::size_t k = 0; same_graph && k < was.size(); ++k) same_graph = was[k].obs == now[k].obs;
    HeraldModel H = M.herald_model;
    if (!H.empty() && !same_graph) H = build_herald_model(M.frame, M.exp, M.is_data, *dec, H.max_rounds, H.cutoff, H.min_prob);
    if (H.empty() && heralds && heralds->derived) H = build_herald_model(M.frame, M.exp, M.is_data, *dec);
    auto list = frame_detail::list_faults(M.frame);
    const auto LF = frame_detail::leak_faults(M.frame);
    list.insert(list.end(), LF.req.begin(), LF.req.end());
    auto footprints = herald_footprints(M.frame, M.is_data, list, fault_signatures(M.frame, M.exp, list), *dec);
    M.dem = std::move(dem); M.decoder = std::move(dec); M.herald_edges = std::move(footprints); M.herald_model = std::move(H); M.leak_prior = std::move(P);
}

// A herald-aware leakage prior holds what a silent readout leaves (LeakagePrior), so its weights fit only a decoder
// that uses heralds of that fidelity and false rate. Called by every function that decodes with the setup's own model.
// used: the heralds the decoder gets, nullptr if it gets none.
inline void require_prior_use(const MemorySetup& M, const HeraldSpec* used, const char* where) {
    const LeakagePrior& P = M.leak_prior;
    if (!P.herald_aware || (used && used->fidelity == P.fidelity && used->false_rate == P.false_rate)) return;
    throw std::runtime_error(std::string(where) + ": the setup's leakage prior was built for a decoder that uses heralds of its fidelity and false rate");
}

inline MemoryResult summarize(const MemorySetup& M, long shots, long errors, double fired_sum) {
    MemoryResult r;
    r.d = M.code.d; r.rounds = M.exp.rounds; r.shots = shots; r.logical_errors = errors;
    r.p_logical = double(errors) / double(shots);
    r.p_logical_sem = std::sqrt(std::max(r.p_logical * (1 - r.p_logical), 1e-12) / double(shots));
    r.eps_per_round = eps_from_PL(r.p_logical, r.rounds);
    r.detection_rate = fired_sum / double(shots) / double(M.exp.detectors.size());
    r.total_ns = M.prog.duration_ns;
    r.round_ns = M.prog.duration_ns / double(r.rounds);
    r.hyperedge_faults = M.dem.hyperedge_faults;
    r.hyperedge_p = M.dem.hyperedge_p;
    r.undetectable_logical = M.dem.undetectable_logical;
    r.ignored_exchange_pairs = M.frame.ignored_exchange_pairs;
    // The matching graph only has edges for faults that flip one or two detectors. Say so when the circuit has others:
    // their errors are still simulated but the decoder has no prior for them, so the logical error is pessimistic for
    // this decoder and not comparable to a hypergraph decoder.
    if (r.hyperedge_faults > 0)
        std::fprintf(stderr, "qec warning: d=%d, %d rounds: %d fault mechanisms flip >2 detectors (total p %.2e) and are missing from the "
                     "matching graph\n", r.d, r.rounds, r.hyperedge_faults, r.hyperedge_p);
    if (r.undetectable_logical > 0)
        std::fprintf(stderr, "qec warning: d=%d, %d rounds: %d fault mechanisms flip the logical without any detector (distance-reducing)\n",
                     r.d, r.rounds, r.undetectable_logical);
    return r;
}

// Fast Monte Carlo with Pauli frames (+ leakage: a per-qubit flag outside the frame).
//  * CZ leakage: with the pair's probability the moving qubit leaves the subspace (|11> -> |20>); its partner is
//    projected, modelled as random X and Z.
//  * a leaked qubit ignores single-qubit gates; a CZ with a leaked partner applies an uncontrolled conditional phase
//    (random Z on the partner) and, with probability `transport`, moves the leakage to the partner;
//  * a leaked qubit reads out as |1>; RESET removes leakage only if the reset is leakage-removing;
//  * seepage |2> -> |1> at ~2/T1 returns the qubit in a random computational state; DQLR does so on demand.
//
// Determinism: the result is a function of (M, shots, seed, opt) only, bit for bit, whatever OMP_NUM_THREADS or the
// schedule (the decode time decode_us_per_shot is a wall-clock measurement and is the one exception).
//  * every shot reseeds its generator from (seed, shot index) -- frame_shot_seed above;
//  * shots are grouped in fixed blocks of kFrameBlock; each block sums its own tallies in shot order, and the block
//    partials are added in block order after the parallel loop. The integer tallies (errors, detections per round,
//    defect counts) are exact in any order; the leaked-time sums (leak_d, leak_m) are not, so this fixed order is what
//    makes them reproducible.
namespace frame_detail {
// Optional per-shot hooks of the frame sampler (run_memory_frame): heralded leakage from 3-state readout of the
// measure qubits, and an impact in progress (excess decay / dephasing from t_hit on, drawn from irng).
struct ShotHooks {
    const HeraldSpec* herald{nullptr};
    std::vector<int>* heralded{nullptr};
    long* heralds{nullptr};
    long* heralds_true{nullptr};
    bool hit{false};
    double t_hit{0};
    const double* t_start{nullptr};
    const ImpactSpec* impact{nullptr};
    const std::vector<double>* g{nullptr};
    Xoshiro256* irng{nullptr};
};
// The onset of shot s's impact (ImpactSpec), drawn from irng (seeded here with impact_shot_seed(seed, s)): whether the
// shot has one, its time t_hit and its spatial profile g by sim qubit (positions xy). irng is left after the onset
// draws; sample_shot continues it. Shared by run_memory_frame and the GPU sampler's host side (frame_gpu).
inline bool impact_onset(const ImpactSpec& IS, const FrameProgram& F, const std::vector<std::pair<double, double>>& xy, std::uint64_t seed,
                         long s, Xoshiro256& irng, double& t_hit, std::vector<double>& g) {
    irng = Xoshiro256(impact_shot_seed(seed, std::uint64_t(s)));
    if (!(irng.uniform() < IS.p_shot)) return false;
    t_hit = irng.uniform() * F.duration_ns;
    const int c = std::min(F.n - 1, int(irng.uniform() * F.n));
    const double r = IS.burst.radius;
    for (int q = 0; q < F.n; ++q) {
        const double dx = xy[std::size_t(q)].first - xy[std::size_t(c)].first;
        const double dy = xy[std::size_t(q)].second - xy[std::size_t(c)].second;
        g[std::size_t(q)] = r > 0 ? std::exp(-(dx * dx + dy * dy) / (2 * r * r)) : 1.0;
    }
    return true;
}
// Is the impact (onset t_hit) acting during slice mi (start t_start, duration dur)?
inline bool impact_active(double t_start, double dur, double t_hit) { return dur > 0 && t_start + 0.5 * dur >= t_hit; }
// Severity factor of the impact over slice mi (multiplied by g[q] per qubit)
inline double impact_decay(const ImpactSpec& I, double t_start, double dur, double t_hit) {
    const double tmid = t_start + 0.5 * dur;
    return std::exp(-(tmid - t_hit) / (I.burst.tau_ms * 1e6));
}
// The impact's channel on one qubit over one slice, state-aware as in build_frame_program: kind 0 none (no draw),
// 1 bit flip with probability a (qubit known in |1>), 2 X / Y / Z with probabilities a, a, b (state unknown).
struct ImpactChannel { int kind{0}; double a{0}, b{0}; };
inline ImpactChannel impact_channel(const ImpactSpec& I, double decay, double gq, int kq, double dur) {
    ImpactChannel ch;
    const double sv = decay * gq;
    if (sv < 1e-9 || kq == 0) return ch;
    const double r1 = I.burst.t1_peak_us > 0 ? sv / (I.burst.t1_peak_us * 1e3) : 0.0;
    const double rphi = I.burst.tphi_peak_us > 0 ? sv / (I.burst.tphi_peak_us * 1e3) : 0.0;
    const double gamma = 1 - std::exp(-dur * r1);
    if (kq == 1) { ch.kind = 1; ch.a = gamma; return ch; }
    const double px = gamma / 4, pz = std::max(0.0, (1 - std::exp(-dur * (0.5 * r1 + rphi))) / 2 - px);
    ch.kind = 2; ch.a = px; ch.b = pz;
    return ch;
}
// One shot of the frame Monte Carlo through every time slice of F: Pauli frames x/z, measurement flips and leakage flags
// L (all zero on entry), drawing from rng (already seeded for this shot). Shared by run_memory_frame and
// run_surgery_frame (surgery.hpp), so both sample the same noise model with the same draws. leak_ev counts leakage
// injections; leak_d / leak_m accumulate the leaked time of data / measure qubits (is_data, by sim index).
inline void sample_shot(const FrameProgram& F, const std::vector<char>& is_data, Xoshiro256& rng, std::vector<std::uint8_t>& x,
                        std::vector<std::uint8_t>& z, std::vector<std::uint8_t>& flips, std::vector<std::uint8_t>& L,
                        long& leak_ev, double& leak_d, double& leak_m, const ShotHooks& h = {}) {
    auto randomize = [&](int q) { x[std::size_t(q)] = rng.uniform() < 0.5; z[std::size_t(q)] = rng.uniform() < 0.5; };
    int nleaked = 0;
    for (std::size_t mi = 0; mi < F.moments.size(); ++mi) {
        const auto& fm = F.moments[mi];
        for (const auto& o : fm.ops) {
            if (nleaked == 0 || !F.leakage) frame_detail::apply_op(o, x.data(), z.data(), flips.data());
            else {
                const bool la = L[std::size_t(o.a)] != 0;
                if (o.op == Op::CZ) {
                    const bool lb = L[std::size_t(o.b)] != 0;
                    if (!la && !lb) frame_detail::apply_op(o, x.data(), z.data(), flips.data());
                    else if (la != lb) {
                        const int leaked = la ? o.a : o.b, other = la ? o.b : o.a;
                        if (rng.uniform() < 0.5) z[std::size_t(other)] ^= 1;
                        if (F.transport > 0 && rng.uniform() < F.transport) { L[std::size_t(leaked)] = 0; randomize(leaked); L[std::size_t(other)] = 1; }
                    }
                } else if (o.op == Op::MEASURE) {
                    if (la) flips[std::size_t(o.cbit)] = o.ref >= 0 ? std::uint8_t(1 ^ o.ref) : std::uint8_t(rng.uniform() < 0.5);
                    else frame_detail::apply_op(o, x.data(), z.data(), flips.data());
                } else if (o.op == Op::RESET) {
                    if (!la) frame_detail::apply_op(o, x.data(), z.data(), flips.data());
                    else if (F.reset_removes_leakage) { L[std::size_t(o.a)] = 0; --nleaked; frame_detail::apply_op(o, x.data(), z.data(), flips.data()); }
                } else if (!la) frame_detail::apply_op(o, x.data(), z.data(), flips.data());
            }
            if (o.p > 0 && rng.uniform() < o.p) {
                if (o.op == Op::MEASURE) flips[std::size_t(o.cbit)] ^= 1;
                else if (o.op == Op::RESET) x[std::size_t(o.a)] ^= 1;
            }
            if (h.herald && o.op == Op::MEASURE && !is_data[std::size_t(o.a)]) {
                const bool leaked = L[std::size_t(o.a)] != 0;
                if (rng.uniform() < (leaked ? h.herald->fidelity : h.herald->false_rate)) {
                    *h.heralds += 1; *h.heralds_true += leaked;
                    h.heralded->push_back(o.cbit);
                }
            }
            if (F.leakage) {
                if (o.op == Op::CZ && o.pleak > 0 && !L[std::size_t(o.mover)] && rng.uniform() < o.pleak) {
                    const int other = o.mover == o.a ? o.b : o.a;
                    L[std::size_t(o.mover)] = 1; ++nleaked; leak_ev += 1;
                    if (!L[std::size_t(other)]) randomize(other);
                } else if ((o.op == Op::SX || o.op == Op::X) && F.leak_1q > 0 && !L[std::size_t(o.a)] && rng.uniform() < F.leak_1q) {
                    L[std::size_t(o.a)] = 1; ++nleaked; leak_ev += 1;
                }
            }
        }
        if (F.p1 > 0) for (int q : fm.ctrl1) if (rng.uniform() < F.p1) frame_detail::apply_pauli(1 + int(rng.uniform() * 3), q, x.data(), z.data());
        for (const auto& c2 : fm.ctrl2) if (c2.p > 0 && rng.uniform() < c2.p) {
            const int k = 1 + int(rng.uniform() * 15);
            if (k % 4) frame_detail::apply_pauli(k % 4, c2.a, x.data(), z.data());
            if (k / 4) frame_detail::apply_pauli(k / 4, c2.b, x.data(), z.data());
        }
        for (const auto& t : fm.zz) {
            const double r = rng.uniform();
            if (r < t.pa) z[std::size_t(t.a)] ^= 1;
            else if (r < t.pa + t.pb) z[std::size_t(t.b)] ^= 1;
            else if (r < t.pa + t.pb + t.pab) { z[std::size_t(t.a)] ^= 1; z[std::size_t(t.b)] ^= 1; }
        }
        for (const auto& dq : fm.deco) {
            const double r = rng.uniform();
            if (r < dq.px) x[std::size_t(dq.q)] ^= 1;
            else if (r < dq.px + dq.py) { x[std::size_t(dq.q)] ^= 1; z[std::size_t(dq.q)] ^= 1; }
            else if (r < dq.px + dq.py + dq.pz) z[std::size_t(dq.q)] ^= 1;
        }
        if (h.hit && impact_active(h.t_start[mi], fm.duration_ns, h.t_hit)) {
            // excess decay / dephasing of the impact, state-aware as in build_frame_program
            const double decay = impact_decay(*h.impact, h.t_start[mi], fm.duration_ns, h.t_hit);
            for (int q = 0; q < F.n; ++q) {
                const int kq = std::size_t(q) < fm.known.size() ? fm.known[std::size_t(q)] : 0;
                const ImpactChannel ch = impact_channel(*h.impact, decay, (*h.g)[std::size_t(q)], kq, fm.duration_ns);
                if (ch.kind == 1) { if (h.irng->uniform() < ch.a) x[std::size_t(q)] ^= 1; }
                else if (ch.kind == 2) {
                    const double px = ch.a, pz = ch.b, u = h.irng->uniform();
                    if (u < px) x[std::size_t(q)] ^= 1;
                    else if (u < 2 * px) { x[std::size_t(q)] ^= 1; z[std::size_t(q)] ^= 1; }
                    else if (u < 2 * px + pz) z[std::size_t(q)] ^= 1;
                }
            }
        }
        if (F.leakage) {
            for (std::size_t i = 0; i < fm.dqlr.size(); ++i) {
                const int q = fm.dqlr[i];
                // transfer (FrameProgram::dqlr_transfer): the pulse moves the leakage onto the measure qubit, which
                // stays leaked until its next leakage-removing reset; it does nothing if that qubit is leaked already
                const int to = F.dqlr_transfer ? fm.dqlr_to[i] : -1;
                if (L[std::size_t(q)] && !(to >= 0 && L[std::size_t(to)]) && rng.uniform() < F.dqlr_eff) {
                    L[std::size_t(q)] = 0; randomize(q);
                    if (to >= 0) L[std::size_t(to)] = 1; else --nleaked;
                }
                if (F.dqlr_err > 0 && rng.uniform() < F.dqlr_err) frame_detail::apply_pauli(1 + int(rng.uniform() * 3), q, x.data(), z.data());
            }
            if (nleaked > 0) {
                int nd = 0, nmq = 0;
                for (int q = 0; q < F.n; ++q) if (L[std::size_t(q)]) { if (is_data[std::size_t(q)]) ++nd; else ++nmq; }
                leak_d += fm.duration_ns * nd; leak_m += fm.duration_ns * nmq;
                for (int q = 0; q < F.n; ++q)
                    if (L[std::size_t(q)] && rng.uniform() < 1 - std::exp(-fm.duration_ns * F.seep_rate[std::size_t(q)])) {
                        L[std::size_t(q)] = 0; --nleaked; randomize(q);
                    }
            }
        }
    }
}
} // namespace frame_detail

#ifdef QPUFORGE_GPU
// Host side of the opt-in GPU frame sampler (gpu/frame_sampler.cu, C interface in frame_gpu_abi.h). The device runs
// sample_shot for every shot, with its herald and impact hooks; the host keeps everything else (detectors, decoding,
// tallies) and folds each shot's result in at the place where sample_shot would have run, in the same order, so
// run_memory_frame's and run_surgery_frame's results are the same bit for bit. A shot whose leaked-count list did not
// fit on the device is sampled again here with sample_shot.
namespace frame_gpu {
inline bool requested(int opt) {
    if (opt >= 0) return opt != 0;
    const char* v = std::getenv("QPUFORGE_FRAME_GPU");
    return v && std::string(v) == "1";
}
// The optional sample_shot hooks of a run (run_memory_frame's FrameRunOptions::herald and ::impact)
struct Hooks {
    const HeraldSpec* herald{nullptr};
    const ImpactSpec* impact{nullptr};
    const std::vector<std::pair<double, double>>* sim_xy{nullptr};   // qubit positions (impact injection)
};
// FrameProgram as flat arrays (qf_gpu_program points into them)
struct Flat {
    std::vector<int32_t> op_begin, op_code, op_a, op_b, op_quarter, op_cbit, op_ref, op_mover;
    std::vector<double> op_p, op_pleak;
    std::vector<int32_t> ctrl1_begin, ctrl1_q, ctrl2_begin, ctrl2_a, ctrl2_b;
    std::vector<double> ctrl2_p;
    std::vector<int32_t> zz_begin, zz_a, zz_b;
    std::vector<double> zz_pa, zz_pb, zz_pab;
    std::vector<int32_t> deco_begin, deco_q;
    std::vector<double> deco_px, deco_py, deco_pz;
    std::vector<int32_t> dqlr_begin, dqlr_q, dqlr_to;
    std::vector<double> seep_p;
    std::vector<uint8_t> is_data;
    qf_gpu_program prog{};
};
inline void flatten(const FrameProgram& F, const std::vector<char>& is_data, Flat& f, const HeraldSpec* herald = nullptr) {
    for (const auto& fm : F.moments) {
        f.op_begin.push_back(int32_t(f.op_code.size()));
        for (const auto& o : fm.ops) {
            f.op_code.push_back(int32_t(o.op)); f.op_a.push_back(o.a); f.op_b.push_back(o.b); f.op_quarter.push_back(o.quarter);
            f.op_cbit.push_back(o.cbit); f.op_ref.push_back(o.ref); f.op_mover.push_back(o.mover);
            f.op_p.push_back(o.p); f.op_pleak.push_back(o.pleak);
        }
        f.ctrl1_begin.push_back(int32_t(f.ctrl1_q.size()));
        for (int q : fm.ctrl1) f.ctrl1_q.push_back(q);
        f.ctrl2_begin.push_back(int32_t(f.ctrl2_a.size()));
        for (const auto& c : fm.ctrl2) { f.ctrl2_a.push_back(c.a); f.ctrl2_b.push_back(c.b); f.ctrl2_p.push_back(c.p); }
        f.zz_begin.push_back(int32_t(f.zz_a.size()));
        for (const auto& t : fm.zz) { f.zz_a.push_back(t.a); f.zz_b.push_back(t.b); f.zz_pa.push_back(t.pa); f.zz_pb.push_back(t.pb); f.zz_pab.push_back(t.pab); }
        f.deco_begin.push_back(int32_t(f.deco_q.size()));
        for (const auto& d : fm.deco) { f.deco_q.push_back(d.q); f.deco_px.push_back(d.px); f.deco_py.push_back(d.py); f.deco_pz.push_back(d.pz); }
        f.dqlr_begin.push_back(int32_t(f.dqlr_q.size()));
        for (std::size_t i = 0; i < fm.dqlr.size(); ++i) { f.dqlr_q.push_back(fm.dqlr[i]); f.dqlr_to.push_back(i < fm.dqlr_to.size() ? fm.dqlr_to[i] : -1); }
        // the expression of sample_shot, evaluated here (host libm) so the device never calls exp
        if (F.leakage) for (int q = 0; q < F.n; ++q) f.seep_p.push_back(1 - std::exp(-fm.duration_ns * F.seep_rate[std::size_t(q)]));
    }
    f.op_begin.push_back(int32_t(f.op_code.size())); f.ctrl1_begin.push_back(int32_t(f.ctrl1_q.size()));
    f.ctrl2_begin.push_back(int32_t(f.ctrl2_a.size())); f.zz_begin.push_back(int32_t(f.zz_a.size()));
    f.deco_begin.push_back(int32_t(f.deco_q.size())); f.dqlr_begin.push_back(int32_t(f.dqlr_q.size()));
    f.is_data.assign(std::size_t(F.n), 0);
    for (int q = 0; q < F.n && std::size_t(q) < is_data.size(); ++q) f.is_data[std::size_t(q)] = is_data[std::size_t(q)] ? 1 : 0;
    qf_gpu_program& p = f.prog;
    p.abi_version = QF_GPU_ABI_VERSION; p.n = F.n; p.nclbits = F.nclbits; p.nmoments = int32_t(F.moments.size());
    p.leakage = F.leakage; p.reset_removes_leakage = F.reset_removes_leakage; p.dqlr_transfer = F.dqlr_transfer;
    p.p1 = F.p1; p.leak_1q = F.leak_1q; p.transport = F.transport; p.dqlr_eff = F.dqlr_eff; p.dqlr_err = F.dqlr_err;
    p.herald = herald ? 1 : 0;
    p.herald_fidelity = herald ? herald->fidelity : 0.0; p.herald_false_rate = herald ? herald->false_rate : 0.0;
    auto ptr = [](const auto& v) { return v.empty() ? nullptr : v.data(); };
    p.op_begin = ptr(f.op_begin); p.op_code = ptr(f.op_code); p.op_a = ptr(f.op_a); p.op_b = ptr(f.op_b); p.op_quarter = ptr(f.op_quarter);
    p.op_cbit = ptr(f.op_cbit); p.op_ref = ptr(f.op_ref); p.op_mover = ptr(f.op_mover); p.op_p = ptr(f.op_p); p.op_pleak = ptr(f.op_pleak);
    p.ctrl1_begin = ptr(f.ctrl1_begin); p.ctrl1_q = ptr(f.ctrl1_q);
    p.ctrl2_begin = ptr(f.ctrl2_begin); p.ctrl2_a = ptr(f.ctrl2_a); p.ctrl2_b = ptr(f.ctrl2_b); p.ctrl2_p = ptr(f.ctrl2_p);
    p.zz_begin = ptr(f.zz_begin); p.zz_a = ptr(f.zz_a); p.zz_b = ptr(f.zz_b); p.zz_pa = ptr(f.zz_pa); p.zz_pb = ptr(f.zz_pb); p.zz_pab = ptr(f.zz_pab);
    p.deco_begin = ptr(f.deco_begin); p.deco_q = ptr(f.deco_q); p.deco_px = ptr(f.deco_px); p.deco_py = ptr(f.deco_py); p.deco_pz = ptr(f.deco_pz);
    p.dqlr_begin = ptr(f.dqlr_begin); p.dqlr_q = ptr(f.dqlr_q); p.dqlr_to = ptr(f.dqlr_to);
    p.seep_p = ptr(f.seep_p); p.is_data = ptr(f.is_data);
}
// The device's samples of shots [0, shots) of one frame program and seed.
struct Samples {
    int words{0}, run_cap{32};
    long shots{0}, resampled{0}, impacts{0};
    std::vector<uint32_t> flips, runs;
    std::vector<int32_t> leak_ev, nrun;
    std::vector<double> duration_ns;   // per moment (host replay of the leaked-time sums)
    // heralds: per shot, the heralded bits (same layout as flips) and how many of them were leaked; herald_order is
    // the classical bit of every measure-qubit measurement in program order, the order sample_shot records them in
    bool herald{false};
    std::vector<uint32_t> hflags;
    std::vector<int32_t> htrue;
    std::vector<int> herald_order;
    // Fold shot s in where sample_shot(F, ...) would have run: the same flips, leak_ev and leaked-time additions in the
    // same order, and (with heralds) the same heralded bits appended to *heralded in the same order and the same
    // counts. False if the device could not record the shot (the caller then runs sample_shot).
    bool replay(long s, std::vector<std::uint8_t>& fl, long& leak_ev_acc, double& leak_d, double& leak_m,
                std::vector<int>* heralded = nullptr, long* heralds = nullptr, long* heralds_true = nullptr) const {
        if (nrun[std::size_t(s)] < 0) return false;
        const uint32_t* row = flips.data() + std::size_t(s) * std::size_t(words);
        for (std::size_t c = 0; c < fl.size(); ++c) fl[c] = std::uint8_t((row[c / 32] >> (c % 32)) & 1u);
        if (herald && heralded) {
            const uint32_t* hrow = hflags.data() + std::size_t(s) * std::size_t(words);
            for (int c : herald_order)
                if ((hrow[std::size_t(c) / 32] >> (std::size_t(c) % 32)) & 1u) { heralded->push_back(c); *heralds += 1; }
            *heralds_true += htrue[std::size_t(s)];
        }
        leak_ev_acc += leak_ev[std::size_t(s)];
        const uint32_t* r = runs.data() + std::size_t(s) * std::size_t(run_cap);
        const int nr = nrun[std::size_t(s)];
        for (int k = 0; k < nr; ++k) {
            const int nd = int((r[k] >> 8) & 0xFF), nmq = int(r[k] & 0xFF);
            if (nd == 0 && nmq == 0) continue;   // sample_shot adds nothing here (or adds 0.0, which changes nothing)
            const std::size_t m_end = k + 1 < nr ? std::size_t(r[k + 1] >> 16) : duration_ns.size();
            for (std::size_t m = std::size_t(r[k] >> 16); m < m_end; ++m) { leak_d += duration_ns[m] * nd; leak_m += duration_ns[m] * nmq; }
        }
        return true;
    }
};
inline std::string device_info() {
    char buf[256] = {0};
    return qf_gpu_device_info(buf, int32_t(sizeof buf)) == 0 ? std::string(buf) : std::string();
}
// Sample on the device; false (with the reason) if it cannot, and the caller samples on the CPU.
// Impact injection: the host draws each shot's onset (impact_onset, the same generator and draws as the CPU run) and
// evaluates the impact's channel probabilities for every later slice and qubit (impact_channel: the exp calls stay on
// the host, as the seepage table does); the device then draws from the shot's impact generator, continued from the
// state after the onset. The tables are built for a bounded group of shots at a time.
struct ImpactTables {
    std::vector<int32_t> hit, m0;
    std::vector<int64_t> off;
    std::vector<uint64_t> state;
    std::vector<uint8_t> kind;
    std::vector<double> pa, pb;
    qf_gpu_impact view{};
};
// Build the tables of shots [s0, s_end) up to about max_entries entries; returns the end of the group.
inline long build_impact_tables(const FrameProgram& F, const ImpactSpec& IS, const std::vector<std::pair<double, double>>& xy,
                                const std::vector<double>& t_start, std::uint64_t seed, long s0, long s_end, std::size_t max_entries,
                                ImpactTables& T) {
    const int n = F.n; const int nm = int(F.moments.size());
    T.hit.clear(); T.m0.clear(); T.off.clear(); T.state.clear();
    std::vector<double> t_hits, gs;
    std::vector<double> g(static_cast<std::size_t>(n), 0.0);
    Xoshiro256 irng(0);
    std::size_t entries = 0;
    long s = s0;
    for (; s < s_end && (s == s0 || entries < max_entries); ++s) {
        double t_hit = 0;
        int idx = -1;
        if (frame_detail::impact_onset(IS, F, xy, seed, s, irng, t_hit, g)) {
            int m0 = 0;
            while (m0 < nm && !frame_detail::impact_active(t_start[std::size_t(m0)], F.moments[std::size_t(m0)].duration_ns, t_hit)) ++m0;
            if (m0 < nm) {
                idx = int(T.m0.size());
                T.m0.push_back(m0); T.off.push_back(int64_t(entries));
                for (std::uint64_t w : irng.s) T.state.push_back(w);
                t_hits.push_back(t_hit); gs.insert(gs.end(), g.begin(), g.end());
                entries += std::size_t(nm - m0) * std::size_t(n);
            }
        }
        T.hit.push_back(idx);
    }
    T.kind.assign(entries, 0); T.pa.assign(entries, 0.0); T.pb.assign(entries, 0.0);
    const long nimp = long(T.m0.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (long k = 0; k < nimp; ++k) {
        std::size_t e = std::size_t(T.off[std::size_t(k)]);
        const double t_hit = t_hits[std::size_t(k)];
        const double* gk = gs.data() + std::size_t(k) * std::size_t(n);
        for (int mi = T.m0[std::size_t(k)]; mi < nm; ++mi, e += std::size_t(n)) {
            const auto& fm = F.moments[std::size_t(mi)];
            if (!frame_detail::impact_active(t_start[std::size_t(mi)], fm.duration_ns, t_hit)) continue;   // kind 0: no draws
            const double decay = frame_detail::impact_decay(IS, t_start[std::size_t(mi)], fm.duration_ns, t_hit);
            for (int q = 0; q < n; ++q) {
                const int kq = std::size_t(q) < fm.known.size() ? fm.known[std::size_t(q)] : 0;
                const frame_detail::ImpactChannel ch = frame_detail::impact_channel(IS, decay, gk[q], kq, fm.duration_ns);
                T.kind[e + std::size_t(q)] = uint8_t(ch.kind); T.pa[e + std::size_t(q)] = ch.a; T.pb[e + std::size_t(q)] = ch.b;
            }
        }
    }
    auto ptr = [](const auto& v) { return v.empty() ? nullptr : v.data(); };
    T.view.hit = ptr(T.hit); T.view.m0 = ptr(T.m0); T.view.off = ptr(T.off); T.view.state = ptr(T.state);
    T.view.kind = ptr(T.kind); T.view.pa = ptr(T.pa); T.view.pb = ptr(T.pb);
    T.view.nimpacts = int32_t(nimp); T.view.nentries = int64_t(entries);
    return s;
}
// Sample on the device; false (with the reason) if it cannot, and the caller samples on the CPU. hk: the run's herald
// and impact hooks (run_memory_frame), sampled on the device too.
inline bool sample(const FrameProgram& F, const std::vector<char>& is_data, std::uint64_t seed, long shots, Samples& S, std::string& why,
                   const Hooks& hk = {}) {
    if (qf_gpu_abi_version() != QF_GPU_ABI_VERSION) { why = "GPU library ABI version differs from the headers"; return false; }
    if (F.moments.size() >= 65536) { why = "more than 65535 time slices"; return false; }
    if (hk.impact && (!hk.sim_xy || hk.sim_xy->size() != std::size_t(F.n))) { why = "impact injection needs qubit positions"; return false; }
    S.herald = hk.herald != nullptr;
    S.herald_order.clear();
    if (S.herald) {
        // the device records heralds as one flag per classical bit, so a bit may be heralded at most once
        std::vector<char> seen(std::size_t(std::max(F.nclbits, 1)), 0);
        for (const auto& fm : F.moments)
            for (const auto& o : fm.ops)
                if (o.op == Op::MEASURE && !is_data[std::size_t(o.a)]) {
                    if (o.cbit < 0 || o.cbit >= F.nclbits || seen[std::size_t(o.cbit)]) { why = "a classical bit is measured twice (heralds)"; return false; }
                    seen[std::size_t(o.cbit)] = 1; S.herald_order.push_back(o.cbit);
                }
    }
    const std::string dev = device_info();
    if (dev.empty()) { why = "no usable CUDA device"; return false; }
    Flat f; flatten(F, is_data, f, hk.herald);
    // test knob: a smaller run list makes shots overflow, which exercises the CPU fallback (gpu_frame_equivalence)
    if (const char* cap = std::getenv("QPUFORGE_FRAME_GPU_RUN_CAP")) S.run_cap = std::max(1, std::atoi(cap));
    S.shots = shots; S.words = (std::max(F.nclbits, 1) + 31) / 32; S.impacts = 0;
    S.flips.assign(std::size_t(shots) * std::size_t(S.words), 0u);
    S.leak_ev.assign(std::size_t(shots), 0); S.nrun.assign(std::size_t(shots), 0);
    S.runs.assign(std::size_t(shots) * std::size_t(S.run_cap), 0u);
    S.hflags.assign(S.herald ? std::size_t(shots) * std::size_t(S.words) : 0, 0u);
    S.htrue.assign(S.herald ? std::size_t(shots) : 0, 0);
    S.duration_ns.clear(); for (const auto& fm : F.moments) S.duration_ns.push_back(fm.duration_ns);
    char err[256] = {0};
    const std::uint64_t key = splitmix64_mix(seed ^ 0x6A09E667F3BCC909ULL);   // frame_shot_seed(seed, 0)
    auto out_at = [&](long s0) {
        qf_gpu_output out{};
        out.flips = S.flips.data() + std::size_t(s0) * std::size_t(S.words); out.words = S.words;
        out.leak_ev = S.leak_ev.data() + s0; out.nrun = S.nrun.data() + s0;
        out.runs = S.runs.data() + std::size_t(s0) * std::size_t(S.run_cap); out.run_cap = S.run_cap;
        out.heralded = S.herald ? S.hflags.data() + std::size_t(s0) * std::size_t(S.words) : nullptr;
        out.herald_true = S.herald ? S.htrue.data() + s0 : nullptr;
        return out;
    };
    if (!hk.impact || !(hk.impact->p_shot > 0)) {
        const qf_gpu_output out = out_at(0);
        if (qf_gpu_sample(&f.prog, key, 0, shots, &out, nullptr, err, int32_t(sizeof err)) != 0) { why = err; return false; }
    } else {
        std::vector<double> t_start(F.moments.size(), 0.0);   // as run_memory_frame computes it
        for (std::size_t m = 1; m < F.moments.size(); ++m) t_start[m] = t_start[m - 1] + F.moments[m - 1].duration_ns;
        ImpactTables T;
        const std::size_t max_entries = std::size_t(1) << 23;   // ~140 MB of tables per group
        for (long s0 = 0; s0 < shots;) {
            const long s1 = build_impact_tables(F, *hk.impact, *hk.sim_xy, t_start, seed, s0, shots, max_entries, T);
            S.impacts += T.view.nimpacts;
            const qf_gpu_output out = out_at(s0);
            if (qf_gpu_sample(&f.prog, key, s0, s1 - s0, &out, &T.view, err, int32_t(sizeof err)) != 0) { why = err; return false; }
            s0 = s1;
        }
    }
    static std::once_flag said;
    std::call_once(said, [&] { std::fprintf(stderr, "frame sampler: GPU (%s)\n", dev.c_str()); });
    return true;
}
} // namespace frame_gpu
#endif

inline constexpr long kFrameBlock = 1024;
inline MemoryResult run_memory_frame(const MemorySetup& M, long shots, std::uint64_t seed, const FrameRunOptions& opt = {}) {
    const auto& F = M.frame;
    if (!opt.decoder && !M.decoder) throw std::runtime_error("run_memory_frame: the setup has no decoder and none was given");
    const MatchingDecoder& decoder = opt.decoder ? *opt.decoder : *M.decoder;
    const DecodeMethod method = opt.method;
    int n_data = 0; for (char c : M.is_data) n_data += c;
    const int n_meas = F.n - n_data;
    const std::size_t n_layers = std::size_t(M.exp.rounds) + 1;
    std::vector<double> per_layer(n_layers, 0.0);
    for (int r : M.exp.detector_round) per_layer[std::size_t(r)] += 1;
    struct Tally {
        long errors{0}, fired{0}, leak_ev{0}, over22{0}, heralds{0}, heralds_true{0};
        long impacts{0}, impacts_vetoed{0}, errors_impacted{0}, errors_impacted_kept{0}, discarded{0}, errors_kept{0};
        int max_def{0}; double leak_d{0}, leak_m{0}, decode_s{0}, win_max{0}, win_sum{0}; long windows{0};
        std::vector<long> hist;
    };
    // impact injection: start time of each slice
    const ImpactSpec& IS = opt.impact;
    const bool inject = IS.p_shot > 0;
    std::vector<double> t_start(F.moments.size(), 0.0);
    for (std::size_t m = 1; m < F.moments.size(); ++m) t_start[m] = t_start[m - 1] + F.moments[m - 1].duration_ns;
    if (inject && M.sim_xy.size() != std::size_t(F.n)) throw std::runtime_error("run_memory_frame: impact injection needs qubit positions");
    // veto: the stabilisers within the window radius of each stabiliser of the memory basis
    const VetoSpec& VS = opt.veto;
    const int Rp1 = M.exp.rounds + 1;
    const std::size_t n_bs = M.exp.detectors.size() / std::size_t(Rp1);
    std::vector<std::vector<int>> vnbr(VS.on ? n_bs : 0);
    if (VS.on) {
        if (M.det_xy.size() != M.exp.detectors.size()) throw std::runtime_error("run_memory_frame: the veto needs detector positions");
        for (std::size_t c = 0; c < n_bs; ++c)
            for (std::size_t o = 0; o < n_bs; ++o) {
                const auto& a = M.det_xy[c * std::size_t(Rp1)]; const auto& b = M.det_xy[o * std::size_t(Rp1)];
                if (std::max(std::abs(a.first - b.first), std::abs(a.second - b.second)) <= VS.radius + 1e-9) vnbr[c].push_back(int(o));
            }
    }
    const HeraldSpec& HS = opt.herald;
    if (HS.on && HS.use_in_decoder && HS.footprint && (M.herald_edges.empty() || &decoder != M.decoder.get()))
        throw std::runtime_error("run_memory_frame: herald footprints need the setup's own decoder");
    if (HS.on && HS.use_in_decoder && HS.derived && (M.herald_model.empty() || &decoder != M.decoder.get()))
        throw std::runtime_error("run_memory_frame: derived herald weights need prepare_herald_model(M) and the setup's own decoder");
    if (HS.on && HS.use_in_decoder && opt.stream) {
        // the factors of a herald are relative to the setup's weights: a stream built from another model, or before
        // apply_leakage_prior changed this one, would mix the two
        const auto& a = opt.stream->global().edge; const auto& b = decoder.union_find().edge;
        bool same = a.size() == b.size();
        for (std::size_t k = 0; same && k < a.size(); ++k) same = a[k].u == b[k].u && a[k].v == b[k].v && a[k].w == b[k].w && a[k].obs == b[k].obs;
        if (!same) throw std::runtime_error("run_memory_frame: heralds with a streaming decoder need one built from the setup's detector error model");
    }
    const LeakagePrior& LP = M.leak_prior;
    if (&decoder == M.decoder.get()) require_prior_use(M, HS.on && HS.use_in_decoder ? &HS : nullptr, "run_memory_frame");
    // derived weights: the probability that a heralded bit's qubit was leaked, from the model's prior and the herald's
    // fidelity and false rate
    std::vector<double> h_post;
    if (HS.on && HS.use_in_decoder && HS.derived) {
        h_post.assign(M.herald_model.prior.size(), 0.0);
        for (std::size_t c = 0; c < h_post.size(); ++c) {
            const double zl = M.herald_model.prior[c], num = zl * HS.fidelity, den = num + (1 - zl) * HS.false_rate;
            h_post[c] = den > 0 ? num / den : 0.0;
        }
    }
    std::vector<std::vector<int>> dets_of;                       // classical bit -> detectors (heralds)
    if (HS.on) {
        dets_of.assign(std::size_t(std::max(F.nclbits, 1)), {});
        for (std::size_t d = 0; d < M.exp.detectors.size(); ++d) for (int c : M.exp.detectors[d]) dets_of[std::size_t(c)].push_back(int(d));
    }
    const long nblocks = shots > 0 ? (shots + kFrameBlock - 1) / kFrameBlock : 0;
    if (opt.record) opt.record->resize(shots);
    std::vector<Tally> part(static_cast<std::size_t>(nblocks));
    std::vector<long> by_round(n_layers, 0);
#ifdef QPUFORGE_GPU
    // opt-in: every shot's frame sampled on the device up front, folded in below where sample_shot would run
    frame_gpu::Samples gpu_samples;
    bool use_gpu = false;
    if (shots > 0 && frame_gpu::requested(opt.gpu)) {
        std::string why;
        frame_gpu::Hooks hk;
        if (HS.on) hk.herald = &HS;
        if (inject) { hk.impact = &IS; hk.sim_xy = &M.sim_xy; }
        use_gpu = frame_gpu::sample(F, M.is_data, seed, shots, gpu_samples, why, hk);
        if (!use_gpu) std::fprintf(stderr, "frame sampler: CPU for this run (%s)\n", why.c_str());
    }
#endif
#pragma omp parallel
    {
        Xoshiro256 rng(0);
        std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n));
        std::vector<int> fired, heralded; std::vector<std::pair<int, int>> heralded_dets; std::vector<std::pair<int, double>> scaled; DecodeScratch ws;
        std::vector<int> fired_h; std::vector<std::pair<int, double>> hacc;
        std::vector<long> my_round(n_layers, 0);
        Xoshiro256 irng(0);
        std::vector<double> g(inject ? std::size_t(F.n) : 0);
        std::vector<int> vcount(VS.on ? n_bs * std::size_t(Rp1) : 0, 0), vtouched;
#pragma omp for schedule(dynamic, 1)
        for (long b = 0; b < nblocks; ++b) {
            Tally& T_ = part[std::size_t(b)];
            const long s_end = std::min(shots, (b + 1) * kFrameBlock);
            for (long s = b * kFrameBlock; s < s_end; ++s) {
                rng = Xoshiro256(frame_shot_seed(seed, std::uint64_t(s)));
                std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0);
                std::fill(L.begin(), L.end(), 0);
                heralded.clear();
                bool hit = false; double t_hit = 0;
                if (inject) {
                    hit = frame_detail::impact_onset(IS, F, M.sim_xy, seed, s, irng, t_hit, g);
                    if (hit) T_.impacts += 1;
                }
                frame_detail::ShotHooks hooks;
                if (HS.on) { hooks.herald = &HS; hooks.heralded = &heralded; hooks.heralds = &T_.heralds; hooks.heralds_true = &T_.heralds_true; }
                if (hit) { hooks.hit = true; hooks.t_hit = t_hit; hooks.t_start = t_start.data(); hooks.impact = &IS; hooks.g = &g; hooks.irng = &irng; }
                const long leak_ev0 = T_.leak_ev;
#ifdef QPUFORGE_GPU
                if (!(use_gpu && gpu_samples.replay(s, flips, T_.leak_ev, T_.leak_d, T_.leak_m, &heralded, &T_.heralds, &T_.heralds_true)))
#endif
                frame_detail::sample_shot(F, M.is_data, rng, x, z, flips, L, T_.leak_ev, T_.leak_d, T_.leak_m, hooks);
                fired.clear();
                for (std::size_t d = 0; d < M.exp.detectors.size(); ++d) {
                    std::uint8_t v = 0; for (int c : M.exp.detectors[d]) v ^= flips[std::size_t(c)];
                    if (v) { fired.push_back(int(d)); my_round[std::size_t(M.exp.detector_round[d])] += 1; }
                }
                std::uint8_t obs = 0; for (int c : M.exp.observable) obs ^= flips[std::size_t(c)];
                T_.fired += long(fired.size());
                T_.max_def = std::max(T_.max_def, int(fired.size()));
                if (fired.size() > 22) ++T_.over22;
                const auto t0 = std::chrono::steady_clock::now();
                int predicted;
                const bool use_h = HS.on && HS.use_in_decoder && !heralded.empty();
                const std::vector<int>* def = &fired;
                int applied = 0;                                 // logical parity of the edges applied by derived weights
                if (use_h) {
                    scaled.clear();
                    if (HS.derived) {
                        // every edge a heralded bit points at: base probability combined with the posterior fault
                        // probabilities; an edge that is now more likely than not is applied (its ends toggle, its
                        // logical bit enters the prediction) and keeps the complement as its probability
                        const auto& uf = decoder.union_find();
                        hacc.clear();
                        // with a leakage prior the weights already hold leakage there with probability rho (the prior
                        // Z_c, or what silent readouts leave of it): the herald replaces it, (1 - 2 pi q) / (1 - 2 rho q).
                        // The prior has every consequence on the edge that cond has it on, also where the readout's
                        // assignment moved it (frame_detail::LeakedReadout). A herald without information (pi = rho)
                        // changes nothing. Where several consequences share an edge the prior holds the sum of their
                        // probabilities and q is their combination as independent faults: rho times the difference
                        // stays on the edge, small against pi q.
                        for (int c : heralded) {
                            const double pi = h_post[std::size_t(c)];
                            if (pi <= 0) continue;
                            const double rho = LP.empty() ? 0.0 : LP.herald_aware ? LP.rho[std::size_t(c)] : M.herald_model.prior[std::size_t(c)];
                            if (rho <= 0) { for (const auto& [e, q] : M.herald_model.cond[std::size_t(c)]) hacc.push_back({e, pi * q}); continue; }
                            if (pi <= rho) continue;
                            for (const auto& [e, q] : M.herald_model.cond[std::size_t(c)]) {
                                const double left = 1 - 2 * rho * q;     // 0: the prior alone makes the edge a coin flip, which it stays
                                if (std::abs(left) > 1e-9) hacc.push_back({e, (pi - rho) * q / left});
                            }
                        }
                        std::sort(hacc.begin(), hacc.end());
                        bool copied = false;
                        for (std::size_t i = 0; i < hacc.size();) {
                            const int e = hacc[i].first;
                            const auto& ed = uf.edge[std::size_t(e)];
                            const double p0 = 1.0 / (1.0 + std::exp(ed.w));
                            double p = p0;
                            for (; i < hacc.size() && hacc[i].first == e; ++i) p = p * (1 - hacc[i].second) + hacc[i].second * (1 - p);
                            if (p > 0.5) {
                                if (!copied) { fired_h = fired; copied = true; def = &fired_h; }
                                for (int v : {ed.u, ed.v}) {
                                    if (v >= decoder.n_detectors()) continue;
                                    auto it = std::find(fired_h.begin(), fired_h.end(), v);
                                    if (it == fired_h.end()) fired_h.push_back(v); else fired_h.erase(it);
                                }
                                applied ^= ed.obs;
                                p = 1 - p;
                            }
                            // Weights are only ever lowered (decode_scaled needs that). With a leakage prior the
                            // complement of a nearly certain herald can be below p0, which holds the prior's part of
                            // the edge; it then keeps p0. That takes q (pi + rho) > 1: with the blind prior a leak
                            // probability above about sqrt(r / f) at the readout, 3 % at a false-herald rate of 1e-3.
                            p = std::max(p, p0);
                            const double f = std::log((1 - p) / p) / ed.w;
                            if (f < 1.0) scaled.push_back({e, std::max(0.0, f)});
                        }
                    } else if (HS.footprint) {
                        for (int c : heralded)
                            for (const auto& [e, ro] : M.herald_edges[std::size_t(c)]) scaled.push_back({e, ro ? HS.erase_factor : HS.footprint_factor});
                    } else {
                        heralded_dets.clear();
                        for (int c : heralded) {
                            const auto& dd = dets_of[std::size_t(c)];
                            if (!dd.empty()) heralded_dets.push_back({dd[0], dd.size() > 1 ? dd[1] : -1});
                        }
                        decoder.herald_touch_edges(heralded_dets, HS.erase_factor, HS.touch_factor, scaled);
                    }
                }
                if (opt.stream) {
                    StreamOptions so;
                    if (use_h) {
                        // each edge once, with its smallest factor (as decode_scaled does)
                        std::sort(scaled.begin(), scaled.end());
                        std::size_t w = 0;
                        for (std::size_t i = 0; i < scaled.size(); ++i) {
                            if (scaled[i].second >= 1.0) continue;
                            if (w > 0 && scaled[w - 1].first == scaled[i].first) continue;   // sorted: the first is the smallest
                            scaled[w++] = scaled[i];
                        }
                        scaled.resize(w);
                        so.scaled = &scaled;
                    }
                    predicted = opt.stream->decode(*def, ws.stream, so);
                    T_.win_max = std::max(T_.win_max, ws.stream.window_s_max);
                    T_.win_sum += ws.stream.window_s_sum; T_.windows += ws.stream.windows;
                } else if (use_h) predicted = decoder.decode_scaled(*def, scaled, ws, method);
                else predicted = decoder.decode(fired, ws, method);
                predicted ^= applied;
                T_.decode_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                bool vetoed = false;
                if (VS.on) {
                    // the burst statistic: the most detection events in one space-time window
                    int stat = 0;
                    for (int f : fired) {
                        const int sf = f / Rp1, rf = f % Rp1;
                        for (int c : vnbr[std::size_t(sf)])
                            for (int r = std::max(0, rf - VS.window_rounds + 1); r <= rf; ++r) {
                                int& v = vcount[std::size_t(c) * std::size_t(Rp1) + std::size_t(r)];
                                if (v == 0) vtouched.push_back(c * Rp1 + r);
                                stat = std::max(stat, ++v);
                            }
                    }
                    for (int k : vtouched) vcount[std::size_t(k)] = 0;
                    vtouched.clear();
                    if (T_.hist.size() <= std::size_t(stat)) T_.hist.resize(std::size_t(stat) + 1, 0);
                    T_.hist[std::size_t(stat)] += 1;
                    vetoed = stat >= VS.threshold;
                    if (vetoed) { T_.discarded += 1; if (hit) T_.impacts_vetoed += 1; }
                }
                if (predicted != obs) {
                    ++T_.errors;
                    if (!vetoed) ++T_.errors_kept;
                    if (hit) { ++T_.errors_impacted; if (!vetoed) ++T_.errors_impacted_kept; }
                }
                if (opt.record) {                                // one element per shot: no two threads write the same one
                    opt.record->failed[std::size_t(s)] = predicted != obs ? 1 : 0;
                    opt.record->syndrome[std::size_t(s)] = syndrome_hash(fired, obs);
                    opt.record->leaked[std::size_t(s)] = std::uint8_t(std::min(255L, T_.leak_ev - leak_ev0));
                }
            }
        }
#pragma omp critical(qpuforge_frame_rounds)
        for (std::size_t r = 0; r < n_layers; ++r) by_round[r] += my_round[r];   // integer counts: exact in any order
    }
    long errors = 0, fired_tot = 0, leak_ev = 0, over22 = 0, heralds = 0, heralds_true = 0; int max_def = 0; double leak_d = 0, leak_m = 0, decode_s = 0;
    for (const Tally& t : part) {
        errors += t.errors; fired_tot += t.fired; leak_ev += t.leak_ev; over22 += t.over22; max_def = std::max(max_def, t.max_def);
        heralds += t.heralds; heralds_true += t.heralds_true;
        leak_d += t.leak_d; leak_m += t.leak_m; decode_s += t.decode_s;
    }
    double win_max = 0, win_sum = 0; long windows = 0;
    for (const Tally& t : part) { win_max = std::max(win_max, t.win_max); win_sum += t.win_sum; windows += t.windows; }
    long impacts = 0, impacts_vetoed = 0, errors_impacted = 0, errors_impacted_kept = 0, discarded = 0, errors_kept = 0;
    std::vector<long> hist;
    for (const Tally& t : part) {
        impacts += t.impacts; impacts_vetoed += t.impacts_vetoed; errors_impacted += t.errors_impacted; errors_impacted_kept += t.errors_impacted_kept;
        discarded += t.discarded; errors_kept += t.errors_kept;
        if (hist.size() < t.hist.size()) hist.resize(t.hist.size(), 0);
        for (std::size_t k = 0; k < t.hist.size(); ++k) hist[k] += t.hist[k];
    }
    auto r = summarize(M, shots, errors, double(fired_tot));
    r.detection_by_round.resize(n_layers);
    for (std::size_t k = 0; k < n_layers; ++k)
        r.detection_by_round[k] = per_layer[k] > 0 ? double(by_round[k]) / (per_layer[k] * double(shots)) : 0.0;
    r.mean_defects = double(fired_tot) / double(shots);
    r.max_defects = max_def;
    r.frac_over_22 = double(over22) / double(shots);
    r.decode_us_per_shot = 1e6 * decode_s / double(shots);
    const double T = std::max(M.frame.duration_ns, 1e-12) * double(shots);
    r.leak_frac_data = n_data ? leak_d / T / n_data : 0.0;
    r.leak_frac_meas = n_meas ? leak_m / T / n_meas : 0.0;
    r.leak_events_per_shot = double(leak_ev) / double(shots);
    r.heralds_per_shot = double(heralds) / double(shots);
    r.herald_true_frac = heralds ? double(heralds_true) / double(heralds) : 0.0;
    r.impacts = impacts; r.impacts_vetoed = impacts_vetoed; r.errors_impacted = errors_impacted; r.errors_impacted_kept = errors_impacted_kept;
    if (!VS.on) errors_kept = errors;
    r.discarded = discarded; r.errors_kept = errors_kept;
    r.p_logical_kept = shots > discarded ? double(errors_kept) / double(shots - discarded) : 0.0;
    r.eps_kept = eps_from_PL(r.p_logical_kept, r.rounds);
    r.veto_hist = std::move(hist);
    r.stream_window_us_max = 1e6 * win_max;
    r.stream_window_us_mean = windows ? 1e6 * win_sum / double(windows) : 0.0;
    return r;
}

// Operation profile of the streaming union-find decoder on the syndromes of run_memory_frame(M, shots, seed) (no
// heralds, no impacts: the same shots, the same draws). Every window of every shot is decoded with the operation
// counters on. The result holds, per counter, the histogram of its value per window, and per cost model the histograms
// of the cycles per window and of the cycles per committed round (in thousandths).
// Time. Window i arrives with its last round, S.window_end(i) rounds after the start of the shot (round r is complete at
// the end of round r; the final data readout counts as one round). The windows are decoded on K identical decoder
// units (ListSchedule): a window is released when it has arrived and the windows it depends on (S.depends_on) have
// finished, and released windows start in order of release on the unit that is free first. With K = 1 in the
// sequential layout this is the single queue of the operation-count note: each window starts when its syndrome is
// complete and the previous decode has finished. Every K in `units` gives its own histograms, at index at(model, k),
// where k is the position of K in `units` (not K itself):
//   latency    per window, cycles from its arrival to the end of its decode;
//   decision   per round r, cycles from the arrival of round r to the time when every window that commits a round up to
//              r has finished: the corrections, and the logical frame, of rounds 0..r are then final;
//   reaction   per shot, the decision time of its final round: the wait for the logical outcome.
// The decision times include the shot's two ends, where windows are cut short; on short shots that lowers the mean by
// an amount that depends on the layout (docs/design/parallel-window-union-find.md gives the long-memory values).
// Each shot is first timed alone, with idle units at its start (latency_hist, decision_hist, reaction_hist). Backlog
// over a long run: the shots of one block (kFrameBlock = 1024) are also laid end to end as one continuous stream of
// rounds, with the units' queue carried from shot to shot (stream_latency_hist, stream_decision_hist). The _late
// histograms hold the windows (rounds) in the last quarter of each full block: if they differ from the whole block's,
// the queue is still growing after three quarters of the block. A block is a load model, not one long memory: each shot
// still ends with its data readout and windows that commit everything. In the sequential layout the stream is one chain,
// as the windows of a long memory would be: the first window of a shot also waits for the last window of the shot
// before, so that extra units cannot decode two shots at once. In the parallel layout the shots of a stream are
// independent. The chain models the queue; the decision times still see each shot's two ends. A
// decision in the stream waits for every window of the shots before it in the block. Everything stored is an integer
// count (latencies are rounded to the cycle), so the result does not depend on the thread count. See
// docs/design/streaming-union-find-fpga.md and docs/design/parallel-window-union-find.md. If `record` is given, it is
// filled with every shot's outcome and syndrome hash (ShotRecord), so that runs with and without the pre-decoder can be
// compared shot by shot.
struct StreamProfile {
    using Hist = std::map<long, long>;                         // value -> number of windows (rounds, shots)
    int window{0}, commit{0}, n_windows{0};
    long shots{0}, logical_errors{0};
    long windows{0}, windows_empty{0}, windows_cleared{0}, windows_uf{0};   // all; no defects; pre-decoder alone; union-find ran
    std::vector<int> units;                                    // decoder units of each schedule
    std::vector<Hist> count_hist;                              // per UFOpCounts field
    std::vector<Hist> cycles_hist, round_hist;                 // per cost model
    // per cost model and number of units, at(model, k)
    std::vector<Hist> latency_hist, decision_hist, reaction_hist;                         // one shot, idle units at its start
    std::vector<Hist> stream_latency_hist, stream_late_hist;                              // continuous stream, per window
    std::vector<Hist> stream_decision_hist, stream_decision_late_hist;                    // continuous stream, per round
    // index of the histograms of cost model `model` on units[k]; k is a position in `units`, from 0 to units.size() - 1
    std::size_t at(std::size_t model, std::size_t k) const { return model * units.size() + k; }
    static double mean(const Hist& h) {
        double s = 0; long n = 0;
        for (const auto& [v, k] : h) { s += double(v) * double(k); n += k; }
        return n ? s / double(n) : 0.0;
    }
    static long max(const Hist& h) { return h.empty() ? 0 : h.rbegin()->first; }
    // smallest value v with at least a fraction q of the windows at or below it
    static long quantile(const Hist& h, double q) {
        long n = 0; for (const auto& kv : h) n += kv.second;
        const double need = q * double(n);
        long acc = 0;
        for (const auto& [v, k] : h) { acc += k; if (double(acc) >= need) return v; }
        return max(h);
    }
    // fraction of the windows above v
    static double above(const Hist& h, long v) {
        long n = 0, over = 0;
        for (const auto& [x, k] : h) { n += k; if (x > v) over += k; }
        return n ? double(over) / double(n) : 0.0;
    }
};
inline StreamProfile run_stream_profile(const MemorySetup& M, const StreamingUnionFind& S, long shots, std::uint64_t seed, bool predecode,
                                        const std::vector<UFCostModel>& models, ShotRecord* record = nullptr,
                                        const std::vector<int>& units = {1}) {
    const auto& F = M.frame;
    require_prior_use(M, nullptr, "run_stream_profile");         // it draws no heralds
    if (units.empty()) throw std::runtime_error("run_stream_profile: needs at least one number of units");
    for (int k : units) if (k < 1) throw std::runtime_error("run_stream_profile: a schedule needs at least one unit");
    const int n = S.n_windows(), R1 = M.exp.rounds + 1;
    int last_round = 0; for (int i = 0; i < n; ++i) last_round = std::max(last_round, S.window_end(i));
    if (last_round != R1) throw std::runtime_error("run_stream_profile: the decoder's rounds do not match the experiment");
    StreamProfile P;
    if (record) record->resize(shots);
    P.window = S.window(); P.commit = S.commit(); P.n_windows = n; P.shots = shots;
    const std::size_t NM = models.size(), NU = units.size();
    auto alloc = [&](StreamProfile& T) {
        T.units = units;
        T.count_hist.assign(UFOpCounts::kFields, {});
        T.cycles_hist.assign(NM, {}); T.round_hist.assign(NM, {});
        for (auto* h : {&T.latency_hist, &T.decision_hist, &T.reaction_hist, &T.stream_latency_hist, &T.stream_late_hist,
                        &T.stream_decision_hist, &T.stream_decision_late_hist}) h->assign(NM * NU, {});
    };
    alloc(P);
    const double round_ns = M.prog.duration_ns / double(M.exp.rounds);
    // arrival of each window's last round, in rounds from the start of the shot (the final data readout counts as one);
    // the windows in the order of their commit regions, which partition the rounds
    std::vector<int> arrive(static_cast<std::size_t>(n)), by_commit(static_cast<std::size_t>(n));
    std::vector<std::pair<int, int>> dep(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) { arrive[std::size_t(i)] = S.window_end(i); dep[std::size_t(i)] = S.depends_on(i); by_commit[std::size_t(i)] = i; }
    std::sort(by_commit.begin(), by_commit.end(), [&](int a, int b) { return S.commit_first(a) < S.commit_first(b); });
    const bool chain = !S.parallel();
    const long nblocks = shots > 0 ? (shots + kFrameBlock - 1) / kFrameBlock : 0;
#pragma omp parallel
    {
        Xoshiro256 rng(0);
        std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n));
        std::vector<int> fired; StreamScratch ws;
        StreamProfile T;
        alloc(T);
        StreamOptions so; so.predecode = predecode; so.count = true;
        long leak_ev = 0; double leak_d = 0, leak_m = 0;
        std::vector<long> cyc;                                   // [model][shot in block][window]
        std::vector<double> s_arrive; std::vector<long> s_cost; std::vector<std::pair<int, int>> s_dep;
        std::vector<double> b_arrive; std::vector<long> b_cost; std::vector<std::pair<int, int>> b_dep;
        ListSchedule LS;
        // decision times: the rounds of window w are final when it and every window committing earlier rounds are done
        auto decisions = [&](const std::vector<double>& fin, std::size_t off, double carry, double t0, double per_round,
                             StreamProfile::Hist& hist, StreamProfile::Hist* late_hist, double& last) {
            double done = carry;
            for (int w : by_commit) {
                done = std::max(done, fin[off + std::size_t(w)]);
                for (int r = S.commit_first(w); r < S.commit_end(w); ++r) {
                    const long lat = std::lround(done - (t0 + double(r + 1)) * per_round);
                    hist[lat] += 1;
                    if (late_hist) (*late_hist)[lat] += 1;
                }
            }
            last = done;
        };
#pragma omp for schedule(dynamic, 1)
        for (long b = 0; b < nblocks; ++b) {
            const long s_begin = b * kFrameBlock, s_end = std::min(shots, (b + 1) * kFrameBlock), ns = s_end - s_begin;
            const bool full_block = ns == kFrameBlock;
            cyc.assign(NM * std::size_t(ns) * std::size_t(n), 0);
            for (long s = s_begin; s < s_end; ++s) {
                rng = Xoshiro256(frame_shot_seed(seed, std::uint64_t(s)));
                std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0);
                std::fill(L.begin(), L.end(), 0);
                const long leak_ev0 = leak_ev;
                frame_detail::sample_shot(F, M.is_data, rng, x, z, flips, L, leak_ev, leak_d, leak_m);
                const long in_block = s - s_begin;
                fired.clear();
                for (std::size_t d = 0; d < M.exp.detectors.size(); ++d) {
                    std::uint8_t v = 0; for (int c : M.exp.detectors[d]) v ^= flips[std::size_t(c)];
                    if (v) fired.push_back(int(d));
                }
                std::uint8_t obs = 0; for (int c : M.exp.observable) obs ^= flips[std::size_t(c)];
                const bool failed = S.decode(fired, ws, so) != obs;
                if (failed) ++T.logical_errors;
                if (record) {
                    record->failed[std::size_t(s)] = failed ? 1 : 0; record->syndrome[std::size_t(s)] = syndrome_hash(fired, obs);
                    record->leaked[std::size_t(s)] = std::uint8_t(std::min(255L, leak_ev - leak_ev0));
                }
                for (int i = 0; i < n; ++i) {
                    const UFOpCounts& c = ws.counts[std::size_t(i)];
                    const int st = ws.cleared[std::size_t(i)];
                    ++T.windows; if (st == 0) ++T.windows_empty; else if (st == 1) ++T.windows_cleared; else ++T.windows_uf;
                    for (int k = 0; k < UFOpCounts::kFields; ++k) T.count_hist[std::size_t(k)][c.get(k)] += 1;
                    for (std::size_t mi = 0; mi < NM; ++mi) {
                        const long cy = models[mi].cycles(c, st);
                        T.cycles_hist[mi][cy] += 1;
                        T.round_hist[mi][(1000 * cy) / S.committed_rounds(i)] += 1;
                        cyc[(mi * std::size_t(ns) + std::size_t(in_block)) * std::size_t(n) + std::size_t(i)] = cy;
                    }
                }
                // the shot alone, idle units at its start
                for (std::size_t mi = 0; mi < NM; ++mi) {
                    const double per_round = round_ns * models[mi].clock_mhz * 1e-3;   // cycles in one QEC round
                    s_arrive.resize(std::size_t(n)); s_cost.resize(std::size_t(n));
                    for (int i = 0; i < n; ++i) {
                        s_arrive[std::size_t(i)] = arrive[std::size_t(i)] * per_round;
                        s_cost[std::size_t(i)] = cyc[(mi * std::size_t(ns) + std::size_t(in_block)) * std::size_t(n) + std::size_t(i)];
                    }
                    for (std::size_t ui = 0; ui < NU; ++ui) {
                        const std::size_t j = T.at(mi, ui);
                        LS.run(s_arrive, s_cost, dep, units[ui]);
                        for (int i = 0; i < n; ++i) T.latency_hist[j][std::lround(LS.finish[std::size_t(i)] - s_arrive[std::size_t(i)])] += 1;
                        double last = 0;
                        decisions(LS.finish, 0, 0.0, 0.0, per_round, T.decision_hist[j], nullptr, last);
                        T.reaction_hist[j][std::lround(last - double(R1) * per_round)] += 1;
                    }
                }
            }
            // the block as one continuous stream of rounds
            const std::size_t nj = std::size_t(ns) * std::size_t(n);
            b_dep.resize(nj);
            for (long s = 0; s < ns; ++s)
                for (int i = 0; i < n; ++i) {
                    const auto [d0, d1] = dep[std::size_t(i)];
                    const int off = int(s) * n;
                    auto& d = b_dep[std::size_t(off + i)];
                    d = {d0 >= 0 ? off + d0 : -1, d1 >= 0 ? off + d1 : -1};
                    if (chain && i == 0 && s > 0) d.first = off - 1;   // one long chain: wait for the shot before
                }
            for (std::size_t mi = 0; mi < NM; ++mi) {
                const double per_round = round_ns * models[mi].clock_mhz * 1e-3;
                b_arrive.resize(nj); b_cost.resize(nj);
                for (long s = 0; s < ns; ++s)
                    for (int i = 0; i < n; ++i) {
                        const std::size_t k = std::size_t(s) * std::size_t(n) + std::size_t(i);
                        b_arrive[k] = (double(s) * double(R1) + arrive[std::size_t(i)]) * per_round;
                        b_cost[k] = cyc[(mi * std::size_t(ns) + std::size_t(s)) * std::size_t(n) + std::size_t(i)];
                    }
                for (std::size_t ui = 0; ui < NU; ++ui) {
                    const std::size_t j = T.at(mi, ui);
                    LS.run(b_arrive, b_cost, b_dep, units[ui]);
                    double carry = 0;
                    for (long s = 0; s < ns; ++s) {
                        const bool late = full_block && 4 * s >= 3 * kFrameBlock;
                        for (int i = 0; i < n; ++i) {
                            const std::size_t k = std::size_t(s) * std::size_t(n) + std::size_t(i);
                            const long lat = std::lround(LS.finish[k] - b_arrive[k]);
                            T.stream_latency_hist[j][lat] += 1;
                            if (late) T.stream_late_hist[j][lat] += 1;
                        }
                        double last = 0;
                        decisions(LS.finish, std::size_t(s) * std::size_t(n), carry, double(s) * double(R1), per_round, T.stream_decision_hist[j],
                                  late ? &T.stream_decision_late_hist[j] : nullptr, last);
                        carry = last;
                    }
                }
            }
        }
#pragma omp critical(qpuforge_stream_profile)
        {
            P.logical_errors += T.logical_errors; P.windows += T.windows; P.windows_empty += T.windows_empty;
            P.windows_cleared += T.windows_cleared; P.windows_uf += T.windows_uf;
            auto merge = [](std::vector<StreamProfile::Hist>& into, const std::vector<StreamProfile::Hist>& from) {
                for (std::size_t i = 0; i < into.size(); ++i) for (const auto& [v, k] : from[i]) into[i][v] += k;
            };
            merge(P.count_hist, T.count_hist); merge(P.cycles_hist, T.cycles_hist); merge(P.round_hist, T.round_hist);
            merge(P.latency_hist, T.latency_hist); merge(P.decision_hist, T.decision_hist); merge(P.reaction_hist, T.reaction_hist);
            merge(P.stream_latency_hist, T.stream_latency_hist); merge(P.stream_late_hist, T.stream_late_hist);
            merge(P.stream_decision_hist, T.stream_decision_hist); merge(P.stream_decision_late_hist, T.stream_decision_late_hist);
        }
    }
    return P;
}

// Exact-noise cross-check: statevector trajectories with mid-circuit measurement (one per shot).
inline MemoryResult run_memory_statevector(const MemorySetup& M, const NoiseModel& nm, long shots, unsigned seed, bool noisy = true) {
    if (!M.leak_prior.empty()) throw std::runtime_error("run_memory_statevector: the state-vector emulator has no leakage: it needs a setup without a leakage prior");
    const auto recs = run_records(M.prog, nm, int(shots), seed, noisy);
    long errors = 0; double fired_sum = 0;
    std::vector<int> fired; DecodeScratch ws;
    for (const auto& rc : recs) {
        fired.clear();
        for (std::size_t d = 0; d < M.exp.detectors.size(); ++d) {
            std::uint8_t v = 0; for (int c : M.exp.detectors[d]) v ^= rc[std::size_t(c)];
            if (v) fired.push_back(int(d));
        }
        std::uint8_t obs = 0; for (int c : M.exp.observable) obs ^= rc[std::size_t(c)];
        fired_sum += double(fired.size());
        if (M.decoder->decode(fired, ws) != obs) ++errors;
    }
    return summarize(M, shots, errors, fired_sum);
}

// Logical error per round from several round counts: 1 - 2 P_L(R) = A (1 - 2 eps)^R  (least squares in log space)
inline double fit_eps_per_round(const std::vector<MemoryResult>& rs) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int n = 0;
    for (const auto& r : rs) {
        if (r.p_logical >= 0.5 || r.p_logical <= 0) continue;
        const double x = r.rounds, y = std::log(1 - 2 * r.p_logical);
        sx += x; sy += y; sxx += x * x; sxy += x * y; ++n;
    }
    if (n < 2) return rs.empty() ? 0.0 : rs.back().eps_per_round;
    const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    return 0.5 * (1 - std::exp(slope));
}

// One-sigma Monte Carlo error of fit_eps_per_round: the binomial errors of the points, propagated through the same
// least-squares fit. (The slope of a free-intercept fit is less certain than the last point alone would suggest: by
// about 20% for five round counts and by 40% for four.) With fewer than two usable points it is the error of the
// single-run estimate eps_from_PL.
inline double fit_eps_per_round_err(const std::vector<MemoryResult>& rs) {
    std::vector<double> x, y, var;
    for (const auto& r : rs) {
        if (r.p_logical >= 0.5 || r.p_logical <= 0) continue;
        const double sy = 2 * r.p_logical_sem / (1 - 2 * r.p_logical);
        x.push_back(r.rounds); y.push_back(std::log(1 - 2 * r.p_logical)); var.push_back(sy * sy);
    }
    if (x.size() < 2) {
        if (rs.empty()) return 0.0;
        const auto& r = rs.back();
        return r.p_logical_sem / r.rounds / std::max(1e-9, std::pow(std::max(1e-9, 1 - 2 * r.p_logical), double(r.rounds - 1) / r.rounds));
    }
    double xm = 0; for (double v : x) xm += v;
    xm /= double(x.size());
    double sxx = 0, sxy = 0, num = 0;
    for (std::size_t i = 0; i < x.size(); ++i) { const double d = x[i] - xm; sxx += d * d; sxy += d * y[i]; num += d * d * var[i]; }
    return 0.5 * std::exp(sxy / sxx) * std::sqrt(num) / sxx;
}

// ================================================================== correlated error bursts (high-energy impacts)
// (BurstSpec is defined above, with the frame-run options.)
inline NoiseModel burst_noise(const NoiseModel& nm, const BurstSpec& B, double s) {
    NoiseModel N = nm;
    if (B.t1_peak_us > 0)
        for (auto& t : N.T1_ns) { const double base = std::isfinite(t) ? 1.0 / t : 0.0; t = 1.0 / (base + s / (B.t1_peak_us * 1e3)); }
    if (B.tphi_peak_us > 0)
        for (auto& t : N.Tphi_ns) { const double base = std::isfinite(t) ? 1.0 / t : 0.0; t = 1.0 / (base + s / (B.tphi_peak_us * 1e3)); }
    return N;
}

struct BurstPoint { double s{0}, eps{0}, eps_sem{0}, mean_defects{0}; bool saturated{false}; };   // saturated: P_L near 1/2, eps set to 1/2
struct BurstResult {
    std::vector<BurstPoint> curve;     // logical error per round against severity
    double eps0{0}, eps0_sem{0}, round_ns{0}, mean_defects0{0};
    double rounds_lost{0};             // integral of the excess logical error over one burst (expected logical flips)
    double p_fail{0};                  // probability that one impact flips the logical qubit
    double floor_per_round{0};         // long-run logical error per round from impacts alone
    double dead_time_ms{0};            // time after an impact for which the excess logical error exceeds the quiet value
    double detectable_ms{0};           // time for which the detection-event count is more than 1.5x the quiet value
};

inline BurstResult burst_floor(const ChipDesign& D, const ChipReport& R, const NoiseModel& nm, const BurstSpec& B,
                               int rounds, long shots, std::uint64_t seed, char basis = 'Z') {
    BurstResult out;
    const MemorySetup M0 = prepare_memory(D, R, nm, rounds, basis);
    const MemoryResult r0 = run_memory_frame(M0, shots, seed);
    out.eps0 = r0.eps_per_round; out.round_ns = r0.round_ns; out.mean_defects0 = r0.mean_defects;
    // standard error of eps; a saturated run (P_L near 1/2) only says "eps is large", which is all the integral needs
    auto sem_of = [](const MemoryResult& r) {
        if (r.p_logical > 0.45) return 0.05;
        return r.p_logical_sem / r.rounds / std::pow(1 - 2 * r.p_logical, double(r.rounds - 1) / r.rounds);
    };
    out.eps0_sem = sem_of(r0);
    FrameRunOptions opt; opt.decoder = M0.decoder.get();
    double s = 1.0, last_eps = 0.5;
    for (int k = 0; k < 16; ++k, s /= std::sqrt(10.0)) {
        // near the peak nearly every detector fires: decoding is slow and the answer ("eps is large") needs few shots
        const long n = last_eps > 0.02 ? std::max<long>(1000, shots / 5) : shots;
        const MemorySetup Ms = prepare_memory(D, R, burst_noise(nm, B, s), rounds, basis, false);
        const MemoryResult rs = run_memory_frame(Ms, n, seed + 17 * std::uint64_t(k + 1), opt);
        // A run whose failure probability is close to 1/2 cannot resolve eps: it only says the logical qubit is
        // randomised within the run. Such a point is recorded as eps = 1/2 and never ends the ladder.
        const bool saturated = rs.p_logical > 0.45;
        const double eps = saturated ? 0.5 : rs.eps_per_round;
        out.curve.push_back({s, eps, sem_of(rs), rs.mean_defects, saturated});
        last_eps = eps;
        if (!saturated && eps - out.eps0 < 2 * std::hypot(sem_of(rs), out.eps0_sem)) break;   // lost in the noise from here on
    }
    // excess(s) = eps(s) - eps0 is integrated over the burst: dt = -tau ds / s
    auto excess = [&](std::size_t i) { return std::max(0.0, out.curve[i].eps - out.eps0); };
    double integral = excess(out.curve.size() - 1);          // tail below the last point: excess ~ linear in s
    for (std::size_t i = 0; i + 1 < out.curve.size(); ++i)
        integral += 0.5 * (excess(i) + excess(i + 1)) * std::log(out.curve[i].s / out.curve[i + 1].s);
    const double tau_ns = B.tau_ms * 1e6;
    out.rounds_lost = integral * tau_ns / out.round_ns;
    out.p_fail = 0.5 * (1 - std::exp(-2 * out.rounds_lost));
    out.floor_per_round = B.rate_hz * out.round_ns * 1e-9 * out.p_fail;
    // crossing times: log-log interpolation between ladder points (extrapolated linearly in s below the ladder)
    auto crossing = [&](const std::vector<double>& y, double level) {
        if (y.empty() || y[0] <= level) return 0.0;
        for (std::size_t i = 0; i + 1 < y.size(); ++i)
            if (y[i + 1] <= level) {
                const double a = std::log(std::max(y[i], 1e-300)), b = std::log(std::max(y[i + 1], 1e-300)), l = std::log(level);
                const double f = (a - l) / std::max(a - b, 1e-12);
                return std::log(1.0 / out.curve[i].s) + f * std::log(out.curve[i].s / out.curve[i + 1].s);
            }
        return std::log(1.0 / out.curve.back().s) + std::log(std::max(y.back(), 1e-300) / level);
    };
    std::vector<double> ex, dx;
    for (std::size_t i = 0; i < out.curve.size(); ++i) { ex.push_back(excess(i)); dx.push_back(std::max(0.0, out.curve[i].mean_defects - out.mean_defects0)); }
    out.dead_time_ms = B.tau_ms * crossing(ex, std::max(out.eps0, 1e-12));
    out.detectable_ms = B.tau_ms * crossing(dx, 0.5 * std::max(out.mean_defects0, 1e-9));
    return out;
}

// ================================================================== impact veto
// Threshold for a target false-veto rate: the burst statistic of `shots` burst-free shots (same options otherwise),
// and the smallest threshold whose tail fraction is at most `target`.
struct VetoCalibration { int threshold{0}; double false_rate{0}; long shots{0}; std::vector<long> hist; };
inline VetoCalibration calibrate_veto(const MemorySetup& M, long shots, std::uint64_t seed, double target, const VetoSpec& spec,
                                      const FrameRunOptions& base = {}) {
    FrameRunOptions o = base;
    o.impact.p_shot = 0;
    o.veto = spec; o.veto.on = true; o.veto.threshold = std::numeric_limits<int>::max();
    const auto r = run_memory_frame(M, shots, seed, o);
    VetoCalibration c; c.shots = shots; c.hist = r.veto_hist;
    long tail = 0;
    int T = int(c.hist.size());                                   // above the largest value seen: nothing is vetoed
    for (int k = int(c.hist.size()) - 1; k >= 0; --k) {
        if (double(tail + c.hist[std::size_t(k)]) > target * double(shots)) break;
        tail += c.hist[std::size_t(k)]; T = k;
    }
    c.threshold = std::max(T, 1);
    long t2 = 0; for (std::size_t k = std::size_t(c.threshold); k < c.hist.size(); ++k) t2 += c.hist[k];
    c.false_rate = double(t2) / double(std::max(shots, 1L));
    return c;
}

// The impact floor with a veto (docs/design/impact-veto.md): burst_floor's ladder of chip-wide severities, each run
// with the veto on. A vetoed shot is discarded, so a burst costs logical errors only through the shots the veto keeps:
//   rounds_lost_veto = integral over the burst of (1 - v(s)) * max(0, eps_kept(s) - eps_kept(0)) dt / t_round
// and the veto costs the time it discards, integral of (v(s) - v(0)) dt (v: discarded fraction). The ladder stops
// where neither the excess error nor the excess discard rate is resolved any more.
// A latched veto holds the discard for `hold` after it first fires at the onset; only the tail after the hold costs
// logical errors: rounds_lost(hold) = integral over t > hold of max(0, eps(s) - eps0) dt / t_round (no-veto curve,
// interpolated linearly in log s; below the ladder the excess is taken as linear in s, as in burst_floor), and the
// time lost is rate x hold. Failures before the veto first fires are measured separately with impact injection.
struct BurstVetoPoint { double s{0}, eps{0}, eps_kept{0}, veto_frac{0}, mean_defects{0}; long kept{0}; bool saturated{false}; };
struct BurstVetoResult {
    std::vector<BurstVetoPoint> curve;
    double eps0{0}, eps0_kept{0}, veto0{0}, round_ns{0};
    double rounds_lost{0}, p_fail{0}, floor_per_round{0};                // without the veto (as burst_floor)
    double rounds_lost_veto{0}, p_fail_veto{0}, floor_per_round_veto{0}; // with it
    double discarded_ms{0};            // burst time discarded per impact, beyond the quiet false-veto rate
    double discarded_time_frac{0};     // of the chip's time (rate x discarded_ms)
    struct Latched { double hold_tau{0}, rounds_lost{0}, p_fail{0}, floor_per_round{0}, dead_time_frac{0}; };
    std::vector<Latched> latched;      // by hold time (units of tau)
};
inline BurstVetoResult burst_floor_veto(const ChipDesign& D, const ChipReport& R, const NoiseModel& nm, const BurstSpec& B, int rounds,
                                        long shots, std::uint64_t seed, const VetoSpec& veto, char basis = 'Z', DecodeMethod method = DecodeMethod::Auto,
                                        const std::vector<double>& holds_tau = {1, 2, 3, 5, 7, 10, 15, 20}) {
    BurstVetoResult out;
    const MemorySetup M0 = prepare_memory(D, R, nm, rounds, basis);
    FrameRunOptions opt; opt.decoder = M0.decoder.get(); opt.veto = veto; opt.veto.on = true; opt.method = method;
    const MemoryResult r0 = run_memory_frame(M0, shots, seed, opt);
    out.eps0 = r0.eps_per_round; out.eps0_kept = r0.eps_kept; out.round_ns = r0.round_ns;
    out.veto0 = double(r0.discarded) / double(shots);
    auto sem_of = [](double p, long n, int rr) {
        if (p > 0.45) return 0.05;
        const double sem = std::sqrt(std::max(p * (1 - p), 1e-12) / double(std::max(n, 1L)));
        return sem / rr / std::pow(1 - 2 * p, double(rr - 1) / rr);
    };
    const double sem0 = sem_of(r0.p_logical, shots, rounds), sem0k = sem_of(r0.p_logical_kept, shots - r0.discarded, rounds);
    double s = 1.0, last_eps = 0.5;
    for (int k = 0; k < 16; ++k, s /= std::sqrt(10.0)) {
        // as in burst_floor: near the peak decoding is slow and a few shots resolve "eps is large"
        const long n = last_eps > 0.02 ? std::max<long>(1000, shots / 5) : shots;
        const MemorySetup Ms = prepare_memory(D, R, burst_noise(nm, B, s), rounds, basis, false);
        const MemoryResult rs = run_memory_frame(Ms, n, seed + 17 * std::uint64_t(k + 1), opt);
        BurstVetoPoint pt;
        pt.s = s; pt.saturated = rs.p_logical > 0.45; pt.eps = pt.saturated ? 0.5 : rs.eps_per_round;
        pt.kept = rs.shots - rs.discarded; pt.veto_frac = double(rs.discarded) / double(rs.shots);
        pt.eps_kept = pt.kept > 0 ? (rs.p_logical_kept > 0.45 ? 0.5 : rs.eps_kept) : 0.0;
        pt.mean_defects = rs.mean_defects;
        out.curve.push_back(pt);
        last_eps = pt.eps;
        const double sv = std::sqrt(std::max(pt.veto_frac * (1 - pt.veto_frac), 1e-12) / double(n));
        const bool err_lost = !pt.saturated && pt.eps - out.eps0 < 2 * std::hypot(sem_of(rs.p_logical, n, rounds), sem0);
        const bool kept_lost = pt.kept == 0 || (1 - pt.veto_frac) * (pt.eps_kept - out.eps0_kept) < 2 * std::hypot(sem_of(rs.p_logical_kept, pt.kept, rounds), sem0k);
        const bool veto_lost = pt.veto_frac - out.veto0 < 2 * sv;
        if (err_lost && kept_lost && veto_lost) break;
    }
    auto integrate = [&](auto f) {
        double I = f(out.curve.size() - 1);                       // tail below the last point: linear in s
        for (std::size_t i = 0; i + 1 < out.curve.size(); ++i) I += 0.5 * (f(i) + f(i + 1)) * std::log(out.curve[i].s / out.curve[i + 1].s);
        return I;
    };
    const double tau_ns = B.tau_ms * 1e6;
    out.rounds_lost = integrate([&](std::size_t i) { return std::max(0.0, out.curve[i].eps - out.eps0); }) * tau_ns / out.round_ns;
    out.rounds_lost_veto = integrate([&](std::size_t i) {
        const auto& c = out.curve[i];
        return c.kept > 0 ? (1 - c.veto_frac) * std::max(0.0, c.eps_kept - out.eps0_kept) : 0.0;
    }) * tau_ns / out.round_ns;
    out.p_fail = 0.5 * (1 - std::exp(-2 * out.rounds_lost));
    out.p_fail_veto = 0.5 * (1 - std::exp(-2 * out.rounds_lost_veto));
    out.floor_per_round = B.rate_hz * out.round_ns * 1e-9 * out.p_fail;
    out.floor_per_round_veto = B.rate_hz * out.round_ns * 1e-9 * out.p_fail_veto;
    out.discarded_ms = integrate([&](std::size_t i) { return std::max(0.0, out.curve[i].veto_frac - out.veto0); }) * B.tau_ms;
    out.discarded_time_frac = B.rate_hz * out.discarded_ms * 1e-3;
    // latched hold: integral of the excess below s_h = exp(-hold / tau)
    auto ex = [&](std::size_t i) { return std::max(0.0, out.curve[i].eps - out.eps0); };
    auto below = [&](double sh) {
        const auto& c = out.curve;
        const std::size_t n = c.size();
        if (sh <= c[n - 1].s) return ex(n - 1) * sh / c[n - 1].s;   // linear tail
        double I = ex(n - 1);
        for (std::size_t i = n - 1; i-- > 0;) {
            const double L0 = std::log(c[i].s), L1 = std::log(c[i + 1].s);
            if (sh >= c[i].s) { I += 0.5 * (ex(i) + ex(i + 1)) * (L0 - L1); continue; }
            const double Lh = std::log(sh), f = (Lh - L1) / (L0 - L1);
            I += 0.5 * (ex(i + 1) + (ex(i + 1) + f * (ex(i) - ex(i + 1)))) * (Lh - L1);
            break;
        }
        return I;
    };
    for (double h : holds_tau) {
        BurstVetoResult::Latched L;
        L.hold_tau = h;
        L.rounds_lost = below(std::exp(-h)) * tau_ns / out.round_ns;
        L.p_fail = 0.5 * (1 - std::exp(-2 * L.rounds_lost));
        L.floor_per_round = B.rate_hz * out.round_ns * 1e-9 * L.p_fail;
        L.dead_time_frac = B.rate_hz * h * B.tau_ms * 1e-3;
        out.latched.push_back(L);
    }
    return out;
}

} // namespace qpuforge
