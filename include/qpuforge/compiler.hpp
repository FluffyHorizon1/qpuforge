// qpuforge — compiler: logical circuit -> scheduled native operations on the chip
//
//   lower (CCX, CP, SWAP, CX)  ->  layout (interaction-aware placement)  ->  routing (SWAP insertion
//   along shortest paths of the coupler graph)  ->  native gates {RZ (virtual, zero time), SX, X, CZ}
//   ->  ASAP schedule into time "moments" whose duration is the slowest gate in the moment.
#pragma once
#include "circuit.hpp"
#include <deque>
#include <map>
#include <set>

namespace qpuforge {

struct ChipGraph {
    int n{0};
    std::vector<std::vector<int>> adj;
    std::map<std::pair<int, int>, double> t_cz_ns;   // key (min,max)
    double t_1q_ns{25}, t_ro_ns{800}, t_reset_ns{200};
    std::vector<std::vector<int>> dist;

    void finalize() {
        dist.assign(n, std::vector<int>(n, 1 << 28));
        for (int s = 0; s < n; ++s) {
            std::deque<int> Q{s}; dist[s][s] = 0;
            while (!Q.empty()) { int u = Q.front(); Q.pop_front(); for (int v : adj[u]) if (dist[s][v] > dist[s][u] + 1) { dist[s][v] = dist[s][u] + 1; Q.push_back(v); } }
        }
    }
    bool adjacent(int a, int b) const { for (int v : adj[a]) if (v == b) return true; return false; }
    bool connected(int a, int b) const { return dist[a][b] < (1 << 28); }   // some path joins a and b (after finalize)
    std::vector<int> path(int a, int b) const {      // shortest path a -> b
        std::vector<int> p{a};
        while (a != b) {
            int nxt = -1;
            for (int v : adj[a]) if (dist[v][b] == dist[a][b] - 1) { nxt = v; break; }
            if (nxt < 0) throw std::runtime_error("chip graph is disconnected");
            p.push_back(a = nxt);
        }
        return p;
    }
    double cz_time(int a, int b) const {
        auto it = t_cz_ns.find({std::min(a, b), std::max(a, b)});
        if (it == t_cz_ns.end()) throw std::runtime_error("no coupler between physical qubits " + std::to_string(a) + " and " + std::to_string(b));
        return it->second;
    }
};

// A time slice of the schedule: ops listed here START at the beginning of the slice (virtual RZ frame updates
// come before the physical op on the same qubit). Ops may last longer than the slice (e.g. readout); every qubit
// keeps decohering through every slice. `busy` lists the CZ pairs that are executing during the slice.
struct Moment {
    std::vector<Gate> ops;
    double duration_ns{0};
    std::vector<std::pair<int, int>> busy;   // physical (min,max) pairs with a CZ in progress
};

struct Compiled {
    int n_phys{0}, nclbits{0};
    bool dynamic{false};                              // mid-circuit measurement / reset present: MEASURE & RESET are scheduled ops
    std::vector<int> layout_initial, layout_final;   // logical -> physical
    std::vector<Moment> moments;
    std::vector<std::pair<int, int>> measures;       // (physical qubit, classical bit) of a program that is not dynamic, one per bit
    std::vector<int> active;                          // physical qubits that must be simulated (sorted)
    int n_swaps{0}, n_cz{0}, n_pulses{0}, n_virtual_rz{0}, n_measure{0}, n_reset{0};
    double duration_ns{0};
};

// An op of the per-qubit ASAP schedule that compile() builds: start and end time in ns. A virtual RZ has start == end
// and sits at the start of the next physical op on its qubit.
struct ScheduledOp { Gate g; double start{0}, end{0}; };

struct CompileOptions {
    std::string layout{"auto"};          // auto | trivial | manual
    std::vector<int> manual_layout;
    // Optional, empty by default (then nothing below applies): called with the ASAP schedule, every op in program order,
    // before the schedule is cut into time slices. It may move ops later in time, keeping their durations, the order of
    // the ops on each qubit and no overlap on a qubit, and must not change an op or give it a time that is not finite;
    // compile() checks this and throws otherwise. Lattice surgery uses it to prepare the qubits that join at a merge
    // just in time (surgery.hpp).
    std::function<void(std::vector<ScheduledOp>&)> retime;
};

namespace compile_detail {
inline double wrap_angle(double a) { a = std::fmod(a, 2 * PI); if (a > PI) a -= 2 * PI; if (a < -PI) a += 2 * PI; return a; }
// Decompose a 1q unitary into time-ordered native ops (at most two physical pulses)
inline std::vector<Gate> native_1q(int q, const M2& U) {
    std::vector<Gate> out;
    auto rz = [&](double a) { a = wrap_angle(a); if (std::abs(a) > 1e-12) out.push_back({Op::RZ, {q}, gates::RZ(a), a, -1, "rz"}); };
    const Euler E = zyz(U);
    if (std::abs(E.theta) < 1e-10) { rz(E.phi + E.lam); return out; }
    if (std::abs(E.theta - PI / 2) < 1e-10) { rz(E.lam - PI / 2); out.push_back({Op::SX, {q}, gates::SX(), 0, -1, "sx"}); rz(E.phi + PI / 2); return out; }
    if (std::abs(E.theta - PI) < 1e-10) { rz(E.lam - PI / 2); out.push_back({Op::X, {q}, gates::X(), 0, -1, "x"}); rz(E.phi + PI / 2); return out; }
    // U3(theta, phi, lam) = RZ(phi + pi) SX RZ(theta + pi) SX RZ(lam)   (up to global phase)
    rz(E.lam);
    out.push_back({Op::SX, {q}, gates::SX(), 0, -1, "sx"});
    rz(E.theta + PI);
    out.push_back({Op::SX, {q}, gates::SX(), 0, -1, "sx"});
    rz(E.phi + PI);
    return out;
}
inline bool is_identity(const M2& U) { return phase_distance(U, gates::I()) < 1e-12; }

// Lower to {U, CX, CZ, MEASURE, RESET}. A circuit is "dynamic" if anything acts on a qubit after it was
// measured, or it contains RESET; otherwise all measurements are terminal and are sampled at the end.
// A classical bit keeps the last measurement written to it, in the order of the circuit. An earlier one into the same bit
// still acts on its qubit but is not recorded: it gets classical bit -1, because the schedule can run it after the later
// one (on another qubit). `meas` receives the recorded ones as (qubit, classical bit).
inline std::vector<Gate> lower(const Circuit& C, std::vector<std::pair<int, int>>& meas, bool& dynamic) {
    check_circuit(C);
    std::vector<Gate> out;
    std::vector<int> measured(C.n, 0);
    dynamic = false;
    auto U = [&](int q, const M2& m) { out.push_back({Op::U, {q}, m, 0, -1, "u"}); };
    auto CX = [&](int c, int t) { out.push_back({Op::CX, {c, t}, {}, 0, -1, "cx"}); };
    for (const auto& g : C.gates) {
        if (g.op != Op::BARRIER) for (int q : g.q) if (measured[q]) dynamic = true;
        if (g.op == Op::RESET) dynamic = true;
        switch (g.op) {
        case Op::U: U(g.q[0], g.u); break;
        case Op::CX: CX(g.q[0], g.q[1]); break;
        case Op::CZ: out.push_back({Op::CZ, {g.q[0], g.q[1]}, {}, 0, -1, "cz"}); break;
        case Op::SWAP: CX(g.q[0], g.q[1]); CX(g.q[1], g.q[0]); CX(g.q[0], g.q[1]); break;
        case Op::CP: {
            const int a = g.q[0], b = g.q[1]; const double l = g.theta;
            U(a, gates::P(l / 2)); CX(a, b); U(b, gates::P(-l / 2)); CX(a, b); U(b, gates::P(l / 2));
            break;
        }
        case Op::CCX: {
            const int a = g.q[0], b = g.q[1], c = g.q[2];
            U(c, gates::H()); CX(b, c); U(c, gates::Tdg()); CX(a, c); U(c, gates::T()); CX(b, c); U(c, gates::Tdg()); CX(a, c);
            U(b, gates::T()); U(c, gates::T()); U(c, gates::H()); CX(a, b); U(a, gates::T()); U(b, gates::Tdg()); CX(a, b);
            break;
        }
        case Op::MEASURE: measured[g.q[0]] = 1; out.push_back(g); break;
        case Op::RESET: out.push_back(g); break;
        case Op::BARRIER: break;
        default: throw std::runtime_error("lower: unexpected native op in logical circuit");
        }
    }
    std::set<int> written;
    for (auto g = out.rbegin(); g != out.rend(); ++g) if (g->op == Op::MEASURE && !written.insert(g->cbit).second) g->cbit = -1;
    for (const auto& g : out) if (g.op == Op::MEASURE && g.cbit >= 0) meas.push_back({g.q[0], g.cbit});
    return out;
}
// 0.2-compatible overload (discards the dynamic-circuit flag)
inline std::vector<Gate> lower(const Circuit& C, std::vector<std::pair<int, int>>& meas) {
    bool dynamic = false;
    return lower(C, meas, dynamic);
}

// centre of the chip graph: min eccentricity, then max degree
inline int chip_centre(const ChipGraph& G) {
    int centre = 0; int best_ecc = 1 << 30;
    for (int p = 0; p < G.n; ++p) {
        int ecc = 0; for (int q = 0; q < G.n; ++q) ecc = std::max(ecc, G.dist[p][q]);
        if (ecc < best_ecc || (ecc == best_ecc && G.adj[p].size() > G.adj[centre].size())) { best_ecc = ecc; centre = p; }
    }
    return centre;
}

// What the placement and the router read from the lowered gates gs, taken out of them in one pass. The layout search
// goes through this for every candidate, not through the gates again: a gate on one qubit moves neither the placement
// nor the SWAP count, and a circuit may have millions of them.
struct Interactions {
    std::vector<std::vector<double>> w;       // w[a][b]: the two-qubit gates on the logical qubits a and b
    std::vector<double> tot;                  // tot[a]: the two-qubit gates on a
    std::vector<std::pair<int, int>> pairs;   // the qubits the router brings together, gate by gate in program order
    long n2q{0};                              // the two-qubit gates
};
inline Interactions interactions(int nl, const std::vector<Gate>& gs) {
    Interactions I;
    I.w.assign(nl, std::vector<double>(nl, 0));
    I.tot.assign(nl, 0);
    for (const auto& g : gs) {
        if (g.q.size() < 2) continue;
        I.pairs.push_back({g.q[0], g.q[1]});   // as the router: the first two qubits of every gate on more than one
        if (g.q.size() == 2) { I.w[g.q[0]][g.q[1]] += 1; I.w[g.q[1]][g.q[0]] += 1; ++I.n2q; }
    }
    for (int i = 0; i < nl; ++i) for (int j = 0; j < nl; ++j) I.tot[i] += I.w[i][j];
    return I;
}

// Greedy placement from one physical qubit, the seed: the logical qubits in the order of their interaction with those
// already placed, each on the free physical qubit nearest to its partners. The first goes on the seed, and ties lean
// towards it.
inline std::vector<int> greedy_layout(const Interactions& I, const ChipGraph& G, int seed) {
    const auto& w = I.w;
    const auto& tot = I.tot;
    const int nl = int(w.size());
    std::vector<int> l2p(nl, -1), used(G.n, 0);
    std::vector<int> placed;
    for (int step = 0; step < nl; ++step) {
        int l = -1; double bw = -1;
        for (int c = 0; c < nl; ++c) {
            if (l2p[c] >= 0) continue;
            double s = 0; for (int m : placed) s += w[c][m];
            const double key = s * 1e6 + tot[c] - c * 1e-9;
            if (key > bw) { bw = key; l = c; }
        }
        int bp = -1; double bc = 1e300;
        for (int p = 0; p < G.n; ++p) {
            if (used[p]) continue;
            double cost = 0;
            if (placed.empty()) cost = G.dist[seed][p];
            else {
                double ws = 0;
                for (int m : placed) { cost += w[l][m] * G.dist[p][l2p[m]]; ws += w[l][m]; }
                if (ws == 0) { cost = 0; for (int m : placed) cost += G.dist[p][l2p[m]]; }
                else cost += 1e-3 * G.dist[seed][p];
            }
            if (cost < bc) { bc = cost; bp = p; }
        }
        l2p[l] = bp; used[bp] = 1; placed.push_back(l);
    }
    return l2p;
}
inline std::vector<int> greedy_layout(int nl, const std::vector<Gate>& gs, const ChipGraph& G, int seed) { return greedy_layout(interactions(nl, gs), G, seed); }

// The router's rule, shared by compile() and by the layout search: while the two qubits of a gate are not neighbours,
// the first changes places with the next qubit on a shortest path to the second. swapped(pa, pb) is called for each
// SWAP, before the two maps are updated.
template <class OnSwap>
inline void bring_together(const ChipGraph& G, std::vector<int>& l2p, std::vector<int>& p2l, int la, int lb, OnSwap&& swapped) {
    while (G.dist[l2p[la]][l2p[lb]] > 1) {
        const auto p = G.path(l2p[la], l2p[lb]);
        const int pa = p[0], pb = p[1];
        swapped(pa, pb);
        const int a = p2l[pa], b = p2l[pb];
        p2l[pa] = b; p2l[pb] = a;
        if (a >= 0) l2p[a] = pb;
        if (b >= 0) l2p[b] = pa;
    }
}

// SWAPs the router inserts from the layout l2p for the lowered gates gs, or for what interactions() kept of them; -1 if
// a gate's two qubits sit on parts of the chip that no path joins (compile() then throws)
inline long routed_swaps(const Interactions& I, const ChipGraph& G, std::vector<int> l2p) {
    std::vector<int> p2l(std::size_t(G.n), -1);
    for (std::size_t l = 0; l < l2p.size(); ++l) p2l[std::size_t(l2p[l])] = int(l);
    long n = 0;
    for (const auto& [la, lb] : I.pairs) {
        if (!G.connected(l2p[la], l2p[lb])) return -1;
        bring_together(G, l2p, p2l, la, lb, [&](int, int) { ++n; });
    }
    return n;
}
inline long routed_swaps(const std::vector<Gate>& gs, const ChipGraph& G, std::vector<int> l2p) {
    const Interactions I = interactions(int(l2p.size()), gs);   // before l2p is handed on
    return routed_swaps(I, G, std::move(l2p));
}

// Work of one candidate of the layout search, in steps of the placement's inner loop (about half a nanosecond each):
// nl^2 n for the placement, and for routing it about 256 per two-qubit gate and per SWAP (measured on the presets:
// 0.1 to 0.25 us per SWAP). swaps: the SWAPs a typical candidate needs, here those of the centre placement. n2q: the
// two-qubit gates. Gates on one qubit do not count: no candidate reads them (Interactions).
inline double layout_candidate_work(int nl, long n2q, const ChipGraph& G, long swaps) {
    return double(nl) * nl * G.n + 256.0 * double(n2q + std::max(0L, swaps));
}
inline double layout_candidate_work(int nl, const std::vector<Gate>& gs, const ChipGraph& G, long swaps) {
    long n2q = 0;
    for (const auto& g : gs) n2q += g.q.size() == 2;
    return layout_candidate_work(nl, n2q, G, swaps);
}

// The layout compile() uses unless told otherwise. The greedy placement from the chip's centre comes first and is kept if
// the router needs no SWAP for it. Otherwise the identity layout and the placements from the other physical qubits are
// routed as well, and the first of them all with the fewest SWAPs is taken. From the centre alone the placement lays a
// chain out towards one edge and strands its tail on the far side: GHZ-5 on a five-qubit line took 3 SWAPs where the
// identity needs none. Where a candidate from every qubit would cost more than about work_limit steps
// (layout_candidate_work for each; the default is about a second), every k-th qubit is a seed. On a chip in several
// pieces these seeds can all lie where the circuit does not fit. So if no candidate routes, the qubits that were passed
// over are seeds too, in ascending order up to the first whose placement routes; the limit does not hold for this part
// of the search. Where neither the identity nor the placement from any qubit routes, the placement from the centre is
// returned, and compile() throws.
inline std::vector<int> auto_layout(const Interactions& I, const ChipGraph& G, double work_limit = 2e9) {
    const int nl = int(I.w.size()), centre = chip_centre(G);
    std::vector<int> best = greedy_layout(I, G, centre);
    long best_swaps = routed_swaps(I, G, best);
    if (best_swaps == 0) return best;
    const double all_seeds = layout_candidate_work(nl, I.n2q, G, best_swaps) * G.n;
    auto consider = [&](std::vector<int> l2p) {
        const long k = routed_swaps(I, G, l2p);
        if (k >= 0 && (best_swaps < 0 || k < best_swaps)) { best = std::move(l2p); best_swaps = k; }
    };
    std::vector<int> identity(nl);
    std::iota(identity.begin(), identity.end(), 0);
    consider(std::move(identity));
    // The placement puts the logical qubit with the most two-qubit gates on the seed. Everything that interacts with it,
    // directly or through others, has to be on the seed's piece of the chip, so a seed on a smaller piece is no candidate.
    std::vector<int> group{int(std::max_element(I.tot.begin(), I.tot.end()) - I.tot.begin())}, in_group(std::size_t(nl), 0);
    in_group[std::size_t(group[0])] = 1;
    for (std::size_t k = 0; k < group.size(); ++k)
        for (int l = 0; l < nl; ++l) if (!in_group[std::size_t(l)] && I.w[std::size_t(group[k])][std::size_t(l)] > 0) { in_group[std::size_t(l)] = 1; group.push_back(l); }
    auto try_seed = [&](int seed) {
        std::size_t room = 0;
        for (int q = 0; q < G.n; ++q) room += G.connected(seed, q);
        if (seed != centre && room >= group.size()) consider(greedy_layout(I, G, seed));
    };
    int stride = 1;
    if (all_seeds > work_limit) stride = work_limit > 0 ? int(std::min(double(G.n), std::ceil(all_seeds / work_limit))) : G.n;
    stride = std::max(1, stride);
    for (int seed = 0; seed < G.n && best_swaps != 0; seed += stride) try_seed(seed);
    for (int seed = 0; seed < G.n && best_swaps < 0; ++seed) if (seed % stride != 0) try_seed(seed);   // nothing routes yet
    return best;
}
inline std::vector<int> auto_layout(int nl, const std::vector<Gate>& gs, const ChipGraph& G, double work_limit = 2e9) { return auto_layout(interactions(nl, gs), G, work_limit); }
} // namespace compile_detail

inline Compiled compile(const Circuit& C, const ChipGraph& G, const CompileOptions& opt = {}) {
    using namespace compile_detail;
    if (C.n > G.n) throw std::runtime_error("circuit needs " + std::to_string(C.n) + " qubits, chip has " + std::to_string(G.n));
    Compiled out; out.n_phys = G.n; out.nclbits = C.nclbits;
    std::vector<std::pair<int, int>> meas_logical;
    bool dynamic = false;
    auto lowered = lower(C, meas_logical, dynamic);
    out.dynamic = dynamic;
    if (!dynamic)   // all measurements terminal: drop them from the gate stream, sample the final state instead
        lowered.erase(std::remove_if(lowered.begin(), lowered.end(), [](const Gate& g) { return g.op == Op::MEASURE; }), lowered.end());

    // ---- layout
    std::vector<int> l2p(C.n);
    if (opt.layout == "manual") {
        if (int(opt.manual_layout.size()) != C.n) throw std::runtime_error("manual layout size mismatch");
        l2p = opt.manual_layout;
    } else if (opt.layout == "trivial") {
        std::iota(l2p.begin(), l2p.end(), 0);
    } else {
        l2p = auto_layout(C.n, lowered, G);
    }
    std::vector<int> p2l(G.n, -1);
    for (int l = 0; l < C.n; ++l) {
        if (l2p[l] < 0 || l2p[l] >= G.n || p2l[l2p[l]] >= 0) throw std::runtime_error("invalid layout");
        p2l[l2p[l]] = l;
    }
    out.layout_initial = l2p;

    // ---- routing (physical gate list in {U, CX, CZ})
    std::vector<Gate> phys;
    std::vector<int> touched(G.n, 0);
    for (int l = 0; l < C.n; ++l) touched[l2p[l]] = 1;
    auto swapped = [&](int pa, int pb) {
        phys.push_back({Op::CX, {pa, pb}, {}, 0, -1, "cx"});
        phys.push_back({Op::CX, {pb, pa}, {}, 0, -1, "cx"});
        phys.push_back({Op::CX, {pa, pb}, {}, 0, -1, "cx"});
        touched[pa] = touched[pb] = 1;
        ++out.n_swaps;
    };
    for (const auto& g : lowered) {
        if (g.q.size() == 1) { phys.push_back({g.op, {l2p[g.q[0]]}, g.u, g.theta, g.cbit, g.name}); continue; }
        const int la = g.q[0], lb = g.q[1];
        bring_together(G, l2p, p2l, la, lb, swapped);
        phys.push_back({g.op, {l2p[la], l2p[lb]}, {}, 0, -1, g.name});
    }
    out.layout_final = l2p;
    if (!dynamic) for (auto [lq, cb] : meas_logical) out.measures.push_back({l2p[lq], cb});

    // ---- native lowering with 1q merging
    std::vector<Gate> native;
    std::vector<M2> pending(G.n, gates::I());
    std::vector<int> has_pending(G.n, 0);
    auto flush = [&](int q) {
        if (!has_pending[q]) return;
        if (!is_identity(pending[q])) for (auto& ng : native_1q(q, pending[q])) native.push_back(ng);
        pending[q] = gates::I(); has_pending[q] = 0;
    };
    auto add1 = [&](int q, const M2& m) { pending[q] = m * pending[q]; has_pending[q] = 1; };
    for (const auto& g : phys) {
        if (g.op == Op::U) { add1(g.q[0], g.u); continue; }
        if (g.op == Op::MEASURE || g.op == Op::RESET) { flush(g.q[0]); native.push_back(g); continue; }
        int a = g.q[0], b = g.q[1];
        if (g.op == Op::CX) {           // CX(c,t) = H_t CZ H_t
            add1(b, gates::H());
            flush(a); flush(b);
            native.push_back({Op::CZ, {a, b}, {}, 0, -1, "cz"});
            add1(b, gates::H());
        } else {
            flush(a); flush(b);
            native.push_back({Op::CZ, {a, b}, {}, 0, -1, "cz"});
        }
    }
    for (int q = 0; q < G.n; ++q) flush(q);

    // ---- ASAP schedule on per-qubit timelines, then cut into exact time slices.
    // Each qubit runs its ops back-to-back as soon as all qubits of the next op are free; a 500 ns readout on one
    // qubit therefore does not stall unrelated qubits. Virtual RZ rides along with the next physical op.
    std::vector<ScheduledOp> placed;
    std::vector<double> ready(std::size_t(G.n), 0.0);
    std::vector<std::vector<Gate>> pending_rz(std::size_t(G.n));
    auto duration_of = [&](const Gate& g) {
        if (g.op == Op::CZ) return G.cz_time(g.q[0], g.q[1]);
        if (g.op == Op::MEASURE) return G.t_ro_ns;
        if (g.op == Op::RESET) return G.t_reset_ns;
        return G.t_1q_ns;
    };
    for (const auto& g : native) {
        if (g.op == Op::RZ) { pending_rz[std::size_t(g.q[0])].push_back(g); ++out.n_virtual_rz; continue; }
        double start = 0;
        for (int q : g.q) start = std::max(start, ready[std::size_t(q)]);
        for (int q : g.q) {
            for (auto& rz : pending_rz[std::size_t(q)]) placed.push_back({rz, start, start});
            pending_rz[std::size_t(q)].clear();
        }
        const double end = start + duration_of(g);
        placed.push_back({g, start, end});
        for (int q : g.q) ready[std::size_t(q)] = end;
        if (g.op == Op::CZ) ++out.n_cz;
        else if (g.op == Op::MEASURE) ++out.n_measure;
        else if (g.op == Op::RESET) ++out.n_reset;
        else ++out.n_pulses;
    }
    for (int q = 0; q < G.n; ++q) {
        for (auto& rz : pending_rz[std::size_t(q)]) placed.push_back({rz, ready[std::size_t(q)], ready[std::size_t(q)]});
        pending_rz[std::size_t(q)].clear();
    }
    if (opt.retime) {
        const std::vector<ScheduledOp> asap = placed;
        opt.retime(placed);
        if (placed.size() != asap.size()) throw std::runtime_error("compile: retime changed the number of ops");
        std::vector<double> free_at(std::size_t(G.n), 0.0);
        for (std::size_t i = 0; i < placed.size(); ++i) {
            const auto& a = asap[i];
            const auto& b = placed[i];
            if (b.g.op != a.g.op || b.g.q != a.g.q || b.g.cbit != a.g.cbit || b.g.theta != a.g.theta || b.g.name != a.g.name || b.g.u.a != a.g.u.a ||
                b.g.u.b != a.g.u.b || b.g.u.c != a.g.u.c || b.g.u.d != a.g.u.d)
                throw std::runtime_error("compile: retime changed an op");
            if (!std::isfinite(b.start) || !std::isfinite(b.end)) throw std::runtime_error("compile: retime gave an op a time that is not finite");
            if (b.start < a.start - 1e-9 || std::abs((b.end - b.start) - (a.end - a.start)) > 1e-6)
                throw std::runtime_error("compile: retime moved an op earlier or changed its duration");
            for (int q : b.g.q) {
                if (b.start < free_at[std::size_t(q)] - 1e-9) throw std::runtime_error("compile: retime made ops overlap on qubit " + std::to_string(q));
                free_at[std::size_t(q)] = b.end;
            }
        }
    }
    std::vector<double> times;
    for (const auto& p : placed) { times.push_back(p.start); times.push_back(p.end); }
    std::sort(times.begin(), times.end());
    times.erase(std::unique(times.begin(), times.end(), [](double a, double b) { return std::abs(a - b) < 1e-9; }), times.end());
    auto slot = [&](double t0) { return std::size_t(std::lower_bound(times.begin(), times.end(), t0 - 1e-9) - times.begin()); };
    out.moments.assign(times.size(), Moment{});
    for (std::size_t k = 0; k + 1 < times.size(); ++k) out.moments[k].duration_ns = times[k + 1] - times[k];
    for (const auto& p : placed) {
        const std::size_t s = slot(p.start);
        out.moments[s].ops.push_back(p.g);
        if (p.g.op == Op::CZ) {
            const std::pair<int, int> key{std::min(p.g.q[0], p.g.q[1]), std::max(p.g.q[0], p.g.q[1])};
            for (std::size_t k = s; k < times.size() && times[k] < p.end - 1e-9; ++k) out.moments[k].busy.push_back(key);
        }
    }
    while (!out.moments.empty() && out.moments.back().ops.empty() && out.moments.back().duration_ns <= 0) out.moments.pop_back();
    out.duration_ns = times.empty() ? 0.0 : times.back();
    for (int q = 0; q < G.n; ++q) if (touched[q]) out.active.push_back(q);
    return out;
}

} // namespace qpuforge
