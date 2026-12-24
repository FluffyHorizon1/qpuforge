// qpuforge — lattice surgery between rotated surface-code patches
//
//   SurgeryLattice        several distance-d patches on one qubit lattice, with routing (gap) data qubits between them
//   SurgerySchedule       phases of syndrome rounds; in each phase the lattice is cut into regions (a patch on its own,
//                         or two patches merged across their gap); initial and final transversal data operations
//   build_surgery         the circuit, its detectors (found from the schedule: comparisons of each stabiliser with its
//                         previous measurement across merges and splits), reference bits and observables
//   surgery_zz / _xx      logical Z_A Z_B or X_A X_B measurement between two patches (merge, d rounds, split)
//   surgery_cnot          logical CNOT by the three-patch protocol (control, ancilla |+>, target: ZZ then XX)
//   check_surgery_noiseless  stabiliser-tableau simulation of the circuit: every detector must be 0 and every
//                         observable equal to its expected value, on several random measurement branches
//   surgery_chip          a chip for the lattice with the physics of a named design (Alpha-1 v1.1, Beta-1)
//   prepare_surgery / run_surgery_frame   detector error model (existing fault enumeration), one exact matching
//                         decoder per observable, and the Pauli-frame Monte Carlo with the memory experiments' noise
//                         model (thread-count independent like run_memory_frame)
//
// Geometry. Data qubit (i, j) sits at code coordinates (2i+1, 2j+1), the face (A, B) at (2A, 2B), as in surface.hpp.
// A region is a w x h rectangle of data qubits whose origin (i0, j0) is even, so the face type (X where A + B is even)
// is the same as in a patch of its own. Its faces follow the rotated-code rules of surface.hpp: top and bottom
// boundaries keep weight-2 X faces, left and right boundaries weight-2 Z faces, same CZ order (X: NW NE SW SE,
// Z: NW SW NE SE). Two patches one gap apart vertically merge into a d x (2d+1) region whose new faces in the two seam
// rows are all Z type: their product is Z_A Z_B (ZZ merge, gap qubits prepared in |+> and read out in the X basis at
// the split). Side by side they merge into a (2d+1) x d region with new X faces in the seam columns (XX merge, gap in
// |0>, read out in Z). The design note is docs/design/lattice-surgery.md.
#pragma once
#include "qec.hpp"
#include "presets.hpp"
#include <iterator>
#include <limits>
#include <set>

namespace qpuforge {

// ================================================================== geometry
struct SurgeryRegion {
    int i0{0}, j0{0}, w{0}, h{0};   // data rectangle; i0, j0 even, w and h odd
    char merge{0};                  // 0: a patch on its own; 'Z': ZZ merge (gap in X basis); 'X': XX merge (gap in Z basis)
    bool contains(int i, int j) const { return i >= i0 && i < i0 + w && j >= j0 && j < j0 + h; }
};

struct SurgeryPatch { std::string name; int i0{0}, j0{0}; };   // d x d data block

struct SurgeryLattice {
    int d{3};
    std::vector<SurgeryPatch> patches;
    std::vector<SurgeryRegion> all_regions;   // every region any phase uses (defines the qubit set and the couplers)
    struct Site { int x, y; bool data; char type; int color; };
    std::vector<Site> sites;                  // qubit id = index, numbered row by row (y, then x) as in surface.hpp
    std::map<std::pair<int, int>, int> at;    // code coordinates -> qubit id
    int n_qubits() const { return int(sites.size()); }
    SurgeryRegion patch_region(int p) const { return {patches[std::size_t(p)].i0, patches[std::size_t(p)].j0, d, d, 0}; }
    int data_qubit(int i, int j) const { auto it = at.find({2 * i + 1, 2 * j + 1}); return it == at.end() ? -1 : it->second; }
};

struct SurgeryFace {
    char type{'Z'};
    int x{0}, y{0}, qubit{-1};
    std::array<int, 4> order{{-1, -1, -1, -1}};   // data qubit id touched at CZ step k (or -1)
    std::vector<int> support;                     // data qubit ids (CZ order)
};

// faces of one region, sorted by qubit id (needs the lattice's qubit numbering; pass at = {} to get them unnumbered)
inline std::vector<SurgeryFace> region_faces(const SurgeryRegion& R, const std::map<std::pair<int, int>, int>& at) {
    std::vector<SurgeryFace> out;
    for (int b = 0; b <= R.h; ++b) for (int a = 0; a <= R.w; ++a) {
        const bool tb = (b == 0 || b == R.h), lr = (a == 0 || a == R.w);
        if (tb && lr) continue;
        const int A = R.i0 + a, B = R.j0 + b;
        const char type = ((A + B) % 2 == 0) ? 'X' : 'Z';
        if (tb && type != 'X') continue;
        if (lr && type != 'Z') continue;
        SurgeryFace f; f.type = type; f.x = 2 * A; f.y = 2 * B;
        if (auto it = at.find({f.x, f.y}); it != at.end()) f.qubit = it->second;
        // NW, NE, SW, SE as data (i, j)
        const std::array<std::pair<int, int>, 4> c{{{A - 1, B - 1}, {A, B - 1}, {A - 1, B}, {A, B}}};
        const std::array<int, 4> ord = type == 'X' ? std::array<int, 4>{{0, 1, 2, 3}} : std::array<int, 4>{{0, 2, 1, 3}};
        for (int step = 0; step < 4; ++step) {
            const auto [i, j] = c[std::size_t(ord[std::size_t(step)])];
            if (!R.contains(i, j)) continue;
            int q = -1;
            if (auto it = at.find({2 * i + 1, 2 * j + 1}); it != at.end()) q = it->second;
            f.order[std::size_t(step)] = q; f.support.push_back(q);
        }
        out.push_back(f);
    }
    std::sort(out.begin(), out.end(), [](const SurgeryFace& p, const SurgeryFace& q) { return p.y < q.y || (p.y == q.y && p.x < q.x); });
    return out;
}

inline SurgeryLattice make_surgery_lattice(int d, const std::vector<SurgeryPatch>& patches, const std::vector<SurgeryRegion>& regions) {
    if (d < 3 || d % 2 == 0) throw std::runtime_error("surgery: distance must be odd and >= 3");
    SurgeryLattice L; L.d = d; L.patches = patches; L.all_regions = regions;
    for (int p = 0; p < int(patches.size()); ++p) {
        if (patches[std::size_t(p)].i0 % 2 || patches[std::size_t(p)].j0 % 2) throw std::runtime_error("surgery: patch origins must be even");
        L.all_regions.push_back(L.patch_region(p));
    }
    std::map<std::pair<int, int>, std::pair<bool, char>> s;   // (x, y) -> (data, type)
    for (const auto& R : L.all_regions) {
        if (R.i0 % 2 || R.j0 % 2 || R.w % 2 == 0 || R.h % 2 == 0) throw std::runtime_error("surgery: regions need even origins and odd sizes");
        for (int j = R.j0; j < R.j0 + R.h; ++j) for (int i = R.i0; i < R.i0 + R.w; ++i) s[{2 * i + 1, 2 * j + 1}] = {true, 'D'};
        for (const auto& f : region_faces(R, {})) s[{f.x, f.y}] = {false, f.type};
    }
    std::vector<std::pair<int, int>> keys;
    for (const auto& kv : s) keys.push_back(kv.first);
    std::sort(keys.begin(), keys.end(), [](const std::pair<int, int>& p, const std::pair<int, int>& q) { return p.second < q.second || (p.second == q.second && p.first < q.first); });
    for (const auto& k : keys) {
        const auto [data, type] = s[k];
        const int color = data ? (((k.first - 1) / 2) % 2) + 2 * (((k.second - 1) / 2) % 2) : ((k.first / 2) % 2) + 2 * ((k.second / 2) % 2);
        L.at[k] = int(L.sites.size());
        L.sites.push_back({k.first, k.second, data, type, color});
    }
    return L;
}

// ================================================================== schedule
struct SurgeryPhase {
    std::string label;
    std::vector<SurgeryRegion> regions;
    int rounds{1};
};

struct SurgeryObservable {
    std::string name;
    char type{'Z'};             // Pauli type of the logical operator (decoded with the detectors of this type)
    std::vector<int> bits;      // XOR of these classical bits ...
    int expected{0};            // ... equals this in the noiseless circuit
};

// A qubit prepared at a phase boundary (strip or gap data, or a new seam face): its RESET (index among that qubit's
// resets in the circuit, which compilation keeps), the phase it joins and the region of that phase it belongs to.
struct SurgeryJoin { int qubit{-1}, reset{0}, phase{0}, region{0}; };

struct SurgerySchedule {
    SurgeryLattice lat;
    std::vector<char> init_basis;   // per patch: 'Z' (|0>) or 'X' (|+>)
    std::vector<char> init_flip;    // per patch: 1 applies the logical X (Z basis) or Z (X basis): |1> or |->
    std::vector<SurgeryPhase> phases;
    std::vector<char> final_basis;  // per patch: transversal readout basis (the last phase must keep the patches apart)
    std::string name{"surgery"};
    // prepare_surgery: prepare each qubit that joins at a phase boundary (strip and gap data, new seam faces) just in
    // time, when the rest of its region has finished the previous phase, instead of as soon as the program starts
    // (surgery_detail::retime_joining). The circuit, its detectors and observables are the same either way; only the
    // timing of the compiled program differs.
    bool just_in_time{true};
};

struct SurgeryExperiment {
    SurgerySchedule sched;
    Circuit circuit;
    std::vector<std::vector<int>> detectors;      // every detector, both types
    std::vector<char> detector_type;
    std::vector<std::string> detector_label;
    std::vector<int> detector_round;              // global round (total_rounds: the final data readout)
    std::vector<int> reference;                   // noiseless value of each classical bit: 0/1 deterministic, -1 random
    std::vector<SurgeryObservable> observables;
    std::map<std::string, std::vector<int>> logical_bits;   // corrected output logicals of a protocol, whatever the inputs
    int total_rounds{0};
    std::size_t prep_end{0};                      // index in circuit.gates of the first gate after the initial preparation
    std::vector<int> phase_first_round;
    // bookkeeping for the protocol builders
    std::map<std::pair<int, int>, int> face_bit;              // (face qubit, global round) -> classical bit
    std::map<std::pair<int, int>, int> data_bit;              // (data qubit, phase index at whose start it was measured) -> bit;
                                                              // phase index = #phases for the final readout
    std::vector<std::vector<SurgeryFace>> phase_faces;        // faces active in each phase
    std::vector<SurgeryJoin> joining;                         // qubits prepared at a phase boundary
};

namespace surgery_detail {
inline int patch_of(const SurgeryLattice& L, int i, int j) {
    for (int p = 0; p < int(L.patches.size()); ++p) if (L.patch_region(p).contains(i, j)) return p;
    return -1;
}
} // namespace surgery_detail

inline SurgeryExperiment build_surgery(const SurgerySchedule& Sd) {
    const SurgeryLattice& L = Sd.lat;
    const int np = int(L.patches.size());
    if (int(Sd.init_basis.size()) != np || int(Sd.final_basis.size()) != np) throw std::runtime_error("surgery: one init/final basis per patch");
    if (Sd.phases.empty()) throw std::runtime_error("surgery: no phases");
    SurgeryExperiment E; E.sched = Sd;
    Circuit& C = E.circuit;
    C.n = L.n_qubits(); C.name = Sd.name;
    const int P = int(Sd.phases.size());
    // per data qubit: basis it is prepared / read in when it joins or leaves (patch basis, or the merge's gap basis)
    struct DataState { bool live{false}; char basis{'Z'}; int init_t{-1}; int meas_t{-1}; int meas_bit{-1}; };
    std::vector<DataState> ds(std::size_t(C.n));
    struct FaceRec { int t{-1}, bit{-1}; std::vector<int> support; };
    std::map<int, FaceRec> last;                    // face qubit -> its previous measurement
    auto config_data = [&](const SurgeryPhase& ph) {
        std::map<int, char> m;                     // data qubit -> basis if it is a gap qubit of a merge, else patch marker
        for (const auto& R : ph.regions)
            for (int j = R.j0; j < R.j0 + R.h; ++j) for (int i = R.i0; i < R.i0 + R.w; ++i) {
                const int q = L.data_qubit(i, j);
                if (q < 0) throw std::runtime_error("surgery: region outside the lattice");
                const int p = surgery_detail::patch_of(L, i, j);
                if (p >= 0) m[q] = 'P';
                else if (R.merge == 'Z') m[q] = 'X';        // ZZ merge: gap in |+>, read out in X
                else if (R.merge == 'X') m[q] = 'Z';        // XX merge: gap in |0>, read out in Z
                else throw std::runtime_error("surgery: a stand-alone region must be a patch");
            }
        return m;
    };
    int cb = 0;
    E.reference.clear();
    struct JoinAt { int qubit, gate, phase, region; };
    std::vector<JoinAt> join_reset;                 // each reset at a phase boundary: qubit, index in C.gates, phase, region
    auto newbit = [&](int ref) { E.reference.push_back(ref); return cb++; };
    std::vector<std::map<int, char>> cfg(static_cast<std::size_t>(P));
    for (int p = 0; p < P; ++p) {
        cfg[std::size_t(p)] = config_data(Sd.phases[std::size_t(p)]);
        std::vector<SurgeryFace> fs;
        for (const auto& R : Sd.phases[std::size_t(p)].regions) for (const auto& f : region_faces(R, L.at)) fs.push_back(f);
        std::sort(fs.begin(), fs.end(), [](const SurgeryFace& a, const SurgeryFace& b) { return a.qubit < b.qubit; });
        for (std::size_t k = 1; k < fs.size(); ++k) if (fs[k].qubit == fs[k - 1].qubit) throw std::runtime_error("surgery: regions of a phase overlap");
        E.phase_faces.push_back(fs);
    }
    auto patch_basis_of = [&](int q) {
        const auto& s = L.sites[std::size_t(q)];
        return surgery_detail::patch_of(L, (s.x - 1) / 2, (s.y - 1) / 2);
    };
    // ---- initial preparation: reset every qubit the first phase uses (qubit order), H on X-basis data, logical flips
    {
        std::set<int> used;
        for (const auto& kv : cfg[0]) used.insert(kv.first);
        for (const auto& f : E.phase_faces[0]) used.insert(f.qubit);
        for (int q : used) C.reset(q);
        for (const auto& kv : cfg[0]) {
            // patch data in the patch's input basis; gap qubits of a region merged from the start in the merge's gap basis
            const int p = patch_basis_of(kv.first);
            ds[std::size_t(kv.first)] = {true, p >= 0 ? Sd.init_basis[std::size_t(p)] : kv.second, 0, -1, -1};
        }
        for (const auto& kv : cfg[0]) if (ds[std::size_t(kv.first)].basis == 'X') C.h(kv.first);
        for (int p = 0; p < np; ++p) {
            if (!Sd.init_flip[std::size_t(p)]) continue;
            const auto& pt = L.patches[std::size_t(p)];
            for (int k = 0; k < L.d; ++k) {
                // logical X: column i = i0 (x = 1 of the patch); logical Z: row j = j0
                if (Sd.init_basis[std::size_t(p)] == 'Z') C.x(L.data_qubit(pt.i0, pt.j0 + k));
                else C.u(L.data_qubit(pt.i0 + k, pt.j0), gates::Z(), "z");
            }
        }
    }
    E.prep_end = C.gates.size();
    int t = 0;   // time stamps: transition before round g at 2g, measurement of round g at 2g + 1
    int g = 0;
    for (int p = 0; p < P; ++p) {
        const auto& ph = Sd.phases[std::size_t(p)];
        if (ph.rounds < 1) throw std::runtime_error("surgery: every phase needs >= 1 round");
        if (p > 0) {
            // transition: data qubits leaving are read out in their basis, joining ones are prepared in theirs
            t = 2 * g;
            const auto& prev = cfg[std::size_t(p - 1)];
            const auto& cur = cfg[std::size_t(p)];
            std::vector<int> leave, join;
            for (const auto& kv : prev) if (!cur.count(kv.first)) leave.push_back(kv.first);
            for (const auto& kv : cur) if (!prev.count(kv.first)) join.push_back(kv.first);
            for (int q : leave) if (ds[std::size_t(q)].basis == 'X') C.h(q);
            for (int q : leave) {
                const int b = newbit(-1);
                C.measure(q, b);
                auto& s = ds[std::size_t(q)];
                s.live = false; s.meas_t = t; s.meas_bit = b;
                E.data_bit[{q, p}] = b;
            }
            for (int q : join) {
                const char basis = cur.at(q);
                if (basis == 'P') throw std::runtime_error("surgery: a patch data qubit cannot join after the first phase");
                int reg = -1;
                {
                    const auto& st = L.sites[std::size_t(q)];
                    for (int r = 0; r < int(ph.regions.size()) && reg < 0; ++r) if (ph.regions[std::size_t(r)].contains((st.x - 1) / 2, (st.y - 1) / 2)) reg = r;
                }
                join_reset.push_back({q, int(C.gates.size()), p, reg});
                C.reset(q);
                if (basis == 'X') C.h(q);
                ds[std::size_t(q)] = {true, basis, t, -1, -1};
            }
            // faces of the previous phase that end here. A face whose whole support was just read out in its basis (a
            // face inside a routing strip) closes with those outcomes, as at the final readout. Any face that ends is
            // forgotten: if it returns in a later phase it starts afresh, since its data were measured in between.
            {
                std::set<int> curf;
                for (const auto& f : E.phase_faces[std::size_t(p)]) curf.insert(f.qubit);
                for (const auto& f : E.phase_faces[std::size_t(p - 1)]) {
                    if (curf.count(f.qubit)) continue;
                    bool closes = true;
                    for (int q : f.support) {
                        const auto& s = ds[std::size_t(q)];
                        if (s.live || s.meas_t != t || s.basis != f.type) closes = false;
                    }
                    if (closes) {
                        std::vector<int> det{last.at(f.qubit).bit};
                        for (int q : f.support) det.push_back(ds[std::size_t(q)].meas_bit);
                        E.detectors.push_back(det);
                        E.detector_type.push_back(f.type);
                        E.detector_label.push_back(std::string(1, f.type) + "@(" + std::to_string(f.x) + "," + std::to_string(f.y) + ") split r" + std::to_string(g));
                        E.detector_round.push_back(g);
                    }
                    last.erase(f.qubit);
                }
            }
            // face qubits of this phase: reset (those of the previous phase were reset after its last round)
            std::set<int> prevf;
            for (const auto& f : E.phase_faces[std::size_t(p - 1)]) prevf.insert(f.qubit);
            for (const auto& f : E.phase_faces[std::size_t(p)]) {
                if (prevf.count(f.qubit)) continue;
                int reg = -1;
                for (int r = 0; r < int(ph.regions.size()) && reg < 0; ++r)
                    for (const auto& rf : region_faces(ph.regions[std::size_t(r)], L.at)) if (rf.qubit == f.qubit) { reg = r; break; }
                join_reset.push_back({f.qubit, int(C.gates.size()), p, reg});
                C.reset(f.qubit);
            }
        }
        E.phase_first_round.push_back(g);
        const auto& faces = E.phase_faces[std::size_t(p)];
        for (int r = 0; r < ph.rounds; ++r, ++g) {
            t = 2 * g + 1;
            for (const auto& f : faces) C.h(f.qubit);
            for (int step = 0; step < 4; ++step) {
                for (const auto& f : faces) if (f.type == 'X' && f.order[std::size_t(step)] >= 0) C.h(f.order[std::size_t(step)]);
                for (const auto& f : faces) if (f.order[std::size_t(step)] >= 0) C.cz(f.qubit, f.order[std::size_t(step)]);
                for (const auto& f : faces) if (f.type == 'X' && f.order[std::size_t(step)] >= 0) C.h(f.order[std::size_t(step)]);
            }
            for (const auto& f : faces) C.h(f.qubit);
            for (const auto& f : faces) {
                // detector: compare with the previous measurement of this face, accounting for data qubits that left
                // (read out in the face's basis) or joined (prepared in it) since; a face never measured before is
                // deterministic only if all its data were prepared in its basis
                std::vector<int> det;
                int ref = -1;
                bool ok = true;
                auto it = last.find(f.qubit);
                if (it != last.end()) {
                    const FaceRec& pr = it->second;
                    det.push_back(pr.bit);
                    ref = E.reference[std::size_t(pr.bit)];
                    for (int q : pr.support)
                        if (std::find(f.support.begin(), f.support.end(), q) == f.support.end()) {
                            const auto& s = ds[std::size_t(q)];
                            if (s.live || s.basis != f.type || s.meas_t < pr.t) { ok = false; break; }
                            det.push_back(s.meas_bit);
                            ref = ref < 0 || E.reference[std::size_t(s.meas_bit)] < 0 ? -1 : ref ^ E.reference[std::size_t(s.meas_bit)];
                        }
                    for (int q : f.support)
                        if (ok && std::find(pr.support.begin(), pr.support.end(), q) == pr.support.end()) {
                            const auto& s = ds[std::size_t(q)];
                            if (!s.live || s.basis != f.type || s.init_t < pr.t) ok = false;
                        }
                } else {
                    ref = 0;
                    for (int q : f.support) {
                        const auto& s = ds[std::size_t(q)];
                        if (!s.live || s.basis != f.type) ok = false;
                    }
                }
                const int b = newbit(ok ? ref : -1);
                C.measure(f.qubit, b);
                E.face_bit[{f.qubit, g}] = b;
                if (ok) {
                    det.insert(det.begin(), b);
                    E.detectors.push_back(det);
                    E.detector_type.push_back(f.type);
                    E.detector_label.push_back(std::string(1, f.type) + "@(" + std::to_string(f.x) + "," + std::to_string(f.y) + ") r" + std::to_string(g));
                    E.detector_round.push_back(g);
                }
                last[f.qubit] = {t, b, f.support};
            }
            const bool last_round = (p + 1 == P) && (r + 1 == ph.rounds);
            if (!last_round) {
                if (r + 1 < ph.rounds) for (const auto& f : faces) C.reset(f.qubit);
                else {
                    std::set<int> nextf;
                    for (const auto& f : E.phase_faces[std::size_t(p + 1)]) nextf.insert(f.qubit);
                    for (const auto& f : faces) if (nextf.count(f.qubit)) C.reset(f.qubit);
                }
            }
        }
    }
    E.total_rounds = g;
    // ---- final transversal readout of every data qubit of the last phase, in its patch's basis
    t = 2 * g;
    const auto& fin = cfg[std::size_t(P - 1)];
    for (const auto& kv : fin) {
        const int p = patch_basis_of(kv.first);
        if (p < 0) throw std::runtime_error("surgery: the last phase must keep the patches apart (gap qubits still merged)");
        ds[std::size_t(kv.first)].basis = Sd.final_basis[std::size_t(p)];
    }
    for (const auto& kv : fin) if (ds[std::size_t(kv.first)].basis == 'X') C.h(kv.first);
    for (const auto& kv : fin) {
        const int b = newbit(-1);
        C.measure(kv.first, b);
        E.data_bit[{kv.first, P}] = b;
    }
    // detectors closing each face whose basis matches its patch's readout. Ordered like memory_experiment for a single
    // patch: all detectors of a face together (rounds, then final). Reorder the per-round list by face.
    {
        std::vector<std::vector<int>> dets; std::vector<char> ty; std::vector<std::string> lab; std::vector<int> rd;
        std::map<int, std::vector<std::size_t>> by_face;    // face qubit -> detector indices (round order)
        std::map<int, int> bit_face;                        // classical bit -> face qubit
        for (const auto& kv : E.face_bit) bit_face[kv.second] = kv.first.first;
        for (std::size_t k = 0; k < E.detectors.size(); ++k) by_face[bit_face[E.detectors[k][0]]].push_back(k);
        std::vector<int> face_order;
        {
            std::set<int> seen;
            for (const auto& fs : E.phase_faces) for (const auto& f : fs) seen.insert(f.qubit);
            face_order.assign(seen.begin(), seen.end());
        }
        for (int fq : face_order) {
            for (std::size_t k : by_face[fq]) { dets.push_back(E.detectors[k]); ty.push_back(E.detector_type[k]); lab.push_back(E.detector_label[k]); rd.push_back(E.detector_round[k]); }
            for (const auto& f : E.phase_faces[std::size_t(P - 1)]) {
                if (f.qubit != fq) continue;
                const int p = patch_basis_of(f.support[0]);
                if (Sd.final_basis[std::size_t(p)] != f.type) continue;
                std::vector<int> det{last[f.qubit].bit};
                for (int q : f.support) det.push_back(E.data_bit[{q, P}]);
                dets.push_back(det); ty.push_back(f.type);
                lab.push_back(std::string(1, f.type) + "@(" + std::to_string(f.x) + "," + std::to_string(f.y) + ") final");
                rd.push_back(g);
            }
        }
        E.detectors = std::move(dets); E.detector_type = std::move(ty); E.detector_label = std::move(lab); E.detector_round = std::move(rd);
    }
    // the resets at phase boundaries, as (qubit, ordinal among that qubit's resets): the ordinal survives compilation
    {
        std::vector<int> nres(std::size_t(C.n), 0);
        std::size_t k = 0;
        for (int i = 0; i < int(C.gates.size()) && k < join_reset.size(); ++i) {
            const auto& gt = C.gates[std::size_t(i)];
            if (gt.op != Op::RESET) continue;
            const int q = gt.q[0], ord = nres[std::size_t(q)]++;
            if (i == join_reset[k].gate) { E.joining.push_back({q, ord, join_reset[k].phase, join_reset[k].region}); ++k; }
        }
        if (k != join_reset.size()) throw std::runtime_error("surgery: phase-boundary resets out of order");
    }
    return E;
}

// ---------------------------------------------------------------- observable helpers
namespace surgery_detail {
// final readout bits of a patch's data row (local j) or column (local i)
inline std::vector<int> final_row(const SurgeryExperiment& E, int patch, int j) {
    const auto& L = E.sched.lat; const auto& pt = L.patches[std::size_t(patch)];
    std::vector<int> v; const int P = int(E.sched.phases.size());
    for (int k = 0; k < L.d; ++k) v.push_back(E.data_bit.at({L.data_qubit(pt.i0 + k, pt.j0 + j), P}));
    return v;
}
inline std::vector<int> final_col(const SurgeryExperiment& E, int patch, int i) {
    const auto& L = E.sched.lat; const auto& pt = L.patches[std::size_t(patch)];
    std::vector<int> v; const int P = int(E.sched.phases.size());
    for (int k = 0; k < L.d; ++k) v.push_back(E.data_bit.at({L.data_qubit(pt.i0 + i, pt.j0 + k), P}));
    return v;
}
// product of the seam faces of `type` in a phase (faces that belong to no patch's own d x d block): first-round bits
inline std::vector<int> merge_product(const SurgeryExperiment& E, int phase, char type) {
    const auto& L = E.sched.lat;
    std::set<int> own;
    for (int p = 0; p < int(L.patches.size()); ++p) for (const auto& f : region_faces(L.patch_region(p), L.at)) own.insert(f.qubit);
    std::vector<int> v;
    for (const auto& f : E.phase_faces[std::size_t(phase)])
        if (f.type == type && !own.count(f.qubit)) v.push_back(E.face_bit.at({f.qubit, E.phase_first_round[std::size_t(phase)]}));
    if (v.empty()) throw std::runtime_error("surgery: no seam faces of that type in this phase");
    return v;
}
// bits of the faces of `type` inside a patch's own d x d block, measured in the first round of a phase
inline std::vector<int> patch_face_product(const SurgeryExperiment& E, int phase, int patch, char type) {
    const auto& L = E.sched.lat;
    std::set<int> own;
    for (const auto& f : region_faces(L.patch_region(patch), L.at)) if (f.type == type) own.insert(f.qubit);
    std::vector<int> v;
    for (const auto& f : E.phase_faces[std::size_t(phase)])
        if (own.count(f.qubit)) v.push_back(E.face_bit.at({f.qubit, E.phase_first_round[std::size_t(phase)]}));
    if (v.size() != own.size()) throw std::runtime_error("surgery: patch faces not all measured in that phase");
    return v;
}
inline void append(std::vector<int>& a, const std::vector<int>& b) { a.insert(a.end(), b.begin(), b.end()); }
inline char basis_of(char s) { return (s == '0' || s == '1') ? 'Z' : 'X'; }
inline char flip_of(char s) { return (s == '1' || s == '-') ? 1 : 0; }
inline void check_state(char s) { if (s != '0' && s != '1' && s != '+' && s != '-') throw std::runtime_error("surgery: logical input must be 0, 1, + or -"); }
} // namespace surgery_detail

struct SurgeryRounds { int pre{1}, merge{0}, post{1}; };   // merge = 0: d rounds; pre = 0: merge from the first round

namespace surgery_detail {
inline constexpr int kMaxGap = 999;   // longest routing strip (keeps every lattice coordinate far from int overflow)
inline void check_gap(int gap) {
    if (gap < 1 || gap > kMaxGap || gap % 2 == 0) throw std::runtime_error("surgery: the gap (routing strip length) must be odd, from 1 to " + std::to_string(kMaxGap));
}
} // namespace surgery_detail

// Logical parity measurement between two patches A and B. type 'Z': Z_A Z_B (A above B, ZZ merge); 'X': X_A X_B
// (A left of B, XX merge). Inputs '0', '1', '+', '-'; each patch is read out in its input basis.
// Observables (each deterministic in the noiseless circuit):
//   inputs in the measured basis:  "m_ZZ" (or "m_XX") the merge outcome = product of the new seam faces in the first
//                                  merged round; and each patch's logical in that basis
//   inputs in the other basis:     the conserved product ("X_A X_B" under a ZZ merge, "Z_A Z_B" under XX), including the
//                                  gap qubits the logical crosses at the split
// gap: rows (ZZ) or columns (XX) of routing data qubits between the patches, odd. 1: adjacent patches. More: the patches
// are joined through a routing strip, d wide and `gap` long, which is merged with both patches for the measurement and
// read out at the split. The seam faces are then all faces of the measured type in the strip and at its two ends;
// their product is still Z_A Z_B (or X_A X_B).
inline SurgeryExperiment surgery_parity(int d, char type, char in_a, char in_b, SurgeryRounds rr = {}, int gap = 1) {
    using namespace surgery_detail;
    check_state(in_a); check_state(in_b); check_gap(gap);
    if (type != 'Z' && type != 'X') throw std::runtime_error("surgery: parity type must be Z or X");
    if (basis_of(in_a) != basis_of(in_b)) throw std::runtime_error("surgery: both inputs must be in the same basis");
    const int R = rr.merge > 0 ? rr.merge : d;
    const bool zz = type == 'Z';
    const SurgeryPatch A{"A", 0, 0}, B{"B", zz ? 0 : d + gap, zz ? d + gap : 0};
    const SurgeryRegion merged{0, 0, zz ? d : 2 * d + gap, zz ? 2 * d + gap : d, type};
    SurgerySchedule S;
    S.lat = make_surgery_lattice(d, {A, B}, {merged});
    S.name = std::string(zz ? "ZZ" : "XX") + " measurement d=" + std::to_string(d) + " |" + in_a + in_b + ">" + (gap > 1 ? " strip " + std::to_string(gap) : "");
    S.init_basis = {basis_of(in_a), basis_of(in_b)};
    S.init_flip = {flip_of(in_a), flip_of(in_b)};
    S.final_basis = S.init_basis;
    const auto sep = std::vector<SurgeryRegion>{S.lat.patch_region(0), S.lat.patch_region(1)};
    if (rr.pre > 0) S.phases.push_back({"separate", sep, rr.pre});
    S.phases.push_back({zz ? "ZZ merged" : "XX merged", {merged}, R});
    if (rr.post < 1) throw std::runtime_error("surgery: at least one round after the split");
    S.phases.push_back({"split", sep, rr.post});
    auto E = build_surgery(S);
    const int mp = rr.pre > 0 ? 1 : 0;   // merged phase index
    const char bas = basis_of(in_a);
    if (bas == type) {
        SurgeryObservable m{zz ? "m_ZZ" : "m_XX", type, merge_product(E, mp, type), flip_of(in_a) ^ flip_of(in_b)};
        E.observables.push_back(m);
        // logical of each patch next to the seam: A bottom row / right column, B top row / left column
        SurgeryObservable a{std::string(1, type) + "_A", type, zz ? final_row(E, 0, d - 1) : final_col(E, 0, d - 1), flip_of(in_a)};
        SurgeryObservable b{std::string(1, type) + "_B", type, zz ? final_row(E, 1, 0) : final_col(E, 1, 0), flip_of(in_b)};
        E.observables.push_back(a); E.observables.push_back(b);
    } else {
        // conserved product: logical column (ZZ merge) or row (XX merge) 0 of both patches and the gap qubits between them
        SurgeryObservable c{zz ? "X_A X_B" : "Z_A Z_B", bas, {}, flip_of(in_a) ^ flip_of(in_b)};
        append(c.bits, zz ? final_col(E, 0, 0) : final_row(E, 0, 0));
        append(c.bits, zz ? final_col(E, 1, 0) : final_row(E, 1, 0));
        for (int k = 0; k < gap; ++k) {
            const int gq = zz ? S.lat.data_qubit(0, d + k) : S.lat.data_qubit(d + k, 0);
            c.bits.push_back(E.data_bit.at({gq, mp + 1}));
        }
        E.observables.push_back(c);
    }
    return E;
}

// Logical CNOT (control C -> target T) by lattice surgery through an ancilla patch A prepared in |+>:
//   C above A (ZZ merge, outcome a), A left of T (XX merge, outcome b), A read out in Z (outcome c_A).
//   Pauli-frame correction: X_T^(a + c_A + g) Z_C^(b + h + f), where g and h are the gap qubits the logicals cross at the
//   two splits and f is the product of A's X faces in the first XX round (A's X logical moves from its left column,
//   used at the C-A seam, to its right column at the A-T seam).
// Inputs are '0', '1', '+', '-' for C and T. Readout basis of C and T: 'Z' or 'X' (or 0: the input basis of each).
// Observables, all deterministic in the noiseless circuit:
//   Z readout of both: "Z_C" (= z_C, C prepared in the Z basis), "Z_T" (= z_C + z_T, both in Z), and for a control in
//                      the X basis and a Z-basis target (a Bell pair) "Z_C Z_T" (= z_T)
//   X readout of both: "X_C" (= x_C + x_T, both in X), "X_T" (= x_T, T in X), and for a control in the X basis and a
//                      Z-basis target "X_C X_T" (= x_C)
// The labels are the logical operators after the CNOT with the frame correction applied.
// require_observable = false: allow inputs with no deterministic observable (surgery_cnot_reference supplies its own).
// gap: length of the routing strips between C and A and between A and T (odd; 1: adjacent patches, as surgery_parity).
// g and h are then the gap qubits of the logical row and column in each strip.
inline SurgeryExperiment surgery_cnot(int d, char in_c, char in_t, char readout = 0, SurgeryRounds rr = {}, bool require_observable = true, int gap = 1) {
    using namespace surgery_detail;
    check_state(in_c); check_state(in_t); check_gap(gap);
    const int R = rr.merge > 0 ? rr.merge : d;
    const SurgeryPatch C{"C", 0, 0}, A{"A", 0, d + gap}, T{"T", d + gap, d + gap};
    const SurgeryRegion ca{0, 0, d, 2 * d + gap, 'Z'}, at{0, d + gap, 2 * d + gap, d, 'X'};
    SurgerySchedule S;
    S.lat = make_surgery_lattice(d, {C, A, T}, {ca, at});
    S.name = "CNOT d=" + std::to_string(d) + " |" + in_c + in_t + ">" + (gap > 1 ? " strips " + std::to_string(gap) : "");
    S.init_basis = {basis_of(in_c), 'X', basis_of(in_t)};
    S.init_flip = {flip_of(in_c), 0, flip_of(in_t)};
    const char rc = readout ? readout : basis_of(in_c), rt = readout ? readout : basis_of(in_t);
    if (rc != rt) throw std::runtime_error("surgery: CNOT readout basis must be the same for C and T");
    S.final_basis = {rc, 'Z', rt};
    const auto pc = S.lat.patch_region(0), pa = S.lat.patch_region(1), pt = S.lat.patch_region(2);
    if (rr.pre > 0) S.phases.push_back({"separate", {pc, pa, pt}, rr.pre});
    S.phases.push_back({"ZZ(C,A) merged", {ca, pt}, R});
    S.phases.push_back({"XX(A,T) merged", {pc, at}, R});
    if (rr.post < 1) throw std::runtime_error("surgery: at least one round after the split");
    S.phases.push_back({"split", {pc, pa, pt}, rr.post});
    auto E = build_surgery(S);
    const int pz = rr.pre > 0 ? 1 : 0, px = pz + 1;
    const char bc = basis_of(in_c), bt = basis_of(in_t);
    const int fc = flip_of(in_c), ft = flip_of(in_t);
    if (rc == 'Z') {
        // Z_C(out): C's bottom row. Z_T(out) = Z_T(row 0) + Z_A(row 0) + g + a.
        std::vector<int> zc = final_row(E, 0, d - 1), zt = final_row(E, 2, 0);
        append(zt, final_row(E, 1, 0));
        for (int k = 0; k < gap; ++k) zt.push_back(E.data_bit.at({S.lat.data_qubit(d + k, d + gap), px + 1}));
        append(zt, merge_product(E, pz, 'Z'));
        E.logical_bits["Z_C"] = zc; E.logical_bits["Z_T"] = zt;
        if (bc == 'Z') E.observables.push_back({"Z_C", 'Z', zc, fc});
        if (bc == 'Z' && bt == 'Z') E.observables.push_back({"Z_T", 'Z', zt, fc ^ ft});
        if (bt == 'Z' && bc != 'Z') { std::vector<int> b = zc; append(b, zt); E.observables.push_back({"Z_C Z_T", 'Z', b, ft}); }
    } else {
        // X_T(out): T's column 0. X_C(out) = X_C(col 0) + h + f + b.
        std::vector<int> xt = final_col(E, 2, 0), xc = final_col(E, 0, 0);
        for (int k = 0; k < gap; ++k) xc.push_back(E.data_bit.at({S.lat.data_qubit(0, d + k), px}));
        append(xc, patch_face_product(E, px, 1, 'X'));
        append(xc, merge_product(E, px, 'X'));
        E.logical_bits["X_C"] = xc; E.logical_bits["X_T"] = xt;
        if (bc == 'X' && bt == 'X') E.observables.push_back({"X_C", 'X', xc, fc ^ ft});
        if (bt == 'X') E.observables.push_back({"X_T", 'X', xt, ft});
        if (bc == 'X' && bt != 'X') { std::vector<int> b = xc; append(b, xt); E.observables.push_back({"X_C X_T", 'X', b, fc}); }
    }
    if (E.observables.empty() && require_observable) throw std::runtime_error("surgery: no deterministic observable for these inputs and readout basis");
    return E;
}

// By name: op "zz", "xx" (inputs a b) or "cnot" (inputs c t; readout 0 = input basis). The decoded basis is the
// Pauli type of the observables.
inline SurgeryExperiment surgery_experiment(const std::string& op, int d, const std::string& inputs, char readout = 0, SurgeryRounds rr = {}, int gap = 1) {
    if (inputs.size() != 2) throw std::runtime_error("surgery: inputs are two characters, e.g. 00, 01, ++, +-");
    if (op == "zz") return surgery_parity(d, 'Z', inputs[0], inputs[1], rr, gap);
    if (op == "xx") return surgery_parity(d, 'X', inputs[0], inputs[1], rr, gap);
    if (op == "cnot") return surgery_cnot(d, inputs[0], inputs[1], readout, rr, true, gap);
    throw std::runtime_error("surgery: op must be zz, xx or cnot");
}
inline char surgery_decode_basis(const SurgeryExperiment& E) { return E.observables.at(0).type; }

// Process check of the CNOT with two reference qubits (noiseless tableau only: the circuit has two qubits more than the
// lattice). R_C and R_T start in |+> and are entangled with C and T right after the patches are prepared in `prep`:
// a controlled logical X (prep 'Z', X_L on column 0) or controlled logical Z followed by H on the reference (prep 'X',
// Z_L on C's bottom row and T's row 0, the rows the observables use). With the Bell pairs X_R X_L = Z_R Z_L = +1, a CNOT must map them to
//   Z_RC Z_C = +1, Z_RT Z_C Z_T = +1 (Z readout)   and   X_RC X_C X_T = +1, X_RT X_T = +1 (X readout),
// with Z_C, Z_T, X_C, X_T the corrected output logicals of surgery_cnot. Unlike fixed logical inputs this exercises
// the frame assembly with every patch logical random.
inline SurgeryExperiment surgery_cnot_reference(int d, char prep, char readout, SurgeryRounds rr = {}, int gap = 1) {
    using namespace surgery_detail;
    if ((prep != 'Z' && prep != 'X') || (readout != 'Z' && readout != 'X')) throw std::runtime_error("surgery: prep and readout must be Z or X");
    auto E = surgery_cnot(d, prep == 'Z' ? '0' : '+', prep == 'Z' ? '0' : '+', readout, rr, false, gap);
    const auto& L = E.sched.lat;
    const int rc = E.circuit.n, rt = rc + 1;
    E.circuit.n += 2;
    std::vector<Gate> ent;
    auto g1 = [&](int q, const char* nm) { Gate g; g.op = Op::U; g.q = {q}; g.u = nm[0] == 'h' ? gates::H() : gates::Z(); g.name = nm; ent.push_back(g); };
    auto cz = [&](int a, int b) { Gate g; g.op = Op::CZ; g.q = {a, b}; g.name = "cz"; ent.push_back(g); };
    for (int r : {rc, rt}) g1(r, "h");
    const auto& pc = L.patches[0]; const auto& pt = L.patches[2];
    for (int k = 0; k < d; ++k) {
        if (prep == 'Z') {   // controlled X_L = H CZ H on each qubit of column 0
            for (auto [r, q] : {std::make_pair(rc, L.data_qubit(pc.i0, pc.j0 + k)), std::make_pair(rt, L.data_qubit(pt.i0, pt.j0 + k))}) {
                g1(q, "h"); cz(r, q); g1(q, "h");
            }
        } else {
            cz(rc, L.data_qubit(pc.i0 + k, pc.j0 + d - 1));
            cz(rt, L.data_qubit(pt.i0 + k, pt.j0));
        }
    }
    if (prep == 'X') for (int r : {rc, rt}) g1(r, "h");   // CZ from |+> correlates X_R Z_L and Z_R X_L; H turns it into X_R X_L, Z_R Z_L
    E.circuit.gates.insert(E.circuit.gates.begin() + std::ptrdiff_t(E.prep_end), ent.begin(), ent.end());
    int cb = E.circuit.nclbits;
    const int brc = cb++, brt = cb++;
    for (int r : {rc, rt}) if (readout == 'X') E.circuit.h(r);
    E.circuit.measure(rc, brc); E.circuit.measure(rt, brt);
    E.reference.push_back(-1); E.reference.push_back(-1);
    const auto& lb = E.logical_bits;
    std::vector<SurgeryObservable> obs;
    if (readout == 'Z') {
        const auto& zc = lb.at("Z_C"); const auto& zt = lb.at("Z_T");
        SurgeryObservable a{"Z_RC Z_C", 'Z', zc, 0}; a.bits.push_back(brc);
        SurgeryObservable b{"Z_RT Z_C Z_T", 'Z', zc, 0}; append(b.bits, zt); b.bits.push_back(brt);
        obs = {a, b};
    } else {
        const auto& xc = lb.at("X_C"); const auto& xt = lb.at("X_T");
        SurgeryObservable a{"X_RC X_C X_T", 'X', xc, 0}; append(a.bits, xt); a.bits.push_back(brc);
        SurgeryObservable b{"X_RT X_T", 'X', xt, 0}; b.bits.push_back(brt);
        obs = {a, b};
    }
    E.observables = obs;
    E.sched.name = "CNOT d=" + std::to_string(d) + " reference qubits, " + std::string(1, prep) + "-basis patches, " + std::string(1, readout) + " readout" +
                   (gap > 1 ? ", strips " + std::to_string(gap) : "");
    return E;
}

// A single patch: R rounds of memory in one basis (the surgery engine's memory experiment, for cross-checks).
inline SurgeryExperiment surgery_memory(int d, int rounds, char basis) {
    SurgerySchedule S;
    S.lat = make_surgery_lattice(d, {{"A", 0, 0}}, {});
    S.name = std::string("memory-") + basis + " d=" + std::to_string(d);
    S.init_basis = {basis}; S.init_flip = {0}; S.final_basis = {basis};
    S.phases.push_back({"memory", {S.lat.patch_region(0)}, rounds});
    auto E = build_surgery(S);
    E.observables.push_back({std::string(1, basis) + "_A", basis, basis == 'Z' ? surgery_detail::final_row(E, 0, 0) : surgery_detail::final_col(E, 0, 0), 0});
    return E;
}

// ================================================================== noiseless check: stabiliser tableau
// Aaronson-Gottesman tableau (bit-packed rows): reset, H, X, Z, CZ, Z-basis measurement. Simulates the logical circuit
// (before compilation) with random outcomes drawn from `seed`.
class StabilizerTableau {
public:
    explicit StabilizerTableau(int n, std::uint64_t seed) : n_(n), W_((std::size_t(n) + 63) / 64), rng_(seed) {
        x_.assign(std::size_t(2 * n + 1) * W_, 0); z_.assign(std::size_t(2 * n + 1) * W_, 0); r_.assign(std::size_t(2 * n + 1), 0);
        for (int i = 0; i < n; ++i) { setx(i, i, 1); setz(n + i, i, 1); }
    }
    void h(int q) { for (int i = 0; i < 2 * n_; ++i) { const int a = gx(i, q), b = gz(i, q); r_[std::size_t(i)] ^= std::uint8_t(a & b); setx(i, q, b); setz(i, q, a); } }
    void x(int q) { for (int i = 0; i < 2 * n_; ++i) r_[std::size_t(i)] ^= std::uint8_t(gz(i, q)); }
    void z(int q) { for (int i = 0; i < 2 * n_; ++i) r_[std::size_t(i)] ^= std::uint8_t(gx(i, q)); }
    void cz(int a, int b) {
        for (int i = 0; i < 2 * n_; ++i) {
            const int xa = gx(i, a), xb = gx(i, b), za = gz(i, a), zb = gz(i, b);
            r_[std::size_t(i)] ^= std::uint8_t(xa & xb & (za ^ zb));
            setz(i, a, za ^ xb); setz(i, b, zb ^ xa);
        }
    }
    int measure(int q, bool* random = nullptr) {
        int p = -1;
        for (int i = n_; i < 2 * n_; ++i) if (gx(i, q)) { p = i; break; }
        if (p >= 0) {
            if (random) *random = true;
            for (int i = 0; i < 2 * n_; ++i) if (i != p && gx(i, q)) rowsum(i, p);
            copy_row(p - n_, p);
            for (std::size_t w = 0; w < W_; ++w) { x_[std::size_t(p) * W_ + w] = 0; z_[std::size_t(p) * W_ + w] = 0; }
            setz(p, q, 1);
            const int out = int(rng_.next() & 1);
            r_[std::size_t(p)] = std::uint8_t(out);
            return out;
        }
        if (random) *random = false;
        const int s = 2 * n_;
        for (std::size_t w = 0; w < W_; ++w) { x_[std::size_t(s) * W_ + w] = 0; z_[std::size_t(s) * W_ + w] = 0; }
        r_[std::size_t(s)] = 0;
        for (int i = 0; i < n_; ++i) if (gx(i, q)) rowsum(s, i + n_);
        return r_[std::size_t(s)];
    }
    void reset(int q) { if (measure(q)) x(q); }

private:
    int n_; std::size_t W_; Xoshiro256 rng_;
    std::vector<std::uint64_t> x_, z_; std::vector<std::uint8_t> r_;
    int gx(int i, int q) const { return int((x_[std::size_t(i) * W_ + std::size_t(q) / 64] >> (q % 64)) & 1); }
    int gz(int i, int q) const { return int((z_[std::size_t(i) * W_ + std::size_t(q) / 64] >> (q % 64)) & 1); }
    void setx(int i, int q, int v) { auto& w = x_[std::size_t(i) * W_ + std::size_t(q) / 64]; w = (w & ~(1ULL << (q % 64))) | (std::uint64_t(v) << (q % 64)); }
    void setz(int i, int q, int v) { auto& w = z_[std::size_t(i) * W_ + std::size_t(q) / 64]; w = (w & ~(1ULL << (q % 64))) | (std::uint64_t(v) << (q % 64)); }
    void copy_row(int dst, int src) {
        for (std::size_t w = 0; w < W_; ++w) { x_[std::size_t(dst) * W_ + w] = x_[std::size_t(src) * W_ + w]; z_[std::size_t(dst) * W_ + w] = z_[std::size_t(src) * W_ + w]; }
        r_[std::size_t(dst)] = r_[std::size_t(src)];
    }
    // row h <- row i * row h, with the phase of the Pauli product (exponent of i, mod 4)
    void rowsum(int h, int i) {
        int e = 2 * r_[std::size_t(h)] + 2 * r_[std::size_t(i)];
        for (std::size_t w = 0; w < W_; ++w) {
            const std::uint64_t x1 = x_[std::size_t(i) * W_ + w], z1 = z_[std::size_t(i) * W_ + w];
            const std::uint64_t x2 = x_[std::size_t(h) * W_ + w], z2 = z_[std::size_t(h) * W_ + w];
            // g(x1,z1,x2,z2) = +1 / -1 contributions (Aaronson-Gottesman)
            const std::uint64_t plus = (x1 & z1 & z2 & ~x2) | (x1 & ~z1 & x2 & z2) | (~x1 & z1 & x2 & ~z2);
            const std::uint64_t minus = (x1 & z1 & x2 & ~z2) | (x1 & ~z1 & ~x2 & z2) | (~x1 & z1 & x2 & z2);
            e += __builtin_popcountll(plus) - __builtin_popcountll(minus);
            x_[std::size_t(h) * W_ + w] = x1 ^ x2; z_[std::size_t(h) * W_ + w] = z1 ^ z2;
        }
        r_[std::size_t(h)] = std::uint8_t((((e % 4) + 4) % 4) / 2);
    }
};

// One noiseless run of a circuit (ops reset, h, x, z, cz, measure): classical bits, and which were random.
inline std::vector<int> tableau_records(const Circuit& C, std::uint64_t seed, std::vector<char>* random = nullptr) {
    check_circuit(C);
    StabilizerTableau T(C.n, seed);
    std::vector<int> bits(std::size_t(std::max(C.nclbits, 1)), 0);
    if (random) random->assign(bits.size(), 0);
    for (const auto& g : C.gates) {
        switch (g.op) {
        case Op::RESET: T.reset(g.q[0]); break;
        case Op::CZ: T.cz(g.q[0], g.q[1]); break;
        case Op::MEASURE: { bool rnd = false; bits[std::size_t(g.cbit)] = T.measure(g.q[0], &rnd); if (random) (*random)[std::size_t(g.cbit)] = rnd; break; }
        case Op::U:
            if (g.name == "h") T.h(g.q[0]);
            else if (g.name == "x") T.x(g.q[0]);
            else if (g.name == "z") T.z(g.q[0]);
            else throw std::runtime_error("tableau: unsupported gate " + g.name);
            break;
        default: throw std::runtime_error("tableau: unsupported op");
        }
    }
    return bits;
}

struct SurgeryCheck {
    int samples{0}, fired{0}, wrong_observables{0}, wrong_reference{0}, random_reference{0};
    std::vector<int> observable_values;   // last sample
};
// Noiseless verification on `samples` random measurement branches: detectors (both types) never fire, observables
// take their expected values, and bits marked deterministic in the reference are deterministic with that value.
inline SurgeryCheck check_surgery_noiseless(const SurgeryExperiment& E, int samples = 4, std::uint64_t seed = 1) {
    SurgeryCheck c; c.samples = samples;
    for (int s = 0; s < samples; ++s) {
        std::vector<char> rnd;
        const auto bits = tableau_records(E.circuit, frame_shot_seed(seed, std::uint64_t(s)), &rnd);
        for (const auto& det : E.detectors) { int v = 0; for (int b : det) v ^= bits[std::size_t(b)]; c.fired += v; }
        c.observable_values.clear();
        for (const auto& o : E.observables) {
            int v = 0; for (int b : o.bits) v ^= bits[std::size_t(b)];
            c.observable_values.push_back(v);
            if (v != o.expected) ++c.wrong_observables;
        }
        for (std::size_t b = 0; b < E.reference.size(); ++b) {
            if (E.reference[b] < 0) continue;
            if (rnd[b]) ++c.random_reference;
            else if (bits[b] != E.reference[b]) ++c.wrong_reference;
        }
    }
    return c;
}

// ================================================================== chip
// A chip for the lattice: qubit sites and couplers as generate() lays out a surface-code chip (same frequency plan by
// site colour, same 45-degree placement, couplers in CZ order per face), inverse design, then the physics of the named
// design: "alpha1_v11" (Alpha-1 v1.1) or "beta1" (Beta-1). The readout plan is Beta-1's (at most 9 resonators per
// feedline, plan_readout) for both: Alpha-1's three feedlines do not scale to a multi-patch chip.
// For a single patch with "beta1" the result equals beta1(d) qubit for qubit (tested).
inline ChipDesign surgery_chip(const SurgeryLattice& L, const std::string& preset) {
    ChipDesign D0;
    if (preset == "beta1") D0 = beta1(L.d);
    else if (preset == "alpha1_v11") D0 = alpha1_v11(L.d);
    else throw std::runtime_error("surgery_chip: preset must be alpha1_v11 or beta1");
    GenSpec s = surface_spec(L.d);
    s.architecture = "tunable-coupler-cz"; s.g = 0.004; s.kappa_MHz = 4.0; s.chi_MHz = 4.0; s.purcell_filter = 100;   // alpha1_with_coupling
    ChipDesign G;
    G.architecture = s.architecture; G.Q_dielectric = s.Q; G.flux_noise_uPhi0 = s.flux_noise_uPhi0;
    const int n = L.n_qubits();
    G.qubits.resize(std::size_t(n));
    std::vector<double> ftarget(std::size_t(n), 0.0);
    int xmin = 1 << 30, ymax = -(1 << 30);
    for (const auto& st : L.sites) { xmin = std::min(xmin, st.x); ymax = std::max(ymax, st.y); }
    const bool single = L.patches.size() == 1 && L.all_regions.size() == 1;
    for (int k = 0; k < n; ++k) {
        const auto& st = L.sites[std::size_t(k)];
        auto& q = G.qubits[std::size_t(k)];
        q.id = k;
        q.role = st.data ? "data" : (st.type == 'X' ? "measure-X" : "measure-Z");
        const int x = st.x - (single ? 0 : xmin), y = st.y;
        q.x_um = (x + y) * s.pitch_um / 2;
        q.y_um = (y - x + 2 * (single ? L.d : std::max(L.d, (ymax + 1) / 2))) * s.pitch_um / 2;
        ftarget[std::size_t(k)] = (st.data ? s.f_lo : s.f_hi) + (s.plan == 2 ? 0.0 : (st.color - 1.5) * s.stagger);
    }
    // couplers: every face of every region to its data (first time a pair appears), faces in qubit order
    std::set<std::pair<int, int>> seen;
    std::map<int, std::vector<int>> by_face;
    for (const auto& R : L.all_regions) for (const auto& f : region_faces(R, L.at)) {
        auto& v = by_face[f.qubit];
        for (int q : f.support) if (std::find(v.begin(), v.end(), q) == v.end()) v.push_back(q);
    }
    for (auto& [fq, v] : by_face) {
        // CZ order of the full (weight-4) face: NW NE SW SE for X, NW SW NE SE for Z
        const auto& st = L.sites[std::size_t(fq)];
        auto rank = [&](int q) {
            const auto& d = L.sites[std::size_t(q)];
            const int k = (d.x < st.x ? 0 : 1) + (d.y < st.y ? 0 : 2);   // NW 0, NE 1, SW 2, SE 3
            return st.type == 'X' ? k : (k == 1 ? 2 : (k == 2 ? 1 : k));
        };
        std::sort(v.begin(), v.end(), [&](int a, int b) { return rank(a) < rank(b); });
        for (int q : v) G.couplings.push_back({fq, q, 1.0});
    }
    // readout plan of generate(): bands with s.feedlines, then tune_readout (as the preset's generate() call does)
    {
        const int F = std::max(1, s.feedlines);
        std::vector<int> order(static_cast<std::size_t>(n));
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            const auto& qa = G.qubits[std::size_t(a)]; const auto& qb = G.qubits[std::size_t(b)];
            return qa.y_um < qb.y_um || (qa.y_um == qb.y_um && qa.x_um < qb.x_um);
        });
        const int per = (n + F - 1) / F;
        for (int k = 0; k < n; ++k) {
            auto& q = G.qubits[std::size_t(order[std::size_t(k)])];
            q.feedline = k / per;
            q.ro.f_GHz = s.ro_f0 + s.ro_step * (k % per);
        }
    }
    inverse_design(G, ftarget, s.alpha, s.g);
    tune_readout(G, s.kappa_MHz, s.chi_MHz, s.purcell_filter);
    ChipDesign D = D0;
    D.qubits = G.qubits; D.couplings = G.couplings;
    plan_readout(D, 9);
    if (preset == "beta1") tune_readout(D, 8.0, 8.0, 1000);
    else tune_readout(D, 4.0, 4.0, 100);
    D.surface_d = single ? L.d : 0;
    std::string pn = preset == "beta1" ? "Beta-1" : "Alpha-1 v1.1";
    D.name = pn + " physics, " + std::to_string(L.patches.size()) + " patch" + (L.patches.size() > 1 ? "es" : "") + " d=" + std::to_string(L.d) +
             " (" + std::to_string(n) + " qubits)";
    return D;
}

// ================================================================== timing of the qubits that join at a merge
// ahead_*: the longest time by which a joining qubit is prepared (its reset has ended) before the rest of its region
// has finished the previous phase, in compile()'s ASAP schedule and after retime_joining; moved: ops it delayed;
// duration_asap_ns: the length of the ASAP schedule (the program after retime_joining is Compiled::duration_ns).
struct SurgeryTiming { int joining{0}, moved{0}; double ahead_asap_ns{0}, ahead_ns{0}, duration_asap_ns{0}; };

namespace surgery_detail {
// compile()'s per-qubit ASAP schedule again, in program order, with a release time per op (no op starts before it):
// an op starts when all its qubits are free and its release time has come; a virtual RZ sits at the start of its
// qubit's next op. With every release time at or before the op's ASAP start this reproduces P exactly. Returns the
// number of physical ops that start later than before.
inline int asap_with_release(std::vector<ScheduledOp>& P, const std::vector<double>& release, std::size_t n_qubits) {
    if (release.size() != P.size()) throw std::runtime_error("asap_with_release: one release time per op");
    int moved = 0;
    std::vector<double> ready(n_qubits, 0.0);
    std::vector<std::vector<std::size_t>> rz(n_qubits);              // virtual RZs waiting for their qubit's next op
    for (std::size_t i = 0; i < P.size(); ++i) {
        auto& o = P[i];
        for (int q : o.g.q) if (q < 0 || std::size_t(q) >= n_qubits) throw std::runtime_error("asap_with_release: op outside the program");
        if (o.g.op == Op::RZ) { rz[std::size_t(o.g.q[0])].push_back(i); continue; }
        double start = release[i];
        for (int q : o.g.q) start = std::max(start, ready[std::size_t(q)]);
        if (start > o.start) { const double dur = o.end - o.start; o.start = start; o.end = start + dur; ++moved; }
        for (int q : o.g.q) {
            for (std::size_t r : rz[std::size_t(q)]) P[r].start = P[r].end = o.start;
            rz[std::size_t(q)].clear();
            ready[std::size_t(q)] = o.end;
        }
    }
    for (std::size_t q = 0; q < n_qubits; ++q) for (std::size_t r : rz[q]) P[r].start = P[r].end = ready[q];
    return moved;
}

// Just-in-time preparation (SurgerySchedule::just_in_time), applied to compile()'s ASAP schedule through
// CompileOptions::retime. In the ASAP schedule every qubit starts as soon as it is free, so a qubit that joins at a
// merge is reset when the program starts, runs whatever ops it can with other qubits that are free (strip qubits
// with each other, seam faces with patch data between their CZs) and then waits, prepared, until the patches have
// finished the phases before the merge: one round for two patches (about 0.8 us with Beta-1 physics), the ZZ merge as
// well for the CNOT's A-T region. Here each joining qubit's reset is released only when the other qubits of its new
// region (patch data and faces, the region's own faces that carry on) have finished every op before the phase
// boundary, so that it ends just as they finish, and the program is then scheduled as soon as possible again, in
// program order, from those release times. Ops that the releases do not delay keep their times exactly; nothing
// moves earlier; the order of ops on each qubit is kept. move = false only measures how far ahead the qubits are.
inline SurgeryTiming retime_joining(std::vector<ScheduledOp>& P, const SurgeryExperiment& E, bool move) {
    SurgeryTiming T; T.joining = int(E.joining.size());
    const auto& L = E.sched.lat;
    const std::size_t nq = std::size_t(E.circuit.n), none = std::numeric_limits<std::size_t>::max();
    // the index in P of each joining reset
    std::vector<std::vector<std::pair<int, std::size_t>>> want(nq);   // per qubit: (reset ordinal, join index)
    for (std::size_t j = 0; j < E.joining.size(); ++j) {
        const int q = E.joining[j].qubit;
        if (q < 0 || std::size_t(q) >= nq) throw std::runtime_error("surgery: joining qubit outside the program");
        want[std::size_t(q)].push_back({E.joining[j].reset, j});
    }
    std::vector<std::size_t> at(E.joining.size(), none);
    {
        std::vector<int> nres(nq, 0);
        for (std::size_t i = 0; i < P.size(); ++i) {
            for (int q : P[i].g.q) if (q < 0 || std::size_t(q) >= nq) throw std::runtime_error("surgery: compiled op outside the lattice");
            if (P[i].g.op != Op::RESET) continue;
            const std::size_t q = std::size_t(P[i].g.q[0]);
            const int k = nres[q]++;
            for (auto [r, j] : want[q]) if (r == k) at[j] = i;
        }
    }
    for (std::size_t a : at) if (a == none) throw std::runtime_error("surgery: joining reset not found in the compiled program");
    // the qubits that join together: one group per (phase, region), with the region's other qubits and the boundary
    struct Group { std::size_t b; std::vector<std::size_t> js; std::vector<char> other; };
    std::vector<Group> gs;
    {
        std::map<std::pair<int, int>, std::vector<std::size_t>> group;    // (phase, region) -> join indices
        for (std::size_t j = 0; j < E.joining.size(); ++j) group[{E.joining[j].phase, E.joining[j].region}].push_back(j);
        for (const auto& [key, js] : group) {
            if (key.first < 0 || key.first >= int(E.sched.phases.size()) || key.second < 0 || key.second >= int(E.sched.phases[std::size_t(key.first)].regions.size()))
                throw std::runtime_error("surgery: joining qubit without a region");
            const auto& R = E.sched.phases[std::size_t(key.first)].regions[std::size_t(key.second)];
            Group g{none, js, std::vector<char>(nq, 0)};
            std::vector<char> joins(nq, 0);
            for (std::size_t j : js) { joins[std::size_t(E.joining[j].qubit)] = 1; g.b = std::min(g.b, at[j]); }   // b: the first joining reset
            for (int jj = R.j0; jj < R.j0 + R.h; ++jj)
                for (int ii = R.i0; ii < R.i0 + R.w; ++ii) { const int q = L.data_qubit(ii, jj); if (q >= 0 && !joins[std::size_t(q)]) g.other[std::size_t(q)] = 1; }
            for (const auto& f : region_faces(R, L.at)) if (f.qubit >= 0 && !joins[std::size_t(f.qubit)]) g.other[std::size_t(f.qubit)] = 1;
            gs.push_back(std::move(g));
        }
    }
    std::sort(gs.begin(), gs.end(), [](const Group& x, const Group& y) { return x.b < y.b; });
    // when the region's other qubits have finished every op before the boundary, in schedule S
    auto done_in = [&](const std::vector<ScheduledOp>& S, const Group& g) {
        double done = 0;
        for (std::size_t i = 0; i < g.b; ++i) {
            bool mine = false;
            for (int q : S[i].g.q) mine = mine || g.other[std::size_t(q)];
            if (mine) done = std::max(done, S[i].end);
        }
        return done;
    };
    // release time of each joining reset: its region is done. Groups are taken in program order, each against the
    // schedule as retimed for the groups before it, because their releases can delay what its region finishes before
    // its own boundary (the CNOT's A-T region waits for the ZZ merge of C and A). A release only delays ops after it in
    // program order, so a later group leaves the earlier ones as they are.
    const std::vector<ScheduledOp> asap = P;
    for (const auto& o : asap) T.duration_asap_ns = std::max(T.duration_asap_ns, o.end);
    std::vector<double> release(P.size(), 0.0);
    for (const auto& g : gs) {
        const double done_asap = done_in(asap, g), done = move ? done_in(P, g) : done_asap;
        for (std::size_t j : g.js) {
            const auto& o = asap[at[j]];
            release[at[j]] = done - (o.end - o.start);
            T.ahead_asap_ns = std::max(T.ahead_asap_ns, done_asap - o.end);
        }
        if (move) { P = asap; T.moved = asap_with_release(P, release, nq); }
    }
    // how far ahead they are in the schedule as it now stands
    for (const auto& g : gs) {
        const double done = done_in(P, g);
        for (std::size_t j : g.js) T.ahead_ns = std::max(T.ahead_ns, done - P[at[j]].end);
    }
    return T;
}
} // namespace surgery_detail

// ================================================================== decoding setup and frame Monte Carlo
// One fault mechanism seen by every decoder of a setup: the decoded detectors it flips, the decoded observables it
// flips (bit k: observable k of SurgerySetup::obs) and, when asked for, the detectors of the other Pauli type.
struct SurgeryFault {
    std::vector<int> dets, other;
    std::uint8_t mask{0};
    double p{0};
    int moment{0};
    std::string what;
    int channel{-1};   // as in FaultSignature
};

// Joint detector error model: one edge per pair of decoded detectors (b = -1: the boundary), with the total probability
// of the mechanisms that flip exactly that pair and the observable mask of the most likely class among them.
struct JointEdge { int a, b; std::uint8_t obs; double p; };
struct JointDEM {
    int n_det{0};
    std::vector<JointEdge> edges;
    int hyperedge_faults{0};          // mechanisms flipping > 2 decoded detectors (not in the graph, as in build_dem)
    double hyperedge_p{0};
    int undetectable_logical{0};      // mechanisms flipping an observable and no decoded detector
    int mixed_edges{0};               // edges whose mechanisms do not all flip the same observables
    double minority_p{0};             // summed probability of the mechanisms whose mask is not their edge's mask
};

inline JointDEM build_joint_dem(const std::vector<SurgeryFault>& faults, int n_det) {
    JointDEM M; M.n_det = n_det;
    std::map<std::pair<int, int>, std::map<int, double>> acc;   // (a, b) -> mask -> probability (odd number of them firing)
    for (const auto& f : faults) {
        if (f.dets.empty()) { if (f.mask) ++M.undetectable_logical; continue; }
        if (f.dets.size() > 2) { ++M.hyperedge_faults; M.hyperedge_p += f.p; continue; }
        double& p = acc[{f.dets[0], f.dets.size() == 2 ? f.dets[1] : -1}][int(f.mask)];
        p = p * (1 - f.p) + f.p * (1 - p);
    }
    for (const auto& [k, by_mask] : acc) {
        double tot = 0, best = -1; int mask = 0;
        for (const auto& [m, p] : by_mask) {            // ascending mask: ties keep the smaller one
            tot = tot * (1 - p) + p * (1 - tot);
            if (p > best) { best = p; mask = m; }
        }
        if (by_mask.size() > 1) { ++M.mixed_edges; for (const auto& [m, p] : by_mask) if (m != mask) M.minority_p += p; }
        M.edges.push_back({k.first, k.second, std::uint8_t(mask), tot});
    }
    return M;
}

// Per edge of one decoder graph, the edges of another that share fault mechanisms with it, as (edge, weight factor given
// that the row's edge fired). A row is sorted likeliest first: by p(both edges fired), then by edge index.
using CorrelationTable = std::vector<std::vector<std::pair<int, double>>>;
inline int correlation_pairs(const CorrelationTable& t) { std::size_t n = 0; for (const auto& row : t) n += row.size(); return int(n); }

struct SurgerySetup {
    SurgeryExperiment exp;
    char basis{'Z'};                          // detectors and observables of this type are decoded
    MemoryExperiment view;                    // circuit + decoded detectors (for build_frame_program / enumerate_faults)
    std::vector<int> obs;                     // indices into exp.observables that are decoded
    Compiled prog;
    FrameProgram frame;
    std::vector<DetectorErrorModel> dem;      // one per decoded observable (same detectors, its own observable flags)
    std::vector<std::unique_ptr<MatchingDecoder>> decoder;
    std::vector<char> is_data;
    std::size_t n_faults{0};
    SurgeryTiming timing;                     // how far ahead the joining qubits are prepared (just in time unless switched off)
    // joint decoding: one graph for all decoded observables, edges carrying an observable mask
    JointDEM jdem;
    std::unique_ptr<MatchingDecoder> joint;   // decode() returns the mask; DecodeMethod::UnionFind for joint union-find
    // correlated (two-pass) decoding (decode_correlated), built by prepare_surgery(..., correlated = true): the
    // detectors of the other Pauli type, a union-find decoder on their graph, and for each of its edges the edges of
    // joint->union_find() that share mechanisms with it. Two tables, for the two ways of weighing the edges of a row
    // (HintWeights): each on its own, or against the likeliest of the row
    std::vector<std::vector<int>> other_detectors;
    std::unique_ptr<UnionFindDecoder> other_uf;
    CorrelationTable correlated, correlated_relative;
    int correlated_pairs{0};                  // (other edge, joint edge) pairs with a lowered weight in `correlated`
    double correlated_p{0};                   // summed probability of the mechanisms behind them
    // the same pairs read the other way, for more than two passes (CorrelatedOptions::passes): for each edge of
    // joint->union_find(), the edges of other_uf that share mechanisms with it
    CorrelationTable correlated_back, correlated_back_relative;
    int correlated_back_pairs{0};
    // mechanisms that flip more than two detectors of the other type: left out of its graph and of the tables, though
    // they fire its detectors (the decoded graph's counterpart is JointDEM::hyperedge_p)
    int other_hyperedge_faults{0};
    double other_hyperedge_p{0};
};

// Every single-fault mechanism with its decoded detectors and observable mask; with_other: also its detectors of the
// other Pauli type (indices into M.other_detectors, which is filled here). One enumeration: the observables and the
// other-type detectors are appended to the detector list as extra detectors, then split off again.
inline std::vector<SurgeryFault> surgery_faults(SurgerySetup& M, bool with_other = false) {
    MemoryExperiment ext = M.view;
    const int nd = int(M.view.detectors.size()), no = int(M.obs.size());
    if (no > 8) throw std::runtime_error("surgery: at most 8 decoded observables");
    for (int k : M.obs) ext.detectors.push_back(M.exp.observables[std::size_t(k)].bits);
    if (with_other) {
        M.other_detectors.clear();
        for (std::size_t k = 0; k < M.exp.detectors.size(); ++k) if (M.exp.detector_type[k] != M.basis) M.other_detectors.push_back(M.exp.detectors[k]);
        for (const auto& dt : M.other_detectors) ext.detectors.push_back(dt);
    }
    auto faults = enumerate_faults(M.frame, ext);
    M.n_faults = faults.size();
    std::vector<SurgeryFault> out(faults.size());
    for (std::size_t i = 0; i < faults.size(); ++i) {
        auto& f = faults[i];
        SurgeryFault& s = out[i];
        s.p = f.p; s.moment = f.moment; s.what = std::move(f.what); s.channel = f.channel;
        for (int dt : f.dets) {
            if (dt < nd) s.dets.push_back(dt);
            else if (dt < nd + no) s.mask = std::uint8_t(s.mask | (1u << (dt - nd)));
            else s.other.push_back(dt - nd - no);
        }
    }
    return out;
}

// Single-fault signatures of one decoded observable, or of each (decoded detectors only), from one enumeration.
inline std::vector<FaultSignature> surgery_fault_signatures_of(const std::vector<SurgeryFault>& faults, std::size_t o) {
    std::vector<FaultSignature> out;
    out.reserve(faults.size());
    for (const auto& f : faults) {
        FaultSignature s; s.p = f.p; s.moment = f.moment; s.obs = (f.mask >> o) & 1; s.what = f.what; s.dets = f.dets; s.channel = f.channel;
        out.push_back(std::move(s));
    }
    return out;
}
inline std::vector<std::vector<FaultSignature>> surgery_fault_signatures(const std::vector<SurgeryFault>& faults, std::size_t n_obs) {
    std::vector<std::vector<FaultSignature>> out(n_obs);
    for (std::size_t o = 0; o < n_obs; ++o) out[o] = surgery_fault_signatures_of(faults, o);
    return out;
}
inline std::vector<std::vector<FaultSignature>> surgery_fault_signatures(SurgerySetup& M) {
    return surgery_fault_signatures(surgery_faults(M), M.obs.size());
}

namespace surgery_detail {
// Correlations between the two detector types for two-pass decoding. A mechanism that flips one or two detectors of
// each type (a Y error on a data qubit, most two-qubit errors of a CZ) is an edge e of the decoded graph and an edge o
// of the other graph at once. If o is in the other graph's correction, e has fired with probability about
// p(e and o) / p(o) instead of p(e); its weight is lowered to match (never raised). The table is also built the other
// way round (correlated_back): if e is in the joint graph's correction, o has fired with probability about
// p(e and o) / p(e).
// Weights. With c = p(e and o) / p(o), an edge weighed on its own gets log((1 - c) / c), as if it fired independently of
// the rest of its row. But the edges of a row are alternatives, and only one of them fired. With relative weights the
// likeliest edge of the row (c_max) keeps the weight it has on its own, and any other edge costs log(c_max / c) more, the
// logarithm of how much less likely it is. For c_max < 1/2 that makes log((1 - c_max) / c): every edge of the row is
// charged against the same event, that the likeliest one did not fire. An edge that is at least as likely as not costs
// nothing (an erasure), since the decoders take no negative weights. A weight is kept only where it is below the edge's
// own.
// A row lists its edges likeliest first. Within a row the condition is the same edge, so the order is that of
// p(e and o); it is not that of the factors, which also depend on each edge's own weight. The probabilities are compared
// in single precision, so that sums of the same terms taken in another order still tie; ties go to the lower edge index.
inline void build_correlations(SurgerySetup& M, const std::vector<SurgeryFault>& faults) {
    const int n_other = int(M.other_detectors.size());
    struct OE { int a, b; std::uint8_t obs; double p; };
    std::map<std::pair<int, int>, double> po, pe;                     // other edge, decoded edge -> probability
    std::map<std::pair<std::pair<int, int>, std::pair<int, int>>, double> pj;   // (other edge, decoded edge) -> joint probability
    auto key = [](const std::vector<int>& d) { return std::make_pair(d[0], d.size() == 2 ? d[1] : -1); };
    M.other_hyperedge_faults = 0; M.other_hyperedge_p = 0;
    for (const auto& f : faults) {
        if (f.other.size() > 2) { ++M.other_hyperedge_faults; M.other_hyperedge_p += f.p; }
        const bool other_edge = !f.other.empty() && f.other.size() <= 2, decoded_edge = !f.dets.empty() && f.dets.size() <= 2;
        if (other_edge) { double& p = po[key(f.other)]; p = p * (1 - f.p) + f.p * (1 - p); }
        if (decoded_edge) { double& p = pe[key(f.dets)]; p = p * (1 - f.p) + f.p * (1 - p); }
        if (other_edge && decoded_edge) pj[{key(f.other), key(f.dets)}] += f.p;
    }
    std::vector<OE> oe;
    for (const auto& [k, p] : po) oe.push_back({k.first, k.second, 0, p});
    M.other_uf = std::make_unique<UnionFindDecoder>(n_other, oe);
    const auto& J = M.joint->union_find();
    struct Entry { double p, c, w0; int edge; };   // p(both edges fired), p(this edge | the row's edge), this edge's own weight
    auto on_its_own = [](double c) { const double q = std::clamp(c, 1e-15, 0.5 - 1e-12); return std::log((1 - q) / q); };   // c >= 1/2: 4e-12, an erasure
    std::vector<std::vector<Entry>> forward(M.other_uf->edge.size()), back(J.edge.size());
    M.correlated_pairs = 0; M.correlated_p = 0; M.correlated_back_pairs = 0;
    for (const auto& [k, p] : pj) {
        const int o = M.other_uf->edge_index(k.first.first, k.first.second), e = J.edge_index(k.second.first, k.second.second);
        if (o < 0 || e < 0) continue;
        const Entry f{p, p / std::max(po.at(k.first), 1e-300), J.edge[std::size_t(e)].w, e}, r{p, p / std::max(pe.at(k.second), 1e-300), M.other_uf->edge[std::size_t(o)].w, o};
        forward[std::size_t(o)].push_back(f); back[std::size_t(e)].push_back(r);
        if (on_its_own(f.c) < f.w0) { ++M.correlated_pairs; M.correlated_p += p; }
        if (on_its_own(r.c) < r.w0) ++M.correlated_back_pairs;
    }
    auto fill = [&](std::vector<std::vector<Entry>>& rows, CorrelationTable& own, CorrelationTable& relative) {
        own.assign(rows.size(), {}); relative.assign(rows.size(), {});
        for (std::size_t k = 0; k < rows.size(); ++k) {
            auto& row = rows[k];
            std::sort(row.begin(), row.end(), [](const Entry& x, const Entry& y) { return float(x.p) != float(y.p) ? float(x.p) > float(y.p) : x.edge < y.edge; });
            double top = 1e-300;
            for (const Entry& t : row) top = std::max(top, t.c);
            const double w_top = on_its_own(top);
            for (const Entry& t : row) {
                const double w = on_its_own(t.c), r = w_top + std::log(top / std::max(t.c, 1e-300));
                if (w < t.w0) own[k].push_back({t.edge, w / t.w0});
                if (r < t.w0) relative[k].push_back({t.edge, r / t.w0});
            }
        }
    };
    fill(forward, M.correlated, M.correlated_relative);
    fill(back, M.correlated_back, M.correlated_back_relative);
}
} // namespace surgery_detail

// correlated = true also builds the tables of the two-pass decoders (SurgeryDecoder::Correlated and CorrelatedUF).
inline SurgerySetup prepare_surgery(const ChipDesign& D, const ChipReport& R, const NoiseModel& nm, const SurgeryExperiment& E, char basis,
                                    bool correlated = false) {
    SurgerySetup M;
    M.exp = E; M.basis = basis;
    M.view.circuit = E.circuit; M.view.reference = E.reference; M.view.rounds = E.total_rounds; M.view.d = E.sched.lat.d; M.view.basis = basis;
    for (std::size_t k = 0; k < E.detectors.size(); ++k)
        if (E.detector_type[k] == basis) {
            M.view.detectors.push_back(E.detectors[k]); M.view.detector_label.push_back(E.detector_label[k]); M.view.detector_round.push_back(E.detector_round[k]);
        }
    for (std::size_t k = 0; k < E.observables.size(); ++k) if (E.observables[k].type == basis) M.obs.push_back(int(k));
    if (M.obs.empty()) throw std::runtime_error("prepare_surgery: no observable of the decoded type");
    if (int(D.qubits.size()) != E.circuit.n) throw std::runtime_error("prepare_surgery: chip does not match the lattice");
    CompileOptions co; co.layout = "trivial";
    if (!E.joining.empty())
        co.retime = [&](std::vector<ScheduledOp>& P) { M.timing = surgery_detail::retime_joining(P, E, E.sched.just_in_time); };
    M.prog = compile(E.circuit, chip_graph(D, R), co);
    if (M.prog.n_swaps) throw std::runtime_error("surgery circuit needed SWAPs: couplers do not match the lattice");
    std::map<int, std::vector<int>> partners;
    if (nm.leakage && nm.dqlr) {   // data-qubit leakage removal: pair each data qubit with an adjacent face (least loaded)
        std::map<int, int> load;
        for (int q = 0; q < E.circuit.n; ++q) {
            if (!E.sched.lat.sites[std::size_t(q)].data) continue;
            int best = -1;
            for (const auto& c : D.couplings) {
                const int other = c.a == q ? c.b : (c.b == q ? c.a : -1);
                if (other >= 0 && (best < 0 || load[other] < load[best])) best = other;
            }
            if (best >= 0) { ++load[best]; partners[D.index_of(best)].push_back(D.index_of(q)); }
        }
    }
    M.frame = build_frame_program(M.prog, nm, true, E.reference, partners);
    {
        const auto sim = sim_index(M.prog);
        M.is_data.assign(std::size_t(M.frame.n), 0);
        for (int q = 0; q < E.circuit.n; ++q)
            if (E.sched.lat.sites[std::size_t(q)].data) { const int s = sim[std::size_t(D.index_of(q))]; if (s >= 0) M.is_data[std::size_t(s)] = 1; }
    }
    const auto faults = surgery_faults(M, correlated);
    for (std::size_t o = 0; o < M.obs.size(); ++o) {
        M.dem.push_back(build_dem(surgery_fault_signatures_of(faults, o), int(M.view.detectors.size())));
        // an observable that a single fault can flip without any decoded detector is mis-typed or mis-assembled
        if (M.dem.back().undetectable_logical > 0)
            throw std::runtime_error("prepare_surgery: observable " + E.observables[std::size_t(M.obs[o])].name + " has " +
                                     std::to_string(M.dem.back().undetectable_logical) + " undetectable single-fault flips with " +
                                     std::string(1, basis) + "-type detectors");
        M.decoder.push_back(std::make_unique<MatchingDecoder>(M.dem.back()));
    }
    M.jdem = build_joint_dem(faults, int(M.view.detectors.size()));
    M.joint = std::make_unique<MatchingDecoder>(M.jdem.n_det, M.jdem.edges);
    if (correlated) surgery_detail::build_correlations(M, faults);
    return M;
}

// ================================================================== correlated (two-pass) decoding
// Two passes that use the detectors of both Pauli types (docs/design/correlated-union-find.md). Pass 1 decodes the
// other type's defects with union-find on its own graph (other_uf). Every edge o of that correction names the
// joint-graph edges e that share a mechanism with it (SurgerySetup::correlated_relative), and the weight of such an edge
// is lowered to what p(e and o) / p(o) makes it. Pass 2 decodes the joint graph with those weights: by exact matching
// (SurgeryDecoder::Correlated) or by union-find (SurgeryDecoder::CorrelatedUF, two union-find passes in all).
//
// Which of the named edges are lowered, and how far. The edges named by one o (a group) are alternatives: one mechanism
// behind o fired, so at most one of them did. With all of them lowered as if they were independent, pass 2 can chain two
// into a path that no single mechanism makes, or prefer a likely edge of the group and an ordinary one to the edge that
// fired. At distance 3 such a path reaches the wrong boundary, so that a single fault flips the prediction; at distance 5
// two faults can (measured: the design note). Three rules, applied to each group on its own:
//   support    an edge is lowered only where the decoded syndrome agrees, that is where detectors at its ends fired.
//              HintSupport says how strictly, and what happens to a group in which no edge has a fired end;
//   exclusive  of the edges that pass, taken from the likeliest down, one is dropped if it would be the second of its
//              group to reach a vertex that did not fire (a detector, or the boundary): a path through such a vertex
//              along two edges of one o is the chain above;
//   weights    the edges of a group are weighed against each other, not each on its own (HintWeights).
// What each rule is worth, and what is left, is measured in results/correlated_uf_study.txt.
enum class HintSupport {
    All,        // every named edge, whatever fired
    OneEnd,     // an edge with a fired detector at one of its ends at least
    BothEnds,   // an edge whose detectors all fired
    Group,      // the default: OneEnd where o names such an edge at all; otherwise every edge o names passes this rule. Most
                // groups without a fired end belong to an error that only the other type sees: none of their edges fired, and
                // cheaper edges away from every defect do little harm. In a few a second fault cancelled the detectors of the
                // edge that did fire. The syndrome does not tell the two apart, and the fallback is worth it for the second
};
inline const char* hint_support_name(HintSupport f) {
    return f == HintSupport::All ? "all" : f == HintSupport::OneEnd ? "one-end" : f == HintSupport::BothEnds ? "both-ends" : "group";
}

// How far the edges of a group are lowered (surgery_detail::build_correlations), c = p(e and o) / p(o).
enum class HintWeights {
    Independent,   // each edge on its own: log((1 - c) / c)
    Relative,      // the default: the likeliest edge of the group on its own, any other edge log(c_max / c) above it
};

// The defaults are the decoders. The other values are the alternatives measured in results/correlated_uf_study.txt;
// unfiltered() is the decoder before the three rules above, which results/surgery_study.txt was made with.
struct CorrelatedOptions {
    HintSupport support{HintSupport::Group};
    bool exclusive{true};
    HintWeights weights{HintWeights::Relative};
    int passes{2};               // 2: the other type, then the joint graph. 4, 6, ...: both again, each re-weighted from the
                                 // other's latest pass (SurgerySetup::correlated_back for the other type's graph); needs a
                                 // union-find second pass, since matching leaves no correction to take hints from
    bool cluster_hints{false};   // take the hints from every fully grown edge of the pass before, not only from its correction
    double strength{1.0};        // 1: weights lowered all the way; s in [0, 1): the fraction s of the way there
    // every named edge lowered, each as if on its own
    bool every_hint() const { return support == HintSupport::All && !exclusive && weights == HintWeights::Independent; }
    static CorrelatedOptions unfiltered() { CorrelatedOptions o; o.support = HintSupport::All; o.exclusive = false; o.weights = HintWeights::Independent; return o; }
};
// Operations of correlated decodes, for the hardware cost model (docs/design/streaming-union-find-fpga.md). A decode
// without defects of the decoded type predicts no flip without running a pass and counts nothing. A matching second
// pass counts as a run on the joint graph and leaves `joint` alone.
struct CorrelatedCounts {
    UFOpCounts other, joint;             // union-find passes on the other type's graph and on the joint graph, summed over the passes
    long other_runs{0}, joint_runs{0};   // passes run
    long hint_transfers{0};              // times a pass handed its hints to the next
    long hint_lookups{0};                // edges whose row of a correlation table was read
    long hint_pairs{0};                  // (edge, factor) pairs in those rows
    long hint_fallback_rows{0}, hint_fallback_pairs{0};   // HintSupport::Group: rows in which no edge has a fired end, so that all pass, and their pairs
    long hint_dropped{0};                // pairs dropped by the support or the exclusive rule
    long hint_edges{0};                  // edges whose weight was lowered for a pass (each once per pass)
    long hint_erased{0};                 // of those edges, lowered to union-find length 0: united before any growth (an erasure)
};
struct CorrelatedScratch {               // one per thread and per setup: a union-find scratch caches its graph's edge lengths
    UFScratch other;
    DecodeScratch joint;                 // joint.uf.correction: the correction of the last union-find pass on the joint graph
    UnionFindDecoder::Scaled hints;      // the edges re-weighted for the last pass run, each once
    std::vector<std::uint8_t> fired, other_fired;   // per detector: fired in this shot (all zero between calls)
    std::vector<int> claimed, other_claimed;        // per vertex: the last group (stamp) that put an edge on it while it had not fired
    int stamp{0};
};

namespace surgery_detail {
inline void check_correlated(const SurgerySetup& M, DecodeMethod second, const CorrelatedOptions& opt) {
    const bool relative = opt.weights == HintWeights::Relative;
    if (!M.joint || !M.other_uf || (relative ? M.correlated_relative : M.correlated).size() != M.other_uf->edge.size())
        throw std::runtime_error("correlated decoding needs prepare_surgery(..., correlated = true)");
    if (opt.passes < 2 || opt.passes % 2 != 0) throw std::runtime_error("correlated decoding: passes must be even and at least 2");
    if (opt.passes > 2 && second != DecodeMethod::UnionFind) throw std::runtime_error("correlated decoding: more than two passes need a union-find second pass");
    if (opt.passes > 2 && (relative ? M.correlated_back_relative : M.correlated_back).size() != M.joint->union_find().edge.size())
        throw std::runtime_error("correlated decoding: more than two passes need the tables read the other way (SurgerySetup::correlated_back)");
    if (!(opt.strength >= 0.0 && opt.strength <= 1.0)) throw std::runtime_error("correlated decoding: strength must lie in [0, 1]");
}
} // namespace surgery_detail

// The observable mask predicted for one shot. `fired` are the defects of the decoded type (indices into
// M.view.detectors), `other_fired` those of the other type (indices into M.other_detectors); `second` is the decoder
// of the joint graph: DecodeMethod::UnionFind, or a matching method (Auto for the exact one). After a union-find
// second pass its correction is in ws.joint.uf.correction (empty when nothing fired). With `counts`, the same decoding
// with its operations added to *counts.
inline unsigned decode_correlated(const SurgerySetup& M, const std::vector<int>& fired, const std::vector<int>& other_fired, CorrelatedScratch& ws,
                                  DecodeMethod second = DecodeMethod::UnionFind, const CorrelatedOptions& opt = {}, CorrelatedCounts* counts = nullptr) {
    surgery_detail::check_correlated(M, second, opt);
    const UnionFindDecoder& J = M.joint->union_find();
    const UnionFindDecoder& O = *M.other_uf;
    const bool uf = second == DecodeMethod::UnionFind;
    ws.joint.uf.correction.clear();
    if (fired.empty()) return 0;                 // nothing to decode: no flip, whatever the other type shows
    auto joint_pass = [&]() {
        if (counts) ++counts->joint_runs;
        if (!uf) return unsigned(M.joint->decode_scaled(fired, ws.hints, ws.joint, second));
        const UnionFindDecoder::Scaled* scaled = ws.hints.empty() ? nullptr : &ws.hints;
        return unsigned(counts ? J.decode_counted(fired, ws.joint.uf, counts->joint, scaled) : J.decode(fired, ws.joint.uf, scaled));
    };
    ws.hints.clear();
    if (other_fired.empty()) return joint_pass();   // no hints to take: the plain decoder
    // which detectors fired (index n: the boundary vertex, never set), put back to zero however this call ends
    struct Marks {
        std::vector<std::uint8_t>& m; const std::vector<int>& d;
        Marks(std::vector<std::uint8_t>& m_, const std::vector<int>& d_, int n) : m(m_), d(d_) {
            if (m.size() != std::size_t(n) + 1) m.assign(std::size_t(n) + 1, 0);
            for (int k : d) m[std::size_t(k)] = 1;
        }
        ~Marks() { for (int k : d) m[std::size_t(k)] = 0; }
    } marks(ws.fired, fired, J.n_detectors()), other_marks(ws.other_fired, other_fired, O.n_detectors());
    if (ws.claimed.size() != ws.fired.size()) ws.claimed.assign(ws.fired.size(), 0);                    // stamps only grow, so zeros never match
    if (ws.other_claimed.size() != ws.other_fired.size()) ws.other_claimed.assign(ws.other_fired.size(), 0);
    const CorrelationTable& forward = opt.weights == HintWeights::Relative ? M.correlated_relative : M.correlated;
    const CorrelationTable& reverse = opt.weights == HintWeights::Relative ? M.correlated_back_relative : M.correlated_back;
    // ws.hints <- the rows of `table` for the edges that the last pass of decoder U left in scratch s. They name edges
    // of decoder T, whose fired detectors are `fired_T`. An edge that the two rules let through is listed once, with
    // its smallest factor softened by opt.strength; an edge left at its own weight is dropped.
    auto hints_from = [&](const UnionFindDecoder& U, const UFScratch& s, const CorrelationTable& table, const UnionFindDecoder& T, const std::vector<std::uint8_t>& fired_T,
                          std::vector<int>& claimed_T) {
        auto& H = ws.hints;
        H.clear();
        if (counts) ++counts->hint_transfers;
        const int boundary = T.n_detectors();
        auto row = [&](int k) {              // one group: the edges of T that edge k of U names, likeliest first
            const auto& r = table[std::size_t(k)];
            if (r.empty()) { if (counts) ++counts->hint_lookups; return; }
            bool any = false;                // HintSupport::Group: does the group have an edge with a fired detector at an end?
            if (opt.support == HintSupport::Group)
                for (const auto& ef : r) { const auto& E = T.edge[std::size_t(ef.first)]; if (fired_T[std::size_t(E.u)] || fired_T[std::size_t(E.v)]) { any = true; break; } }
            if (opt.exclusive && ++ws.stamp == std::numeric_limits<int>::max()) {
                std::fill(ws.claimed.begin(), ws.claimed.end(), 0); std::fill(ws.other_claimed.begin(), ws.other_claimed.end(), 0); ws.stamp = 1;
            }
            const std::size_t before = H.size();
            for (const auto& ef : r) {
                const auto& E = T.edge[std::size_t(ef.first)];   // E.u is a detector; E.v is a detector or the boundary, which never fires
                const bool fu = fired_T[std::size_t(E.u)] != 0, fv = fired_T[std::size_t(E.v)] != 0;
                bool keep = true;
                switch (opt.support) {
                case HintSupport::All: break;
                case HintSupport::OneEnd: keep = fu || fv; break;
                case HintSupport::BothEnds: keep = fu && (E.v == boundary || fv); break;
                case HintSupport::Group: keep = !any || fu || fv; break;
                }
                if (!keep) continue;
                if (opt.exclusive) {         // dropped if an end that has not fired already carries an edge of this group
                    if ((!fu && claimed_T[std::size_t(E.u)] == ws.stamp) || (!fv && claimed_T[std::size_t(E.v)] == ws.stamp)) continue;
                    if (!fu) claimed_T[std::size_t(E.u)] = ws.stamp;
                    if (!fv) claimed_T[std::size_t(E.v)] = ws.stamp;
                }
                H.push_back(ef);
            }
            if (counts) {
                ++counts->hint_lookups; counts->hint_pairs += long(r.size()); counts->hint_dropped += long(r.size() - (H.size() - before));
                if (opt.support == HintSupport::Group && !any) { ++counts->hint_fallback_rows; counts->hint_fallback_pairs += long(r.size()); }
            }
        };
        if (opt.cluster_hints) {
            // a fully grown edge (one erased for that pass included) is in the list of both its ends: take it at its lower end
            for (int v : s.vtouched) for (int k : s.fadj[std::size_t(v)]) if (U.edge[std::size_t(k)].u == v) row(k);
        } else
            for (int k : s.correction) row(k);
        std::sort(H.begin(), H.end());           // by edge, then by factor: the first entry of an edge is its smallest
        std::size_t w = 0;
        for (std::size_t i = 0; i < H.size(); ++i) {
            if (i > 0 && H[i].first == H[i - 1].first) continue;
            const double f = opt.strength == 1.0 ? H[i].second : 1.0 - opt.strength * (1.0 - H[i].second);
            if (!(f < 1.0)) continue;
            if (counts && std::llround(UnionFindDecoder::kScale * f * T.edge[std::size_t(H[i].first)].w) <= 0) ++counts->hint_erased;
            H[w++] = {H[i].first, f};
        }
        H.resize(w);
        if (counts) counts->hint_edges += long(w);
    };
    unsigned pred = 0;
    for (int it = 0; it < opt.passes / 2; ++it) {
        const UnionFindDecoder::Scaled* back = nullptr;
        if (it > 0) { hints_from(J, ws.joint.uf, reverse, O, ws.other_fired, ws.other_claimed); back = ws.hints.empty() ? nullptr : &ws.hints; }
        if (counts) { ++counts->other_runs; O.decode_counted(other_fired, ws.other, counts->other, back); }
        else O.decode(other_fired, ws.other, back);
        hints_from(O, ws.other, forward, J, ws.fired, ws.claimed);
        pred = joint_pass();
    }
    return pred;
}

// ================================================================== fault sweeps: what the hints cost in distance
// The number of failures in a Monte Carlo run at the chip's own noise does not reveal a decoder that fails on fewer
// faults than the code distance allows: those failures are a smaller part of all, and their share grows as the noise
// falls. These sweeps decode chosen fault sets directly, with a two-pass decoder and with its second pass alone (no hints).
struct FaultSweep {
    long cases{0};                       // fault sets decoded
    long drawn{0};                       // pairs only: all draws, those that are no pair (and are not decoded) included
    long wrong{0}, wrong_plain{0};       // decoded wrongly with hints; without
    long broken{0}, repaired{0};         // wrong with hints and right without; the reverse
    double total_p{0};                   // summed probability of the mechanisms the sets are made of
    double wrong_p{0}, wrong_plain_p{0}, broken_p{0}, repaired_p{0};   // single faults only: summed probability behind each tally
    // Pairs only: how many pairs of a tally (`broken`, say) a shot holds if every pair in it counts on its own, whatever
    // else the shot holds. A draw gives an ordered pair of mechanisms with probability p_i p_j / total_p^2, so this
    // estimates the sum of p_i p_j over the pairs of the tally; all draws count, not only the pairs decoded.
    double per_shot(long tally) const { return drawn > 0 ? double(tally) / double(drawn) * total_p * total_p / 2 : 0.0; }
};

// Every single fault on its own: its decoded detectors are the defects, its detectors of the other type the other
// defects, its observable mask the truth. Mechanisms outside the two graphs (more than two detectors of either type)
// and those that flip no decoded detector are left out. `faults` is surgery_faults(M, true); in a list made by hand
// the detectors of a mechanism are in ascending order, as there.
inline FaultSweep sweep_single_faults(const SurgerySetup& M, const std::vector<SurgeryFault>& faults, DecodeMethod second = DecodeMethod::UnionFind,
                                      const CorrelatedOptions& opt = {}) {
    surgery_detail::check_correlated(M, second, opt);
    FaultSweep r;
    CorrelatedScratch ws;
    DecodeScratch plain;
    for (const auto& f : faults) {
        if (f.dets.empty() || f.dets.size() > 2 || f.other.size() > 2) continue;
        ++r.cases; r.total_p += f.p;
        const bool wh = decode_correlated(M, f.dets, f.other, ws, second, opt) != unsigned(f.mask);
        const bool wp = unsigned(M.joint->decode(f.dets, plain, second)) != unsigned(f.mask);
        if (wh) { ++r.wrong; r.wrong_p += f.p; }
        if (wp) { ++r.wrong_plain; r.wrong_plain_p += f.p; }
        if (wh && !wp) { ++r.broken; r.broken_p += f.p; }
        if (!wh && wp) { ++r.repaired; r.repaired_p += f.p; }
    }
    return r;
}

// Pairs of faults, each drawn in proportion to its probability from the mechanisms inside the two graphs; their
// detectors and masks add modulo 2. Pair k is drawn from frame_shot_seed(seed, k), so the tallies do not depend on the
// thread count. Two outcomes of one noise channel (two Paulis after the same CZ, or one mechanism twice) cannot occur in
// one shot: such a draw is no pair, and is counted in `drawn` but not decoded. From distance 5 up two faults are within
// the code's reach, so a pair decoded wrongly with the hints and rightly without is a failure below the distance.
inline FaultSweep sweep_fault_pairs(const SurgerySetup& M, const std::vector<SurgeryFault>& faults, long pairs, std::uint64_t seed,
                                    DecodeMethod second = DecodeMethod::UnionFind, const CorrelatedOptions& opt = {}) {
    surgery_detail::check_correlated(M, second, opt);
    FaultSweep r;
    std::vector<double> cum;
    std::vector<std::size_t> index;
    for (std::size_t i = 0; i < faults.size(); ++i) {
        const auto& f = faults[i];
        if (f.dets.size() > 2 || f.other.size() > 2 || (f.dets.empty() && f.other.empty())) continue;
        r.total_p += f.p; cum.push_back(r.total_p); index.push_back(i);
    }
    if (cum.empty() || pairs <= 0) return r;
    r.drawn = pairs;
    const double total = r.total_p;
    long cases = 0, wrong = 0, wrong_plain = 0, broken = 0, repaired = 0;
#pragma omp parallel reduction(+ : cases, wrong, wrong_plain, broken, repaired)
    {
        CorrelatedScratch ws;
        DecodeScratch plain;
        std::vector<int> dets, other;
#pragma omp for schedule(static)
        for (long k = 0; k < pairs; ++k) {
            Xoshiro256 rng(frame_shot_seed(seed, std::uint64_t(k)));
            auto draw = [&]() {
                const std::size_t at = std::size_t(std::lower_bound(cum.begin(), cum.end(), rng.uniform() * total) - cum.begin());
                return index[std::min(at, index.size() - 1)];
            };
            const std::size_t i = draw(), j = draw();
            const SurgeryFault& a = faults[i];
            const SurgeryFault& b = faults[j];
            if (i == j || (a.channel >= 0 && a.channel == b.channel)) continue;
            dets.clear(); other.clear();
            std::set_symmetric_difference(a.dets.begin(), a.dets.end(), b.dets.begin(), b.dets.end(), std::back_inserter(dets));
            std::set_symmetric_difference(a.other.begin(), a.other.end(), b.other.begin(), b.other.end(), std::back_inserter(other));
            const unsigned truth = unsigned(a.mask ^ b.mask);
            const bool wh = decode_correlated(M, dets, other, ws, second, opt) != truth;
            const bool wp = unsigned(M.joint->decode(dets, plain, second)) != truth;
            ++cases; wrong += wh; wrong_plain += wp; broken += wh && !wp; repaired += !wh && wp;
        }
    }
    r.cases = cases; r.wrong = wrong; r.wrong_plain = wrong_plain; r.broken = broken; r.repaired = repaired;
    return r;
}

// How the decoded observables are predicted from one shot's defects.
//   Separate     one exact matching per observable, each on its own graph (the 0.5 behaviour, and the default)
//   Joint        one exact matching on the joint graph; every observable is read off the same correction
//   SeparateUF   union-find per observable
//   JointUF      one union-find pass on the joint graph
//   Correlated   two passes: union-find on the detectors of the other Pauli type, then exact matching on the joint graph
//                with the weights of the edges correlated with that correction lowered (needs correlated = true at setup)
//   CorrelatedUF the same two passes with union-find in the second as well
// Both two-pass decoders are decode_correlated, with the CorrelatedOptions given to the run.
enum class SurgeryDecoder { Separate, Joint, SeparateUF, JointUF, Correlated, CorrelatedUF };
inline const char* surgery_decoder_name(SurgeryDecoder m) {
    switch (m) {
    case SurgeryDecoder::Separate: return "separate matching";
    case SurgeryDecoder::Joint: return "joint matching";
    case SurgeryDecoder::SeparateUF: return "separate union-find";
    case SurgeryDecoder::JointUF: return "joint union-find";
    case SurgeryDecoder::Correlated: return "correlated joint matching";
    case SurgeryDecoder::CorrelatedUF: return "correlated joint union-find";
    }
    return "?";
}
inline bool surgery_decoder_two_pass(SurgeryDecoder m) { return m == SurgeryDecoder::Correlated || m == SurgeryDecoder::CorrelatedUF; }

struct SurgeryResult {
    long shots{0};
    std::vector<std::string> names;        // decoded observables
    std::vector<long> errors;              // per observable
    std::vector<double> p, p_sem;
    long any_errors{0};                    // shots with at least one decoded observable wrong
    double p_any{0}, p_any_sem{0};
    double detection_rate{0}, mean_defects{0};
    int max_defects{0};
    int n_detectors{0}, rounds{0};
    double total_ns{0};
    int hyperedge_faults{0}, undetectable_logical{0};
    double hyperedge_p{0};
    double leak_events_per_shot{0};
    SurgeryDecoder decoder{SurgeryDecoder::Separate};
    CorrelatedOptions correlated{};        // the options its two passes ran with (Correlated and CorrelatedUF)
    double decode_ns{0};                   // mean wall time of the decoding of one shot on one thread (not deterministic); each decoder
                                           // is timed over a block of shots in a row, whatever other decoders the run holds
    // against the first decoder of the same run (run_surgery_decoders), on the same shots:
    long differ{0};                        // shots where the predictions differ
    long any_fixed{0}, any_broken{0};      // shots the first decoder gets wrong and this one right, and the reverse
    std::vector<long> differ_with;         // per decoder k of the same run: shots where this one's prediction differs from k's
    std::vector<long> worse_than;          // per decoder k of the same run: shots this one gets wrong (any observable) and k gets right
};

// One decoder of a comparison run, with the options of its two passes (Correlated and CorrelatedUF; the others ignore
// them): one run can hold a two-pass decoder under several rules and compare them shot by shot.
struct SurgeryDecoderSpec {
    SurgeryDecoder decoder{SurgeryDecoder::Separate};
    CorrelatedOptions correlated{};
};

// Pauli-frame Monte Carlo of a surgery experiment, decoded with each of `specs` on the same shots. The noise sampling
// is run_memory_frame's (frame_detail::sample_shot, shared; no heralds or impacts), and so is the determinism contract:
// per-shot generator from frame_shot_seed(seed, shot), shots in fixed blocks of kFrameBlock whose tallies are added in
// block order. Everything but decode_ns depends only on the setup, the shot count and the seed.
// gpu: frame sampling on the GPU, as FrameRunOptions::gpu (builds with -DQPUFORGE_GPU=ON only; 1 on, 0 off, -1 on if
// QPUFORGE_FRAME_GPU=1); the result is the same bit for bit. Decoding stays on the CPU.
inline std::vector<SurgeryResult> run_surgery_decoders(const SurgerySetup& M, long shots, std::uint64_t seed, const std::vector<SurgeryDecoderSpec>& specs,
                                                       int gpu = -1) {
    const auto& F = M.frame;
    const std::size_t no = M.obs.size(), nm = specs.size();
    if (nm == 0) throw std::runtime_error("run_surgery_decoders: no decoder");
    std::vector<SurgeryDecoder> modes;
    for (const auto& sp : specs) modes.push_back(sp.decoder);
    // refused here, before any thread starts: an exception must not leave the parallel region below
    for (const auto& sp : specs) {
        if (!surgery_decoder_two_pass(sp.decoder)) continue;
        try { surgery_detail::check_correlated(M, sp.decoder == SurgeryDecoder::Correlated ? DecodeMethod::Auto : DecodeMethod::UnionFind, sp.correlated); }
        catch (const std::exception& e) { throw std::runtime_error(std::string("run_surgery_decoders: ") + e.what()); }
    }
    struct Tally { long fired{0}, leak_ev{0}; int max_def{0}; std::vector<long> err, any, differ, fixed, broken, dw, ww; std::vector<double> ns; };
    const long nblocks = shots > 0 ? (shots + kFrameBlock - 1) / kFrameBlock : 0;
    std::vector<Tally> part(static_cast<std::size_t>(nblocks));
    std::vector<std::vector<int>> obs_bits;
    for (int k : M.obs) obs_bits.push_back(M.exp.observables[std::size_t(k)].bits);
    const bool need_other = std::any_of(modes.begin(), modes.end(), surgery_decoder_two_pass);
#ifdef QPUFORGE_GPU
    // opt-in: every shot's frame sampled on the device up front, folded in below where sample_shot would run
    frame_gpu::Samples gpu_samples;
    bool use_gpu = false;
    if (shots > 0 && frame_gpu::requested(gpu)) {
        std::string why;
        use_gpu = frame_gpu::sample(F, M.is_data, seed, shots, gpu_samples, why);
        if (!use_gpu) std::fprintf(stderr, "frame sampler: CPU for this run (%s)\n", why.c_str());
    }
#else
    (void)gpu;
#endif
#pragma omp parallel
    {
        Xoshiro256 rng(0);
        std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n));
        // A block's shots are sampled first and then decoded decoder by decoder. Decoding each shot with every decoder in
        // turn would hand the later ones caches and branch history warmed by the earlier ones on the same syndrome, and
        // their times would depend on the order of the list.
        const std::size_t B = std::size_t(kFrameBlock);
        std::vector<std::vector<int>> fired_of(B), other_fired_of(need_other ? B : 0);
        std::vector<unsigned> truth_of(B), pred(nm * B);
        // one scratch per decoder: a union-find scratch is tied to its graph
        std::vector<DecodeScratch> ws(nm * std::max<std::size_t>(no, 1));
        std::vector<CorrelatedScratch> cws(nm);   // used by the two-pass decoders only
#pragma omp for schedule(dynamic, 1)
        for (long b = 0; b < nblocks; ++b) {
            Tally& T_ = part[std::size_t(b)];
            T_.err.assign(nm * no, 0); T_.any.assign(nm, 0); T_.differ.assign(nm, 0); T_.fixed.assign(nm, 0); T_.broken.assign(nm, 0); T_.ns.assign(nm, 0.0);
            T_.dw.assign(nm * nm, 0); T_.ww.assign(nm * nm, 0);
            const long s0 = b * kFrameBlock, s_end = std::min(shots, s0 + kFrameBlock);
            const std::size_t count = std::size_t(s_end - s0);
            for (long s = s0; s < s_end; ++s) {
                rng = Xoshiro256(frame_shot_seed(seed, std::uint64_t(s)));
                std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0);
                std::fill(L.begin(), L.end(), 0);
                double leak_d = 0, leak_m = 0;   // leaked time: not reported by the surgery runner
#ifdef QPUFORGE_GPU
                if (!(use_gpu && gpu_samples.replay(s, flips, T_.leak_ev, leak_d, leak_m)))
#endif
                frame_detail::sample_shot(F, M.is_data, rng, x, z, flips, L, T_.leak_ev, leak_d, leak_m);
                const std::size_t i = std::size_t(s - s0);
                auto& fired = fired_of[i];
                fired.clear();
                for (std::size_t d = 0; d < M.view.detectors.size(); ++d) {
                    std::uint8_t v = 0; for (int c : M.view.detectors[d]) v ^= flips[std::size_t(c)];
                    if (v) fired.push_back(int(d));
                }
                if (need_other) {
                    auto& other_fired = other_fired_of[i];
                    other_fired.clear();
                    for (std::size_t d = 0; d < M.other_detectors.size(); ++d) {
                        std::uint8_t v = 0; for (int c : M.other_detectors[d]) v ^= flips[std::size_t(c)];
                        if (v) other_fired.push_back(int(d));
                    }
                }
                T_.fired += long(fired.size());
                T_.max_def = std::max(T_.max_def, int(fired.size()));
                unsigned truth = 0;
                for (std::size_t k = 0; k < no; ++k) {
                    std::uint8_t ob = 0; for (int c : obs_bits[k]) ob ^= flips[std::size_t(c)];
                    truth |= unsigned(ob) << k;
                }
                truth_of[i] = truth;
            }
            for (std::size_t m = 0; m < nm; ++m) {
                unsigned* const out_m = &pred[m * B];
                const auto t0 = std::chrono::steady_clock::now();
                for (std::size_t i = 0; i < count; ++i) {
                    const auto& fired = fired_of[i];
                    unsigned pr = 0;
                    switch (modes[m]) {
                    case SurgeryDecoder::Separate:
                        for (std::size_t k = 0; k < no; ++k) pr |= unsigned(M.decoder[k]->decode(fired, ws[m * no + k])) << k;
                        break;
                    case SurgeryDecoder::SeparateUF:
                        for (std::size_t k = 0; k < no; ++k) pr |= unsigned(M.decoder[k]->decode(fired, ws[m * no + k], DecodeMethod::UnionFind)) << k;
                        break;
                    case SurgeryDecoder::Joint: pr = unsigned(M.joint->decode(fired, ws[m * no])); break;
                    case SurgeryDecoder::JointUF: pr = unsigned(M.joint->decode(fired, ws[m * no], DecodeMethod::UnionFind)); break;
                    case SurgeryDecoder::Correlated: pr = decode_correlated(M, fired, other_fired_of[i], cws[m], DecodeMethod::Auto, specs[m].correlated); break;
                    case SurgeryDecoder::CorrelatedUF: pr = decode_correlated(M, fired, other_fired_of[i], cws[m], DecodeMethod::UnionFind, specs[m].correlated); break;
                    }
                    out_m[i] = pr;
                }
                T_.ns[m] += std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
            }
            for (std::size_t i = 0; i < count; ++i) {
                const unsigned truth = truth_of[i], pred0 = pred[i], wrong0 = pred0 ^ truth;
                for (std::size_t m = 0; m < nm; ++m) {
                    const unsigned pm = pred[m * B + i], wrong = pm ^ truth;
                    for (std::size_t k = 0; k < no; ++k) if ((wrong >> k) & 1) ++T_.err[m * no + k];
                    if (wrong) ++T_.any[m];
                    if (pm != pred0) ++T_.differ[m];
                    if (wrong0 && !wrong) ++T_.fixed[m];
                    if (!wrong0 && wrong) ++T_.broken[m];
                    for (std::size_t k = 0; k < nm; ++k) {
                        const unsigned pk = pred[k * B + i];
                        if (pm != pk) ++T_.dw[m * nm + k];
                        if (wrong && pk == truth) ++T_.ww[m * nm + k];
                    }
                }
            }
        }
    }
    std::vector<SurgeryResult> out(nm);
    long fired_tot = 0, leak_ev = 0; int max_def = 0;
    for (const Tally& t : part) { fired_tot += t.fired; leak_ev += t.leak_ev; max_def = std::max(max_def, t.max_def); }
    auto sem = [&](double p) { return std::sqrt(std::max(p * (1 - p), 1e-12) / double(std::max(shots, 1L))); };
    for (std::size_t m = 0; m < nm; ++m) {
        SurgeryResult& r = out[m];
        r.decoder = modes[m];
        if (surgery_decoder_two_pass(modes[m])) r.correlated = specs[m].correlated;
        r.shots = shots; r.errors.assign(no, 0);
        double ns = 0;
        r.differ_with.assign(nm, 0); r.worse_than.assign(nm, 0);
        for (const Tally& t : part) {
            r.any_errors += t.any[m]; r.differ += t.differ[m]; r.any_fixed += t.fixed[m]; r.any_broken += t.broken[m]; ns += t.ns[m];
            for (std::size_t k = 0; k < no; ++k) r.errors[k] += t.err[m * no + k];
            for (std::size_t k = 0; k < nm; ++k) { r.differ_with[k] += t.dw[m * nm + k]; r.worse_than[k] += t.ww[m * nm + k]; }
        }
        r.decode_ns = ns / double(std::max(shots, 1L));
        r.max_defects = max_def;
        for (std::size_t k = 0; k < no; ++k) {
            r.names.push_back(M.exp.observables[std::size_t(M.obs[k])].name);
            r.p.push_back(double(r.errors[k]) / double(std::max(shots, 1L)));
            r.p_sem.push_back(sem(r.p.back()));
        }
        r.p_any = double(r.any_errors) / double(std::max(shots, 1L)); r.p_any_sem = sem(r.p_any);
        r.n_detectors = int(M.view.detectors.size());
        r.mean_defects = double(fired_tot) / double(std::max(shots, 1L));
        r.detection_rate = r.n_detectors ? r.mean_defects / r.n_detectors : 0.0;
        r.rounds = M.exp.total_rounds;
        r.total_ns = M.prog.duration_ns;
        const bool joint = modes[m] != SurgeryDecoder::Separate && modes[m] != SurgeryDecoder::SeparateUF;
        if (joint) { r.hyperedge_faults = M.jdem.hyperedge_faults; r.hyperedge_p = M.jdem.hyperedge_p; r.undetectable_logical = M.jdem.undetectable_logical; }
        else
            for (const auto& dm : M.dem) {
                r.hyperedge_faults = std::max(r.hyperedge_faults, dm.hyperedge_faults);
                r.hyperedge_p = std::max(r.hyperedge_p, dm.hyperedge_p);
                r.undetectable_logical = std::max(r.undetectable_logical, dm.undetectable_logical);
            }
        r.leak_events_per_shot = double(leak_ev) / double(std::max(shots, 1L));
    }
    return out;
}

// The decoders of `modes`, the two-pass ones among them (Correlated and CorrelatedUF) with the options `correlated`.
inline std::vector<SurgeryResult> run_surgery_decoders(const SurgerySetup& M, long shots, std::uint64_t seed, const std::vector<SurgeryDecoder>& modes,
                                                       int gpu = -1, const CorrelatedOptions& correlated = {}) {
    std::vector<SurgeryDecoderSpec> specs;
    for (auto m : modes) specs.push_back({m, correlated});
    return run_surgery_decoders(M, shots, seed, specs, gpu);
}

// One decoder (default: one exact matching decoder per observable). For a single-patch schedule this gives the same
// logical errors as run_memory_frame shot for shot (tested).
// gpu, correlated: as in run_surgery_decoders.
inline SurgeryResult run_surgery_frame(const SurgerySetup& M, long shots, std::uint64_t seed, SurgeryDecoder decoder = SurgeryDecoder::Separate,
                                       int gpu = -1, const CorrelatedOptions& correlated = {}) {
    return run_surgery_decoders(M, shots, seed, {decoder}, gpu, correlated)[0];
}

// ================================================================== operations and model cycles of the two passes
// The union-find decoders of a setup under the hardware cost model of docs/design/streaming-union-find-fpga.md, shot
// by shot (the shots of run_surgery_decoders for the same seed): one union-find pass on the joint graph (JointUF), and
// the passes of decode_correlated, each with its operations counted. The cycles of a shot on a cost model:
//   a pass            UFCostModel::cycles of its counts, or `empty` when it has no defect to load;
//   the hint transfer UFCostModel::hint_cycles of the transfers made, the rows read, the pairs in them and the pairs let
//                     through, where a row in which no edge has a fired end is read twice (HintSupport::Group);
//   a shot without defects of the decoded type costs `empty` on either decoder (nothing runs).
// The passes run one after the other, so the two-pass decoder's cycles are the sum of its parts. This is a model of a
// design, not a measurement of one (docs/design/correlated-union-find.md).
struct CorrelatedProfile {
    using Hist = StreamProfile::Hist;      // value -> number of shots
    long shots{0};
    long decoded{0}, both{0};              // shots with defects of the decoded type; with defects of both types
    long any_plain{0}, any_correlated{0};  // shots with a wrong prediction: the tallies of run_surgery_decoders for JointUF and CorrelatedUF
    UFOpCounts plain;                      // the one-pass decoder, summed over the shots
    CorrelatedCounts counts;               // the two-pass decoder, summed over the shots
    // per cost model: the cycles of a shot
    std::vector<Hist> plain_cycles;                               // one pass on the joint graph
    std::vector<Hist> first_cycles, hint_cycles, second_cycles;   // the parts of the two-pass decoder; a first pass or a transfer that no
                                                                  // defect of the decoded type asked for costs 0
    std::vector<Hist> correlated_cycles;                          // their sum
};
inline CorrelatedProfile run_correlated_profile(const SurgerySetup& M, long shots, std::uint64_t seed, const std::vector<UFCostModel>& models,
                                                const CorrelatedOptions& opt = {}) {
    try { surgery_detail::check_correlated(M, DecodeMethod::UnionFind, opt); }
    catch (const std::exception& e) { throw std::runtime_error(std::string("run_correlated_profile: ") + e.what()); }
    const auto& F = M.frame;
    const std::size_t no = M.obs.size(), nmod = models.size();
    const UnionFindDecoder& J = M.joint->union_find();
    auto add_uf = [](UFOpCounts& a, const UFOpCounts& b) {
        a.loads += b.loads; a.growth_iters += b.growth_iters; a.edge_visits += b.edge_visits; a.edge_updates += b.edge_updates; a.finds += b.finds; a.hops += b.hops;
        a.unions += b.unions; a.peel_steps += b.peel_steps; a.corrections += b.corrections; a.commits += b.commits; a.pre_pairs += b.pre_pairs;
    };
    auto add = [&](CorrelatedCounts& a, const CorrelatedCounts& b) {
        add_uf(a.other, b.other); add_uf(a.joint, b.joint);
        a.other_runs += b.other_runs; a.joint_runs += b.joint_runs; a.hint_transfers += b.hint_transfers;
        a.hint_lookups += b.hint_lookups; a.hint_pairs += b.hint_pairs; a.hint_dropped += b.hint_dropped;
        a.hint_fallback_rows += b.hint_fallback_rows; a.hint_fallback_pairs += b.hint_fallback_pairs; a.hint_edges += b.hint_edges; a.hint_erased += b.hint_erased;
    };
    enum { Plain, First, Hint, Second, Whole, kParts };
    struct Part { long decoded{0}, both{0}, any_plain{0}, any_correlated{0}; UFOpCounts plain; CorrelatedCounts counts; std::vector<CorrelatedProfile::Hist> h; };
    const long nblocks = shots > 0 ? (shots + kFrameBlock - 1) / kFrameBlock : 0;
    // everything counted is an integer, so the order in which the threads add up does not matter
    Part total;
    total.h.assign(kParts * nmod, {});
    std::vector<std::vector<int>> obs_bits;
    for (int k : M.obs) obs_bits.push_back(M.exp.observables[std::size_t(k)].bits);
#pragma omp parallel
    {
        Xoshiro256 rng(0);
        std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n));
        std::vector<int> fired, other_fired;
        UFScratch plain_ws;
        CorrelatedScratch cws;
        Part P;
        P.h.assign(kParts * nmod, {});
#pragma omp for schedule(dynamic, 1)
        for (long b = 0; b < nblocks; ++b) {
            const long s_end = std::min(shots, (b + 1) * kFrameBlock);
            for (long s = b * kFrameBlock; s < s_end; ++s) {
                rng = Xoshiro256(frame_shot_seed(seed, std::uint64_t(s)));
                std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0);
                std::fill(L.begin(), L.end(), 0);
                long leak_ev = 0; double leak_d = 0, leak_m = 0;
                frame_detail::sample_shot(F, M.is_data, rng, x, z, flips, L, leak_ev, leak_d, leak_m);
                fired.clear(); other_fired.clear();
                for (std::size_t d = 0; d < M.view.detectors.size(); ++d) {
                    std::uint8_t v = 0; for (int c : M.view.detectors[d]) v ^= flips[std::size_t(c)];
                    if (v) fired.push_back(int(d));
                }
                for (std::size_t d = 0; d < M.other_detectors.size(); ++d) {
                    std::uint8_t v = 0; for (int c : M.other_detectors[d]) v ^= flips[std::size_t(c)];
                    if (v) other_fired.push_back(int(d));
                }
                unsigned truth = 0;
                for (std::size_t k = 0; k < no; ++k) {
                    std::uint8_t ob = 0; for (int c : obs_bits[k]) ob ^= flips[std::size_t(c)];
                    truth |= unsigned(ob) << k;
                }
                UFOpCounts pc;
                CorrelatedCounts cc;
                const unsigned plain = fired.empty() ? 0u : unsigned(J.decode_counted(fired, plain_ws, pc));
                const unsigned corr = decode_correlated(M, fired, other_fired, cws, DecodeMethod::UnionFind, opt, &cc);
                P.any_plain += plain != truth; P.any_correlated += corr != truth;
                P.decoded += !fired.empty(); P.both += !fired.empty() && !other_fired.empty();
                add_uf(P.plain, pc); add(P.counts, cc);
                for (std::size_t m = 0; m < nmod; ++m) {
                    const UFCostModel& C = models[m];
                    long c[kParts] = {C.empty, 0, 0, C.empty, 0};
                    if (!fired.empty()) {
                        c[Plain] = C.cycles(pc, 2);
                        // every pass pays the fixed cycles: cycles() counts them once
                        c[First] = cc.other_runs > 0 ? C.cycles(cc.other, 2) + (cc.other_runs - 1) * C.fixed : C.empty;
                        c[Hint] = C.hint_cycles(cc.hint_transfers, cc.hint_lookups + cc.hint_fallback_rows, cc.hint_pairs + cc.hint_fallback_pairs, cc.hint_pairs - cc.hint_dropped);
                        c[Second] = C.cycles(cc.joint, 2) + (cc.joint_runs - 1) * C.fixed;
                    }
                    c[Whole] = c[First] + c[Hint] + c[Second];
                    for (int k = 0; k < kParts; ++k) ++P.h[std::size_t(k) * nmod + m][c[k]];
                }
            }
        }
#pragma omp critical(qpuforge_correlated_profile)
        {
            total.decoded += P.decoded; total.both += P.both; total.any_plain += P.any_plain; total.any_correlated += P.any_correlated;
            add_uf(total.plain, P.plain); add(total.counts, P.counts);
            for (std::size_t i = 0; i < P.h.size(); ++i) for (const auto& vk : P.h[i]) total.h[i][vk.first] += vk.second;
        }
    }
    CorrelatedProfile R;
    R.shots = shots;
    R.decoded = total.decoded; R.both = total.both; R.any_plain = total.any_plain; R.any_correlated = total.any_correlated;
    R.plain = total.plain; R.counts = total.counts;
    auto take = [&](int k) { return std::vector<CorrelatedProfile::Hist>(total.h.begin() + long(std::size_t(k) * nmod), total.h.begin() + long(std::size_t(k + 1) * nmod)); };
    R.plain_cycles = take(Plain); R.first_cycles = take(First); R.hint_cycles = take(Hint); R.second_cycles = take(Second); R.correlated_cycles = take(Whole);
    return R;
}

} // namespace qpuforge
