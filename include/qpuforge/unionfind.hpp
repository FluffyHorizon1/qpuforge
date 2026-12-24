// qpuforge — union-find decoder (Delfosse-Nickerson) with weighted growth
//
// The real-time candidate for surface-code decoding: no all-pairs shortest paths, no matching. The exact matching
// decoder (qec.hpp: MatchingDecoder) stays the reference. Cost: each growth step walks every member of each growing
// cluster (this implementation keeps no separate boundary list), so a call costs O(sum over steps of the growing
// clusters' sizes x degree): linear in the defects when clusters stay small, as they do below threshold, and
// quadratic in the cluster size in the worst case. Union-find with boundary lists reaches almost-linear time.
//
//   growth   every cluster with an odd number of defects that does not touch the boundary grows along all edges on
//            its border. Edges have integer lengths proportional to their weight log((1-p)/p), so a likely edge is
//            crossed sooner than an unlikely one (weighted growth, as in Huang, Newman and Brown 2020). Growth jumps
//            straight to the next time an edge becomes fully grown. A fully grown edge joins the clusters at its
//            ends (union-find with path halving and union by size).
//   peeling  the fully grown edges of each cluster are an erasure; a spanning forest of them is peeled from the
//            leaves inwards (Delfosse and Zemor), rooted at the boundary where the cluster touches it. The edges
//            peeled form the correction, and the XOR of their logical-flip bits is the prediction.
//
// The boundary is one vertex of the graph (as in the matching decoder), so every cluster that reaches it is neutral.
// See docs/design/union-find-decoder.md.
#pragma once
#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace qpuforge {

struct UFScratch {
    std::vector<int> parent, size, parity, members_head, members_next, members_tail;
    std::vector<std::uint8_t> boundary, reached, mark, visited, dirty;
    std::vector<long long> growth, len;   // len: edge lengths of this call (heralded edges shortened)
    std::vector<int> rate, rate_stamp, edge_touched, grown, vtouched, active, next_active, full, order, par_edge;
    std::vector<std::vector<int>> fadj;
    std::vector<int> correction;           // edges of the last correction (indices into UnionFindDecoder::edge)
    int stamp{0};
    long iterations{0};                    // growth steps of the last call
    const void* owner{nullptr};            // the decoder this scratch was set up for (edge lengths are cached)
};

// Operation counts of union-find decoding, for the hardware cost model (docs/design/streaming-union-find-fpga.md).
// They are filled only by the counting entry points (UnionFindDecoder::decode_counted, StreamOptions::counts); the
// plain decode() is compiled with a counter whose calls are empty, so it does no extra work.
//   loads        defects loaded (syndrome bits set in the vertex table)
//   growth_iters growth steps (jumps to the next time an edge becomes fully grown)
//   edge_visits  (vertex, incident edge) pairs examined while collecting the border edges of the growing clusters
//   edge_updates border edges whose growth was advanced (one per edge and growth step)
//   finds        root look-ups; hops: parent-pointer dereferences made by them (path halving)
//   unions       merges of two different clusters
//   peel_steps   spanning-forest steps: edges examined by the breadth-first search plus vertices peeled
//   corrections  correction edges produced; commits: those committed (streaming decoder only)
//   pre_pairs    isolated defect pairs removed by the pre-decoder (streaming decoder, StreamOptions::predecode)
struct UFOpCounts {
    long loads{0}, growth_iters{0}, edge_visits{0}, edge_updates{0}, finds{0}, hops{0}, unions{0}, peel_steps{0}, corrections{0}, commits{0},
        pre_pairs{0};
    static constexpr int kFields = 11;
    static const char* name(int i) {
        static const char* n[kFields] = {"loads", "growth_iters", "edge_visits", "edge_updates", "finds", "hops", "unions", "peel_steps",
                                         "corrections", "commits", "pre_pairs"};
        return n[i];
    }
    long get(int i) const {
        const long v[kFields] = {loads, growth_iters, edge_visits, edge_updates, finds, hops, unions, peel_steps, corrections, commits, pre_pairs};
        return v[i];
    }
};
namespace uf_detail {
struct NoCount {
    void load(long) {} void iter() {} void visit() {} void update(long) {} void find() {} void hop() {} void uni() {} void peel(long) {}
    void corr(long) {}
};
struct Count {
    UFOpCounts* c;
    void load(long n) { c->loads += n; } void iter() { c->growth_iters += 1; } void visit() { c->edge_visits += 1; }
    void update(long n) { c->edge_updates += n; } void find() { c->finds += 1; } void hop() { c->hops += 1; } void uni() { c->unions += 1; }
    void peel(long n) { c->peel_steps += n; } void corr(long n) { c->corrections += n; }
};
} // namespace uf_detail

class UnionFindDecoder {
public:
    struct Edge { int u, v; long long len; std::uint8_t obs; double w; };
    static constexpr double kScale = 16.0;     // integer edge length = round(kScale * weight), at least 1

    UnionFindDecoder() = default;
    // n_det detectors; the boundary is vertex n_det. Edges: (a, b or -1 for the boundary, flips the logical, p).
    // Parallel edges keep the most likely one (as the matching decoder does).
    template <class EdgeList>
    UnionFindDecoder(int n_det, const EdgeList& edges) : N_(n_det), V_(n_det + 1) {
        auto& at = index_;
        for (const auto& e : edges) {
            const double p = std::clamp(e.p, 1e-15, 0.5 - 1e-12);
            const double w = std::log((1 - p) / p);
            int u = e.a, v = e.b < 0 ? N_ : e.b;
            if (u == v) continue;
            if (u > v) std::swap(u, v);
            auto it = at.find({u, v});
            if (it == at.end()) { at[{u, v}] = edge.size(); edge.push_back({u, v, 0, std::uint8_t(e.obs), w}); }
            else if (w < edge[it->second].w) { edge[it->second].w = w; edge[it->second].obs = std::uint8_t(e.obs); }
        }
        adj_.assign(std::size_t(V_), {});
        for (std::size_t k = 0; k < edge.size(); ++k) {
            edge[k].len = std::max<long long>(1, std::llround(kScale * edge[k].w));
            adj_[std::size_t(edge[k].u)].push_back(int(k));
            adj_[std::size_t(edge[k].v)].push_back(int(k));
        }
    }
    int n_detectors() const { return N_; }
    const std::vector<int>& incident(int v) const { return adj_[std::size_t(v < 0 ? N_ : v)]; }
    // index of the edge between detectors a and b (b = -1: the boundary), or -1
    int edge_index(int a, int b) const {
        if (b < 0) b = N_;
        auto it = index_.find({std::min(a, b), std::max(a, b)});
        return it == index_.end() ? -1 : int(it->second);
    }
    std::vector<Edge> edge;

    // predicted logical flip for a set of fired detectors (each listed once); the correction is left in ws.correction
    // scaled (optional): (edge, factor) pairs, each edge once: its length is multiplied by the factor for this call
    // (heralded edges); a length that rounds to 0 is an erasure: the edge is grown from the start.
    using Scaled = std::vector<std::pair<int, double>>;
    int decode(const std::vector<int>& defects, UFScratch& ws, const Scaled* scaled = nullptr) const {
        uf_detail::NoCount c;
        return decode_impl(defects, ws, scaled, c);
    }
    // the same decoding (same correction, same prediction) with its operations added to `counts`
    int decode_counted(const std::vector<int>& defects, UFScratch& ws, UFOpCounts& counts, const Scaled* scaled = nullptr) const {
        uf_detail::Count c{&counts};
        return decode_impl(defects, ws, scaled, c);
    }

private:
    template <class Ctr>
    int decode_impl(const std::vector<int>& defects, UFScratch& ws, const Scaled* scaled, Ctr& c) const {
        prepare(ws);
        ws.correction.clear(); ws.iterations = 0;
        if (scaled) for (auto [k, f] : *scaled) ws.len[std::size_t(k)] = std::max<long long>(0, std::llround(kScale * f * edge[std::size_t(k)].w));
        struct Restore {   // put the lengths back however this call ends
            const UnionFindDecoder& U; UFScratch& w; const Scaled* sc;
            ~Restore() { if (sc) for (const auto& kf : *sc) w.len[std::size_t(kf.first)] = U.edge[std::size_t(kf.first)].len; }
        } restore{*this, ws, scaled};
        if (defects.empty()) return 0;
        c.load(long(defects.size()));
        for (int d : defects) { touch(ws, d); ws.reached[std::size_t(d)] = 1; ws.parity[std::size_t(d)] ^= 1; ws.mark[std::size_t(d)] ^= 1; }
        if (scaled)
            for (const auto& kf : *scaled) {
                const int k = kf.first;
                if (ws.len[std::size_t(k)] > 0) continue;
                const Edge& e = edge[std::size_t(k)];
                for (int x : {e.u, e.v}) if (!ws.reached[std::size_t(x)]) { touch(ws, x); ws.reached[std::size_t(x)] = 1; }
                unite(ws, e.u, e.v, c);
                ws.fadj[std::size_t(e.u)].push_back(k); ws.fadj[std::size_t(e.v)].push_back(k);
            }
        ws.active.clear();
        for (int d : defects) { const int r = find(ws, d, c); if (ws.parity[std::size_t(r)] && !ws.boundary[std::size_t(r)]) ws.active.push_back(r); }
        std::sort(ws.active.begin(), ws.active.end());
        ws.active.erase(std::unique(ws.active.begin(), ws.active.end()), ws.active.end());
        // ---- growth
        while (!ws.active.empty()) {
            ++ws.iterations; c.iter();
            if (++ws.stamp == std::numeric_limits<int>::max()) { std::fill(ws.rate_stamp.begin(), ws.rate_stamp.end(), 0); ws.stamp = 1; }
            ws.edge_touched.clear();
            for (int r : ws.active)
                for (int v = ws.members_head[std::size_t(r)]; v >= 0; v = ws.members_next[std::size_t(v)])
                    for (int k : adj_[std::size_t(v)]) {
                        const Edge& e = edge[std::size_t(k)];
                        c.visit();
                        if (ws.growth[std::size_t(k)] >= ws.len[std::size_t(k)]) continue;
                        const int o = e.u == v ? e.v : e.u;
                        if (ws.reached[std::size_t(o)] && find(ws, o, c) == r) continue;   // internal edge
                        if (ws.rate_stamp[std::size_t(k)] != ws.stamp) { ws.rate_stamp[std::size_t(k)] = ws.stamp; ws.rate[std::size_t(k)] = 0; ws.edge_touched.push_back(k); }
                        ws.rate[std::size_t(k)] += 1;
                    }
            if (ws.edge_touched.empty()) break;                                    // isolated (cannot happen with a boundary)
            c.update(long(ws.edge_touched.size()));
            long long dt = std::numeric_limits<long long>::max();
            for (int k : ws.edge_touched) {
                const long long rem = ws.len[std::size_t(k)] - ws.growth[std::size_t(k)], rt = ws.rate[std::size_t(k)];
                dt = std::min(dt, (rem + rt - 1) / rt);
            }
            ws.full.clear();
            for (int k : ws.edge_touched) {
                if (ws.growth[std::size_t(k)] == 0) ws.grown.push_back(k);
                ws.growth[std::size_t(k)] += dt * ws.rate[std::size_t(k)];
                if (ws.growth[std::size_t(k)] >= ws.len[std::size_t(k)]) ws.full.push_back(k);
            }
            std::sort(ws.full.begin(), ws.full.end());                             // deterministic merge order
            for (int k : ws.full) {
                const Edge& e = edge[std::size_t(k)];
                for (int x : {e.u, e.v}) if (!ws.reached[std::size_t(x)]) { touch(ws, x); ws.reached[std::size_t(x)] = 1; }
                unite(ws, e.u, e.v, c);
                ws.fadj[std::size_t(e.u)].push_back(k); ws.fadj[std::size_t(e.v)].push_back(k);
            }
            ws.next_active.clear();
            for (int r : ws.active) {
                const int f = find(ws, r, c);
                if (ws.parity[std::size_t(f)] && !ws.boundary[std::size_t(f)]) ws.next_active.push_back(f);
            }
            std::sort(ws.next_active.begin(), ws.next_active.end());
            ws.next_active.erase(std::unique(ws.next_active.begin(), ws.next_active.end()), ws.next_active.end());
            ws.active.swap(ws.next_active);
        }
        // ---- peeling: spanning forest of the grown edges, rooted at the boundary first
        ws.correction.clear();
        ws.order.clear();
        auto bfs = [&](int root) {
            std::size_t head = ws.order.size();
            ws.visited[std::size_t(root)] = 1; ws.par_edge[std::size_t(root)] = -1; ws.order.push_back(root);
            while (head < ws.order.size()) {
                const int v = ws.order[head++];
                c.peel(long(ws.fadj[std::size_t(v)].size()));
                for (int k : ws.fadj[std::size_t(v)]) {
                    const Edge& e = edge[std::size_t(k)];
                    const int o = e.u == v ? e.v : e.u;
                    if (ws.visited[std::size_t(o)]) continue;
                    ws.visited[std::size_t(o)] = 1; ws.par_edge[std::size_t(o)] = k; ws.order.push_back(o);
                }
            }
        };
        if (ws.reached[std::size_t(N_)]) bfs(N_);
        for (int v : ws.vtouched) if (!ws.visited[std::size_t(v)]) bfs(v);
        int parity = 0;
        c.peel(long(ws.order.size()));
        for (std::size_t i = ws.order.size(); i-- > 0;) {
            const int v = ws.order[i];
            if (!ws.mark[std::size_t(v)]) continue;
            const int k = ws.par_edge[std::size_t(v)];
            if (k < 0) continue;                                                   // a root: the boundary (or a failed cluster)
            const Edge& e = edge[std::size_t(k)];
            ws.mark[std::size_t(v)] = 0;
            const int o = e.u == v ? e.v : e.u;
            ws.mark[std::size_t(o)] ^= 1;
            parity ^= e.obs;
            ws.correction.push_back(k);
        }
        c.corr(long(ws.correction.size()));
        return parity;
    }

    int N_{0}, V_{1};
    std::vector<std::vector<int>> adj_;
    std::map<std::pair<int, int>, std::size_t> index_;

    void prepare(UFScratch& ws) const {
        const std::size_t V = std::size_t(V_), E = edge.size();
        if (ws.owner != this) { ws = UFScratch{}; ws.owner = this; }   // set up for another graph: start from scratch
        if (ws.parent.size() != V) {
            ws.parent.assign(V, 0); ws.size.assign(V, 1); ws.parity.assign(V, 0); ws.members_head.assign(V, -1); ws.members_next.assign(V, -1);
            ws.members_tail.assign(V, -1); ws.boundary.assign(V, 0); ws.reached.assign(V, 0); ws.mark.assign(V, 0); ws.visited.assign(V, 0);
            ws.dirty.assign(V, 0); ws.par_edge.assign(V, -1); ws.fadj.assign(V, {});
            for (std::size_t v = 0; v < V; ++v) { ws.parent[v] = int(v); ws.members_head[v] = ws.members_tail[v] = int(v); }
            ws.vtouched.clear();
        }
        if (ws.growth.size() != E) {
            ws.growth.assign(E, 0); ws.rate.assign(E, 0); ws.rate_stamp.assign(E, 0); ws.stamp = 0; ws.grown.clear();
            ws.len.resize(E);
            for (std::size_t k = 0; k < E; ++k) ws.len[k] = edge[k].len;
        }
        // undo the previous call: only the vertices and edges it touched
        for (int v : ws.vtouched) {
            const std::size_t s = std::size_t(v);
            ws.parent[s] = v; ws.size[s] = 1; ws.parity[s] = 0; ws.members_head[s] = ws.members_tail[s] = v; ws.members_next[s] = -1;
            ws.boundary[s] = 0; ws.reached[s] = 0; ws.mark[s] = 0; ws.visited[s] = 0; ws.dirty[s] = 0; ws.par_edge[s] = -1;
            ws.fadj[s].clear();
        }
        for (int k : ws.grown) ws.growth[std::size_t(k)] = 0;
        ws.grown.clear();
        ws.vtouched.clear();
        ws.boundary[std::size_t(N_)] = 1;
        touch(ws, N_);                                                             // so that its state is undone
    }
    static void touch(UFScratch& ws, int v) {
        if (ws.dirty[std::size_t(v)]) return;
        ws.dirty[std::size_t(v)] = 1;
        ws.vtouched.push_back(v);
    }
    template <class Ctr>
    static int find(UFScratch& ws, int v, Ctr& c) {
        c.find();
        while (ws.parent[std::size_t(v)] != v) { c.hop(); ws.parent[std::size_t(v)] = ws.parent[std::size_t(ws.parent[std::size_t(v)])]; v = ws.parent[std::size_t(v)]; }
        return v;
    }
    template <class Ctr>
    static void unite(UFScratch& ws, int a, int b, Ctr& c) {
        a = find(ws, a, c); b = find(ws, b, c);
        if (a == b) return;
        c.uni();
        if (ws.size[std::size_t(a)] < ws.size[std::size_t(b)]) std::swap(a, b);
        ws.parent[std::size_t(b)] = a;
        ws.size[std::size_t(a)] += ws.size[std::size_t(b)];
        ws.parity[std::size_t(a)] ^= ws.parity[std::size_t(b)];
        ws.boundary[std::size_t(a)] |= ws.boundary[std::size_t(b)];
        ws.members_next[std::size_t(ws.members_tail[std::size_t(a)])] = ws.members_head[std::size_t(b)];
        ws.members_tail[std::size_t(a)] = ws.members_tail[std::size_t(b)];
    }
};

// A cycle-count model of one window decode on synchronous hardware (docs/design/streaming-union-find-fpga.md): a
// window without defects costs `empty` cycles, one that the pre-decoder clears costs `cleared`, and any other costs
// `fixed` plus the operation counts weighted by `per` (indexed as UFOpCounts::get). It is a model of a design, not a
// measurement of one.
struct UFCostModel {
    std::string name;
    double clock_mhz{250};
    long empty{1}, cleared{2}, fixed{0};
    long per[UFOpCounts::kFields]{};
    // the hint transfer between two passes of correlated decoding (docs/design/correlated-union-find.md): cycles per
    // transfer, per read of a table row, per (edge, factor) pair in the rows read, and per pair that the rules let through
    long hint_fixed{0}, hint_row{0}, hint_pair{0}, hint_kept{0};
    // The two designs of the note. Both: 250 MHz; a window without defects is one cycle (an OR over the syndrome
    // register); the pre-decoder is combinational over the window and costs two cycles when it clears it.
    //   serial_bram      one operation at a time on block-RAM tables (vertex table, edge table; true dual port, one read
    //                    and one write per table per cycle, registered output: 2 cycles from address to data; pipeline
    //                    depth 4). Independent accesses stream at one per cycle; a dependent access (a parent-pointer
    //                    hop) waits the 2-cycle read. Per defect loaded 1; per edge visit 1; per find 1 plus 2 per hop;
    //                    per border-edge update 2 (the minimum pass and the add pass); per growth step 8 (the pipeline
    //                    drains twice: before the step length is known and before the merges); per union 2; per
    //                    peeling step 1; per correction edge 1 (commit test and syndrome toggle); 12 fixed (three
    //                    phases, each filling the pipeline).
    //   parallel_growth  one cell per vertex (root register, parity, boundary bit) and per edge (growth counter and
    //                    length), all in registers. A growth step is 5 cycles whatever the cluster sizes: border edges
    //                    flagged (1), minimum remaining length over them in a comparator tree (2), add (1), fully grown
    //                    edges found (1). A union is 2 cycles: the absorbed root is broadcast and every vertex cell
    //                    compares and rewrites its root, so roots stay flat and a find is a register read (0). Loading
    //                    and committing act on all cells at once (4 fixed). Peeling stays serial: 1 per step.
    // The hint transfer of correlated decoding (hint_cycles), on the same two designs. The correlation table is a
    // read-only memory with a row per edge of the first graph. A row's pairs are stored likeliest first, each with the
    // two ends of the edge it names, so the order that the exclusive rule needs is fixed when the table is built. A pair
    // is let through or refused as it is read, from the syndrome bits and marks of its two ends. The one decision that
    // needs the whole row is the fallback of HintSupport::Group (no edge of the row has a fired end, so all pass): such
    // a row is read a second time with the support test off, and its row and pairs are charged twice. The table is a
    // memory in both designs, read through the note's 4-stage pipeline, which each transfer fills once: 4 per transfer.
    //   serial_bram      per row read 1 (the address of its pairs); per pair 2 (the vertex records of its two ends, one
    //                    read of the vertex table per cycle; the pair itself streams from its own memory); per pair let
    //                    through 2 (the marks of its two ends written, one write per cycle, while the edge's length is
    //                    read, compared and written). Marks are forwarded to the pairs behind in the pipeline.
    //   parallel_growth  per row read 1; per pair 1 (syndrome bits and marks are registers, and the edge cell compares and
    //                    loads its length in the same cycle); nothing more per pair let through.
    static UFCostModel serial_bram() {
        UFCostModel m; m.name = "serial, block RAM"; m.fixed = 12;
        const long per[UFOpCounts::kFields] = {1, 8, 1, 2, 1, 2, 2, 1, 1, 0, 0};
        for (int i = 0; i < UFOpCounts::kFields; ++i) m.per[i] = per[i];
        m.hint_fixed = 4; m.hint_row = 1; m.hint_pair = 2; m.hint_kept = 2;
        return m;
    }
    static UFCostModel parallel_growth() {
        UFCostModel m; m.name = "parallel growth"; m.fixed = 4;
        const long per[UFOpCounts::kFields] = {0, 5, 0, 0, 0, 0, 2, 1, 0, 0, 0};
        for (int i = 0; i < UFOpCounts::kFields; ++i) m.per[i] = per[i];
        m.hint_fixed = 4; m.hint_row = 1; m.hint_pair = 1; m.hint_kept = 0;
        return m;
    }
    long cycles(const UFOpCounts& c, int cleared_state) const {
        if (cleared_state == 0) return empty;
        if (cleared_state == 1) return cleared;
        long n = fixed;
        for (int i = 0; i < UFOpCounts::kFields; ++i) n += per[i] * c.get(i);
        return n;
    }
    // transfers, rows read (one read twice counts twice), pairs in them, pairs let through by the rules
    long hint_cycles(long transfers, long rows, long pairs, long kept) const { return hint_fixed * transfers + hint_row * rows + hint_pair * pairs + hint_kept * kept; }
};

// Decode windows on several identical decoder units: a non-preemptive list schedule
// (docs/design/parallel-window-union-find.md). Job j is released when it has arrived (arrive[j]) and every job it
// depends on (dep[j].first and dep[j].second; -1 for none; a value below -1 is refused; otherwise an earlier job) has finished. Released jobs start in
// order of release (ties: the earlier job), each on the unit that is free first (ties: the lower unit), and take
// cost[j]. After run(), finish[j] is the time job j ends. With one unit and every job depending on the one before,
// this is the single-queue recurrence finish[j] = max(finish[j - 1], arrive[j]) + cost[j], with the same
// floating-point operations.
struct ListSchedule {
    std::vector<double> finish;
    void run(const std::vector<double>& arrive, const std::vector<long>& cost, const std::vector<std::pair<int, int>>& dep, int units) {
        const int n = int(arrive.size());
        if (units < 1) throw std::runtime_error("ListSchedule: needs at least one unit");
        if (int(cost.size()) != n || int(dep.size()) != n) throw std::runtime_error("ListSchedule: arrive, cost and dep sizes differ");
        finish.assign(std::size_t(n), 0.0);
        release_.assign(arrive.begin(), arrive.end());
        pending_.assign(std::size_t(n), 0);
        child_off_.assign(std::size_t(n) + 1, 0);
        for (int j = 0; j < n; ++j)
            for (int d : {dep[std::size_t(j)].first, dep[std::size_t(j)].second}) {
                if (d < -1 || d >= j) throw std::runtime_error("ListSchedule: a job may only depend on an earlier job");
                if (d >= 0) { ++pending_[std::size_t(j)]; ++child_off_[std::size_t(d) + 1]; }
            }
        for (int j = 0; j < n; ++j) child_off_[std::size_t(j) + 1] += child_off_[std::size_t(j)];
        child_.assign(std::size_t(child_off_[std::size_t(n)]), 0);
        fill_.assign(child_off_.begin(), child_off_.end() - 1);
        for (int j = 0; j < n; ++j)
            for (int d : {dep[std::size_t(j)].first, dep[std::size_t(j)].second})
                if (d >= 0) child_[std::size_t(fill_[std::size_t(d)]++)] = j;
        unit_free_.assign(std::size_t(units), 0.0);
        heap_.clear();
        const auto later = [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a > b; };
        for (int j = 0; j < n; ++j) if (pending_[std::size_t(j)] == 0) { heap_.push_back({release_[std::size_t(j)], j}); std::push_heap(heap_.begin(), heap_.end(), later); }
        while (!heap_.empty()) {
            std::pop_heap(heap_.begin(), heap_.end(), later);
            const auto [r, j] = heap_.back();
            heap_.pop_back();
            std::size_t u = 0;
            for (std::size_t k = 1; k < unit_free_.size(); ++k) if (unit_free_[k] < unit_free_[u]) u = k;
            const double start = std::max(r, unit_free_[u]);
            finish[std::size_t(j)] = start + double(cost[std::size_t(j)]);
            unit_free_[u] = finish[std::size_t(j)];
            for (int i = child_off_[std::size_t(j)]; i < child_off_[std::size_t(j) + 1]; ++i) {
                const int c = child_[std::size_t(i)];
                release_[std::size_t(c)] = std::max(release_[std::size_t(c)], finish[std::size_t(j)]);
                if (--pending_[std::size_t(c)] == 0) { heap_.push_back({release_[std::size_t(c)], c}); std::push_heap(heap_.begin(), heap_.end(), later); }
            }
        }
    }
private:
    std::vector<double> release_, unit_free_;
    std::vector<int> pending_, child_off_, child_, fill_;
    std::vector<std::pair<double, int>> heap_;
};

// ================================================================== streaming (sliding-window) union-find
// The syndrome arrives round by round. A window of `window` rounds is decoded with the union-find decoder above, with
// the rounds after the window treated as a boundary (edges into them go to the boundary vertex; edges into rounds
// already committed are dropped). The correction edges that touch the first `commit` rounds of the window are
// committed: their logical bits enter the prediction and their far ends are toggled in the carried syndrome. The
// rest is discarded and the window moves on by `commit` rounds. The last window commits everything. The decoder
// needs window - commit at least the longest edge span (one round in the memory experiments here), so that a
// committed edge never reaches past the window. See docs/design/streaming-union-find.md.
// An edge's `obs` may be a mask of up to 8 observables (as for UnionFindDecoder and MatchingDecoder): decode() then
// returns the XOR of the masks of the committed edges (lattice surgery, docs/design/windowed-surgery-decoding.md).
struct StreamScratch {
    std::vector<UFScratch> uf;                     // one per window: a scratch caches its graph's edge lengths
    std::vector<std::uint8_t> syn, lsyn, orig;    // carried syndrome; scratch; the syndrome as measured (parallel layout)
    std::vector<int> def, ndef, partner;
    std::vector<std::pair<int, int>> committed;   // global (a, b) of every committed edge; b = -1: the boundary
    std::vector<UnionFindDecoder::Scaled> wscaled; // per window: re-weighted local edges of this call (heralds)
    std::vector<int> wscaled_used;
    std::vector<UFOpCounts> counts;                // per window, when StreamOptions::count is set
    std::vector<std::uint8_t> cleared;             // per window: 0 no defects, 1 cleared by the pre-decoder alone, 2 union-find ran
    double window_s_max{0}, window_s_sum{0};       // wall-clock time per window decode, this call
    int windows{0};
    int residual{0};                               // detectors the last decode left uncleared (0: the correction clears the syndrome)
};

// Layout of a parallel-window ("sandwich") streaming decoder (Skoric et al., Nature Communications 14, 7040 (2023);
// Tan et al., PRX Quantum 4, 040344 (2023); docs/design/parallel-window-union-find.md). First-layer windows A_k commit
// the rounds [k (C + G), k (C + G) + C) and hold `buffer` (B) more rounds on each side; both of their time boundaries
// are open (edges out of the window go to the boundary vertex), and they decode the syndrome as measured, so they do not
// depend on each other and can be decoded at the same time. Seam windows hold the G rounds between two consecutive
// commit regions (and the rounds after the last one); both of their time boundaries are closed (edges into the
// committed regions are dropped), they decode the syndrome left by the first layer's commits, and they commit
// everything. A seam depends only on the two first-layer windows beside it. The constructor refuses a commit, buffer or
// gap shorter than the longest edge span (one round here), and a seam in which a detector that lost an edge at the seam's
// closed time boundary reaches no boundary vertex: its share of a chain crossing that boundary could not be cleared.
// That happens when the detector graph has no spatial boundary in the seam's rounds, e.g. with measurement errors only.
struct ParallelWindows {
    int commit{0}, buffer{0}, gap{0};
};

// Optional behaviour of StreamingUnionFind::decode.
//   scaled     re-weighted edges of this call (heralds): (edge index of global().edge, factor in [0, 1]), each edge once.
//              Every window that holds the edge decodes with the new length. Where a window folds several edges into
//              one (an edge into the future joins the window's boundary edge), the folded edge takes the smallest new
//              weight and is never made longer.
//   predecode  before union-find runs on a window, remove every isolated defect pair: two defects joined by an edge,
//              neither with another defect on any neighbouring vertex, and the edge no longer than the two defects'
//              boundary edges together. The pair's edge is its correction. This is the decision a per-vertex
//              combinational pre-decoder can take (docs/design/streaming-union-find-fpga.md); it is not what
//              union-find would always do, so the logical error can change.
//   count      fill StreamScratch::counts (operation counts per window) and StreamScratch::cleared
struct StreamOptions {
    const UnionFindDecoder::Scaled* scaled{nullptr};
    bool predecode{false};
    bool count{false};
};

class StreamingUnionFind {
public:
    // Sequential layout. det_round: round of each detector (0 .. max_round; the final data readout has the largest
    // round). Windows [t, t + window) at t = -offset, commit - offset, 2 commit - offset, ..., cut at round 0; each
    // depends on the one before it. offset (0 <= offset < commit) sets where the commit boundaries fall in the shot:
    // the first window commits commit - offset rounds. With offset 0 the windows start at 0, commit, 2 commit, ...
    template <class EdgeList>
    StreamingUnionFind(int n_det, const EdgeList& edges, const std::vector<int>& det_round, int window, int commit, int offset = 0)
        : N_(n_det), W_(window), C_(commit), O_(offset), round_(det_round), glob_(n_det, edges) {
        if (commit < 1 || window <= commit) throw std::runtime_error("StreamingUnionFind: needs 1 <= commit < window");
        if (offset < 0 || offset >= commit) throw std::runtime_error("StreamingUnionFind: needs 0 <= offset < commit");
        if (int(det_round.size()) != n_det) throw std::runtime_error("StreamingUnionFind: det_round size");
        R_ = 0; for (int r : det_round) R_ = std::max(R_, r);
        span_ = longest_span(edges, det_round);
        // a committed edge (it touches the first `commit` rounds) must end inside the window
        if (window - commit < span_)
            throw std::runtime_error("StreamingUnionFind: an edge spans " + std::to_string(span_) + " rounds, so the window needs window - commit >= " +
                                     std::to_string(span_) + " (got window " + std::to_string(window) + ", commit " + std::to_string(commit) + ")");
        std::vector<Spec> specs;
        for (int t = -O_;; t += C_) {
            const int first = std::max(t, 0);
            const bool last = t + W_ > R_;
            const int end = last ? R_ + 1 : t + W_;
            // the rounds before the window are committed (closed), the rounds after it are open; the carried syndrome
            specs.push_back({first, end, first, last ? end : t + C_, false, true, false, int(specs.size()) - 1, -1});
            if (last) break;
        }
        build(edges, specs);
    }
    // Parallel-window ("sandwich") layout (ParallelWindows above): first-layer windows first, in time order, then the
    // seams, in time order.
    template <class EdgeList>
    StreamingUnionFind(int n_det, const EdgeList& edges, const std::vector<int>& det_round, const ParallelWindows& p)
        : N_(n_det), W_(0), C_(p.commit), B_(p.buffer), G_(p.gap), parallel_(true), round_(det_round), glob_(n_det, edges) {
        // buffer >= 1: an edge committed by a first-layer window (it touches the commit region) stays inside that window;
        // gap >= 1: seams are not empty. Both must also be at least the longest edge span S (edge-span check below): an
        // edge that touches a commit region reaches at most S rounds out of it, so it stays inside the window's buffer
        // (buffer >= S) and never touches another commit region (gap >= S), and no edge is committed twice. The commit must
        // be at least S as well: an edge that reaches over a whole commit region has its ends in two seams, each of which
        // drops it, so no window would commit it.
        if (p.commit < 1 || p.buffer < 1 || p.gap < 1) throw std::runtime_error("StreamingUnionFind: parallel windows need commit, buffer and gap >= 1");
        if (int(det_round.size()) != n_det) throw std::runtime_error("StreamingUnionFind: det_round size");
        span_ = longest_span(edges, det_round);
        if (p.commit < span_ || p.buffer < span_ || p.gap < span_)
            throw std::runtime_error("StreamingUnionFind: an edge spans " + std::to_string(span_) + " rounds, so parallel windows need commit, buffer and gap >= " + std::to_string(span_) +
                                     " (got commit " + std::to_string(p.commit) + ", buffer " + std::to_string(p.buffer) + ", gap " + std::to_string(p.gap) + ")");
        R_ = 0; for (int r : det_round) R_ = std::max(R_, r);
        W_ = int(std::min<long long>(std::numeric_limits<int>::max(), (long long)p.commit + 2LL * p.buffer));
        // a commit, buffer or gap longer than the shot gives the same windows as one of R + 1 rounds: lay out with those,
        // so that no sum below can overflow
        const int C = std::min(p.commit, R_ + 1), B = std::min(p.buffer, R_ + 1), G = std::min(p.gap, R_ + 1);
        std::vector<Spec> a, specs;
        for (int c0 = 0; c0 <= R_; c0 += C + G) {
            const int c1 = std::min(c0 + C, R_ + 1);
            // both time boundaries open; the syndrome as measured; no dependency
            a.push_back({std::max(0, c0 - B), std::min(R_ + 1, c1 + B), c0, c1, true, true, true, -1, -1});
            if (c1 > R_) break;
        }
        specs = a;
        for (std::size_t k = 0; k < a.size(); ++k) {
            const int s = a[k].c1, e = k + 1 < a.size() ? a[k + 1].c0 : R_ + 1;
            if (s >= e) continue;
            // both time boundaries closed (the neighbouring commit regions are final); the carried syndrome; commits all
            specs.push_back({s, e, s, e, false, false, false, int(k), k + 1 < a.size() ? int(k + 1) : -1});
        }
        build(edges, specs);
    }
    int window() const { return W_; }   // sequential: the window; parallel: a first-layer window (commit + 2 buffer)
    int commit() const { return C_; }
    int offset() const { return O_; }   // sequential layout only (0 otherwise)
    bool parallel() const { return parallel_; }
    int buffer() const { return B_; }   // parallel layout only (0 otherwise)
    int gap() const { return G_; }      // parallel layout only (0 otherwise)
    int n_windows() const { return int(win_.size()); }
    // the whole detector graph, indexed as MatchingDecoder::union_find() is when both are built from the same edge list
    const UnionFindDecoder& global() const { return glob_; }
    // vertices and edges of the graph of window i (the boundary vertex not counted)
    int window_vertices(int i) const { return int(win_[std::size_t(i)].glob.size()); }
    int window_edges(int i) const { return int(win_[std::size_t(i)].uf.edge.size()); }
    // rounds whose correction window i makes final (the last window commits everything it holds)
    int committed_rounds(int i) const { const auto& w = win_[std::size_t(i)]; return w.c1 - w.c0; }
    // the rounds window i holds, [first, end), and the rounds it commits, [commit_first, commit_end)
    int window_first(int i) const { return win_[std::size_t(i)].t; }
    int window_end(int i) const { return win_[std::size_t(i)].e; }
    int commit_first(int i) const { return win_[std::size_t(i)].c0; }
    int commit_end(int i) const { return win_[std::size_t(i)].c1; }
    // the windows that must be decoded before window i (-1: none): the previous window in the sequential layout, the
    // two neighbouring first-layer windows for a seam
    std::pair<int, int> depends_on(int i) const { const auto& w = win_[std::size_t(i)]; return {w.dep0, w.dep1}; }
    // first-layer window of the parallel layout (decodes the syndrome as measured)
    bool first_layer(int i) const { return win_[std::size_t(i)].original; }
    // the most rounds one edge of the detector graph spans (0 if every edge stays within a round)
    int edge_span() const { return span_; }
    // the most windows that commit one edge of the detector graph (a window commits the edges that touch its commit
    // region). The parallel layout refuses a layout where it is more than 1.
    int max_edge_commits() const { return max_commits_; }
    // the window that commits edge g of global() when the edge is in its correction (the first one, should
    // max_edge_commits() be more than 1), or -1 if no window can
    int committing_window(int g) const { return committer_[std::size_t(g)]; }

    // predicted logical flip; the committed correction is left in ws.committed
    int decode(const std::vector<int>& defects, StreamScratch& ws) const { return decode(defects, ws, StreamOptions{}); }
    int decode(const std::vector<int>& defects, StreamScratch& ws, const StreamOptions& opt) const {
        ws.syn.assign(std::size_t(N_), 0);
        for (int d : defects) ws.syn[std::size_t(d)] ^= 1;
        ws.committed.clear(); ws.window_s_max = 0; ws.window_s_sum = 0; ws.windows = 0;
        int parity = 0;
        if (ws.uf.size() != win_.size()) ws.uf.assign(win_.size(), UFScratch{});
        if (opt.count) { ws.counts.assign(win_.size(), UFOpCounts{}); ws.cleared.assign(win_.size(), 0); }
        // heralds: the re-weighted edges of each window
        if (ws.wscaled.size() != win_.size()) ws.wscaled.assign(win_.size(), {});
        for (int wi : ws.wscaled_used) ws.wscaled[std::size_t(wi)].clear();
        ws.wscaled_used.clear();
        if (opt.scaled)
            for (const auto& [g, f] : *opt.scaled) {
                const double wg = f * glob_.edge[std::size_t(g)].w;
                for (int i = g_off_[std::size_t(g)]; i < g_off_[std::size_t(g) + 1]; ++i) {
                    const auto [wi, k] = g_ent_[std::size_t(i)];
                    const double fl = wg / win_[std::size_t(wi)].uf.edge[std::size_t(k)].w;
                    if (fl >= 1.0) continue;
                    auto& v = ws.wscaled[std::size_t(wi)];
                    if (v.empty()) ws.wscaled_used.push_back(wi);
                    auto it = std::find_if(v.begin(), v.end(), [k = k](const std::pair<int, double>& x) { return x.first == k; });
                    if (it == v.end()) v.push_back({k, fl}); else it->second = std::min(it->second, fl);
                }
            }
        // first-layer windows of the parallel layout decode the syndrome as measured, whatever was committed before them
        if (has_original_) ws.orig = ws.syn;
        for (std::size_t wi = 0; wi < win_.size(); ++wi) {
            const Win& w = win_[wi];
            UFScratch& us = ws.uf[wi];
            const auto t0 = std::chrono::steady_clock::now();
            const int nl = int(w.glob.size());
            const std::vector<std::uint8_t>& src = w.original ? ws.orig : ws.syn;
            ws.def.clear();
            for (std::size_t i = 0; i < w.glob.size(); ++i) if (src[std::size_t(w.glob[i])]) ws.def.push_back(int(i));
            auto apply = [&](int k) {   // a correction edge of this window: commit it if it touches the commit region
                const auto& e = w.uf.edge[std::size_t(k)];
                const int ga = e.u < nl ? w.glob[std::size_t(e.u)] : -1, gb = e.v < nl ? w.glob[std::size_t(e.v)] : -1;
                if (!touches_commit(w, ga, gb)) return false;
                parity ^= e.obs;
                for (int g : {ga, gb}) if (g >= 0) ws.syn[std::size_t(g)] ^= 1;
                ws.committed.push_back({ga >= 0 ? ga : gb, ga >= 0 ? gb : -1});
                return true;
            };
            const bool had = !ws.def.empty();
            const long n_def = long(ws.def.size());
            if (opt.predecode && ws.def.size() >= 2) {
                // isolated pairs: partner[v] = the edge to the only defect neighbour of v (-1 none, -2 several)
                ws.lsyn.assign(std::size_t(nl), 0); ws.partner.assign(std::size_t(nl), -1);
                for (int v : ws.def) ws.lsyn[std::size_t(v)] = 1;
                for (int v : ws.def)
                    for (int k : w.uf.incident(v)) {
                        const auto& e = w.uf.edge[std::size_t(k)];
                        const int o = e.u == v ? e.v : e.u;
                        if (o < nl && ws.lsyn[std::size_t(o)]) ws.partner[std::size_t(v)] = ws.partner[std::size_t(v)] == -1 ? k : -2;
                    }
                ws.ndef.clear();
                for (int v : ws.def) {
                    const int k = ws.partner[std::size_t(v)];
                    bool pair = false;
                    if (k >= 0) {
                        const auto& e = w.uf.edge[std::size_t(k)];
                        const int o = e.u == v ? e.v : e.u;
                        pair = ws.partner[std::size_t(o)] == k && e.len <= w.bnd_len[std::size_t(v)] + w.bnd_len[std::size_t(o)];
                        if (pair && v < o) {
                            const bool done = apply(k);
                            if (opt.count) { ws.counts[wi].pre_pairs += 1; ws.counts[wi].commits += done; }
                        }
                    }
                    if (!pair) ws.ndef.push_back(v);
                }
                ws.def.swap(ws.ndef);
            }
            if (opt.count) { ws.cleared[wi] = !had ? 0 : ws.def.empty() ? 1 : 2; ws.counts[wi].loads = n_def; }
            if (!ws.def.empty()) {
                const UnionFindDecoder::Scaled* sc = ws.wscaled[wi].empty() ? nullptr : &ws.wscaled[wi];
                if (opt.count) { w.uf.decode_counted(ws.def, us, ws.counts[wi], sc); ws.counts[wi].loads = n_def; }
                else w.uf.decode(ws.def, us, sc);
                for (int k : us.correction) {
                    const bool done = apply(k);
                    if (opt.count) ws.counts[wi].commits += done;
                }
            }
            const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            ws.window_s_max = std::max(ws.window_s_max, dt); ws.window_s_sum += dt; ++ws.windows;
        }
        ws.residual = int(std::count(ws.syn.begin(), ws.syn.end(), std::uint8_t(1)));
        return parity;
    }

private:
    // a window: rounds [t, e), commit [c0, c1); edges into rounds before t (after e) go to the boundary vertex if
    // past_open (future_open) and are dropped otherwise; `original`: decodes the syndrome as measured
    struct Spec { int t, e, c0, c1; bool past_open, future_open, original; int dep0, dep1; };
    struct Win {
        int t{0}, e{0}, c0{0}, c1{0}, dep0{-1}, dep1{-1};
        bool original{false};
        std::vector<int> glob; UnionFindDecoder uf; std::vector<long long> bnd_len;
    };
    int N_, W_, C_, O_{0}, B_{0}, G_{0}, R_{0}, span_{0}, max_commits_{0};
    bool parallel_{false}, has_original_{false};
    std::vector<int> round_;
    UnionFindDecoder glob_;
    std::vector<Win> win_;
    std::vector<int> g_off_;                       // global edge -> its (window, local edge) entries in g_ent_
    std::vector<std::pair<int, int>> g_ent_;
    std::vector<int> committer_;                   // global edge -> the window that commits it (-1: none)

    // does an edge with the global ends ga and gb (-1: none) touch the commit region of window w: then w commits it
    bool touches_commit(const Win& w, int ga, int gb) const {
        for (int g : {ga, gb}) if (g >= 0 && round_[std::size_t(g)] >= w.c0 && round_[std::size_t(g)] < w.c1) return true;
        return false;
    }
    // the most rounds an edge (a, b) of the list spans; a boundary edge spans none
    template <class EdgeList>
    static int longest_span(const EdgeList& edges, const std::vector<int>& det_round) {
        int s = 0;
        for (const auto& e : edges) {
            if (e.b < 0) continue;
            const int d = det_round[std::size_t(e.a)] - det_round[std::size_t(e.b)];
            s = std::max(s, d < 0 ? -d : d);
        }
        return s;
    }
    // where an edge end lies for a window: 0 inside, 1 the boundary vertex (kept as a boundary edge), 2 dropped
    static int place(int round, const Spec& s, bool& inside) {
        inside = round >= s.t && round < s.e;
        if (inside) return 0;
        if (round < s.t) return s.past_open ? 1 : 2;
        return s.future_open ? 1 : 2;
    }
    template <class EdgeList>
    void build(const EdgeList& edges, const std::vector<Spec>& specs) {
        const int n_det = N_;
        struct E { int a, b; std::uint8_t obs; double p; };   // obs: the edge's logical-flip bit, or a mask of up to 8 observables
        std::vector<std::vector<std::pair<int, int>>> in_window(glob_.edge.size());   // global edge -> (window, local edge)
        // an edge (a, b; b < 0 the boundary) in window s: 1 kept, with local ends (la, lb), -1 the boundary vertex; 0 no
        // end in the window; 2 cut: one end inside (la), the other in a closed region, so the edge is dropped
        auto map_edge = [&](const Spec& s, const std::vector<int>& local, int a, int b, int& la, int& lb) {
            bool ina = false, inb = false;
            const int pa = place(round_[std::size_t(a)], s, ina);
            const int pb = b < 0 ? 1 : place(round_[std::size_t(b)], s, inb);
            if (pa != 0 && pb != 0) return 0;
            if (pa == 2 || pb == 2) { la = pa == 0 ? local[std::size_t(a)] : local[std::size_t(b)]; return 2; }
            la = pa == 0 ? local[std::size_t(a)] : -1;
            lb = pb == 0 ? local[std::size_t(b)] : -1;
            if (la < 0) std::swap(la, lb);
            return 1;
        };
        for (const Spec& s : specs) {
            Win w; w.t = s.t; w.e = s.e; w.c0 = s.c0; w.c1 = s.c1; w.dep0 = s.dep0; w.dep1 = s.dep1; w.original = s.original;
            has_original_ = has_original_ || s.original;
            std::vector<int> local(std::size_t(n_det), -1);
            for (int d = 0; d < n_det; ++d) if (round_[std::size_t(d)] >= s.t && round_[std::size_t(d)] < s.e) { local[std::size_t(d)] = int(w.glob.size()); w.glob.push_back(d); }
            std::vector<E> le;
            const int nl = int(w.glob.size());
            std::vector<std::uint8_t> cut(std::size_t(nl), 0);   // lost an edge to a closed side
            for (const auto& e : edges) {
                int la = -1, lb = -1;
                const int m = map_edge(s, local, e.a, e.b, la, lb);
                if (m == 1) le.push_back({la, lb, std::uint8_t(e.obs), e.p});
                else if (m == 2) cut[std::size_t(la)] = 1;
            }
            w.uf = UnionFindDecoder(nl, le);
            // seam-connectivity check: in a window with both time boundaries closed, a detector cut off at a closed
            // boundary can be left an odd share of a chain that crosses it (a first-layer window's commit toggles it), so
            // its part of the graph must reach the boundary vertex: union-find cannot clear an odd cluster that reaches no
            // boundary. A part without such a detector is a whole component of the detector graph, whose parity is even.
            if (!s.past_open && !s.future_open) {
                std::vector<int> up(std::size_t(nl) + 1);
                for (int v = 0; v <= nl; ++v) up[std::size_t(v)] = v;
                auto root = [&](int v) { while (up[std::size_t(v)] != v) { up[std::size_t(v)] = up[std::size_t(up[std::size_t(v)])]; v = up[std::size_t(v)]; } return v; };
                for (const auto& e : w.uf.edge) up[std::size_t(root(e.u))] = root(e.v);
                for (int v = 0; v < nl; ++v)
                    if (cut[std::size_t(v)] && root(v) != root(nl))
                        throw std::runtime_error("StreamingUnionFind: the seam window of rounds " + std::to_string(s.t) + " to " + std::to_string(s.e - 1) +
                                                 " has a part of its graph with no edge to the boundary (detector " + std::to_string(w.glob[std::size_t(v)]) +
                                                 ", cut off at the seam's closed time boundary), so a syndrome left there could not be cleared");
            }
            // the window's edge of each global edge (heralds), and each vertex's boundary edge (pre-decoder)
            for (std::size_t g = 0; g < glob_.edge.size(); ++g) {
                const auto& ge = glob_.edge[g];
                int la = -1, lb = -1;
                if (map_edge(s, local, ge.u, ge.v == N_ ? -1 : ge.v, la, lb) != 1) continue;
                const int k = w.uf.edge_index(la, lb);
                if (k >= 0) in_window[g].push_back({int(win_.size()), k});
            }
            w.bnd_len.assign(std::size_t(nl), std::numeric_limits<long long>::max() / 4);
            for (const auto& e : w.uf.edge) if (e.v == nl) w.bnd_len[std::size_t(e.u)] = e.len;
            win_.push_back(std::move(w));
        }
        g_off_.assign(glob_.edge.size() + 1, 0);
        for (std::size_t g = 0; g < in_window.size(); ++g) { g_off_[g + 1] = g_off_[g] + int(in_window[g].size()); for (const auto& x : in_window[g]) g_ent_.push_back(x); }
        // commit-once check: count the windows that commit each edge of the detector graph (a correction that two windows
        // both applied would cancel itself in the carried syndrome)
        max_commits_ = 0;
        committer_.assign(in_window.size(), -1);
        for (std::size_t g = 0; g < in_window.size(); ++g) {
            int n = 0;
            for (int i = g_off_[g]; i < g_off_[g + 1]; ++i) {
                const auto [wi, k] = g_ent_[std::size_t(i)];
                const Win& w = win_[std::size_t(wi)];
                const auto& e = w.uf.edge[std::size_t(k)];
                const int nl = int(w.glob.size());
                if (!touches_commit(w, e.u < nl ? w.glob[std::size_t(e.u)] : -1, e.v < nl ? w.glob[std::size_t(e.v)] : -1)) continue;
                if (n++ == 0) committer_[g] = wi;
            }
            max_commits_ = std::max(max_commits_, n);
        }
        if (parallel_ && max_commits_ > 1) throw std::runtime_error("StreamingUnionFind: this layout commits an edge in " + std::to_string(max_commits_) + " windows");
    }
};

} // namespace qpuforge
