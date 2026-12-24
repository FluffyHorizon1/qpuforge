// Windowed decoding of lattice-surgery operations: when is each outcome final, and what does deciding early cost?
// (surgery_stream.hpp, docs/design/windowed-surgery-decoding.md)
//
//   surgery_stream_study [shots] [--out DIR] [--cache FILE] [--smoke]     (review_io.hpp; default 100000 shots per point)
//
// Writes results/surgery_stream_study.txt and results/surgery_stream_study.json (or into DIR). Beta-1 physics; d rounds
// of separate patches, d merged rounds per merge, d rounds after the split, so that a window fits on both sides of every
// phase boundary (surgery_study has 1 round before and after).
//   1. each operation at d = 3 and 5 (the CNOT with shots / 2; also the ZZ measurement at d = 7, shots / 2): its joint
//      graph, the rounds whose edges carry each decoded observable, and on the same shots, against batch union-find on
//      the joint graph:
//        step 1, L   windows that commit one round and hold L more: every correction is made with L rounds of look-ahead,
//                    except in the last window, which commits its L + 1 rounds together with the readout
//        prefix, L   for a merge outcome: everything up to L rounds past the last edge that carries it in one window, so
//                    that nothing before was committed early
//        2d/d        sliding windows of 2d rounds that commit d, at every offset of the commit boundaries (d = 7: offset 0
//                    and the one with a boundary right after the last edge that carries the merge outcome)
//        d/d/d       parallel windows (commit, buffer and gap of d rounds; not at d = 7)
//      L stops where the merge outcome would be decided with the readout: later rounds would be idle rounds as before
//      with the time at which each outcome is final: for a decoder that takes no time and for the two decoder models of
//      docs/design/streaming-union-find-fpga.md
//   2. the price of a round of waiting: the logical error per round of an idle patch, in both bases, from memory
//      experiments on the same physics with batch union-find
//   3. both together: what it costs a step that waits for the merge outcome to decide it with L rounds of look-ahead,
//      as the errors it adds to batch union-find's plus the logical errors of the patches that wait
// Everything here is a simulation; the decoder times are a cost model, not a synthesis or a measurement.
#include "qpuforge/qpuforge.hpp"
#include "review_io.hpp"
#include <cstdarg>
#include <fstream>
#include <map>
#include <set>

using namespace qpuforge;

static std::FILE* g_txt = nullptr;
static void out(const char* fmt, ...) {
    char buf[4096];
    va_list ap; va_start(ap, fmt); std::vsnprintf(buf, sizeof buf, fmt, ap); va_end(ap);
    std::fputs(buf, stdout); std::fflush(stdout);
    if (g_txt) { std::fputs(buf, g_txt); std::fflush(g_txt); }
}

struct Job { std::string op, in; int kind; };
static std::string label(const Job& j) { return (j.op == "zz" ? "ZZ |" : j.op == "xx" ? "XX |" : "CNOT |") + j.in + ">"; }
struct Layout { std::string family; int look_ahead{-1}; StreamingUnionFind S; };   // look_ahead: rounds held past the committed ones (-1: not a sweep)

static double sem(double p, long n) { return n > 0 ? std::sqrt(std::max(p * (1 - p), 0.0) / double(n)) : 0.0; }
static std::string rate(long errors, long n) {   // no error seen: the count, not a rate with a standard error of zero
    char c[64];
    if (errors) std::snprintf(c, sizeof c, "%.3e +- %.1e", double(errors) / double(n), sem(double(errors) / double(n), n));
    else std::snprintf(c, sizeof c, "0 of %ld shots", n);
    return c;
}
static Json stats(const StreamProfile::Hist& h, double scale) {
    Json s = Json::object();
    s.set("mean", StreamProfile::mean(h) * scale); s.set("p999", double(StreamProfile::quantile(h, 0.999)) * scale); s.set("max", double(StreamProfile::max(h)) * scale);
    return s;
}

int main(int argc, char** argv) {
    const auto t_start = std::chrono::steady_clock::now();
    const auto opt = review::parse(argc, argv, 100000);
    if (opt.shots < 2) { std::fprintf(stderr, "surgery_stream_study: needs at least 2 shots per point\n"); return 1; }
    const std::string txt_path = opt.path("results/surgery_stream_study.txt"), json_path = opt.path("results/surgery_stream_study.json");
    g_txt = std::fopen(txt_path.c_str(), "w");
    if (!g_txt) { std::fprintf(stderr, "cannot write %s\n", txt_path.c_str()); return 1; }
    const std::vector<int> dists = opt.smoke ? std::vector<int>{3} : std::vector<int>{3, 5};
    UFCostModel none; none.name = "no decode time"; none.empty = none.cleared = none.fixed = 0;
    for (long& v : none.per) v = 0;
    const std::vector<UFCostModel> models = {none, UFCostModel::serial_bram(), UFCostModel::parallel_growth()};
    const std::vector<int> units = {1, 3};
    const double us_per_cycle = 1.0 / none.clock_mhz;

    out("qpuforge: windowed union-find decoding of lattice-surgery operations (surgery_stream.hpp)\n");
    out("Beta-1 physics; d rounds of separate patches, d merged rounds per merge, d rounds after the split; %ld shots per point (half for the CNOT and at d = 7)\n", opt.shots);
    out("Rounds are counted from 0; the final readout of the patches is the last one. Every layout and batch union-find decode the same shots.\n");
    out("Errors: probability that the decoded value is wrong; x: over batch union-find on the same shots; (+a -b): shots only this layout, only batch gets wrong.\n");
    out("\"final\": the last round that must have been measured before the value can no longer change, relative to the last merged round (+1: one round later).\n");
    out("Layouts: W/C+O sliding windows of W rounds that commit C, commit boundaries at the rounds k C - O (O rounds earlier); \"aligned\": a boundary right after the last edge\n");
    out("that carries the merge outcome; \"prefix, L\": one window up to L rounds past that edge; \"step 1, L\": 1+L/1; par C/B/G parallel windows (commit, buffer, gap).\n");
    out("The last window of \"step 1, L\" commits its L + 1 rounds together with the readout: at small L its columns for the patches understate the cost per round of a longer program.\n");
    out("Decoder models at %.0f MHz: S serial, block RAM; P parallel growth (docs/design/streaming-union-find-fpga.md), units idle at the start of the shot.\n", none.clock_mhz);
    out("Work: decode cycles of all windows as a share of the program's duration (one unit), S / P. Above 100 %% the decoder falls behind for as long as the program runs:\n");
    out("its times, marked *, are set by the rounds since the idle start (d before the merge) and have no steady state.\n");

    // an outcome decided with L rounds of look-ahead: shots wrong; those only this layout, only batch gets wrong; its final round after the last
    // merged one; and the wait after the end of the merge in ns, model P, mean over the shots (no wait if it is final before)
    struct Sweep { int L; long errors, worse, better; int final; double wait_ns; };
    struct Decision { std::string op, name; int d; char basis; long shots, batch; std::vector<Sweep> at; };
    std::vector<Decision> decisions;
    Json jruns = Json::array();
    bool ok = true;

    auto run_point = [&](const Job& jb, int d, const ChipDesign& D, const ChipReport& R, long shots, bool sweeps_only) {
        const auto t0 = std::chrono::steady_clock::now();
        SurgeryRounds rr; rr.pre = d; rr.post = d;
        const auto E = surgery_experiment(jb.op, d, jb.in, 0, rr);
        const auto M = prepare_surgery(D, R, noise_model(D, R), E, surgery_decode_basis(E));
        const auto A = surgery_arrival(M, D.t_readout_ns);
        const std::size_t no = M.obs.size();
        const int RT = E.total_rounds, N = M.jdem.n_det;
        const auto& rd = M.view.detector_round;
        const std::uint64_t seed = std::uint64_t(7000 + 100 * d + 10 * jb.kind);
        // the merge outcome is an observable of its own in the ZZ and XX measurements (the CNOT's outputs absorb theirs)
        int mk = -1;
        for (std::size_t k = 0; k < no; ++k) if (E.observables[std::size_t(M.obs[k])].name.rfind("m_", 0) == 0) mk = int(k);
        const int split = E.phase_first_round[2], last_merged = split - 1;
        // the merge ends when every face of its last round has been measured, whichever type it is
        double merge_end = 0;
        for (const auto& [key, bit] : E.face_bit) if (key.second == last_merged) merge_end = std::max(merge_end, A.bit_ns[std::size_t(bit)]);
        const double round_ns = A.round_ns[std::size_t(RT) - 1] / double(RT);
        int long_edges = 0, span = 0; double long_p = 0;
        for (const auto& e : M.jdem.edges) if (e.b >= 0) {
            const int s = std::abs(rd[std::size_t(e.a)] - rd[std::size_t(e.b)]);
            span = std::max(span, s);
            if (s > 1) { ++long_edges; long_p += e.p; }
        }

        std::vector<Layout> lays;
        lays.push_back({"whole shot", -1, surgery_stream_decoder(M, RT + 1 + std::max(span, 1), RT + 1)});
        const auto whole = surgery_stream_info(M, lays[0].S, &A);
        std::vector<int> Ls;
        for (int L = std::max(span, 1); L <= 2 * d - 2; ++L) if (L <= d + 1 || L % 2 == 0) Ls.push_back(L);   // a window must look ahead at least as far as an edge spans
        for (int L : Ls) lays.push_back({"step 1", L, surgery_stream_decoder(M, 1 + L, 1)});
        // the first merge starts at round d and its outcome is carried by edges up to round d + 1: a commit boundary after that round
        const int first_commit = d + 2, aligned = (d - first_commit % d) % d;
        if (mk >= 0) {
            if (whole.last_edge_round[std::size_t(mk)] + 1 != first_commit) { std::fprintf(stderr, "%s d=%d: the merge outcome's last edge is not where it should be\n", label(jb).c_str(), d); std::exit(1); }
            for (int L : Ls) lays.push_back({"prefix", L, surgery_stream_decoder(M, first_commit + L, first_commit)});
        }
        for (int o = 0; o < d; ++o) if (!sweeps_only || o == 0 || o == aligned) lays.push_back({"sliding 2d/d", -1, surgery_stream_decoder(M, 2 * d, d, o)});
        if (!sweeps_only) lays.push_back({"parallel d/d/d", -1, surgery_stream_decoder(M, ParallelWindows{d, d, d})});
        std::vector<const StreamingUnionFind*> ptr;
        for (const auto& l : lays) ptr.push_back(&l.S);
        SurgeryStreamOptions so; so.models = models; so.arrival = &A; so.units = units;
        const auto r = run_surgery_stream(M, ptr, shots, seed, so);
        const auto& b = r[0];
        ok = ok && r[0].differ == 0;
        for (const auto& x : r) ok = ok && x.residual_shots == 0;

        out("\n%s, d = %d: %d qubits, %d rounds and the readout in %.2f us (%.0f ns per round); ", label(jb).c_str(), d, E.circuit.n, RT, M.prog.duration_ns / 1e3, round_ns);
        out("merged in rounds");
        for (std::size_t p = 1; p + 1 < E.phase_first_round.size(); ++p) out("%s %d-%d", p > 1 ? "," : "", E.phase_first_round[p], E.phase_first_round[p + 1] - 1);
        out("\n   joint graph: %d detectors, %zu edges, the longest over %d round%s", N, M.jdem.edges.size(), span, span == 1 ? "" : "s");
        if (long_edges) out(" (%d such, summed p %.1e)", long_edges, long_p);
        out("; seed %llu, %ld shots\n   carried by edges of rounds:", (unsigned long long)seed, shots);
        for (std::size_t k = 0; k < no; ++k) out("%s %s %d-%d", k ? "," : "", b.names[k].c_str(), whole.first_edge_round[k], whole.last_edge_round[k]);
        out("\n   batch union-find:");
        for (std::size_t k = 0; k < no; ++k) out("%s %s wrong %s", k ? "," : "", b.names[k].c_str(), rate(b.batch_errors[k], shots).c_str());
        out("; any %s; one window over the whole shot: %ld shots differ\n", rate(b.batch_any, shots).c_str(), b.differ);
        if (mk >= 0) out("   %s: its own bits are measured at %.2f us, the merge ends (every face of its last round measured) at %.2f us, the program (patches read out) at %.2f us\n",
                         b.names[std::size_t(mk)].c_str(), A.observable_ns[std::size_t(mk)] / 1e3, merge_end / 1e3, M.prog.duration_ns / 1e3);
        if (mk >= 0 && Ls.front() > d - 2) out("   no row decides with the last merged round (L = %d): a window must look ahead %d rounds here, as far as the longest edge\n", d - 2, Ls.front());

        const auto ratio = [](long a, long c) { char s[32]; if (c > 0) std::snprintf(s, sizeof s, "x%.3f", double(a) / double(c)); else std::snprintf(s, sizeof s, "x  -"); return std::string(s); };
        const auto dec_us = [&](const SurgeryStreamResult& x, std::size_t m, std::size_t u, int k) { return StreamProfile::mean(x.decision_cycles[x.at(m, u, std::size_t(k))]) * us_per_cycle; };
        const auto dec_q = [&](const SurgeryStreamResult& x, std::size_t m, std::size_t u, int k) { return double(StreamProfile::quantile(x.decision_cycles[x.at(m, u, std::size_t(k))], 0.999)) * us_per_cycle; };
        const auto load = [&](const SurgeryStreamResult& x, std::size_t m) { return StreamProfile::mean(x.window_cycles[m]) * double(x.n_windows) / (M.prog.duration_ns * 1e-3 * none.clock_mhz); };
        out("   %-22s", "windows (rounds)");
        if (mk >= 0) out(" final  ");
        for (std::size_t k = 0; k < no; ++k) out(" %-26s", (b.names[k] + " wrong, x batch").c_str());
        out(" any x batch (+a -b)       work S / P\n");
        for (std::size_t l = 1; l < r.size(); ++l) {
            const auto I = surgery_stream_info(M, lays[l].S, &A);
            const auto& x = r[l];
            char tag[32] = "";
            if (lays[l].look_ahead >= 0) std::snprintf(tag, sizeof tag, "%s, L %2d", lays[l].family.c_str(), lays[l].look_ahead);
            else if (lays[l].S.offset() == aligned && !x.parallel && mk >= 0) std::snprintf(tag, sizeof tag, "aligned");
            out("   %-9s %-12s", surgery_stream_name(lays[l].S).c_str(), tag);
            if (mk >= 0) out(" %+4d   ", I.final_round[std::size_t(mk)] - last_merged);
            for (std::size_t k = 0; k < no; ++k) {
                const double p = double(x.errors[k]) / double(shots);
                char c[64]; std::snprintf(c, sizeof c, "%.3e %s", p, ratio(x.errors[k], b.batch_errors[k]).c_str());
                out(" %-26s", c);
            }
            char c[64]; std::snprintf(c, sizeof c, "%s (+%ld -%ld)", ratio(x.any_errors, x.batch_any).c_str(), x.any_worse, x.any_better);
            out(" %-25s %3.0f%% / %2.0f%%\n", c, 100 * load(x, 1), 100 * load(x, 2));
        }
        // decision times of the merge outcome (after the end of the merge) and of the last outcome (after the end of the program)
        out("   time until the value is final, mean / 99.9th percentile, us: %safter the end of the program\n", mk >= 0 ? "the merge outcome after the end of the merge | the last outcome " : "the last outcome ");
        for (std::size_t l = 1; l < r.size(); ++l) {
            if (lays[l].family == "prefix") continue;
            const auto& x = r[l];
            out("   %-12s", surgery_stream_name(lays[l].S).c_str());
            const std::vector<std::size_t> us = x.parallel ? std::vector<std::size_t>{0, 1} : std::vector<std::size_t>{0};
            for (std::size_t u : us) {
                if (u) out("               ");
                if (x.parallel) out(" K=%d", units[u]);
                const char late = load(x, 1) > units[u] ? '*' : ' ';
                if (mk >= 0) out("  no decode time %+6.2f,  S %+6.2f / %+6.2f%c,  P %+6.2f / %+6.2f |", dec_us(x, 0, u, mk) - merge_end / 1e3, dec_us(x, 1, u, mk) - merge_end / 1e3, dec_q(x, 1, u, mk) - merge_end / 1e3, late,
                                 dec_us(x, 2, u, mk) - merge_end / 1e3, dec_q(x, 2, u, mk) - merge_end / 1e3);
                double v[4] = {0, 0, 0, 0};
                for (std::size_t k = 0; k < no; ++k) { v[0] = std::max(v[0], dec_us(x, 1, u, int(k))); v[1] = std::max(v[1], dec_q(x, 1, u, int(k))); v[2] = std::max(v[2], dec_us(x, 2, u, int(k))); v[3] = std::max(v[3], dec_q(x, 2, u, int(k))); }
                const double e = M.prog.duration_ns / 1e3;
                out("  S %5.2f / %5.2f%c,  P %5.2f / %5.2f\n", v[0] - e, v[1] - e, late, v[2] - e, v[3] - e);
            }
        }
        if (mk >= 0) {
            Decision q; q.op = label(jb); q.name = b.names[std::size_t(mk)]; q.d = d; q.basis = M.basis; q.shots = shots; q.batch = b.batch_errors[std::size_t(mk)];
            for (std::size_t l = 1; l < r.size(); ++l) if (lays[l].family == "prefix") {
                double wait = 0; long n = 0;
                for (const auto& [v, c] : r[l].decision_cycles[r[l].at(2, 0, std::size_t(mk))]) { wait += double(c) * std::max(double(v) * 1e3 * us_per_cycle - merge_end, 0.0); n += c; }
                q.at.push_back({lays[l].look_ahead, r[l].errors[std::size_t(mk)], r[l].worse[std::size_t(mk)], r[l].better[std::size_t(mk)],
                                surgery_stream_info(M, lays[l].S).final_round[std::size_t(mk)] - last_merged, wait / double(n)});
            }
            decisions.push_back(q);
        }

        Json j = Json::object();
        j.set("op", jb.op); j.set("inputs", jb.in); j.set("d", d); j.set("seed", double(seed)); j.set("shots", double(shots));
        j.set("qubits", E.circuit.n); j.set("rounds", RT); j.set("duration_ns", M.prog.duration_ns); j.set("round_ns", round_ns);
        if (mk >= 0) j.set("merge_end_ns", merge_end);   // (the CNOT has two merges and no outcome to wait for)
        Json ph = Json::array(); for (int f : E.phase_first_round) ph.push(f);
        j.set("phase_first_round", ph);
        j.set("detectors", N); j.set("edges", int(M.jdem.edges.size())); j.set("longest_edge_rounds", span); j.set("edges_over_two_rounds", long_edges); j.set("edges_over_two_rounds_p", long_p);
        Json jo = Json::array();
        for (std::size_t k = 0; k < no; ++k) {
            Json o = Json::object();
            o.set("name", b.names[k]); o.set("own_bits_ns", A.observable_ns[k]); o.set("first_edge_round", whole.first_edge_round[k]); o.set("last_edge_round", whole.last_edge_round[k]);
            o.set("batch_errors", double(b.batch_errors[k]));
            jo.push(o);
        }
        j.set("observables", jo); j.set("batch_any_errors", double(b.batch_any));
        Json jl = Json::array();
        for (std::size_t l = 0; l < r.size(); ++l) {
            const auto I = surgery_stream_info(M, lays[l].S, &A);
            const auto& x = r[l];
            Json o = Json::object();
            o.set("family", lays[l].family); o.set("name", surgery_stream_name(lays[l].S));
            if (lays[l].look_ahead >= 0) o.set("look_ahead", lays[l].look_ahead);
            if (x.parallel) { o.set("commit", x.commit); o.set("buffer", x.buffer); o.set("gap", x.gap); }
            else { o.set("window", x.window); o.set("commit", x.commit); o.set("offset", x.offset); }
            o.set("windows", x.n_windows);
            Json ob = Json::array();
            for (std::size_t k = 0; k < no; ++k) {
                Json e = Json::object();
                e.set("name", x.names[k]); e.set("errors", double(x.errors[k])); e.set("worse_than_batch", double(x.worse[k])); e.set("better_than_batch", double(x.better[k]));
                e.set("final_round", I.final_round[k]); e.set("final_ns", I.final_ns[k]);
                Json mj = Json::object();
                for (std::size_t m = 1; m < models.size(); ++m) {
                    Json uj = Json::array();
                    for (std::size_t u = 0; u < (x.parallel ? units.size() : 1); ++u) { Json w = stats(x.decision_cycles[x.at(m, u, k)], 1e3 * us_per_cycle); w.set("units", units[u]); uj.push(w); }
                    mj.set(models[m].name, uj);
                }
                e.set("decision_ns", mj);
                ob.push(e);
            }
            o.set("observables", ob);
            o.set("any_errors", double(x.any_errors)); o.set("any_worse_than_batch", double(x.any_worse)); o.set("any_better_than_batch", double(x.any_better));
            o.set("differ_from_batch", double(x.differ)); o.set("residual_shots", double(x.residual_shots)); o.set("empty_windows", double(x.windows_empty) / double(std::max(x.windows, 1L)));
            Json wj = Json::object();
            for (std::size_t m = 1; m < models.size(); ++m) { Json w = stats(x.window_cycles[m], 1.0); w.set("work_fraction_of_program", load(x, m)); wj.set(models[m].name, w); }
            o.set("window_cycles", wj);
            jl.push(o);
        }
        j.set("layouts", jl);
        jruns.push(j);
        std::fprintf(stderr, "[%s d=%d: %.0f s]\n", label(jb).c_str(), d, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    };

    // ---------------------------------------------------------------- 1. the operations
    out("\n1. Operations\n");
    const std::vector<Job> jobs = {{"zz", "00", 0}, {"zz", "++", 2}, {"xx", "++", 1}, {"cnot", "00", 3}, {"cnot", "++", 4}};
    const auto chip_of = [&](const std::string& op, int d) {
        auto D = surgery_chip(surgery_experiment(op, d, "00").sched.lat, "beta1");
        auto R = analyze(D);
        if (D.coupler.physical) calibrate_chip_cz(D, R, false, opt.cache);
        return std::make_pair(std::move(D), std::move(R));
    };
    for (int d : dists) {
        std::string op;
        std::pair<ChipDesign, ChipReport> chip;
        for (const auto& jb : jobs) {
            if (jb.op != op) { chip = chip_of(jb.op, d); op = jb.op; }   // one chip per lattice: the inputs of an operation share it
            run_point(jb, d, chip.first, chip.second, jb.op == "cnot" ? std::max(opt.shots / 2, 1L) : opt.shots, false);
        }
    }
    if (!opt.smoke) { const auto chip = chip_of("zz", 7); run_point(jobs[0], 7, chip.first, chip.second, std::max(opt.shots / 2, 1L), true); }

    // ---------------------------------------------------------------- 2. the price of a round of waiting
    const int mem_rounds = opt.smoke ? 10 : 50;
    out("\n2. The price of waiting: logical error per round of an idle Beta-1 patch, memory experiments of %d rounds, batch union-find\n", mem_rounds);
    struct Price { double z{0}, x{0}, both{0}, err{0}, round_ns{0}; };   // per round of round_ns: flips of the Z and of the X logical, their sum and its standard error
    std::map<int, Price> price;
    Json jw = Json::array();
    for (int d : opt.smoke ? std::vector<int>{3} : std::vector<int>{3, 5, 7}) {
        const long mem_shots = opt.smoke ? opt.shots : d == 7 ? 50000 : 100000;
        const auto D = beta1(d); auto R = analyze(D);
        if (D.coupler.physical) calibrate_chip_cz(D, R, false, opt.cache);
        const auto nm = noise_model(D, R);
        FrameRunOptions fo; fo.method = DecodeMethod::UnionFind;
        Price p; double var = 0;
        Json j = Json::object(); j.set("d", d); j.set("rounds", mem_rounds); j.set("shots", double(mem_shots));
        out("   d = %d, %ld shots per basis:", d, mem_shots);
        for (char basis : {'Z', 'X'}) {
            const std::uint64_t seed = std::uint64_t(8000 + 100 * d + (basis == 'X'));
            const auto m = run_memory_frame(prepare_memory(D, R, nm, mem_rounds, basis), mem_shots, seed, fo);
            // dP/d eps = R (1 - 2 eps)^(R - 1); with no failure seen, one failure stands in for the error
            const double p_se = m.logical_errors ? sem(m.p_logical, mem_shots) : 1.0 / double(mem_shots), se = p_se / (mem_rounds * std::pow(std::max(1 - 2 * m.eps_per_round, 1e-12), mem_rounds - 1));
            (basis == 'Z' ? p.z : p.x) = m.eps_per_round; p.both += m.eps_per_round; var += se * se; p.round_ns += m.round_ns / 2;
            out(" memory-%c %.3e +- %.1e (%ld failures),", basis, m.eps_per_round, se, m.logical_errors);
            Json b = Json::object(); b.set("eps_per_round", m.eps_per_round); b.set("eps_err", se); b.set("failures", double(m.logical_errors)); b.set("seed", double(seed)); b.set("round_ns", m.round_ns);
            j.set(std::string("memory_") + basis, b);
        }
        p.err = std::sqrt(var);
        price[d] = p;
        out(" together %.3e +- %.1e per round of %.0f ns\n", p.both, p.err, p.round_ns);
        j.set("eps_both", p.both); j.set("eps_both_err", p.err); j.set("round_ns", p.round_ns);
        jw.push(j);
    }

    // ---------------------------------------------------------------- 3. deciding early against waiting
    out("\n3. A step that waits for the merge outcome (a conditional gate). Decided L rounds past its last edge (\"prefix\" above), the outcome is wrong more often than with batch\n");
    out("   union-find, and n patches idle from the end of the merge until the decision (rounds measured, then the decode time of model P, mean over the shots). The cost of the\n");
    out("   decision is the sum: errors added (paired: every row decodes the same shots) + n x the wait x the price of 2 +- both standard errors. It leaves out what no L changes:\n");
    out("   batch union-find's own errors, which include the logical errors that the two patches collect in the d rounds before the merge\n");
    Json jd = Json::array();
    for (const auto& q : decisions) {
        const auto it = price.find(q.d);
        if (it == price.end()) continue;
        const Price& pr = it->second;
        const double before = 2 * q.d * (q.basis == 'Z' ? pr.z : pr.x);
        out("   %s, %s, d = %d: batch wrong %s, of which about %.1e from the rounds before the merge\n", q.op.c_str(), q.name.c_str(), q.d, rate(q.batch, q.shots).c_str(), before);
        out("      L   final   wrong                   errors added             wait, us (rounds)   cost with n = 1            n = 2                    n = 10\n");
        Json j = Json::object(); j.set("op", q.op); j.set("name", q.name); j.set("d", q.d); j.set("shots", double(q.shots)); j.set("batch_errors", double(q.batch)); j.set("before_the_merge", before);
        Json at = Json::array();
        for (const auto& a : q.at) {
            const double n = double(q.shots), added = double(a.worse - a.better) / n, added_se = std::sqrt(double(std::max(a.worse + a.better, 1L))) / n, w = a.wait_ns / pr.round_ns;
            out("     %2d    %+3d    %-22s  %+.2e +- %.1e   %5.2f (%4.2f)     ", a.L, a.final, rate(a.errors, q.shots).c_str(), added, added_se, a.wait_ns / 1e3, w);
            Json o = Json::object(); o.set("look_ahead", a.L); o.set("final_after_merge_rounds", a.final); o.set("errors", double(a.errors)); o.set("worse_than_batch", double(a.worse)); o.set("better_than_batch", double(a.better));
            o.set("errors_added", added); o.set("errors_added_se", added_se); o.set("wait_ns", a.wait_ns); o.set("wait_rounds", w);
            for (int patches : {1, 2, 10}) {
                const double c = added + patches * pr.both * w, se = std::hypot(added_se, patches * pr.err * w);
                out("  %.2e +- %.1e ", c, se);
                o.set("cost_" + std::to_string(patches), c); o.set("cost_" + std::to_string(patches) + "_se", se);
            }
            out("\n");
            at.push(o);
        }
        j.set("decided", at);
        jd.push(j);
    }
    out("\nchecks: %s\n", ok ? "one whole-shot window equals batch union-find in every shot, and every layout's correction clears the syndrome in every shot" : "FAILED (a whole-shot window differs from batch, or a correction left a detector)");
    const double runtime = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    out("runtime %.0f s\n", runtime);
    std::fclose(g_txt);

    Json J = Json::object();
    J.set("schema", "qpuforge-surgery-stream-study");
    J.set("provenance", review::provenance(opt, "surgery: 7000 + 100 d + 10 k, k = 0 ZZ |00>, 1 XX |++>, 2 ZZ |++>, 3 CNOT |00>, 4 CNOT |++>; memory: 8000 + 100 d (Z), 8001 + 100 d (X)"));
    J.set("shots", double(opt.shots));
    J.set("schedule", "d separate rounds, d merged rounds per merge, d rounds after the split; Beta-1 physics; qubits joining at a merge prepared just in time");
    J.set("clock_mhz", none.clock_mhz);
    J.set("runs", jruns); J.set("waiting", jw); J.set("decisions", jd); J.set("checks_ok", ok); J.set("runtime_s", runtime);
    std::ofstream f(json_path);
    J.dump(f); f << "\n";
    std::printf("wrote %s and %s\n", txt_path.c_str(), json_path.c_str());
    return ok ? 0 : 1;
}
