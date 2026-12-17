// Parallel-window union-find study for Phase Gamma (Gamma-1, GF-97), docs/design/parallel-window-union-find.md:
//   1. logical error of the parallel-window ("sandwich") layout of the streaming union-find decoder at d = 3, 5, 7,
//      against batch union-find, exact matching and the sequential sliding window, on the same syndromes (shot by shot):
//      the buffer, the gap, and the layouts named in docs/design/parallel-window-union-find.md
//   2. decode time on K identical decoder units (a list schedule that respects the windows' dependencies) for the two
//      hardware models of docs/design/streaming-union-find-fpga.md and an instantaneous decoder: the work per round,
//      the decision time of every round (until the corrections of all rounds up to it are final) and the reaction
//      time of every shot (the decision time of its final round), one shot at a time and over a continuous stream.
//      A model: nothing here ran on hardware.
// The syndromes are those of decoder_study section 5 and decoder_study2 section 3 (memory-Z, 50 rounds, seed 601) when
// all three are made with the same CZ model version.
// Writes results/parallel_window_study.{txt,json}. Options as for the reviews ([shots] [--out DIR] [--cache FILE] [--smoke]).
#include "review_util.hpp"
#include <chrono>
#include <cstdarg>

using namespace qpuforge;
using namespace review;

static std::string g_txt;
static void say(const char* fmt, ...) {
    char buf[4096];
    va_list ap; va_start(ap, fmt); std::vsnprintf(buf, sizeof buf, fmt, ap); va_end(ap);
    std::fputs(buf, stdout); std::fflush(stdout);
    g_txt += buf;
}
static double since(std::chrono::steady_clock::time_point t) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); }

// Two runs on the same shots, compared shot by shot (as in decoder_study2): first minus second is (first only) -
// (second only), with the paired standard error sqrt(first only + second only).
struct Pair { long n{0}, both{0}, first{0}, second{0}, same{0}; long n_first() const { return both + first; } long n_second() const { return both + second; } };
static Pair pair_of(const ShotRecord& A, const ShotRecord& B) {
    Pair p; p.n = long(std::min(A.failed.size(), B.failed.size()));
    for (std::size_t s = 0; s < std::size_t(p.n); ++s) {
        const bool a = A.failed[s] != 0, b = B.failed[s] != 0;
        p.both += a && b; p.first += a && !b; p.second += !a && b; p.same += A.syndrome[s] == B.syndrome[s];
    }
    return p;
}
static double pair_se(const Pair& p) { return std::sqrt(double(p.first + p.second)); }
static std::string pair_text(const Pair& p) {
    const double se = pair_se(p); const long dl = p.first - p.second;
    char buf[200];
    std::snprintf(buf, sizeof buf, "%+5ld +/- %4.1f (z %+5.1f; only here %4ld, only in batch %4ld)", dl, se, se > 0 ? double(dl) / se : 0.0, p.first, p.second);
    return buf;
}
static Json pair_json(const Pair& p) {
    Json o = Json::object();
    const double se = pair_se(p); const long dl = p.first - p.second;
    o.set("failures_first", double(p.n_first())); o.set("failures_second", double(p.n_second()));
    o.set("both", double(p.both)); o.set("only_first", double(p.first)); o.set("only_second", double(p.second));
    o.set("difference", double(dl)); o.set("standard_error", se); o.set("z", se > 0 ? double(dl) / se : 0.0);
    o.set("identical_syndromes", p.n ? double(p.same) / double(p.n) : 0.0);
    return o;
}

// a window layout: sequential (window / commit) or parallel (commit / buffer / gap), and where it comes from
struct Layout { bool parallel{false}; int a{0}, b{0}, c{0}; std::string note; };
static std::string layout_name(const Layout& L) {
    char buf[64];
    if (L.parallel) std::snprintf(buf, sizeof buf, "parallel %2d/%2d/%2d", L.a, L.b, L.c);
    else std::snprintf(buf, sizeof buf, "sliding  %2d/%2d   ", L.a, L.b);
    return buf;
}
static StreamingUnionFind build(const MemorySetup& M, const Layout& L) {
    const int nd = int(M.exp.detectors.size());
    if (L.parallel) return StreamingUnionFind(nd, M.dem.edges, M.exp.detector_round, ParallelWindows{L.a, L.b, L.c});
    return StreamingUnionFind(nd, M.dem.edges, M.exp.detector_round, L.a, L.b);
}
// rounds decoded per round committed: the windows' rounds over the shot's
static double volume(const StreamingUnionFind& S, int rounds_total) {
    long v = 0; for (int i = 0; i < S.n_windows(); ++i) v += S.window_end(i) - S.window_first(i);
    return double(v) / double(rounds_total);
}
static Json stats(const StreamProfile::Hist& h, double scale) {
    Json s = Json::object();
    s.set("mean", StreamProfile::mean(h) * scale); s.set("p999", double(StreamProfile::quantile(h, 0.999)) * scale); s.set("max", double(StreamProfile::max(h)) * scale);
    return s;
}

int main(int argc, char** argv) {
    g_opt = parse(argc, argv, 100000);
    const long shots = g_opt.shots;
    const auto t_all = std::chrono::steady_clock::now();
    Json out = Json::object();
    const int RS = g_opt.smoke ? 12 : 50;
    const long n = g_opt.smoke ? shots : std::max(10000L, shots / 2);
    const std::vector<int> dists = g_opt.smoke ? std::vector<int>{3, 5} : std::vector<int>{3, 5, 7};
    say("Parallel-window union-find study, Gamma-1 (GF-97): memory-Z, %d rounds, %ld shots per point, seed 601 (the syndromes of decoder_study\n"
        "section 5 and decoder_study2 section 3 when made with the same CZ model version; this run: version %d)\n", RS, n, CZModel::kVersion);
    say("Layouts: \"sliding W/C\" is the sequential window (W rounds, committing the first C, then moving on by C); \"parallel C/B/G\" is the\n"
        "parallel-window layout: first-layer windows commit C rounds with B buffer rounds on both sides (open time boundaries, the syndrome as\n"
        "measured, independent of each other), and seams decode the G rounds between their commit regions once both neighbours are done.\n");

    // ------------------------------------------------------------------ 1. logical error on the same syndromes
    say("\n1. Logical error on the same syndromes. Paired against batch union-find (\"d +/- s (z; only here a, only in batch b)\": d = a - b failures,\n"
        "   s = sqrt(a + b)). Buffer sweep at C = G = d; gap sweep at C = B = d. Named layouts, as read in\n"
        "   docs/design/parallel-window-union-find.md: Skoric et al., Nat. Commun. 14, 7040 (2023), middle windows (commit d, buffer d,\n"
        "   seam 3d; their first window commits its first 2d rounds, which this code does not). Tan et al., PRX Quantum 4, 040344 (2023),\n"
        "   benchmark step and buffer (d+1)/2 with seam offset 0, so the cores overlap by one layer; commit regions here partition the\n"
        "   rounds, and the row marked near-Tan uses a gap of 1 round instead. A commit of 1 round with buffer d is a small-commit layout\n"
        "   in this code, not a parameter set from Bombin et al., arXiv:2303.04846 (2023). Sliding windows of decoder_study section 5\n"
        "   (10/5, 20/10) and with the same buffer as commit d (2d/d)\n");
    {
        Json aj = Json::object();
        for (int d : dists) {
            const ChipDesign D = gamma1(d);
            const auto Rd = prepared_report(D);
            const auto nm = noise_model(D, Rd);
            const auto M = prepare_memory(D, Rd, nm, RS, 'Z');
            FrameRunOptions bo; bo.method = DecodeMethod::UnionFind; ShotRecord xb; bo.record = &xb;
            FrameRunOptions eo; ShotRecord xe; eo.record = &xe;
            const auto rb = run_memory_frame(M, n, 601, bo), re = run_memory_frame(M, n, 601, eo);
            const Pair pe = pair_of(xe, xb);
            say("   d=%d: batch union-find %ld failures (eps %.3e); exact matching %ld, %s\n", d, rb.logical_errors, rb.eps_per_round, re.logical_errors,
                pair_text(pe).c_str());
            std::vector<Layout> lays;
            auto add = [&](Layout L) {
                for (const auto& x : lays) if (x.parallel == L.parallel && x.a == L.a && x.b == L.b && x.c == L.c) return;
                if (!L.parallel && L.a > RS) return;
                lays.push_back(L);
            };
            add({false, 10, 5, 0, "decoder_study section 5"}); add({false, 20, 10, 0, "decoder_study section 5"}); add({false, 2 * d, d, 0, "buffer d"});
            for (int B : {1, 2, (d + 1) / 2, d, (3 * d + 1) / 2}) add({true, d, B, d, B == d ? "default" : "buffer sweep"});
            add({true, d, d, 1, "gap sweep"}); add({true, d, d, 3 * d, "Skoric et al. 2023 middle windows"});
            add({true, (d + 1) / 2, (d + 1) / 2, 1, "near Tan et al. 2023 (gap 1; their seam offset is 0)"});
            add({true, 1, d, std::max(1, d - 1), "commit 1, buffer d"});
            Json lj = Json::array();
            for (const auto& L : lays) {
                const StreamingUnionFind S = build(M, L);
                FrameRunOptions so; so.stream = &S; ShotRecord xs; so.record = &xs;
                const auto r = run_memory_frame(M, n, 601, so);
                const Pair p = pair_of(xs, xb);
                const double ratio = rb.logical_errors > 0 ? double(r.logical_errors) / double(rb.logical_errors) : 0.0;
                say("     %s (%2d windows, %.2f rounds decoded per round): %5ld failures, x%.2f of batch, %s  [%s]\n", layout_name(L).c_str(), S.n_windows(),
                    volume(S, RS + 1), r.logical_errors, ratio, pair_text(p).c_str(), L.note.c_str());
                Json o = Json::object();
                o.set("layout", L.parallel ? "parallel" : "sliding");
                if (L.parallel) { o.set("commit", L.a); o.set("buffer", L.b); o.set("gap", L.c); }
                else { o.set("window", L.a); o.set("commit", L.b); }
                o.set("note", L.note); o.set("windows", S.n_windows()); o.set("rounds_decoded_per_round", volume(S, RS + 1));
                o.set("failures", double(r.logical_errors)); o.set("ratio_to_batch_uf", ratio); o.set("paired_vs_batch_uf", pair_json(p));
                lj.push(o);
            }
            Json o = Json::object();
            o.set("failures_batch_uf", double(rb.logical_errors)); o.set("failures_exact", double(re.logical_errors));
            o.set("paired_exact_vs_batch_uf", pair_json(pe)); o.set("layouts", lj);
            aj.set("d" + std::to_string(d), o);
        }
        aj.set("rounds", RS); aj.set("shots", double(n));
        out.set("logical_error", aj);
    }

    // ------------------------------------------------------------------ 2. decode time on K units
    {
        UFCostModel inst; inst.name = "instantaneous"; inst.empty = 0; inst.cleared = 0; inst.fixed = 0;
        const std::vector<UFCostModel> models = {UFCostModel::serial_bram(), UFCostModel::parallel_growth(), inst};
        const char* tag[] = {"S", "P", "I"};
        const std::vector<int> units = {1, 2, 3, 4, 6, 8};
        say("\n2. Decode time on K identical decoder units (ListSchedule: a window starts once its last round has arrived and the windows it depends on\n"
            "   are done, earliest first, on the unit free first), %ld shots, no pre-decoder. Models at %.0f MHz (docs/design/streaming-union-find-fpga.md):\n"
            "     S  serial, block RAM;  P  parallel growth;  I  instantaneous (every window costs nothing: the wait for the rounds alone)\n"
            "   work: decode cycles per committed round, all windows of all shots (mean over shots; as a share of the round's cycles, the units needed\n"
            "   on average). decision: for every round, from its arrival (the final data readout counts as a round) until every window that commits a\n"
            "   round up to it has finished, in rounds: mean / 99.9th percentile / largest seen. Over a continuous stream: the shots of a block of %ld\n"
            "   end to end, each block starting with idle units; the sliding window's windows form one chain across the shots of a block (a long memory),\n"
            "   the parallel layout's shots are independent. \"last quarter\": the final %ld shots of each full block (%ld full blocks). reaction: one shot\n"
            "   alone, idle units at its start, the decision time of its final round. The sliding window is one chain: more units change nothing\n"
            "   (checked in test parallel_windows), so it is given for K = 1 only, as is the instantaneous decoder\n",
            n, models[0].clock_mhz, kFrameBlock, kFrameBlock / 4, n / kFrameBlock);
        Json tj = Json::object();
        for (int d : dists) {
            const ChipDesign D = gamma1(d);
            const auto Rd = prepared_report(D);
            const auto nm = noise_model(D, Rd);
            const auto M = prepare_memory(D, Rd, nm, RS, 'Z');
            const double round_ns = M.prog.duration_ns / double(RS), budget = round_ns * models[0].clock_mhz * 1e-3;
            say("   d=%d: round %.1f ns = %.1f cycles\n", d, round_ns, budget);
            std::vector<Layout> lays = {{false, 10, 5, 0, "decoder_study section 5"}, {false, 20, 10, 0, "decoder_study section 5"},
                                         {true, d, d, d, "buffer and gap d"}, {true, d, d, 3 * d, "Skoric et al. 2023 middle windows"}};
            Json dj = Json::array();
            for (const auto& L : lays) {
                if (!L.parallel && L.a > RS) continue;
                const StreamingUnionFind S = build(M, L);
                const std::vector<int> us = L.parallel ? units : std::vector<int>{1};
                const auto P = run_stream_profile(M, S, n, 601, false, models, nullptr, us);
                say("     %s (%2d windows, %.2f rounds decoded per round; %ld failures)\n", layout_name(L).c_str(), S.n_windows(), volume(S, RS + 1), P.logical_errors);
                Json o = Json::object();
                o.set("layout", L.parallel ? "parallel" : "sliding");
                if (L.parallel) { o.set("commit", L.a); o.set("buffer", L.b); o.set("gap", L.c); }
                else { o.set("window", L.a); o.set("commit", L.b); }
                o.set("note", L.note);
                o.set("windows", S.n_windows()); o.set("rounds_decoded_per_round", volume(S, RS + 1)); o.set("failures", double(P.logical_errors));
                Json mj = Json::object();
                for (std::size_t mi = 0; mi < models.size(); ++mi) {
                    // total work: the mean cycles per window times the windows of a shot, over the shot's rounds
                    const double work = StreamProfile::mean(P.cycles_hist[mi]) * double(S.n_windows()) / double(RS + 1);
                    if (mi < 2) say("       %s  work %.1f cycles per round (%.0f%% of the round)\n", tag[mi], work, 100 * work / budget);
                    Json m = Json::object();
                    m.set("work_cycles_per_round", work); m.set("work_fraction_of_round", work / budget);
                    Json kj = Json::array();
                    for (std::size_t ui = 0; ui < us.size(); ++ui) {
                        if (mi == 2 && ui > 0) break;
                        const std::size_t j = P.at(mi, ui);
                        const auto& sd = P.stream_decision_hist[j]; const auto& sl = P.stream_decision_late_hist[j]; const auto& re = P.reaction_hist[j];
                        say("         %s K=%d  decision, stream %6.2f / %7.1f / %7.1f   last quarter %6.2f / %7.1f   reaction, one shot %5.2f / %6.1f / %6.1f\n",
                            tag[mi], us[ui], StreamProfile::mean(sd) / budget, double(StreamProfile::quantile(sd, 0.999)) / budget, double(StreamProfile::max(sd)) / budget,
                            StreamProfile::mean(sl) / budget, double(StreamProfile::max(sl)) / budget, StreamProfile::mean(re) / budget,
                            double(StreamProfile::quantile(re, 0.999)) / budget, double(StreamProfile::max(re)) / budget);
                        Json k = Json::object();
                        k.set("units", us[ui]);
                        k.set("stream_decision_rounds", stats(sd, 1.0 / budget)); k.set("stream_last_quarter_decision_rounds", stats(sl, 1.0 / budget));
                        k.set("decision_rounds_one_shot", stats(P.decision_hist[j], 1.0 / budget)); k.set("reaction_rounds", stats(re, 1.0 / budget));
                        k.set("stream_window_latency_rounds", stats(P.stream_latency_hist[j], 1.0 / budget));
                        kj.push(k);
                    }
                    m.set("schedules", kj);
                    mj.set(models[mi].name, m);
                }
                o.set("models", mj);
                dj.push(o);
            }
            Json o = Json::object();
            o.set("round_ns", round_ns); o.set("cycles_per_round", budget); o.set("layouts", dj);
            tj.set("d" + std::to_string(d), o);
        }
        tj.set("rounds", RS); tj.set("shots", double(n)); tj.set("clock_mhz", models[0].clock_mhz); tj.set("block_shots", double(kFrameBlock));
        out.set("decode_time", tj);
    }

    const double secs = since(t_all);
    say("\nstudy complete in %.0f s\n", secs);
    out.set("shots", double(shots)); out.set("runtime_s", secs);
    out.set("provenance", provenance(g_opt, "601 (every run; the seed of decoder_study section 5 and decoder_study2 section 3)"));
    {
        std::ofstream f(g_opt.path("results/parallel_window_study.json")); out.dump(f); f << "\n";
        std::ofstream t(g_opt.path("results/parallel_window_study.txt")); t << g_txt;
    }
    return 0;
}
