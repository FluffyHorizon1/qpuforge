// Leakage prior study for Phase Gamma (Gamma-1, GF-97): the faults that leakage causes, held in the detector error
// model (apply_leakage_prior; docs/design/leakage-prior.md).
//   1. the model behind the prior against the sampler. With leakage as the only noise of Gamma-1, every detection
//      event comes from an excitation: detection events per shot sampled, from the excitation model (leakage_defects:
//      one excitation at a time, branch by branch) and from the edge model (the prior's edges as independent faults),
//      at d = 3, 5, 7 and at Gamma-1's CZ leakage and 10x
//   2. Gamma-1 as designed, decoded on the same syndromes without the prior and with it, without heralds and on top of
//      derived herald weights (blind prior and herald-aware prior), exact matching and union-find. The runs without
//      the prior are those of decoder_study2 section 1 (same seeds, rounds and shots)
//   3. stress: the data qubit is the leaking partner of every CZ, with the leakage-removing reset alone, with DQLR
//      that dumps the leakage and with DQLR that leaves it on the measure qubit (decoder_study2 section 2), d = 5
// Every comparison of two runs is made shot by shot (ShotRecord): the difference in failures with its paired error.
// Writes results/leak_prior_study.{txt,json}. Options as for the reviews ([shots] [--out DIR] [--cache FILE] [--smoke]).
#include "review_util.hpp"
#include <array>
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
static const char* method_name(DecodeMethod m) { return m == DecodeMethod::Auto ? "exact" : "union-find"; }
static const char* method_key(DecodeMethod m) { return m == DecodeMethod::Auto ? "exact" : "union_find"; }
static double total(const std::vector<double>& v) { double s = 0; for (double x : v) s += x; return s; }

// Two runs on the same shots, compared shot by shot: first minus second is (first only) - (second only), with the
// paired standard error sqrt(first only + second only) (McNemar).
struct Pair { long n{0}, both{0}, first{0}, second{0}, same{0}; };
static Pair pair_of(const ShotRecord& A, const ShotRecord& B) {
    Pair p; p.n = long(std::min(A.failed.size(), B.failed.size()));
    for (std::size_t s = 0; s < std::size_t(p.n); ++s) {
        const bool a = A.failed[s] != 0, b = B.failed[s] != 0;
        p.both += a && b; p.first += a && !b; p.second += !a && b; p.same += A.syndrome[s] == B.syndrome[s];
    }
    return p;
}
static std::string pair_text(const Pair& p) {
    const double se = std::sqrt(double(p.first + p.second)); const long dl = p.first - p.second;
    char buf[160];
    std::snprintf(buf, sizeof buf, "%+ld +/- %.1f (z %+.1f)", dl, se, se > 0 ? double(dl) / se : 0.0);
    return buf;
}
static Json pair_json(const Pair& p) {
    Json o = Json::object();
    const double se = std::sqrt(double(p.first + p.second)); const long dl = p.first - p.second;
    o.set("both", double(p.both)); o.set("only_first", double(p.first)); o.set("only_second", double(p.second));
    o.set("difference", double(dl)); o.set("standard_error", se); o.set("z", se > 0 ? double(dl) / se : 0.0);
    o.set("identical_syndromes", p.n ? double(p.same) / double(p.n) : 0.0);
    return o;
}

// One point: a chip and noise model decoded five ways on the same syndromes (the heralds are drawn in every run, so
// the random stream of a shot is the same in all five):
//   none            no prior, heralds not used                  prior           blind prior, heralds not used
//   derived         derived herald weights                      derived+aware   ... on the herald-aware prior
//   derived+blind   derived herald weights on the blind prior
// Prints the prior, the detection events against the two models, and the failures with their paired differences.
static Json decode_point(const char* label, const ChipDesign& D, const ChipReport& Rd, const NoiseModel& nm, int rounds, long n, std::uint64_t seed,
                         const std::vector<DecodeMethod>& meths) {
    Json o = Json::object();
    auto M = prepare_memory(D, Rd, nm, rounds, 'Z'), Mp = prepare_memory(D, Rd, nm, rounds, 'Z'), Ma = prepare_memory(D, Rd, nm, rounds, 'Z');
    prepare_herald_model(M); prepare_herald_model(Mp);
    HeraldSpec hs; hs.on = true; hs.derived = true;
    apply_leakage_prior(Mp);
    apply_leakage_prior(Ma, &hs);
    const auto& P = Mp.leak_prior;
    const double quiet = expected_defects(M.dem), edge = expected_defects(Mp.dem) - quiet;
    const auto LD = leakage_defects(M.frame, M.exp, M.dem);
    double seen = 0; for (double z : M.herald_model.prior) seen += z;
    say("     %s: %.4f excitations per shot, %.4f leaked readouts; prior: %.4f fault probability on %zu edges (%d new, %.1e without an edge);\n"
        "        herald-aware: %.4f (%.0f%% of the blind prior)\n",
        label, P.events, seen, total(P.held), P.held.size(), P.new_edges, P.dropped_mass, total(Ma.leak_prior.held),
        total(P.held) > 0 ? 100 * total(Ma.leak_prior.held) / total(P.held) : 0.0);
    o.set("shots", double(n)); o.set("excitations_per_shot_model", P.events); o.set("leaked_readouts_per_shot_model", seen);
    o.set("prior_fault_probability", total(P.held)); o.set("prior_edges", double(P.held.size())); o.set("prior_new_edges", double(P.new_edges));
    o.set("prior_without_edge", P.dropped_mass); o.set("prior_herald_aware_fault_probability", total(Ma.leak_prior.held));
    for (std::size_t mi = 0; mi < meths.size(); ++mi) {
        const DecodeMethod meth = meths[mi];
        FrameRunOptions dv; dv.method = meth; dv.herald = hs;
        FrameRunOptions off = dv; off.herald.use_in_decoder = false;
        std::array<ShotRecord, 5> x;
        std::array<FrameRunOptions, 5> opt = {off, off, dv, dv, dv};
        const std::array<const MemorySetup*, 5> setup = {&M, &Mp, &M, &Ma, &Mp};
        std::array<MemoryResult, 5> r;
        for (std::size_t k = 0; k < 5; ++k) { opt[k].record = &x[k]; r[k] = run_memory_frame(*setup[k], n, seed, opt[k]); }
        if (mi == 0) {
            say("        detection events per shot: %.4f sampled (%.4f excitations sampled); model without leakage %.4f + excitations %.4f = %.4f (%+.2f%%);\n"
                "        edge model %.4f + %.4f = %.4f (%+.2f%%)\n",
                r[0].mean_defects, r[0].leak_events_per_shot, quiet, LD.defects, quiet + LD.defects, 100 * ((quiet + LD.defects) / r[0].mean_defects - 1), quiet, edge,
                quiet + edge, 100 * ((quiet + edge) / r[0].mean_defects - 1));
            o.set("excitations_per_shot_sampled", r[0].leak_events_per_shot); o.set("detection_events_sampled", r[0].mean_defects);
            o.set("detection_events_without_leakage_model", quiet); o.set("detection_events_excitation_model", LD.defects); o.set("detection_events_edge_model", edge);
            o.set("heralds_per_shot", r[0].heralds_per_shot); o.set("herald_true_frac", r[0].herald_true_frac);
            o.set("leak_frac_data", r[0].leak_frac_data); o.set("leak_frac_meas", r[0].leak_frac_meas);
        }
        const Pair pn = pair_of(x[1], x[0]), dn = pair_of(x[2], x[0]), ad = pair_of(x[3], x[2]), bd = pair_of(x[4], x[2]), ab = pair_of(x[3], x[4]);
        const long same = std::min({pn.same, dn.same, ad.same, bd.same});
        say("        %-10s failures of %ld: none %ld, prior %ld; derived %ld, derived+aware %ld, derived+blind %ld%s\n"
            "                   prior - none %s; derived+aware - derived %s; derived+blind - derived %s; aware - blind %s\n",
            method_name(meth), n, r[0].logical_errors, r[1].logical_errors, r[2].logical_errors, r[3].logical_errors, r[4].logical_errors,
            same == n ? "" : "  (SYNDROMES DIFFER)", pair_text(pn).c_str(), pair_text(ad).c_str(), pair_text(bd).c_str(), pair_text(ab).c_str());
        Json m = Json::object();
        const char* names[5] = {"none", "prior", "derived", "derived_aware", "derived_blind"};
        for (std::size_t k = 0; k < 5; ++k) { Json f = Json::object(); f.set("failures", double(r[k].logical_errors)); f.set("eps", r[k].eps_per_round); m.set(names[k], f); }
        Json pj = Json::object();
        pj.set("prior_vs_none", pair_json(pn)); pj.set("derived_vs_none", pair_json(dn)); pj.set("derived_aware_vs_derived", pair_json(ad));
        pj.set("derived_blind_vs_derived", pair_json(bd)); pj.set("derived_aware_vs_derived_blind", pair_json(ab));
        m.set("paired", pj);
        o.set(method_key(meth), m);
    }
    return o;
}

int main(int argc, char** argv) {
    g_opt = parse(argc, argv, 100000);
    const long shots = g_opt.shots;
    const auto t_all = std::chrono::steady_clock::now();
    Json out = Json::object();
    const int R = 14;                                              // rounds of the memory runs (as in decoder_study2)
    const std::vector<int> dists = g_opt.smoke ? std::vector<int>{3, 5} : std::vector<int>{3, 5, 7};
    const std::vector<DecodeMethod> both = {DecodeMethod::Auto, DecodeMethod::UnionFind};
    say("Leakage prior study, Gamma-1 (GF-97): %d-round memory-Z runs, %ld shots per decoded point (twice that at d = 7)\n", R, shots);
    say("Paired comparisons (two runs on the same shots): \"A - B d +/- s (z)\": d is the difference in failures and s its paired standard error,\n"
        "the root of the number of shots on which exactly one of the two runs fails.\n");

    // ------------------------------------------------------------------ 1. the model against the sampler
    say("\n1. Leakage as the only noise of Gamma-1 (every other source off): every detection event comes from an excitation.\n"
        "   excitation model = leakage_defects (one excitation at a time, branch by branch; first order in the leakage probabilities);\n"
        "   edge model = the prior's edges as independent faults (what a decoder with the prior assumes)\n");
    {
        Json mj = Json::object();
        const long n = 4 * shots;
        for (int d : dists) {
            const ChipDesign D = gamma1(d);
            const auto Rd = prepared_report(D);
            for (double scale : {1.0, 10.0}) {
                auto nm = noise_model(D, Rd);
                nm.only("leakage");
                for (auto& kv : nm.leak_cz) kv.second.second *= scale;
                auto M = prepare_memory(D, Rd, nm, R, 'Z'), Mp = prepare_memory(D, Rd, nm, R, 'Z');
                apply_leakage_prior(Mp);
                const auto LD = leakage_defects(M.frame, M.exp, M.dem);
                const double edge = expected_defects(Mp.dem);
                const auto r = run_memory_frame(M, n, 340 + std::uint64_t(d));
                say("   d=%d, CZ leakage x%-2.0f: %.4f excitations per shot (%.4f sampled, %ld shots); detection events per shot %.5f sampled,\n"
                    "       %.5f excitation model (%+.2f%%), %.5f edge model (%+.0f%%); %ld places where an excitation can start\n",
                    d, scale, LD.events, r.leak_events_per_shot, n, r.mean_defects, LD.defects, 100 * (LD.defects / r.mean_defects - 1), edge, 100 * (edge / r.mean_defects - 1),
                    LD.injections);
                Json o = Json::object();
                o.set("shots", double(n)); o.set("excitations_per_shot_model", LD.events); o.set("excitations_per_shot_sampled", r.leak_events_per_shot);
                o.set("detection_events_sampled", r.mean_defects); o.set("detection_events_excitation_model", LD.defects); o.set("detection_events_edge_model", edge);
                o.set("injection_places", double(LD.injections)); o.set("leak_frac_data", r.leak_frac_data); o.set("leak_frac_meas", r.leak_frac_meas);
                mj.set("d" + std::to_string(d) + "_x" + std::to_string(int(scale)), o);
            }
        }
        out.set("leakage_alone", mj);
    }

    // ------------------------------------------------------------------ 2. Gamma-1 as designed
    say("\n2. Gamma-1 as designed (the measure qubit is the leaking partner of every CZ; leakage-removing reset; heralds: 3-state readout, fidelity\n"
        "   0.95, false-herald rate 1e-3). The five runs of a point decode the same syndromes:\n"
        "     none = no prior, heralds not used (decoder_study2 section 1);   prior = blind prior, heralds not used;\n"
        "     derived = derived herald weights (decoder_study2);   derived+aware = on the herald-aware prior;   derived+blind = on the blind prior\n");
    {
        Json gj = Json::object();
        for (int d : dists) {
            const ChipDesign D = gamma1(d);
            const auto Rd = prepared_report(D);
            for (double scale : {1.0, 10.0}) {
                if (d == 7 && scale == 1.0) {
                    say("     d=7, CZ leakage x1: not decoded here (decoder_study2 has 72 failures of 200000 at this point: no paired difference would be resolved)\n");
                    continue;
                }
                auto nm = noise_model(D, Rd);
                for (auto& kv : nm.leak_cz) kv.second.second *= scale;
                char label[64]; std::snprintf(label, sizeof label, "d=%d, CZ leakage x%-2.0f", d, scale);
                gj.set("d" + std::to_string(d) + "_x" + std::to_string(int(scale)),
                       decode_point(label, D, Rd, nm, R, d == 7 ? 2 * shots : shots, 300 + std::uint64_t(d), both));
            }
        }
        out.set("gamma1_as_designed", gj);
    }

    // ------------------------------------------------------------------ 3. data-qubit leakage
    say("\n3. Stress: the data qubit is the leaking partner of every CZ (d = 5). Schemes as in decoder_study2 section 2: LRR = leakage-removing\n"
        "   reset alone; +DQLR = data-qubit leakage removal that dumps the leakage; +DQLR-herald = the removal pulse leaves the leakage on the\n"
        "   measure qubit, heralded by that qubit's next readout. The five runs of a point decode the same syndromes\n");
    {
        Json sj = Json::object();
        const int d = 5;
        for (double scale : {1.0, 10.0})
            for (int scheme : {0, 1, 2}) {
                ChipDesign D = gamma1(d);
                if (scheme >= 1) D.leakage.dqlr = true;
                if (scheme == 2) D.leakage.dqlr_transfer = true;
                const auto Rd = prepared_report(D);
                auto nm = noise_model(D, Rd);
                for (auto& kv : nm.leak_cz) {
                    kv.second.second *= scale;
                    const int a = kv.first.first, b = kv.first.second;
                    kv.second.first = D.qubits[std::size_t(a)].role == "data" ? a : b;
                }
                const char* sname = scheme == 0 ? "LRR" : scheme == 1 ? "+DQLR" : "+DQLR-herald";
                char label[64]; std::snprintf(label, sizeof label, "x%-2.0f %-12s", scale, sname);
                sj.set(std::string(scheme == 0 ? "lrr" : scheme == 1 ? "lrr_dqlr" : "lrr_dqlr_herald") + "_x" + std::to_string(int(scale)),
                       decode_point(label, D, Rd, nm, R, shots, 320 + std::uint64_t(d), both));
            }
        out.set("data_qubit_leakage_d5", sj);
    }

    const double secs = since(t_all);
    say("\nstudy complete in %.0f s\n", secs);
    out.set("shots", double(shots)); out.set("rounds", R); out.set("runtime_s", secs);
    out.set("provenance", provenance(g_opt, "leakage alone: 340 + d; Gamma-1 as designed: 300 + d (the seeds of decoder_study2 section 1); data-qubit leakage: 320 + d "
                                            "(decoder_study2 section 2)"));
    {
        std::ofstream f(g_opt.path("results/leak_prior_study.json")); out.dump(f); f << "\n";
        std::ofstream t(g_opt.path("results/leak_prior_study.txt")); t << g_txt;
    }
    return 0;
}
