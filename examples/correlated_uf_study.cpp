// Correlated union-find study for Phase Gamma (Gamma-1, GF-97), docs/design/correlated-union-find.md: two-pass
// correlated decoding (decode_correlated) with union-find in both passes, and the rules that say which of the edges
// named by the first pass are made cheaper for the second.
//   1. logical failures and decode times on the same shots: joint matching, joint union-find, and the two-pass decoder
//      with a matching and with a union-find second pass, each with unfiltered hints (the decoder of
//      results/surgery_study.txt) and with the default rules; for the operations also one decoder per observable. Points: one patch in memory (14 rounds, d = 3, 5, 7, both
//      bases: the seeds of the Gamma-1 review's distance scaling) and the 16 operations of section 2 of
//      results/surgery_study.txt (its seeds), so the shots are theirs when all are made with the same CZ model version.
//   2. what the hints cost in distance: every single fault at every point; the rules one by one and the two ways of
//      weighing the named edges (failures, single faults, pairs of faults drawn by probability); one patch at d = 3
//      with less noise; the rules and the variants again at d = 5 on more shots, with seeds of their own; and shots in
//      which leakage, which is in no list of faults, is the only error
//   3. variants that were tried and are not the default: four passes, hints from clusters, softened hints
//   4. operations of the two passes and their cycles on the two hardware models of
//      docs/design/streaming-union-find-fpga.md. A model: nothing here ran on hardware.
// Writes results/correlated_uf_study.{txt,json}. Options as for the reviews ([shots] [--out DIR] [--cache FILE] [--smoke]).
#include "review_util.hpp"
#include <chrono>
#include <cstdarg>
#include <map>
#include <memory>
#include <sstream>

using namespace qpuforge;
using namespace review;

static std::string text(const char* fmt, ...) {
    char buf[4096];
    va_list ap; va_start(ap, fmt); std::vsnprintf(buf, sizeof buf, fmt, ap); va_end(ap);
    return buf;
}
static std::string g_txt;
static void say(const std::string& s) { std::fputs(s.c_str(), stdout); std::fflush(stdout); g_txt += s; }
// The outputs are written at the end of a run of more than an hour, so main() opens them once when it starts (to append,
// which leaves a file that is there as it is).
static const char* const kOutputs[] = {"results/correlated_uf_study.json", "results/correlated_uf_study.txt"};
static int cannot_write(const std::string& path) { std::fprintf(stderr, "cannot write %s\n", path.c_str()); return 2; }
static double since(std::chrono::steady_clock::time_point t) { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); }

// Decoder a against decoder b of one run, on the same shots: a minus b is (only a wrong) - (only b wrong), with the
// paired standard error sqrt(only a wrong + only b wrong).
struct Pair { long first{0}, second{0}; };
static Pair pair_of(const std::vector<SurgeryResult>& rs, std::size_t a, std::size_t b) { return {rs[a].worse_than[b], rs[b].worse_than[a]}; }
static double pair_se(const Pair& p) { return std::sqrt(double(p.first + p.second)); }
static double pair_z(const Pair& p) { const double se = pair_se(p); return se > 0 ? double(p.first - p.second) / se : 0.0; }
static std::string pair_text(const Pair& p) { return text("%+5ld +/- %5.1f (z %+5.1f; %4ld / %4ld)", p.first - p.second, pair_se(p), pair_z(p), p.first, p.second); }
static Json pair_json(const Pair& p) {
    Json o = Json::object();
    o.set("only_first", double(p.first)); o.set("only_second", double(p.second)); o.set("difference", double(p.first - p.second));
    o.set("standard_error", pair_se(p)); o.set("z", pair_z(p));
    return o;
}

// a point: a single patch in memory, or a surgery operation
struct Case {
    std::string chip, op, input; int d{0}; char basis{'Z'}; std::uint64_t seed{0}; long shots{0};
    std::string chip_key() const { return chip + "/" + op + "/" + std::to_string(d); }
    std::string label() const {
        const std::string c = chip == "beta1" ? "Beta-1" : "Alpha-1 v1.1";
        if (op == "memory") return std::string("memory-") + basis + " d=" + std::to_string(d) + ", " + c;
        return (op == "zz" ? "ZZ |" : op == "xx" ? "XX |" : "CNOT |") + input + "> d=" + std::to_string(d) + ", " + c;
    }
    SurgeryExperiment experiment() const { return op == "memory" ? surgery_memory(d, 14, basis) : surgery_experiment(op, d, input); }
    Json json() const {
        Json j = Json::object();
        j.set("chip", chip); j.set("op", op); j.set("input", input); j.set("d", d); j.set("basis", std::string(1, basis)); j.set("seed", double(seed)); j.set("shots", double(shots));
        return j;
    }
};
struct Chip { ChipDesign D; ChipReport R; };
// vars, sep: places in the run of the variants (section 3) and of the decoders per observable, 0 = none
struct Point { Case c; std::unique_ptr<SurgerySetup> M; std::vector<SurgeryResult> rs; std::size_t vars{0}, sep{0}; };

// Every error probability of the noise model times k (to first order): the rates of relaxation and dephasing, and the
// control, readout, reset and leakage errors. The thermal population stays, since it only divides the relaxation into decay
// and excitation. The residual ZZ rate goes with sqrt(k), since its error probability is quadratic in it.
static NoiseModel scaled_noise(NoiseModel n, double k) {
    for (auto* v : {&n.T1_ns, &n.Tphi_ns}) for (double& t : *v) t /= k;
    for (auto* v : {&n.P1_init, &n.ro01, &n.ro10}) for (double& p : *v) p *= k;
    for (double* p : {&n.err_1q_ctrl, &n.err_2q_ctrl, &n.reset_err, &n.leak_1q, &n.dqlr_err}) *p *= k;
    for (auto& kv : n.err_2q_pair) kv.second *= k;
    for (auto& kv : n.leak_cz) kv.second.second *= k;
    for (auto& kv : n.zz_GHz) kv.second *= std::sqrt(k);
    return n;
}

// the decoders of a point's run: the six of section 1, then the other rules (section 2) and the variants (section 3)
enum { JM, JU, CMu, CUu, CM, CU, kDec };
static const char* const kDecKey[kDec] = {"joint_matching", "joint_union_find", "two_pass_matching_unfiltered", "two_pass_union_find_unfiltered", "two_pass_matching", "two_pass_union_find"};
struct Rule { const char* name; const char* key; HintSupport support; bool exclusive; HintWeights weights; int at; };   // at: its place in the run
static const HintWeights kOwn = HintWeights::Independent, kRel = HintWeights::Relative;
static const Rule kRules[] = {{"every named edge, own weights (unfiltered)", "unfiltered", HintSupport::All, false, kOwn, CUu},
                              {"every named edge", "all", HintSupport::All, false, kRel, kDec},
                              {"one end fired", "one_end", HintSupport::OneEnd, false, kRel, kDec + 1},
                              {"both ends fired", "both_ends", HintSupport::BothEnds, false, kRel, kDec + 2},
                              {"group", "group", HintSupport::Group, false, kRel, kDec + 3},
                              {"every named edge, exclusive", "all_exclusive", HintSupport::All, true, kRel, kDec + 4},
                              {"one end fired, exclusive", "one_end_exclusive", HintSupport::OneEnd, true, kRel, kDec + 5},
                              {"group, exclusive, own weights", "group_exclusive_own_weights", HintSupport::Group, true, kOwn, kDec + 6},
                              {"group, exclusive (the default)", "group_exclusive", HintSupport::Group, true, kRel, CU}};
static const std::size_t kNRules = sizeof kRules / sizeof kRules[0];
static CorrelatedOptions options_of(const Rule& r) { CorrelatedOptions o; o.support = r.support; o.exclusive = r.exclusive; o.weights = r.weights; return o; }
struct Variant { const char* name; const char* key; CorrelatedOptions o; };
static std::vector<Variant> variants() {
    std::vector<Variant> v = {{"four passes", "four_passes", {}}, {"hints from clusters", "cluster_hints", {}}, {"strength 0.75", "strength_0.75", {}}, {"strength 0.5", "strength_0.5", {}}};
    v[0].o.passes = 4; v[1].o.cluster_hints = true; v[2].o.strength = 0.75; v[3].o.strength = 0.5;
    return v;
}

// Place k of a run has to hold the decoder and the options that the text says it does.
static void expect(const std::vector<SurgeryResult>& rs, std::size_t k, SurgeryDecoder decoder, const CorrelatedOptions& o = {}) {
    const SurgeryResult& r = rs.at(k);
    const CorrelatedOptions& c = r.correlated;
    if (r.decoder != decoder || (surgery_decoder_two_pass(decoder) && (c.support != o.support || c.exclusive != o.exclusive || c.weights != o.weights || c.passes != o.passes ||
                                                                       c.cluster_hints != o.cluster_hints || c.strength != o.strength)))
        throw std::runtime_error("correlated_uf_study: place " + std::to_string(k) + " of a run holds another decoder than expected");
}

struct SweepTask { DecodeMethod second; CorrelatedOptions o; };
// single-fault sweeps, one thread each (a sweep runs through its mechanisms in order)
static std::vector<FaultSweep> single_sweeps(const SurgerySetup& M, const std::vector<SurgeryFault>& faults, const std::vector<SweepTask>& tasks) {
    std::vector<FaultSweep> out(tasks.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (long i = 0; i < long(tasks.size()); ++i) out[std::size_t(i)] = sweep_single_faults(M, faults, tasks[std::size_t(i)].second, tasks[std::size_t(i)].o);
    return out;
}
static Json sweep_json(const FaultSweep& w, bool single) {
    Json o = Json::object();
    o.set("cases", double(w.cases)); o.set("wrong", double(w.wrong)); o.set("wrong_without_hints", double(w.wrong_plain)); o.set("broken", double(w.broken));
    o.set("repaired", double(w.repaired)); o.set("total_p", w.total_p);
    if (single) { o.set("wrong_p", w.wrong_p); o.set("wrong_without_hints_p", w.wrong_plain_p); o.set("broken_p", w.broken_p); o.set("repaired_p", w.repaired_p); }
    return o;
}
static Json hist_json(const CorrelatedProfile::Hist& h) {
    Json s = Json::object();
    s.set("mean", StreamProfile::mean(h)); s.set("p999", double(StreamProfile::quantile(h, 0.999))); s.set("max", double(StreamProfile::max(h)));
    return s;
}

// The single faults that the default rules still break (union-find second pass): the edge of the mechanism itself and
// the correction found instead, each edge with its length and, where a hint lowered it, the hinted length.
static std::string broken_faults(const SurgerySetup& M, const std::vector<SurgeryFault>& faults, Json& out) {
    const UnionFindDecoder& J = M.joint->union_find();
    CorrelatedScratch ws;
    DecodeScratch plain;
    std::string s;
    for (const auto& f : faults) {
        if (f.dets.empty() || f.dets.size() > 2 || f.other.size() > 2) continue;
        if (decode_correlated(M, f.dets, f.other, ws) == unsigned(f.mask) || unsigned(M.joint->decode(f.dets, plain, DecodeMethod::UnionFind)) != unsigned(f.mask)) continue;
        auto edge = [&](int e) {
            const auto& E = J.edge[std::size_t(e)];
            long long len = E.len;
            for (const auto& ef : ws.hints) if (ef.first == e) len = std::llround(UnionFindDecoder::kScale * ef.second * E.w);
            const std::string name = std::to_string(E.u) + "-" + (E.v == J.n_detectors() ? "boundary" : std::to_string(E.v));
            return name + (len == E.len ? text(" (%lld)", E.len) : text(" (%lld, hinted %lld)", E.len, len));
        };
        const int own = J.edge_index(f.dets[0], f.dets.size() == 2 ? f.dets[1] : -1);
        const std::string mine = own >= 0 ? edge(own) : "none";
        std::string found;
        for (int e : ws.joint.uf.correction) found += (found.empty() ? "" : " + ") + edge(e);
        s += text("       p %.2e, %s: its edge %s; correction found %s\n", f.p, f.what.c_str(), mine.c_str(), found.c_str());
        Json row = Json::object();
        row.set("p", f.p); row.set("mechanism", f.what); row.set("edge", mine); row.set("correction", found);
        out.push(row);
    }
    return s;
}

int main(int argc, char** argv) {
    g_opt = parse(argc, argv, 100000);
    for (const char* o : kOutputs) if (!std::ofstream(g_opt.path(o), std::ios::app)) return cannot_write(g_opt.path(o));
    const long shots = g_opt.shots;
    const bool smoke = g_opt.smoke;
    const auto t_all = std::chrono::steady_clock::now();
    const auto U = DecodeMethod::UnionFind;
    const auto X = DecodeMethod::Auto;
    const CorrelatedOptions unfiltered = CorrelatedOptions::unfiltered();
    Json out = Json::object();

    // ------------------------------------------------------------------ the points
    std::vector<Point> all;
    auto add = [&](const std::string& chip, const std::string& op, const std::string& in, int d, char b, std::uint64_t seed, long n) { all.push_back({{chip, op, in, d, b, seed, n}, nullptr, {}}); };
    for (int d : smoke ? std::vector<int>{3} : std::vector<int>{3, 5, 7})
        for (char b : {'Z', 'X'}) add("beta1", "memory", std::string(1, b), d, b, std::uint64_t(11 + 14 + (b == 'X' ? 7919 : 0)), d == 7 ? 2 * shots : shots);
    struct Job { const char* op; const char* in; char basis; int kind; };
    const std::vector<Job> jobs = {{"zz", "00", 'Z', 0}, {"xx", "++", 'X', 1}, {"cnot", "00", 'Z', 2}, {"cnot", "++", 'X', 3}};
    for (const std::string chip : {"beta1", "alpha1_v11"})
        for (int d : smoke ? std::vector<int>{3} : std::vector<int>{3, 5})
            for (const auto& jb : jobs) add(chip, jb.op, jb.in, d, jb.basis, std::uint64_t(1000 + 100 * d + 10 * jb.kind + (chip == "beta1" ? 5 : 0)), shots);
    // the points of sections 2b and 4, and of section 3
    auto is = [](const Case& c, const char* op, const char* in) { return c.op == op && c.input == in; };
    auto in_rules = [&](const Case& c) { return is(c, "memory", "Z") || is(c, "cnot", "00"); };
    auto in_variants = [&](const Case& c) { return (is(c, "memory", "Z") && c.d == (smoke ? 3 : 5)) || (is(c, "cnot", "00") && (c.chip == "beta1" || c.d == 5)); };

    // one chip per preset, lattice and distance, built side by side (the build is serial and takes most of the set-up
    // time), then calibrated one after another from the cache
    std::map<std::string, Chip> chips;
    {
        std::map<std::string, const Case*> first;
        for (const auto& p : all) first.emplace(p.c.chip_key(), &p.c);
        std::vector<std::pair<std::string, const Case*>> list(first.begin(), first.end());
        std::vector<ChipDesign> built(list.size());
#pragma omp parallel for schedule(dynamic, 1)
        for (long i = 0; i < long(list.size()); ++i) built[std::size_t(i)] = surgery_chip(list[std::size_t(i)].second->experiment().sched.lat, list[std::size_t(i)].second->chip);
        for (std::size_t i = 0; i < list.size(); ++i) {
            Chip& c = chips[list[i].first];
            c.D = std::move(built[i]);
            c.R = prepared_report(c.D);
        }
        std::fprintf(stderr, "  [%zu chips: %.0f s]\n", list.size(), since(t_all));
    }

    say(text("Correlated union-find study, Gamma-1 (GF-97): two-pass correlated decoding with union-find in both passes, CZ model version %d\n", CZModel::kVersion));
    say("Two passes: union-find on the detectors of the other Pauli type; each edge of that correction names the joint-graph edges that share a\n"
        "mechanism with it, and those are made cheaper for the second pass on the joint graph (docs/design/correlated-union-find.md).\n"
        "\"unfiltered\": every named edge is made cheaper, each as if it fired on its own, as in results/surgery_study.txt. \"rules\": the\n"
        "default, where an edge is made cheaper only if a detector at one of its ends fired (unless no edge named by that correction edge has\n"
        "one), and not as the second edge of its group into a vertex that did not fire, and where the edges of a group are weighed against the\n"
        "likeliest of them. Points: one patch in memory for 14 rounds (seeds 25 for Z and 7944 for X, those of the Gamma-1\n"
        "review's distance scaling; twice the shots at d = 7, as there) and the operations of results/surgery_study.txt with its seeds.\n"
        "Paired comparisons \"d +/- s (z; a / b)\": on the same shots, a = shots only the first decoder gets wrong, b = only the second,\n"
        "d = a - b, s = sqrt(a + b), z = d / s; negative means the first decoder fails less.\n");

    // ------------------------------------------------------------------ 1. logical failures on the same shots
    say("\n1. Shots with any decoded observable wrong, every decoder on the same shots. M = exact matching, UF = union-find; 2p = two passes, named\n"
        "   by the decoder of the second. detectors+other: of the decoded and of the other Pauli type. pairs: an edge of the other type and an\n"
        "   edge of the joint graph that the rules can make cheaper for it. us: mean decode time of one shot on one thread (2p: with the rules),\n"
        "   each decoder timed over blocks of shots on its own (wall time on this machine; not reproducible)\n");
    say("   point                            shots  detectors+other  pairs |  joint M   joint UF | unfiltered: 2p-M   2p-UF |  rules: 2p-M   2p-UF |"
        " us: joint M / joint UF / 2p-M / 2p-UF\n");
    const auto vars = variants();
    {
        Json pj = Json::array();
        int mixed = 0; double minority = 0;
        for (auto& p : all) {
            const Case& c = p.c;
            const Chip& chip = chips.at(c.chip_key());
            p.M = std::make_unique<SurgerySetup>(prepare_surgery(chip.D, chip.R, noise_model(chip.D, chip.R), c.experiment(), c.basis, true));
            const SurgerySetup& M = *p.M;
            std::vector<SurgeryDecoderSpec> specs = {{SurgeryDecoder::Joint, {}}, {SurgeryDecoder::JointUF, {}}, {SurgeryDecoder::Correlated, unfiltered},
                                                     {SurgeryDecoder::CorrelatedUF, unfiltered}, {SurgeryDecoder::Correlated, {}}, {SurgeryDecoder::CorrelatedUF, {}}};
            if (in_rules(c)) for (const auto& r : kRules) if (r.at >= kDec) specs.push_back({SurgeryDecoder::CorrelatedUF, options_of(r)});
            if (in_variants(c)) { p.vars = specs.size(); for (const auto& v : vars) specs.push_back({SurgeryDecoder::CorrelatedUF, v.o}); }
            if (c.op != "memory") { p.sep = specs.size(); specs.push_back({SurgeryDecoder::Separate, {}}); specs.push_back({SurgeryDecoder::SeparateUF, {}}); }
            p.rs = run_surgery_decoders(M, c.shots, c.seed, specs);
            const auto& rs = p.rs;
            expect(rs, JM, SurgeryDecoder::Joint); expect(rs, JU, SurgeryDecoder::JointUF); expect(rs, CMu, SurgeryDecoder::Correlated, unfiltered);
            expect(rs, CUu, SurgeryDecoder::CorrelatedUF, unfiltered); expect(rs, CM, SurgeryDecoder::Correlated); expect(rs, CU, SurgeryDecoder::CorrelatedUF);
            mixed += M.jdem.mixed_edges; minority = std::max(minority, M.jdem.minority_p);
            say(text("   %-30s %7ld  %6d + %-6zu %6d | %8ld   %8ld | %16ld %7ld | %12ld %7ld |    %6.2f / %6.2f / %6.2f / %6.2f\n", c.label().c_str(), c.shots, M.jdem.n_det,
                     M.other_detectors.size(), correlation_pairs(M.correlated_relative), rs[JM].any_errors, rs[JU].any_errors, rs[CMu].any_errors, rs[CUu].any_errors, rs[CM].any_errors, rs[CU].any_errors,
                     rs[JM].decode_ns / 1e3, rs[JU].decode_ns / 1e3, rs[CM].decode_ns / 1e3, rs[CU].decode_ns / 1e3));
            Json j = c.json();
            j.set("rounds", M.exp.total_rounds); j.set("duration_ns", M.prog.duration_ns); j.set("detectors", M.jdem.n_det); j.set("other_detectors", int(M.other_detectors.size()));
            j.set("fault_mechanisms", double(M.n_faults)); j.set("joint_edges", int(M.jdem.edges.size())); j.set("correlated_pairs_rules", correlation_pairs(M.correlated_relative));
            j.set("correlated_pairs_unfiltered", M.correlated_pairs);
            j.set("first_graph_edges", int(M.other_uf->edge.size()));
            j.set("mixed_edges", M.jdem.mixed_edges); j.set("minority_p", M.jdem.minority_p);
            j.set("mechanisms_outside_joint_graph", M.jdem.hyperedge_faults); j.set("mechanisms_outside_other_graph", M.other_hyperedge_faults);
            j.set("mean_defects", rs[JM].mean_defects);
            Json f = Json::object(), t = Json::object();
            for (int k = 0; k < kDec; ++k) { f.set(kDecKey[k], double(rs[std::size_t(k)].any_errors)); t.set(kDecKey[k], rs[std::size_t(k)].decode_ns / 1e3); }
            if (p.sep) for (std::size_t k : {std::size_t(0), std::size_t(1)}) {
                expect(rs, p.sep + k, k ? SurgeryDecoder::SeparateUF : SurgeryDecoder::Separate);
                const auto& r = rs[p.sep + k];
                const std::string key = k ? "separate_union_find" : "separate_matching";
                f.set(key, double(r.any_errors)); t.set(key, r.decode_ns / 1e3); j.set("shots_" + key + "_differs_from_joint", double(r.differ_with[k ? JU : JM]));
            }
            j.set("failures", f); j.set("decode_us_per_shot", t);
            Json q = Json::object();
            q.set("two_pass_union_find_vs_joint_union_find", pair_json(pair_of(rs, CU, JU))); q.set("two_pass_union_find_vs_joint_matching", pair_json(pair_of(rs, CU, JM)));
            q.set("two_pass_union_find_vs_two_pass_matching", pair_json(pair_of(rs, CU, CM))); q.set("rules_vs_unfiltered_union_find", pair_json(pair_of(rs, CU, CUu)));
            q.set("rules_vs_unfiltered_matching", pair_json(pair_of(rs, CM, CMu)));
            j.set("paired", q);
            pj.push(j);
        }
        say(text("   edges of these joint graphs whose mechanisms flip different observables: %d (largest probability of the mechanisms in the minority %.1e)\n", mixed, minority));
        say("\n   paired on the same shots (first decoder against second; both with the default rules unless named)\n");
        say("   point                          | 2p-UF against joint UF               | 2p-UF against joint M                | 2p-UF against 2p-M                   |"
            " rules against unfiltered, 2p-UF      | rules against unfiltered, 2p-M\n");
        for (const auto& p : all)
            say(text("   %-30s | %s | %s | %s | %s | %s\n", p.c.label().c_str(), pair_text(pair_of(p.rs, CU, JU)).c_str(), pair_text(pair_of(p.rs, CU, JM)).c_str(),
                     pair_text(pair_of(p.rs, CU, CM)).c_str(), pair_text(pair_of(p.rs, CU, CUu)).c_str(), pair_text(pair_of(p.rs, CM, CMu)).c_str()));
        // totals over the points of a chip and a distance
        say("\n   summed over the points of a chip and a distance (the paired counts add)\n");
        Json sj = Json::array();
        for (const std::string chip : {"beta1", "alpha1_v11"})
            for (int d : {3, 5, 7}) {
                long f[kDec] = {}; Pair uj, um, ru, rm; int n = 0;
                double lo_u = 1e9, hi_u = 0, lo_m = 1e9, hi_m = 0;   // decode time of the two-pass decoders over that of joint union-find
                double lo_x = 1e9, hi_x = 0;                         // of two union-find passes over that of joint matching
                auto acc = [](Pair& a, const Pair& b) { a.first += b.first; a.second += b.second; };
                for (const auto& p : all) {
                    if (p.c.chip != chip || p.c.d != d) continue;
                    ++n;
                    for (int k = 0; k < kDec; ++k) f[k] += p.rs[std::size_t(k)].any_errors;
                    acc(uj, pair_of(p.rs, CU, JU)); acc(um, pair_of(p.rs, CU, CM)); acc(ru, pair_of(p.rs, CU, CUu)); acc(rm, pair_of(p.rs, CM, CMu));
                    const double u = p.rs[CU].decode_ns / p.rs[JU].decode_ns, m = p.rs[CM].decode_ns / p.rs[JU].decode_ns;
                    const double x = p.rs[CU].decode_ns / p.rs[JM].decode_ns;
                    lo_u = std::min(lo_u, u); hi_u = std::max(hi_u, u); lo_m = std::min(lo_m, m); hi_m = std::max(hi_m, m); lo_x = std::min(lo_x, x); hi_x = std::max(hi_x, x);
                }
                if (!n) continue;
                auto ratio = [](long a, long b) { return b ? double(a) / double(b) : 0.0; };
                say(text("   %-12s d=%d (%d points): joint M %5ld, joint UF %5ld, unfiltered 2p-M %5ld, 2p-UF %5ld, rules 2p-M %5ld, 2p-UF %5ld;  2p-UF / joint UF %.3f, 2p-UF / joint M %.3f, 2p-UF / 2p-M %.3f\n",
                         chip == "beta1" ? "Beta-1" : "Alpha-1 v1.1", d, n, f[JM], f[JU], f[CMu], f[CUu], f[CM], f[CU], ratio(f[CU], f[JU]), ratio(f[CU], f[JM]), ratio(f[CU], f[CM])));
                say(text("                2p-UF against joint UF %s;  against 2p-M %s\n                rules against unfiltered: 2p-UF %s;  2p-M %s\n"
                         "                decode time over that of joint UF: 2p-UF %.2f to %.2f, 2p-M %.2f to %.2f;  over that of joint M: 2p-UF %.2f to %.2f\n",
                         pair_text(uj).c_str(), pair_text(um).c_str(), pair_text(ru).c_str(), pair_text(rm).c_str(), lo_u, hi_u, lo_m, hi_m, lo_x, hi_x));
                Json o = Json::object();
                o.set("chip", chip); o.set("d", d); o.set("points", n);
                Json fj = Json::object();
                for (int k = 0; k < kDec; ++k) fj.set(kDecKey[k], double(f[k]));
                o.set("failures", fj);
                o.set("two_pass_union_find_vs_joint_union_find", pair_json(uj)); o.set("two_pass_union_find_vs_two_pass_matching", pair_json(um));
                o.set("rules_vs_unfiltered_union_find", pair_json(ru)); o.set("rules_vs_unfiltered_matching", pair_json(rm));
                sj.push(o);
            }
        // one decoder per observable against one joint decoder: the same predictions, and what the joint one saves
        {
            long n = 0, differ[2] = {};
            double lo[2] = {1e9, 1e9}, hi[2] = {};
            for (const auto& p : all) {
                if (!p.sep) continue;
                n += p.c.shots;
                for (std::size_t k : {std::size_t(0), std::size_t(1)}) {
                    const std::size_t joint = k ? JU : JM;
                    const double r = p.rs[p.sep + k].decode_ns / p.rs[joint].decode_ns;
                    differ[k] += p.rs[p.sep + k].differ_with[joint]; lo[k] = std::min(lo[k], r); hi[k] = std::max(hi[k], r);
                }
            }
            say(text("   the operations decoded with one decoder per observable (%ld shots): its prediction differs from the joint decoder's in %ld shots with matching\n"
                     "                and %ld with union-find; its decode time is %.2f to %.2f times the joint one's with matching, %.2f to %.2f times with union-find\n",
                     n, differ[0], differ[1], lo[0], hi[0], lo[1], hi[1]));
        }
        Json s1 = Json::object();
        s1.set("points", pj); s1.set("by_distance", sj);
        out.set("logical_failures", s1);
        std::fprintf(stderr, "  [section 1: %.0f s]\n", since(t_all));
    }

    // ------------------------------------------------------------------ 2. what the hints cost in distance
    const long n_pairs = smoke ? 2000 : 2000000;
    say("\n2. What the hints cost in distance.\n"
        "\n2a. Every fault mechanism inside the two graphs that flips a detector of the decoded type, on its own (its detectors of both types are the\n"
        "   defects). Wrong with one pass = decoded wrongly without hints. Broken = decoded wrongly with the hints and rightly without; repaired =\n"
        "   the reverse. In brackets the summed probability of those mechanisms. A decoder that reaches the code distance breaks none. Those that\n"
        "   the rules still break with a union-find second pass are listed (edges with their lengths). Last column: of the mechanisms in the first\n"
        "   pass's graph, the share by probability that flips no detector of the decoded type; where the first pass finds one of these, none of the\n"
        "   edges it names has fired.\n");
    say("   point                           mechanisms  summed p | wrong with one pass: joint UF, joint M | unfiltered, 2p-UF: broken / repaired, 2p-M | rules, 2p-UF              2p-M                     | first pass only\n");
    std::string detail;
    {
        Json aj = Json::array(), rj = Json::array();
        for (auto& p : all) {
            const Case& c = p.c;
            SurgerySetup& M = *p.M;
            const auto faults = surgery_faults(M, true);
            std::vector<SweepTask> tasks = {{U, unfiltered}, {X, unfiltered}, {U, {}}, {X, {}}};
            if (in_rules(c)) for (const auto& r : kRules) tasks.push_back({U, options_of(r)});
            const auto w = single_sweeps(M, faults, tasks);
            auto cell = [&](std::size_t k) { return text("%4ld (%.2e) / %-4ld", w[k].broken, w[k].broken_p, w[k].repaired); };
            double first_p = 0, first_only_p = 0;
            for (const auto& f : faults) if (!f.other.empty() && f.other.size() <= 2) { first_p += f.p; if (f.dets.empty()) first_only_p += f.p; }
            say(text("   %-30s %11ld  %8.3f | %9ld (%.2e)   %5ld (%.2e) | %s   %-19s | %s   %-19s | %.3f\n", c.label().c_str(), w[0].cases, w[0].total_p, w[0].wrong_plain, w[0].wrong_plain_p, w[1].wrong_plain,
                     w[1].wrong_plain_p, cell(0).c_str(), cell(1).c_str(), cell(2).c_str(), cell(3).c_str(), first_only_p / first_p));
            Json j = c.json(), left = Json::array();
            j.set("first_graph_p", first_p); j.set("first_graph_only_p", first_only_p);
            if (w[2].broken > 0) say(broken_faults(M, faults, left));
            j.set("union_find_second_pass_unfiltered", sweep_json(w[0], true)); j.set("matching_second_pass_unfiltered", sweep_json(w[1], true));
            j.set("union_find_second_pass", sweep_json(w[2], true)); j.set("matching_second_pass", sweep_json(w[3], true)); j.set("broken_by_the_rules", left);
            aj.push(j);
            if (!in_rules(c)) continue;
            // the rules one by one; more pairs at distance 5, where few of them are broken
            const long np = c.d == 5 ? 4 * n_pairs : n_pairs;
            const auto& rs = p.rs;
            std::vector<FaultSweep> pairs;
            for (const auto& r : kRules) pairs.push_back(sweep_fault_pairs(M, faults, np, 4242, U, options_of(r)));
            const FaultSweep p_m = sweep_fault_pairs(M, faults, np, 4242, X), p_mu = sweep_fault_pairs(M, faults, np, 4242, X, unfiltered);
            detail += text("\n   %s: %ld shots, joint union-find %ld failures; %ld pairs decoded of %ld drawn (summed probability of the mechanisms %.3f), %ld of them wrong without hints\n",
                           c.label().c_str(), c.shots, rs[JU].any_errors, pairs[0].cases, pairs[0].drawn, pairs[0].total_p, pairs[0].wrong_plain);
            detail += "     rule                                       failures  against the default                     | single faults: broken (p)      repaired | pairs: wrong  broken  repaired  per shot\n";
            Json jr = c.json(), rules = Json::array();
            for (std::size_t k = 0; k < kNRules; ++k) {
                const Rule& r = kRules[k];
                const FaultSweep& s = w[4 + k];
                const FaultSweep& q = pairs[k];
                const Pair pr = pair_of(rs, std::size_t(r.at), CU);
                expect(rs, std::size_t(r.at), SurgeryDecoder::CorrelatedUF, options_of(r));
                const double per_shot = q.per_shot(q.broken);
                detail += text("     %-42s %8ld  %-37s | %21ld (%.2e) %9ld | %12ld %7ld %9ld  %.2e\n", r.name, rs[std::size_t(r.at)].any_errors, r.at == CU ? "" : pair_text(pr).c_str(), s.broken,
                               s.broken_p, s.repaired, q.wrong, q.broken, q.repaired, per_shot);
                Json o = Json::object();
                o.set("rule", r.key); o.set("support", hint_support_name(r.support)); o.set("exclusive", r.exclusive); o.set("weights", r.weights == kOwn ? "independent" : "relative");
                o.set("failures", double(rs[std::size_t(r.at)].any_errors)); o.set("vs_default", pair_json(pr)); o.set("vs_joint_union_find", pair_json(pair_of(rs, std::size_t(r.at), JU)));
                o.set("single_faults", sweep_json(s, true)); o.set("fault_pairs", sweep_json(q, false)); o.set("broken_pairs_per_shot_estimate", per_shot);
                rules.push(o);
            }
            detail += text("     matching second pass: pairs wrong %ld, broken %ld, repaired %ld with the default rules; %ld, %ld, %ld unfiltered (%ld wrong without hints)\n", p_m.wrong, p_m.broken,
                           p_m.repaired, p_mu.wrong, p_mu.broken, p_mu.repaired, p_m.wrong_plain);
            jr.set("failures_joint_union_find", double(rs[JU].any_errors)); jr.set("pairs_drawn", double(np)); jr.set("rules", rules);
            Json m = Json::object();
            m.set("fault_pairs", sweep_json(p_m, false)); m.set("fault_pairs_unfiltered", sweep_json(p_mu, false));
            jr.set("matching_second_pass", m);
            rj.push(jr);
        }
        say(text("\n2b. The rules one by one, union-find second pass. support: which of the edges named by one edge of the first correction may be made\n"
                 "   cheaper (\"group\": those with a fired detector at an end, or all of them when none has one). exclusive: taken from the likeliest down, an\n"
                 "   edge is left alone if it would be the second of its group to reach a vertex that did not fire. weights: the likeliest edge of the\n"
                 "   group as on its own, log((1 - c_max) / c_max), any other log(c_max / c) above it, unless \"own weights\" is named: each edge on its\n"
                 "   own, log((1 - c) / c). An edge with c >= 1/2 costs nothing.\n"
                 "   failures: on the shots of section 1, with the paired comparison against the default rule.\n"
                 "   pairs: %ld draws (%ld at d = 5) of two mechanisms, each in proportion to its probability (seed 4242, the same draws for every\n"
                 "   rule). Two outcomes of one noise channel, or one mechanism twice, cannot occur in one shot: such a draw is no pair and is not\n"
                 "   decoded. From d = 5 up two faults are within the code's reach, so a broken pair is a failure below the distance; at d = 3 two\n"
                 "   faults can defeat the code itself. \"per shot\": broken / drawn x (summed probability)^2 / 2, the number of such pairs a shot would\n"
                 "   hold if every pair in it counted on its own; an estimate of scale, not a measurement.\n", n_pairs, 4 * n_pairs));
        say(detail);
        Json s2 = Json::object();
        s2.set("single_faults", aj); s2.set("pair_seed", 4242); s2.set("points", rj);
        out.set("hint_rules", s2);
        std::fprintf(stderr, "  [sections 2a, 2b: %.0f s]\n", since(t_all));
    }
    // the same patch with less noise: a decoder that fails on single faults falls behind as the noise falls
    {
        const long n = smoke ? 2 * shots : 10 * shots;
        say(text("\n2c. One patch in memory at d = 3 with every error probability of the noise model multiplied by k (seed 25 for Z and 7944 for X, %ld shots\n"
                 "   each; summed p: the summed probability of the fault mechanisms). Unfiltered hints break single faults in memory-Z and none in\n"
                 "   memory-X (2a). Shots with a wrong observable; then the two-pass union-find decoder against joint union-find, paired on the same shots\n", n));
        say("   basis    k   summed p |  joint M   joint UF | unfiltered: 2p-M   2p-UF |  rules: 2p-M   2p-UF | unfiltered 2p-UF against joint UF    | rules 2p-UF against joint UF\n");
        const Chip& chip = chips.at("beta1/memory/3");
        const std::vector<SurgeryDecoderSpec> specs = {{SurgeryDecoder::Joint, {}}, {SurgeryDecoder::JointUF, {}}, {SurgeryDecoder::Correlated, unfiltered},
                                                       {SurgeryDecoder::CorrelatedUF, unfiltered}, {SurgeryDecoder::Correlated, {}}, {SurgeryDecoder::CorrelatedUF, {}}};
        Json lj = Json::array();
        for (char b : {'Z', 'X'}) for (double k : {1.0, 0.5, 0.25, 0.125}) {
            auto M = prepare_surgery(chip.D, chip.R, scaled_noise(noise_model(chip.D, chip.R), k), surgery_memory(3, 14, b), b, true);
            double total = 0; for (const auto& f : surgery_faults(M, true)) total += f.p;
            const auto rs = run_surgery_decoders(M, n, b == 'Z' ? 25 : 7944, specs);
            say(text("   %c      %5.3f   %8.4f | %8ld   %8ld | %16ld %7ld | %12ld %7ld | %s | %s\n", b, k, total, rs[JM].any_errors, rs[JU].any_errors, rs[CMu].any_errors, rs[CUu].any_errors,
                     rs[CM].any_errors, rs[CU].any_errors, pair_text(pair_of(rs, CUu, JU)).c_str(), pair_text(pair_of(rs, CU, JU)).c_str()));
            Json o = Json::object();
            o.set("basis", std::string(1, b)); o.set("noise_scale", k); o.set("shots", double(n)); o.set("summed_p", total);
            Json f = Json::object();
            for (int i = 0; i < kDec; ++i) f.set(kDecKey[i], double(rs[std::size_t(i)].any_errors));
            o.set("failures", f);
            o.set("unfiltered_two_pass_union_find_vs_joint_union_find", pair_json(pair_of(rs, CUu, JU))); o.set("two_pass_union_find_vs_joint_union_find", pair_json(pair_of(rs, CU, JU)));
            o.set("rules_vs_unfiltered_union_find", pair_json(pair_of(rs, CU, CUu)));
            lj.push(o);
        }
        out.set("less_noise", lj);
        std::fprintf(stderr, "  [section 2c: %.0f s]\n", since(t_all));
    }
    // distance 5 again on more shots, for the comparisons that 100000 shots leave open; seeds that no other section uses
    {
        struct More { const char* chip; const char* op; const char* in; long times; std::uint64_t seed; };
        const std::vector<More> more = {{"beta1", "memory", "Z", 20, 9001}, {"beta1", "memory", "X", 20, 9002}, {"beta1", "cnot", "00", 5, 9003}, {"alpha1_v11", "cnot", "00", 10, 9004}};
        CorrelatedOptions group; group.exclusive = false;
        struct Alternative { const char* name; const char* key; CorrelatedOptions o; };
        const std::vector<Alternative> alt = {{"unfiltered hints", "unfiltered", unfiltered}, {"without the exclusive rule", "group", group}, {"four passes", "four_passes", vars[0].o},
                                              {"hints from clusters", "cluster_hints", vars[1].o}, {"strength 0.75", "strength_0.75", vars[2].o}};
        const std::size_t n_alt[2] = {alt.size(), 2};   // of these with a union-find and with a matching second pass
        say("\n2d. Distance 5 on more shots, with seeds of their own (9001 to 9004). Shots with a wrong observable, and each alternative paired against\n"
            "   the default rules with the same second pass: positive means that the default fails less\n");
        Json mj = Json::array();
        for (const auto& m : more) {
            const Point* p = nullptr;
            for (const auto& q : all) if (q.c.chip == m.chip && is(q.c, m.op, m.in) && q.c.d == (smoke ? 3 : 5)) p = &q;
            if (!p) throw std::runtime_error("section 2d: no such point");
            const long n = smoke ? 2 * shots : m.times * shots;
            std::vector<SurgeryDecoderSpec> specs = {{SurgeryDecoder::JointUF, {}}, {SurgeryDecoder::Joint, {}}};
            for (int second = 0; second < 2; ++second) {
                const auto dec = second == 0 ? SurgeryDecoder::CorrelatedUF : SurgeryDecoder::Correlated;
                specs.push_back({dec, {}});
                for (std::size_t k = 0; k < n_alt[second]; ++k) specs.push_back({dec, alt[k].o});
            }
            const auto rs = run_surgery_decoders(*p->M, n, m.seed, specs);
            Case c = p->c; c.shots = n; c.seed = m.seed;
            say(text("   %s: %ld shots (seed %llu), joint matching %ld failures, joint union-find %ld\n", c.label().c_str(), n, static_cast<unsigned long long>(m.seed), rs[1].any_errors, rs[0].any_errors));
            Json j = c.json(), sj = Json::array();
            j.set("failures_joint_matching", double(rs[1].any_errors)); j.set("failures_joint_union_find", double(rs[0].any_errors));
            std::size_t at = 2;
            for (int second = 0; second < 2; ++second) {
                const std::size_t def = at++;
                const auto dec = second == 0 ? SurgeryDecoder::CorrelatedUF : SurgeryDecoder::Correlated;
                expect(rs, def, dec);
                say(text("     %-46s %7ld\n", second == 0 ? "union-find second pass, default" : "matching second pass, default", rs[def].any_errors));
                Json o = Json::object(), aj = Json::array();
                o.set("second_pass", second == 0 ? "union_find" : "matching"); o.set("failures_default", double(rs[def].any_errors));
                for (std::size_t k = 0; k < n_alt[second]; ++k, ++at) {
                    expect(rs, at, dec, alt[k].o);
                    const Pair pr = pair_of(rs, at, def);
                    say(text("       %-44s %7ld  %s\n", alt[k].name, rs[at].any_errors, pair_text(pr).c_str()));
                    Json a = Json::object();
                    a.set("alternative", alt[k].key); a.set("failures", double(rs[at].any_errors)); a.set("vs_default", pair_json(pr));
                    aj.push(a);
                }
                o.set("alternatives", aj);
                sj.push(o);
            }
            j.set("second_passes", sj);
            mj.push(j);
        }
        out.set("more_shots", mj);
        std::fprintf(stderr, "  [section 2d: %.0f s]\n", since(t_all));
    }
    // shots in which leakage is the only error: the setup of the full noise model, sampled with every other error off
    {
        const long n = smoke ? 2 * shots : 10 * shots;
        say(text("\n2e. Leakage. The mechanisms of 2a and 2b are the Pauli errors of the noise model. Leakage is in the shots of every other section, but in\n"
                 "   neither the lists of mechanisms nor the decoders' weights. Here it is the only error: one patch in memory, Beta-1's leakage rates, every\n"
                 "   other error off (%ld shots each, seeds 9101 to 9104). events: leaked qubits a shot. Shots with a wrong observable; then the\n"
                 "   two-pass decoder with the default rules against one pass of the same kind, paired on the same shots\n", n));
        say("   point           events |  joint M   joint UF | unfiltered: 2p-M   2p-UF |  rules: 2p-M   2p-UF | rules 2p-UF against joint UF         | rules 2p-M against joint M\n");
        const std::vector<SurgeryDecoderSpec> specs = {{SurgeryDecoder::Joint, {}}, {SurgeryDecoder::JointUF, {}}, {SurgeryDecoder::Correlated, unfiltered},
                                                       {SurgeryDecoder::CorrelatedUF, unfiltered}, {SurgeryDecoder::Correlated, {}}, {SurgeryDecoder::CorrelatedUF, {}}};
        Json lj = Json::array();
        std::uint64_t seed = 9101;
        for (int d : smoke ? std::vector<int>{3} : std::vector<int>{3, 5})
            for (char b : {'Z', 'X'}) {
                Case c{"beta1", "memory", std::string(1, b), d, b, seed++, n};
                const Chip& chip = chips.at(c.chip_key());
                NoiseModel nm = noise_model(chip.D, chip.R);
                auto M = prepare_surgery(chip.D, chip.R, nm, c.experiment(), b, true);
                nm.only("leakage"); nm.dqlr_err = 0;
                M.frame = prepare_surgery(chip.D, chip.R, nm, c.experiment(), b).frame;
                const auto rs = run_surgery_decoders(M, n, c.seed, specs);
                say(text("   memory-%c d=%d   %.4f | %8ld   %8ld | %16ld %7ld | %12ld %7ld | %s | %s\n", b, d, rs[JM].leak_events_per_shot, rs[JM].any_errors, rs[JU].any_errors, rs[CMu].any_errors,
                         rs[CUu].any_errors, rs[CM].any_errors, rs[CU].any_errors, pair_text(pair_of(rs, CU, JU)).c_str(), pair_text(pair_of(rs, CM, JM)).c_str()));
                Json o = c.json();
                o.set("leak_events_per_shot", rs[JM].leak_events_per_shot);
                Json f = Json::object();
                for (int i = 0; i < kDec; ++i) f.set(kDecKey[i], double(rs[std::size_t(i)].any_errors));
                o.set("failures", f);
                o.set("two_pass_union_find_vs_joint_union_find", pair_json(pair_of(rs, CU, JU))); o.set("two_pass_matching_vs_joint_matching", pair_json(pair_of(rs, CM, JM)));
                o.set("unfiltered_two_pass_union_find_vs_joint_union_find", pair_json(pair_of(rs, CUu, JU))); o.set("rules_vs_unfiltered_union_find", pair_json(pair_of(rs, CU, CUu)));
                lj.push(o);
            }
        out.set("leakage_only", lj);
        std::fprintf(stderr, "  [section 2e: %.0f s]\n", since(t_all));
    }

    // ------------------------------------------------------------------ 3. variants that are not the default
    say("\n3. Variants, union-find second pass, default rules, on the shots of section 1; paired against the default (two passes, hints from the\n"
        "   correction, full strength). four passes: the joint correction re-weights the other type's graph, whose second correction re-weights the\n"
        "   joint graph again. clusters: hints from every fully grown edge of the first pass, not only its correction. strength s: weights moved\n"
        "   the fraction s of the way to the conditional weight. Section 2d has the first three on more shots at d = 5\n");
    {
        Json vj = Json::array();
        for (const auto& p : all) {
            if (!in_variants(p.c)) continue;
            const auto& rs = p.rs;
            say(text("   %s\n     %-20s %6ld failures  %-37s  %7.2f us per shot\n", p.c.label().c_str(), "default", rs[CU].any_errors, "", rs[CU].decode_ns / 1e3));
            Json j = p.c.json(), list = Json::array();
            j.set("failures_default", double(rs[CU].any_errors)); j.set("decode_us_per_shot_default", rs[CU].decode_ns / 1e3);
            for (std::size_t k = 0; k < vars.size(); ++k) {
                expect(rs, p.vars + k, SurgeryDecoder::CorrelatedUF, vars[k].o);
                const auto& r = rs[p.vars + k];
                const Pair pr = pair_of(rs, p.vars + k, CU);
                say(text("     %-20s %6ld failures  %s  %7.2f us per shot\n", vars[k].name, r.any_errors, pair_text(pr).c_str(), r.decode_ns / 1e3));
                Json o = Json::object();
                o.set("variant", vars[k].key); o.set("failures", double(r.any_errors)); o.set("vs_default", pair_json(pr)); o.set("decode_us_per_shot", r.decode_ns / 1e3);
                list.push(o);
            }
            j.set("variants", list);
            vj.push(j);
        }
        out.set("variants", vj);
    }

    // ------------------------------------------------------------------ 4. operations and model cycles
    {
        const std::vector<UFCostModel> models = {UFCostModel::serial_bram(), UFCostModel::parallel_growth()};
        say(text("\n4. Operations and cycles of whole-experiment decodes on the two hardware models of docs/design/streaming-union-find-fpga.md (%.0f MHz):\n"
                 "   S serial, block RAM;  P parallel growth. One pass = joint union-find; two passes = the first pass on the other type's graph, the hint\n"
                 "   transfer (a table row per edge of the first correction, its pairs tested against the syndrome; a row in which no edge has a fired end is\n"
                 "   read twice), and the second pass on the joint graph, one after the other. Cycles per shot: mean / 99.9th percentile / largest seen; the\n"
                 "   mean also in microseconds. A shot without defects of the decoded type costs one cycle on either decoder. A model of two designs:\n"
                 "   nothing here ran on hardware.\n", models[0].clock_mhz));
        Json hj = Json::array();
        for (const auto& p : all) {
            const Case& c = p.c;
            if (!in_rules(c)) continue;
            const SurgerySetup& M = *p.M;
            const auto P = run_correlated_profile(M, c.shots, c.seed, models);
            const double nb = double(std::max(P.both, 1L));
            say(text("\n   %s: operation %.2f us; %ld of %ld shots have defects of the decoded type, %ld of both types (failures %ld one pass, %ld two passes)\n", c.label().c_str(),
                     M.prog.duration_ns / 1e3, P.decoded, P.shots, P.both, P.any_plain, P.any_correlated));
            say(text("     graphs: joint %d detectors, %zu edges; first pass %zu detectors, %zu edges\n", M.jdem.n_det, M.jdem.edges.size(), M.other_detectors.size(), M.other_uf->edge.size()));
            say(text("     per shot with defects of both types: %.2f table rows (%.2f of them without a fired end), %.1f pairs in them, %.1f let through by the rules, %.2f edges made cheaper\n"
                     "     (%.3f to length 0)\n", double(P.counts.hint_lookups) / nb, double(P.counts.hint_fallback_rows) / nb, double(P.counts.hint_pairs) / nb,
                     double(P.counts.hint_pairs - P.counts.hint_dropped) / nb, double(P.counts.hint_edges) / nb, double(P.counts.hint_erased) / nb));
            Json j = c.json();
            j.set("duration_ns", M.prog.duration_ns); j.set("shots_with_decoded_defects", double(P.decoded)); j.set("shots_with_both", double(P.both));
            j.set("failures_one_pass", double(P.any_plain)); j.set("failures_two_passes", double(P.any_correlated));
            Json cj = Json::object();
            cj.set("first_pass_runs", double(P.counts.other_runs)); cj.set("second_pass_runs", double(P.counts.joint_runs)); cj.set("table_rows", double(P.counts.hint_lookups));
            cj.set("pairs_in_rows", double(P.counts.hint_pairs)); cj.set("rows_without_a_fired_end", double(P.counts.hint_fallback_rows)); cj.set("pairs_in_those", double(P.counts.hint_fallback_pairs));
            cj.set("pairs_dropped", double(P.counts.hint_dropped)); cj.set("edges_made_cheaper", double(P.counts.hint_edges)); cj.set("edges_to_length_zero", double(P.counts.hint_erased));
            Json op = Json::object(), o1 = Json::object(), o2 = Json::object(), o3 = Json::object();
            for (int i = 0; i < UFOpCounts::kFields; ++i) {
                o1.set(UFOpCounts::name(i), double(P.plain.get(i))); o2.set(UFOpCounts::name(i), double(P.counts.other.get(i))); o3.set(UFOpCounts::name(i), double(P.counts.joint.get(i)));
            }
            op.set("one_pass", o1); op.set("first_pass", o2); op.set("second_pass", o3);
            cj.set("union_find_operations", op);
            j.set("counts", cj);
            Json mj = Json::object();
            for (std::size_t m = 0; m < models.size(); ++m) {
                const double us = 1.0 / models[m].clock_mhz;
                const double one = StreamProfile::mean(P.plain_cycles[m]), two = StreamProfile::mean(P.correlated_cycles[m]);
                say(text("     %s  one pass %8.1f / %6ld / %6ld (%6.2f us)   two passes %8.1f / %6ld / %6ld (%6.2f us) = first %.1f + hints %.1f + second %.1f;  x%.2f of one pass\n",
                         m == 0 ? "S" : "P", one, StreamProfile::quantile(P.plain_cycles[m], 0.999), StreamProfile::max(P.plain_cycles[m]), one * us, two,
                         StreamProfile::quantile(P.correlated_cycles[m], 0.999), StreamProfile::max(P.correlated_cycles[m]), two * us, StreamProfile::mean(P.first_cycles[m]),
                         StreamProfile::mean(P.hint_cycles[m]), StreamProfile::mean(P.second_cycles[m]), one > 0 ? two / one : 0.0));
                Json o = Json::object();
                o.set("clock_mhz", models[m].clock_mhz);
                o.set("one_pass_cycles", hist_json(P.plain_cycles[m])); o.set("two_pass_cycles", hist_json(P.correlated_cycles[m]));
                o.set("first_pass_cycles", hist_json(P.first_cycles[m])); o.set("hint_cycles", hist_json(P.hint_cycles[m])); o.set("second_pass_cycles", hist_json(P.second_cycles[m]));
                o.set("two_pass_over_one_pass_mean", one > 0 ? two / one : 0.0);
                mj.set(models[m].name, o);
            }
            j.set("models", mj);
            hj.push(j);
        }
        out.set("hardware_model", hj);
    }

    const double secs = since(t_all);
    say(text("\nstudy complete in %.0f s\n", secs));
    out.set("shots", double(shots)); out.set("runtime_s", secs);
    out.set("provenance", provenance(g_opt, "frame Monte Carlo: memory 11 + 14 rounds (memory-X adds 7919), the seeds of the Gamma-1 review's distance scaling; operations "
                                            "1000 + 100 d + 10 k (+5 for Beta-1), k = 0 ZZ, 1 XX, 2 CNOT Z, 3 CNOT X, the seeds of surgery_study; less noise 25 (Z) and 7944 (X); fault pairs 4242; more shots at d = 5 9001 to 9004; leakage only 9101 to 9104"));
    std::ostringstream json;
    out.dump(json); json << "\n";
    const std::string contents[] = {json.str(), g_txt};
    for (int i = 0; i < 2; ++i) {
        const std::string path = g_opt.path(kOutputs[i]);
        std::ofstream f(path);
        f << contents[i];
        f.close();
        if (!f) return cannot_write(path);
    }
    return 0;
}
