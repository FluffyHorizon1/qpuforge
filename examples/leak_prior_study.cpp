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
//   4. an independent repeat of the x10 points of 2 and of the reset alone in 3: fresh seeds, more shots, exact
//      matching; then both sets together
//   5. the strength of the prior: the x10 shots of d = 5 decoded with the prior of a chip with less or more leakage
// Every comparison of two runs is made shot by shot (ShotRecord): the difference in failures with its paired error.
// Each is also given for the shots without a leakage excitation alone. A prior that only modelled leakage would change
// nothing there or cost a little; what it gains there is a gain on Pauli noise, not on leakage.
// Writes results/leak_prior_study.{txt,json}. Options as for the reviews ([shots] [--out DIR] [--cache FILE] [--smoke]).
#include "review_util.hpp"
#include <array>
#include <chrono>
#include <cstdarg>
#include <map>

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
struct Pair {
    long n{0}, both{0}, first{0}, second{0}, same{0};
    long n_second() const { return both + second; }
    Pair& operator+=(const Pair& o) { n += o.n; both += o.both; first += o.first; second += o.second; same += o.same; return *this; }
    Pair operator-(const Pair& o) const { return {n - o.n, both - o.both, first - o.first, second - o.second, same - o.same}; }
};
// quiet: only the shots in which no leakage excitation started
static Pair pair_of(const ShotRecord& A, const ShotRecord& B, bool quiet = false) {
    Pair p;
    for (std::size_t s = 0; s < std::min(A.failed.size(), B.failed.size()); ++s) {
        if (quiet && A.leaked[s]) continue;
        const bool a = A.failed[s] != 0, b = B.failed[s] != 0;
        ++p.n;
        p.both += a && b; p.first += a && !b; p.second += !a && b; p.same += A.syndrome[s] == B.syndrome[s];
    }
    return p;
}
static std::string pair_text(const Pair& p) {
    const double se = std::sqrt(double(p.first + p.second)); const long dl = p.first - p.second;
    char buf[160];
    std::snprintf(buf, sizeof buf, "%+ld +/- %.1f (z %+.1f; %ld : %ld) of %ld", dl, se, se > 0 ? double(dl) / se : 0.0, p.first, p.second, p.n_second());
    return buf;
}
// The comparisons of sections 2 to 4 over all shots of one set: how many, how many with |z| > 2, and how many of those are expected if no run is
// better than another. Given the n shots on which two runs differ, either side is then as likely, and the count of one side is binomial (n, 1/2).
static long g_compared = 0, g_beyond_2 = 0;
static double g_beyond_2_by_chance = 0;
static double beyond_2_by_chance(long n) {
    double p = 0;
    for (long a = 0; a <= n; ++a) {
        const double d = double(2 * a - n);
        if (d * d > 4 * double(n)) p += std::exp(std::lgamma(double(n) + 1) - std::lgamma(double(a) + 1) - std::lgamma(double(n - a) + 1) - double(n) * std::log(2.0));
    }
    return p;
}
static Json pair_json(const Pair& p) {
    Json o = Json::object();
    const double se = std::sqrt(double(p.first + p.second)); const long dl = p.first - p.second;
    o.set("both", double(p.both)); o.set("only_first", double(p.first)); o.set("only_second", double(p.second));
    o.set("difference", double(dl)); o.set("standard_error", se); o.set("z", se > 0 ? double(dl) / se : 0.0);
    o.set("identical_syndromes", p.n ? double(p.same) / double(p.n) : 0.0);
    return o;
}
// a comparison over all shots, and its two parts: the shots without a leakage excitation and those with one
static Json split_json(const Pair& all, const Pair& quiet) {
    Json o = pair_json(all);
    o.set("failures_second", double(all.n_second()));
    for (const bool q : {true, false}) {
        const Pair p = q ? quiet : all - quiet;
        const double se = std::sqrt(double(p.first + p.second));
        Json j = Json::object();
        j.set("shots", double(p.n)); j.set("failures_second", double(p.n_second())); j.set("difference", double(p.first - p.second)); j.set("standard_error", se);
        o.set(q ? "without_excitation" : "with_excitation", j);
    }
    return o;
}

// The five comparisons of a point, in the order they are printed
enum { kPriorNone, kDerivedNone, kAwareDerived, kBlindDerived, kAwareBlind, kPairs };
using Pairs = std::array<Pair, kPairs>;
struct Split { Pairs all, quiet; };                                // all shots; those without a leakage excitation
static const char* const kPairKey[kPairs] = {"prior_vs_none", "derived_vs_none", "derived_aware_vs_derived", "derived_blind_vs_derived", "derived_aware_vs_derived_blind"};
static const char* const kPairName[kPairs] = {"prior - none", "derived - none", "derived+aware - derived", "derived+blind - derived", "aware - blind"};
// the difference in per cent of the second run's failures in the same shots
static std::string percent_text(const Pair& p) {
    if (p.n_second() == 0) return "- (no failures)";
    const double base = double(p.n_second());
    char buf[96];
    std::snprintf(buf, sizeof buf, "%+.1f%% +/- %.1f%%", 100 * double(p.first - p.second) / base, 100 * std::sqrt(double(p.first + p.second)) / base);
    return buf;
}

// One point: a chip and noise model decoded five ways on the same syndromes (the heralds are drawn in every run, so
// the random stream of a shot is the same in all five):
//   none            no prior, heralds not used                  prior           blind prior, heralds not used
//   derived         derived herald weights                      derived+aware   ... on the herald-aware prior
//   derived+blind   derived herald weights on the blind prior
// Prints the prior, the detection events against the two models, and the failures with their paired differences.
// split (optional): the comparisons with exact matching, for the sums of section 4.
static Json decode_point(const char* label, const ChipDesign& D, const ChipReport& Rd, const NoiseModel& nm, int rounds, long n, std::uint64_t seed,
                         const std::vector<DecodeMethod>& meths, Split* split = nullptr) {
    Json o = Json::object();
    auto M = prepare_memory(D, Rd, nm, rounds, 'Z'), Mp = prepare_memory(D, Rd, nm, rounds, 'Z'), Ma = prepare_memory(D, Rd, nm, rounds, 'Z');
    prepare_herald_model(M); prepare_herald_model(Mp);
    HeraldSpec hs; hs.on = true; hs.derived = true;
    apply_leakage_prior(Mp);
    apply_leakage_prior(Ma, &hs);
    const auto& P = Mp.leak_prior;
    const double quiet = expected_defects(M.dem), edge = expected_defects(Mp.dem) - quiet;
    const auto LD = leakage_defects(M.frame, M.exp);
    double seen = 0, most = 0; for (double z : M.herald_model.prior) { seen += z; most = std::max(most, z); }   // measure qubits only
    const long touched = long(std::count_if(P.held.begin(), P.held.end(), [](double v) { return v > 0; }));
    say("     %s: %.4f excitations and %.4f leaked measure-qubit readouts per shot (model; at one readout at most %.1e); the prior adds\n"
        "        %.4f expected faults per shot on %ld of %zu edges (%d new, %.1e without an edge), the herald-aware prior %.4f (%.0f%% of that)\n"
        "        %.1e of them would flip the bit of a leaked readout, which is assigned: %.1e are on the edge without that flip, the rest have none and stay\n",
        label, P.events, seen, most, total(P.held), touched, P.held.size(), P.new_edges, P.dropped_mass, total(Ma.leak_prior.held),
        total(P.held) > 0 ? 100 * total(Ma.leak_prior.held) / total(P.held) : 0.0, P.moved_mass + P.unmoved_mass, P.moved_mass);
    o.set("shots", double(n)); o.set("excitations_per_shot_model", P.events); o.set("leaked_measure_readouts_per_shot_model", seen);
    o.set("largest_leak_probability_at_a_measure_readout", most);
    o.set("prior_faults_per_shot", total(P.held)); o.set("prior_edges", double(touched)); o.set("model_edges", double(P.held.size())); o.set("prior_new_edges", double(P.new_edges));
    o.set("prior_without_edge", P.dropped_mass); o.set("prior_herald_aware_faults_per_shot", total(Ma.leak_prior.held));
    o.set("prior_moved_by_leaked_readouts", P.moved_mass); o.set("prior_without_edge_after_leaked_readouts", P.unmoved_mass);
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
            say("        detection events per shot: %.4f sampled (%.4f excitations); models: %.4f without leakage, leakage adds %.4f (excitation model), %.4f (edge model)\n",
                r[0].mean_defects, r[0].leak_events_per_shot, quiet, LD.defects, edge);
            o.set("excitations_per_shot_sampled", r[0].leak_events_per_shot); o.set("detection_events_sampled", r[0].mean_defects);
            o.set("detection_events_without_leakage_model", quiet); o.set("added_detection_events_excitation_model", LD.defects); o.set("added_detection_events_edge_model", edge);
            o.set("heralds_per_shot", r[0].heralds_per_shot); o.set("herald_true_frac", r[0].herald_true_frac);
            o.set("leak_frac_data", r[0].leak_frac_data); o.set("leak_frac_meas", r[0].leak_frac_meas);
        }
        const Pairs pr = {pair_of(x[1], x[0]), pair_of(x[2], x[0]), pair_of(x[3], x[2]), pair_of(x[4], x[2]), pair_of(x[3], x[4])};
        const Pairs qu = {pair_of(x[1], x[0], true), pair_of(x[2], x[0], true), pair_of(x[3], x[2], true), pair_of(x[4], x[2], true), pair_of(x[3], x[4], true)};
        if (split && meth == DecodeMethod::Auto) *split = {pr, qu};
        long same = n; for (const auto& p : pr) same = std::min(same, p.same);
        for (int k : {kPriorNone, kAwareDerived, kBlindDerived, kAwareBlind}) {
            const Pair& p = pr[std::size_t(k)];
            const double d = double(p.first - p.second);
            ++g_compared; g_beyond_2 += d * d > 4 * double(p.first + p.second); g_beyond_2_by_chance += beyond_2_by_chance(p.first + p.second);
        }
        say("        %-10s failures of %ld: none %ld, prior %ld; derived %ld, derived+aware %ld, derived+blind %ld%s\n"
            "                   prior - none %s; derived+aware - derived %s; derived+blind - derived %s; aware - blind %s\n",
            method_name(meth), n, r[0].logical_errors, r[1].logical_errors, r[2].logical_errors, r[3].logical_errors, r[4].logical_errors,
            same == n ? "" : "  (SYNDROMES DIFFER)", pair_text(pr[kPriorNone]).c_str(), pair_text(pr[kAwareDerived]).c_str(), pair_text(pr[kBlindDerived]).c_str(),
            pair_text(pr[kAwareBlind]).c_str());
        say("                   in the %ld shots without an excitation: prior - none %s; derived+aware - derived %s; derived+blind - derived %s\n", qu[0].n,
            pair_text(qu[kPriorNone]).c_str(), pair_text(qu[kAwareDerived]).c_str(), pair_text(qu[kBlindDerived]).c_str());
        Json m = Json::object();
        const char* names[5] = {"none", "prior", "derived", "derived_aware", "derived_blind"};
        for (std::size_t k = 0; k < 5; ++k) { Json f = Json::object(); f.set("failures", double(r[k].logical_errors)); f.set("eps", r[k].eps_per_round); m.set(names[k], f); }
        Json pj = Json::object();
        for (int k = 0; k < kPairs; ++k) pj.set(kPairKey[k], split_json(pr[std::size_t(k)], qu[std::size_t(k)]));
        m.set("paired", pj);
        o.set(method_key(meth), m);
    }
    return o;
}

// Gamma-1 at distance d with its report. scheme: 0 = leakage-removing reset alone, 1 = with DQLR that dumps the leakage, 2 = with DQLR that
// leaves it on the measure qubit. Designing and analysing the chip takes most of the set-up time: done once per distance and scheme.
struct Design { ChipDesign D; ChipReport R; };
static const Design& design(int d, int scheme = 0) {
    static std::map<std::pair<int, int>, Design> made;
    auto it = made.find({d, scheme});
    if (it == made.end()) {
        Design x;
        if (scheme > 0) { x.D = design(d).D; x.D.leakage.dqlr = true; x.D.leakage.dqlr_transfer = scheme == 2; }
        else x.D = gamma1(d);
        x.R = prepared_report(x.D);
        it = made.emplace(std::make_pair(d, scheme), std::move(x)).first;
    }
    return it->second;
}

int main(int argc, char** argv) {
    g_opt = parse(argc, argv, 100000);
    const long shots = g_opt.shots;
    const auto t_all = std::chrono::steady_clock::now();
    Json out = Json::object();
    const int R = 14;                                              // rounds of the memory runs (as in decoder_study2)
    const std::vector<int> dists = g_opt.smoke ? std::vector<int>{3, 5} : std::vector<int>{3, 5, 7};
    const std::vector<DecodeMethod> both = {DecodeMethod::Auto, DecodeMethod::UnionFind};
    say("Leakage prior study, Gamma-1 physics at d = 3, 5 and 7: %d-round memory-Z runs. Sections 2 and 3: %ld shots per point (twice that at d = 7)\n", R, shots);
    say("Paired comparisons (two runs on the same shots): \"A - B d +/- s (z; a : b) of n\": a shots fail only in A and b only in B, d = a - b is the\n"
        "difference in failures, s = sqrt(a + b) its paired standard error, z = d / s, and n the failures of B in the shots compared. A percentage\n"
        "is d / n. With few shots on which the runs differ the error is rough, and 0 : 0 says only that none was seen\n");

    // ------------------------------------------------------------------ 1. the model against the sampler
    say("\n1. Leakage as the only noise of Gamma-1 (every other source off): every detection event comes from an excitation.\n"
        "   excitation model = leakage_defects (one excitation at a time, branch by branch; first order in the leakage probabilities);\n"
        "   edge model = the prior's edges as independent faults (what a decoder with the prior assumes). The sampled mean is over 16 runs with\n"
        "   their own seeds, its error from their scatter. The deviation of the excitation model is given with that error\n");
    {
        Json mj = Json::object();
        const int parts = 16;
        const long part_shots = std::max(1L, 4 * shots / parts), n = parts * part_shots;
        for (int d : dists) {
            const auto& [D, Rd] = design(d);
            for (double scale : {1.0, 10.0}) {
                auto nm = noise_model(D, Rd);
                nm.only("leakage");
                for (auto& kv : nm.leak_cz) kv.second.second *= scale;
                auto M = prepare_memory(D, Rd, nm, R, 'Z'), Mp = prepare_memory(D, Rd, nm, R, 'Z');
                apply_leakage_prior(Mp);
                const auto LD = leakage_defects(M.frame, M.exp);
                const double edge = expected_defects(Mp.dem);
                double ev = 0, sum = 0, sum2 = 0, fd = 0, fm = 0;
                for (int k = 0; k < parts; ++k) {
                    const auto r = run_memory_frame(M, part_shots, 340 + std::uint64_t(d) + 1000 * std::uint64_t(k));
                    ev += r.leak_events_per_shot / parts; sum += r.mean_defects; sum2 += r.mean_defects * r.mean_defects;
                    fd += r.leak_frac_data / parts; fm += r.leak_frac_meas / parts;
                }
                const double mean = sum / parts, err = std::sqrt(std::max(0.0, sum2 / parts - mean * mean) / (parts - 1));
                say("   d=%d, CZ leakage x%-2.0f: %.4f excitations per shot (%.4f sampled, %ld shots); detection events per shot %.5f +/- %.5f sampled,\n"
                    "       %.5f excitation model (%+.2f%% +/- %.2f%%), %.5f edge model (%+.0f%%); %ld places where an excitation can start\n",
                    d, scale, LD.events, ev, n, mean, err, LD.defects, 100 * (LD.defects / mean - 1), 100 * err / mean * LD.defects / mean, edge, 100 * (edge / mean - 1),
                    LD.injections);
                Json o = Json::object();
                o.set("shots", double(n)); o.set("excitations_per_shot_model", LD.events); o.set("excitations_per_shot_sampled", ev);
                o.set("detection_events_sampled", mean); o.set("detection_events_sampled_error", err);
                o.set("detection_events_excitation_model", LD.defects); o.set("detection_events_edge_model", edge);
                o.set("injection_places", double(LD.injections)); o.set("leak_frac_data", fd); o.set("leak_frac_meas", fm);
                mj.set("d" + std::to_string(d) + "_x" + std::to_string(int(scale)), o);
            }
        }
        out.set("leakage_alone", mj);
    }

    // the chip and noise of a point: scheme -1 = Gamma-1 as designed; 0, 1, 2 = the data qubits leak, with the leakage removal of design()
    struct Chip { ChipDesign D; ChipReport R; NoiseModel nm; };
    auto chip = [&](int d, double scale, int scheme) {
        const Design& x = design(d, std::max(scheme, 0));
        Chip c{x.D, x.R, noise_model(x.D, x.R)};
        for (auto& kv : c.nm.leak_cz) {
            kv.second.second *= scale;
            if (scheme < 0) continue;
            const int a = kv.first.first, b = kv.first.second;
            kv.second.first = c.D.qubits[std::size_t(a)].role == "data" ? a : b;
        }
        return c;
    };
    std::map<std::string, Split> first_set;                        // exact matching at the x10 points of sections 2 and 3
    // ------------------------------------------------------------------ 2. Gamma-1 as designed
    say("\n2. Gamma-1 as designed (the measure qubit is the leaking partner of every CZ; leakage-removing reset; heralds: 3-state readout, fidelity\n"
        "   0.95, false-herald rate 1e-3). The five runs of a point decode the same syndromes:\n"
        "     none = no prior, heralds not used (decoder_study2 section 1);   prior = blind prior, heralds not used;\n"
        "     derived = derived herald weights (decoder_study2);   derived+aware = on the herald-aware prior;   derived+blind = on the blind prior\n");
    {
        Json gj = Json::object();
        for (int d : dists)
            for (double scale : {1.0, 10.0}) {
                if (d == 7 && scale == 1.0) {
                    say("     d=7, CZ leakage x1: not decoded here: with 72 failures of 200000 (decoder_study2) a change of a few per cent cannot be seen\n");
                    continue;
                }
                const Chip c = chip(d, scale, -1);
                char label[64]; std::snprintf(label, sizeof label, "d=%d, CZ leakage x%-2.0f", d, scale);
                Split pr;
                gj.set("d" + std::to_string(d) + "_x" + std::to_string(int(scale)),
                       decode_point(label, c.D, c.R, c.nm, R, d == 7 ? 2 * shots : shots, 300 + std::uint64_t(d), both, &pr));
                if (scale == 10.0) first_set["d" + std::to_string(d)] = pr;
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
                const Chip c = chip(d, scale, scheme);
                const char* sname = scheme == 0 ? "LRR" : scheme == 1 ? "+DQLR" : "+DQLR-herald";
                char label[64]; std::snprintf(label, sizeof label, "x%-2.0f %-12s", scale, sname);
                Split pr;
                sj.set(std::string(scheme == 0 ? "lrr" : scheme == 1 ? "lrr_dqlr" : "lrr_dqlr_herald") + "_x" + std::to_string(int(scale)),
                       decode_point(label, c.D, c.R, c.nm, R, shots, 320 + std::uint64_t(d), both, &pr));
                if (scheme == 0 && scale == 10.0) first_set["d5_data"] = pr;
            }
        out.set("data_qubit_leakage_d5", sj);
    }

    // ------------------------------------------------------------------ 4. an independent repeat
    say("\n4. Repeat of the x10 points with fresh seeds and more shots, exact matching: Gamma-1 as designed, and the data qubits leaking with the\n"
        "   reset alone at d = 5. No shot is shared with sections 2 and 3. \"Both sets\" adds the counts of the two. Each comparison is split into\n"
        "   the shots without a leakage excitation and those with one: what the prior gains in the first part is a gain on Pauli noise, not on\n"
        "   leakage\n");
    {
        Json rj = Json::object();
        struct Repeat { std::string key; int d; int scheme; std::uint64_t seed; long n; };
        std::vector<Repeat> reps;
        for (int d : dists) reps.push_back({"d" + std::to_string(d), d, -1, 1300 + std::uint64_t(d), (d == 3 ? 4 : 8) * shots});
        reps.push_back({"d5_data", 5, 0, 1325, 2 * shots});
        for (const auto& q : reps) {
            const Chip c = chip(q.d, 10.0, q.scheme);
            char label[80]; std::snprintf(label, sizeof label, "d=%d x10, %s", q.d, q.scheme < 0 ? "as designed" : "data qubits leak, reset alone");
            Split pr;
            Json o = decode_point(label, c.D, c.R, c.nm, R, q.n, q.seed, {DecodeMethod::Auto}, &pr);
            Json bj = Json::object();
            const Split& f = first_set[q.key];
            say("        both sets, %ld shots, of which %ld without an excitation:\n", q.n + f.all[0].n, pr.quiet[0].n + f.quiet[0].n);
            for (std::size_t k = 0; k < std::size_t(kPairs); ++k) {
                Pair sum = f.all[k], quiet = f.quiet[k]; sum += pr.all[k]; quiet += pr.quiet[k];
                say("           %-24s %-42s = %-17s   (first set %s, repeat %s)\n", kPairName[k], pair_text(sum).c_str(), percent_text(sum).c_str(),
                    percent_text(f.all[k]).c_str(), percent_text(pr.all[k]).c_str());
                say("           %-24s   without an excitation %s = %s; with one %s = %s\n", "", pair_text(quiet).c_str(), percent_text(quiet).c_str(),
                    pair_text(sum - quiet).c_str(), percent_text(sum - quiet).c_str());
                bj.set(kPairKey[k], split_json(sum, quiet));
            }
            o.set("both_sets", bj);
            rj.set(q.key, o);
        }
        out.set("repeat_x10", rj);
    }

    // ------------------------------------------------------------------ 5. the strength of the prior
    say("\n5. The strength of the prior: d = 5, CZ leakage x10, no heralds, exact matching; the same shots decoded with the blind prior of a chip that\n"
        "   leaks x3 to x300. The prior of x10 is the right one: it holds the probability of every single fault. But the faults of one excitation\n"
        "   come together, and to independent edges with the right probabilities a group of them looks too unlikely\n");
    {
        Json tj = Json::object();
        for (int scheme : {-1, 0}) {
            const Chip c = chip(5, 10.0, scheme);
            const auto M = prepare_memory(c.D, c.R, c.nm, R, 'Z');
            const long n = 2 * shots;
            const std::uint64_t seed = scheme < 0 ? 1405 : 1425;
            ShotRecord none; FrameRunOptions o0; o0.record = &none;
            const long f0 = run_memory_frame(M, n, seed, o0).logical_errors;
            say("     %s, %ld shots: no prior %ld failures\n", scheme < 0 ? "Gamma-1 as designed" : "data qubits leak, reset alone", n, f0);
            Json pj = Json::object();
            pj.set("shots", double(n)); pj.set("failures_without_prior", double(f0));
            for (double s : {3.0, 10.0, 30.0, 100.0, 300.0}) {
                const Chip other = chip(5, s, scheme);
                auto Ms = prepare_memory(other.D, other.R, other.nm, R, 'Z');
                apply_leakage_prior(Ms);
                ShotRecord x; FrameRunOptions o; o.record = &x; o.decoder = Ms.decoder.get();
                run_memory_frame(M, n, seed, o);
                const Pair p = pair_of(x, none), quiet = pair_of(x, none, true);
                say("        prior of x%-3.0f: %s = %s; in the %ld shots without an excitation %s\n", s, pair_text(p).c_str(), percent_text(p).c_str(), quiet.n,
                    pair_text(quiet).c_str());
                pj.set("prior_of_x" + std::to_string(int(s)), split_json(p, quiet));
            }
            tj.set(scheme < 0 ? "as_designed" : "data_qubits_leak", pj);
        }
        out.set("prior_strength_d5_x10", tj);
    }

    say("\nSections 2 to 4 print %ld comparisons over all shots of one set, %ld of them with |z| > 2; if no run were better than another, about %.0f would\n"
        "be (binomial, given the shots on which two runs differ). The sums over both sets are not counted. The comparisons are not independent: exact\n"
        "matching and union-find decode the same shots, the comparisons of a point share their runs, and points with the same seed share many shots\n"
        "(not the reset alone with the DQLR schemes: their circuits differ).\n",
        g_compared, g_beyond_2, g_beyond_2_by_chance);
    out.set("comparisons", double(g_compared)); out.set("comparisons_beyond_2_sigma", double(g_beyond_2));
    out.set("comparisons_beyond_2_sigma_by_chance", std::round(1000 * g_beyond_2_by_chance) / 1000);

    const double secs = since(t_all);
    say("\nstudy complete in %.0f s\n", secs);
    out.set("shots", double(shots)); out.set("rounds", R); out.set("runtime_s", secs);
    out.set("provenance", provenance(g_opt, "leakage alone: 340 + d + 1000 k, k = 0..15; Gamma-1 as designed: 300 + d (the seeds of decoder_study2 section 1); data-qubit "
                                            "leakage: 320 + d (decoder_study2 section 2); repeat: 1300 + d, 1325 (data-qubit leakage); strength of the prior: 1405, 1425"));
    {
        std::ofstream f(g_opt.path("results/leak_prior_study.json")); out.dump(f); f << "\n";
        std::ofstream t(g_opt.path("results/leak_prior_study.txt")); t << g_txt;
    }
    return 0;
}
