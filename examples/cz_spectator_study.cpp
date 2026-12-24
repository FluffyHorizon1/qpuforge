// CZ spectator study (issue #36, docs/design/cz-spectators.md): the calibrated pair CZ of Alpha-1 v1.1 and Beta-1 run
// with its nearest spectator qubits (spectator.hpp), against the pair-only model (simulate_cz) and the analytic
// Landau-Zener spectator term of calibrate_chip_cz.
//
//   cz_spectator_study [--out DIR] [--cache FILE] [--smoke] [--level-convergence | --simultaneous]     (review_io.hpp)
//
// Writes results/cz_spectator_study.txt and results/cz_spectator_study.json (or into DIR). No Monte Carlo and no
// calibration: every number is a deterministic simulation of a pulse from the CZ cache.
// --level-convergence writes results/cz_spectator_level_convergence.{txt,json} instead, and only the reference-class
// truncation ladder (spectator levels 3, 4 and 5). It is not part of the default study or of CI.
// --simultaneous writes results/cz_simultaneous.{txt,json} instead: both gates of two neighbouring Alpha-1 v1.1 pairs in one
// register (issue #36 item 5), its truncation, and a flux-line tail followed in time. Not part of the default study or of CI.
//   0. model size and cost        1. truncation and time step     2. validation (decoupled limit, Landau-Zener)
//   3. Alpha-1 v1.1: every pair class with each of its spectators (k = 1) and its two worst together (k = 2)
//   4. Beta-1: the pairs with the largest spectator terms        5. the opt-in budget term on both chips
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
    if (g_txt) std::fputs(buf, g_txt);
}
static double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// make_spectator needs the coupler design: the one both chips share (checked in main)
static CouplerElement g_coupler;

namespace {

constexpr int kLs = 3, kLsc = 4;                     // spectator / spectator-coupler levels (section 1)
int nmax(int k) { return 6 + k; }                    // levels summed over all elements, at most (section 1)

// One calibrated pair class (mover / target frequencies) and its pulse.
struct Cls {
    double fm{0}, am{0}, ft{0}, at{0}, g12{0};
    CZPulse P;
    CZSystem S;
    CZResult r0;
    double e2_pair{0};
};
// One spectator of a class: side, frequency, anharmonicity, the direct coupling of its own pair (from the cache).
struct Spec {
    int cls{0}, anchor{0};
    double fs{0}, as{0}, g12{0};
    bool operator<(const Spec& o) const { return std::tie(cls, anchor, fs, as, g12) < std::tie(o.cls, o.anchor, o.fs, o.as, o.g12); }
};
struct Row {   // a simulation of a class with k spectators
    int cls{0}, k{0};
    std::vector<Spec> sp;
    double p_lz_chip{0};                 // calibrate_chip_cz's analytic transfer per CZ (mover side, crossed spectators)
    double shift_flux{0}, shift_MHz{0};  // carried-over interaction flux, as a mover frequency shift at the interaction point
    double err_sig0{0}, err_worst{0}, err_traced{0};   // pair block 1 - F: spectators in 0, worst spectator state, traced (common Z)
    double dcph{0};                      // largest |conditional-phase change| over the spectator states (rad)
    std::vector<double> zz_exc, zeta;    // per spectator: excess mover-spectator conditional phase (rad), idle ZZ (GHz)
    double leak_sig0{0}, leak_worst{0};  // pair-block leakage, spectators in 0 / worst state
    double dleak{0}, derr2q{0}, derr_ctrl{0};   // the budget term: register - (spectators in 0)
    double seconds{0};
    int dim{0};
};

Row simulate_row(const std::vector<Cls>& C, const std::vector<Spec>& sp, double dt = CZModel::dt_ns, int ls = kLs, int lsc = kLsc, int nm = -1) {
    const Cls& c = C[std::size_t(sp.front().cls)];
    const double t0 = now_s();
    SpectatorCZSystem S;
    S.pair = c.S; S.Ls = ls; S.Lsc = lsc; S.max_excitations = nm < 0 ? nmax(int(sp.size())) : nm;
    for (const auto& s : sp)
        S.spec.push_back(make_spectator(-1, s.anchor, s.anchor == 0 ? c.fm : c.ft, s.anchor == 0 ? c.am : c.at, s.fs, s.as, g_coupler, s.g12));
    Row r;
    r.cls = sp.front().cls; r.k = int(sp.size()); r.sp = sp; r.dim = S.dim();
    const CZPulse Pc = carry_pulse(S, c.P, &r.shift_flux, sp.size() > 1);
    const double h = 1e-5;
    r.shift_MHz = 1e3 * r.shift_flux * (c.S.q1.f01(c.P.flux1_int + h) - c.S.q1.f01(c.P.flux1_int - h)) / (2 * h);
    const auto x = simulate_cz_spectators(S, Pc, dt);
    r.err_sig0 = 1 - x.fid_sigma[0]; r.leak_sig0 = x.leak_sigma[0];
    for (std::size_t s = 0; s < x.fid_sigma.size(); ++s) {
        r.err_worst = std::max(r.err_worst, 1 - x.fid_sigma[s]);
        r.leak_worst = std::max(r.leak_worst, x.leak_sigma[s]);
        r.dcph = std::max(r.dcph, std::abs(x.cphase_sigma[s] - x.cphase_sigma[0]));
    }
    r.err_traced = 1 - x.fid_pair;
    r.zz_exc = x.zz_phase_excess; r.zeta = x.zz_idle_GHz;
    r.dleak = std::max(0.0, x.leak_full - x.leak_sigma[0]);
    r.derr2q = std::max(0.0, x.err_2q_equiv - x.err_2q_sigma[0]);
    r.derr_ctrl = std::max(0.0, r.derr2q - r.dleak);
    r.seconds = now_s() - t0;
    return r;
}

}   // namespace

// Reference-class truncation only: spectator levels 3, 4 and 5 on the mover-side 5.29 GHz neighbour of the
// 5.99/5.11 GHz class (the row in section 1 of the full study). Not called unless --level-convergence is set.
static int run_level_convergence(const review::Options& opt) {
    const double t_start = now_s();
    const std::string txt_path = opt.path("results/cz_spectator_level_convergence.txt");
    const std::string json_path = opt.path("results/cz_spectator_level_convergence.json");
    g_txt = std::fopen(txt_path.c_str(), "w");
    if (!g_txt) { std::fprintf(stderr, "cannot write %s\n", txt_path.c_str()); return 1; }
    Json J = Json::object();
    Json prov = review::provenance(opt, "none (deterministic)");
    const std::string recorded = prov.get("arguments", "");
    prov.set("arguments", recorded.empty() ? "--level-convergence" : "--level-convergence " + recorded);
    J.set("provenance", prov);

    struct Chip { std::string name; ChipDesign D; ChipReport R; std::vector<CZCalibration> cal; };
    std::vector<Chip> chips;
    for (const char* f : {"designs/alpha1-v11/alpha1_v11.json", "designs/beta1/beta1.json"}) {
        Chip ch; ch.D = load_design(f); ch.R = analyze(ch.D); ch.cal = calibrate_chip_cz(ch.D, ch.R, false, opt.cache); ch.name = ch.D.name;
        chips.push_back(std::move(ch));
    }
    g_coupler = chips[0].D.coupler;
    for (const auto& ch : chips)
        if (ch.D.coupler.f_max_GHz != g_coupler.f_max_GHz || ch.D.coupler.g_qc_MHz != g_coupler.g_qc_MHz || ch.D.coupler.alpha_GHz != g_coupler.alpha_GHz)
            throw std::runtime_error("cz_spectator_study: the chips must share one coupler design");
    auto r5 = [](double x) { return std::lround(x * 1e5) * 1e-5; };
    std::vector<Cls> C;
    std::map<std::pair<long, long>, int> cls_of;
    struct Inst { int chip{0}, cls{0}; std::vector<Spec> mover; };
    std::vector<Inst> inst;
    for (int ci = 0; ci < int(chips.size()); ++ci) {
        auto& ch = chips[std::size_t(ci)];
        auto q = [&](int id) -> const QubitReport& { return ch.R.q[std::size_t(ch.D.index_of(id))]; };
        auto g12_of = [&](int a, int b) { for (const auto& c : ch.cal) if ((c.a == a && c.b == b) || (c.a == b && c.b == a)) return c.g12_MHz * 1e-3; return -1.0; };
        for (int k = 0; k < int(ch.cal.size()); ++k) {
            const auto& c = ch.cal[std::size_t(k)];
            const std::pair<long, long> key = {std::lround(c.f_mover * 1e5), std::lround(c.f_target * 1e5)};
            if (!cls_of.count(key)) {
                Cls x; x.fm = c.f_mover; x.ft = c.f_target; x.am = r5(q(c.mover).alpha); x.at = r5(q(c.target).alpha); x.g12 = c.g12_MHz * 1e-3; x.P = c.pulse;
                x.S = pair_system(x.fm, x.am, x.ft, x.at, ch.D.coupler, x.g12);
                cls_of[key] = int(C.size()); C.push_back(x);
            }
            Inst in; in.chip = ci; in.cls = cls_of[key];
            const int a = c.mover, other = c.target;
            for (const auto& p : ch.R.pairs) {
                if (!p.designed) continue;
                const int s = p.a == a && p.b != other ? p.b : (p.b == a && p.a != other ? p.a : -1);
                if (s < 0 || g12_of(a, s) < 0) continue;
                Spec sp; sp.cls = in.cls; sp.anchor = 0; sp.fs = r5(q(s).f01); sp.as = r5(q(s).alpha); sp.g12 = g12_of(a, s);
                in.mover.push_back(sp);
            }
            inst.push_back(in);
        }
    }
    int ref = 0;
    for (int i = 0; i < int(C.size()); ++i) if (std::abs(C[std::size_t(i)].fm - 5.99) < 1e-6 && std::abs(C[std::size_t(i)].ft - 5.11) < 1e-6) ref = i;
    Spec spec;
    bool have = false;
    for (const auto& in : inst) if (in.cls == ref && in.chip == 0 && !have)
        for (const auto& s : in.mover) if (std::abs(s.fs - 5.29) < 1e-6) { spec = s; have = true; break; }
    if (!have) throw std::runtime_error("cz_spectator_study: reference spectator 5.29 GHz not found");

    // Same cap rule as section 1: Ls = 3 uses levels <= 7, and each added spectator level raises the cap by one.
    // nm = 0 is no cap (Basis treats nmax <= 0 as the full product).
    struct T { int ls, lsc, nm; double dt; const char* tag; };
    const std::vector<T> ts = {{3, 4, 7, 0.1, "ls3"}, {4, 4, 8, 0.1, "ls4"}, {5, 4, 9, 0.1, "ls5"}, {5, 4, 0, 0.1, "ls5-all"}};
    std::vector<Row> rs(ts.size());
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < int(ts.size()); ++i) rs[std::size_t(i)] = simulate_row(C, {spec}, ts[std::size_t(i)].dt, ts[std::size_t(i)].ls, ts[std::size_t(i)].lsc, ts[std::size_t(i)].nm);

    out("Spectator level convergence, reference class %.2f/%.2f GHz, mover-side spectator %.2f GHz, k = 1, Lsc = 4, dt = 0.1 ns\n",
        C[std::size_t(ref)].fm, C[std::size_t(ref)].ft, spec.fs);
    out("Cap for Ls = 3, 4, 5 is 7, 8, 9 (the section-1 step). The last row is Ls = 5 with no level cap.\n");
    out("Ls  Lsc  levels<=  states   leak (s=1)   term leak    term err    seconds\n");
    Json rows = Json::array();
    for (std::size_t i = 0; i < ts.size(); ++i) {
        const auto& r = rs[i]; const auto& t = ts[i];
        char lv[16]; if (t.nm) std::snprintf(lv, sizeof lv, "%d", t.nm); else std::snprintf(lv, sizeof lv, "all");
        out(" %d   %d    %-5s     %5d    %.6e   %.6e   %.3e   %7.2f\n", t.ls, t.lsc, lv, r.dim, r.leak_worst, r.dleak, r.derr_ctrl, r.seconds);
        Json o = Json::object();
        o.set("tag", t.tag); o.set("Ls", t.ls); o.set("Lsc", t.lsc); o.set("max_levels", t.nm); o.set("dt_ns", t.dt); o.set("states", r.dim);
        o.set("leak_s1", r.leak_worst); o.set("term_leak", r.dleak); o.set("term_err_ctrl", r.derr_ctrl); o.set("seconds", r.seconds);
        rows.push(o);
    }
    const double l3 = rs[0].dleak, l4 = rs[1].dleak, l5 = rs[2].dleak, l5all = rs[3].dleak;
    const double rel = std::abs(l5 - l4) / std::max(l4, 1e-30);
    // The coupler ladder is treated as converged when the next level moves term leak by well under 10%
    // (Lsc 4 -> 5 is ~0.6%). A factor-of-two step, as Ls 3 -> 4, has not converged.
    const bool converged = rel < 0.10;
    out("\nterm leak   Ls=3 %.6e   Ls=4 %.6e   Ls=5 %.6e   Ls=5 uncapped %.6e\n", l3, l4, l5, l5all);
    out("leak (s=1)  Ls=3 %.6e   Ls=4 %.6e   Ls=5 %.6e   Ls=5 uncapped %.6e\n", rs[0].leak_worst, rs[1].leak_worst, rs[2].leak_worst, rs[3].leak_worst);
    out("4 to 5 relative change in term leak |L5-L4|/L4 = %.4f; criterion < 0.10: %s\n", rel, converged ? "converged" : "not converged");
    out("Ls=5 cap 9 against no cap, relative |Lall-L5|/L5 = %.4f\n", std::abs(l5all - l5) / std::max(l5, 1e-30));
    J.set("rows", rows);
    J.set("term_leak_ls3", l3); J.set("term_leak_ls4", l4); J.set("term_leak_ls5", l5); J.set("term_leak_ls5_uncapped", l5all);
    J.set("leak_s1_ls3", rs[0].leak_worst); J.set("leak_s1_ls4", rs[1].leak_worst); J.set("leak_s1_ls5", rs[2].leak_worst);
    J.set("relative_change_4_to_5", rel);
    J.set("converged_4_to_5", converged);
    J.set("criterion", "|term_leak(Ls=5, levels<=9) - term_leak(Ls=4, levels<=8)| / term_leak(Ls=4) < 0.10");
    const double runtime = now_s() - t_start;
    out("\nruntime %.0f s\n", runtime);
    std::fclose(g_txt); g_txt = nullptr;
    J.set("runtime_s", runtime);
    std::ofstream f(json_path);
    J.dump(f); f << "\n";
    std::printf("wrote %s and %s\n", txt_path.c_str(), json_path.c_str());
    return 0;
}

// Issue #36 item 5 on Alpha-1 v1.1: the two CZs of neighbouring pairs simulated together (simulate_simultaneous_cz, 4 levels
// per qubit and coupler), for every two pairs linked by one coupler whose gates overlap somewhere in the compiled syndrome
// cycles; the largest one against its frequencies and its truncation; and a flux-line tail followed in time next to a
// spectator. Not called unless --simultaneous is set.
static int run_simultaneous(const review::Options& opt) {
    const double t_start = now_s();
    const std::string txt_path = opt.path("results/cz_simultaneous.txt"), json_path = opt.path("results/cz_simultaneous.json");
    g_txt = std::fopen(txt_path.c_str(), "w");
    if (!g_txt) { std::fprintf(stderr, "cannot write %s\n", txt_path.c_str()); return 1; }
    Json J = Json::object();
    Json prov = review::provenance(opt, "none (deterministic)");
    const std::string recorded = prov.get("arguments", "");
    prov.set("arguments", recorded.empty() ? "--simultaneous" : "--simultaneous " + recorded);
    J.set("provenance", prov);

    const ChipDesign D = load_design("designs/alpha1-v11/alpha1_v11.json");
    ChipReport R = analyze(D);
    const auto cal = calibrate_chip_cz(D, R, false, opt.cache);
    auto alpha = [&](int id) { return R.q[std::size_t(D.index_of(id))].alpha; };
    auto pair_of = [&](int a, int b) -> const CZCalibration* { for (const auto& c : cal) if ((c.a == a && c.b == b) || (c.a == b && c.b == a)) return &c; return nullptr; };

    // every CZ of the compiled memory experiment, with its step in the surface code. The compiler starts each gate as early as it
    // can, so the steps drift apart and other pairs meet in later rounds; from 20 rounds on no new pairs appear.
    const int rounds = 20;
    const auto code = rotated_surface_code(D.surface_d);
    CompileOptions co; co.layout = "trivial";
    const auto prog = compile(memory_experiment(code, rounds, 'Z').circuit, chip_graph(D, R), co);
    std::map<const CZCalibration*, int> step_of;
    for (int step = 0; step < 4; ++step)
        for (const auto& st : code.stabs) if (st.order[std::size_t(step)] >= 0)
            if (const auto* c = pair_of(D.qubits[std::size_t(st.qubit)].id, D.qubits[std::size_t(code.data[std::size_t(st.order[std::size_t(step)])].qubit)].id)) step_of[c] = step + 1;
    struct Gate { const CZCalibration* c{nullptr}; double t0{0}, t1{0}; };
    std::vector<Gate> gates;
    for (const auto& s : cz_starts(prog)) {
        const auto* c = pair_of(D.qubits[std::size_t(s.a)].id, D.qubits[std::size_t(s.b)].id);
        if (!c || !step_of.count(c)) throw std::runtime_error("cz_spectator_study: a compiled CZ without a calibration or a step");
        gates.push_back({c, s.t_ns, s.t_ns + c->pulse.duration()});
    }
    // X's target is the link's qubit of X (every link of this chip joins a mover and a target). In order of the first overlap.
    struct Case { const CZCalibration *X{nullptr}, *Y{nullptr}, *link{nullptr}; double overlap{0}, gap_MHz{0}; SimultaneousCZResult r; double move_err{0}, move_leak{0}, seconds{0}; };
    std::vector<Case> cases;
    std::set<std::pair<const CZCalibration*, const CZCalibration*>> ring;
    for (std::size_t i = 0; i < gates.size(); ++i) for (std::size_t j = i + 1; j < gates.size(); ++j) {
        const auto *g = gates[i].c, *h = gates[j].c;
        const double overlap = std::min(gates[i].t1, gates[j].t1) - std::max(gates[i].t0, gates[j].t0);
        if (overlap <= 1e-6 || g->mover == h->mover || g->target == h->target) continue;
        const auto *gh = pair_of(g->target, h->mover), *hg = pair_of(h->target, g->mover);
        if (pair_of(g->mover, h->mover) || pair_of(g->target, h->target)) throw std::runtime_error("cz_spectator_study: a link that does not join a mover and a target");
        if (gh && hg) { ring.insert(std::minmax(g, h)); continue; }
        if (!gh && !hg) continue;
        const auto *x = gh ? g : h, *y = gh ? h : g;
        const auto at = std::find_if(cases.begin(), cases.end(), [&](const Case& c) { return c.X == x && c.Y == y; });
        if (at != cases.end()) { at->overlap = std::max(at->overlap, overlap); continue; }
        Case c; c.X = x; c.Y = y; c.link = gh ? gh : hg; c.overlap = overlap;
        cases.push_back(c);
    }
    const int rings = int(ring.size());
    const std::size_t n_cases = cases.size();
    if (n_cases == 0) throw std::runtime_error("cz_spectator_study: no linked pairs in the schedule");
    // (levels of Y's qubits, level cap, ramp step) of section 1; sections 2 and 3 use the coarser scan setting
    struct T { int ls, nm; double dt; };
    const T full = opt.smoke ? T{3, 7, 0.4} : T{4, 9, CZModel::dt_ns}, scan = opt.smoke ? T{3, 6, 0.4} : T{4, 8, 0.2};
    // both gates; df (GHz) moves X's target and recalibrates X for it. The pulses are calibrated with 4 levels per qubit: with
    // another count on Y's qubits, Y's pulse follows the |11>-|20> crossing of its own pair.
    auto run = [&](const Case& c, const T& x, double df = 0) {
        const auto& cy = *c.Y;
        const CZCalibration cx = df == 0 ? *c.X : calibrate_cz_pair(c.X->f_mover, alpha(c.X->mover), c.X->f_target + df, alpha(c.X->target), D.coupler);
        NeighbourPair N;
        N.x_anchor = 1; N.f_link = cy.f_mover; N.a_link = alpha(cy.mover); N.f_other = cy.f_target; N.a_other = alpha(cy.target);
        N.g12_link = c.link->g12_MHz * 1e-3; N.g12_y = cy.g12_MHz * 1e-3; N.Py = cy.pulse;
        auto Sy = cz_system_of(cy, alpha(cy.mover), alpha(cy.target), D.coupler);
        if (x.ls != Sy.L1) {
            const double at = cz_avoided_crossing(Sy, cy.pulse.fluxc_on).first;
            Sy.L1 = Sy.L2 = x.ls;
            N.Py.flux1_int += cz_avoided_crossing(Sy, cy.pulse.fluxc_on).first - at;
        }
        return simulate_simultaneous_cz(cz_system_of(cx, alpha(c.X->mover), alpha(c.X->target), D.coupler), cx.pulse, cx.f_target, alpha(c.X->target), N, D.coupler, x.ls, 4, x.nm, x.dt);
    };
    if (opt.smoke) cases.resize(1);
    out("Simultaneous CZs on neighbouring pairs, %s, CZ model v%d (issue #36 item 5)%s\n", D.name.c_str(), CZModel::kVersion, opt.smoke ? ", SMOKE RUN: first case only, truncation too small for use" : "");
    out("Both calibrated pulses in one register X_mover - c - X_target - link coupler - Y_mover - c - Y_target, started together. X's qubits and every coupler have 4 levels,\n");
    out("Y's qubits %d, levels summed to at most %d, dt = %.1f ns. Errors are (4 (1 - F_pro) + leakage) / 5 of the four-qubit register with free Z;\n", full.ls, full.nm, full.dt);
    out("crosstalk = both - X alone - Y alone + idle. The other neighbours of the four qubits are not in the register.\n\n");
    out("1. Every two pairs joined by one coupler whose gates overlap in the compiled memory experiment of %d rounds (%zu; %d more are joined by two couplers, a ring this\n", rounds, n_cases, rings);
    out("   model does not cover). overlap: the longest time both run (the simulation starts both together). gap: Y's mover on its flat top minus X's target,\n");
    out("   from their own frequencies, without the ~10 MHz pulls of the parked couplers. moved spectator: the simpler model of cz_spectator_followups, Y's mover alone moved\n");
    out("   on X's ramps (4 levels), moved minus parked.\n");
    out("   X      Y      steps  overlap ns  gap MHz   err both    err X       err Y       crosstalk   of it leakage  phase rad   moved spectator err / leakage   s\n");
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < int(cases.size()); ++i) {
        auto& c = cases[std::size_t(i)];
        const auto &cx = *c.X, &cy = *c.Y;
        const double t0 = now_s();
        c.r = run(c, full);
        c.gap_MHz = 1e3 * (cz_system_of(cy, alpha(cy.mover), alpha(cy.target), D.coupler).q1.f01(cy.pulse.flux1_int + c.r.shift_y) - cx.f_target);
        SpectatorCZSystem S; S.pair = cz_system_of(cx, alpha(cx.mover), alpha(cx.target), D.coupler); S.Ls = full.ls; S.Lsc = 4; S.max_excitations = full.nm - 1;
        S.spec = {make_spectator(cy.mover, 1, cx.f_target, alpha(cx.target), cy.f_mover, alpha(cy.mover), D.coupler, c.link->g12_MHz * 1e-3)};
        const CZPulse Pc = carry_pulse(S, cx.pulse);
        const auto parked = simulate_cz_spectators(S, Pc, full.dt);
        S.spec[0].flux_q_move = cy.pulse.flux1_int + c.r.shift_y;
        const auto moved = simulate_cz_spectators(S, Pc, full.dt);
        c.move_err = moved.err_2q_equiv - parked.err_2q_equiv; c.move_leak = moved.leak_full - parked.leak_full;
        c.seconds = now_s() - t0;
    }
    auto name = [](const CZCalibration& c) { return std::to_string(c.mover) + "-" + std::to_string(c.target); };
    Json rows = Json::array();
    for (const auto& c : cases) {
        const auto& r = c.r;
        const std::string nx = name(*c.X), ny = name(*c.Y);
        out("   %-5s  %-5s  %d, %d   %6.1f      %+7.1f   %.3e   %.3e   %.3e   %+.3e  %+.3e     %+.2e   %+.2e / %+.2e          %5.0f\n",
            nx.c_str(), ny.c_str(), step_of.at(c.X), step_of.at(c.Y), c.overlap, c.gap_MHz, r.err_both, r.err_x, r.err_y, r.d_err, r.d_leak, r.cphase_xy, c.move_err, c.move_leak, c.seconds);
        Json o = Json::object();
        o.set("x", nx); o.set("y", ny); o.set("step_x", step_of.at(c.X)); o.set("step_y", step_of.at(c.Y)); o.set("overlap_ns", c.overlap); o.set("gap_MHz", c.gap_MHz);
        o.set("Ls", full.ls); o.set("max_levels", full.nm); o.set("dt_ns", full.dt); o.set("states", r.dim);
        o.set("err_both", r.err_both); o.set("err_x", r.err_x); o.set("err_y", r.err_y); o.set("err_idle", r.err_idle);
        o.set("leak_both", r.leak_both); o.set("leak_x", r.leak_x); o.set("leak_y", r.leak_y);
        o.set("crosstalk_err", r.d_err); o.set("crosstalk_leak", r.d_leak); o.set("crosstalk_ctrl", r.d_ctrl); o.set("phase_rad", r.cphase_xy);
        o.set("shift_x_phi0", r.shift_x); o.set("shift_y_phi0", r.shift_y); o.set("min_weight", r.both.min_weight);
        o.set("moved_spectator_err", c.move_err); o.set("moved_spectator_leak", c.move_leak); o.set("seconds", c.seconds);
        rows.push(o);
    }
    J.set("rounds", rounds); J.set("pairs", rows); J.set("rings_not_covered", rings);
    const auto worst = *std::max_element(cases.begin(), cases.end(), [](const Case& a, const Case& b) { return std::abs(a.r.d_err) < std::abs(b.r.d_err); });
    const std::string wx = name(*worst.X), wy = name(*worst.Y);
    std::vector<double> sizes;
    for (const auto& c : cases) sizes.push_back(std::abs(c.r.d_err));
    std::sort(sizes.begin(), sizes.end());
    out("   largest |crosstalk| %.3e (%s with %s), median %.3e\n\n", sizes.back(), wx.c_str(), wy.c_str(), sizes[sizes.size() / 2]);
    J.set("largest_crosstalk", sizes.back()); J.set("median_crosstalk", sizes[sizes.size() / 2]);

    // sections 2 and 3: the largest case against its frequencies, its truncation and its time step
    struct Row2 { T x; double df{0}; SimultaneousCZResult r; double seconds{0}; };
    std::vector<Row2> rs;
    const std::vector<double> dfs = opt.smoke ? std::vector<double>{0.005} : std::vector<double>{-0.020, -0.015, -0.010, -0.005, 0.0, 0.005, 0.010, 0.015, 0.020};
    const std::vector<T> ts = opt.smoke ? std::vector<T>{{3, 6, 0.4}} : std::vector<T>{{3, 8, 0.1}, {4, 8, 0.2}, {4, 8, 0.1}, {4, 9, 0.1}, {4, 10, 0.1}, {5, 10, 0.1}, {4, 9, 0.05}};
    for (const auto& x : ts) { Row2 q; q.x = x; rs.push_back(q); }         // the slowest first
    for (double df : dfs) { Row2 q; q.x = scan; q.df = df; rs.push_back(q); }
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < int(rs.size()); ++i) {
        auto& q = rs[std::size_t(i)];
        const double t0 = now_s();
        q.r = run(worst, q.x, q.df);
        q.seconds = now_s() - t0;
    }
    auto json_row = [](const Row2& q) {
        Json o = Json::object();
        o.set("Ls", q.x.ls); o.set("max_levels", q.x.nm); o.set("dt_ns", q.x.dt); o.set("target_offset_MHz", 1e3 * q.df); o.set("states", q.r.dim);
        o.set("err_both", q.r.err_both); o.set("err_x", q.r.err_x); o.set("err_y", q.r.err_y); o.set("leak_x", q.r.leak_x); o.set("leak_y", q.r.leak_y);
        o.set("crosstalk_err", q.r.d_err); o.set("crosstalk_leak", q.r.d_leak); o.set("phase_rad", q.r.cphase_xy); o.set("seconds", q.seconds);
        return o;
    };
    out("2. %s with %s with X's target moved and X recalibrated (levels <= %d, dt %.1f ns): each parked coupler this register leaves out pulls a qubit by ~10 MHz\n", wx.c_str(), wy.c_str(), scan.nm, scan.dt);
    out("   offset MHz   err both    err X       err Y       crosstalk    of it leakage   phase rad\n");
    Json js = Json::array(), jt = Json::array();
    double lo = 1, hi = -1;                                          // the scan always has a point within +-10 MHz
    for (std::size_t i = ts.size(); i < rs.size(); ++i) {
        const auto& q = rs[i];
        out("     %+6.1f     %.3e   %.3e   %.3e   %+.3e   %+.3e      %+.2e\n", 1e3 * q.df, q.r.err_both, q.r.err_x, q.r.err_y, q.r.d_err, q.r.d_leak, q.r.cphase_xy);
        if (std::abs(q.df) < 0.0101) { lo = std::min(lo, q.r.d_err); hi = std::max(hi, q.r.d_err); }
        js.push(json_row(q));
    }
    out("   within +-10 MHz the crosstalk is between %+.2e and %+.2e\n\n", lo, hi);
    J.set("frequency_scan", js); J.set("scan_10MHz_lowest", lo); J.set("scan_10MHz_highest", hi);
    out("3. Truncation and time step, %s with %s (Ls: levels of Y's qubits, its pulse following their crossing; X's qubits and the couplers keep 4)\n", wx.c_str(), wy.c_str());
    out("   Ls  levels<=  dt ns   states   err both     err X        err Y        crosstalk    of it leakage  phase rad     s\n");
    for (std::size_t i = 0; i < ts.size(); ++i) {
        const auto& q = rs[i];
        out("   %d   %-7d   %.2f    %5d    %.4e   %.4e   %.4e   %+.4e  %+.4e    %+.3e   %5.0f\n", q.x.ls, q.x.nm, q.x.dt, q.r.dim, q.r.err_both, q.r.err_x, q.r.err_y, q.r.d_err, q.r.d_leak, q.r.cphase_xy, q.seconds);
        jt.push(json_row(q));
    }
    J.set("truncation", jt);

    // 4. pair 5-1 with spectator 8 on the mover: the leakage channel of cz-spectators.md finding 2
    const auto *c51 = pair_of(5, 1), *c58 = pair_of(5, 8);
    if (!c51 || !c58) throw std::runtime_error("cz_spectator_study: pairs 5-1 and 5-8 not found");
    SpectatorCZSystem S; S.pair = cz_system_of(*c51, alpha(5), alpha(1), D.coupler); S.Ls = opt.smoke ? 3 : 4; S.Lsc = 4; S.max_excitations = S.Ls + 4;
    S.spec = {make_spectator(8, 0, c51->f_mover, alpha(5), c58->f_target, alpha(8), D.coupler, c58->g12_MHz * 1e-3)};
    const CZPulse P = carry_pulse(S, c51->pulse);
    FluxLineSpec tail; tail.enabled = true; tail.tails.push_back({1e-3, 200.0});
    const double eps = flux_line_eps_eff(tail, P.t_flat), pad = 20;
    CZPulse Ps = P; Ps.flux1_int *= 1 + eps; Ps.fluxc_on *= 1 + eps;
    out("\n4. A flux-line tail of 1e-3 and 200 ns on pair 5-1, spectator 8 on the mover (%d levels): followed in time against a fixed step error of %.3e\n", S.Ls, eps);
    out("   share: register minus the pair block with the spectator in 0. The last row adds %.0f ns after the pulse, with the rest of the tail on the line.\n", pad);
    out("   drive                     err 2q      leakage     err share   leakage share   ZZ excess rad\n");
    Json tl = Json::array();
    struct Dr { const char* tag; SpectatorDrive W; };
    const std::vector<Dr> ds = {{"no tail", spectator_pulse_drive(S, {{0, 1, P}})}, {"fixed step error", spectator_pulse_drive(S, {{0, 1, Ps}})},
                                {"tail in time", spectator_flux_line_drive(S, P, tail)}, {"tail in time, 20 ns more", spectator_flux_line_drive(S, P, tail, CZModel::dt_ns, 0.5, pad)}};
    for (const auto& d : ds) {
        const auto r = simulate_cz_spectators_drive(S, d.W);
        const auto s = spectator_term_of(r);
        out("   %-24s  %.3e   %.3e   %.3e   %.3e       %+.3e\n", d.tag, r.err_2q_equiv, r.leak_full, s.err_2q, s.leak, r.zz_phase_excess[0]);
        Json o = Json::object();
        o.set("drive", d.tag); o.set("err_2q", r.err_2q_equiv); o.set("leak", r.leak_full); o.set("err_share", s.err_2q); o.set("leak_share", s.leak); o.set("zz_excess_rad", r.zz_phase_excess[0]);
        tl.push(o);
    }
    J.set("tail_eps_eff", eps); J.set("tail", tl);
    const double runtime = now_s() - t_start;
    out("\nruntime %.0f s\n", runtime);
    std::fclose(g_txt); g_txt = nullptr;
    J.set("runtime_s", runtime);
    std::ofstream f(json_path);
    J.dump(f); f << "\n";
    std::printf("wrote %s and %s\n", txt_path.c_str(), json_path.c_str());
    return 0;
}

int main(int argc, char** argv) {
    bool level_convergence = false, simultaneous = false;
    std::vector<char*> args;
    args.push_back(argv[0]);
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--level-convergence") level_convergence = true;
        else if (std::string(argv[i]) == "--simultaneous") simultaneous = true;
        else args.push_back(argv[i]);
    }
    const auto opt = review::parse(static_cast<int>(args.size()), args.data(), 0);
    if (level_convergence) return run_level_convergence(opt);
    if (simultaneous) return run_simultaneous(opt);
    const double t_start = now_s();
    const std::string txt_path = opt.path("results/cz_spectator_study.txt"), json_path = opt.path("results/cz_spectator_study.json");
    g_txt = std::fopen(txt_path.c_str(), "w");
    if (!g_txt) { std::fprintf(stderr, "cannot write %s\n", txt_path.c_str()); return 1; }
    Json J = Json::object();
    J.set("provenance", review::provenance(opt, "none (deterministic)"));

    // ------------------------------------------------------------ chips, classes, spectators
    struct Chip { std::string name; ChipDesign D; ChipReport R; std::vector<CZCalibration> cal; };
    std::vector<Chip> chips;
    for (const char* f : {"designs/alpha1-v11/alpha1_v11.json", "designs/beta1/beta1.json"}) {
        Chip ch; ch.D = load_design(f); ch.R = analyze(ch.D); ch.cal = calibrate_chip_cz(ch.D, ch.R, true, opt.cache); ch.name = ch.D.name;
        chips.push_back(std::move(ch));
    }
    g_coupler = chips[0].D.coupler;
    for (const auto& ch : chips)
        if (ch.D.coupler.f_max_GHz != g_coupler.f_max_GHz || ch.D.coupler.g_qc_MHz != g_coupler.g_qc_MHz || ch.D.coupler.alpha_GHz != g_coupler.alpha_GHz)
            throw std::runtime_error("cz_spectator_study: the chips must share one coupler design");
    auto r5 = [](double x) { return std::lround(x * 1e5) * 1e-5; };
    std::vector<Cls> C;
    std::map<std::pair<long, long>, int> cls_of;
    struct Inst { int chip{0}, cal{0}, cls{0}; std::vector<Spec> mover, target; std::vector<int> mover_ids, target_ids; };
    std::vector<Inst> inst;
    for (int ci = 0; ci < int(chips.size()); ++ci) {
        auto& ch = chips[std::size_t(ci)];
        auto q = [&](int id) -> const QubitReport& { return ch.R.q[std::size_t(ch.D.index_of(id))]; };
        auto g12_of = [&](int a, int b) { for (const auto& c : ch.cal) if ((c.a == a && c.b == b) || (c.a == b && c.b == a)) return c.g12_MHz * 1e-3; return -1.0; };
        for (int k = 0; k < int(ch.cal.size()); ++k) {
            const auto& c = ch.cal[std::size_t(k)];
            const std::pair<long, long> key = {std::lround(c.f_mover * 1e5), std::lround(c.f_target * 1e5)};
            if (!cls_of.count(key)) {
                Cls x; x.fm = c.f_mover; x.ft = c.f_target; x.am = r5(q(c.mover).alpha); x.at = r5(q(c.target).alpha); x.g12 = c.g12_MHz * 1e-3; x.P = c.pulse;
                x.S = pair_system(x.fm, x.am, x.ft, x.at, ch.D.coupler, x.g12);
                cls_of[key] = int(C.size()); C.push_back(x);
            }
            Inst in; in.chip = ci; in.cal = k; in.cls = cls_of[key];
            for (int side = 0; side < 2; ++side) {
                const int a = side == 0 ? c.mover : c.target, other = side == 0 ? c.target : c.mover;
                for (const auto& p : ch.R.pairs) {
                    if (!p.designed) continue;
                    const int s = p.a == a && p.b != other ? p.b : (p.b == a && p.a != other ? p.a : -1);
                    if (s < 0 || g12_of(a, s) < 0) continue;
                    Spec sp; sp.cls = in.cls; sp.anchor = side; sp.fs = r5(q(s).f01); sp.as = r5(q(s).alpha); sp.g12 = g12_of(a, s);
                    (side == 0 ? in.mover : in.target).push_back(sp);
                    (side == 0 ? in.mover_ids : in.target_ids).push_back(s);
                }
            }
            inst.push_back(in);
        }
    }
    const int n_cls = opt.smoke ? 2 : int(C.size());
    // the analytic Landau-Zener transfer calibrate_chip_cz assigns to a (class, mover-side spectator)
    std::map<Spec, double> lz_chip;
    for (const auto& in : inst) {
        const auto& c = chips[std::size_t(in.chip)].cal[std::size_t(in.cal)];
        for (std::size_t j = 0; j < in.mover.size(); ++j)
            for (const auto& [sid, p] : c.spectators) if (sid == in.mover_ids[j]) lz_chip[in.mover[j]] = p;
    }
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < int(C.size()); ++i) {
        C[std::size_t(i)].r0 = simulate_cz(C[std::size_t(i)].S, C[std::size_t(i)].P);
        C[std::size_t(i)].e2_pair = cz_err_2q_free_z(C[std::size_t(i)].r0);
    }

    out("CZ with spectator qubits: %s and %s, CZ model v%d, %zu pair classes from %s\n", chips[0].name.c_str(), chips[1].name.c_str(), CZModel::kVersion, C.size(), opt.cache.c_str());
    out("Calibrated pair pulses (no re-calibration), carried over by the shift of the |11>-|20> crossing; spectators: each neighbour of the mover\n");
    out("and of the target other than the partner, behind its own parked coupler (sweet spot), with its own designed g12 from the cache.\n");
    out("Truncation: pair 4/4/4 levels (as simulate_cz), spectator %d, spectator coupler %d, levels summed over all elements at most k + 6.\n\n", kLs, kLsc);

    // reference case: the class with mover 5.99 / target 5.11 GHz, spectators 5.29 (the largest effect) and 5.23 GHz
    int ref = 0;
    for (int i = 0; i < int(C.size()); ++i) if (std::abs(C[std::size_t(i)].fm - 5.99) < 1e-6 && std::abs(C[std::size_t(i)].ft - 5.11) < 1e-6) ref = i;
    std::vector<Spec> ref_sp;
    for (const auto& in : inst) if (in.cls == ref && in.chip == 0 && ref_sp.empty())
        for (const auto& s : in.mover) if (std::abs(s.fs - 5.29) < 1e-6 || std::abs(s.fs - 5.23) < 1e-6) ref_sp.push_back(s);
    std::sort(ref_sp.begin(), ref_sp.end(), [](const Spec& a, const Spec& b) { return a.fs > b.fs; });   // 5.29 first

    // ------------------------------------------------------------ 0. cost
    out("0. Model size and cost (reference: class %.2f/%.2f GHz, spectators 5.29 and 5.23 GHz on the mover; one thread)\n", C[std::size_t(ref)].fm, C[std::size_t(ref)].ft);
    out("   k   product basis   kept states   time per gate   propagator\n");
    Json j0 = Json::array();
    {
        const double t0 = now_s();
        (void)simulate_cz(C[std::size_t(ref)].S, C[std::size_t(ref)].P);
        const double tk0 = now_s() - t0;
        out("   0   %13d   %11d   %11.2f s   dense (simulate_cz)\n", C[std::size_t(ref)].S.dim(), C[std::size_t(ref)].S.dim(), tk0);
        Json o = Json::object(); o.set("k", 0); o.set("product_dim", C[std::size_t(ref)].S.dim()); o.set("kept", C[std::size_t(ref)].S.dim()); o.set("seconds", tk0); j0.push(o);
        for (int k = 1; k <= (opt.smoke ? 1 : 2); ++k) {
            std::vector<Spec> sp(ref_sp.begin(), ref_sp.begin() + k);
            const Row r = simulate_row(C, sp);
            SpectatorCZSystem S; S.Ls = kLs; S.Lsc = kLsc; S.spec.resize(std::size_t(k)); S.max_excitations = nmax(k);
            out("   %d   %13d   %11d   %11.2f s   Chebyshev (sparse), carry-over %s\n", k, S.product_dim(), r.dim, r.seconds, k > 1 ? "additive" : "exact");
            Json o = Json::object(); o.set("k", k); o.set("product_dim", S.product_dim()); o.set("kept", r.dim); o.set("seconds", r.seconds); j0.push(o);
        }
    }
    out("   (issue estimate for 3 levels per spectator without its coupler: 64 -> 192 -> 576; the spectator's own coupler needs 3-4 levels, section 1)\n\n");
    J.set("cost", j0);

    // ------------------------------------------------------------ 1. truncation
    out("1. Truncation and time step (reference class, spectator 5.29 GHz on the mover, k = 1)\n");
    out("   Ls  Lsc  levels<=  states   1-F (s=1)   leak (s=1)   dphase rad   ZZ idle kHz   ZZ excess rad   term leak    term err\n");
    Json j1 = Json::array();
    {
        struct T { int ls, lsc, nm; double dt; };
        std::vector<T> ts = {{3, 2, 0, 0.1}, {3, 3, 0, 0.1}, {3, 4, 0, 0.1}, {3, 4, 6, 0.1}, {3, 4, 7, 0.1}, {3, 4, 8, 0.1}, {2, 4, 7, 0.1}, {4, 4, 8, 0.1}, {3, 5, 8, 0.1}, {3, 4, 7, 0.05}};
        if (opt.smoke) ts = {{3, 4, 7, 0.1}};
        std::vector<Row> rs(ts.size());
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < int(ts.size()); ++i) rs[std::size_t(i)] = simulate_row(C, {ref_sp[0]}, ts[std::size_t(i)].dt, ts[std::size_t(i)].ls, ts[std::size_t(i)].lsc, ts[std::size_t(i)].nm);
        for (std::size_t i = 0; i < ts.size(); ++i) {
            const auto& r = rs[i]; const auto& t = ts[i];
            char lv[16]; if (t.nm) std::snprintf(lv, sizeof lv, "%d", t.nm); else std::snprintf(lv, sizeof lv, "all");
            out("   %d   %d    %-5s     %5d    %.3e   %.3e    %+.2e    %+8.2f      %+.2e     %.3e    %.2e%s\n", t.ls, t.lsc, lv, r.dim, r.err_worst, r.leak_worst, r.dcph,
                r.zeta[0] * 1e6, r.zz_exc[0], r.dleak, r.derr_ctrl, t.dt != 0.1 ? "   (dt 0.05 ns)" : "");
            Json o = Json::object(); o.set("Ls", t.ls); o.set("Lsc", t.lsc); o.set("max_levels", t.nm); o.set("dt_ns", t.dt); o.set("states", r.dim);
            o.set("err_worst", r.err_worst); o.set("leak_worst", r.leak_worst); o.set("dcphase", r.dcph); o.set("zz_idle_kHz", r.zeta[0] * 1e6);
            o.set("zz_excess_rad", r.zz_exc[0]); o.set("term_leak", r.dleak); o.set("term_err_ctrl", r.derr_ctrl);
            j1.push(o);
        }
        // the (mover, spectator) pair's own model: its idle ZZ, for the ZZ column
        const auto& s = ref_sp[0];
        const auto Pms = pair_system(C[std::size_t(ref)].fm, C[std::size_t(ref)].am, s.fs, s.as, g_coupler, s.g12);
        out("   the (mover, spectator) pair's own model (L 4/4/4) has ZZ at park %+.2f kHz\n\n", Pms.zz(Pms.fluxc_idle) * 1e6);
    }
    J.set("truncation", j1);

    // ------------------------------------------------------------ 2. validation
    out("2. Validation\n");
    Json j2 = Json::object();
    {
        double wF = 0, wL = 0, wP = 0;
        std::vector<std::array<double, 3>> dv(static_cast<std::size_t>(n_cls), std::array<double, 3>{0, 0, 0});
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < n_cls; ++i) {
            Spec sp; bool have = false;
            for (const auto& in : inst) if (in.cls == i && !in.mover.empty() && !have) { sp = in.mover.front(); have = true; }
            if (!have) continue;
            SpectatorCZSystem S; S.pair = C[std::size_t(i)].S; S.Ls = kLs; S.Lsc = 2; S.spectator_coupling = 0; S.propagator = SpectatorPropagator::dense;
            S.spec = {make_spectator(-1, 0, C[std::size_t(i)].fm, C[std::size_t(i)].am, sp.fs, sp.as, g_coupler, sp.g12)};
            const auto x = simulate_cz_spectators(S, C[std::size_t(i)].P);
            const auto& r0 = C[std::size_t(i)].r0;
            for (std::size_t s = 0; s < 2; ++s)
                dv[std::size_t(i)] = {std::max(dv[std::size_t(i)][0], std::abs(x.fid_sigma[s] - r0.fidelity)), std::max(dv[std::size_t(i)][1], std::abs(x.leak_sigma[s] - r0.leakage)),
                                      std::max(dv[std::size_t(i)][2], std::abs(x.cphase_sigma[s] - r0.cphase))};
        }
        for (const auto& d : dv) { wF = std::max(wF, d[0]); wL = std::max(wL, d[1]); wP = std::max(wP, d[2]); }
        out("   a) decoupled spectator (couplings 0, full product basis, dense), %d classes, both spectator states vs simulate_cz:\n", n_cls);
        out("      worst |dF| %.1e, |dleak| %.1e, |dphase| %.1e rad\n", wF, wL, wP);
        j2.set("decoupled_worst_dF", wF); j2.set("decoupled_worst_dleak", wL); j2.set("decoupled_worst_dphase", wP);
        // Landau-Zener on the crossed spectator 5.23 GHz of the reference class, g12 moved off its null
        out("   b) Landau-Zener: reference class, spectator 5.23 GHz (crossed on the ramp), direct coupling moved off its nulled value\n");
        out("      dg12 MHz   gap MHz   parked-pair gap   sweep GHz/ns   one passage: simulated   Landau-Zener   chip formula / 2 passages   whole gate, |1_m 1_s> states\n");
        Json jl = Json::array();
        const Spec s23 = ref_sp.size() > 1 ? ref_sp[1] : ref_sp[0];
        const std::vector<double> dgs = opt.smoke ? std::vector<double>{1e-3} : std::vector<double>{0.0, 0.5e-3, 1e-3, 2e-3, 4e-3};
        std::vector<std::array<double, 8>> lz(dgs.size());
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < int(dgs.size()); ++i) {
            const Cls& c = C[std::size_t(ref)];
            SpectatorCZSystem S; S.pair = c.S; S.Ls = kLs; S.Lsc = kLsc; S.max_excitations = nmax(1);
            S.spec = {make_spectator(-1, 0, c.fm, c.am, s23.fs, s23.as, g_coupler, s23.g12 + dgs[std::size_t(i)])};
            const CZPulse Pc = carry_pulse(S, c.P);
            const auto X = spectator_crossing(S, Pc, 0);
            const auto Pms = pair_system(c.fm, c.am, s23.fs, s23.as, g_coupler, s23.g12 + dgs[std::size_t(i)]);
            const double gres = cz_avoided_crossing(Pms, 0.0).second;
            const FluxTransmon tm = FluxTransmon::from_target(c.fm, c.am);
            const double phx = tm.flux_for_f01(s23.fs - c.am), hh = 1e-4, sx = std::clamp(phx / c.P.flux1_int, 1e-6, 1 - 1e-6);
            const double v = std::abs(tm.f01(phx + hh) - tm.f01(phx - hh)) / (2 * hh) * c.P.flux1_int * PI / c.P.t_rise * std::sqrt(sx * (1 - sx));
            const double pchip = std::min(1.0, 2 * PI * PI * gres * gres / std::max(v, 1e-9));
            const auto x = simulate_cz_spectators(S, Pc);
            // whole-gate transfer out of the register from the states with mover and spectator in 1 (target averaged), minus spectator in 0
            const int nc = 8;
            auto lost = [&](int cidx) { double p = 0; for (int r = 0; r < nc; ++r) p += std::norm(x.M[std::size_t(r) * nc + cidx]); return 1 - p; };
            const double whole = 0.5 * (lost(0b101) + lost(0b111)) - 0.5 * (lost(0b100) + lost(0b110));
            lz[std::size_t(i)] = {dgs[std::size_t(i)], X.gap_GHz, gres, X.rate_GHz_per_ns, X.p_sim, X.p_lz, pchip, whole};
        }
        for (const auto& l : lz) {
            out("      %5.1f     %7.4f   %7.4f           %.4f         %.4e               %.4e     %.4e / %.3f              %.3e\n", l[0] * 1e3, l[1] * 1e3, l[2] * 1e3, l[3], l[4], l[5],
                l[6], l[5] > 1e-12 ? l[6] / (2 * l[5]) : 0.0, l[7]);
            Json o = Json::object(); o.set("dg12_MHz", l[0] * 1e3); o.set("gap_MHz", l[1] * 1e3); o.set("parked_gap_MHz", l[2] * 1e3); o.set("sweep_GHz_per_ns", l[3]);
            o.set("p_single_sim", l[4]); o.set("p_single_lz", l[5]); o.set("p_chip_per_cz", l[6]); o.set("whole_gate_11_states", l[7]);
            jl.push(o);
        }
        out("      (one passage: simulated = Landau-Zener; the chip formula is two passages added incoherently; in the whole gate the two passages\n");
        out("       interfere, so the transfer per |1_m 1_s> state is between 0 and 4 single passages, 2 on average)\n\n");
        j2.set("landau_zener", jl);
    }
    J.set("validation", j2);

    // ------------------------------------------------------------ 3. Alpha-1 v1.1 classes
    std::set<Spec> all_spec;
    for (const auto& in : inst) if (in.cls < n_cls) { for (const auto& s : in.mover) all_spec.insert(s); for (const auto& s : in.target) all_spec.insert(s); }
    std::vector<Spec> specs(all_spec.begin(), all_spec.end());
    std::vector<Row> k1(specs.size());
    {
        const double t0 = now_s();
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < int(specs.size()); ++i) {
            k1[std::size_t(i)] = simulate_row(C, {specs[std::size_t(i)]});
            auto it = lz_chip.find(specs[std::size_t(i)]);
            k1[std::size_t(i)].p_lz_chip = it == lz_chip.end() ? 0.0 : it->second;
        }
        std::fprintf(stderr, "k = 1: %zu class/spectator combinations in %.0f s\n", specs.size(), now_s() - t0);
    }
    std::map<Spec, const Row*> row_of;
    for (std::size_t i = 0; i < specs.size(); ++i) row_of[specs[i]] = &k1[i];
    auto term = [](const Row& r) { return r.dleak + r.derr_ctrl; };
    // k = 2: per class, the two mover-side spectators with the largest k = 1 term that sit together at one instance
    std::map<std::pair<Spec, Spec>, Row> k2;
    std::vector<std::pair<Spec, Spec>> k2_jobs;
    auto worst_two = [&](const std::vector<Spec>& v) {
        std::vector<Spec> s = v;
        std::sort(s.begin(), s.end(), [&](const Spec& a, const Spec& b) { return term(*row_of.at(a)) > term(*row_of.at(b)); });
        return std::make_pair(s[0], s[1]);
    };
    for (int i = 0; i < n_cls; ++i) {
        const Inst* best = nullptr;
        for (const auto& in : inst) if (in.cls == i && in.mover.size() >= 2 && (!best || in.mover.size() > best->mover.size())) best = &in;
        if (best) { const auto p = worst_two(best->mover); if (!k2.count(p)) { k2[p] = Row{}; k2_jobs.push_back(p); } }
    }
    // Beta-1: pairs ranked by the summed k = 1 terms of all their spectators; their worst two run together as well
    struct Ranked { int inst{0}; double sum_leak{0}, sum_err{0}, sum_err2q{0}; };
    std::vector<Ranked> beta;
    for (int i = 0; i < int(inst.size()); ++i) {
        const auto& in = inst[std::size_t(i)];
        if (in.chip != 1 || in.cls >= n_cls) continue;
        Ranked rk; rk.inst = i;
        for (const auto* v : {&in.mover, &in.target}) for (const auto& s : *v) { const Row& r = *row_of.at(s); rk.sum_leak += r.dleak; rk.sum_err += r.derr_ctrl; rk.sum_err2q += r.derr2q; }
        beta.push_back(rk);
    }
    std::sort(beta.begin(), beta.end(), [](const Ranked& a, const Ranked& b) { return a.sum_leak + a.sum_err > b.sum_leak + b.sum_err; });
    const int n_beta = std::min<int>(int(beta.size()), opt.smoke ? 1 : 6);
    for (int b = 0; b < n_beta; ++b) {
        const auto& in = inst[std::size_t(beta[std::size_t(b)].inst)];
        if (in.mover.size() < 2) continue;
        const auto p = worst_two(in.mover);
        if (!k2.count(p)) { k2[p] = Row{}; k2_jobs.push_back(p); }
    }
    if (opt.smoke) k2_jobs.clear();
    {
        const double t0 = now_s();
        std::vector<Row> rr(k2_jobs.size());
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < int(k2_jobs.size()); ++i) rr[std::size_t(i)] = simulate_row(C, {k2_jobs[std::size_t(i)].first, k2_jobs[std::size_t(i)].second});
        for (std::size_t i = 0; i < k2_jobs.size(); ++i) k2[k2_jobs[i]] = rr[i];
        std::fprintf(stderr, "k = 2: %zu combinations in %.0f s\n", k2_jobs.size(), now_s() - t0);
    }

    out("3. %s: every pair class with each spectator alone (k = 1) and its two worst mover-side spectators together (k = 2)\n", chips[0].name.c_str());
    out("   columns: pair-only 1-F (simulate_cz); crossing shift as a mover frequency; pair-block 1-F with the spectators in 0, in the worst spectator state, and traced\n");
    out("   over the spectator states with the Z corrections of the spectators-in-0 calibration; largest conditional-phase change; mover-spectator conditional phase\n");
    out("   beyond the idle ZZ; analytic Landau-Zener transfer (calibrate_chip_cz); the budget term: register leakage and non-leakage error minus spectators in 0\n");
    out("   class f_m/f_t    1-F pair   side spectator   shift MHz  1-F s=0   1-F worst  1-F traced  dphase rad  ZZ exc rad  LZ chip    term leak  term err\n");
    Json j3 = Json::array();
    auto row_json = [&](const Row& r) {
        Json o = Json::object();
        const Cls& c = C[std::size_t(r.cls)];
        o.set("f_mover", c.fm); o.set("f_target", c.ft); o.set("k", r.k);
        Json sp = Json::array();
        for (const auto& s : r.sp) { Json x = Json::object(); x.set("side", s.anchor == 0 ? "mover" : "target"); x.set("f_GHz", s.fs); x.set("alpha_GHz", s.as); x.set("g12_MHz", s.g12 * 1e3); sp.push(x); }
        o.set("spectators", sp); o.set("states", r.dim);
        o.set("err_pair_only", 1 - c.r0.fidelity); o.set("leak_pair_only", c.r0.leakage); o.set("shift_flux", r.shift_flux); o.set("shift_MHz", r.shift_MHz);
        o.set("err_sigma0", r.err_sig0); o.set("err_worst", r.err_worst); o.set("err_traced", r.err_traced); o.set("dcphase", r.dcph);
        Json z = Json::array(); for (double v : r.zz_exc) z.push(v); o.set("zz_excess_rad", z);
        Json zi = Json::array(); for (double v : r.zeta) zi.push(v * 1e6); o.set("zz_idle_kHz", zi);
        o.set("leak_sigma0", r.leak_sig0); o.set("leak_worst", r.leak_worst); o.set("lz_chip", r.p_lz_chip);
        o.set("term_leak", r.dleak); o.set("term_err_2q", r.derr2q); o.set("term_err_ctrl", r.derr_ctrl); o.set("seconds", r.seconds);
        return o;
    };
    double worst_k2_add = 0;
    for (int i = 0; i < n_cls; ++i) {
        const Cls& c = C[std::size_t(i)];
        bool first = true;
        std::vector<const Row*> rows;
        for (const auto& r : k1) if (r.cls == i) rows.push_back(&r);
        std::sort(rows.begin(), rows.end(), [](const Row* a, const Row* b) { return std::tie(a->sp[0].anchor, a->sp[0].fs) < std::tie(b->sp[0].anchor, b->sp[0].fs); });
        for (const Row* r : rows) {
            char cl[32] = "", pe[16] = "";
            if (first) { std::snprintf(cl, sizeof cl, "%.2f/%.2f", c.fm, c.ft); std::snprintf(pe, sizeof pe, "%.2e", 1 - c.r0.fidelity); }
            out("   %-11s  %-9s  %-6s %.2f GHz   %+7.2f    %.2e  %.2e   %.2e    %.1e     %+.1e    %.1e    %.2e   %.2e\n", cl, pe, r->sp[0].anchor == 0 ? "mover" : "target", r->sp[0].fs, r->shift_MHz,
                r->err_sig0, r->err_worst, r->err_traced, r->dcph, r->zz_exc[0], r->p_lz_chip, r->dleak, r->derr_ctrl);
            first = false;
            j3.push(row_json(*r));
        }
        for (const auto& [p, r] : k2) {
            if (p.first.cls != i || r.k != 2) continue;
            const double add = term(*row_of.at(p.first)) + term(*row_of.at(p.second));
            worst_k2_add = std::max(worst_k2_add, std::abs(term(r) - add));
            out("   %-11s  %-9s  k=2    %.2f+%.2f %+7.2f    %.2e  %.2e   %.2e    %.1e     %+.1e    -          %.2e   %.2e   (k=1 sum %.2e)\n", "", "", p.first.fs, p.second.fs, r.shift_MHz,
                r.err_sig0, r.err_worst, r.err_traced, r.dcph, r.zz_exc[0], r.dleak, r.derr_ctrl, add);
            j3.push(row_json(r));
        }
    }
    out("   k = 2 against the sum of its two k = 1 terms: largest difference %.1e per CZ\n\n", worst_k2_add);
    J.set("alpha1_v11_classes", j3);
    J.set("k2_vs_k1_sum_worst", worst_k2_add);

    // ------------------------------------------------------------ 4. Beta-1 worst pairs
    out("4. %s: the %d pairs with the largest summed spectator term (k = 1 terms of every mover- and target-side spectator added)\n", chips[1].name.c_str(), n_beta);
    out("   pair    f_m/f_t     spectators (mover | target)                      sum leak   sum err    k=2 worst two (leak / err)   current leak_2q   err_2q_ctrl\n");
    Json j4 = Json::array();
    for (int b = 0; b < n_beta; ++b) {
        const auto& rk = beta[std::size_t(b)];
        const auto& in = inst[std::size_t(rk.inst)];
        const auto& c = chips[1].cal[std::size_t(in.cal)];
        std::string sl;
        char buf[64];
        for (std::size_t j = 0; j < in.mover.size(); ++j) { std::snprintf(buf, sizeof buf, "%sq%d %.2f", j ? ", " : "", in.mover_ids[j], in.mover[j].fs); sl += buf; }
        sl += " |";
        for (std::size_t j = 0; j < in.target.size(); ++j) { std::snprintf(buf, sizeof buf, " q%d %.2f", in.target_ids[j], in.target[j].fs); sl += buf; }
        std::string k2s = "-";
        Json o = Json::object();
        if (in.mover.size() >= 2 && !opt.smoke) {
            const auto& r = k2.at(worst_two(in.mover));
            std::snprintf(buf, sizeof buf, "%.2e / %.2e", r.dleak, r.derr_ctrl); k2s = buf;
            o.set("k2_term_leak", r.dleak); o.set("k2_term_err_ctrl", r.derr_ctrl);
        }
        double pl2 = 0, pe2 = 0;
        for (const auto& p : chips[1].R.pairs) if (p.a == c.a && p.b == c.b) { pl2 = p.leak_2q; pe2 = p.err_2q_ctrl; }
        out("   %2d-%-2d   %.2f/%.2f   %-48s %.2e   %.2e   %-28s %.2e          %.2e\n", c.mover, c.target, c.f_mover, c.f_target, sl.c_str(), rk.sum_leak, rk.sum_err, k2s.c_str(), pl2, pe2);
        o.set("mover", c.mover); o.set("target", c.target); o.set("f_mover", c.f_mover); o.set("f_target", c.f_target); o.set("spectators", sl);
        o.set("sum_term_leak", rk.sum_leak); o.set("sum_term_err_ctrl", rk.sum_err); o.set("leak_2q", pl2); o.set("err_2q_ctrl", pe2);
        j4.push(o);
    }
    out("\n");
    J.set("beta1_worst_pairs", j4);

    // ------------------------------------------------------------ 5. the opt-in term on both chips
    out("5. The opt-in budget term (tunable_coupler.spectators.enabled, mover and target side) through calibrate_chip_cz\n");
    out("   chip               pairs   err_spectator mean / worst   leak_spectator_sim mean / worst   pairs > %.0e   mean leak_2q off -> on   mean err_2q_ctrl off -> on\n", CZModel::leak_limit);
    Json j5 = Json::array();
    if (!opt.smoke) for (auto& ch : chips) {
        auto Don = ch.D; Don.spectators.enabled = true;
        auto Ron = analyze(Don);
        const auto con = calibrate_chip_cz(Don, Ron, false, opt.cache);
        double me = 0, we = 0, ml = 0, wl = 0, l0 = 0, l1 = 0, e0 = 0, e1 = 0; int over = 0, n = 0;
        for (const auto& c : con) { me += c.err_spectator; we = std::max(we, c.err_spectator); ml += c.leak_spectator_sim; wl = std::max(wl, c.leak_spectator_sim); over += c.leak_spectator_sim > CZModel::leak_limit; }
        for (std::size_t k = 0; k < ch.R.pairs.size(); ++k) {
            if (!ch.R.pairs[k].designed) continue;
            l0 += ch.R.pairs[k].leak_2q; l1 += Ron.pairs[k].leak_2q; e0 += ch.R.pairs[k].err_2q_ctrl; e1 += Ron.pairs[k].err_2q_ctrl; ++n;
        }
        const double nc = double(std::max<std::size_t>(con.size(), 1));
        out("   %-18s %5zu   %.2e / %.2e          %.2e / %.2e               %2d             %.2e -> %.2e       %.3e -> %.3e\n", ch.name.c_str(), con.size(), me / nc, we, ml / nc, wl, over,
            l0 / std::max(n, 1), l1 / std::max(n, 1), e0 / std::max(n, 1), e1 / std::max(n, 1));
        Json o = Json::object(); o.set("chip", ch.name); o.set("pairs", int(con.size())); o.set("err_spectator_mean", me / nc); o.set("err_spectator_worst", we);
        o.set("leak_spectator_mean", ml / nc); o.set("leak_spectator_worst", wl); o.set("pairs_over_leak_limit", over);
        o.set("leak_2q_mean_off", l0 / std::max(n, 1)); o.set("leak_2q_mean_on", l1 / std::max(n, 1)); o.set("err_2q_ctrl_mean_off", e0 / std::max(n, 1)); o.set("err_2q_ctrl_mean_on", e1 / std::max(n, 1));
        j5.push(o);
    }
    J.set("budget_term", j5);

    const double runtime = now_s() - t_start;
    out("\nruntime %.0f s\n", runtime);
    std::fclose(g_txt); g_txt = nullptr;
    J.set("runtime_s", runtime);
    std::ofstream f(json_path);
    J.dump(f); f << "\n";
    std::printf("wrote %s and %s\n", txt_path.c_str(), json_path.c_str());
    return 0;
}
