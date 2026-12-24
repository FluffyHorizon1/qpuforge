// qpuforge validation suite — every layer checked against independent physics or an independent computation
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include "qpuforge/gds.hpp"
#include "qpuforge/fem.hpp"
#ifdef _OPENMP
#include <omp.h>
#endif
#include <algorithm>
#include <cmath>
#include <chrono>
#include <fstream>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <numeric>
#include <set>
#include <sstream>

using namespace qpuforge;
static int g_fail = 0, g_pass = 0;
#define CHECK(cond, ...) do { if (cond) { ++g_pass; } else { ++g_fail; std::printf("  FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

// unique scratch path in the system temp directory (no fixed /tmp names: parallel ctest runs and non-POSIX systems)
static std::string temp_path(const std::string& name) {
    static const std::string tag = std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    return (std::filesystem::temp_directory_path() / ("qpuforge_" + tag + "_" + name)).string();
}

static M2 random_unitary(std::mt19937& rng) {
    std::uniform_real_distribution<double> U(0, 2 * PI);
    const double th = std::acos(1 - 2 * std::uniform_real_distribution<double>(0, 1)(rng));
    return scaled(gates::U3(th, U(rng), U(rng)), std::exp(cplx(0, U(rng))));
}

static void test_decomposition() {
    std::puts("[decomposition] arbitrary 1q unitary -> RZ/SX/X native sequence");
    std::mt19937 rng(3);
    std::vector<M2> cases = {gates::I(), gates::X(), gates::Y(), gates::Z(), gates::H(), gates::S(), gates::T(), gates::SX(), gates::SXdg(),
                             gates::RY(PI / 2), gates::RY(PI), gates::RX(PI / 2), gates::RX(-PI / 2), gates::RZ(1.234), gates::SW(), gates::SY()};
    for (int k = 0; k < 3000; ++k) cases.push_back(random_unitary(rng));
    double worst = 0; int pulses_max = 0;
    for (const auto& U : cases) {
        const auto seq = compile_detail::native_1q(0, U);
        M2 P = gates::I(); int pulses = 0;
        for (const auto& g : seq) { P = g.u * P; if (g.op != Op::RZ) ++pulses; }
        if (seq.empty()) P = gates::I();
        worst = std::max(worst, phase_distance(P, U));
        pulses_max = std::max(pulses_max, pulses);
    }
    std::printf("  %zu unitaries, worst deviation %.2e, max physical pulses %d\n", cases.size(), worst, pulses_max);
    CHECK(worst < 1e-9, "decomposition error %.3e", worst);
    CHECK(pulses_max <= 2, "more than 2 pulses");
}

static void test_transmon() {
    std::puts("[transmon] charge-basis spectrum vs Koch et al. (2007) asymptotics");
    const double EC = 0.25;
    for (double ratio : {30.0, 50.0, 80.0}) {
        const double EJ = ratio * EC;
        const auto T = transmon_levels(EJ, EC, 0.0, 4);
        const double f_asym = std::sqrt(8 * EJ * EC) - EC;
        // charge dispersion of the 0-1 transition: eps_m = (-1)^m EC 2^(4m+5)/m! sqrt(2/pi) (EJ/2EC)^(m/2+3/4) exp(-sqrt(8EJ/EC))
        auto eps = [&](int m) { double f = 1; for (int k = 2; k <= m; ++k) f *= k;
            return std::pow(-1.0, m) * EC * std::pow(2.0, 4 * m + 5) / f * std::sqrt(2 / PI) * std::pow(EJ / (2 * EC), m / 2.0 + 0.75) * std::exp(-std::sqrt(8 * EJ / EC)); };
        const double disp_asym = std::abs(eps(1) - eps(0));
        const double disp = std::abs(transmon_levels(EJ, EC, 0.5, 3).f01() - T.f01());
        const double n01_asym = std::pow(EJ / (8 * EC), 0.25) / std::sqrt(2.0);
        std::printf("  EJ/EC=%4.0f  f01 %.4f (asym %.4f)  alpha %.4f (-EC=%.3f)  disp %.3e (asym %.3e)  |n01| %.4f (asym %.4f)\n",
                    ratio, T.f01(), f_asym, T.alpha(), -EC, disp, disp_asym, std::abs(T.n(0, 1)), n01_asym);
        CHECK(std::abs(T.f01() - f_asym) / f_asym < 0.01, "f01 vs asymptotic");
        // independent reference: numpy diagonalisation on a 2000-point phase grid (see README)
        const double alpha_ref = ratio == 30 ? -0.3091 : (ratio == 50 ? -0.2873 : -0.2774);
        const double f01_ref = ratio == 30 ? 3.6034 : (ratio == 50 ? 4.7355 : 6.0634);
        CHECK(std::abs(T.alpha() - alpha_ref) < 2e-4, "alpha vs phase-grid reference");
        CHECK(std::abs(T.f01() - f01_ref) < 2e-4, "f01 vs phase-grid reference");
        CHECK(std::abs(disp - disp_asym) / disp_asym < 0.25, "charge dispersion vs asymptotic (%.3e vs %.3e)", disp, disp_asym);
        CHECK(std::abs(std::abs(T.n(0, 1)) - n01_asym) / n01_asym < 0.05, "n01");
    }
    // |11> = |20> must use alpha at the tuned EJ, not the idle alpha.
    {
        const double EC = 0.20, f_partner = 5.20;
        const auto idle = transmon_fa(solve_EJ_for_f01(5.90, EC), EC);
        const double naive = f_partner - idle.alpha;
        const double tuned = f01_for_11_20(EC, f_partner, idle.alpha);
        const auto at = transmon_fa(solve_EJ_for_f01(tuned, EC), EC);
        std::printf("  11-20: idle alpha %.1f MHz, naive f %.4f GHz, tuned f %.4f GHz, alpha there %.1f MHz\n",
                    idle.alpha * 1e3, naive, tuned, at.alpha * 1e3);
        CHECK(std::abs((at.f01 + at.alpha) - f_partner) < 1e-6, "tuned 11-20 resonance");
        CHECK(tuned > naive + 1e-3, "idle alpha places the interaction too low");
    }
    const double EJ = EJ_from_Rn_GHz(10.0, 180.0);
    std::printf("  E_J(Rn=10 kOhm, Delta=180 ueV) = %.3f GHz (hand calc 14.04)\n", EJ);
    CHECK(std::abs(EJ - 14.04) < 0.05, "Ambegaokar-Baratoff E_J");
    CHECK(std::abs(EC_from_C_GHz(80e-15) - 0.2421) < 0.001, "E_C(80 fF)");
}

static void test_coupler_and_flux() {
    std::puts("[coupler] exchange null is not a ZZ null; CZ flux noise uses the short-time 1/f error");
    auto levels = [](double f, double alpha) {
        auto [ej, ec] = solve_EJ_EC(f, alpha);
        return transmon_levels(ej, ec, 0.0, 4);
    };
    const auto A = levels(5.20, -0.22), B = levels(5.90, -0.22);
    const auto good = coupler_exchange_null(A, B, 0.001, 0.040, 0.20);
    std::printf("  g_qq=1 MHz g_qc=40 MHz: null %.3f GHz, J %.3f MHz, ZZ %.2f kHz\n", good.f_GHz, good.J_MHz, good.zz_kHz);
    CHECK(good.ok, "exchange null exists");
    CHECK(std::abs(good.J_MHz) < 0.05, "exchange cancelled");
    CHECK(good.f_GHz > 3.6 && good.f_GHz < 4.1, "null below the data band");
    CHECK(good.zz_kHz < -2 && good.zz_kHz > -20, "ZZ at the null is a few kHz (%.2f)", good.zz_kHz);
    const auto old = coupler_exchange_null(A, B, 0.004, 0.070, 0.20);
    std::printf("  g_qq=4 MHz g_qc=70 MHz: null %.3f GHz, ZZ %.1f kHz (typed residual was 5 kHz)\n", old.f_GHz, old.zz_kHz);
    CHECK(old.ok && old.zz_kHz < -80, "4 MHz direct capacitance does not leave a 5 kHz residual");

    GenSpec s; s.topology = "line"; s.rows = 1; s.cols = 2; s.g = 0.004; s.f_hi = 5.90; s.f_lo = 5.20; s.stagger = 0;
    s.architecture = "tunable-coupler-cz";
    const auto R = analyze(generate(s));
    const auto& p = R.pairs[0];
    std::printf("  CZ flux %.3f Phi0, df/dPhi %.2f GHz/Phi0, flux infidelity %.3e (e_2q %.3e)\n",
                p.cz_flux, p.cz_df_dflux, p.cz_flux_err, p.err_2q);
    CHECK(p.cz_flux > 0.05 && p.cz_flux < 0.45, "CZ sits off the sweet spot");
    CHECK(std::abs(p.cz_df_dflux) > 1.0, "first-order flux sensitivity at the gate");
    CHECK(p.cz_flux_err > 1e-6 && p.cz_flux_err < 5e-4, "short-time flux error");
    const int hi = R.q[0].f01 >= R.q[1].f01 ? 0 : 1;
    CHECK(std::abs(p.cz_df_dflux) > 100 * std::abs(R.q[hi].df_dflux), "idle sweet spot is first-order insensitive");
    // the flux term is opt-in: reported for every design, counted in e_2q only with cz_flux_noise (alpha1() and its JSON)
    {
        auto on = generate(s); on.cz_flux_noise = true;
        const auto po = analyze(on).pairs[0];
        std::printf("  flux term opt-in: e_2q %.4e without, %.4e with (difference %.3e)\n", p.err_2q, po.err_2q, po.err_2q - p.err_2q);
        CHECK(!generate(s).cz_flux_noise && std::abs((po.err_2q - p.err_2q) - p.cz_flux_err) < 1e-12, "flux term counted only when opted in");
        CHECK(!gen0_surface17(3).cz_flux_noise && !alpha1_v11(3).cz_flux_noise && !beta1(5).cz_flux_noise && alpha1(3).cz_flux_noise,
              "presets: flux term on for Alpha-1 only");
        const bool old_on = design_from_json(Json::parse(R"({"tunable_coupler": {"model_coupler": true}})")).cz_flux_noise;
        const bool old_off = design_from_json(Json::parse(R"({"tunable_coupler": {"g_max_MHz": 40}})")).cz_flux_noise;
        CHECK(design_from_json(design_to_json(alpha1(3))).cz_flux_noise && old_on && !old_off,
              "design JSON: flux term round-trips, and files without the key follow model_coupler");
    }

    const auto RA = analyze(alpha1(3));
    double zlo = 1e99, zhi = -1e99, flo = 1e99, fhi = 0, gdev = 0;
    int nd = 0;
    for (const auto& q : RA.pairs) if (q.designed) {
        ++nd;
        zlo = std::min(zlo, q.zz_idle_kHz); zhi = std::max(zhi, q.zz_idle_kHz);
        flo = std::min(flo, q.coupler_f_GHz); fhi = std::max(fhi, q.coupler_f_GHz);
        gdev = std::max(gdev, std::abs(q.g_MHz - 1.0));
        CHECK(q.coupler_f_GHz > 3.5 && q.coupler_f_GHz < 4.3, "coupler parking %.3f", q.coupler_f_GHz);
        CHECK(std::abs(q.coupler_J_MHz) < 0.1, "exchange cancelled");
        CHECK(std::abs(q.zz_idle_kHz) < 25, "idle ZZ %.2f kHz", q.zz_idle_kHz);
    }
    std::printf("  Alpha-1: %d links, |g-1 MHz| max %.3f, couplers %.3f–%.3f GHz, ZZ %.2f to %.2f kHz, collisions %d\n",
                nd, gdev, flo, fhi, zlo, zhi, RA.n_collisions);
    CHECK(nd == 24 && RA.n_collisions == 0, "Alpha-1 still collision-free");
    CHECK(gdev < 0.05, "direct coupling realised at 1 MHz");
    const auto roundtrip = design_from_json(design_to_json(alpha1(3)));
    CHECK(roundtrip.tc_model && std::abs(roundtrip.tc_coupler_EC - 0.20) < 1e-12 && std::abs(roundtrip.coupler.g_qc_MHz - 40) < 1e-12,
          "three-transmon parameters survive design JSON round-trip");
    CHECK(!alpha1_v11(3).tc_model, "v1.1 pulse coupler retains its existing idle model");
    // Alpha-1 v1.1 and Beta-1 keep the 4 MHz direct coupling their v0.3 outputs were generated with (alpha1() is 1 MHz)
    for (const auto& D : {alpha1_v11(3), beta1(5)}) {
        const auto R = analyze(D);
        double glo = 1e99, ghi = -1e99; int n = 0;
        for (const auto& q : R.pairs) if (q.designed) { ++n; glo = std::min(glo, q.g_MHz); ghi = std::max(ghi, q.g_MHz); }
        std::printf("  %s: %d links, direct g %.3f-%.3f MHz\n", D.name.c_str(), n, glo, ghi);
        CHECK(n > 0 && std::abs(glo - 4.0) < 0.05 && std::abs(ghi - 4.0) < 0.05, "%s direct coupling is 4 MHz", D.name.c_str());
    }
}

static void test_zz_and_inverse_design() {
    std::puts("[pair physics] exact two-transmon ZZ vs 2nd-order perturbation theory; inverse design hits targets");
    for (double g : {0.003, 0.006, 0.012}) {
        GenSpec s; s.topology = "line"; s.rows = 1; s.cols = 2; s.g = g; s.f_hi = 5.4; s.f_lo = 4.8; s.stagger = 0;
        const auto D = generate(s);
        const auto R = analyze(D);
        const auto& p = R.pairs[0];
        std::printf("  g=%5.1f MHz: realised g %.3f MHz, ZZ exact %8.2f kHz, perturbative %8.2f kHz, t_CZ %.1f ns\n", g * 1e3, p.g_MHz, p.zz_kHz, p.zz_pert_kHz, p.t_cz_ns);
        CHECK(std::abs(p.g_MHz - g * 1e3) < 0.05, "inverse design coupling");
        CHECK(std::abs(p.zz_kHz - p.zz_pert_kHz) / std::abs(p.zz_pert_kHz) < 0.15, "ZZ exact vs perturbative");
        CHECK(std::abs(R.q[0].f01 - 5.4) < 1e-3 && std::abs(R.q[1].f01 - 4.8) < 1e-3, "inverse design f01 (%.4f, %.4f)", R.q[0].f01, R.q[1].f01);
        CHECK(std::abs(R.q[0].alpha + 0.22) < 2e-3, "inverse design alpha %.4f", R.q[0].alpha);
    }
    // ZZ scales as g^2
    GenSpec a; a.topology = "line"; a.rows = 1; a.cols = 2; a.g = 0.004; a.stagger = 0;
    GenSpec b = a; b.g = 0.008;
    const double r = analyze(generate(b)).pairs[0].zz_kHz / analyze(generate(a)).pairs[0].zz_kHz;
    std::printf("  ZZ(2g)/ZZ(g) = %.3f (expect ~4)\n", r);
    CHECK(std::abs(r - 4) < 0.2, "ZZ ~ g^2");
}

static ChipDesign small_chip(int rows, int cols) {
    GenSpec s; s.rows = rows; s.cols = cols; s.g = 0.012;
    return generate(s);
}

static void test_compiler() {
    std::puts("[compiler] routed + decomposed + scheduled circuits reproduce the logical state exactly");
    std::mt19937 rng(11);
    for (auto [rows, cols, nl] : std::vector<std::tuple<int, int, int>>{{2, 3, 6}, {3, 3, 5}, {3, 3, 9}, {1, 5, 5}}) {
        const auto D = small_chip(rows, cols);
        const auto R = analyze(D);
        const auto G = chip_graph(D, R);
        double worst = 0; int swaps = 0;
        for (int trial = 0; trial < 12; ++trial) {
            Circuit C; C.n = nl;
            for (int k = 0; k < 40; ++k) {
                const int t = int(rng() % 6), a = int(rng() % nl); int b = int(rng() % nl); while (b == a) b = int(rng() % nl);
                int c = int(rng() % nl); while (c == a || c == b) c = int(rng() % nl);
                if (t == 0) C.u(a, random_unitary(rng));
                else if (t == 1) C.cx(a, b);
                else if (t == 2) C.cp(a, b, 0.3 + k * 0.1);
                else if (t == 3) C.swap(a, b);
                else if (t == 4 && nl >= 3) C.gates.push_back({Op::CCX, {a, b, c}, {}, 0, -1, "ccx"});
                else C.cz(a, b);
            }
            C.measure_all();
            const auto ref = simulate_logical(C);
            const auto P = compile(C, G);
            swaps += P.n_swaps;
            const auto sim = sim_index(P);
            StateVector out(int(P.active.size()));
            std::mt19937_64 r2(1);
            execute(out, P, sim, NoiseModel{}, false, r2);
            // map logical basis index -> simulated basis index via the final layout
            cplx ov = 0;
            for (std::size_t x = 0; x < ref.dim(); ++x) {
                std::size_t y = 0;
                for (int l = 0; l < nl; ++l) if ((x >> l) & 1) y |= std::size_t(1) << sim[P.layout_final[l]];
                ov += std::conj(ref.amps()[x]) * out.amps()[y];
            }
            worst = std::max(worst, 1 - std::norm(ov));
        }
        std::printf("  %dx%d chip, %d logical qubits: worst infidelity %.2e over 12 random circuits (%d SWAPs inserted)\n", rows, cols, nl, worst, swaps);
        CHECK(worst < 1e-10, "compiled circuit infidelity %.3e", worst);
    }
}

static void test_qasm() {
    std::puts("[qasm] OpenQASM 2.0 reader");
    const char* src = R"(OPENQASM 2.0;
include "qelib1.inc";
qreg q[3]; creg c[3];
h q[0];          // comment
cx q[0],q[1];
cp(pi/2) q[1],q[2];
u3(pi/2, 0, pi) q[2];
rz(-pi/4 + 2*pi) q[0];
barrier q;
measure q -> c;
)";
    const auto C = parse_qasm(src);
    CHECK(C.n == 3 && C.nclbits == 3, "registers");
    int nm = 0; for (auto& g : C.gates) nm += g.op == Op::MEASURE;
    CHECK(nm == 3, "broadcast measure");
    const auto s = simulate_logical(C);
    // reference: built by hand
    Circuit R; R.n = 3; R.h(0); R.cx(0, 1); R.cp(1, 2, PI / 2); R.u(2, gates::U3(PI / 2, 0, PI)); R.u(0, gates::RZ(-PI / 4 + 2 * PI));
    const auto r = simulate_logical(R);
    CHECK(std::abs(std::norm(s.inner(r)) - 1) < 1e-12, "qasm semantics");
}

// Hand-built schedule: one gate followed by idle moments.
static Compiled single_qubit_program(Op op, const M2& u, int idle_moments, double idle_ns, double t1q) {
    Compiled P; P.n_phys = 1; P.active = {0}; P.layout_initial = P.layout_final = {0};
    Moment m; m.ops.push_back({op, {0}, u, 0, -1, "g"}); m.duration_ns = t1q; P.moments.push_back(m);
    for (int k = 0; k < idle_moments; ++k) { Moment e; e.duration_ns = idle_ns; P.moments.push_back(e); }
    return P;
}

static void test_decoherence() {
    std::puts("[noise] T1 / T2 decay, thermal equilibrium: density matrix exact, trajectories statistical");
    NoiseModel nm;
    nm.T1_ns = {40000}; nm.Tphi_ns = {60000}; nm.p_thermal = {0.012}; nm.P1_init = {0.012}; nm.ro01 = {0}; nm.ro10 = {0};
    nm.control = false; nm.zz = false;
    const double t1q = 25, idle = 1000; const int K = 60;
    // --- T1: X then idle
    {
        auto P = single_qubit_program(Op::X, gates::X(), K, idle, t1q);
        std::mt19937_64 rng(1);
        DensityMatrix rho(1); rho.set_product_thermal(nm.P1_init);
        const auto sim = sim_index(P);
        execute(rho, P, sim, nm, true, rng);
        const double t = t1q + K * idle;
        const double p_exact = nm.p_thermal[0] + (1 - nm.P1_init[0] - nm.p_thermal[0]) * std::exp(-t / nm.T1_ns[0]);
        double acc = 0; const int T = 4000;
        for (int k = 0; k < T; ++k) {
            StateVector s(1); if (std::uniform_real_distribution<double>(0, 1)(rng) < nm.P1_init[0]) s.set_basis(1);
            execute(s, P, sim, nm, true, rng); acc += s.prob1(0);
        }
        const double ptraj = acc / T, sem = std::sqrt(ptraj * (1 - ptraj) / T);
        std::printf("  T1:   P1(t=%.0f us) analytic %.5f | density %.5f | trajectories %.4f +- %.4f\n", t / 1e3, p_exact, rho.prob1(0), ptraj, sem);
        CHECK(std::abs(rho.prob1(0) - p_exact) < 1e-12, "density T1");
        CHECK(std::abs(ptraj - p_exact) < 4 * sem + 1e-3, "trajectory T1");
    }
    // --- T2 (Ramsey): SX then idle; coherence decays with 1/T2 = 1/(2 T1) + 1/Tphi
    {
        auto P = single_qubit_program(Op::SX, gates::SX(), K, idle, t1q);
        std::mt19937_64 rng(2);
        DensityMatrix rho(1); rho.set_product_thermal(nm.P1_init);
        execute(rho, P, sim_index(P), nm, true, rng);
        const double t = t1q + K * idle;
        const double T2 = 1 / (1 / (2 * nm.T1_ns[0]) + 1 / nm.Tphi_ns[0]);
        const double c_exact = 0.5 * (1 - 2 * nm.P1_init[0]) * std::exp(-t / T2);
        std::printf("  T2:   |rho01|(t=%.0f us) analytic %.6f | density %.6f   (T2 = %.1f us)\n", t / 1e3, c_exact, std::abs(rho.coherence(0)), T2 / 1e3);
        CHECK(std::abs(std::abs(rho.coherence(0)) - c_exact) < 1e-12, "density T2");
    }
    // --- long time: relaxes to the thermal population
    {
        auto P = single_qubit_program(Op::X, gates::X(), 50, 100000, t1q);
        std::mt19937_64 rng(3);
        DensityMatrix rho(1); rho.set_product_thermal(nm.P1_init);
        execute(rho, P, sim_index(P), nm, true, rng);
        std::printf("  equilibrium P1 %.5f (thermal %.5f)\n", rho.prob1(0), nm.p_thermal[0]);
        CHECK(std::abs(rho.prob1(0) - nm.p_thermal[0]) < 1e-9, "thermal equilibrium");
    }
}

static void test_exchange() {
    std::puts("[noise] resonant / detuned exchange: moment-by-moment propagators compose to the exact Rabi formula");
    for (double det_MHz : {0.0, 0.8, 3.0}) {
        NoiseModel nm;
        nm.T1_ns = {1e300, 1e300}; nm.Tphi_ns = {1e300, 1e300}; nm.p_thermal = {0, 0}; nm.P1_init = {0, 0}; nm.ro01 = {0, 0}; nm.ro10 = {0, 0};
        nm.T1 = nm.Tphi = nm.thermal = nm.zz = nm.control = false;
        const double g = 0.5e-3;   // GHz
        nm.exchange[{0, 1}] = {g, 5.0 + det_MHz * 1e-3, 5.0};
        Compiled P; P.n_phys = 2; P.active = {0, 1};
        Moment m0; m0.ops.push_back({Op::X, {0}, gates::X(), 0, -1, "x"}); m0.duration_ns = 25; P.moments.push_back(m0);
        std::mt19937 rng(5); std::uniform_real_distribution<double> U(10, 400);
        double t = 25;
        for (int k = 0; k < 40; ++k) { Moment e; e.duration_ns = U(rng); t += e.duration_ns; P.moments.push_back(e); }
        StateVector s(2); s.reset(); std::mt19937_64 r2(1);
        execute(s, P, sim_index(P), nm, true, r2);
        const double d = 0.5 * det_MHz * 1e-3, Om = std::sqrt(d * d + g * g);
        const double expect = (g * g / (Om * Om)) * std::pow(std::sin(2 * PI * Om * t), 2);
        DensityMatrix rho(2); execute(rho, P, sim_index(P), nm, true, r2);
        std::printf("  detuning %.1f MHz, g 0.5 MHz, t=%.0f ns: P(transfer) emulator %.6f | density %.6f | analytic %.6f\n", det_MHz, t, s.prob1(1), rho.prob1(1), expect);
        CHECK(std::abs(s.prob1(1) - expect) < 1e-9, "exchange vs Rabi formula");
        CHECK(std::abs(rho.prob1(1) - expect) < 1e-9, "density exchange vs Rabi formula");
    }
}

static void test_trajectories_vs_exact() {
    std::puts("[noise] full noise model: trajectory fidelity vs exact density matrix");
    auto D = small_chip(2, 3);
    D.Q_dielectric = 3e5;             // exaggerate errors so the comparison is sensitive
    D.err_2q_control = 0.01; D.err_1q_control = 0.002;
    const auto R = analyze(D);
    const auto G = chip_graph(D, R);
    auto nm = noise_model(D, R);
    for (auto& [k, v] : nm.zz_GHz) v *= 20;   // strong crosstalk
    for (const auto& C : {ghz(5), qft(4)}) {
        const auto P = compile(C, G);
        const double Fdm = run_density_fidelity(P, nm);
        RunOptions o; o.trajectories = 3000; o.shots_per_traj = 0;
        const auto r = run(P, nm, o);
        std::printf("  %-6s on %zu sim qubits, %d moments: density %.5f | trajectories %.5f +- %.5f\n", C.name.c_str(), P.active.size(), int(P.moments.size()), Fdm, r.fidelity, r.fidelity_sem);
        CHECK(std::abs(Fdm - r.fidelity) < 4 * r.fidelity_sem + 2e-3, "trajectory vs density fidelity");
    }
}

static void test_ghz_metric() {
    std::puts("[benchmark] experimental GHZ fidelity = max over relative phase of <GHZ_phi|rho|GHZ_phi>");
    auto D = small_chip(2, 2);
    D.Q_dielectric = 5e5;
    const auto R = analyze(D);
    auto nm = noise_model(D, R);
    for (auto& [k, v] : nm.zz_GHz) v *= 30;   // big coherent phase offset
    const auto P = compile(ghz(4), chip_graph(D, R));
    RunOptions o; o.trajectories = 4000;
    const auto g = run_ghz_fidelity(P, nm, {0, 1, 2, 3}, o);
    // exact reference from the density matrix
    const auto sim = sim_index(P);
    std::mt19937_64 rng(1);
    DensityMatrix rho(int(P.active.size()));
    std::vector<double> p1; for (int q : P.active) p1.push_back(nm.P1_init[q]);
    rho.set_product_thermal(p1);
    execute(rho, P, sim, nm, true, rng);
    std::size_t ones = 0; for (int l = 0; l < 4; ++l) ones |= std::size_t(1) << sim[P.layout_final[l]];
    double best = 0;
    for (int k = 0; k < 3600; ++k) {
        const double phi = 2 * PI * k / 3600;
        StateVector s(int(P.active.size())); auto& a = s.amps(); std::fill(a.begin(), a.end(), cplx(0));
        a[0] = 1 / std::sqrt(2.0); a[ones] = std::exp(cplx(0, phi)) / std::sqrt(2.0);
        best = std::max(best, rho.fidelity(s));
    }
    std::printf("  GHZ-4 with strong ZZ: trajectories %.4f | exact max_phi %.4f\n", g.fidelity, best);
    CHECK(std::abs(g.fidelity - best) < 0.01, "GHZ fidelity metric");
}

static void test_xeb() {
    std::puts("[benchmark] XEB estimator vs exact density-matrix XEB; XEB-vs-fidelity relation (reported)");
    auto D = small_chip(2, 3);
    D.Q_dielectric = 1e6;
    const auto R = analyze(D);
    const auto G = chip_graph(D, R);
    auto nm = noise_model(D, R);
    nm.readout = false;
    std::vector<std::pair<int, int>> edges;
    for (const auto& p : R.pairs) if (p.designed) edges.push_back({D.index_of(p.a), D.index_of(p.b)});
    CompileOptions co; co.layout = "trivial";
    // (a) estimator correctness: sampled linear XEB must converge to sum_x p_ideal(x) rho_xx computed exactly
    {
        const auto C = random_xeb(6, edges, 12, 42);
        const auto P = compile(C, G, co);
        CHECK(P.n_swaps == 0, "XEB circuits must be native to the coupler graph");
        const auto sim = sim_index(P);
        std::mt19937_64 rng(3);
        StateVector ideal(int(P.active.size())); execute(ideal, P, sim, nm, false, rng);
        DensityMatrix rho(int(P.active.size()));
        std::vector<double> p1; for (int q : P.active) p1.push_back(nm.P1_init[q]);
        rho.set_product_thermal(p1);
        execute(rho, P, sim, nm, true, rng);
        double s = 0; for (std::size_t x = 0; x < ideal.dim(); ++x) s += std::norm(ideal.amps()[x]) * rho.at(x, x).real();
        const double xeb_exact = double(ideal.dim()) * s - 1;
        RunOptions o; o.trajectories = 3000; o.shots_per_traj = 20; o.seed = 9;
        const auto r = run(P, nm, o);
        std::printf("  12-cycle circuit: XEB exact (density matrix) %.4f | sampled %.4f   [state fidelity %.4f]\n", xeb_exact, r.xeb, rho.fidelity(ideal));
        CHECK(std::abs(r.xeb - xeb_exact) < 0.03, "XEB estimator");
    }
    // (b) physics: how well does normalised XEB track fidelity on this noise model (average over circuits)
    for (int cycles : {6, 14, 20}) {
        double F = 0, X = 0; const int inst = 8;
        for (int seed = 0; seed < inst; ++seed) {
            const auto P = compile(random_xeb(6, edges, cycles, 100 + seed), G, co);
            RunOptions o; o.trajectories = 300; o.shots_per_traj = 40; o.seed = 77 + seed;
            const auto r = run(P, nm, o);
            F += r.fidelity / inst; X += r.xeb_norm / inst;
        }
        std::printf("  %2d cycles (avg of %d circuits): state fidelity %.4f   normalised XEB %.4f\n", cycles, inst, F, X);
    }
}

static void test_dynamic_circuits() {
    std::puts("[dynamic] mid-circuit measurement, reset, classical record");
    GenSpec s; s.topology = "line"; s.rows = 1; s.cols = 3; s.architecture = "tunable-coupler-cz";
    auto D = generate(s);
    D.reset_err = 0.05;
    const auto R = analyze(D); const auto G = chip_graph(D, R); auto nm = noise_model(D, R);
    const auto C = parse_qasm("OPENQASM 2.0; qreg q[2]; creg c[4]; x q[0]; measure q[0] -> c[0]; reset q[0]; measure q[0] -> c[1];"
                              " h q[1]; cx q[1],q[0]; measure q[1] -> c[2]; measure q[0] -> c[3];");
    const auto P = compile(C, G);
    CHECK(P.dynamic && P.n_measure == 4 && P.n_reset == 1, "dynamic compile");
    RunOptions o; o.trajectories = 2000; o.noisy = false;
    const auto r = run(P, nm, o);
    long good = 0; for (auto& [k, c] : r.counts) if (k == "0001" || k == "1101") good += c;
    std::printf("  noiseless: outcomes {0001, 1101} in %ld / %ld shots, split %ld / %ld\n", good, r.shots, r.counts.count("0001") ? r.counts.at("0001") : 0L, r.counts.count("1101") ? r.counts.at("1101") : 0L);
    CHECK(good == r.shots, "measure/reset/Bell semantics");
    // reset error statistics: only reset noise on; P(read 1 after reset of |1>) = reset_err
    auto nm2 = nm; nm2.only("reset");
    const auto P2 = compile(parse_qasm("OPENQASM 2.0; qreg q[1]; creg c[1]; x q[0]; reset q[0]; measure q[0] -> c[0];"), G);
    RunOptions o2; o2.trajectories = 20000;
    const auto r2 = run(P2, nm2, o2);
    const double p1 = double(r2.counts.count("1") ? r2.counts.at("1") : 0) / r2.shots, sem = std::sqrt(0.05 * 0.95 / r2.shots);
    std::printf("  reset error: measured %.4f, expected %.4f +- %.4f\n", p1, 0.05, sem);
    CHECK(std::abs(p1 - 0.05) < 4 * sem, "reset error rate");
}

static void test_surface_geometry() {
    std::puts("[qec] rotated surface code geometry: stabilisers commute, logicals anticommute, CZ schedule conflict-free");
    for (int d : {3, 5, 7}) {
        const auto S = rotated_surface_code(d);
        int bad = 0, nx = 0;
        for (const auto& a : S.stabs) { if (a.type == 'X') ++nx; for (const auto& b : S.stabs) if (a.type == 'X' && b.type == 'Z') {
            int c = 0; for (int x : a.support) for (int y : b.support) c += (x == y); bad += c % 2; } }
        int lz = 0, lx = 0, ov = 0;
        for (const auto& st : S.stabs) {
            int c = 0;
            for (int x : st.support) for (int y : (st.type == 'X' ? S.logical_z : S.logical_x)) c += (x == y);
            (st.type == 'X' ? lz : lx) += c % 2;
        }
        for (int x : S.logical_z) for (int y : S.logical_x) ov += (x == y);
        int conflicts = 0;
        for (int step = 0; step < 4; ++step) {
            std::vector<int> use(std::size_t(S.n_qubits()), 0);
            for (const auto& st : S.stabs) if (st.order[std::size_t(step)] >= 0) {
                conflicts += use[std::size_t(st.qubit)]++ > 0;
                conflicts += use[std::size_t(S.data[std::size_t(st.order[std::size_t(step)])].qubit)]++ > 0;
            }
        }
        std::printf("  d=%d: %d qubits (%zu data, %zu stabilisers), anticommuting stab pairs %d, logical violations %d/%d, Z_L.X_L overlap %d, schedule conflicts %d\n",
                    d, S.n_qubits(), S.data.size(), S.stabs.size(), bad, lz, lx, ov, conflicts);
        CHECK(S.n_qubits() == 2 * d * d - 1 && nx == (d * d - 1) / 2, "qubit / stabiliser counts");
        CHECK(bad == 0 && lz == 0 && lx == 0 && ov % 2 == 1 && conflicts == 0, "surface code algebra");
    }
}

static ChipDesign surface_chip(int d) {
    GenSpec s; s.topology = "surface"; s.distance = d; s.architecture = "tunable-coupler-cz"; s.f_hi = 5.9; s.f_lo = 5.2; s.g = 0.004;
    s.feedlines = 3; s.kappa_MHz = 4; s.chi_MHz = 4; s.purcell_filter = 100;
    auto D = generate(s);
    D.t_readout_ns = 500; D.active_reset = true; D.reset_err = 0.003; D.t_reset_ns = 200;
    return D;
}

static void test_qec_circuits() {
    std::puts("[qec] memory experiment: noiseless determinism, detector error model, circuit distance");
    {
        const auto D = surface_chip(3); const auto R = analyze(D); const auto nm = noise_model(D, R);
        const auto M = prepare_memory(D, R, nm, 3);
        const auto recs = run_records(M.prog, nm, 30, 5, false);
        int nonzero = 0;
        for (const auto& rc : recs) {
            for (const auto& det : M.exp.detectors) { int v = 0; for (int c : det) v ^= rc[std::size_t(c)]; nonzero += v; }
            int o = 0; for (int c : M.exp.observable) o ^= rc[std::size_t(c)]; nonzero += o;
        }
        std::printf("  d=3 R=3 noiseless statevector: %d detection events / logical flips over 30 shots (%.0f ns per round)\n", nonzero, M.prog.duration_ns / 3);
        CHECK(nonzero == 0, "noiseless memory experiment is deterministic");
        CHECK(M.dem.hyperedge_faults == 0 && M.dem.undetectable_logical == 0, "DEM is graphlike with no undetectable logicals");
        DetectorErrorModel U = M.dem; for (auto& e : U.edges) e.p = 0.01;
        MatchingDecoder dec(U);
        const auto faults = enumerate_faults(M.frame, M.exp);
        int wrong = 0; DecodeScratch ws;
        for (const auto& f : faults) wrong += dec.decode(f.dets, ws) != int(f.obs);
        std::printf("  d=3: %zu single faults, %d uncorrected by uniform-weight matching (circuit distance 3 needs 0)\n", faults.size(), wrong);
        CHECK(wrong == 0, "every single fault correctable at d=3");
    }
    {
        const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
        const auto M = prepare_memory(D, R, nm, 2);
        DetectorErrorModel U = M.dem; for (auto& e : U.edges) e.p = 0.01;
        MatchingDecoder dec(U);
        const auto faults = enumerate_faults(M.frame, M.exp);
        std::mt19937 rng(3); std::uniform_int_distribution<std::size_t> pick(0, faults.size() - 1);
        int wrong1 = 0, wrong2 = 0; DecodeScratch ws;
        for (const auto& f : faults) wrong1 += dec.decode(f.dets, ws) != int(f.obs);
        for (int k = 0; k < 20000; ++k) {
            const auto& f = faults[pick(rng)]; const auto& g = faults[pick(rng)];
            std::vector<int> dets;
            std::set_symmetric_difference(f.dets.begin(), f.dets.end(), g.dets.begin(), g.dets.end(), std::back_inserter(dets));
            wrong2 += dec.decode(dets, ws) != int(f.obs ^ g.obs);
        }
        std::printf("  d=5: %zu single faults (%d uncorrected), 20000 random fault pairs (%d uncorrected); hyperedges %d\n", faults.size(), wrong1, wrong2, M.dem.hyperedge_faults);
        CHECK(wrong1 == 0 && wrong2 == 0 && M.dem.undetectable_logical == 0, "every pair of faults correctable at d=5");
    }
}

static void test_frame_vs_statevector() {
    std::puts("[qec] Pauli-frame noise model vs exact statevector trajectories (amplitude damping only, exaggerated)");
    GenSpec s; s.topology = "surface"; s.distance = 3; s.architecture = "tunable-coupler-cz"; s.f_hi = 5.9; s.f_lo = 5.2; s.g = 0.004; s.Q = 3e5;
    auto D = generate(s); D.t_readout_ns = 500; D.active_reset = true; D.t_reset_ns = 200;
    const auto R = analyze(D); auto nm = noise_model(D, R); nm.only("T1");
    const auto M = prepare_memory(D, R, nm, 2);
    const auto fr = run_memory_frame(M, 200000, 5);
    // 1000 trajectories: P_L standard error ~0.005 (was 240 shots, +-0.012, which could not resolve a 2x model error).
    // The frame model Pauli-twirls amplitude damping, so a small systematic offset (~0.003 in detection rate) is allowed.
    const long nsv = 1000;
    const auto sv = run_memory_statevector(M, nm, nsv, 9);
    const double sem = std::sqrt(sv.detection_rate * (1 - sv.detection_rate) / (double(nsv) * double(M.exp.detectors.size())));
    const double sem_pl = std::hypot(sv.p_logical_sem, fr.p_logical_sem);
    std::printf("  detection rate: statevector %.4f +- %.4f | Pauli frame %.4f ; P_L statevector %.4f +- %.4f | frame %.4f +- %.4f\n",
                sv.detection_rate, sem, fr.detection_rate, sv.p_logical, sv.p_logical_sem, fr.p_logical, fr.p_logical_sem);
    CHECK(std::abs(sv.detection_rate - fr.detection_rate) < 3 * sem + 0.004, "frame model detection rate");
    CHECK(std::abs(sv.p_logical - fr.p_logical) < 3 * sem_pl + 0.003, "frame model logical error |%.4f - %.4f| vs %.4f", sv.p_logical, fr.p_logical,
          3 * sem_pl + 0.003);
}

static void test_eigensolver() {
    std::puts("[eigensolver] Householder + implicit QL vs cyclic Jacobi (random symmetric matrices)");
    std::mt19937 rng(41); std::normal_distribution<double> nd(0, 1);
    double worst_e = 0, worst_r = 0, worst_o = 0;
    for (int n : {1, 2, 3, 7, 16, 36, 48}) {
        std::vector<double> A(std::size_t(n) * n);
        for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) A[std::size_t(i) * n + j] = A[std::size_t(j) * n + i] = nd(rng);
        std::vector<double> V, W;
        const auto e1 = sym_eigen_tri(A, n, V); const auto e2 = sym_eigen(A, n, W);
        for (int i = 0; i < n; ++i) worst_e = std::max(worst_e, std::abs(e1[std::size_t(i)] - e2[std::size_t(i)]));
        for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
            double s = 0; for (int k = 0; k < n; ++k) s += A[std::size_t(i) * n + k] * V[std::size_t(k) * n + j];
            worst_r = std::max(worst_r, std::abs(s - e1[std::size_t(j)] * V[std::size_t(i) * n + j]));
        }
        for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
            double s = 0; for (int k = 0; k < n; ++k) s += V[std::size_t(k) * n + a] * V[std::size_t(k) * n + b];
            worst_o = std::max(worst_o, std::abs(s - (a == b ? 1.0 : 0.0)));
        }
    }
    std::printf("  max |eig diff| %.1e, residual %.1e, orthogonality %.1e\n", worst_e, worst_r, worst_o);
    CHECK(worst_e < 1e-11 && worst_r < 1e-11 && worst_o < 1e-12, "eigensolver accuracy");
}

static void test_pulse_cz() {
    std::puts("[pulse] tunable-coupler CZ: gauge continuity, idle evolution = ZZ, |11>-|20> gap vs perturbation theory, calibration");
    // smooth sign gauge of the charge matrix elements across a flux sweep
    {
        const auto T = FluxTransmon::from_target(5.99, -0.22);
        double jump = 0;
        auto prev = element_spectrum(T, 0.0, 4);
        for (int k = 1; k <= 160; ++k) {
            const auto cur = element_spectrum(T, 0.002 * k, 4);
            for (std::size_t i = 0; i < cur.N.size(); ++i) jump = std::max(jump, std::abs(cur.N[i] - prev.N[i]));
            prev = cur;
        }
        std::printf("  charge matrix elements over a 0..0.32 Phi0 sweep: max step change %.4f (no sign flips)\n", jump);
        CHECK(jump < 0.02, "gauge discontinuity %.3f", jump);
    }
    CouplerElement ce; ce.physical = true;
    double g12 = 0, gap0 = 0;
    const auto S = design_pair_system(5.99, -0.22, 5.29, -0.22, ce, &g12, &gap0);
    std::printf("  pair 5.99/5.29 GHz, g_qc %.0f MHz: designed g12 %.2f MHz, residual parked |11>-|20> gap %.4f MHz, ZZ at park %+.2f kHz\n",
                ce.g_qc_MHz, g12 * 1e3, gap0 * 1e3, S.zz(S.fluxc_idle) * 1e6);
    CHECK(gap0 < 2e-5, "parked residual exchange not nulled: %.3e GHz", gap0);
    CHECK(std::abs(S.zz(S.fluxc_idle)) < 1e-5, "ZZ at park above 10 kHz");
    // idle evolution reproduces the static ZZ phase exactly, with no leakage
    {
        CZPulse P; P.flux1_int = S.flux1_idle; P.fluxc_on = S.fluxc_idle; P.t_rise = 5; P.t_flat = 40;
        const auto r = simulate_cz(S, P);
        double ph = r.cphase; if (ph > PI) ph -= 2 * PI;
        const double expect = -2 * PI * S.zz(S.fluxc_idle) * P.duration();   // e^{-i 2 pi E t}: conditional phase -2 pi ZZ t
        std::printf("  idle %.0f ns: leakage %.1e, conditional phase %.3e rad vs -2 pi ZZ t = %.3e rad\n", P.duration(), r.leakage, ph, expect);
        CHECK(r.leakage < 1e-10, "idle leakage");
        CHECK(std::abs(ph - expect) < 2e-6, "idle conditional phase vs static ZZ");
    }
    // avoided crossing with the coupler on vs second-order perturbation theory: gap = 2 sqrt2 |g12 + g1c g2c / (f2 - fc)|
    {
        const double xc = S.c.flux_for_f01(6.1);
        const auto [x1, gap] = cz_avoided_crossing(S, xc);
        const auto s1 = element_spectrum(S.q1, x1, 2), sc = element_spectrum(S.c, xc, 2), s2 = element_spectrum(S.q2, 0.0, 2);
        const double g1c = S.G1c * s1.n(0, 1) * sc.n(0, 1), g2c = S.G2c * s2.n(0, 1) * sc.n(0, 1), g12e = S.G12 * s1.n(0, 1) * s2.n(0, 1);
        const double fc = S.c.f01(xc), f2 = S.q2.f01(0.0);
        const double pert = 2 * std::sqrt(2.0) * std::abs(g12e + g1c * g2c / (f2 - fc));
        // the neglected next order is O((g/Delta)^2) relative; allow 1.5x the larger of the two dispersive ratios (was a flat 20 %)
        const double f1 = S.q1.f01(x1), nlo = std::max(std::pow(g1c / (f1 - fc), 2), std::pow(g2c / (f2 - fc), 2));
        std::printf("  coupler on at %.2f GHz: |11>-|20> gap %.2f MHz, perturbative %.2f MHz (%+.1f%%; next order ~%.1f%%)\n", fc, gap * 1e3, pert * 1e3,
                    100 * (gap / pert - 1), 100 * nlo);
        CHECK(std::abs(gap - pert) < 1.5 * nlo * pert, "gap vs perturbation theory");
    }
    // calibration of the 3 knobs
    const auto [P, R] = optimize_cz(S, S.c.flux_for_f01(ce.f_on_GHz), ce.t_rise_ns, CZModel::dt_ns, CZModel::max_eval, CZModel::leak_weight, CZModel::leak_limit, CZModel::coh_limit);
    const auto Rf = simulate_cz(S, P, 0.05);
    std::printf("  calibrated CZ: %.1f ns, 1-F %.2e, leakage %.2e, phase error %+.1e rad; dt 0.1 -> 0.05 ns changes F by %.1e\n", R.duration_ns,
                1 - R.fidelity, R.leakage, R.cphase - PI, std::abs(Rf.fidelity - R.fidelity));
    CHECK(1 - R.fidelity < 3e-4, "CZ coherent error %.2e", 1 - R.fidelity);
    CHECK(R.leakage < 2e-4, "CZ leakage %.2e", R.leakage);
    CHECK(std::abs(R.cphase - PI) < 5e-3, "CZ conditional phase");
    CHECK(R.duration_ns > 30 && R.duration_ns < 60, "CZ duration %.1f", R.duration_ns);
    CHECK(std::abs(Rf.fidelity - R.fidelity) < 2e-6, "time-step convergence");
    {   // leakage fallback on the two pair classes with the most leakage under the plain 1 - F calibration:
        //   5.81/5.29 GHz sits on a leaky short-flat-top branch (2.3e-4 > the 2e-4 limit): the repeat must move it to the
        //     low-leakage branch, with 1 - F no worse and within 5e-4;
        //   5.87/5.29 GHz leaks 1.2e-4, within the limit: the fallback must leave its plain calibration untouched.
        for (double fl : {5.81, 5.87}) {
            const auto Sw = design_pair_system(fl, -0.22, 5.29, -0.22, ce);
            const double xw = Sw.c.flux_for_f01(ce.f_on_GHz);
            const auto plain = optimize_cz(Sw, xw, ce.t_rise_ns, CZModel::dt_ns, CZModel::max_eval);
            const auto cal = optimize_cz(Sw, xw, ce.t_rise_ns, CZModel::dt_ns, CZModel::max_eval, CZModel::leak_weight, CZModel::leak_limit, CZModel::coh_limit);
            std::printf("  pair %.2f/5.29 GHz: plain calibration 1-F %.2e, leakage %.2e (%.1f ns); with the leakage fallback 1-F %.2e, leakage %.2e (%.1f ns)\n",
                        fl, 1 - plain.second.fidelity, plain.second.leakage, plain.second.duration_ns, 1 - cal.second.fidelity, cal.second.leakage, cal.second.duration_ns);
            if (fl < 5.84) {
                CHECK(plain.second.leakage > CZModel::leak_limit, "5.81/5.29 plain calibration no longer above the limit (%.2e): revisit the fallback", plain.second.leakage);
                CHECK(cal.second.leakage <= CZModel::leak_limit && 1 - cal.second.fidelity <= 1 - plain.second.fidelity && 1 - cal.second.fidelity <= CZModel::coh_limit,
                      "5.81/5.29 fallback: leakage %.2e, 1-F %.2e (plain %.2e)", cal.second.leakage, 1 - cal.second.fidelity, 1 - plain.second.fidelity);
            } else {
                CHECK(plain.second.leakage <= CZModel::leak_limit, "5.87/5.29 plain leakage %.2e", plain.second.leakage);
                CHECK(cal.second.fidelity == plain.second.fidelity && cal.first.t_flat == plain.first.t_flat, "5.87/5.29 within the limit must keep its plain calibration");
            }
        }
    }
    // level-truncation convergence: the calibrated pulse re-simulated with one more coupler / qubit level
    // (Lc = 3 was not converged: it left ~4e-3 rad of conditional-phase error, hence the default Lc = 4)
    {
        CZSystem Tc = S; Tc.Lc = S.Lc + 1;
        CZSystem Tq = S; Tq.L1 = S.L1 + 1; Tq.L2 = S.L2 + 1;
        const auto rc = simulate_cz(Tc, P), rq = simulate_cz(Tq, P);
        std::printf("  truncation L%d/%d/%d: Lc+1 changes F by %.1e, phase by %+.1e rad; L1,L2+1 changes F by %.1e, phase by %+.1e rad\n",
                    S.L1, S.Lc, S.L2, rc.fidelity - R.fidelity, rc.cphase - R.cphase, rq.fidelity - R.fidelity, rq.cphase - R.cphase);
        CHECK(S.Lc >= 4, "default coupler truncation Lc = %d", S.Lc);
        CHECK(std::abs(rc.fidelity - R.fidelity) < 2e-6 && std::abs(rc.cphase - R.cphase) < 5e-4, "coupler-level truncation not converged");
        CHECK(std::abs(rq.fidelity - R.fidelity) < 2e-6 && std::abs(rq.cphase - R.cphase) < 5e-4, "qubit-level truncation not converged");
    }
}

static void test_flux_predistortion() {
    std::puts("[flux predistortion] line response vs closed forms, predistortion, the CZ on a given drive, pulse history (fluxline.hpp)");
    // (a) partial fractions of a cascade with a low-pass against a step-by-step integration of the sections in sequence
    {
        FluxLine L; L.sections = {{0.02, 30}, {-0.01, 400}}; L.rise_ns = 1.0;
        const auto P = L.parallel();
        double dc = P.c0;
        for (double r : P.r) dc += r;
        const double h = 5e-3, pl = std::log(9.0) / L.rise_ns;
        double wl = 0, w1 = 0, w2 = 0, worst = 0;
        for (int n = 0; n < 400000; ++n) {              // 2 us in 5 ps steps: low-pass, then each section on the output before it
            wl += (1 - wl) * -std::expm1(-pl * h);
            const double y1 = wl + 0.02 * (wl - w1); w1 += (wl - w1) * -std::expm1(-h / 30.0);
            const double y2 = y1 - 0.01 * (y1 - w2); w2 += (y1 - w2) * -std::expm1(-h / 400.0);
            if (n % 4000 == 0) worst = std::max(worst, std::abs(y2 - L.step((n + 1) * h)));
        }
        // a section followed by its analytic inverse (-a / (1 + a), (1 + a) tau) is the identity
        FluxLine I; I.sections = {{0.03, 50}, {-0.03 / 1.03, 1.03 * 50}};
        double dev = 0;
        for (double t : {0.0, 1.0, 10.0, 50.0, 200.0, 5000.0}) dev = std::max(dev, std::abs(I.step(t) - 1));
        std::printf("  two sections and a low-pass: DC gain - 1 = %.1e, step response vs sequential integration %.1e; section x inverse: |step - 1| < %.1e\n", dc - 1, worst, dev + 1e-16);
        CHECK(std::abs(dc - 1) < 1e-12, "DC gain %.15f", dc);
        CHECK(worst < 5e-6, "cascade step response off by %.2e", worst);
        CHECK(dev < 1e-12, "section followed by its inverse deviates by %.2e", dev);
        bool threw = false;
        try { FluxLine B; B.sections = {{0.01, 20}, {0.02, 20}}; (void)B.parallel(); } catch (const std::invalid_argument&) { threw = true; }
        CHECK(threw, "two sections with one time constant must be refused");
    }
    // (b) the running filter: integral of the step response in one piece and in uneven pieces vs the closed form
    {
        FluxLine L; L.sections = {{-0.04, 80}};
        const double T = 300, exact = T - 0.04 * 80 * (1 - std::exp(-T / 80));
        FluxLineFilter one(L), many(L);
        const double i1 = one.advance(1.0, T);
        double i2 = 0;
        for (double h : {0.3, 11.0, 0.05, 97.65, 41.0, 150.0}) i2 += many.advance(1.0, h);
        std::printf("  integral of a -4 %% / 80 ns step response over 300 ns: closed form %.9f, one step %+.1e, six steps %+.1e\n", exact, i1 - exact, i2 - exact);
        CHECK(std::abs(i1 - exact) < 1e-10 && std::abs(i2 - exact) < 1e-10, "filter integral %.3e / %.3e", i1 - exact, i2 - exact);
        CHECK(std::abs(one.value(1.0) - L.step(T)) < 1e-12 && std::abs(many.value(1.0) - L.step(T)) < 1e-12, "filter state after 300 ns");
    }
    // (c) pulses through a line: area (unit DC gain), superposition and the idle shortcut, delay
    {
        FluxChannel ch; ch.line.sections = {{0.02, 50}};
        const FluxAwg awg{};
        std::vector<double> e;
        for (int k = 0; k <= 2400; ++k) e.push_back(k * 1.0);
        const FluxPulse p1{10.0, 1.0, 7, 26}, p2{60.0, -0.7, 7, 21};
        const auto y1 = flux_line_output(ch, awg, {p1}, e), y2 = flux_line_output(ch, awg, {p2}, e), y12 = flux_line_output(ch, awg, {p1, p2}, e);
        double area = 0, sup = 0;
        for (std::size_t i = 0; i < y1.size(); ++i) { area += y1[i]; sup = std::max(sup, std::abs(y12[i] - y1[i] - y2[i])); }
        FluxChannel late = ch; late.line.delay_ns = 0.37;
        std::vector<double> es = e;
        for (auto& t : es) t += 0.37;
        const auto yd = flux_line_output(late, awg, {p1}, es);
        double dd = 0;
        for (std::size_t i = 0; i < y1.size(); ++i) dd = std::max(dd, std::abs(yd[i] - y1[i]));
        std::printf("  pulse on a +2 %% / 50 ns line: delivered area %.10f ns (programmed %.1f), flat top %.5f, 20 ns after the pulse %+.5f; two pulses vs sum %.1e; delayed line %.1e\n",
                    area, 26.0 + 7.0, y1[30], y1[70], sup, dd);
        CHECK(std::abs(area - 33.0) < 1e-9, "area through the line %.12f", area);
        CHECK(y1[30] > 1.005 && y1[30] < 1.02 && y1[70] < -0.002 && y1[70] > -0.02, "overshoot on the flat top and undershoot after the pulse: %.5f, %.5f", y1[30], y1[70]);
        CHECK(sup < 1e-13, "superposition violated by %.2e", sup);
        CHECK(dd < 1e-12, "delay is not a pure shift: %.2e", dd);
        bool threw = false;
        try { (void)flux_line_output(ch, awg, {p1, FluxPulse{30.0, 1.0, 7, 26}}, e); } catch (const std::invalid_argument&) { threw = true; }
        CHECK(threw, "overlapping pulses must be refused");
    }
    // (d) predistortion at 1 GS/s: exact for one section; two sections; a 10 % amplitude misfit leaves 10 % of the tail; DAC
    {
        FluxAwg awg; awg.sample_ns = 1.0;
        std::vector<double> e;
        for (int k = 0; k <= 600; ++k) e.push_back(k * 1.0);
        const std::vector<FluxPulse> train{{10.0, 0.2, 7, 26}};
        const auto ideal = flux_line_output(FluxChannel{}, awg, train, e);
        auto worst = [&](const FluxChannel& c) { const auto y = flux_line_output(c, awg, train, e); double w = 0; for (std::size_t i = 0; i < y.size(); ++i) w = std::max(w, std::abs(y[i] - ideal[i])); return w; };
        FluxChannel one; one.line.sections = {{0.02, 300}}; one.correction = one.line.sections;
        FluxChannel two; two.line.sections = {{-0.03, 20}, {0.02, 300}}; two.correction = two.line.sections;
        FluxChannel raw = one; raw.correction.clear();
        FluxChannel off = one; off.correction[0].a *= 0.9;
        const double w1 = worst(one), w2 = worst(two), wr = worst(raw), wo = worst(off);
        std::printf("  predistortion, 1 GS/s, worst sample average vs the programme (step 0.2): one section %.1e, two sections %.1e, none %.1e, amplitude fitted 10 %% low %.1e\n", w1, w2, wr, wo);
        CHECK(w1 < 1e-14, "exact single-section predistortion leaves %.2e", w1);
        CHECK(w2 < 2e-5 * 0.2, "two-section predistortion leaves %.2e", w2);
        CHECK(wo > 0.07 * wr && wo < 0.13 * wr, "10 %% amplitude misfit leaves %.2e of %.2e", wo, wr);
        FluxAwg dac = awg; dac.bits = 8; dac.full_scale = 1.0;
        const auto yq = flux_line_output(FluxChannel{}, dac, train, e);
        double grid = 0, err = 0;
        for (std::size_t i = 0; i < yq.size(); ++i) { grid = std::max(grid, std::abs(yq[i] * 256 - std::round(yq[i] * 256))); err = std::max(err, std::abs(yq[i] - ideal[i])); }
        CHECK(grid < 1e-9 && err <= 0.5 / 256 + 1e-12 && err > 1e-4, "8-bit DAC: off the code grid by %.1e, error %.2e", grid, err);
    }
    // (e) the CZ on a drive. The calibrated 5.99/5.29 GHz pair of the committed CZ cache (model version 4): the checks
    // compare simulations of this pulse with one another, so they do not need it to stay the optimum.
    CouplerElement ce; ce.physical = true;
    CZCalibration cal; cal.f_mover = 5.99; cal.f_target = 5.29; cal.g12_MHz = 9.80913517582;
    const CZSystem S = cz_system_of(cal, -0.22, -0.22, ce);
    CZPulse P; P.flux1_int = 0.177195160734; P.fluxc_on = 0.323639047416; P.t_rise = 7; P.t_flat = 26.1037246895;
    const auto r0 = simulate_cz(S, P, CZModel::dt_ns);
    {
        const auto rd = simulate_cz_drive(S, cz_ideal_drive(S, P));
        FluxSetup F;
        const auto rg = simulate_cz_drive(S, cz_gate_drive(S, P, F, cz_nominal_command(S, P)));
        std::printf("  simulate_cz 1-F %.4e, leakage %.2e; the same steps as a drive: dF %.1e, dphase %.1e rad; line model with ideal lines (%zu steps): dF %.1e\n", 1 - r0.fidelity, r0.leakage,
                    std::abs(rd.fidelity - r0.fidelity), std::abs(rd.cphase - r0.cphase), cz_gate_edges(P, F).size() - 1, std::abs(rg.fidelity - r0.fidelity));
        CHECK(1 - r0.fidelity < 1e-3 && r0.leakage < 1e-3, "the reference pulse is no longer a CZ: 1-F %.2e", 1 - r0.fidelity);
        CHECK(std::abs(rd.fidelity - r0.fidelity) < 1e-13 && std::abs(rd.leakage - r0.leakage) < 1e-13 && std::abs(rd.cphase - r0.cphase) < 1e-9, "ideal drive differs from simulate_cz");
        CHECK(std::abs(rg.fidelity - r0.fidelity) < 3e-6, "ideal lines through the line model: dF %.2e", rg.fidelity - r0.fidelity);
        CHECK(std::abs(cz_fidelity_in_frame(rg, cz_frame(rg)) - rg.fidelity) < 1e-13, "fidelity in the gate's own frame");
    }
    // (f) a tail far slower than the gate only rescales the pulse, and the amplitude calibration removes it
    {
        FluxSetup F, I; F.pad_ns = 0; I.pad_ns = 0;
        F.mover.line.sections = {{0.01, 1e9}}; F.coupler.line.sections = {{0.01, 1e9}};
        CZCommand up = cz_nominal_command(S, P); up.amp_mover *= 1.01; up.amp_coupler *= 1.01;
        const auto slow = simulate_cz_drive(S, cz_gate_drive(S, P, F, cz_nominal_command(S, P))), scaled = simulate_cz_drive(S, cz_gate_drive(S, P, I, up));
        const auto fixed = simulate_cz_drive(S, cz_gate_drive(S, P, F, cz_matched_command(S, P, F))), ref = simulate_cz_drive(S, cz_gate_drive(S, P, I, cz_nominal_command(S, P)));
        const double sc = flux_amplitude_scale(F.mover, F.awg, P.t_rise, P.t_flat);
        std::printf("  +1 %% tail of 1 s: 1-F %.3e as programmed (pulse scaled by 1.01 on ideal lines: %.3e); amplitude scale %.6f, then 1-F %.4e (ideal lines %.4e)\n",
                    1 - slow.fidelity, 1 - scaled.fidelity, sc, 1 - fixed.fidelity, 1 - ref.fidelity);
        CHECK(1 - slow.fidelity > 10 * (1 - ref.fidelity), "a 1 %% amplitude error must show: %.2e", 1 - slow.fidelity);
        CHECK(std::abs(slow.fidelity - scaled.fidelity) < 1e-7, "slow tail vs scaled pulse: %.3e", slow.fidelity - scaled.fidelity);
        CHECK(std::abs(sc - 1 / 1.01) < 1e-5, "amplitude scale %.7f", sc);
        CHECK(std::abs(fixed.fidelity - ref.fidelity) < 1e-7, "amplitude calibration leaves %.2e", fixed.fidelity - ref.fidelity);
    }
    // (g) history: the same gate right after another pulse on a +0.3 % / 300 ns line. The flux offset against an
    // independent quadrature of the tail; the shift of the mover's phase against the frequency shift of the bare transmon
    {
        FluxSetup F; F.pad_ns = 0;
        F.mover.line.sections = {{0.003, 300}}; F.coupler.line.sections = {{0.003, 300}};
        const CZCommand cmd = cz_matched_command(S, P, F);
        const double T = P.duration(), t2 = std::ceil(T / 0.05) * 0.05;
        const auto Wa = cz_gate_drive(S, P, F, cmd);
        const auto Wh = cz_train_drive(S, P, F, t2, {{0.0, cmd.amp_mover, P.t_rise, P.t_flat}, {t2, cmd.amp_mover, P.t_rise, P.t_flat}}, {{t2, cmd.amp_coupler, P.t_rise, P.t_flat}});
        double off = 0, quad = 0, dur = 0, phase_pred = 0;
        for (std::size_t s = 0; s < Wa.h.size(); ++s) { off += (Wh.f1[s] - Wa.f1[s]) * Wa.h[s]; dur += Wa.h[s]; phase_pred -= 2 * PI * (S.q1.f01(Wh.f1[s]) - S.q1.f01(Wa.f1[s])) * Wa.h[s]; }
        off /= dur;
        // after a pulse x(t) that has ended, a section's output is -a times its low-pass state: -a / tau * integral of x(s) exp(-(t - s) / tau) ds
        const int nq = 4000;
        for (int k = 0; k < nq; ++k) {
            const double sk = (k + 0.5) * T / nq, x = cmd.amp_mover * cz_pulse_shape(sk, P.t_rise, P.t_flat);
            quad += -0.003 / 300 * x * (T / nq) * 300 * (std::exp(-(t2 - sk) / 300) - std::exp(-(t2 + dur - sk) / 300)) / dur;      // mean over the second gate
        }
        const auto ra = simulate_cz_drive(S, Wa), rh = simulate_cz_drive(S, Wh);
        const CZFrame fa = cz_frame(ra), fh = cz_frame(rh);
        const double fixed = (1 - cz_fidelity_in_frame(rh, fa)) - (1 - ra.fidelity), free = (1 - rh.fidelity) - (1 - ra.fidelity);
        const double dth = std::remainder(fh.th_mover - fa.th_mover, 2 * PI);
        std::printf("  second of two pulses on a +0.3 %% / 300 ns line: mean mover flux offset %+.3e Phi0 (quadrature %+.3e), mover phase %+.4f rad (bare transmon %+.4f),\n"
                    "    added error %.2e with the first gate's virtual Z, %.2e with its own\n", off, quad, dth, phase_pred, fixed, free);
        CHECK(std::abs(off - quad) < 2e-3 * std::abs(quad), "history offset %.4e vs quadrature %.4e", off, quad);
        CHECK(off < 0 && std::abs(off) > 1e-4 * cmd.amp_mover && std::abs(off) < 3e-3 * cmd.amp_mover, "offset %.3e out of range", off);
        CHECK(std::abs(dth - phase_pred) < 0.1 * std::abs(phase_pred), "mover phase shift %.4f vs %.4f", dth, phase_pred);
        CHECK(fixed > 3 * free && free > 0 && fixed > 1e-5, "fixed-frame error %.2e should exceed the free-frame error %.2e", fixed, free);
    }
    // (h) response to constant flux offsets: against the curvature recipe of calibrate_cz_pair (simulate_cz with the
    // interaction flux moved), a direct simulation with both lines offset, and the bare transmon's phase
    {
        const CZDrive W = cz_ideal_drive(S, P);
        const auto R = cz_offset_response(S, W);
        const double hc = 2e-4, e0 = 1 - r0.fidelity;
        auto inf = [&](double d1) { CZPulse q = P; q.flux1_int += d1; return 1 - simulate_cz(S, q, CZModel::dt_ns).fidelity; };
        const double c1 = (inf(hc) - 2 * e0 + inf(-hc)) / (hc * hc);
        const double dm = 3e-5, dc = -5e-5;
        CZDrive V = W;
        for (auto& f : V.f1) f += dm;
        for (auto& f : V.fc) f += dc;
        const auto rw = simulate_cz_drive(S, W), rv = simulate_cz_drive(S, V);
        const double dfree = rw.fidelity - rv.fidelity, dfixed = rw.fidelity - cz_fidelity_in_frame(rv, cz_frame(rw));
        double bare = 0;
        for (std::size_t s = 0; s < W.h.size(); ++s) bare -= 2 * PI * (S.q1.f01(W.f1[s] + 1e-5) - S.q1.f01(W.f1[s] - 1e-5)) / 2e-5 * W.h[s];
        std::printf("  offset response: 1-F per Phi0^2 on the mover line %.3e free (curvature recipe %.3e), %.3e fixed; mover phase %.0f rad/Phi0 (bare transmon %.0f)\n"
                    "    offsets %+.0e / %+.0e Phi0: added %.4e free (predicted %.4e), %.4e fixed (predicted %.4e)\n", R.free_mm, c1 / 2, R.fixed_mm, R.phase_mover, bare,
                    dm, dc, dfree, R.added_free(dm, dc), dfixed, R.added_fixed(dm, dc));
        CHECK(std::abs(R.free_mm - c1 / 2) < 0.02 * c1 / 2, "free response %.4e vs half the curvature %.4e", R.free_mm, c1 / 2);
        CHECK(std::abs(R.added_free(dm, dc) - dfree) < 0.01 * dfree && std::abs(R.added_fixed(dm, dc) - dfixed) < 0.01 * dfixed, "response vs direct simulation: free %.4e / %.4e, fixed %.4e / %.4e",
              R.added_free(dm, dc), dfree, R.added_fixed(dm, dc), dfixed);
        CHECK(std::abs(R.phase_mover - bare) < 0.1 * std::abs(bare), "mover phase per flux %.1f vs bare transmon %.1f", R.phase_mover, bare);
        CHECK(R.fixed_mm > 5 * R.free_mm, "fixed virtual Z should cost several times more: %.3e vs %.3e", R.fixed_mm, R.free_mm);
    }
    // (i) CZ start times of a compiled program: three time slices, the second without a CZ
    {
        auto cz = [](int a, int b) { Gate g; g.op = Op::CZ; g.q = {a, b}; g.name = "cz"; return g; };
        Gate rz; rz.op = Op::RZ; rz.q = {2}; rz.theta = 0.3; rz.name = "rz";
        Compiled prog;
        Moment m1; m1.ops = {cz(0, 1)}; m1.duration_ns = 40.0;
        Moment m2; m2.ops = {rz}; m2.duration_ns = 0.4;
        Moment m3; m3.ops = {cz(2, 1), cz(0, 3)}; m3.duration_ns = 44.5;
        prog.moments = {m1, m2, m3};
        const auto st = cz_starts(prog);
        CHECK(st.size() == 3 && st[0].t_ns == 0.0 && st[0].a == 0 && st[0].b == 1 && std::abs(st[1].t_ns - 40.4) < 1e-12 && st[1].a == 1 && st[1].b == 2 &&
              std::abs(st[2].t_ns - 40.4) < 1e-12 && st[2].a == 0 && st[2].b == 3, "CZ start times of a three-slice program");
    }
}

static void test_leakage_frame() {
    std::puts("[leakage] frame model: inert when off, Markov steady state, leakage-removing reset, DQLR");
    const auto D = surface_chip(3); const auto R = analyze(D);
    // (a) leakage enabled with zero rates is bit-identical to no leakage
    {
        auto nm0 = noise_model(D, R); nm0.leakage = false;
        auto nm1 = noise_model(D, R); nm1.leakage = true; nm1.leak_1q = 0; nm1.leak_cz.clear();
        const auto M0 = prepare_memory(D, R, nm0, 4), M1 = prepare_memory(D, R, nm1, 4);
        const auto r0 = run_memory_frame(M0, 20000, 7), r1 = run_memory_frame(M1, 20000, 7);
        CHECK(r0.logical_errors == r1.logical_errors && r0.detection_rate == r1.detection_rate, "zero-rate leakage changed results");
    }
    // (b) single-qubit-gate leakage + seepage only: time-averaged leaked fraction vs the two-state Markov solution
    {
        auto nm = noise_model(D, R); nm.only("leakage"); nm.leak_1q = 2e-3; nm.leak_transport = 0; nm.leak_cz.clear();
        const auto M = prepare_memory(D, R, nm, 25);
        const auto r = run_memory_frame(M, 20000, 11);
        const auto& F = M.frame;
        double pred_d = 0, pred_m = 0; int nd = 0, nmq = 0;
        for (int q = 0; q < F.n; ++q) {
            int gates = 0;
            for (const auto& fm : F.moments) for (const auto& o : fm.ops) if ((o.op == Op::SX || o.op == Op::X) && o.a == q) ++gates;
            const double lam = gates * nm.leak_1q / F.duration_ns, gam = F.seep_rate[std::size_t(q)], k = lam + gam, T = F.duration_ns;
            const double avg = lam / k * (1 - (1 - std::exp(-k * T)) / (k * T));
            if (M.is_data[std::size_t(q)]) { pred_d += avg; ++nd; } else { pred_m += avg; ++nmq; }
        }
        pred_d /= nd; pred_m /= nmq;
        std::printf("  gate leakage 2e-3 + seepage 2/T1, 25 rounds: leaked fraction data %.4f (Markov %.4f), measure %.4f (Markov %.4f)\n",
                    r.leak_frac_data, pred_d, r.leak_frac_meas, pred_m);
        CHECK(std::abs(r.leak_frac_data - pred_d) < 0.05 * pred_d, "data leakage vs Markov");
        CHECK(std::abs(r.leak_frac_meas - pred_m) < 0.05 * pred_m, "measure leakage vs Markov");
    }
    // (c) CZ leakage of the measure qubits: a leakage-removing reset clears it every round; (d) DQLR clears data leakage
    {
        auto base = noise_model(D, R); base.leak_1q = 0; base.leak_transport = 0.2;
        for (const auto& p : R.pairs) if (p.designed) {
            const int a = D.index_of(p.a), b = D.index_of(p.b);
            const int mover = D.qubits[std::size_t(a)].role == "data" ? b : a;
            base.leak_cz[{std::min(a, b), std::max(a, b)}] = {mover, 2e-3};
        }
        auto run = [&](bool lrr, bool dqlr) {
            auto nm = base; nm.reset_removes_leakage = lrr; nm.dqlr = dqlr; nm.dqlr_eff = 0.98; nm.dqlr_err = 0;
            return run_memory_frame(prepare_memory(D, R, nm, 15), 20000, 13);
        };
        const auto none = run(false, false), lrr = run(true, false), both = run(true, true);
        std::printf("  CZ leakage 2e-3 (15 rounds): leaked measure fraction %.1e -> %.1e with leakage-removing reset (%.1e with DQLR too);"
                    " data %.1e -> %.1e with DQLR; detection %.4f / %.4f / %.4f\n",
                    none.leak_frac_meas, lrr.leak_frac_meas, both.leak_frac_meas, lrr.leak_frac_data, both.leak_frac_data, none.detection_rate,
                    lrr.detection_rate, both.detection_rate);
        // observed ratios: 0.19 (LRR, measure), 0.29 (DQLR, data), 0.63 (detection); bounds leave ~30 % margin
        CHECK(lrr.leak_frac_meas < 0.25 * none.leak_frac_meas, "LRR does not remove measure-qubit leakage");
        CHECK(both.leak_frac_data < 0.4 * lrr.leak_frac_data, "DQLR does not remove data leakage");
        CHECK(lrr.detection_rate < 0.8 * none.detection_rate, "leakage removal should reduce detection events");
        CHECK(both.leak_frac_meas <= 1.2 * lrr.leak_frac_meas, "DQLR should not add measure-qubit leakage");
    }
}

static void test_calibrated_noise_plumbing() {
    std::puts("[plumbing] per-pair CZ calibration reaches the noise model and the Pauli-frame program");
    const auto D = surface_chip(3); auto R = analyze(D);
    int k0 = -1;
    for (std::size_t k = 0; k < R.pairs.size(); ++k) if (R.pairs[k].designed) { k0 = int(k); break; }
    auto& p = R.pairs[std::size_t(k0)];
    p.err_2q_ctrl = 0.0; p.leak_2q = 1e-3; p.leak_qubit = p.a;
    const auto nm = noise_model(D, R);
    const int a = D.index_of(p.a), b = D.index_of(p.b);
    CHECK(nm.err_2q_pair.count({std::min(a, b), std::max(a, b)}) == 1 && nm.err_2q(a, b) == 0.0, "per-pair error missing");
    CHECK(nm.leak_cz.count({std::min(a, b), std::max(a, b)}) == 1 && nm.leak_cz.at({std::min(a, b), std::max(a, b)}).second == 1e-3, "leak map");
    const auto M = prepare_memory(D, R, nm, 2);
    const auto sim = sim_index(M.prog);
    int zero = 0, other = 0, leaky = 0;
    for (const auto& fm : M.frame.moments) {
        for (const auto& c : fm.ctrl2) {
            const bool mine = (c.a == sim[std::size_t(a)] && c.b == sim[std::size_t(b)]) || (c.a == sim[std::size_t(b)] && c.b == sim[std::size_t(a)]);
            if (mine) zero += c.p == 0.0; else other += std::abs(c.p - 1.25 * D.err_2q_control) < 1e-15;
        }
        for (const auto& o : fm.ops) if (o.op == Op::CZ && o.pleak > 0) leaky += o.mover == sim[std::size_t(a)];
    }
    std::printf("  overridden pair: %d CZs with zero control error, %d other CZs at the default, %d CZs carrying leakage\n", zero, other, leaky);
    CHECK(zero == 2 && other == M.prog.n_cz - 2 && leaky == 2, "frame program per-pair parameters (2 rounds: 2 CZs per pair)");
}

static void test_layout() {
    std::puts("[layout] MoM capacitance vs exact results, geometry checks, width/space DRC, GDSII round trip, chip assembly");
    using namespace layout;
    {   // the blocked LU and the batched substitution reproduce the unblocked elimination bit for bit: a reference
        // copy of the unblocked right-looking LU with partial pivoting and the one-vector substitution, on matrices that
        // span several blocks, pivot often, and have exact zeros below the diagonal (the f == 0 branch)
        auto reference = [](std::vector<double> A, int N, std::vector<double> b) {
            std::vector<int> piv(static_cast<std::size_t>(N));
            for (int k = 0; k < N; ++k) {
                int p = k; double best = std::abs(A[std::size_t(k) * N + k]);
                for (int i = k + 1; i < N; ++i) { const double v = std::abs(A[std::size_t(i) * N + k]); if (v > best) { best = v; p = i; } }
                piv[std::size_t(k)] = p;
                if (p != k) for (int j = 0; j < N; ++j) std::swap(A[std::size_t(k) * N + j], A[std::size_t(p) * N + j]);
                const double d = A[std::size_t(k) * N + k];
                for (int i = k + 1; i < N; ++i) {
                    double* rowi = &A[std::size_t(i) * N];
                    const double f = rowi[k] / d;
                    rowi[k] = f;
                    if (f != 0) for (int j = k + 1; j < N; ++j) rowi[j] -= f * A[std::size_t(k) * N + j];
                }
            }
            for (int i = 0; i < N; ++i) std::swap(b[std::size_t(i)], b[std::size_t(piv[std::size_t(i)])]);
            for (int i = 0; i < N; ++i) { double s = b[std::size_t(i)]; for (int j = 0; j < i; ++j) s -= A[std::size_t(i) * N + j] * b[std::size_t(j)]; b[std::size_t(i)] = s; }
            for (int i = N - 1; i >= 0; --i) { double s = b[std::size_t(i)]; for (int j = i + 1; j < N; ++j) s -= A[std::size_t(i) * N + j] * b[std::size_t(j)]; b[std::size_t(i)] = s / A[std::size_t(i) * N + i]; }
            return std::make_pair(A, b);
        };
        bool same = true; int pivots = 0;
        for (const int N : {37, 300, 641}) {
            std::vector<double> A(std::size_t(N) * N);
            std::uint64_t x = 0x9e3779b97f4a7c15ull + std::uint64_t(N);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
                    const double r = double(x >> 11) / 9007199254740992.0 - 0.5;
                    A[std::size_t(i) * N + j] = (i > j && (i + 3 * j) % 7 == 0) ? 0.0 : r + (i == j ? 0.3 : 0.0);   // weak diagonal: pivoting happens
                }
            const int K = 11;
            std::vector<double> B(std::size_t(N) * K);
            for (std::size_t i = 0; i < B.size(); ++i) B[i] = std::sin(0.37 * double(i)) + (i % K == 3 ? 1.0 : 0.0);
            std::vector<double> F = A; std::vector<int> piv;
            lu_factor(F, N, piv);
            std::vector<double> X = B;
            lu_solve(F, N, piv, X, K);
            for (int k = 0; k < N; ++k) pivots += piv[std::size_t(k)] != k;
            for (int k = 0; k < K; ++k) {
                std::vector<double> b(static_cast<std::size_t>(N));
                for (int i = 0; i < N; ++i) b[std::size_t(i)] = B[std::size_t(i) * K + k];
                const auto [Fr, xr] = reference(A, N, b);
                if (k == 0) same = same && std::memcmp(Fr.data(), F.data(), F.size() * sizeof(double)) == 0;
                for (int i = 0; i < N; ++i) same = same && std::memcmp(&xr[std::size_t(i)], &X[std::size_t(i) * K + k], sizeof(double)) == 0;
            }
        }
        std::printf("  blocked LU (block %d, chunk %d) and batched substitution against the unblocked reference: %s (%d row swaps)\n", kLuBlock, kLuChunk,
                    same ? "bit-identical" : "DIFFERENT", pivots);
        CHECK(same && pivots > 100, "blocked LU differs from the unblocked elimination (%d row swaps)", pivots);
    }
    {   // unit square plate: C = 0.3667874 * 4 pi eps0 a (Read 1997)
        Conductor sq; sq.name = "plate"; sq.rects = {{0, 0, 1000, 1000}};
        const auto C = extract_capacitance({sq}, 1.0, MeshOptions{1.0, 100, 1.6});
        const double ref = 0.3667874 * 4 * PI * phys::eps0 * 1e-3 * 1e15;
        std::printf("  square plate 1 mm: %.3f fF vs %.3f fF (%+.2f%%)\n", C.at(0, 0), ref, 100 * (C.at(0, 0) / ref - 1));
        CHECK(std::abs(C.at(0, 0) / ref - 1) < 0.003, "square plate capacitance");
    }
    {   // CPW on silicon: per-unit-length capacitance vs conformal mapping (finite grounds)
        const double w = 10, s = 6, g = 150;
        auto cpw = [&](double L) {
            Conductor c; c.name = "c"; c.rects = {{-L / 2, -w / 2, L / 2, w / 2}};
            Conductor G; G.name = "g"; G.ground = true; G.outline = {-L / 2 - s - g, -w / 2 - s - g, L / 2 + s + g, w / 2 + s + g}; G.holes = {{-L / 2 - s, -w / 2 - s, L / 2 + s, w / 2 + s}};
            return extract_capacitance({c, G}, 11.45, MeshOptions{0.5, 40, 1.6}).at(0, 0);
        };
        const double per_um = (cpw(800) - cpw(400)) / 400, ref = cpw_capacitance_per_m(w * 1e-6, s * 1e-6, g * 1e-6, 11.45) * 1e9;
        std::printf("  CPW 10/6 um on Si: %.4f fF/um vs conformal mapping %.4f fF/um (%+.2f%%)\n", per_um, ref, 100 * (per_um / ref - 1));
        CHECK(std::abs(per_um / ref - 1) < 0.025, "CPW capacitance per length");
    }
    {   // touching conductors are rejected
        Conductor a; a.name = "a"; a.rects = {{0, 0, 10, 10}};
        Conductor b; b.name = "b"; b.rects = {{5, 5, 20, 20}};
        CHECK(!check_geometry({a, b}).empty(), "overlap not detected");
    }
    {   // merged-region width/space check on a synthetic layer with known violations
        const std::vector<Rect> rs{{0, 0, 10, 10}, {10.5, 0, 20, 10},     // 0.5 um gap: 1 space marker
                                   {30, 0, 30.3, 10},                     // 0.3 um sliver: 1 width marker
                                   {40, 0, 50, 10}, {45, 0, 55, 10},      // overlapping rects merge to 15 um: clean
                                   {60, 0, 70, 10}, {70, 0, 80, 10},      // abutting rects merge: no false 0-width gap
                                   {100, 20, 100.5, 1000}};               // 0.5 um line through 4 tiles: 1 marker
        const auto m = detail::width_space_check(rs, 1.0, 1.0, "t");
        int nw = 0, ns = 0; for (const auto& x : m) (x.rule.find("width") != std::string::npos ? nw : ns)++;
        std::printf("  width/space check on a synthetic layer: %d width, %d space markers (expected 2, 1)\n", nw, ns);
        CHECK(nw == 2 && ns == 1, "width/space markers %d/%d", nw, ns);
    }
    {   // chip assembly: placement checks clean, resonators at quarter-wave length, GDSII parses back
        const auto D = alpha1_v11(3);
        CellSet cs; cs.meas.L = 129.3; cs.data.L = 131.9; cs.cg.pad = 252.6; cs.cg.l_c = 43.5; cs.cg.l_b = 0.1; cs.meas.r_pad = cs.data.r_pad = 40.9;
        cs.meas.T = cs.data.T = 120; cs.cg.y1 = 32.5;
        const auto L = assemble_chip(D, cs);
        double worst = 0; for (const auto& r : L.resonators) worst = std::max(worst, std::abs(r.drawn_um - r.target_um));
        CHECK(L.problems.empty(), "chip placement/spacing: %s", L.problems.empty() ? "" : L.problems.front().c_str());
        std::printf("  AF-17 mask DRC: %s\n", drc_summary(L).c_str());
        CHECK(L.drc_count("width") == 0 && L.drc_count("space") == 0, "AF-17 mask DRC: %d width + %d space violations",
              L.drc_count("width"), L.drc_count("space"));
        CHECK(worst < 1.0 && L.resonators.size() == 17, "resonator lengths");
        const std::string gds_path = temp_path("af17.gds");
        write_gds(L, gds_path, "T");
        std::ifstream f(gds_path, std::ios::binary);
        std::vector<unsigned char> b((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
        std::size_t i = 0; int boundaries = 0, records = 0; bool ok = true; int last = -1;
        while (i + 4 <= b.size()) {
            const int n = (b[i] << 8) | b[i + 1];
            if (n < 4 || i + std::size_t(n) > b.size()) { ok = false; break; }
            last = b[i + 2]; if (last == 0x08) ++boundaries;
            ++records; i += std::size_t(n);
        }
        const std::size_t expect = L.etch.size() + L.jj.size() + L.bumps.size() + L.ground_bumps.size() + 3 * L.straps.size() + 1;
        std::printf("  AF-17 layout: %zu etch polygons, placement %s; GDSII: %d records, %d boundaries (expected %zu), ends with ENDLIB: %s\n", L.etch.size(),
                    L.problems.empty() ? "clean" : "violations", records, boundaries, expect, last == 0x04 ? "yes" : "no");
        CHECK(ok && last == 0x04 && std::size_t(boundaries) == expect, "GDSII stream structure");
    }
}


// ---------------------------------------------------------------- json_rfc: RFC 8259 parser/writer (q10; named json_rfc so it does not collide with the json group on test/qpuforge-json-gds-roundtrip)
static bool json_throws(const std::string& text) {
    try { Json::parse(text); } catch (const std::runtime_error&) { return true; } return false;
}
static std::string json_dump(const Json& j, int indent = 0) {
    std::ostringstream o; j.dump(o, indent); return o.str();
}
static void test_json_rfc() {
    std::puts("[json_rfc] RFC 8259: well-formed numbers/strings/escapes; reject nan/inf/hex/leading + or dot; dump escapes controls");
    const Json v = Json::parse("{\"n\": -1.5e2, \"i\": 42, \"b\": true, \"s\": \"a\\\"b\\\\c\\nd\\te\", \"a\": [1, {\"k\": []}]}");
    CHECK(v["n"].num() == -150.0 && v["i"].num() == 42 && v["b"].boolean() && v["s"].str() == std::string("a\"b\\c\nd\te"), "well-formed scalars");
    CHECK(v["a"].size() == 2 && v["a"][1]["k"].size() == 0, "nested containers");
    CHECK(Json::parse("\"\\u0041\"").str() == "A", "\\u0041 decodes to A");
    CHECK(Json::parse("\"\\u00e9\"").str() == "\xc3\xa9", "\\u00e9 decodes to UTF-8");
    CHECK(Json::parse("[0, 0.5, 1e-3, -2]").size() == 4, "canonical numbers");
    const char* bad[] = {
        "{\"a\": nan}", "{\"a\": inf}", "[0x10]", "[+5]", "[.5]", "[1e999]",
        "\"\\u0041", "\"\\q\"", "\"a\\qb\"", "\"\t\"",
        "[1.]", "[01]", "[-]", "[1e]", "[+1]", "NaN", "Infinity", "-Infinity",
        "\"\\u12\"", "\"\\uGGGG\""
    };
    int accepted = 0;
    for (const char* b : bad) if (!json_throws(b)) { ++accepted; std::printf("  accepted non-JSON: %s\n", b); }
    CHECK(accepted == 0, "%d non-RFC documents were accepted", accepted);

    Json w = Json::array();
    w.push(std::string("a\tb\rc") + char(1) + "d");
    const std::string dumped = json_dump(w, 0);
    CHECK(dumped.find('\t') == std::string::npos && dumped.find('\r') == std::string::npos && dumped.find('\x01') == std::string::npos,
          "dump must escape controls, got %s", dumped.c_str());
    CHECK(dumped.find("\\t") != std::string::npos && dumped.find("\\r") != std::string::npos && dumped.find("\\u0001") != std::string::npos,
          "dump should use \\t \\r \\u0001: %s", dumped.c_str());
    const Json back = Json::parse(dumped);
    CHECK(back[0].str() == std::string("a\tb\rc") + char(1) + "d", "round-trip of escaped controls");
    // documented writer behaviour: non-finite numbers become null (and that is legal JSON)
    Json nf = Json::array(); nf.push(std::nan("")); nf.push(HUGE_VAL);
    CHECK(json_dump(nf, 0) == "[null, null]", "non-finite dump: %s", json_dump(nf, 0).c_str());
}

// ---------------------------------------------------------------- json_depth: nesting limit so a hostile file cannot overflow the stack (q11)
static void test_json_depth() {
    std::puts("[json_depth] a 200-level nest parses; a 10,000-level nest throws instead of crashing");
    auto nest = [](int n) { return std::string(std::size_t(n), '[') + std::string(std::size_t(n), ']'); };
    bool deep_ok = false, over_threw = false;
    try {
        const Json j = Json::parse(nest(200));
        // 200 nested one-element arrays end in a single empty array at the centre
        const Json* p = &j;
        for (int k = 0; k < 199; ++k) p = &(*p)[0];
        deep_ok = p->is_arr() && p->size() == 0;
    } catch (const std::exception& e) { std::printf("  200-level nest threw: %s\n", e.what()); }
    CHECK(deep_ok, "200-level nest must parse");
    try {
        Json::parse(nest(10000));
    } catch (const std::runtime_error& e) {
        over_threw = std::string(e.what()).find("nesting too deep") != std::string::npos;
        if (!over_threw) std::printf("  10000-level nest threw a different error: %s\n", e.what());
    }
    CHECK(over_threw, "10000-level nest must throw json: nesting too deep (not crash)");
}

// ---------------------------------------------------------------- gds_write: ofstream errors must be reported (q12)
static void test_gds_write() {
    std::puts("[gds_write] gds::write throws when the output path cannot be created");
    gds::Structure c; c.name = "TOP";
    gds::Polygon p; p.pts = {{0, 0}, {1, 0}, {0, 1}};
    c.polys = {p};
    bool threw = false; std::string msg;
    try { gds::write("/nonexistent-dir-qpuforge-q12/x.gds", "LIB", {c}); }
    catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
    CHECK(threw && msg.find("gds:") == 0, "missing directory: threw=%d msg='%s'", threw, msg.c_str());
    CHECK(!std::filesystem::exists("/nonexistent-dir-qpuforge-q12/x.gds"), "no file should have been created");
    // a successful write still works
    const std::string okp = (std::filesystem::temp_directory_path() / "qpuforge-q12-ok.gds").string();
    gds::write(okp, "LIB", {c});
    CHECK(std::filesystem::file_size(okp) > 0, "successful write left a file");
    std::filesystem::remove(okp);
}

// ---------------------------------------------------------------- json: the parser/writer behind every design and cache file
static std::string json_text(const Json& j, int indent = 2) { std::ostringstream o; j.dump(o, indent); return o.str(); }
static void test_json() {
    std::puts("[json] parser/writer round trips, accessors, error paths, and the design-file round trip for every preset");
    // scalars and containers
    const Json v = Json::parse("{\"n\": -1.5e2, \"i\": 42, \"b\": true, \"f\": false, \"z\": null, \"s\": \"a\\\"b\\\\c\\nd\\te\", \"a\": [1, [2, 3], {\"k\": []}], \"o\": {}}");
    CHECK(v.is_obj() && v.size() == 8 && v["n"].num() == -150.0 && v["i"].num() == 42 && v["b"].boolean() && !v["f"].boolean() && v["z"].is_null(), "scalar members");
    CHECK(v["s"].str() == std::string("a\"b\\c\nd\te"), "string escapes decode to '%s'", v["s"].str().c_str());
    CHECK(v["a"].is_arr() && v["a"].size() == 3 && v["a"][1].size() == 2 && v["a"][1][1].num() == 3 && v["a"][2]["k"].is_arr() && v["a"][2]["k"].size() == 0 && v["o"].is_obj() && v["o"].size() == 0, "nested containers");
    // lookups: has / missing keys give null, get() defaults, typed accessors throw on the wrong type
    CHECK(v.has("n") && !v.has("nope") && v["nope"].is_null() && v["nope"]["deeper"].is_null(), "has / missing key");
    CHECK(v.get("i", 7.0) == 42 && v.get("nope", 7.0) == 7.0 && v.get("s", 7.0) == 7.0, "get(double) falls back on missing or mistyped");
    CHECK(v.get("b", false) && !v.get("nope", false) && v.get("nope", true) && v.get("i", true), "get(bool) falls back on missing or mistyped");
    CHECK(v.get("s", "dflt") == std::string("a\"b\\c\nd\te") && v.get("nope", "dflt") == "dflt" && v.get("i", "dflt") == "dflt", "get(string) falls back on missing or mistyped");
    bool t1 = false, t2 = false, t3 = false, t4 = false;
    try { v["s"].num(); } catch (const std::runtime_error&) { t1 = true; }
    try { v["i"].str(); } catch (const std::runtime_error&) { t2 = true; }
    try { v["i"].boolean(); } catch (const std::runtime_error&) { t3 = true; }
    try { v["a"][9]; } catch (const std::out_of_range&) { t4 = true; }
    CHECK(t1 && t2 && t3 && t4, "wrong-type accessors and out-of-range index must throw (%d %d %d %d)", t1, t2, t3, t4);
    // objects keep insertion order; set() replaces in place
    Json o = Json::object(); o.set("z", 1); o.set("a", 2); o.set("m", 3); o.set("a", 20);
    CHECK(o.size() == 3 && o.items()[0].first == "z" && o.items()[1].first == "a" && o.items()[1].second.num() == 20 && o.items()[2].first == "m", "insertion order / overwrite");
    // comments and whitespace
    CHECK(Json::parse("  // header\n [1, // one\n 2]\n").size() == 2 && Json::parse("\t\n{ }\n").is_obj(), "// comments and whitespace");
    // dump -> parse is the identity (structure and values), at several indents, and dump is a fixed point
    Json w = Json::object();
    w.set("name", "q\"uote\\back\nnl"); w.set("pi", 3.14159265358979); w.set("tiny", 1.25e-17); w.set("big", 6.02e23); w.set("neg", -0.5); w.set("yes", true); w.set("none", Json());
    Json arr = Json::array(); for (int k = 0; k < 5; ++k) arr.push(k * 0.25); arr.push(Json::array()); arr.push(Json::object());
    w.set("list", arr);
    Json inner = Json::object(); inner.set("x", 1); inner.set("y", Json::array()); w.set("inner", inner);
    for (int indent : {0, 1, 2, 4}) {
        const std::string t = json_text(w, indent);
        const Json back = Json::parse(t);
        CHECK(json_text(back, indent) == t, "dump(parse(dump(x))) differs at indent %d", indent);
        CHECK(back["name"].str() == w["name"].str() && std::abs(back["pi"].num() - 3.14159265358979) < 1e-11 && std::abs(back["tiny"].num() / 1.25e-17 - 1) < 1e-11 &&
              std::abs(back["big"].num() / 6.02e23 - 1) < 1e-11 && back["yes"].boolean() && back["none"].is_null() && back["list"].size() == 7 && back["list"][4].num() == 1.0,
              "values after round trip at indent %d", indent);
    }
    // JSON has no inf/nan: the writer emits null so a file always parses
    Json nf = Json::array(); nf.push(std::nan("")); nf.push(HUGE_VAL); nf.push(-HUGE_VAL); nf.push(1.0);
    const std::string nft = json_text(nf, 0);
    const Json nb = Json::parse(nft);
    CHECK(nft == "[null, null, null, 1]" && nb.size() == 4 && nb[0].is_null() && nb[3].num() == 1.0, "non-finite numbers are written as null: %s", nft.c_str());
    // 12 significant digits survive (the precision the design and cache files rely on)
    for (double x : {0.0352055795967, 123456.789012, 1.0 / 3.0, -2.718281828459, 5.81, 1e-9}) {
        const double y = Json::parse(json_text(Json(x), 0)).num();
        CHECK(std::abs(y - x) <= 1e-11 * std::abs(x), "number %.15g became %.15g", x, y);
    }
    // malformed input must throw, never crash or accept
    const char* bad[] = {"", "   ", "{", "[", "[1", "[1,", "[1,]", "{\"a\"}", "{\"a\":}", "{\"a\" 1}", "{a: 1}", "{\"a\": 1,}", "{\"a\": 1 \"b\": 2}", "[1 2]", "\"abc",
                         "tru", "nul", "[truex]", "1 2", "{} {}", "[1]]", "}", "]", ":", "--1", "[,1]"};
    int accepted = 0;
    for (const char* b : bad) if (!json_throws(b)) { ++accepted; std::printf("  accepted malformed JSON: '%s'\n", b); }
    CHECK(accepted == 0, "%d malformed documents were accepted", accepted);
    // a plain top-level scalar is fine
    CHECK(Json::parse("12").num() == 12 && Json::parse("\"x\"").str() == "x" && Json::parse("true").boolean() && Json::parse("null").is_null(), "top-level scalars");
    // duplicate keys: last one wins, no duplicate member is created
    const Json dup = Json::parse("{\"a\": 1, \"a\": 2}");
    CHECK(dup.size() == 1 && dup["a"].num() == 2, "duplicate key handling");

    // design files: JSON round trip must be lossless for every preset (field written but not read back would show up here)
    struct P { const char* name; ChipDesign D; };
    const P presets[] = {{"gen0_surface17", gen0_surface17(3)}, {"alpha1", alpha1(3)}, {"alpha1_v11", alpha1_v11(3)}, {"beta1", beta1(5)}};
    for (const auto& p : presets) {
        const std::string a = json_text(design_to_json(p.D));
        const ChipDesign D2 = design_from_json(Json::parse(a));
        const std::string b = json_text(design_to_json(D2));
        CHECK(a == b, "%s: design JSON changes after a read/write cycle", p.name);
        CHECK(D2.qubits.size() == p.D.qubits.size() && D2.couplings.size() == p.D.couplings.size() && D2.surface_d == p.D.surface_d && D2.name == p.D.name &&
              D2.leakage.model == p.D.leakage.model && D2.coupler.physical == p.D.coupler.physical && D2.active_reset == p.D.active_reset,
              "%s: structure after round trip (qubits %zu/%zu, couplings %zu/%zu)", p.name, D2.qubits.size(), p.D.qubits.size(), D2.couplings.size(), p.D.couplings.size());
    }
    {   // a design saved to disk and loaded back analyses identically
        const ChipDesign D = gen0_surface17(3);
        const std::string path = temp_path("design_rt.json");
        save_design(D, path);
        const ChipDesign L = load_design(path);
        std::remove(path.c_str());
        const auto R0 = analyze(D), R1 = analyze(L);
        double df = 0; for (std::size_t i = 0; i < R0.q.size(); ++i) df = std::max(df, std::abs(R0.q[i].f01 - R1.q[i].f01));
        CHECK(R0.q.size() == R1.q.size() && df < 1e-9 && R0.n_collisions == R1.n_collisions && std::abs(R0.mean_err_2q - R1.mean_err_2q) <= 1e-8 * R0.mean_err_2q,
              "analysis after save/load: max f01 diff %.2e GHz, collisions %d/%d", df, R0.n_collisions, R1.n_collisions);
        bool threw = false;
        try { load_design(temp_path("does_not_exist.json")); } catch (const std::runtime_error& e) { threw = std::string(e.what()).find("cannot open") != std::string::npos; }
        CHECK(threw, "load_design of a missing file must throw 'cannot open'");
    }
    // sparse design file: defaults apply for everything omitted
    const ChipDesign S = design_from_json(Json::parse("{\"qubits\": [{\"C_fF\": 90}, {\"Rn_kOhm\": 12}], \"couplings\": [{\"a\": 0, \"b\": 1}]}"));
    CHECK(S.qubits.size() == 2 && S.qubits[0].id == 0 && S.qubits[1].id == 1 && S.qubits[0].C_fF == 90 && S.qubits[1].Rn_kOhm == 12 && S.couplings.size() == 1 &&
          S.couplings[0].C_fF == 1.0 && S.name == "chip" && S.surface_d == 0, "sparse design uses documented defaults");
}

// ---------------------------------------------------------------- gds: byte-level checks of the stream writer
struct GdsRec { int type{0}, dtype{0}; std::vector<unsigned char> data; };
static bool gds_read(const std::string& path, std::vector<GdsRec>& out) {
    std::ifstream f(path, std::ios::binary);
    std::vector<unsigned char> b((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    out.clear();
    std::size_t i = 0;
    while (i + 4 <= b.size()) {
        const std::size_t len = (std::size_t(b[i]) << 8) | b[i + 1];
        if (len < 4 || len % 2 || i + len > b.size()) return false;
        GdsRec r; r.type = b[i + 2]; r.dtype = b[i + 3]; r.data.assign(b.begin() + long(i) + 4, b.begin() + long(i + len));
        out.push_back(std::move(r));
        i += len;
    }
    return i == b.size();
}
static double gds_real8(const unsigned char* p) {
    const int e = (p[0] & 0x7f) - 64;
    std::uint64_t m = 0; for (int k = 1; k < 8; ++k) m = (m << 8) | p[k];
    return (p[0] & 0x80 ? -1.0 : 1.0) * double(m) / std::pow(2.0, 56) * std::pow(16.0, e);
}
static int gds_i32(const std::vector<unsigned char>& d, std::size_t at) { return int((std::uint32_t(d[at]) << 24) | (std::uint32_t(d[at + 1]) << 16) | (std::uint32_t(d[at + 2]) << 8) | d[at + 3]); }
static int gds_u16(const std::vector<unsigned char>& d, std::size_t at) { return (d[at] << 8) | d[at + 1]; }

static void test_gds() {
    std::puts("[gds] GDSII stream writer: record framing, UNITS encoding, XY coordinates, guards for oversize records and coordinates, reproducible dates");
    gds::Structure c; c.name = "TOP";
    gds::Polygon tri; tri.layer = 1; tri.datatype = 0; tri.pts = {{0, 0}, {10, 0}, {0.5, 7.25}};
    gds::Polygon neg; neg.layer = 2; neg.datatype = 5; neg.pts = {{-1.5, -2.0}, {1.5, -2.0}, {1.5, 2.0}, {-1.5, 2.0}};
    gds::Polygon degenerate; degenerate.layer = 3; degenerate.pts = {{0, 0}, {1, 1}};   // fewer than 3 points: skipped
    c.polys = {tri, degenerate, neg};
    gds::Text t; t.layer = 20; t.x = 2.5; t.y = -3.25; t.s = "ODD";   // odd length: padded to even with a NUL
    c.texts = {t};
    gds::Structure c2; c2.name = "B";
    const std::string path = temp_path("rt.gds");
    gds::write(path, "LIBX", {c, c2});
    std::vector<GdsRec> R;
    CHECK(gds_read(path, R), "stream is not a sequence of well-formed records");
    if (R.size() < 10) { std::remove(path.c_str()); CHECK(false, "only %zu records", R.size()); return; }
    CHECK(R.front().type == 0x00 && R.front().dtype == 0x02 && gds_u16(R.front().data, 0) == 600, "HEADER version 600");
    CHECK(R.back().type == 0x04 && R.back().data.empty(), "stream ends with ENDLIB");
    CHECK(R[1].type == 0x01 && R[1].data.size() == 24, "BGNLIB carries two 12-byte timestamps (%zu bytes)", R[1].data.size());
    CHECK(R[2].type == 0x02 && std::string(R[2].data.begin(), R[2].data.end()) == "LIBX", "LIBNAME");
    CHECK(R[3].type == 0x03 && R[3].data.size() == 16, "UNITS is two 8-byte reals");
    if (R[3].data.size() == 16) {
        const double uu = gds_real8(R[3].data.data()), dbu = gds_real8(R[3].data.data() + 8);
        CHECK(std::abs(uu / 1e-3 - 1) < 1e-14 && std::abs(dbu / 1e-9 - 1) < 1e-14, "UNITS decode to %.17g / %.17g", uu, dbu);
        // GDSII spec example bytes: 1e-3 user unit per dbu = 3E 41 89 37 4B C6 A7 F0, 1e-9 m = 39 44 B8 2F A0 9B 5A 54
        const unsigned char e1[8] = {0x3E, 0x41, 0x89, 0x37, 0x4B, 0xC6, 0xA7, 0xF0}, e2[8] = {0x39, 0x44, 0xB8, 0x2F, 0xA0, 0x9B, 0x5A, 0x54};
        CHECK(std::memcmp(R[3].data.data(), e1, 8) == 0 && std::memcmp(R[3].data.data() + 8, e2, 8) == 0, "UNITS bytes differ from the GDSII reference encoding");
    }
    int boundaries = 0, texts = 0, strs = 0, endstr = 0;
    std::vector<std::vector<int>> xys; std::vector<std::pair<int, int>> layer_dt; std::string text_string; int text_layer = -1;
    int cur_layer = -1, cur_dt = -1; bool in_text = false;
    std::vector<std::string> names;
    for (const auto& r : R) {
        switch (r.type) {
        case 0x05: ++strs; break;
        case 0x06: { std::string n(r.data.begin(), r.data.end()); while (!n.empty() && n.back() == '\0') n.pop_back(); names.push_back(n); break; }   // odd-length names are NUL-padded
        case 0x07: ++endstr; break;
        case 0x08: ++boundaries; in_text = false; break;
        case 0x0C: ++texts; in_text = true; break;
        case 0x0D: cur_layer = gds_u16(r.data, 0); if (in_text) text_layer = cur_layer; break;
        case 0x0E: cur_dt = gds_u16(r.data, 0); layer_dt.emplace_back(cur_layer, cur_dt); break;
        case 0x10: { std::vector<int> v; for (std::size_t k = 0; k + 4 <= r.data.size(); k += 4) v.push_back(gds_i32(r.data, k)); xys.push_back(v); break; }
        case 0x19: text_string.assign(r.data.begin(), r.data.end()); break;
        default: break;
        }
    }
    CHECK(strs == 2 && endstr == 2 && names.size() == 2 && names[0] == "TOP" && names[1] == "B", "two structures with names (%d, %d)", strs, endstr);
    CHECK(boundaries == 2 && texts == 1, "degenerate polygon skipped: %d boundaries, %d texts", boundaries, texts);
    CHECK(layer_dt.size() == 2 && layer_dt[0] == std::make_pair(1, 0) && layer_dt[1] == std::make_pair(2, 5), "layer/datatype pairs");
    CHECK(xys.size() == 3, "XY records: %zu", xys.size());
    if (xys.size() == 3) {
        const std::vector<int> e0 = {0, 0, 10000, 0, 500, 7250, 0, 0};                                         // closed ring, nm
        const std::vector<int> e1 = {-1500, -2000, 1500, -2000, 1500, 2000, -1500, 2000, -1500, -2000};
        const std::vector<int> e2 = {2500, -3250};
        CHECK(xys[0] == e0 && xys[1] == e1 && xys[2] == e2, "XY coordinates in database units (um * 1000, ring closed, signed)");
    }
    CHECK(text_layer == 20 && text_string.size() == 4 && text_string.substr(0, 3) == "ODD" && text_string[3] == '\0', "TEXT layer and NUL-padded string (len %zu)", text_string.size());

    // guards: the failing write must throw and leave no file behind
    auto write_throws = [&](const gds::Structure& s, const char* what) {
        const std::string p = temp_path("bad.gds");
        std::remove(p.c_str());
        bool threw = false; std::string msg;
        try { gds::write(p, "L", {s}); } catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
        const bool left = std::filesystem::exists(p);
        std::remove(p.c_str());
        CHECK(threw && !left && msg.find("gds:") == 0, "%s: threw=%d file left=%d msg='%s'", what, threw, left, msg.c_str());
    };
    auto ring = [](int n) { gds::Structure s; s.name = "R"; gds::Polygon p; for (int k = 0; k < n; ++k) p.pts.push_back({double(k % 100), double(k / 100)}); s.polys = {p}; return s; };
    {   // exactly at the limit: 8190 vertices + closing point = 8191 points = 65528 data bytes
        const std::string p = temp_path("max.gds");
        bool threw = false; try { gds::write(p, "L", {ring(8190)}); } catch (const std::runtime_error&) { threw = true; }
        std::vector<GdsRec> Rm; const bool parsed = !threw && gds_read(p, Rm);
        std::size_t xy = 0; for (const auto& r : Rm) if (r.type == 0x10) xy = r.data.size();
        std::remove(p.c_str());
        CHECK(!threw && parsed && xy == 65528, "8190-vertex polygon fits one record (threw=%d, XY bytes %zu)", threw, xy);
    }
    write_throws(ring(8191), "8191-vertex polygon exceeds the 65530-byte record limit");
    { gds::Structure s = ring(4); s.polys[0].pts[2].first = 3.0e6; write_throws(s, "coordinate 3e6 um = 3e9 dbu exceeds int32"); }
    { gds::Structure s = ring(4); s.polys[0].pts[1].second = -3.0e6; write_throws(s, "coordinate -3e6 um exceeds int32"); }
    { gds::Structure s = ring(4); s.polys[0].pts[0].first = std::nan(""); write_throws(s, "NaN coordinate"); }
    { gds::Structure s = ring(4); s.polys[0].pts[0].second = HUGE_VAL; write_throws(s, "infinite coordinate"); }
    { gds::Structure s; s.name = "T"; gds::Text tx; tx.x = 5e6; tx.s = "x"; s.texts = {tx}; write_throws(s, "text position out of range"); }
    {   // the largest representable coordinate still works
        gds::Structure s = ring(4); s.polys[0].pts[0].first = 2147483.0;
        const std::string p = temp_path("edge.gds"); bool threw = false;
        try { gds::write(p, "L", {s}); } catch (const std::runtime_error&) { threw = true; }
        std::vector<GdsRec> Re; const bool ok = !threw && gds_read(p, Re); std::remove(p.c_str());
        CHECK(ok, "coordinate 2147483 um (2147483000 dbu) is accepted");
    }
    // dates: SOURCE_DATE_EPOCH makes the stream reproducible byte for byte
#if !defined(_WIN32)
    {
        const char* old = std::getenv("SOURCE_DATE_EPOCH"); const std::string saved = old ? old : "";
        setenv("SOURCE_DATE_EPOCH", "1700000000", 1);   // 2023-11-14 22:13:20 UTC
        const std::string p1 = temp_path("d1.gds"), p2 = temp_path("d2.gds");
        gds::write(p1, "L", {c}); gds::write(p2, "L", {c});
        std::ifstream f1(p1, std::ios::binary), f2(p2, std::ios::binary);
        const std::string b1((std::istreambuf_iterator<char>(f1)), std::istreambuf_iterator<char>()), b2((std::istreambuf_iterator<char>(f2)), std::istreambuf_iterator<char>());
        std::vector<GdsRec> Rd; gds_read(p1, Rd);
        std::remove(p1.c_str()); std::remove(p2.c_str());
        CHECK(!b1.empty() && b1 == b2, "two writes with a fixed SOURCE_DATE_EPOCH differ");
        if (Rd.size() > 1 && Rd[1].data.size() == 24) {
            const int y = gds_u16(Rd[1].data, 0), mo = gds_u16(Rd[1].data, 2), d = gds_u16(Rd[1].data, 4), h = gds_u16(Rd[1].data, 6), mi = gds_u16(Rd[1].data, 8), s = gds_u16(Rd[1].data, 10);
            CHECK(y == 2023 && mo == 11 && d == 14 && h == 22 && mi == 13 && s == 20, "BGNLIB date %04d-%02d-%02d %02d:%02d:%02d, expected 2023-11-14 22:13:20", y, mo, d, h, mi, s);
        } else CHECK(false, "BGNLIB record missing");
        unsetenv("SOURCE_DATE_EPOCH");
        const std::string p3 = temp_path("d3.gds"); gds::write(p3, "L", {c});
        std::vector<GdsRec> Rn; gds_read(p3, Rn); std::remove(p3.c_str());
        const int yy = Rn.size() > 1 && Rn[1].data.size() >= 2 ? gds_u16(Rn[1].data, 0) : 0;
        CHECK(yy >= 2024 && yy < 2200, "without SOURCE_DATE_EPOCH the stamp is the current year (got %d)", yy);
        if (old) setenv("SOURCE_DATE_EPOCH", saved.c_str(), 1);
    }
#endif
    std::remove(path.c_str());
}

// ---------------------------------------------------------------- v0.4: exact matching for any number of defects
static void test_matching() {
    std::puts("[matching] blossom matcher vs brute force; decoder exact above the old 22-defect limit");
    // (a) the matcher alone: maximum-weight matching on random graphs (complete and sparse, even and odd sizes)
    //     against a subset dynamic programme that may leave vertices unmatched
    {
        std::mt19937_64 rng(42);
        BlossomMatcher bm;
        int bad = 0, cases = 0;
        for (int rep = 0; rep < 600; ++rep) {
            const int n = 2 + int(rng() % 11);                       // 2 .. 12 vertices
            const bool sparse = rep % 3 == 0;
            std::vector<BlossomMatcher::W> w(std::size_t(n) * std::size_t(n), 0);
            for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
                BlossomMatcher::W v = 1 + BlossomMatcher::W(rng() % 1000);
                if (sparse && rng() % 3 == 0) v = 0;                 // no edge
                w[std::size_t(i) * std::size_t(n) + std::size_t(j)] = w[std::size_t(j) * std::size_t(n) + std::size_t(i)] = v;
            }
            std::vector<BlossomMatcher::W> best(std::size_t(1) << n, 0);
            for (std::size_t mask = 1; mask < best.size(); ++mask) {
                int i = 0; while (!((mask >> i) & 1)) ++i;
                const std::size_t rest = mask & ~(std::size_t(1) << i);
                BlossomMatcher::W b = best[rest];                    // i stays unmatched
                for (int j = i + 1; j < n; ++j) if ((rest >> j) & 1) {
                    const BlossomMatcher::W e = w[std::size_t(i) * std::size_t(n) + std::size_t(j)];
                    if (e > 0) b = std::max(b, e + best[rest & ~(std::size_t(1) << j)]);
                }
                best[mask] = b;
            }
            const auto& mate = bm.solve(n, w);
            BlossomMatcher::W tot = 0; bool consistent = true;
            for (int i = 0; i < n; ++i) {
                const int j = mate[std::size_t(i)];
                if (j < 0) continue;
                if (mate[std::size_t(j)] != i || w[std::size_t(i) * std::size_t(n) + std::size_t(j)] <= 0) consistent = false;
                if (i < j) tot += w[std::size_t(i) * std::size_t(n) + std::size_t(j)];
            }
            ++cases;
            if (!consistent || tot != best.back()) ++bad;
        }
        std::printf("  matcher: %d random graphs (2-12 vertices, a third of them sparse), %d differ from brute force\n", cases, bad);
        CHECK(bad == 0, "blossom matcher is not optimal on %d of %d graphs", bad, cases);
    }
    // (b) the decoder: blossom against the exact DP on random defect sets, then large sets against greedy
    const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
    const auto M = prepare_memory(D, R, nm, 12);
    {
        std::mt19937_64 rng(7);
        const int N = int(M.exp.detectors.size());
        DecodeScratch a, b;
        int bad_w = 0, parity_diff = 0, n = 0;
        double worst = 0;
        for (int rep = 0; rep < 2500; ++rep) {
            const int k = 1 + rep % 18;
            std::vector<int> def;
            if (rep % 2) {                                           // clustered: sum of random error-model edges
                std::vector<char> on(std::size_t(N), 0);
                for (int e = 0; e < k; ++e) { const auto& ed = M.dem.edges[rng() % M.dem.edges.size()]; on[std::size_t(ed.a)] ^= 1; if (ed.b >= 0) on[std::size_t(ed.b)] ^= 1; }
                for (int i = 0; i < N; ++i) if (on[std::size_t(i)]) def.push_back(i);
                if (def.empty() || def.size() > 20) continue;
            } else {                                                 // uniformly random detectors
                std::vector<int> all(static_cast<std::size_t>(N)); std::iota(all.begin(), all.end(), 0); std::shuffle(all.begin(), all.end(), rng);
                def.assign(all.begin(), all.begin() + k); std::sort(def.begin(), def.end());
            }
            const int pa = M.decoder->decode(def, a, DecodeMethod::DP), pb = M.decoder->decode(def, b, DecodeMethod::Blossom);
            ++n; worst = std::max(worst, std::abs(a.weight - b.weight));
            if (std::abs(a.weight - b.weight) > 1e-5) ++bad_w;
            if (pa != pb) ++parity_diff;
        }
        std::printf("  decoder: %d defect sets (1-20 defects): %d weight mismatches (worst %.1e), %d parity differences\n", n, bad_w, worst, parity_diff);
        CHECK(bad_w == 0, "blossom and DP matchings differ in weight");
        CHECK(parity_diff == 0, "blossom and DP predict different logical flips");
        int heavier = 0, big = 0;
        for (int k : {30, 60, 100, 140}) for (int rep = 0; rep < 15; ++rep) {
            std::vector<int> all(static_cast<std::size_t>(N)); std::iota(all.begin(), all.end(), 0); std::shuffle(all.begin(), all.end(), rng);
            std::vector<int> def(all.begin(), all.begin() + std::min(k, N)); std::sort(def.begin(), def.end());
            M.decoder->decode(def, b, DecodeMethod::Blossom); M.decoder->decode(def, a, DecodeMethod::Greedy);
            ++big; if (b.weight > a.weight + 1e-6) ++heavier;
        }
        CHECK(heavier == 0, "blossom heavier than greedy on %d of %d large defect sets", heavier, big);
    }
    // (c) a long experiment, same syndromes: exact matching must not lose to the old fallback, and must gain where the
    //     fallback was in use
    {
        const auto ML = prepare_memory(D, R, nm, 30);
        FrameRunOptions legacy; legacy.method = DecodeMethod::Legacy;
        const auto ex = run_memory_frame(ML, 1200, 5), lg = run_memory_frame(ML, 1200, 5, legacy);
        std::printf("  d=5, 30 rounds, 1200 shots: %.1f defects per shot, %.0f%% above 22; logical failures exact %ld, greedy fallback %ld; decode %.0f vs %.0f us per shot\n",
                    ex.mean_defects, 100 * ex.frac_over_22, ex.logical_errors, lg.logical_errors, ex.decode_us_per_shot, lg.decode_us_per_shot);
        CHECK(ex.frac_over_22 > 0.05, "test needs shots above 22 defects");
        CHECK(ex.logical_errors < lg.logical_errors, "exact matching should beat the greedy fallback on the same syndromes");
        CHECK(int(ex.detection_by_round.size()) == 31 && ex.max_defects > 22, "per-round detection and defect statistics");
    }
}

// ---------------------------------------------------------------- v0.4: fast fault enumeration
static void test_fault_enumeration() {
    std::puts("[faults] sparse and linear-time single-fault enumeration against the reference, fault by fault");
    long total = 0, differ = 0, differ_direct = 0; double t_ref = 0, t_direct = 0, t_fast = 0;
    auto same = [](const FaultSignature& a, const FaultSignature& b) {
        return a.dets == b.dets && a.obs == b.obs && a.p == b.p && a.moment == b.moment && a.what == b.what;
    };
    auto compare_frame = [&](const FrameProgram& F, const MemoryExperiment& E) {
        const auto t0 = std::chrono::steady_clock::now();
        const auto a = enumerate_faults_reference(F, E);
        const auto t1 = std::chrono::steady_clock::now();
        const auto b = enumerate_faults_direct(F, E);
        const auto t2 = std::chrono::steady_clock::now();
        const auto c = enumerate_faults(F, E);
        const auto t3 = std::chrono::steady_clock::now();
        t_ref += std::chrono::duration<double>(t1 - t0).count(); t_direct += std::chrono::duration<double>(t2 - t1).count();
        t_fast += std::chrono::duration<double>(t3 - t2).count();
        if (a.size() != b.size() || a.size() != c.size()) { differ += long(std::max(a.size(), c.size())); return; }
        for (std::size_t i = 0; i < a.size(); ++i) {
            ++total;
            if (!same(a[i], c[i])) ++differ;
            if (!same(a[i], b[i])) ++differ_direct;
        }
    };
    auto compare = [&](const ChipDesign& D, const ChipReport& R, const NoiseModel& nm, int rounds, char basis) {
        const auto M = prepare_memory(D, R, nm, rounds, basis, false);
        compare_frame(M.frame, M.exp);
    };
    {
        const auto D = surface_chip(3); const auto R = analyze(D); const auto nm = noise_model(D, R);
        compare(D, R, nm, 5, 'Z'); compare(D, R, nm, 5, 'X'); compare(D, R, nm, 1, 'Z'); compare(D, R, nm, 2, 'X');
        auto lk = nm; lk.leakage = true; lk.dqlr = true; lk.dqlr_err = 5e-4; lk.dqlr_eff = 0.98;      // DQLR faults
        const auto ML = prepare_memory(D, R, lk, 3, 'Z', false);                                      // (also builds the DQLR partner map)
        compare_frame(ML.frame, ML.exp);
    }
    {
        const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
        compare(D, R, nm, 8, 'Z'); compare(D, R, nm, 4, 'X');
    }
    // Unequal CZ durations, as per-pair calibration gives them: the program is cut into several times more time
    // slices, most of them idle for any given qubit. The fast enumeration skips those; the output must not change.
    std::size_t slices_equal = 0, slices_unequal = 0;
    {
        const auto D = surface_chip(3); auto R = analyze(D);
        slices_equal = prepare_memory(D, R, noise_model(D, R), 6, 'Z', false).frame.moments.size();
        int k = 0; for (auto& p : R.pairs) if (p.designed) p.t_cz_ns += 1.7 * (k++ % 11);
        const auto nm = noise_model(D, R);
        slices_unequal = prepare_memory(D, R, nm, 6, 'Z', false).frame.moments.size();
        compare(D, R, nm, 6, 'Z'); compare(D, R, nm, 6, 'X');
    }
    std::printf("  %ld faults compared over 10 experiments (d = 3 and 5, both bases, 1 to 8 rounds, with DQLR, equal and unequal CZ durations):\n"
                "  linear-time %ld differ, sparse %ld differ; reference %.2f s, sparse %.2f s, linear-time %.2f s\n",
                total, differ, differ_direct, t_ref, t_direct, t_fast);
    std::printf("  time slices of a 6-round d=3 memory: %zu with equal CZ durations, %zu with unequal ones\n", slices_equal, slices_unequal);
    CHECK(total > 100000 && differ == 0, "linear-time fault enumeration differs from the reference on %ld of %ld faults", differ, total);
    CHECK(differ_direct == 0, "sparse fault enumeration differs from the reference on %ld of %ld faults", differ_direct, total);
    CHECK(2 * slices_unequal > 3 * slices_equal, "the unequal-duration case does not exercise the many-slice regime (%zu vs %zu slices)", slices_unequal, slices_equal);
    // scaling: the work per fault (time slices processed, a deterministic count) must not grow with the number of
    // rounds (d = 5, 10 against 40 rounds); for the sparse version it grows about 4x. Wall-clock time is printed only.
    {
        const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
        double work[2] = {0, 0}, work_direct[2] = {0, 0}, secs[2] = {0, 0}; std::size_t nf[2] = {0, 0};
        const int rr[2] = {10, 40};
        for (int i = 0; i < 2; ++i) {
            const auto M = prepare_memory(D, R, nm, rr[i], 'Z', false);
            long st = 0, sd = 0;
            const auto t0 = std::chrono::steady_clock::now();
            nf[i] = enumerate_faults(M.frame, M.exp, &st).size();
            secs[i] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            enumerate_faults_direct(M.frame, M.exp, &sd);
            work[i] = double(st) / double(nf[i]); work_direct[i] = double(sd) / double(nf[i]);
        }
        std::printf("  time slices processed per fault, d=5: linear-time %.2f at 10 rounds, %.2f at 40 (sparse %.2f, %.2f); %zu and %zu faults, %.3f and %.3f us per fault\n",
                    work[0], work[1], work_direct[0], work_direct[1], nf[0], nf[1], 1e6 * secs[0] / double(nf[0]), 1e6 * secs[1] / double(nf[1]));
        CHECK(work[1] < 1.25 * work[0] && work_direct[1] > 2.5 * work_direct[0],
              "work per fault: linear-time %.2f -> %.2f, sparse %.2f -> %.2f", work[0], work[1], work_direct[0], work_direct[1]);
    }
}

// ---------------------------------------------------------------- union-find decoder
static void test_union_find() {
    std::puts("[union-find] weighted union-find decoder: clears every syndrome, decodes single faults, logical error near the exact decoder");
    long syndromes = 0, uncleared = 0, singles = 0, single_wrong = 0, single_wrong_exact = 0, outweighed = 0;
    auto check_setup = [&](const MemorySetup& M, std::uint64_t seed) {
        const MatchingDecoder& dec = *M.decoder;
        const auto& uf = dec.union_find();
        const int nd = dec.n_detectors();
        DecodeScratch ws;
        // syndromes from the detector error model (every mechanism at 3x its probability) and uniformly random ones
        Xoshiro256 rng(seed);
        std::vector<std::uint8_t> on(std::size_t(nd), 0), got(std::size_t(nd), 0);
        std::vector<int> def;
        for (int trial = 0; trial < 3000; ++trial) {
            std::fill(on.begin(), on.end(), 0);
            if (trial % 3 == 2) { for (int d = 0; d < nd; ++d) on[std::size_t(d)] = rng.uniform() < 0.1; }
            else for (const auto& e : M.dem.edges) if (rng.uniform() < 3 * e.p) { on[std::size_t(e.a)] ^= 1; if (e.b >= 0) on[std::size_t(e.b)] ^= 1; }
            def.clear(); for (int d = 0; d < nd; ++d) if (on[std::size_t(d)]) def.push_back(d);
            dec.decode(def, ws, DecodeMethod::UnionFind);
            std::fill(got.begin(), got.end(), 0);
            for (int k : ws.uf.correction) { const auto& e = uf.edge[std::size_t(k)]; for (int v : {e.u, e.v}) if (v < nd) got[std::size_t(v)] ^= 1; }
            ++syndromes; if (got != on) ++uncleared;
        }
        // every single fault mechanism of the circuit that the graph represents
        // (a mechanism whose detectors are joined by a more likely path with the other logical parity is decoded
        // "wrongly" by any decoder that uses these priors: counted separately, and its weight must exceed that path's)
        for (const auto& f : enumerate_faults(M.frame, M.exp)) {
            if (f.dets.empty() || f.dets.size() > 2) continue;
            const double w = std::log((1 - f.p) / f.p);
            const int b = f.dets.size() == 2 ? f.dets[1] : -1;
            const int ex = dec.decode(f.dets, ws);
            if (ex != int(f.obs)) {
                ++outweighed;
                if (!(dec.dist(f.dets[0], b) < w - 1e-9)) ++single_wrong_exact;
                continue;
            }
            ++singles;
            if (dec.decode(f.dets, ws, DecodeMethod::UnionFind) != int(f.obs)) ++single_wrong;
        }
    };
    // peeling on a hand-made graph: 0 -1- 1 -2- 2 -3- boundary, plus a heavy 0 - boundary edge; edge bits 0/1/0/1
    {
        struct E { int a, b; bool obs; double p; };
        const std::vector<E> g{{0, 1, false, 0.1}, {1, 2, true, 0.1}, {2, -1, false, 0.1}, {0, -1, true, 1e-4}};
        const UnionFindDecoder U(3, g);
        UFScratch us;
        const int p02 = U.decode({0, 2}, us);            // the pair is joined through 1: edges 0-1 and 1-2, parity 1
        std::vector<int> c02 = us.correction; std::sort(c02.begin(), c02.end());
        const int p2 = U.decode({2}, us);                // one defect next to the boundary: edge 2-B, parity 0
        const std::size_t n2 = us.correction.size();
        const int p0 = U.decode({0}, us);                // one defect: 0-1-2-B (weight 3 x 2.2) beats 0-B (9.2): parity 1
        std::printf("  hand-made graph: {0,2} -> parity %d via %zu edges; {2} -> parity %d via %zu edge; {0} -> parity %d via %zu edges\n",
                    p02, c02.size(), p2, n2, p0, us.correction.size());
        CHECK(p02 == 1 && c02.size() == 2 && p2 == 0 && n2 == 1 && p0 == 1 && us.correction.size() == 3, "peeling on the hand-made graph");
    }
    struct Row { int d; char b; int rounds; long shots; MemoryResult ex, uf; };
    std::vector<Row> rows;
    for (int d : {3, 5}) {
        const auto D = surface_chip(d); const auto R = analyze(D); const auto nm = noise_model(D, R);
        for (char b : {'Z', 'X'}) {
            const int rounds = d == 3 ? 6 : 5;
            const auto M = prepare_memory(D, R, nm, rounds, b);
            check_setup(M, 31 + std::uint64_t(d) + (b == 'X' ? 100u : 0u));
            const long shots = d == 3 ? 40000 : 60000;
            FrameRunOptions o; o.method = DecodeMethod::UnionFind;
            rows.push_back({d, b, rounds, shots, run_memory_frame(M, shots, 900 + std::uint64_t(d)), run_memory_frame(M, shots, 900 + std::uint64_t(d), o)});
        }
    }
    std::printf("  %ld syndromes (sampled from the error model and uniformly random): %ld not cleared by the correction\n", syndromes, uncleared);
    std::printf("  %ld single-fault mechanisms: union-find wrong on %ld; %ld more are outweighed by a likelier path of the other parity "
                "(%ld of those not explained by the weights)\n", singles, single_wrong, outweighed, single_wrong_exact);
    double worst = 0;
    for (const auto& r : rows) {
        const double ratio = r.uf.p_logical / std::max(r.ex.p_logical, 1e-12);
        worst = std::max(worst, ratio);
        std::printf("  d=%d memory-%c, %d rounds, %ld shots (same syndromes): exact P_L %.5f (%ld), union-find P_L %.5f (%ld), ratio %.2f; decode %.2f vs %.2f us per shot\n",
                    r.d, r.b, r.rounds, r.shots, r.ex.p_logical, r.ex.logical_errors, r.uf.p_logical, r.uf.logical_errors, ratio,
                    r.ex.decode_us_per_shot, r.uf.decode_us_per_shot);
        CHECK(r.uf.logical_errors >= r.ex.logical_errors * 9 / 10, "union-find beats the exact decoder by more than noise (d=%d %c: %ld vs %ld)", r.d, r.b, r.uf.logical_errors, r.ex.logical_errors);
    }
    CHECK(uncleared == 0, "union-find correction leaves %ld of %ld syndromes uncleared", uncleared, syndromes);
    CHECK(single_wrong == 0 && single_wrong_exact == 0 && outweighed < singles / 1000, "single faults decoded wrongly: union-find %ld, exact %ld (outweighed %ld)",
          single_wrong, single_wrong_exact, outweighed);
    CHECK(worst < 1.5, "union-find logical error more than 1.5x the exact decoder's (worst ratio %.2f)", worst);
}

// ---------------------------------------------------------------- heralded leakage
static NoiseModel stressed_leakage(const ChipDesign& D, const ChipReport& R, double p_cz) {
    auto nm = noise_model(D, R);
    nm.leakage = true; nm.leak_1q = 0; nm.leak_transport = 0.05; nm.reset_removes_leakage = true;
    for (const auto& p : R.pairs) if (p.designed) {
        const int a = D.index_of(p.a), b = D.index_of(p.b);
        const int mover = D.qubits[std::size_t(a)].role == "data" ? b : a;   // the measure qubit leaks
        nm.leak_cz[{std::min(a, b), std::max(a, b)}] = {mover, p_cz};
    }
    return nm;
}

static void test_heralds() {
    std::puts("[heralds] heralded leakage: modified-graph matching is exact, herald statistics, logical gain with the leakage-removing reset");
    // 1. decode_scaled against brute force: Floyd-Warshall on the whole modified graph, then the DP over the defects
    {
        const auto D = surface_chip(3); const auto R = analyze(D); const auto nm = noise_model(D, R);
        const auto M = prepare_memory(D, R, nm, 3);
        const MatchingDecoder& dec = *M.decoder;
        const auto& uf = dec.union_find();
        const int nd = dec.n_detectors(), V = nd + 1;
        Xoshiro256 rng(4242);
        DecodeScratch ws;
        int bad_w = 0, bad_uf = 0, trials = 300;
        double worst = 0;
        std::vector<double> dist(std::size_t(V) * std::size_t(V));
        for (int t = 0; t < trials; ++t) {
            std::vector<std::pair<int, double>> sc;
            const int ne = 1 + int(rng.uniform() * 20);
            for (int k = 0; k < ne; ++k) sc.push_back({int(rng.uniform() * double(uf.edge.size())), rng.uniform() < 0.3 ? 0.0 : rng.uniform()});
            std::vector<int> def;
            for (int d = 0; d < nd; ++d) if (rng.uniform() < 0.15 && def.size() < 10) def.push_back(d);
            const double INF = 1e300;
            std::fill(dist.begin(), dist.end(), INF);
            for (int i = 0; i < V; ++i) dist[std::size_t(i) * std::size_t(V) + std::size_t(i)] = 0;
            std::vector<double> f(uf.edge.size(), 1.0);
            for (auto [e, x] : sc) f[std::size_t(e)] = std::min(f[std::size_t(e)], x);
            for (std::size_t e = 0; e < uf.edge.size(); ++e) {
                const auto& E = uf.edge[e];
                double& a = dist[std::size_t(E.u) * std::size_t(V) + std::size_t(E.v)];
                a = std::min(a, f[e] * E.w); dist[std::size_t(E.v) * std::size_t(V) + std::size_t(E.u)] = a;
            }
            for (int k = 0; k < V; ++k) for (int i = 0; i < V; ++i) for (int j = 0; j < V; ++j) {
                const double c = dist[std::size_t(i) * std::size_t(V) + std::size_t(k)] + dist[std::size_t(k) * std::size_t(V) + std::size_t(j)];
                double& x = dist[std::size_t(i) * std::size_t(V) + std::size_t(j)];
                if (c < x) x = c;
            }
            // minimum-weight matching of def (or to the boundary) by DP over subsets
            const int k = int(def.size());
            std::vector<double> cost(std::size_t(1) << k, 0.0);
            for (std::size_t mask = 1; mask < cost.size(); ++mask) {
                int i = 0; while (!((mask >> i) & 1)) ++i;
                const std::size_t rest = mask & ~(std::size_t(1) << i);
                double best = dist[std::size_t(def[std::size_t(i)]) * std::size_t(V) + std::size_t(nd)] + cost[rest];
                for (int j = i + 1; j < k; ++j) if ((rest >> j) & 1)
                    best = std::min(best, dist[std::size_t(def[std::size_t(i)]) * std::size_t(V) + std::size_t(def[std::size_t(j)])] + cost[rest & ~(std::size_t(1) << j)]);
                cost[mask] = best;
            }
            dec.decode_scaled(def, sc, ws);
            const double err = std::abs(ws.weight - cost.back());
            worst = std::max(worst, err);
            if (err > 1e-9 * std::max(1.0, cost.back())) ++bad_w;
            // union-find with the same modified lengths clears the syndrome
            dec.decode_scaled(def, sc, ws, DecodeMethod::UnionFind);
            std::vector<std::uint8_t> on(std::size_t(nd), 0), got(std::size_t(nd), 0);
            for (int d : def) on[std::size_t(d)] = 1;
            for (int e : ws.uf.correction) for (int v : {uf.edge[std::size_t(e)].u, uf.edge[std::size_t(e)].v}) if (v < nd) got[std::size_t(v)] ^= 1;
            if (got != on) ++bad_uf;
        }
        std::printf("  %d random defect sets on randomly re-weighted graphs (d=3): matching weight differs from brute force on %d (worst %.1e); union-find leaves %d uncleared\n",
                    trials, bad_w, worst, bad_uf);
        CHECK(bad_w == 0 && bad_uf == 0, "re-weighted decoding: %d weight mismatches, %d uncleared", bad_w, bad_uf);
    }
    // 2. herald statistics and the logical gain (d = 5, CZ leakage of the measure qubits 2e-3, leakage-removing reset)
    {
        const auto D = surface_chip(5); const auto R = analyze(D);
        const auto nm = stressed_leakage(D, R, 2e-3);
        const auto M = prepare_memory(D, R, nm, 10);
        const long shots = 20000;
        FrameRunOptions on; on.herald.on = true;
        FrameRunOptions blind = on; blind.herald.use_in_decoder = false;
        FrameRunOptions perfect = on; perfect.herald.fidelity = 1; perfect.herald.false_rate = 0;
        FrameRunOptions none = on; none.herald.fidelity = 0; none.herald.false_rate = 0;
        FrameRunOptions det = on; det.herald.footprint = false; det.herald.touch_factor = 0.4;
        const auto rb = run_memory_frame(M, shots, 515, blind), ru = run_memory_frame(M, shots, 515, on);
        const auto rp = run_memory_frame(M, shots, 515, perfect), rn = run_memory_frame(M, shots, 515, none);
        const auto rd = run_memory_frame(M, shots, 515, det);
        FrameRunOptions ufo = on; ufo.method = DecodeMethod::UnionFind;
        FrameRunOptions ufb = blind; ufb.method = DecodeMethod::UnionFind;
        const auto rub = run_memory_frame(M, shots, 515, ufb), ruu = run_memory_frame(M, shots, 515, ufo);
        std::printf("  d=5, 10 rounds, %ld shots: %.2f leakage events, %.2f heralds per shot (%.0f%% leaked); perfect heralds %.2f (%.0f%% leaked), none %.2f\n",
                    shots, ru.leak_events_per_shot, ru.heralds_per_shot, 100 * ru.herald_true_frac, rp.heralds_per_shot, 100 * rp.herald_true_frac, rn.heralds_per_shot);
        std::printf("  same syndromes: exact matching %ld failures without heralds, %ld with (footprint rule), %ld with the detector rule; union-find %ld -> %ld\n",
                    rb.logical_errors, ru.logical_errors, rd.logical_errors, rub.logical_errors, ruu.logical_errors);
        CHECK(rp.herald_true_frac == 1.0 && rn.heralds_per_shot == 0.0 && ru.herald_true_frac > 0.7 && ru.herald_true_frac < 1.0,
              "herald sampling (perfect: %.3f leaked, none: %.3f per shot, default: %.3f leaked)", rp.herald_true_frac, rn.heralds_per_shot, ru.herald_true_frac);
        CHECK(10 * ru.logical_errors < 9 * rb.logical_errors, "heralds do not lower the logical error by 10%% (%ld vs %ld failures)", ru.logical_errors, rb.logical_errors);
        CHECK(10 * ruu.logical_errors < 9 * rub.logical_errors, "heralds do not help the union-find decoder by 10%% (%ld vs %ld failures)", ruu.logical_errors, rub.logical_errors);
    }
}

// ---------------------------------------------------------------- impact injection and veto
static void test_impact_veto() {
    std::puts("[impact veto] per-shot impact injection (deterministic, separate stream), veto calibration, residual floor");
    const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
    const auto M = prepare_memory(D, R, nm, 8);
    const long shots = 20000;
    // 1. an impact with no excess noise changes nothing: the injection draws come from their own stream
    FrameRunOptions clean;
    FrameRunOptions null_hit; null_hit.impact.p_shot = 0.5; null_hit.impact.burst.t1_peak_us = 0; null_hit.impact.burst.tphi_peak_us = 0;
    const auto r0 = run_memory_frame(M, shots, 61, clean), rn = run_memory_frame(M, shots, 61, null_hit);
    const double fh = double(rn.impacts) / double(shots);
    std::printf("  impacts without excess noise in %.3f of shots: %ld vs %ld failures, detection %.6f vs %.6f\n", fh, rn.logical_errors, r0.logical_errors,
                rn.detection_rate, r0.detection_rate);
    CHECK(rn.logical_errors == r0.logical_errors && rn.detection_rate == r0.detection_rate && rn.mean_defects == r0.mean_defects,
          "impact injection disturbs the shot's own noise stream");
    CHECK(std::abs(fh - 0.5) < 4 * std::sqrt(0.25 / double(shots)), "impact rate %.4f, expected 0.5", fh);
    // 2. veto calibrated on burst-free shots holds its false-veto rate on fresh burst-free shots
    VetoSpec V;
    const auto cal = calibrate_veto(M, 40000, 63, 2e-3, V);
    V.on = true; V.threshold = cal.threshold;
    FrameRunOptions vclean; vclean.veto = V;
    const auto rf = run_memory_frame(M, 40000, 65, vclean);
    const double fv = double(rf.discarded) / double(rf.shots);
    std::printf("  veto (%d rounds x radius %.0f): threshold %d, false-veto rate %.2e on the calibration shots, %.2e on fresh ones (target 2e-3)\n",
                V.window_rounds, V.radius, V.threshold, cal.false_rate, fv);
    CHECK(cal.false_rate <= 2e-3 && fv < 2e-3 + 4 * std::sqrt(2e-3 / 40000.0), "false-veto rate %.2e (calibration %.2e)", fv, cal.false_rate);
    // 3. chip-wide T1 impacts in 5% of shots: the veto catches most and brings the kept error back near the clean one
    FrameRunOptions inj; inj.impact.p_shot = 0.05;
    FrameRunOptions vet = inj; vet.veto = V;
    const auto ri = run_memory_frame(M, shots, 67, inj), rv = run_memory_frame(M, shots, 67, vet), rc = run_memory_frame(M, shots, 67, vclean);
    const double caught = double(rv.impacts_vetoed) / double(std::max(rv.impacts, 1L));
    std::printf("  %ld chip-wide impacts: %.0f%% caught; eps %.5f (no impacts), %.5f (impacts, no veto), %.5f (impacts, veto; %.1f%% discarded)\n",
                rv.impacts, 100 * caught, rc.eps_kept, ri.eps_per_round, rv.eps_kept, 100.0 * double(rv.discarded) / double(shots));
    std::printf("  failures in impacted shots: %ld without the veto, %ld kept by it\n", ri.errors_impacted, rv.errors_impacted_kept);
    CHECK(caught > 0.6, "veto catches only %.0f%% of chip-wide impacts", 100 * caught);
    // (impacts late in a shot leave too few rounds to be seen: the residual excess comes from those)
    CHECK(ri.eps_per_round > 1.5 * rc.eps_kept && rv.eps_kept - rc.eps_kept < 0.3 * (ri.eps_per_round - rc.eps_kept),
          "veto does not remove most of the impact excess (%.5f, %.5f, %.5f)", rc.eps_kept, ri.eps_per_round, rv.eps_kept);
    // 4. a local impact (sigma 1 lattice unit) does less damage than a chip-wide one
    FrameRunOptions loc = inj; loc.impact.burst.radius = 1.0;
    const auto rl = run_memory_frame(M, shots, 67, loc);
    std::printf("  failures per impact: chip-wide %.3f, local (sigma 1) %.3f\n", double(ri.errors_impacted) / double(ri.impacts), double(rl.errors_impacted) / double(rl.impacts));
    CHECK(rl.errors_impacted * ri.impacts < ri.errors_impacted * rl.impacts, "a local impact is not milder than a chip-wide one");
    // 5. the floor over the burst profile with the veto (d = 3, gap-engineered dephasing burst, 1 ms)
    {
        const auto D3 = surface_chip(3); const auto R3 = analyze(D3); const auto nm3 = noise_model(D3, R3);
        BurstSpec B; B.tau_ms = 1; B.t1_peak_us = 0; B.tphi_peak_us = 0.1;
        VetoSpec V3; V3.threshold = calibrate_veto(prepare_memory(D3, R3, nm3, 6), 20000, 69, 2e-3, V3).threshold;
        const auto bv = burst_floor_veto(D3, R3, nm3, B, 6, 6000, 71, V3, 'X');
        std::printf("  d=3 dephasing burst: floor %.2e without the veto, %.2e with shot-by-shot discard (%.3f ms discarded per impact); latched:",
                    bv.floor_per_round, bv.floor_per_round_veto, bv.discarded_ms);
        bool mono = true;
        for (std::size_t i = 0; i < bv.latched.size(); ++i) {
            std::printf(" %.0ftau %.1e", bv.latched[i].hold_tau, bv.latched[i].floor_per_round);
            if (i && bv.latched[i].floor_per_round > bv.latched[i - 1].floor_per_round) mono = false;
        }
        std::printf("\n");
        CHECK(bv.floor_per_round_veto <= bv.floor_per_round && bv.discarded_ms > 0 && mono && bv.latched.back().floor_per_round < 0.01 * bv.floor_per_round,
              "veto floor %.2e vs %.2e, discarded %.3f ms, latched monotone %d", bv.floor_per_round_veto, bv.floor_per_round, bv.discarded_ms, int(mono));
    }
}

// ---------------------------------------------------------------- streaming union-find
static void test_streaming_uf() {
    std::puts("[streaming] sliding-window union-find: clears the syndrome, one window = batch, logical error near batch, latency per round");
    long syndromes = 0, uncleared = 0, singles = 0, single_wrong = 0;
    double p_wrong = 0, p_all = 0;
    // 1. corrections clear the syndrome; single faults the batch decoder gets right are decoded right
    for (int d : {3, 5}) {
        const auto D = surface_chip(d); const auto R = analyze(D); const auto nm = noise_model(D, R);
        const auto M = prepare_memory(D, R, nm, 9);
        const int nd = int(M.exp.detectors.size());
        for (auto [W, C] : std::vector<std::pair<int, int>>{{2, 1}, {4, 2}, {6, 3}}) {
            const StreamingUnionFind S(nd, M.dem.edges, M.exp.detector_round, W, C);
            StreamScratch ss; DecodeScratch ws;
            Xoshiro256 rng(77 + std::uint64_t(d * 10 + W));
            std::vector<std::uint8_t> on(static_cast<std::size_t>(nd)), got(static_cast<std::size_t>(nd));
            std::vector<int> def;
            for (int trial = 0; trial < 1000; ++trial) {
                std::fill(on.begin(), on.end(), 0);
                if (trial % 2) { for (int k = 0; k < nd; ++k) on[std::size_t(k)] = rng.uniform() < 0.08; }
                else for (const auto& e : M.dem.edges) if (rng.uniform() < 3 * e.p) { on[std::size_t(e.a)] ^= 1; if (e.b >= 0) on[std::size_t(e.b)] ^= 1; }
                def.clear(); for (int k = 0; k < nd; ++k) if (on[std::size_t(k)]) def.push_back(k);
                S.decode(def, ss);
                std::fill(got.begin(), got.end(), 0);
                for (auto [a, b] : ss.committed) { got[std::size_t(a)] ^= 1; if (b >= 0) got[std::size_t(b)] ^= 1; }
                ++syndromes; if (got != on) ++uncleared;
            }
            for (const auto& f : enumerate_faults(M.frame, M.exp)) {
                if (f.dets.empty() || f.dets.size() > 2) continue;
                if (M.decoder->decode(f.dets, ws, DecodeMethod::UnionFind) != int(f.obs)) continue;
                ++singles; p_all += f.p;
                if (S.decode(f.dets, ss) != int(f.obs)) { ++single_wrong; p_wrong += f.p; }
            }
        }
    }
    std::printf("  %ld syndromes (d = 3, 5; windows 2/1, 4/2, 6/3 rounds): %ld not cleared; %ld single faults: %ld decoded wrongly "
                "(%.1e of their total probability)\n", syndromes, uncleared, singles, single_wrong, p_wrong / std::max(p_all, 1e-300));
    CHECK(uncleared == 0 && single_wrong == 0, "streaming union-find: %ld uncleared syndromes, %ld single faults wrong (probability share %.1e)",
          uncleared, single_wrong, p_wrong / std::max(p_all, 1e-300));
    // 2. logical error against batch union-find on the same syndromes (d = 5, 15 rounds)
    const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
    const auto M = prepare_memory(D, R, nm, 15);
    const int nd = int(M.exp.detectors.size());
    const long shots = 30000;
    FrameRunOptions bo; bo.method = DecodeMethod::UnionFind;
    const auto rb = run_memory_frame(M, shots, 811, bo);
    const StreamingUnionFind whole(nd, M.dem.edges, M.exp.detector_round, 17, 16);   // one window: the batch decoder
    FrameRunOptions wo; wo.stream = &whole;
    const auto rw = run_memory_frame(M, shots, 811, wo);
    std::printf("  d=5, 15 rounds, %ld shots: batch union-find %ld failures; one window over the whole shot %ld\n", shots, rb.logical_errors, rw.logical_errors);
    CHECK(whole.n_windows() == 1 && rw.logical_errors == rb.logical_errors, "a single window does not reproduce batch union-find (%ld vs %ld)", rw.logical_errors, rb.logical_errors);
    double worst = 0;
    for (auto [W, C] : std::vector<std::pair<int, int>>{{2, 1}, {3, 1}, {4, 2}, {6, 3}, {10, 5}}) {
        const StreamingUnionFind S(nd, M.dem.edges, M.exp.detector_round, W, C);
        FrameRunOptions so; so.stream = &S;
        const auto rs = run_memory_frame(M, shots, 811, so);
        const double ratio = double(rs.logical_errors) / double(std::max(rb.logical_errors, 1L));
        if (W >= 4 && W >= 2 * C) worst = std::max(worst, ratio);
        std::printf("  window %2d / commit %d rounds (%d windows): %ld failures (x%.2f of batch); per window %.2f us mean, %.1f us max -> %.2f us per committed round\n",
                    W, C, S.n_windows(), rs.logical_errors, ratio, rs.stream_window_us_mean, rs.stream_window_us_max, rs.stream_window_us_mean / C);
    }
    CHECK(worst < 1.25, "streaming union-find with window >= 4 rounds and >= 2 x commit is %.2fx batch union-find's logical error", worst);
}

// ---------------------------------------------------------------- v0.4: memory in both bases
static void test_memory_bases() {
    std::puts("[memory-X] X-basis memory: determinism, distance, logical operators (exact emulator), agreement with the Z basis");
    for (int d : {3, 5}) {
        const auto D = surface_chip(d); const auto R = analyze(D); const auto nm = noise_model(D, R);
        auto quiet = nm; quiet.disable("all");
        const auto Q = prepare_memory(D, R, quiet, 3, 'X');
        const auto r0 = run_memory_frame(Q, 500, 1);
        const auto M = prepare_memory(D, R, nm, d == 3 ? 6 : 4, 'X');
        DetectorErrorModel U = M.dem; for (auto& e : U.edges) e.p = 0.01;
        MatchingDecoder dec(U);
        const auto faults = enumerate_faults(M.frame, M.exp);
        int wrong = 0; DecodeScratch ws;
        for (const auto& f : faults) wrong += dec.decode(f.dets, ws) != int(f.obs);
        std::printf("  d=%d memory-X: noiseless failures %ld, detection %.3g; %zu single faults, %d uncorrected; hyperedges %d, undetectable logicals %d\n",
                    d, r0.logical_errors, r0.detection_rate, faults.size(), wrong, M.dem.hyperedge_faults, M.dem.undetectable_logical);
        CHECK(r0.logical_errors == 0 && r0.detection_rate == 0, "noiseless memory-X is not deterministic");
        CHECK(M.dem.hyperedge_faults == 0 && M.dem.undetectable_logical == 0, "memory-X DEM is not graph-like");
        CHECK(wrong == 0, "memory-X: %d single faults uncorrected (full circuit distance needs 0)", wrong);
    }
    // Logical operators, checked with the exact state-vector emulator: a chain of Z along the logical-Z row (or of X
    // along the logical-X column), applied between two rounds, fires no detector; it flips the observable of the
    // other basis and leaves its own alone.
    {
        const auto D = surface_chip(3); const auto R = analyze(D);
        auto nm = noise_model(D, R); nm.disable("all");
        auto chain = [&](char basis, char pauli) {
            const SurfaceCode S = rotated_surface_code(3);
            MemoryExperiment E = memory_experiment(S, 3, basis);
            auto& gs = E.circuit.gates;
            std::size_t i = 0;
            while (gs[i].op != Op::MEASURE) ++i;                     // the measure-qubit readout that ends round 0
            while (gs[i].op != Op::RESET) ++i;                       // their resets
            while (i < gs.size() && gs[i].op == Op::RESET) ++i;      // first gate of round 1
            std::vector<Gate> ins;
            for (int k : (pauli == 'Z' ? S.logical_z : S.logical_x)) {
                Gate g; g.op = Op::U; g.q = {S.data[std::size_t(k)].qubit}; g.u = pauli == 'Z' ? gates::Z() : gates::X(); g.name = pauli == 'Z' ? "z" : "x";
                ins.push_back(g);
            }
            gs.insert(gs.begin() + std::ptrdiff_t(i), ins.begin(), ins.end());
            CompileOptions co; co.layout = "trivial";
            const auto prog = compile(E.circuit, chip_graph(D, R), co);
            const auto recs = run_records(prog, nm, 6, 5, false);
            int fired = 0, flipped = 0;
            for (const auto& rc : recs) {
                for (const auto& det : E.detectors) { std::uint8_t v = 0; for (int c : det) v ^= rc[std::size_t(c)]; fired += v; }
                std::uint8_t o = 0; for (int c : E.observable) o ^= rc[std::size_t(c)];
                flipped += o;
            }
            return std::make_pair(fired, flipped);
        };
        const auto xz = chain('X', 'Z'), xx = chain('X', 'X'), zx = chain('Z', 'X'), zz = chain('Z', 'Z');
        std::printf("  logical chains on 6 exact shots (detectors fired, observable flips): memory-X + Z_L %d,%d; memory-X + X_L %d,%d; memory-Z + X_L %d,%d; memory-Z + Z_L %d,%d\n",
                    xz.first, xz.second, xx.first, xx.second, zx.first, zx.second, zz.first, zz.second);
        CHECK(xz.first == 0 && xz.second == 6 && zx.first == 0 && zx.second == 6, "a logical operator must flip the conjugate memory without firing detectors");
        CHECK(xx.first == 0 && xx.second == 0 && zz.first == 0 && zz.second == 0, "a logical operator must act trivially on its own memory");
    }
    const auto D = surface_chip(3); const auto R = analyze(D);
    // with the full noise model the two bases agree to within statistics and a modest asymmetry
    const auto nf = noise_model(D, R);
    const auto fz = run_memory_frame(prepare_memory(D, R, nf, 10, 'Z'), 40000, 5);
    const auto fx = run_memory_frame(prepare_memory(D, R, nf, 10, 'X'), 40000, 5);
    std::printf("  full noise: memory-Z eps %.4f%%, memory-X eps %.4f%%\n", 100 * fz.eps_per_round, 100 * fx.eps_per_round);
    CHECK(fx.eps_per_round > 0.6 * fz.eps_per_round && fx.eps_per_round < 1.6 * fz.eps_per_round, "X and Z memories disagree by more than 60%%");
    // Error bar of the fitted logical error per round: against the scatter of the fit over synthetic experiments drawn
    // from binomial statistics, and against linear propagation through the fit by finite differences.
    {
        const std::vector<int> rounds{5, 10, 15, 20};
        const double eps = 2e-3, A = 0.98; const long N = 100000;
        auto make = [&](const std::vector<double>& p) {
            std::vector<MemoryResult> rs;
            for (std::size_t i = 0; i < rounds.size(); ++i) {
                MemoryResult r; r.rounds = rounds[i]; r.shots = N; r.p_logical = p[i];
                r.p_logical_sem = std::sqrt(p[i] * (1 - p[i]) / double(N)); r.eps_per_round = eps_from_PL(p[i], rounds[i]);
                rs.push_back(r);
            }
            return rs;
        };
        std::vector<double> p0;
        for (int r : rounds) p0.push_back(0.5 * (1 - A * std::pow(1 - 2 * eps, r)));
        const auto base = make(p0);
        const double err = fit_eps_per_round_err(base);
        double lin = 0;
        for (std::size_t i = 0; i < p0.size(); ++i) {
            auto up = p0, dn = p0; const double h = 1e-3 * base[i].p_logical_sem;
            up[i] += h; dn[i] -= h;
            const double dedp = (fit_eps_per_round(make(up)) - fit_eps_per_round(make(dn))) / (2 * h);
            lin += std::pow(dedp * base[i].p_logical_sem, 2);
        }
        lin = std::sqrt(lin);
        std::mt19937_64 rng(17);
        const int reps = 4000; double m1 = 0, m2 = 0;
        for (int k = 0; k < reps; ++k) {
            std::vector<double> p;
            for (double q : p0) p.push_back(double(std::binomial_distribution<long>(N, q)(rng)) / double(N));
            const double e = fit_eps_per_round(make(p)); m1 += e; m2 += e * e;
        }
        m1 /= reps; const double scatter = std::sqrt(m2 / reps - m1 * m1);
        const auto& last = base.back();
        const double last_only = last.p_logical_sem / last.rounds / std::pow(1 - 2 * last.p_logical, double(last.rounds - 1) / last.rounds);
        std::printf("  fit error: fitted eps %.5f%% (true %.5f%%); error bar %.3e, scatter of %d synthetic fits %.3e, linear propagation %.3e; last point alone %.3e\n",
                    100 * fit_eps_per_round(base), 100 * eps, err, reps, scatter, lin, last_only);
        CHECK(std::abs(fit_eps_per_round(base) / eps - 1) < 1e-9, "the fit does not recover the logical error per round of exact data");
        CHECK(std::abs(err / lin - 1) < 1e-4, "fit error bar %.4e vs linear propagation %.4e", err, lin);
        CHECK(std::abs(err / scatter - 1) < 0.06, "fit error bar %.4e vs scatter of synthetic fits %.4e", err, scatter);
        const std::vector<MemoryResult> one{base.back()};
        CHECK(std::abs(fit_eps_per_round_err(one) / last_only - 1) < 1e-12, "single-run error bar");
    }
}

// ---------------------------------------------------------------- v0.4: correlated bursts
static void test_bursts() {
    std::puts("[bursts] correlated error bursts: excess rates, severity ladder, logical-error floor");
    const auto D = surface_chip(3); const auto R = analyze(D); const auto nm = noise_model(D, R);
    BurstSpec B;                                                    // 0.1 per s, 25 ms, peak excess T1 1 us
    const auto n0 = burst_noise(nm, B, 0.0), n1 = burst_noise(nm, B, 1.0), nh = burst_noise(nm, B, 0.5);
    double e0 = 0, e1 = 0, eh = 0;
    for (std::size_t i = 0; i < nm.T1_ns.size(); ++i) {
        e0 = std::max(e0, std::abs(n0.T1_ns[i] / nm.T1_ns[i] - 1));
        e1 = std::max(e1, std::abs(1.0 / n1.T1_ns[i] - (1.0 / nm.T1_ns[i] + 1.0 / 1000.0)) * nm.T1_ns[i]);
        eh = std::max(eh, std::abs(1.0 / nh.T1_ns[i] - (1.0 / nm.T1_ns[i] + 0.5 / 1000.0)) * nm.T1_ns[i]);
    }
    CHECK(e0 < 1e-12 && e1 < 1e-9 && eh < 1e-9, "burst_noise excess decay rate (errors %.1e %.1e %.1e)", e0, e1, eh);
    CHECK(n1.Tphi_ns == nm.Tphi_ns, "a T1 burst must leave pure dephasing alone");
    const auto b = burst_floor(D, R, nm, B, 6, 20000, 9);
    bool mono = true;
    for (std::size_t i = 0; i + 1 < b.curve.size(); ++i) if (b.curve[i + 1].eps > b.curve[i].eps + 3 * (b.curve[i].eps_sem + b.curve[i + 1].eps_sem)) mono = false;
    std::printf("  ladder of %zu severities: eps %.4f at the peak -> %.5f at the last point (quiet %.5f); P(fail) %.3f, floor %.2e per round, unprotected %.0f ms\n",
                b.curve.size(), b.curve.front().eps, b.curve.back().eps, b.eps0, b.p_fail, b.floor_per_round, b.dead_time_ms);
    CHECK(mono && b.curve.front().eps > 20 * b.eps0, "logical error must rise with burst severity");
    CHECK(std::abs(b.p_fail - 0.5) < 1e-6, "a 25 ms burst randomises the logical qubit");
    CHECK(std::abs(b.floor_per_round - B.rate_hz * b.round_ns * 1e-9 * b.p_fail) < 1e-18, "floor = rate x round time x P(fail)");
    CHECK(b.dead_time_ms > B.tau_ms && b.dead_time_ms < 12 * B.tau_ms, "unprotected time should be a few recovery times (%.1f ms)", b.dead_time_ms);
    // the same burst a million times shorter costs a millionth of the flips: the integral is linear in the duration
    BurstSpec S = B; S.tau_ms = B.tau_ms * 1e-6;
    const auto bs = burst_floor(D, R, nm, S, 6, 20000, 9);
    std::printf("  25 ns burst: expected logical flips %.2e (25 ms burst: %.2e), P(fail) %.2e\n", bs.rounds_lost, b.rounds_lost, bs.p_fail);
    CHECK(std::abs(bs.rounds_lost / b.rounds_lost - 1e-6) < 1e-9 && bs.p_fail < 0.05, "burst integral scales with the recovery time");
}

// ---------------------------------------------------------------- v0.4: measured data -> model -> hardware gate
static void test_characterisation() {
    std::puts("[hardware gate] characterisation file round trip, measured-parameter model, gate evaluation on a virtual chip");
    const auto D = surface_chip(3); auto R = analyze(D);
    {   // give the pairs distinct control errors and leakage so every path is exercised
        int k = 0;
        for (auto& p : R.pairs) if (p.designed) { p.err_2q_ctrl = 1e-3 + 1e-4 * (k % 5); p.leak_2q = 5e-5 * (1 + k % 3); p.leak_qubit = (k % 2) ? p.a : p.b; ++k; }
    }
    // (a) a noiseless, scatter-free "measurement" of the design must give the design's own noise model back
    SynthOptions exact; exact.t1_sigma = exact.tphi_sigma = exact.ro_sigma = exact.cz_sigma = exact.leak_sigma = exact.thermal_sigma = 0;
    exact.tls_fraction = 0; exact.zz_sigma_kHz = 0; exact.est_noise = 0; exact.zz_est_kHz = 0; exact.rounds = {4}; exact.shots = 2000; exact.both_bases = false;
    const auto C0 = synthesize_characterisation(D, R, exact);
    const auto text = [&] { std::ostringstream os; characterisation_to_json(C0).dump(os); return os.str(); }();
    const auto C1 = characterisation_from_json(Json::parse(text));
    CHECK(C1.qubits.size() == D.qubits.size() && C1.pairs.size() == C0.pairs.size() && C1.memory.size() == 1 && C1.source == "synthetic", "file round trip: sizes");
    const auto MM = model_from_measurement(D, R, C1);
    const auto ref = noise_model(D, R);
    double eT1 = 0, eTp = 0, eRo = 0, eTh = 0, e2 = 0, eLk = 0, eZZ = 0;
    for (std::size_t i = 0; i < ref.T1_ns.size(); ++i) {
        eT1 = std::max(eT1, std::abs(MM.nm.T1_ns[i] / ref.T1_ns[i] - 1));
        eTp = std::max(eTp, std::isfinite(ref.Tphi_ns[i]) ? std::abs(MM.nm.Tphi_ns[i] / ref.Tphi_ns[i] - 1) : (std::isfinite(MM.nm.Tphi_ns[i]) ? 1.0 : 0.0));
        eRo = std::max({eRo, std::abs(MM.nm.ro01[i] - ref.ro01[i]), std::abs(MM.nm.ro10[i] - ref.ro10[i])});
        eTh = std::max(eTh, std::abs(MM.nm.p_thermal[i] - ref.p_thermal[i]));
    }
    for (const auto& [key, v] : ref.err_2q_pair) e2 = std::max(e2, std::abs(MM.nm.err_2q_pair.at(key) - v));
    for (const auto& [key, v] : ref.leak_cz) { const auto& m = MM.nm.leak_cz.at(key); eLk = std::max(eLk, std::abs(m.second - v.second) + (m.first == v.first ? 0.0 : 1.0)); }
    for (const auto& [key, v] : ref.zz_GHz) eZZ = std::max(eZZ, std::abs(MM.nm.zz_GHz.at(key) - v));
    std::printf("  measured-parameter model vs design: T1 %.1e, T_phi %.1e, readout %.1e, thermal %.1e, CZ control %.1e, leakage %.1e, ZZ %.1e, 1q control %.1e\n",
                eT1, eTp, eRo, eTh, e2, eLk, eZZ, std::abs(MM.nm.err_1q_ctrl - ref.err_1q_ctrl));
    CHECK(eT1 < 1e-9 && eTp < 1e-6 && eRo < 1e-12 && eTh < 1e-12, "coherence and readout parameters do not round-trip");
    CHECK(e2 < 1e-12 && eLk < 1e-15 && eZZ < 1e-15, "pair parameters do not round-trip");
    CHECK(std::abs(MM.nm.err_1q_ctrl - ref.err_1q_ctrl) < 1e-12 && std::abs(MM.nm.reset_err - ref.reset_err) < 1e-12, "single-qubit control / reset error do not round-trip");
    CHECK(MM.qubits_measured == int(D.qubits.size()) && MM.pairs_measured == MM.pairs_designed, "measured counts");
    // (b) a virtual chip with fabrication-like scatter passes the model-vs-measurement criterion ...
    SynthOptions so; so.seed = 3; so.shots = 20000;
    const auto Cv = synthesize_characterisation(D, R, so);
    const auto G = evaluate_hardware_gate("alpha", D, R, Cv, 20000, 77);
    double ratio = 0; int n_eval = 0;
    for (const auto& c : G.checks) { n_eval += c.evaluated; if (c.name.rfind("Model vs measurement", 0) == 0) ratio = c.value; }
    std::printf("  virtual chip: %d of %zu criteria evaluated, %d met; model vs measurement %.3f (Z and X, 3 round counts each)\n", n_eval, G.checks.size(), G.passed, ratio);
    CHECK(G.missing == 0 && n_eval == int(G.checks.size()) && G.comparisons.size() == 2, "every Alpha criterion should be evaluated from a full data file");
    CHECK(ratio >= 1.0 && ratio < 1.25, "model with measured parameters should reproduce the measured logical error (ratio %.3f)", ratio);
    // ... and fails it when an error source acts during the experiment that the parameter list does not contain
    so.hidden_dephasing_us = 8;
    const auto Gh = evaluate_hardware_gate("alpha", D, R, synthesize_characterisation(D, R, so), 20000, 77);
    double ratio_h = 0; for (const auto& c : Gh.checks) if (c.name.rfind("Model vs measurement", 0) == 0) ratio_h = c.value;
    std::printf("  hidden dephasing (8 us): model vs measurement %.2f -> gate %s\n", ratio_h, Gh.pass ? "passed" : "not passed");
    CHECK(ratio_h > 2.0 && !Gh.pass, "a hidden error source must fail the model-vs-measurement criterion");
    // (c) thresholds and missing data
    Characterisation Cb = Cv;
    for (auto& q : Cb.qubits) q.T1_us *= 0.4;                        // median T1 well below 50 us
    for (auto& p : Cb.pairs) p.leak_cz = chz::nan();                 // leakage RB not done
    const auto Gb = evaluate_hardware_gate("alpha", D, R, Cb, 5000, 77);
    bool t1_fail = false, leak_missing = false;
    for (const auto& c : Gb.checks) {
        if (c.name.rfind("Median T1", 0) == 0) t1_fail = c.evaluated && !c.pass;
        if (c.name.rfind("Median CZ leakage", 0) == 0) leak_missing = !c.evaluated;
    }
    CHECK(t1_fail && leak_missing && Gb.missing == 1 && !Gb.pass, "threshold failure and missing data are reported");
    bool threw = false;
    try { characterisation_from_json(Json::parse("{\"schema\": \"something.else\"}")); } catch (const std::exception&) { threw = true; }
    CHECK(threw, "a file with the wrong schema must be rejected");
}

// ---------------------------------------------------------------- v0.4: designs
static void test_designs_v04() {
    std::puts("[designs] readout plan, Beta-1 rev C, Gamma-1, CZ interaction point at the tuned anharmonicity");
    for (int d : {5, 7}) {
        const auto D = d == 5 ? beta1(5) : gamma1(7);
        std::map<int, int> per; double lo = 1e9, hi = 0;
        for (const auto& q : D.qubits) { ++per[q.feedline]; lo = std::min(lo, q.ro.f_GHz); hi = std::max(hi, q.ro.f_GHz); }
        int mx = 0; for (const auto& kv : per) mx = std::max(mx, kv.second);
        const auto R = analyze(D);
        std::printf("  %s: %zu qubits, %zu couplers, %zu feedlines (at most %d resonators), readout band %.2f-%.2f GHz, collisions %d\n",
                    D.name.c_str(), D.qubits.size(), D.couplings.size(), per.size(), mx, lo, hi, R.n_collisions);
        CHECK(int(D.qubits.size()) == 2 * d * d - 1 && int(D.couplings.size()) == 4 * d * (d - 1), "qubit / coupler count at d=%d", d);
        CHECK(mx <= 9 && int(per.size()) == (d == 5 ? 6 : 11), "feedline plan at d=%d", d);
        CHECK(lo > 6.89 && hi < 7.40 && hi < D.coupler.f_max_GHz - 0.5, "readout band at d=%d", d);
        CHECK(R.n_collisions == 0, "frequency collisions at d=%d", d);
    }
    // |11> = |20> solved at the tuned E_J, against the definition and against the idle-anharmonicity estimate
    const auto A = alpha1(3); const auto R = analyze(A);
    double worst_def = 0, shift_min = 1e9, shift_max = -1e9;
    for (const auto& p : R.pairs) {
        if (!p.designed) continue;
        const auto& qa = R.q[std::size_t(A.index_of(p.a))]; const auto& qb = R.q[std::size_t(A.index_of(p.b))];
        const auto& hi = qa.f01 >= qb.f01 ? qa : qb; const auto& lo = qa.f01 >= qb.f01 ? qb : qa;
        const auto fa = transmon_fa(solve_EJ_for_f01(p.cz_interaction_GHz, hi.EC), hi.EC);
        worst_def = std::max(worst_def, std::abs(fa.f01 + fa.alpha - lo.f01));
        const double shift = (p.cz_interaction_GHz - (lo.f01 - hi.alpha)) * 1e3;      // MHz, vs the idle-alpha estimate
        shift_min = std::min(shift_min, shift); shift_max = std::max(shift_max, shift);
    }
    std::printf("  Alpha-1 CZ interaction points: |f01 + alpha - f_partner| <= %.1e GHz; %.2f to %.2f MHz above the idle-alpha estimate\n", worst_def, shift_min, shift_max);
    CHECK(worst_def < 1e-7, "interaction point does not satisfy f01 + alpha = f_partner");
    CHECK(shift_min > 0.5 && shift_max < 6.0, "tuned-anharmonicity correction outside the expected few MHz");
}

// ---------------------------------------------------------------- layout_geometry: DRC-aware cell and mask clean-up logic
static void test_layout_geometry() {
    std::puts("[layout_geometry] bus knob continuity, shorted staircase end, ground-sliver fill (merges ground only, never island metal), metal connectivity, guarded fill");
    using namespace layout;
    auto count = [](const std::vector<DrcMarker>& m, const char* rule) { int n = 0; for (const auto& x : m) n += x.rule.find(rule) != std::string::npos; return n; };
    {   // bus knob: T-bar length above w_bus, retraction below it, continuous at u = w_bus, round trip, never narrower than the strip
        CouplerGeom c;
        for (double u : {40.0, 12.0, 6.0, 3.0, 0.0, -10.0}) {
            set_bus_knob(c, u);
            CHECK(std::abs(bus_knob(c) - u) < 1e-12, "bus knob round trip at u=%g: %g", u, bus_knob(c));
            CHECK(c.bus_tbar() >= c.w_bus - 1e-12, "bus T-bar %g narrower than the strip", c.bus_tbar());
        }
        set_bus_knob(c, c.w_bus); CHECK(std::abs(c.bus_gap() - c.g_c) < 1e-12 && std::abs(c.bus_tbar() - c.w_bus) < 1e-12, "branches meet at u = w_bus");
        set_bus_knob(c, 0.0); CHECK(std::abs(c.bus_gap() - (c.g_c + kBusRetract * c.w_bus)) < 1e-12, "retraction below w_bus");
        c.l_b = 0.075; c.g_b = -1;                                     // a pre-0.4.1 cell file with a sliver T-bar
        XmonParams q;
        const auto E = coupler_and_bus(q, c, 900, 0, 0, 0, true, 200, q.L);
        double narrow = 1e9; for (const auto& r : E.bus) narrow = std::min({narrow, r.w(), r.h()});
        CHECK(narrow >= c.w_bus - 1e-9, "bus drawn with a %.3f um feature", narrow);
    }
    {   // shorted staircase end: no trench under the last square, the one before trimmed to its edges -> no etch slit
        std::vector<Rect> m, h;
        detail::stair(0, 0, 50, 50, m, h, true);
        const auto etch = detail::etch_of(h, m);
        const auto mk = detail::width_space_check(etch, 4, 4, "s");
        std::printf("  shorted staircase: %zu squares, %zu trench squares, %d width + %d space markers\n", m.size(), h.size(), count(mk, "width"), count(mk, "space"));
        CHECK(h.size() + 1 == m.size() && count(mk, "width") == 0 && count(mk, "space") == 0, "shorted staircase end leaves DRC markers");
        // the last square's outer edges (x = 55, y = 55) must border ground, i.e. the short really reaches the plane
        bool etched = false; for (const auto& r : h) etched |= r.contains(55.5, 50) || r.contains(50, 55.5);
        CHECK(!etched, "the shorted square does not touch the ground plane");
    }
    {   // ground sliver between two cut-outs is merged; a metal island in the same gap is left alone; a wide strip is kept
        std::vector<Rect> holes{{0, 0, 20, 20}, {22, 0, 42, 20},           // 2 um ground strip: filled
                                {100, 0, 120, 20}, {130, 0, 150, 20}};     // 10 um ground strip: kept
        const std::vector<Rect> none;
        const int added = detail::fill_ground_slivers(holes, none, 4.0);
        const auto mk = detail::width_space_check(detail::etch_of(holes, none), 4, 4, "f");
        std::printf("  ground-sliver fill: %d rectangle(s) added, %d space markers after\n", added, count(mk, "space"));
        CHECK(added == 1 && mk.empty(), "sliver fill: %d added, %zu markers", added, mk.size());
        bool wide_kept = true; for (const auto& r : holes) if (r.intersects({121, 1, 129, 19})) wide_kept = false;
        CHECK(wide_kept, "a 10 um ground strip was etched");
        std::vector<Rect> h2{{0, 0, 20, 20}, {22, 0, 42, 20}};
        const std::vector<Rect> island{{20, 5, 22, 15}};                   // a 2 um island touching the gap: not ground
        const int added2 = detail::fill_ground_slivers(h2, island, 4.0);
        CHECK(added2 == 0 && h2.size() == 2, "fill touched a gap containing island metal (%d added)", added2);
    }
    {   // metal connectivity: a closed ring of cut-outs encloses a floating ground pocket; an island inside a cut-out is
        // its own component; etch and points outside the outline have none
        const Rect outline{0, 0, 100, 100};
        const std::vector<Rect> ring{{20, 20, 80, 30}, {20, 70, 80, 80}, {20, 30, 30, 70}, {70, 30, 80, 70}};
        auto M = detail::metal_map(outline, ring, 37);       // columns narrower than the ring: joins across column edges
        std::printf("  metal map of a closed ring: %d components (plane %d, pocket %d, etch %d)\n", M.n_comp, M.at(5, 5), M.at(50, 50), M.at(25, 50));
        CHECK(M.n_comp == 2 && M.at(5, 5) != M.at(50, 50) && M.at(25, 50) == -1 && M.at(95, 95) == M.at(5, 5) && M.at(-1, 5) == -1,
              "closed ring: %d components", M.n_comp);
        std::vector<Rect> open = ring; open[3] = {70, 30, 80, 45}; open.push_back({70, 55, 80, 70});      // 10 um opening
        CHECK(detail::metal_map(outline, open, 37).n_comp == 1, "ring with an opening must leave one component");
    }
    {   // guarded sliver fill: a pocket joined to the plane only by a 3 um neck keeps the neck (the DRC reports it); an
        // ordinary 2 um sliver between two cut-outs elsewhere is still merged
        const Rect outline{0, 0, 200, 100};
        std::vector<Rect> holes{{20, 20, 80, 30}, {20, 70, 80, 80}, {20, 30, 30, 70}, {70, 30, 80, 48}, {70, 51, 80, 70},   // neck y 48..51
                                {120, 20, 150, 80}, {152, 20, 180, 80}};                                                 // 2 um sliver
        const auto G = detail::guarded_fill(outline, holes, {}, 4.0);
        const auto mk = detail::width_space_check(detail::etch_of(holes, {}), 4, 4, "g");
        std::printf("  guarded fill: %d kept, %d undone; pocket on the plane: %s; %zu DRC marker(s) left\n", G.kept, G.undone,
                    G.map.at(50, 50) == G.map.at(5, 5) ? "yes" : "no", mk.size());
        CHECK(G.map.at(50, 50) == G.map.at(5, 5), "guarded fill cut the pocket off the plane");
        CHECK(G.undone >= 1 && G.kept >= 1 && mk.size() == 1, "guarded fill: kept %d, undone %d, markers %zu", G.kept, G.undone, mk.size());
        bool merged = false; for (const auto& h : holes) merged |= h.contains(151, 50);
        CHECK(merged, "the 2 um sliver away from the pocket was not merged");
    }
    {   // ground straps: a pocket inside a closed 10 um ring gets one strap across the ring; a strap never spans a qubit
        // island (here a qubit drawn in the ring's left side forces the strap to another side), and a pocket ringed
        // only by a qubit gets none
        const Rect outline{0, 0, 300, 100};
        const std::vector<Rect> ring{{20, 20, 80, 30}, {20, 70, 80, 80}, {20, 30, 30, 70}, {70, 30, 80, 70}};
        std::vector<std::pair<std::string, std::vector<Rect>>> isl{{"Q1", {{22, 32, 28, 68}}}};
        std::vector<Rect> holes = ring;
        for (const auto& r : ring) holes.push_back(r.shift(100, 0));                                         // second ring
        isl.push_back({"Q2", {{121, 77, 179, 79}, {121, 21, 179, 23}, {121, 21, 123, 79}, {177, 21, 179, 79}}});  // qubit ring 1 um inside the outer edge
        std::vector<Rect> metal; for (const auto& [n, rs] : isl) metal.insert(metal.end(), rs.begin(), rs.end());
        const auto e = detail::etch_of(holes, metal);
        const auto M = detail::metal_map(outline, e);
        const auto I = detail::island_index(isl);
        std::vector<char> eligible(std::size_t(M.n_comp), 1);
        for (const auto& [n, rs] : isl) eligible[std::size_t(M.at(rs.front().cx(), rs.front().cy()))] = 0;
        const int plane = M.at(1, 1);
        const auto S = detail::place_ground_straps(M, I, eligible, plane);
        bool over_q = false; for (const auto& st : S) for (const auto& [n, rs] : isl) for (const auto& r : rs) over_q |= st.span.intersects(r);
        const bool p1 = std::any_of(S.begin(), S.end(), [&](const detail::Strap& st) { return M.at(st.foot_a.cx(), st.foot_a.cy()) == M.at(50, 50) || M.at(st.foot_b.cx(), st.foot_b.cy()) == M.at(50, 50); });
        std::printf("  ground straps: %zu placed; first pocket strapped: %s; any strap over a qubit: %s\n", S.size(), p1 ? "yes" : "no", over_q ? "yes" : "no");
        CHECK(S.size() >= 1 && S.size() <= 2 && p1 && !over_q, "ground straps: %zu, pocket %d, over qubit %d", S.size(), int(p1), int(over_q));
    }
    {   // strap feet stand on ground metal only, with kStrapFootEnclosure around them: a shorted line (R9) fills most of a
        // pocket and is the same metal component as the pocket, yet no foot may touch it; only the 20 um band below it
        // can take a foot. The etch is thin (5 um) on the line's side and 60 um wide round the band, so a strap with a
        // foot on the line would be the cheapest even with the line-crossing penalty of its span: the check, not the
        // cost, has to keep the feet off it. The pocket gets two straps, kStrapSeparation apart.
        const Rect outline{0, 0, 260, 220};
        const std::vector<Rect> ring{{40, 40, 220, 100}, {40, 160, 220, 165}, {40, 100, 100, 160}, {160, 100, 220, 160}};
        const std::vector<std::pair<std::string, std::vector<Rect>>> isl{{"R9", {{104, 120, 156, 156}}}};
        const auto M = detail::metal_map(outline, detail::etch_of(ring, {}));
        const auto I = detail::island_index(isl);
        const std::vector<char> eligible(std::size_t(M.n_comp), 1);
        const auto S = detail::place_ground_straps(M, I, eligible, M.at(1, 1));
        bool on_line = false, enclosed = true;
        for (const auto& st : S) for (const Rect& f : {st.foot_a, st.foot_b}) {
            on_line = on_line || f.intersects(isl[0].second[0]);
            for (const auto& r : ring) enclosed = enclosed && !f.grow(detail::kStrapFootEnclosure - 1e-6).intersects(r);
        }
        const double sep = S.size() == 2 ? std::hypot(S[0].span.cx() - S[1].span.cx(), S[0].span.cy() - S[1].span.cy()) : 0.0;
        std::printf("  strap feet beside a shorted line: %zu straps, any foot on the line: %s, feet enclosed: %s, %.0f um apart\n", S.size(), on_line ? "yes" : "no", enclosed ? "yes" : "no", sep);
        CHECK(S.size() == 2 && !on_line && enclosed && sep >= detail::kStrapSeparation, "strap feet: %zu straps, on the line %d, enclosed %d, %.0f um apart", S.size(), int(on_line), int(enclosed), sep);
    }
    {   // the lattice at the cell file's pitch: AF-17's design is at 1050 um; at_pitch to 900 um gives the 900 um lattice to the
        // last bit, and assemble_chip places the qubits at the cells' pitch
        const ChipDesign A = alpha1_v11(3), A900 = alpha1_with_coupling(3, 0.004);
        const ChipDesign S = at_pitch(A, 900);
        bool exact = S.qubits.size() == A900.qubits.size();
        for (std::size_t i = 0; exact && i < S.qubits.size(); ++i) exact = S.qubits[i].x_um == A900.qubits[i].x_um && S.qubits[i].y_um == A900.qubits[i].y_um;
        CellSet cs; cs.pitch = 900;
        const ChipLayout L1 = assemble_chip(A, cs), L0 = assemble_chip(A900, cs);
        bool same = L1.etch.size() == L0.etch.size() && L1.pitch_um == 900 && L1.problems.size() == L0.problems.size();
        for (std::size_t i = 0; same && i < L1.etch.size(); ++i) same = L1.etch[i].x0 == L0.etch[i].x0 && L1.etch[i].y0 == L0.etch[i].y0 && L1.etch[i].x1 == L0.etch[i].x1 && L1.etch[i].y1 == L0.etch[i].y1;
        std::printf("  lattice at the cells' pitch: AF-17 design pitch %.0f um (extended d = 5: %.0f um); at 900 um exact %s, mask the same as the 900 um design %s\n",
                    design_pitch_um(A), design_pitch_um(alpha1_v11(5)), exact ? "yes" : "no", same ? "yes" : "no");
        CHECK(design_pitch_um(A) == 1050 && design_pitch_um(alpha1_v11(5)) == 900 && exact && same, "lattice at the cells' pitch: design %.0f um, exact %d, same mask %d",
              design_pitch_um(A), int(exact), int(same));
    }
}

// The voltage of the owner's open junction per j omega I, averaged over its two arms, without a weight: on a perfect
// conductor the voltage between two points is j omega times the line integral of the vector potential A along the metal,
// and the island carries no net charge, so M_cm = sum q x (integral of A along the metal to the cell), q the charge per
// cell with the island at 1 V. A conductor with a SQUID in the owner's etch is reached through that SQUID (the mean of its two
// arms), all other metal from the ground, which goes on across a ground strap also where a strip runs below it (straps:
// their spans). flux: per cell, used in the owner's etch only. No angle, no stream function of the mode, and nothing of
// the etch beyond its flux: a check of detail::mode_weight by another route (tools/flux_check.py does the same in numpy).
// mismatch: of the integrals between neighbouring cells.
static double open_junction_voltage(const layout::detail::ModeFrame& M, const std::vector<double>& q, const std::vector<double>& flux, double& mismatch,
                                    const std::vector<layout::Rect>& straps = {}) {
    using namespace layout; using namespace layout::detail;
    const int nx = M.nx, ny = M.ny, H = nx / 2 + 1;
    auto at = [&](int i, int j) { return std::size_t((j + ny) % ny) * std::size_t(nx) + std::size_t((i + nx) % nx); };
    std::vector<char> own(M.metal.size(), 0);
    for (const std::size_t c : M.cell) own[c] = 1;
    auto f = [&](int i, int j) { const std::size_t c = at(i, j); return own[c] ? flux[c] : 0.0; };
    std::vector<double> z(M.metal.size());                   // A = curl z at the cells' corners: the flux there is -laplacian z
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) z[at(i, j)] = 0.25 * (f(i, j) + f(i - 1, j) + f(i, j - 1) + f(i - 1, j - 1));
    RealFft2 T(nx, ny);
    std::vector<C2> S(std::size_t(ny) * std::size_t(H));
    T.forward(z, S);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < H; ++i) {
        const double k = 4 - 2 * std::cos(2 * PI * i / nx) - 2 * std::cos(2 * PI * j / ny), g = i + j == 0 ? 0.0 : 1 / k;
        S[std::size_t(j) * std::size_t(H) + std::size_t(i)].re *= g; S[std::size_t(j) * std::size_t(H) + std::size_t(i)].im *= g;
    }
    T.inverse(S, z);
    auto ax = [&](int i, int j) { return z[at(i + 1, j + 1)] - z[at(i + 1, j)]; };      // from cell (i, j) to (i + 1, j)
    auto ay = [&](int i, int j) { return z[at(i, j + 1)] - z[at(i + 1, j + 1)]; };      // from cell (i, j) to (i, j + 1)
    mismatch = 0;
    // the integral of A from `from` to every cell that `inside` admits; the periodic grid is cut opposite the owner
    auto walk = [&](std::pair<int, int> from, auto&& inside) {
        std::vector<double> v(M.metal.size(), std::numeric_limits<double>::quiet_NaN());
        std::vector<std::pair<int, int>> todo{from};
        v[at(from.first, from.second)] = 0;
        for (std::size_t n = 0; n < todo.size(); ++n) {
            const int i = todo[n].first, j = todo[n].second;
            const double v0 = v[at(i, j)];
            auto go = [&](int di, int dj, double d) {
                const int i2 = (i + di + nx) % nx, j2 = (j + dj + ny) % ny;
                if ((di > 0 && i2 == M.ci) || (di < 0 && i == M.ci) || (dj > 0 && j2 == M.cj) || (dj < 0 && j == M.cj) || !inside(at(i2, j2))) return;
                double& t = v[at(i2, j2)];
                if (std::isnan(t)) { t = v0 + d; todo.push_back({i2, j2}); } else mismatch = std::max(mismatch, std::abs(t - v0 - d));
            };
            go(1, 0, ax(i, j)); go(-1, 0, -ax(i - 1, j)); go(0, 1, ay(i, j)); go(0, -1, -ay(i, j - 1));
        }
        return v;
    };
    struct End { std::pair<int, int> ground, metal; double v; };
    auto end = [&](const ModeFrame::Arm& a) {                // from ground to the conductor along the loop's end line: the row's centre line and half of the row's flux
        double v = 0, row = 0;
        for (int k = a.lo; k < a.hi; ++k) v += a.along_x ? ax(k, a.at) : ay(a.at, k);
        for (int k = a.lo + 1; k < a.hi; ++k) row += a.along_x ? f(k, a.at) : f(a.at, k);
        v += (a.along_x ? 0.5 : -0.5) * a.in * row;
        const std::pair<int, int> lo = a.along_x ? std::make_pair(a.lo, a.at) : std::make_pair(a.at, a.lo), hi = a.along_x ? std::make_pair(a.hi, a.at) : std::make_pair(a.at, a.hi);
        return a.up ? End{lo, hi, v} : End{hi, lo, -v};
    };
    GridField frame; frame.nx = nx; frame.ny = ny; frame.x0 = M.x0; frame.y0 = M.y0; frame.h = M.h;
    std::vector<char> strap(M.metal.size(), 0);
    for (const Rect& r : straps) grid_paint(frame, r, strap, char(1));
    const std::vector<double> G = walk(end(M.arms[0]).ground, [&](std::size_t c) { return !own[c] && (M.metal[c] == 1 || M.metal[c] < 0 || strap[c]); });      // A has no flux there: other etch may be crossed
    double V = 0;
    for (std::size_t c = 0; c < q.size(); ++c) if (M.metal[c] == 1 && q[c] != 0) V += q[c] * G[c];
    for (std::size_t k = 0; k < M.arms.size() / 2; ++k) {
        const int who = k == 0 ? 0 : int(k) + 1;
        const End e[2] = {end(M.arms[2 * k]), end(M.arms[2 * k + 1])};
        const std::vector<double> I = walk(e[0].metal, [&](std::size_t c) { return M.metal[c] == who; });
        double v = 0;
        for (const End& x : e) v += 0.5 * (G[at(x.ground.first, x.ground.second)] + x.v - I[at(x.metal.first, x.metal.second)]);
        for (std::size_t c = 0; c < q.size(); ++c) if (M.metal[c] == who && q[c] != 0) V += q[c] * (v + I[c]);
    }
    return V;                                                 // not a number when a charged cell is not reached
}

// M_cm of a grid solve's window again, by open_junction_voltage; the sign is M_cm_signed_pH's
static double window_voltage(const layout::FluxWindow& fw, const layout::FluxGrid& g, double& mismatch) {
    double left = 0;
    const std::vector<double> q = layout::detail::mode_charge(fw.mode, g, left);
    std::vector<double> flux(q.size(), 0.0);
    for (std::size_t k = 0; k < fw.mode.cell.size(); ++k) flux[fw.mode.cell[k]] = fw.cell_flux_pH[k];
    return open_junction_voltage(fw.mode, q, flux, mismatch, fw.straps) * fw.loop_sign;
}

// ---------------------------------------------------------------- layout_checks: the connectivity, ground, flux and control-line checks on synthetic layouts
static void test_layout_checks() {
    std::puts("[layout_checks] junction ownership, ground quality (plane metal, straps, bumps), flux coupling by duality, control-line window and formulas, qubit cell and launcher");
    using namespace layout;
    // a synthetic mask: islands inside cut-outs, etch = cut-outs minus island metal
    auto finish = [](ChipLayout& L) {
        std::vector<Rect> metal; for (const auto& [n, rs] : L.islands) metal.insert(metal.end(), rs.begin(), rs.end());
        L.etch = detail::etch_of(L.holes, metal);
        analyze_connectivity(L);
    };
    {   // (1) junction ownership. Q1 sits in a cut-out of the plane; C2-3 sits in the etch ring around an enclosed pocket
        // of ground; XY1 is an open line in its own cut-out.
        ChipLayout B; B.outline = {0, 0, 400, 200};
        B.islands = {{"Q1", {{40, 80, 80, 120}}}, {"C2-3", {{214, 90, 226, 110}}}, {"XY1", {{330, 90, 350, 110}}}};
        B.holes = {{20, 60, 100, 140}, {210, 60, 300, 80}, {210, 120, 300, 140}, {210, 80, 240, 120}, {280, 80, 300, 120}, {320, 80, 360, 120}};
        const Rect jq{80, 96, 100, 104}, jc{226, 98, 240, 102}, jx{350, 98, 360, 102};          // Q1 -> plane, C2-3 -> pocket, XY1 -> plane
        const detail::Strap s1{{250, 60, 260, 90}, {250, 80, 260, 90}, {250, 50, 260, 60}, 0, 0};   // pocket -> plane across the ring's bottom side
        const detail::Strap s2{{250, 110, 260, 150}, {250, 110, 260, 120}, {250, 140, 260, 150}, 0, 0};  // and across its top side
        {   // one SQUID on the qubit: lands, on plane metal
            ChipLayout L = B; L.jj = {jq}; L.jj_owner = {0}; finish(L);
            CHECK(L.conn.junctions_landed == 1 && L.conn.qubit_squids == 1 && L.conn.qubit_squids_on_plane == 1 && L.conn.floating_ground == 1,
                  "junction Q1 -> plane: landed %d, on plane %d/%d, floating %d", L.conn.junctions_landed, L.conn.qubit_squids_on_plane, L.conn.qubit_squids, L.conn.floating_ground);
            CHECK(L.conn.junction_owner_errors == 1, "C2-3 has no junction: owner errors %d (expected 1)", L.conn.junction_owner_errors);
        }
        {   // the same region owned by the other island: on the wrong island
            ChipLayout L = B; L.jj = {jq}; L.jj_owner = {1}; finish(L);
            CHECK(L.conn.junctions_landed == 0 && L.conn.junction_owner_errors == 1, "junction on the wrong island: landed %d, owner errors %d", L.conn.junctions_landed, L.conn.junction_owner_errors);
        }
        {   // between a line and the plane: an XY line cannot own a junction, and a qubit does not own a junction that misses it
            ChipLayout L = B; L.jj = {jq, jx}; L.jj_owner = {0, 2}; finish(L);
            CHECK(L.conn.junctions_landed == 1 && L.conn.junction_owner_errors == 2, "junction owned by a line: landed %d of 2, owner errors %d", L.conn.junctions_landed, L.conn.junction_owner_errors);
            L.jj_owner = {0, 1}; finish(L);
            CHECK(L.conn.junctions_landed == 1 && L.conn.junction_owner_errors == 0 && !L.conn.nets_clean(), "junction between a line and the plane: landed %d of 2", L.conn.junctions_landed);
        }
        {   // two junctions on one island, none on the other
            ChipLayout L = B; L.jj = {jq, {80, 106, 100, 112}}; L.jj_owner = {0, 0}; finish(L);
            CHECK(L.conn.junction_owner_errors == 2, "two junctions on Q1, none on C2-3: owner errors %d", L.conn.junction_owner_errors);
        }
        {   // onto a floating fragment: not landed; the 0.4 rule (two different components) would have accepted it
            ChipLayout L = B; L.jj = {jq, jc}; L.jj_owner = {0, 1}; finish(L);
            CHECK(L.conn.junctions_landed == 1 && L.conn.floating_ground == 1 && !L.conn.nets_clean(), "junction onto a floating fragment: landed %d of 2", L.conn.junctions_landed);
            // (2) the pocket reached through one strap: a net, but one cut strap away from floating
            L.straps = {s1}; finish(L);
            const auto g1 = L.grounds.back();
            CHECK(L.conn.nets_clean() && L.conn.junctions_landed == 2 && L.conn.coupler_squids_on_plane == 0 && L.conn.fragments_on_one_strap == 1 &&
                  L.conn.cut_straps == 1 && L.conn.max_strap_depth == 1 && !L.conn.ground_ok() && L.conn.clean() == L.conn.nets_clean(),   // report-only: clean() is the nets
                  "pocket on one strap: nets %d, on one strap %d, cut straps %d, ground ok %d", int(L.conn.nets_clean()), L.conn.fragments_on_one_strap, L.conn.cut_straps, int(L.conn.ground_ok()));
            CHECK(L.grounds.size() == 2 && L.grounds[1].name == "SC2-3" && !L.grounds[1].on_plane && L.grounds[1].straps == 1 && std::abs(L.grounds[1].span_um - 30) < 1e-9 &&
                  L.grounds[0].on_plane && L.grounds[0].straps == 0 && L.strap_returns == std::vector<int>{1}, "ground reference of the coupler SQUID: %d strap(s), %.0f um", g1.straps, g1.span_um);
            // two independent straps: no cut strap any more, but a SQUID ground must be plane metal itself, a coupler's too
            L.straps = {s1, s2}; finish(L);
            CHECK(L.conn.fragments_on_one_strap == 0 && L.conn.cut_straps == 0 && L.conn.nets_clean() && L.conn.coupler_squids_on_plane == 0 && !L.conn.ground_ok(),
                  "pocket on two straps: on one strap %d, ground ok %d", L.conn.fragments_on_one_strap, int(L.conn.ground_ok()));
            // ... and so for a qubit SQUID
            L.islands[1].first = "Q2"; finish(L);
            CHECK(L.conn.nets_clean() && L.conn.qubit_squids_on_plane == 1 && L.conn.qubit_squids == 2 && !L.conn.ground_ok(),
                  "qubit SQUID behind straps: on plane metal %d/%d, ground ok %d", L.conn.qubit_squids_on_plane, L.conn.qubit_squids, int(L.conn.ground_ok()));
            // a ground bump makes the pocket plane metal, but one bump is not enough for a plaquette (kMinPlaquetteBumps)
            L.straps.clear(); L.ground_bumps = {rect_c(262, 100, kBumpSize, kBumpSize)}; finish(L);
            CHECK(L.conn.plane_components == 2 && L.conn.qubit_squids_on_plane == 2 && L.conn.qubit_squids_on_border == 1 && L.conn.qubit_squids_on_bumps == 1 &&
                  L.conn.strapped_fragments == 0 && L.conn.bump_rule_violations == 0 && L.conn.bump_plaquettes == 1 && L.conn.min_plaquette_bumps == 1 &&
                  !L.conn.bumps_ok() && !L.conn.ground_ok(), "ground bump on the pocket: plane components %d, on plane metal %d/2, bumps on it %d, violations %d",
                  L.conn.plane_components, L.conn.qubit_squids_on_plane, L.conn.min_plaquette_bumps, L.conn.bump_rule_violations);
            L.ground_bumps = {rect_c(262, 100, 10, 10)}; finish(L);                    // a bump of the wrong size
            CHECK(L.conn.bump_rule_violations == 1, "bump size rule: %d violation(s)", L.conn.bump_rule_violations);
        }
        {   // a chain: pocket A -> pocket B -> plane, two straps each (no cut strap) but depth 2; a third ring makes depth 3
            ChipLayout L; L.outline = {0, 0, 700, 200};
            auto ring = [&](double x) { for (const Rect& r : {Rect{x, 60, x + 90, 80}, Rect{x, 120, x + 90, 140}, Rect{x, 80, x + 20, 120}, Rect{x + 70, 80, x + 90, 120}}) L.holes.push_back(r); };
            ring(100); ring(180); ring(260);                  // three pockets side by side, sharing their walls' edges
            auto strap = [&](double xa, double xb, double y) { L.straps.push_back({{xa - 5, y - 5, xb + 5, y + 5}, rect_c(xa, y, 10, 10), rect_c(xb, y, 10, 10), 0, 0}); };
            strap(90, 130, 90); strap(90, 130, 110);          // plane -> pocket 1 (twice)
            strap(150, 210, 90); strap(150, 210, 110);        // pocket 1 -> pocket 2
            finish(L);
            CHECK(L.conn.strapped_fragments == 2 && L.conn.max_strap_depth == 2 && L.conn.fragments_on_one_strap == 0 && L.conn.floating_ground == 1,
                  "strap chain: %d fragments, depth %d, on one strap %d, floating %d", L.conn.strapped_fragments, L.conn.max_strap_depth, L.conn.fragments_on_one_strap, L.conn.floating_ground);
            strap(230, 290, 90); strap(230, 290, 110);        // pocket 2 -> pocket 3: three straps deep
            finish(L);
            CHECK(L.conn.max_strap_depth == 3 && L.conn.nets_clean() && !L.conn.ground_ok(), "strap chain of depth %d (limit %d): ground ok %d", L.conn.max_strap_depth, kMaxStrapDepth, int(L.conn.ground_ok()));
        }
    }
    {   // (3) a qubit flux line: shorted into the plane with its bump pad's ground continuous to the short, or shorted
        // into an enclosed pocket (strapped): the net is the same, the ground is not
        for (int pocket = 0; pocket < 2; ++pocket) {
            ChipLayout L; L.outline = {0, 0, 300, 400};
            std::vector<Rect> fm, fh;
            detail::cpw_path({{150, 100}, {150, 250}}, 10, 6, fm, fh, true);
            fm.push_back(rect_c(150, 82, 36, 36)); fh.push_back(rect_c(150, 82, 52, 52));
            L.islands = {{"FQ7", fm}}; L.holes = fh; L.bumps = {rect_c(150, 82, 30, 30)}; L.bump_island = {0};
            if (pocket) {                                     // a ring of etch around the shorted end, open only where the line passes
                for (const Rect& r : {Rect{100, 225, 139, 235}, Rect{161, 225, 200, 235}, Rect{100, 290, 200, 300}, Rect{100, 235, 110, 290}, Rect{190, 235, 200, 290}}) L.holes.push_back(r);
                L.straps = {{{175, 280, 185, 310}, rect_c(180, 285, 10, 10), rect_c(180, 305, 10, 10), 0, 0}, {{115, 280, 125, 310}, rect_c(120, 285, 10, 10), rect_c(120, 305, 10, 10), 0, 0}};
            }
            finish(L);
            CHECK(L.conn.flux_lines == 1 && L.conn.flux_lines_on_plane == 1 && L.conn.nets_clean(), "flux line (pocket %d): on the ground net %d/1: %s", pocket, L.conn.flux_lines_on_plane, connectivity_summary(L).c_str());
            CHECK(L.conn.qubit_flux_on_plane == 1 - pocket && L.conn.flux_returns_continuous == 1 - pocket && L.conn.ground_ok() == !pocket,
                  "flux line (pocket %d): short on plane metal %d, return continuous %d, ground ok %d", pocket, L.conn.qubit_flux_on_plane, L.conn.flux_returns_continuous, int(L.conn.ground_ok()));
        }
    }
    {   // (4) duality check: inductance per length of a CPW (10 um centre, 6 um gaps) from the capacitance of its two gap
        // apertures as conductors in vacuum, against mu0 K(k') / (4 K(k)). 3 mm long: end effects below 1 %.
        const double len = 3000, w = 10, sgap = 6;
        std::vector<Conductor> gaps(2);
        gaps[0].name = "g1"; gaps[0].rects = {{0, w / 2, len, w / 2 + sgap}};
        gaps[1].name = "g2"; gaps[1].rects = {{0, -w / 2 - sgap, len, -w / 2}};
        PanelSolution sol;
        const auto Cg = extract_capacitance(gaps, 1.0, MeshOptions{0.75, 60.0, 1.6}, &sol);
        // 1 A in the centre conductor: psi = +1/4, -1/4; flux through gap 1 = mu0 / (2 eps0) * its dual charge
        const double L_pH = dual_flux_pH_per_fF() * (Cg.at(0, 0) * 0.25 - Cg.at(0, 1) * 0.25);
        const double k = w / (w + 2 * sgap), ref_pH = 4e-7 * PI / 4 * ellipK(std::sqrt(1 - k * k)) / ellipK(k) * len * 1e-6 * 1e12;
        std::printf("  CPW inductance by duality: %.1f pH over %.0f um (%.4f pH/um), conformal mapping %.1f pH (%.4f pH/um): %+.2f%%\n", L_pH, len, L_pH / len, ref_pH, ref_pH / len, 100 * (L_pH / ref_pH - 1));
        CHECK(std::abs(L_pH / ref_pH - 1) < 0.03, "CPW inductance by duality %.2f pH vs %.2f pH", L_pH, ref_pH);
        // the panel solution reproduces the matrix: charges of row k on the panels of conductor j sum to C(k, j)
        double q01 = 0, q00 = 0;
        for (std::size_t p = 0; p < sol.panels.size(); ++p) (sol.panels[p].cond == 0 ? q00 : q01) += sol.q_fF[0][p];
        const std::vector<double> qs = sol.charge({0.25, -0.25});
        double q1 = 0; for (std::size_t p = 0; p < sol.panels.size(); ++p) if (sol.panels[p].cond == 0) q1 += qs[p];
        CHECK(std::abs(q00 / Cg.at(0, 0) - 1) < 1e-9 && std::abs(q01 / Cg.at(0, 1) - 1) < 2 * Cg.asymmetry + 1e-9 && sol.q_fF.size() == 2 &&
              std::abs(q1 - (Cg.at(0, 0) - Cg.at(0, 1)) * 0.25) < 1e-3 * std::abs(q1), "panel charges do not sum to the capacitance matrix (%.6g vs %.6g)", q00, Cg.at(0, 0));
    }
    {   // (5) flux coupling of a shorted CPW to a SQUID loop in the cut-out of a square island. The CPW comes from below
        // on the island's axis and is shorted `d` below the cut-out. With the loop on the axis the two halves of the
        // return current cancel in the loop (M ~ 0) but not in the common mode; a loop beside the axis sees a net
        // flux, which falls quickly as the short moves away; an open line carries no current at all.
        auto make = [&](double y_end, double loop_x, bool shorted) {
            ChipLayout L; L.outline = {0, 0, 600, 600};
            std::vector<Rect> fm, fh;
            detail::cpw_path({{300, 80}, {300, y_end}}, 10, 6, fm, fh, shorted);
            fm.push_back(rect_c(300, 60, 36, 36)); fh.push_back(rect_c(300, 60, 52, 52));
            L.islands = {{"Q1", {{250, 250, 350, 350}}}, {"FQ1", fm}};
            L.holes = {{220, 220, 380, 380}}; L.holes.insert(L.holes.end(), fh.begin(), fh.end());
            L.jj = {{loop_x - 10, 220, loop_x + 10, 250}}; L.jj_owner = {0};
            L.bumps = {rect_c(300, 60, 30, 30)}; L.bump_island = {1};
            finish(L);
            return L;
        };
        const MeshOptions mo{2.0, 40.0, 1.8};
        const auto Fc = flux_coupling(make(206, 300, true), 1, mo), Fn = flux_coupling(make(206, 330, true), 1, mo), Ff = flux_coupling(make(140, 330, true), 1, mo),
                   Fo = flux_coupling(make(206, 330, false), 1, mo);
        std::printf("  flux coupling by duality: loop on the axis M %.4f pH (M_cm %.3f pH); loop 30 um off the axis M %.3f pH, I(Phi0/2) %.2f mA (M_cm %.3f pH); short 66 um further away "
                    "M %.4f pH, I(Phi0/2) %.1f mA; open line M %.3g pH (%s)\n", Fc.M_pH, Fc.M_cm_pH, Fn.M_pH, Fn.I_half_mA, Fn.M_cm_pH, Ff.M_pH, Ff.I_half_mA, Fo.M_pH, Fo.note.c_str());
        CHECK(Fc.ok && Fn.ok && Ff.ok && Fo.ok && Fn.apertures >= 3, "flux coupling did not run (%s; %d apertures)", Fn.note.c_str(), Fn.apertures);
        CHECK(Fn.M_pH > 0.3 && Fn.I_half_mA < 5 && Fc.M_pH < 0.02 * Fn.M_pH && Fc.M_cm_pH > 0.2, "loop beside the axis %.3f pH, on the axis %.4f pH (M_cm %.3f pH)", Fn.M_pH, Fc.M_pH, Fc.M_cm_pH);
        CHECK(Ff.M_pH < 0.2 * Fn.M_pH && Ff.I_half_mA > kMaxHalfFluxQuantum_mA, "a short far from the loop: M %.4f pH, I(Phi0/2) %.2f mA (gate %.0f mA)", Ff.M_pH, Ff.I_half_mA, kMaxHalfFluxQuantum_mA);
        CHECK(Fo.M_pH == 0 && Fo.I_half_mA > 1e6, "an open flux line couples %.3g pH", Fo.M_pH);
        // the grid solver (the line budget's) against the method of moments on the same three cases, on 0.5 um panels
        // and 0.5 um cells, in the same window; its independence from the thread count; the FFT it uses against the
        // direct transform. The window here is the whole chip: the moments take the film to go on beyond it, the grid
        // repeats the window with a film margin, here 0.25 of the window (with the default 0.1 the weak case moves 3.6%).
        double worst_m = 0, worst_cm = 0;
        FluxGrid g05{0.5}; g05.margin_frac = 0.25;
        for (const auto& [ye, lx] : std::vector<std::pair<double, double>>{{206, 330}, {140, 330}, {206, 300}}) {
            const ChipLayout Lc = make(ye, lx, true);
            const auto A = flux_coupling(Lc, 1, MeshOptions{0.5, 40.0, 1.6}, 150), G = flux_coupling(Lc, 1, g05, 150);
            std::printf("  grid against moments, short at y %.0f, loop at x %.0f: M %.4f / %.4f pH, M_cm %+.4f / %+.4f pH (%d cells, %d iterations, %.1f s)\n", ye, lx, G.M_pH,
                        A.M_pH, G.M_cm_signed_pH, A.M_cm_signed_pH, G.panels, G.iterations, G.seconds);
            if (A.M_pH > 0.01) worst_m = std::max(worst_m, std::abs(G.M_pH / A.M_pH - 1));
            // M_cm's sign is taken relative to the loop's flux: on the axis (M = 0) it is arbitrary, the size is compared
            const double off = A.M_pH > 0.01 ? std::abs(G.M_cm_signed_pH / A.M_cm_signed_pH - 1) : std::abs(G.M_cm_pH / A.M_cm_pH - 1);
            worst_cm = std::isnan(off) ? 1e300 : std::max(worst_cm, off);                 // no M_cm on either side is no agreement
            if (std::isnan(off)) break;
        }
        CHECK(worst_m < 0.06 && worst_cm < 0.03, "grid against moments: M within %.1f%%, M_cm within %.1f%% (expected 6%%, 3%%)", 100 * worst_m, 100 * worst_cm);
#ifdef _OPENMP
        {
            const int nt = omp_get_max_threads();
            omp_set_num_threads(1);
            const auto G1 = flux_coupling(make(206, 330, true), 1, FluxGrid{1.0});
            omp_set_num_threads(nt);
            const auto Gn = flux_coupling(make(206, 330, true), 1, FluxGrid{1.0});
            CHECK(G1.M_pH == Gn.M_pH && G1.M_cm_signed_pH == Gn.M_cm_signed_pH && G1.iterations == Gn.iterations,
                  "grid solve differs between 1 and %d threads: M %.17g / %.17g, M_cm %.17g / %.17g", nt, G1.M_pH, Gn.M_pH, G1.M_cm_signed_pH, Gn.M_cm_signed_pH);
        }
#endif
        double worst_fft = 0;
        for (int nn : {2, 3, 4, 5, 6, 8, 12, 15, 30, 60, 100, 240}) {
            std::vector<detail::C2> x(std::size_t(nn) * 3), y(x.size()), ref(x.size());
            for (std::size_t i = 0; i < x.size(); ++i) x[i] = {std::sin(0.7 * double(i) + 0.3), std::cos(1.3 * double(i))};
            for (int q = 0; q < 3; ++q) for (int k = 0; k < nn; ++k) {
                double re = 0, im = 0;
                for (int t = 0; t < nn; ++t) {
                    const double ang = -2 * PI * double(t) * k / nn;
                    const detail::C2 v = x[std::size_t(q) + 3 * std::size_t(t)];
                    re += v.re * std::cos(ang) - v.im * std::sin(ang); im += v.re * std::sin(ang) + v.im * std::cos(ang);
                }
                ref[std::size_t(q) + 3 * std::size_t(k)] = {re, im};
            }
            detail::fft_interleaved(detail::FftPlan(nn), x.data(), y.data(), 3);
            for (std::size_t i = 0; i < x.size(); ++i) worst_fft = std::max(worst_fft, std::hypot(x[i].re - ref[i].re, x[i].im - ref[i].im));
        }
        CHECK(worst_fft < 1e-11, "FFT against the direct transform: error %.2e", worst_fft);
        {   // the real 2D transform of the grid solver on the half spectrum against the direct transform, odd and even
            // sizes, and back
            double worst_half = 0, worst_back = 0;
            for (const auto& [nx, ny] : std::vector<std::pair<int, int>>{{2, 3}, {6, 5}, {9, 10}, {15, 8}, {12, 12}, {1, 4}}) {
                std::vector<double> x(std::size_t(nx) * std::size_t(ny)), back(x.size());
                for (std::size_t i = 0; i < x.size(); ++i) x[i] = std::sin(0.37 * double(i) + 0.1) + 0.5 * std::cos(1.7 * double(i));
                detail::RealFft2 R(nx, ny);
                const int H = nx / 2 + 1;
                std::vector<detail::C2> S(std::size_t(ny) * std::size_t(H));
                R.forward(x, S);
                for (int ky = 0; ky < ny; ++ky) for (int kx = 0; kx < H; ++kx) {
                    double re = 0, im = 0;
                    for (int yy = 0; yy < ny; ++yy) for (int xx = 0; xx < nx; ++xx) {
                        const double ang = -2 * PI * (double(kx) * xx / nx + double(ky) * yy / ny), v = x[std::size_t(yy) * std::size_t(nx) + std::size_t(xx)];
                        re += v * std::cos(ang); im += v * std::sin(ang);
                    }
                    const detail::C2 sv = S[std::size_t(ky) * std::size_t(H) + std::size_t(kx)];
                    worst_half = std::max(worst_half, std::hypot(sv.re - re, sv.im - im));
                }
                R.inverse(S, back);
                for (std::size_t i = 0; i < x.size(); ++i) worst_back = std::max(worst_back, std::abs(back[i] - x[i]));
            }
            CHECK(worst_half < 1e-11 && worst_back < 1e-12, "real 2D FFT against the direct transform: error %.2e, and back %.2e", worst_half, worst_back);
        }
        {   // the aperture rule at the window's edge. The same chip on a large outline with two slots, one on each side of
            // the line, that reach beyond a 150 um window but not beyond a 300 um one. Every aperture is a bounded hole, so
            // M_cm is the same with either window. Held at the potential of infinity where the window clips them (the earlier
            // model), the two are forced to one stream function and M_cm moves by about 0.1 pH. (On the periodic grid one held
            // aperture is the same as a bounded one, the field's mean being zero; two are not.) A sliver of etch narrower
            // than a cell has no cell and so no unknown: it changes nothing.
            auto make_wide = [&](const std::vector<Rect>& extra) {
                ChipLayout L; L.outline = {-1000, -1000, 1600, 1600};
                std::vector<Rect> fm, fh;
                detail::cpw_path({{300, 80}, {300, 206}}, 10, 6, fm, fh, true);
                fm.push_back(rect_c(300, 60, 36, 36)); fh.push_back(rect_c(300, 60, 52, 52));
                L.islands = {{"Q1", {{250, 250, 350, 350}}}, {"FQ1", fm}};
                L.holes = {{220, 220, 380, 380}}; L.holes.insert(L.holes.end(), fh.begin(), fh.end()); L.holes.insert(L.holes.end(), extra.begin(), extra.end());
                L.jj = {{320, 220, 340, 250}}; L.jj_owner = {0};
                L.bumps = {rect_c(300, 60, 30, 30)}; L.bump_island = {1};
                finish(L);
                return L;
            };
            const std::vector<Rect> slots{{330, 120, 700, 130}, {-100, 120, 270, 130}};
            std::vector<Rect> sliver = slots; sliver.push_back({450.6, 300, 450.8, 350});
            const FluxGrid g1{1.0};
            const ChipLayout Lw = make_wide(slots);
            FluxWindow w150, w300;
            const auto a = flux_coupling(Lw, "Q1", "FQ1", g1, 150, 0, 0, &w150), b = flux_coupling(Lw, "Q1", "FQ1", g1, 300, 0, 0, &w300);
            const auto c = flux_coupling(make_wide(sliver), "Q1", "FQ1", g1, 150);
            auto clipped = [](const FluxWindow& w) {
                int n = 0;
                for (const auto& r : w.pieces) if (r.x0 <= w.window.x0 + 1e-6 || r.x1 >= w.window.x1 - 1e-6 || r.y0 <= w.window.y0 + 1e-6 || r.y1 >= w.window.y1 - 1e-6) ++n;
                return n;
            };
            std::printf("  window edge: two slots clipped by a 150 um window (%d pieces on its edge), whole in a 300 um one (%d): M_cm %+.4f / %+.4f pH; with a 0.2 um sliver %+.4f pH\n",
                        clipped(w150), clipped(w300), a.M_cm_signed_pH, b.M_cm_signed_pH, c.M_cm_signed_pH);
            CHECK(a.ok && b.ok && c.ok && clipped(w150) >= 2 && clipped(w300) == 0 && std::abs(a.M_cm_signed_pH - b.M_cm_signed_pH) < 0.01 && std::isfinite(c.M_cm_signed_pH) &&
                  std::abs(c.M_cm_signed_pH - a.M_cm_signed_pH) < 1e-9, "apertures on the window's edge: M_cm %+.4f / %+.4f pH at 150 / 300 um, %+.4f pH with a sliver",
                  a.M_cm_signed_pH, b.M_cm_signed_pH, c.M_cm_signed_pH);
        }
    }
    {   // (6) control-line window. Q1 (a cross-free square island) with a coupler pad C1-2 beside it and its XY line:
        // (a) ending outside the qubit's cut-out behind 64 um of ground, (b) ending inside the cut-out, (c) as (a) but
        // with the line's pad cut-out merged with the coupler's (no ground between them).
        auto make = [&](int variant) {
            ChipLayout L; L.outline = {0, 0, 900, 600};
            std::vector<Rect> xm, xh;
            const double y_end = variant == 1 ? 215 : 150;
            detail::cpw_path({{300, 80}, {300, y_end}}, 10, 6, xm, xh, false);
            xm.push_back(rect_c(300, 60, 36, 36)); xh.push_back(rect_c(300, 60, 52, 52));
            L.islands = {{"Q1", {{250, 250, 350, 350}}}, {"XY1", xm}, {"C1-2", {{350, 30, 410, 90}}}};
            L.holes = {{220, 220, 380, 380}, {340, 20, 420, 100}};
            L.holes.insert(L.holes.end(), xh.begin(), xh.end());
            if (variant == 2) L.holes.push_back({326, 34, 340, 86});      // the 14 um of ground between the XY pad and the coupler pad etched away
            L.bumps = {rect_c(300, 60, 30, 30)}; L.bump_island = {1};
            finish(L);
            return L;
        };
        const MeshOptions mo{2.5, 40.0, 2.0};
        const auto Wa = control_window(make(0), 1, mo), Wb = control_window(make(1), 1, mo), Wc = control_window(make(2), 1, mo);
        CHECK(Wa.ok && Wb.ok && Wc.ok && Wa.has("C1-2") && Wa.has("XY1") && Wa.has("Q1") && Wa.flux_zq.empty(), "control windows did not run (%s)", Wa.note.c_str());
        const double qa = Wa.mutual("XY1", "Q1"), qb = Wb.mutual("XY1", "Q1"), ca = Wa.mutual("XY1", "C1-2"), cc = Wc.mutual("XY1", "C1-2");
        std::printf("  control window: C(XY, qubit) %.4f fF behind ground, %.3f fF with the end inside the cut-out; C(XY, coupler) %.4f fF behind ground, %.3f fF with the pad cut-outs merged\n", qa, qb, ca, cc);
        CHECK(qa > 0 && qb > 4 * qa && qb > 0.5, "XY end inside the cut-out: %.4f fF against %.4f fF outside", qb, qa);
        CHECK(ca > 0 && cc > 1.4 * ca && cc > 0.8, "XY pad beside a coupler pad: %.4f fF against %.4f fF behind ground", cc, ca);
        // the mediated drive: with the coupler as a passive node resonant at f_c, C_eff = C_xq + C_cq V_c with
        // V_c = C_xc / (C_c (1 - f_c^2 / f^2)): opposite in sign to the direct coupling below the coupler's frequency
        LineCell cell; cell.qubit = 1; cell.win = Wc;
        cell.nodes = {{"C1-2", 150.0, 8.4}};
        auto Cnt = [](const std::string&, const std::string&) { return 5.6; };
        const double f = 6.0, direct = Wc.mutual("XY1", "Q1"), eff = cell.C_xy_eff("Q1", f, Cnt);
        CHECK(std::abs(eff - (direct + cc * 5.6 / 150.0 * 36.0 / (36.0 - 8.4 * 8.4))) < 1e-12 && eff < direct, "mediated drive: C_eff %.5f fF, direct %.5f fF", eff, direct);
        cell.nodes = {{"C1-2", 150.0, 0.0}};                               // a floating node adds C_xn C_nq / C_n at every frequency
        CHECK(std::abs(cell.C_xy_eff("Q1", f, Cnt) - (direct + cc * 5.6 / 150.0)) < 1e-12 && std::abs(cell.C_xy_eff("Q1", f) - (direct + cc * Wc.mutual("C1-2", "Q1") / 150.0)) < 1e-12,
              "drive through a floating node");
    }
    {   // (8) the qubit cell: corner pockets and the SQUID. With the T-bar cut-outs drawn at the full gap all round
        // (T = 120, as in release 0.4) the three free inner corners are sealed pockets; with the corner relief
        // they join the ground outside through necks, the SQUID corner through the narrowest one.
        auto cell = [&](const XmonParams& q, ChipLayout& L) {
            L = ChipLayout{}; L.outline = {0, 0, 700, 700};
            std::vector<Rect> qm;
            xmon(q, 350, 350, qm, L.holes, &L.jj);
            L.islands = {{"Q1", qm}}; L.jj_owner = {0};
            finish(L);
            return detail::metal_map(L.outline, L.etch);
        };
        XmonParams q; q.L = 118; q.T = 100;
        ChipLayout L;
        auto M = cell(q, L);
        const int plane = M.at(1, 1);
        CHECK(M.at(350 - 60, 350 + 60) == plane && M.at(350 - 60, 350 - 60) == plane && M.at(350 + 60, 350 - 60) == plane && M.n_comp == 2,
              "corner pockets not joined to the plane (%d components)", M.n_comp);
        CHECK(std::abs(corner_neck(q, 1) - std::sqrt(2.0) * (118 - 12 - 50 - 20)) < 1e-9 && std::abs(corner_neck(q, 3) - corner_neck(q, 1)) < 1e-9 &&
              std::abs(corner_neck(q, 2) - (118 - 12 - 50 - q.gap - q.relief_gap)) < 1e-9 && corner_neck(q, 2) < corner_neck(q, 1), "corner necks %.1f / %.1f / %.1f um",
              corner_neck(q, 1), corner_neck(q, 2), corner_neck(q, 3));
        // the SQUID: one junction region, from the finger at the -x end of the -y T-bar to the plane, 10 um deep and 20 um wide
        const Rect j = L.jj.front();
        CHECK(L.jj.size() == 1 && L.conn.junctions_landed == 1 && L.conn.qubit_squids_on_plane == 1 && L.conn.junction_owner_errors == 0 &&
              std::abs(j.w() - (q.squid_gap + 2)) < 1e-9 && std::abs(j.h() - q.squid_w) < 1e-9 && std::abs(j.x0 - (350 - q.T / 2 - q.gap - 1)) < 1e-9 &&
              std::abs(j.cy() - (350 - q.L + q.t_w / 2)) < 1e-9, "qubit SQUID region (%.0f, %.0f) %.0f x %.0f um, landed %d", j.x0 - 350, j.y0 - 350, j.w(), j.h(), L.conn.junctions_landed);
        XmonParams old = q; old.T = 120; old.relief_gap = 0;
        M = cell(old, L);
        std::printf("  qubit cell: necks %.1f / %.1f / %.1f um (corners 1, 2, 3); without relief and T = 120 um: %d metal components, necks %.1f um\n", corner_neck(q, 1),
                    corner_neck(q, 2), corner_neck(q, 3), M.n_comp, corner_neck(old, 1));
        CHECK(M.n_comp >= 5 && M.at(350 - 60, 350 + 60) != M.at(1, 1) && M.at(350 - 60, 350 - 60) != M.at(1, 1) && corner_neck(old, 1) < 0 && corner_neck(old, 2) < 0,
              "release-0.4 qubit: pockets expected sealed (%d components)", M.n_comp);
        // on the chip the coupler runs below the axis on the +-x arms and to the right on the +-y arms
        const CouplerGeom cg;
        bool sides = true;
        for (int k = 0; k < 4; ++k) {
            const auto E = arm_elements(q, cg, 900, k);
            const Rect cb = bbox_of(E.coupler), bb = bbox_of(E.bus);
            sides = sides && (k % 2 == 0 ? cb.cy() < 0 && bb.cy() > 0 : cb.cx() > 0 && bb.cx() < 0) && (k == 0 ? cb.cx() > 0 : k == 1 ? cb.cy() > 0 : k == 2 ? cb.cx() < 0 : cb.cy() < 0);
        }
        CHECK(sides, "arm_elements: coupler and bus on the wrong side of an arm");
    }
    {   // (9) two coupled qubits assembled as a chip: launchers, stitching straps, ground bumps; flux coupling of the
        // qubit's and the coupler's line; the same with an equal-armed collar slot (the common mode is not balanced)
        ChipDesign D = alpha1_v11(3);
        const auto cp = D.couplings.front();
        std::vector<QubitDesign> two;
        for (const auto& qd : D.qubits) if (qd.id == cp.a || qd.id == cp.b) two.push_back(qd);
        D.qubits = two; D.couplings = {cp};
        CellSet cs; cs.meas.L = cs.data.L = 118; cs.meas.T = cs.data.T = 100; cs.cg.pad = 230; cs.cg.l_c = 52; cs.cg.l_b = 8;
        cs.meas.slot_down = cs.data.slot_down = 42;           // balances the common mode on this chip (0.08 pH; the default 30 um leaves 0.37 pH)
        const auto L = assemble_chip(D, cs);
        const std::string tag = std::to_string(cp.a) + "-" + std::to_string(cp.b), qn = "Q" + std::to_string(cp.a);
        std::printf("  two-qubit chip: %s\n    %s\n", drc_summary(L).c_str(), connectivity_summary(L).c_str());
        CHECK(L.drc_clean() && L.conn.clean() && L.conn.qubit_squids_on_plane == 2 && L.conn.qubit_flux_on_plane == 2 && L.conn.flux_returns_continuous == 2 &&
              L.conn.coupler_squids_on_plane == 1 && L.conn.straps == 9 && L.conn.straps_landed == 9 && L.ground_bumps.size() - std::size_t(L.lattice_bumps) == 10 &&
              L.lattice_bumps > 0 && L.conn.bumps_ok() && L.island("XY" + std::to_string(cp.a)) < 0,
              "two-qubit chip: %zu problems, %zu DRC markers, %d straps, %zu ground bumps (%d on the lattice)", L.problems.size(), L.drc.size(), L.conn.straps,
              L.ground_bumps.size(), L.lattice_bumps);
        {   // ground-bump rules: a signal bump without its ground bumps, a ground bump over etch, two bumps too close,
            // and the separate-XY mode of the same chip (an XY line and its antenna per qubit)
            ChipLayout A = L; A.ground_bumps.clear(); A.ground_bump_line.clear(); A.ground_bumps.push_back(L.ground_bumps.back()); A.ground_bump_line.push_back(-1);
            analyze_connectivity(A);
            ChipLayout E = L; E.ground_bumps.back() = rect_c(L.jj[0].cx(), L.jj[0].cy(), kBumpSize, kBumpSize);
            analyze_connectivity(E);
            ChipLayout P = L; P.ground_bumps.push_back(L.ground_bumps.back().shift(kBumpPitch - 10, 0)); P.ground_bump_line.push_back(-1);
            analyze_connectivity(P);
            std::printf("    bump rules: no ground bumps beside the pads: %d/%d signal bumps without one; a ground bump on a junction: %d violation(s); "
                        "two bumps %.0f um apart: %d violation(s)\n", A.conn.signal_bumps_without_ground, A.conn.signal_bumps, E.conn.bump_rule_violations,
                        kBumpPitch - 10, P.conn.bump_rule_violations);
            CHECK(A.conn.signal_bumps_without_ground == A.conn.signal_bumps && !A.conn.ground_ok() && E.conn.bump_rule_violations >= 1 && !E.conn.ground_ok() &&
                  P.conn.bump_rule_violations >= 1 && !P.conn.ground_ok(), "bump rules not enforced");
            CellSet sx = cs; sx.separate_xy = true;
            const auto X = assemble_chip(D, sx);
            const auto rt = cells_from_json(cells_json(sx, LayoutMetrics{}, LayoutTargets{}));
            CHECK(X.island("XY" + std::to_string(cp.a)) >= 0 && X.island("A" + std::to_string(cp.a)) >= 0 && X.bumps.size() == L.bumps.size() + 2 && X.drc_clean() && X.conn.clean() && rt.separate_xy &&
                  !cells_from_json(cells_json(cs, LayoutMetrics{}, LayoutTargets{})).separate_xy, "separate XY mode: lines %d, %zu signal bumps", X.island("XY" + std::to_string(cp.a)), X.bumps.size());
        }
        const FluxGrid fg{1.0};
        const auto Fq = flux_coupling(L, cp.a, fg, 150), Fc = flux_coupling(L, "C" + tag, "FC" + tag, fg, 150);
        CellSet eq = cs; eq.meas.slot_up = eq.meas.slot_down = eq.data.slot_up = eq.data.slot_down = 18;
        FluxWindow fwe;
        const auto Le = assemble_chip(D, eq);
        const auto Fe = flux_coupling(Le, qn, "FQ" + std::to_string(cp.a), fg, 150, 0, 0, &fwe);
        std::printf("  launcher: qubit M %.2f pH, I(Phi0/2) %.2f mA, M_cm %.3f pH (%.3f pH with an 18/18 um slot); coupler M %.2f pH, I(Phi0/2) %.2f mA, M_cm %.3f pH\n", Fq.M_pH,
                    Fq.I_half_mA, Fq.M_cm_pH, Fe.M_cm_pH, Fc.M_pH, Fc.I_half_mA, Fc.M_cm_pH);
        CHECK(Fq.ok && Fc.ok && Fe.ok, "flux coupling did not run: %s %s", Fq.note.c_str(), Fc.note.c_str());
        CHECK(Fq.M_pH > 1.0 && Fq.I_half_mA < kMaxHalfFluxQuantum_mA && Fc.M_pH > 0.8 && Fc.I_half_mA < kMaxHalfFluxQuantum_mA, "launcher: qubit %.2f pH, coupler %.2f pH", Fq.M_pH, Fc.M_pH);
        CHECK(Fe.M_cm_pH > 3 * Fq.M_cm_pH && Fe.M_cm_pH > 0.3, "collar slot balance: M_cm %.3f pH with %g/%g um arms, %.3f pH with equal arms", Fq.M_cm_pH, cs.meas.slot_up, cs.meas.slot_down, Fe.M_cm_pH);
        if (Fe.ok) {   // the window's cells of the owner's etch give M_cm again; so does the mode's charge handed over as panels (one per
            // cell of metal); so do line integrals of the vector potential along the metal, without any weight. The charge of
            // another extraction (the method of moments, 3 um panels) gives it within 5 %
            double again = 0;
            for (std::size_t k = 0; k < fwe.cell_x.size(); ++k) again += fwe.cell_flux_pH[k] * fwe.cell_weight[k];
            again *= fwe.loop_sign;
            const detail::ModeFrame& M = fwe.mode;
            const std::vector<signed char>& metal = M.metal;
            double left = 0, mis = 0, dropped = 0;
            const std::vector<double> q = detail::mode_charge(M, fg, left);
            std::vector<Rect> cell; std::vector<double> qc, flux(q.size(), 0.0);
            for (std::size_t c = 0; c < q.size(); ++c) if (metal[c] >= 0) {
                const double x = M.x0 + double(c % std::size_t(M.nx)) * M.h, y = M.y0 + double(c / std::size_t(M.nx)) * M.h;
                cell.push_back({x, y, x + M.h, y + M.h}); qc.push_back(q[c]);
            }
            for (std::size_t k = 0; k < M.cell.size(); ++k) flux[M.cell[k]] = fwe.cell_flux_pH[k];
            const double panels = flux_cm_by_charge(fwe, cell, qc), voltage = open_junction_voltage(M, q, flux, mis) * fwe.loop_sign;
            PanelSolution ps;
            const ControlWindow cw = control_window(Le, cp.a, MeshOptions{3.0, 50.0, 2.0}, 200, &ps);
            const int qi = cw.C.index(qn);
            std::vector<Rect> pr;
            for (const auto& p : ps.panels) pr.push_back(p.r);
            const double moments = flux_cm_by_charge(fwe, pr, ps.q_fF[std::size_t(qi)], &dropped);
            std::printf("  M_cm %+.6f pH; from the window's cells %+.6f, with the charge as panels %+.6f, without a weight %+.6f (mismatch %.1e; %.1e of the charge left on the etch); with the method of "
                        "moments' charge %+.4f pH (%.1e of it dropped)\n", Fe.M_cm_signed_pH, again, panels, voltage, mis, left, moments, dropped);
            CHECK(fwe.cell_x.size() > 1000 && std::abs(again - Fe.M_cm_signed_pH) < 1e-9 && std::abs(panels - Fe.M_cm_signed_pH) < 1e-6 && std::abs(voltage - Fe.M_cm_signed_pH) < 1e-5,
                  "M_cm %+.7f pH: cells %+.7f, panels %+.7f, without a weight %+.7f", Fe.M_cm_signed_pH, again, panels, voltage);
            CHECK(std::abs(moments / Fe.M_cm_signed_pH - 1) < 0.05, "M_cm %+.4f pH with the method of moments' charge against %+.4f pH", moments, Fe.M_cm_signed_pH);
            // dead ends of the etch: the readout resonator's two gaps, more than 60 um outside the island. No current of the mode
            // crosses them, so the weight is one number along each, and the two differ by the share of the charge on the
            // resonator's metal (its claw), which flows between them
            const Rect zone = bbox_of(fwe.island).grow(60);
            detail::GridField f; f.nx = M.nx; f.ny = M.ny; f.x0 = M.x0; f.y0 = M.y0; f.h = M.h;
            std::vector<signed char> claw(metal.size(), 0), beside(metal.size(), 0);        // the resonator's metal; within 6.5 um of it
            const int ir = Le.island("R" + std::to_string(cp.a));
            if (ir >= 0) for (const auto& r : Le.islands[std::size_t(ir)].second) { detail::grid_paint(f, r, claw, static_cast<signed char>(1)); detail::grid_paint(f, r.grow(6.5), beside, static_cast<signed char>(1)); }
            std::vector<double> far;
            for (std::size_t k = 0; k < fwe.cell_x.size(); ++k) if (beside[M.cell[k]] && !zone.contains(fwe.cell_x[k], fwe.cell_y[k])) far.push_back(fwe.cell_weight[k]);
            std::sort(far.begin(), far.end());
            std::size_t gap = 0;
            for (std::size_t k = 1; k < far.size(); ++k) if (gap == 0 || far[k] - far[k - 1] > far[gap] - far[gap - 1]) gap = k;
            double share = 0;
            for (std::size_t c = 0; c < q.size(); ++c) if (claw[c] && metal[c] > 0) share -= q[c];
            const double a0 = gap ? far[gap - 1] - far.front() : 1, a1 = gap ? far.back() - far[gap] : 1, step = gap ? 0.5 * (far[gap] + far.back() - far.front() - far[gap - 1]) : 0;
            std::printf("  dead ends: %zu cells along the readout gaps, weight %+.4f and %+.4f (within %.4f and %.4f); the step %.4f is the claw's share of the charge, %.4f\n", far.size(),
                        gap ? far.front() : 0.0, gap ? far.back() : 0.0, a0, a1, step, share);
            CHECK(far.size() > 1000 && a0 < 0.02 && a1 < 0.02 && share > 0.05 && std::abs(step - share) < 0.01, "readout gaps: weight within %.4f and %.4f, step %.4f against %.4f", a0, a1, step, share);
        }
        // (a) Every aperture is a bounded hole (zero net flux), and the window holds the
        // owner's whole etch: its cut-out and its readout resonator's gaps, joined at the claw, which reach some 700 um
        // beyond the window of the line and the island. The result does not depend on how far the window reaches. It
        // did when the window clipped that etch (M_cm -0.236 / -0.163 pH at margins 150 / 300 um) and when the
        // apertures clipped by the window were held at the potential of infinity.
        FluxWindow fw;
        const auto Fw = flux_coupling(L, qn, "FQ" + std::to_string(cp.a), fg, 300, 0, 0, &fw);
        bool whole = fw.own_moat >= 0;
        for (std::size_t k = 0; k < fw.pieces.size(); ++k) {
            const Rect& r = fw.pieces[k];
            if (fw.aperture[k] == fw.own_moat && (r.x0 <= fw.window.x0 + 1e-6 || r.y0 <= fw.window.y0 + 1e-6 || r.x1 >= fw.window.x1 - 1e-6 || r.y1 >= fw.window.y1 - 1e-6)) whole = false;
        }
        std::printf("  window: M_cm %+.4f pH with a 150 um margin, %+.4f pH with 300 um; M %.4f / %.4f pH; the owner's etch %s the window edge\n", Fq.M_cm_signed_pH, Fw.M_cm_signed_pH,
                    Fq.M_pH, Fw.M_pH, whole ? "clear of" : "reaches");
        CHECK(whole && std::abs(Fq.M_cm_signed_pH - Fw.M_cm_signed_pH) < 0.01 && std::abs(Fw.M_pH / Fq.M_pH - 1) < 0.02, "the window moves M_cm by %.4f pH (owner's etch whole: %d)",
              Fw.M_cm_signed_pH - Fq.M_cm_signed_pH, int(whole));
        // (b) a solve for the loop's flux alone leaves M_cm undefined, and an undefined M_cm is never a met limit
        FluxGrid lo{2.0}; lo.common_mode = false;
        const auto Fl = flux_coupling(L, cp.a, lo, 150);
        CHECK(Fl.ok && Fl.M_pH > 1.0 && std::isnan(Fl.M_cm_pH) && flux_cm_T1_us(Fl.M_cm_pH, 20.0, 6.0) == 0 && flux_drive_power_dBm(Fl.M_cm_pH, 20.0, 0.2) > 1e200,
              "a solve without the common mode: M %.3f pH, M_cm %.3f pH, T1 limit %.3g us", Fl.M_pH, Fl.M_cm_pH, flux_cm_T1_us(Fl.M_cm_pH, 20.0, 6.0));
    }
    {   // (10) line_budget_evaluate on synthetic cells: every qubit is checked at its own f01 (the capacitive flux-line
        // limit goes as f^-4, so evaluating it at one frequency for all is wrong), the common mode carries the shared
        // bump return (own fraction of L_b / N), and a sensitivity study changes only the model parameters
        const ChipDesign D = alpha1_v11(3);
        const ChipReport R = analyze(D);
        ChipLayout L;
        for (const auto& q : D.qubits) { GroundRef g; g.name = "SQ" + std::to_string(q.id); g.bumps = 8; L.grounds.push_back(g); }
        LayoutMetrics m; m.C_sigma_m = 92; m.C_sigma_d = 95; m.C_c = 150; m.C_qc = 5.6; m.C_qb = 3;
        LineBudget B; B.solved = true; B.f_coupler_GHz = 8.3;
        int qm = -1, qd = -1;
        for (const auto& q : D.qubits) { if (q.role == "data" && qd < 0) qd = q.id; if (q.role != "data" && qm < 0) qm = q.id; }
        B.meas.qubit = qm; B.data.qubit = qd; B.meas.C_sigma_fF = m.C_sigma_m; B.data.C_sigma_fF = m.C_sigma_d;
        B.meas.win.flux_zq = {{150.0, 0.05}}; B.data.win.flux_zq = {{120.0, 0.04}};
        for (LineCell* c : {&B.meas, &B.data}) { c->flux.ok = true; c->flux.M_pH = 1.8; c->flux.M_cm_pH = 0.5; c->flux.I_half_mA = 0.57; }
        line_budget_evaluate(B, D, R, L, m);
        double cap = 1e300, cap55 = 1e300, cm = 1e300;
        const double mb = 0.75 * kBumpInductance_pH / 8;
        for (std::size_t i = 0; i < D.qubits.size(); ++i) {
            const LineCell& c = D.qubits[i].role != "data" ? B.meas : B.data;
            const double f = R.q[i].f01;
            cap = std::min(cap, line_T1_us(c.C_sigma_fF, c.C_flux_eff(f), f) / R.q[i].T1_us);
            cap55 = std::min(cap55, line_T1_us(c.C_sigma_fF, c.C_flux_eff(5.5), f) / R.q[i].T1_us);
            cm = std::min(cm, flux_cm_T1_us(0.5 + mb, R.q[i].EJ, f) / R.q[i].T1_us);
        }
        LineBudget S = B; S.bump_pH = 2 * kBumpInductance_pH; line_budget_evaluate(S, D, R, L, m);
        double cm2 = 1e300;
        for (std::size_t i = 0; i < D.qubits.size(); ++i) cm2 = std::min(cm2, flux_cm_T1_us(0.5 + 2 * mb, R.q[i].EJ, R.q[i].f01) / R.q[i].T1_us);
        std::printf("  line_budget_evaluate on synthetic cells: capacitive limit %.4gx at each f01 (%.4gx if all were taken at 5.5 GHz); common mode %.2fx with a %.4f pH bump "
                    "term, %.2fx with the bump inductance doubled\n", B.min_ratio_flux_cap, cap55, B.min_ratio_flux_cm, B.max_M_bump_pH, S.min_ratio_flux_cm);
        CHECK(B.evaluated && std::abs(B.min_ratio_flux_cap / cap - 1) < 1e-12 && std::abs(cap55 / cap - 1) > 0.01, "capacitive limit %.6g vs %.6g at each f01",
              B.min_ratio_flux_cap, cap);
        CHECK(std::abs(B.max_M_bump_pH - mb) < 1e-12 && std::abs(B.min_ratio_flux_cm / cm - 1) < 1e-12 && std::abs(S.min_ratio_flux_cm / cm2 - 1) < 1e-12 &&
              std::abs(S.max_M_bump_pH - 2 * mb) < 1e-12 && S.min_ratio_flux_cap == B.min_ratio_flux_cap, "bump term %.4f pH (expected %.4f), common mode %.4g vs %.4g",
              B.max_M_bump_pH, mb, B.min_ratio_flux_cm, cm);
        // the coupler's decay into its own flux line (common mode) is a flux-line gate with either kind of control line:
        // the line is there with XY lines too
        {
            double T1max = 0;
            for (const auto& q : R.q) T1max = std::max(T1max, q.T1_us);
            const FluxTransmon ct = FluxTransmon::from_target(D.coupler.f_max_GHz, D.coupler.alpha_GHz);
            bool ok = true;
            for (const bool sep : {false, true}) {
                LineBudget C = B; C.separate_xy = sep; C.couplers.resize(1); C.couplers[0].name = "1-2";
                C.couplers[0].flux.ok = true; C.couplers[0].flux.M_pH = 1.6; C.couplers[0].flux.I_half_mA = 0.64;
                for (LineCell* c : {&C.meas, &C.data}) c->flux.M_cm_pH = 0.05;
                LineBudget H = C;
                C.couplers[0].flux.M_cm_pH = 0.02; line_budget_evaluate(C, D, R, L, m);
                H.couplers[0].flux.M_cm_pH = 2.0; line_budget_evaluate(H, D, R, L, m);
                const double expect = flux_cm_T1_us(2.0, ct.EJ(ct.flux_for_f01(8.3)), 8.3) / T1max;
                std::printf("  coupler through its own flux line (%s): %.0fx with M_cm 0.02 pH (flux %s), %.2fx with 2 pH (flux %s)\n", sep ? "XY lines" : "combined lines",
                            C.ratio_coupler_flux, C.flux_ok() ? "ok" : "NOT ok", H.ratio_coupler_flux, H.flux_ok() ? "ok" : "NOT ok");
                ok = ok && C.flux_ok() && !H.flux_ok() && std::abs(H.ratio_coupler_flux / expect - 1) < 1e-12;
                // the gate on convergence: a solve that moves by more than 0.05 pH in M_cm, or 5 % in M, from twice its cell
                // fails the flux gate whatever else passes
                LineBudget Mc = C, Mm = C, Mok = C;
                Mc.flux_mesh_change_pH = 0.06; Mm.flux_mesh_change_rel = 0.06; Mok.flux_mesh_change_pH = 0.04; Mok.flux_mesh_change_rel = 0.04;
                for (LineBudget* x : {&Mc, &Mm, &Mok}) line_budget_evaluate(*x, D, R, L, m);
                ok = ok && !Mc.flux_ok() && !Mm.flux_ok() && Mok.flux_ok();
            }
            CHECK(ok, "the coupler's own flux line is not gated in both modes, or the gate on convergence does not hold");
        }
        {   // what a pair of solves adds to the gate on convergence, and what the budget says of a solve without a result
            auto solve = [](bool ok, double M, double M_cm) { FluxCoupling F; F.ok = ok; F.M_pH = M; F.M_cm_pH = std::abs(M_cm); F.M_cm_signed_pH = M_cm; return F; };
            const double none = std::numeric_limits<double>::quiet_NaN();
            LineBudget a, b, c, d, e;
            line_budget_mesh_check(a, solve(true, 2.0, 0.50), solve(true, 1.92, 0.48));
            line_budget_mesh_check(b, solve(true, 2.0, none), solve(true, 1.92, none));
            line_budget_mesh_check(c, solve(true, 2.0, 0.50), solve(true, 1.92, none));
            line_budget_mesh_check(d, solve(true, 2.0, 0.50), solve(false, 0, none));
            line_budget_mesh_check(e, solve(false, 0, none), solve(true, 1.92, 0.48));
            CHECK(std::abs(a.flux_mesh_change_pH - 0.02) < 1e-12 && std::abs(a.flux_mesh_change_rel - 0.04) < 1e-12 && a.flux_mesh_ok() && b.flux_mesh_change_pH == 0 &&
                  std::abs(b.flux_mesh_change_rel - 0.04) < 1e-12 && b.flux_mesh_ok() && !c.flux_mesh_ok() && c.flux_mesh_change_rel < 0.05 && !d.flux_mesh_ok() && e.flux_mesh_change_pH == 0 &&
                  e.flux_mesh_change_rel == 0,
                  "mesh check: %.3g pH and %.3g with both values, %.3g pH without an M_cm, %.3g pH with one, %.3g pH without the second solve", a.flux_mesh_change_pH,
                  a.flux_mesh_change_rel, b.flux_mesh_change_pH, c.flux_mesh_change_pH, d.flux_mesh_change_pH);
            auto coupler = [](const std::string& name, const FluxCoupling& F, double I_half) { LineBudget::CouplerCell c; c.name = name; c.flux = F; c.flux.I_half_mA = I_half; return c; };
            LineBudget U = B; U.couplers = {coupler("1-2", solve(true, 1.6, none), 0.64)}; U.couplers[0].flux.note = "M_cm not evaluated: why";
            U.cross.push_back({qm, "Q7", solve(true, 0.01, none)}); U.cross.push_back({qm, "C1-2", solve(true, 0.2, none)}); U.cross.push_back({qd, "Q9", solve(false, 0, none)});
            auto lines = [](const LineBudget& x) { std::string t; for (const auto& w : line_budget_undefined(x)) t += "\n    " + w; return t; };
            const std::string why = lines(U);
            LineBudget X = U; X.separate_xy = true;
            const std::string why_xy = lines(X);
            auto has = [](const std::string& t, const std::string& n) { return t.find(n) != std::string::npos; };
            line_budget_evaluate(U, D, R, L, m);
            CHECK(has(json_text(line_budget_json(U)), "FC1-2 on C1-2: no M_cm") && !has(json_text(line_budget_json(B)), "solves_without_a_result"), "the budget's JSON does not name the solves without a result");
            const LineBudget none_yet;
            CHECK(!none_yet.flux_ok() && !none_yet.drive_ok() && !none_yet.ok() && has(json_text(line_budget_json(none_yet)), "\"flux_mesh_converged\": false"), "a budget that was never evaluated reads as ok: flux %d, drive %d",
                  int(none_yet.flux_ok()), int(none_yet.drive_ok()));
            CHECK(line_budget_undefined(B).empty() && has(why, "FC1-2 on C1-2: no M_cm (M_cm not evaluated: why)") && has(why, "FQ" + std::to_string(qm) + " on Q7: no M_cm") && !has(why, "on C1-2: no M_cm ()") &&
                  has(why, "FQ" + std::to_string(qd) + " on Q9: not evaluated") && !has(why_xy, "on Q7") && has(why_xy, "on Q9: not evaluated") && has(why_xy, "FC1-2 on C1-2: no M_cm"),
                  "what the budget says of solves without a result:%s\n  with XY lines:%s", why.c_str(), why_xy.c_str());
            // a common mode that is not a number is never a met limit, whichever line it is
            LineBudget N = B; N.couplers = {coupler("1-2", solve(true, 1.6, none), 0.64)};
            line_budget_evaluate(N, D, R, L, m);
            // two representative couplers: the lower T1 limit counts whichever comes first, the larger current of the two, and one
            // without a result leaves no limit met
            for (LineCell* c : {&B.meas, &B.data}) c->flux.I_half_mA = 0.5;
            const auto good = coupler("1-2", solve(true, 1.6, 0.02), 0.64), poor = coupler("2-3", solve(true, 1.2, 2.0), 0.86), blank = coupler("2-3", solve(true, 1.2, none), 0.86), dead = coupler("2-3", solve(false, 0, none), 1e300);
            LineBudget one = B; one.couplers = {poor}; line_budget_evaluate(one, D, R, L, m);
            bool both = true;
            for (const bool swap : {false, true}) {
                LineBudget T2 = B, T0 = B, Td = B;
                T2.couplers = swap ? std::vector<LineBudget::CouplerCell>{poor, good} : std::vector<LineBudget::CouplerCell>{good, poor};
                T0.couplers = swap ? std::vector<LineBudget::CouplerCell>{blank, good} : std::vector<LineBudget::CouplerCell>{good, blank};
                Td.couplers = swap ? std::vector<LineBudget::CouplerCell>{dead, good} : std::vector<LineBudget::CouplerCell>{good, dead};
                for (LineBudget* x : {&T2, &T0, &Td}) line_budget_evaluate(*x, D, R, L, m);
                both = both && T2.coupler == "2-3" && T2.coupler_flux.M_cm_pH == 2.0 && T2.ratio_coupler_flux == one.ratio_coupler_flux && T2.max_I_half_mA == 0.86 && !T2.flux_ok() &&
                       T0.coupler == "2-3" && T0.ratio_coupler_flux == 0 && !T0.flux_ok() && has(lines(T0), "FC2-3 on C2-3: no M_cm") &&
                       Td.coupler == "2-3" && Td.ratio_coupler_flux == 0 && !Td.flux_ok() && has(lines(Td), "FC2-3 on C2-3: not evaluated") &&
                       has(json_text(line_budget_json(T2)), "\"coupler\": \"C1-2\"") && has(line_budget_summary(T2), "C1-2 M 1.600 pH") && has(line_budget_summary(T2), "C2-3 M 1.200 pH");
            }
            CHECK(both && one.ratio_coupler_flux < 1, "of two representative couplers the worse one does not count, or one without a result is passed over (alone %.3gx)", one.ratio_coupler_flux);
            // the choice on the three chips: two of the measure qubit's couplers, one along x and one along y
            for (const ChipDesign& Dc : {alpha1_v11(3), beta1(5), gamma1(7)}) {
                std::map<int, std::pair<double, double>> at;
                for (const auto& q : Dc.qubits) at[q.id] = {q.x_um, q.y_um};
                std::string wrong;
                for (const auto& q : Dc.qubits) {
                    int nx = 0, ny = 0, deg = 0, own = 0;
                    for (const auto& c : Dc.couplings) deg += c.a == q.id || c.b == q.id;
                    for (const auto& t : representative_couplers(Dc, q.id)) {
                        const auto [a, b] = detail::pair_ends("C" + t);
                        own += a == q.id || b == q.id;
                        (std::abs(at[a].first - at[b].first) > std::abs(at[a].second - at[b].second) ? nx : ny)++;
                    }
                    if (own != nx + ny || nx > 1 || ny > 1 || nx + ny < 1 || (deg > 2 && nx + ny != 2)) wrong += " Q" + std::to_string(q.id) + ": " + std::to_string(nx) + " along x, " + std::to_string(ny) + " along y;";
                }
                CHECK(wrong.empty(), "%s, representative couplers of a qubit:%s", Dc.name.c_str(), wrong.c_str());
            }
            LineBudget Q = B; Q.meas.flux = solve(true, 1.8, none); Q.meas.flux.I_half_mA = 0.57;
            line_budget_evaluate(Q, D, R, L, m);
            CHECK(N.ratio_coupler_flux == 0 && !N.flux_ok() && Q.min_ratio_flux_cm == 0 && !Q.flux_ok() && !Q.drive_ok() && Q.drive_power_dBm > 1e200,
                  "a common mode that is not a number: coupler %.3gx, qubit %.3gx, drive power %.3g dBm", N.ratio_coupler_flux, Q.min_ratio_flux_cm, Q.drive_power_dBm);
            CHECK(has(line_budget_summary(Q), "FQ" + std::to_string(qm) + " on Q" + std::to_string(qm) + ": no M_cm") && has(line_budget_summary(Q), "budget"), "the summary of a budget without an M_cm:\n%s",
                  line_budget_summary(Q).c_str());
            // the drive on a neighbour: a line's M_cm on it against its own; without that M_cm the crosstalk has no value, and is not met
            int nb = -1;
            for (const auto& cp : D.couplings) if (nb < 0) nb = cp.a == qm ? cp.b : cp.b == qm ? cp.a : -1;
            LineBudget Xn = B; Xn.crosstalk_solved = true; Xn.cross_neighbours[qm] = {nb}; Xn.cross.push_back({qm, "Q" + std::to_string(nb), solve(true, 0.01, 0.03)});
            Xn.meas.flux = solve(true, 1.8, 0.90); Xn.data.flux = solve(true, 1.8, 0.60);              // the neighbour is a data qubit: its own drive is the data qubit's
            const double mb = bump_return_pH(L, "SQ" + std::to_string(qm), Xn.bump_pH), mbj = bump_return_pH(L, "SQ" + std::to_string(nb), Xn.bump_pH);
            const double expect = (0.03 + kBumpNeighbourFraction * mb) / (0.60 - kBumpOwnFraction * mbj);
            LineBudget Xu = Xn; Xu.cross.back().X = solve(true, 0.01, none);
            LineBudget Xo = Xn; Xo.meas.flux = Xo.data.flux = solve(true, 1.8, none);                  // the neighbour's own line without an M_cm
            LineBudget Xz = Xn; Xz.meas.flux = Xz.data.flux = solve(true, 1.8, 0.1);                   // its own M_cm below the bump term: evaluated, without a bound
            for (LineBudget* x : {&Xn, &Xu, &Xo, &Xz}) line_budget_evaluate(*x, D, R, L, m);
            CHECK(nb >= 0 && mb > 0.1 && mbj > 0.1 && Xn.crosstalk_evaluated && std::abs(Xn.max_drive_crosstalk - expect) < 1e-12 && Xu.crosstalk_evaluated && Xu.max_drive_crosstalk > 1e299 &&
                  !Xu.drive_ok() && Xo.max_drive_crosstalk > 1e299 && !Xo.drive_ok() && Xz.max_drive_crosstalk == 1e6 && !Xz.drive_ok(),
                  "drive crosstalk %.6f with both common modes (%.6f by the formula, bump terms %.3f and %.3f pH), %.3g without the line's on the neighbour, %.3g without the neighbour's own, "
                  "%.3g with that one below the bump term", Xn.max_drive_crosstalk, expect, mb, mbj, Xu.max_drive_crosstalk, Xo.max_drive_crosstalk, Xz.max_drive_crosstalk);
        }
        // the line impedance enters the drive power as it enters the drive port's T1 limit: at twice Z0 the flux line's
        // common mode needs 3 dB more power (P = I^2 Z0 / 8) and its T1 limit doubles; an XY line needs 3 dB less
        // (P = V^2 / (8 Z0)) and its T1 limit halves
        {
            bool ok = true;
            for (const bool sep : {false, true}) {
                LineBudget P = B; P.separate_xy = sep;
                for (LineCell* c : {&P.meas, &P.data}) {
                    c->win.C.names = {"Q" + std::to_string(c->qubit), "XY" + std::to_string(c->qubit)};
                    c->win.C.n = 2; c->win.C.C_fF = {c->C_sigma_fF, -0.15, -0.15, 20.0}; c->C_xy_fF = 0.15;
                }
                LineBudget P2 = P; P2.Z0 = 100;
                line_budget_evaluate(P, D, R, L, m); line_budget_evaluate(P2, D, R, L, m);
                const double dP = P2.drive_power_dBm - P.drive_power_dBm, expect = (sep ? -10 : 10) * std::log10(2.0);
                std::printf("  drive port at Z0 100 Ohm against 50 Ohm (%s): power %+.4f dB, T1 limit x%.4f\n", sep ? "XY lines" : "combined lines", dP,
                            P2.min_ratio_drive / P.min_ratio_drive);
                ok = ok && P.drive_power_dBm < 0 && std::abs(dP - expect) < 1e-9 && std::abs(P2.min_ratio_drive / P.min_ratio_drive - (sep ? 0.5 : 2.0)) < 1e-9;
            }
            CHECK(ok, "the drive power does not follow the line impedance as the drive port's T1 limit does");
        }
    }
    {   // (7) formulas. T1 of a coupling C into a matched line: C_sigma / (omega^2 C^2 Z0); the shorted line's weight
        // sin(beta z) makes the effective capacitance proportional to f, so that limit goes as f^-4, not f^-2.
        const double t = line_T1_us(95.0, 0.03, 6.0);
        const double w = 2 * PI * 6e9, ref = 95e-15 / (w * w * 0.03e-15 * 0.03e-15 * 50) * 1e6;
        CHECK(std::abs(t / ref - 1) < 1e-12 && std::abs(line_T1_us(95.0, -0.03, 6.0) - t) < 1e-9 * t && line_T1_us(95.0, 0.0, 6.0) > 1e200, "line_T1_us %.4g us vs %.4g us", t, ref);
        {   // shared return through the ground bumps: L_b / N for the metal a SQUID ground stands on, 3/4 of it for
            // the qubit grounded there and 1/4 for a neighbour; it lowers the common-mode T1 limit
            ChipLayout G; GroundRef g; g.name = "SQ1"; g.bumps = 8; G.grounds.push_back(g); g.name = "SQ2"; g.bumps = 0; G.grounds.push_back(g);
            const double mb = bump_return_pH(G, "SQ1");
            CHECK(std::abs(mb - kBumpInductance_pH / 8) < 1e-12 && bump_return_pH(G, "SQ2") == 0 && bump_return_pH(G, "SQ3") == 0 &&
                  std::abs(kBumpOwnFraction - 0.75) < 1e-12 && std::abs(kBumpNeighbourFraction - 0.25) < 1e-12 &&
                  flux_cm_T1_us(0.5 + kBumpOwnFraction * mb, 15.0, 5.5) < flux_cm_T1_us(0.5, 15.0, 5.5), "bump return: %.4f pH for 8 bumps", mb);
        }
        LineCell c; c.win.flux_zq = {{100.0, 1.0}, {200.0, 0.5}};          // 1 fF at 100 um and 0.5 fF at 200 um from the short
        const double beta = 2 * PI * 5.5e9 * std::sqrt(0.5 * (11.45 + 1)) / 299792458.0 * 1e-6;
        CHECK(std::abs(c.C_flux_eff(5.5) - (std::sin(beta * 100) + 0.5 * std::sin(beta * 200))) < 1e-12, "C_flux_eff %.6f", c.C_flux_eff(5.5));
        const double r_c = c.C_flux_eff(6.0) / c.C_flux_eff(5.5), r_t = line_T1_us(95, c.C_flux_eff(5.5), 5.5) / line_T1_us(95, c.C_flux_eff(6.0), 6.0);
        CHECK(std::abs(r_c - 6.0 / 5.5) < 1e-3 && std::abs(r_t - std::pow(6.0 / 5.5, 4)) < 5e-3, "flux coupling scales as f (%.4f), its T1 limit as f^-4 (%.4f)", r_c, r_t);
        // drive power: 0.030 fF into a 95 fF qubit with n01 = 1.33 needs about -74 dBm for a 25 MHz Rabi rate
        const double p = drive_power_dBm(0.030, 95.0, 1.33);
        CHECK(std::abs(p + 74.2) < 0.3 && std::abs(drive_power_dBm(0.015, 95.0, 1.33) - p - 6.02) < 0.01, "drive power %.2f dBm", p);
        // drive through the flux line: the port's rate 1/T1 = (omega M)^2 / (Z0 L_J) fixes the power, P = Omega^2 hbar omega / (4 / T1)
        {
            const double EJd = 20.0, ECd = 0.2, Md = 0.25, fd = std::sqrt(8 * EJd * ECd);            // f01 = sqrt(8 E_J E_C) in this check
            const double rate = 1e6 / flux_cm_T1_us(Md, EJd, fd), Om = 2 * PI * kRabiMHz * 1e6;
            const double p_ref = 10 * std::log10(Om * Om * phys::h * fd * 1e9 / (4 * rate) / 1e-3), p_flux = flux_drive_power_dBm(Md, EJd, ECd);
            CHECK(std::abs(p_flux - p_ref) < 0.01 && std::abs(flux_drive_power_dBm(Md / 2, EJd, ECd) - p_flux - 6.02) < 0.01 && p_flux < -60 && p_flux > -80,
                  "flux-line drive power %.2f dBm, from the port's rate %.2f dBm", p_flux, p_ref);
        }
        // loss through the SQUID loop: none for a symmetric SQUID, d^2 M^2 otherwise; about 33 ms for 2 pH at d = 0.1
        const double tl = flux_loop_T1_us(2.0, 20.0, 0.2, 0.1, 0.0, 5.5);
        CHECK(flux_loop_T1_us(2.0, 20.0, 0.2, 0.0, 0.0, 5.5) > 1e200 && std::abs(flux_loop_T1_us(4.0, 20.0, 0.2, 0.2, 0.0, 5.5) / tl - 1.0 / 16) < 1e-9 && tl > 2e4 && tl < 5e4,
              "flux-loop T1 limit %.3g us", tl);
        // common mode: 1 pH in series with a 9 nH junction at 6 GHz against 50 ohm: Z0 L_J / (omega M)^2 = 0.32 ms
        const double EJ = std::pow(phys::Phi0 / (2 * PI), 2) / 9e-9 / phys::h / 1e9, tc = flux_cm_T1_us(1.0, EJ, 6.0);
        CHECK(std::abs(tc - 50 * 9e-9 / std::pow(w * 1e-12, 2) * 1e6) < 1e-6 * tc && std::abs(tc - 317) < 3 && flux_cm_T1_us(0.0, EJ, 6.0) > 1e200, "common-mode T1 limit %.1f us", tc);
    }
}

// ---------------------------------------------------------------- layout_presets: the committed chips are mask-clean and on target
#ifndef QPUFORGE_SOURCE_DIR
#define QPUFORGE_SOURCE_DIR "."
#endif
static void test_layout_presets() {
    std::puts("[layout_presets] AF-17, BF-49, GF-97 from the committed cell files: placement clean, mask DRC, connectivity, ground and bump gate, straps, extraction on target, "
              "re-nullable; the control-line gate on AF-17 (BF-49 and GF-97: layout_gates_bf49 / _gf97, label smoke)");
    using namespace layout;
    struct Chip { const char* name; ChipDesign D; const char* cells; };
    const std::vector<Chip> chips{{"AF-17", alpha1_v11(3), "designs/alpha1-v11/layout_cells.json"},
                                  {"BF-49", beta1(5), "designs/beta1/layout_cells.json"},
                                  {"GF-97", gamma1(7), "designs/beta1/layout_cells.json"}};
    std::map<std::string, LayoutMetrics> metrics;                    // the Gamma-1 chip reuses the Beta-1 cells
    for (const auto& c : chips) {
        std::ifstream f(std::string(QPUFORGE_SOURCE_DIR) + "/" + c.cells);
        CHECK(bool(f), "%s: cannot open %s", c.name, c.cells);
        if (!f) continue;
        std::stringstream ss; ss << f.rdbuf();
        const CellSet C = cells_from_json(Json::parse(ss.str()));
        const auto L = assemble_chip(c.D, C);
        if (!metrics.count(c.cells)) metrics[c.cells] = evaluate_cells(C, MeshOptions{1.5, 50.0, 1.6});
        const auto& m = metrics[c.cells];
        const auto R = analyze(c.D);
        const auto T = targets_from_design(c.D, R);
        const auto P = post_layout(c.D, R, m);
        auto rel = [](double a, double t) { return std::abs(a / t - 1); };
        const double ec = std::max({rel(m.EC_m, T.EC_m), rel(m.EC_d, T.EC_d), rel(m.EC_c, T.EC_c)});
        const double g = std::max({rel(m.G_mc, T.G_mc), rel(m.G_cd, T.G_cd), rel(m.G_md, T.G_md)});
        const double cr = rel(m.C_qr_fF, T.C_qr_fF);
        std::printf("  %s: %s; %d sliver fills; E_C within %.2f%%, couplings within %.2f%%, readout C within %.2f%%, re-nulled gap %.1e MHz\n    %s\n", c.name,
                    drc_summary(L).c_str(), L.slivers_filled, 100 * ec, 100 * g, 100 * cr, P.park_gap_MHz, connectivity_summary(L).c_str());
        CHECK(L.problems.empty(), "%s placement: %s", c.name, L.problems.empty() ? "" : L.problems.front().c_str());
        CHECK(L.drc_count("width") == 0 && L.drc_count("space") == 0, "%s mask DRC: %d width + %d space violations", c.name, L.drc_count("width"), L.drc_count("space"));
        // connectivity gate: nets (every conductor its own net, every shorted line and ground fragment on the ground
        // net, every SQUID from its own island to ground, one SQUID per qubit and coupler) and ground quality (qubit
        // SQUID grounds and flux-line shorts on plane metal with no strap in the path, no fragment on a single strap)
        CHECK(L.conn.nets_clean(), "%s nets: %s", c.name, connectivity_summary(L).c_str());
        CHECK(L.conn.ground_ok(), "%s ground: qubit SQUID grounds on plane metal %d/%d, flux shorts %d/%d (returns continuous %d), fragments on one strap %d, depth %d",
              c.name, L.conn.qubit_squids_on_plane, L.conn.qubit_squids, L.conn.qubit_flux_on_plane, L.conn.flux_lines, L.conn.flux_returns_continuous,
              L.conn.fragments_on_one_strap, L.conn.max_strap_depth);
        CHECK(L.conn.junctions == int(c.D.qubits.size() + c.D.couplings.size()) && L.conn.qubit_squids == int(c.D.qubits.size()) &&
              L.conn.coupler_squids == int(c.D.couplings.size()) && L.conn.flux_lines == int(c.D.qubits.size()) && L.conn.junction_owner_errors == 0,
              "%s: %d junctions (%d qubit, %d coupler, %d owner errors), %d flux lines", c.name, L.conn.junctions, L.conn.qubit_squids, L.conn.coupler_squids,
              L.conn.junction_owner_errors, L.conn.flux_lines);
        // straps: feet on ground metal only, spans clear of every qubit island and junction region
        int foot_on_island = 0, span_over_qubit = 0;
        {
            std::vector<std::pair<Rect, char>> isl;
            for (const auto& [n, rs] : L.islands) for (const auto& r : rs) isl.push_back({r, n[0]});
            std::sort(isl.begin(), isl.end(), [](const auto& a, const auto& b) { return a.first.x0 < b.first.x0; });
            double wmax = 0; for (const auto& i : isl) wmax = std::max(wmax, i.first.w());
            auto hits = [&](const Rect& q, bool qubits_only) {
                auto it = std::lower_bound(isl.begin(), isl.end(), q.x0 - wmax - 1.0, [](const auto& a, double v) { return a.first.x0 < v; });
                for (; it != isl.end() && it->first.x0 < q.x1; ++it) if (it->first.intersects(q) && (!qubits_only || it->second == 'Q')) return true;
                return false;
            };
            for (const auto& st : L.straps) {
                foot_on_island += hits(st.foot_a, false) || hits(st.foot_b, false);
                bool over = hits(st.span, true);
                for (const auto& j : L.jj) over = over || st.span.intersects(j);
                span_over_qubit += over;
            }
        }
        CHECK(foot_on_island == 0 && span_over_qubit == 0, "%s straps: %d with a foot on island metal, %d over a qubit or a junction region", c.name, foot_on_island, span_over_qubit);
        CHECK(L.conn.bumps_ok(), "%s ground bumps: fewest on a plaquette %d, farthest SQUID ground from a bump %.0f um, signal bumps without one %d, rule violations %d", c.name,
              L.conn.min_plaquette_bumps, L.conn.max_squid_bump_dist_um, L.conn.signal_bumps_without_ground, L.conn.bump_rule_violations);
        // control-line gate (windows on the coarse mesh, flux solves on kFluxGrid and kFluxCrossGrid): drive and flux-line T1 limits, drive
        // crosstalk, drive power, I(Phi0/2). AF-17 only: the solves cost minutes per chip, and BF-49 / GF-97 use the same
        // launcher and cells; their full budget runs in the smoke set (layout_gates_bf49, layout_gates_gf97) and the reviews.
        if (std::string(c.name) != "AF-17") { CHECK(ec <= 0.03 && g <= 0.06 && cr <= 0.06, "%s extraction off target (E_C %.3f, G %.3f, C_qr %.3f)", c.name, ec, g, cr);
                                              CHECK(std::abs(P.park_gap_MHz) < 0.05, "%s parked exchange not re-nullable (%.3f MHz)", c.name, P.park_gap_MHz); continue; }
        {   // a coupler whose etch joins a qubit's cut-out on the cells as committed (C0-2: the qubit's SQUID lies in the same
            // etch): its M_cm exists, and line integrals along the metal give the same number without a weight (2 um cells)
            FluxWindow fw;
            const FluxGrid g2{2.0};
            const auto F = flux_coupling(L, "C0-2", "FC0-2", g2, kFluxMargin_um, 0, 0, &fw);
            double mis = 0;
            const double v = F.ok && !std::isnan(F.M_cm_pH) ? window_voltage(fw, g2, mis) : 0.0;
            std::printf("    C0-2 <- FC0-2 on 2 um cells: M %.4f pH, M_cm %+.5f pH, %+.5f pH without a weight; %d SQUID(s) of other conductors in its etch%s%s\n", F.M_pH, F.M_cm_signed_pH, v,
                        F.etch_squids, F.note.empty() ? "" : "; ", F.note.c_str());
            CHECK(F.ok && F.M_pH > 0.5 && F.etch_squids >= 1 && !std::isnan(F.M_cm_pH) && std::abs(v - F.M_cm_signed_pH) < 1e-5,
                  "%s C0-2 <- FC0-2: ok %d, M %.4f pH, M_cm %+.6f pH against %+.6f pH without a weight, %d other SQUIDs in the etch (%s)", c.name, int(F.ok), F.M_pH, F.M_cm_signed_pH, v,
                  F.etch_squids, F.note.c_str());
        }
        auto LB = line_budget(c.D, R, L, m, P.park_fc_GHz, MeshOptions{3.0, 50.0, 2.0});
        line_budget_crosstalk(LB, c.D, R, L, m);
        std::printf("    %s\n", line_budget_summary(LB).c_str());
        CHECK(LB.evaluated && LB.crosstalk_evaluated, "%s control lines not evaluated: %s", c.name, LB.note.c_str());
        CHECK(LB.drive_ok(), "%s drive: T1 limit %.1fx (budget %.0fx), crosstalk %.1f%% (%s), %.1f dBm", c.name, std::min(LB.min_ratio_drive, 9999.0), kLineT1Margin,
              100 * std::min(LB.max_drive_crosstalk, 99.0), LB.worst_crosstalk.c_str(), LB.drive_power_dBm);
        CHECK(LB.flux_ok(), "%s flux lines: I(Phi0/2) %.3g mA (limit %.0f), T1 limits capacitive %.1fx, loop %.1fx, common mode %.1fx, coupler %.1fx", c.name,
              std::min(LB.max_I_half_mA, 1e6), kMaxHalfFluxQuantum_mA, std::min(LB.min_ratio_flux_cap, 9999.0), std::min(LB.min_ratio_flux_loop, 9999.0),
              std::min(LB.min_ratio_flux_cm, 9999.0), std::min(LB.ratio_coupler_flux, 9999.0));
        CHECK(ec <= 0.03 && g <= 0.06 && cr <= 0.06, "%s extraction off target (E_C %.3f, G %.3f, C_qr %.3f)", c.name, ec, g, cr);
        CHECK(std::abs(P.park_gap_MHz) < 0.05, "%s parked exchange not re-nullable (%.3f MHz)", c.name, P.park_gap_MHz);
    }
}

// ---------------------------------------------------------------- materials: forge.materials.v0 sidecar reader (atomforge -> qpuforge, docs/DATA_CONTRACT.md)
#ifndef QPUFORGE_TEST_DATA
#define QPUFORGE_TEST_DATA "tests/data"   // CMake passes the absolute path; this default works from the source root
#endif
static std::string test_data(const char* name) { return std::string(QPUFORGE_TEST_DATA) + "/" + name; }

// ---------------------------------------------------------------- flux_common_mode: what the line's flux counts for in M_cm (detail::mode_weight)
static void test_flux_common_mode() {
    std::puts("[flux_common_mode] the weight of the line's flux in M_cm: a round island in closed form, the etch above a T-bar on its own side of the SQUID (the polar-angle rule fails), "
              "the same M_cm without a weight, a second SQUID in the etch, layouts without an M_cm");
    using namespace layout; using namespace layout::detail;
    struct Case { GridField F; std::vector<signed char> metal; ModeFrame M; std::vector<double> q, w, W; double left{0}, closure{0}; };      // W: the weight on the whole grid
    auto weigh = [](Case& c, const std::vector<Rect>& loops) {
        c.M = mode_frame(c.F, 0, c.metal, loops);
        CHECK(c.M.note.empty() && c.M.arms.size() == 2 * loops.size(), "mode_frame: %s", c.M.note.c_str());
        if (!c.M.note.empty()) return false;
        c.q = mode_charge(c.M, FluxGrid{c.F.h}, c.left);
        c.w = mode_weight(c.M, c.q, c.closure);
        c.W.assign(c.metal.size(), 0.0);
        for (std::size_t k = 0; k < c.w.size(); ++k) c.W[c.M.cell[k]] = c.w[k];
        CHECK(c.left < 1e-4 && c.closure < 1e-9, "the mode's charge: %.1e of it left on the etch, closure %.1e", c.left, c.closure);
        return true;
    };
    auto paint = [](Case& c, const std::vector<Rect>& etch, const std::vector<std::vector<Rect>>& metal) {      // metal[0]: the owner, metal[k]: the conductor of loop k
        c.metal.assign(c.F.lab.size(), 1);
        for (const auto& e : etch) { grid_paint(c.F, e, c.metal, static_cast<signed char>(-1)); grid_paint(c.F, e, c.F.lab, 0); }
        for (std::size_t k = 0; k < metal.size(); ++k) for (const auto& m : metal[k]) { grid_paint(c.F, m, c.metal, static_cast<signed char>(k == 0 ? 0 : k + 1)); grid_paint(c.F, m, c.F.lab, -1); }
    };
    auto linked = [](const Case& c, const std::vector<double>& flux) { double m = 0; for (std::size_t k = 0; k < c.w.size(); ++k) m += flux[c.M.cell[k]] * c.w[k]; return m; };
    // (a) a round island (radius 60 um) in a round cut-out (90 um), its SQUID on each of the four sides: the charge is even in
    // angle, so the weight is phi / 2 pi - 1/2 with phi counted from the SQUID, and a line's flux density B0 r sin(phi) links
    // -B0 (R^3 - r^3) / 3, and B0 (R - r) a^2 / 2 less than that for the loop of half width a, whose weight between the two
    // arms is near 0 instead of 1/2 (1 um cells). The two arms lie in the loop's first and last row of cells
    for (int side = 0; side < 4; ++side) {
        const double r = 60, R = 90, h = 1.0, a = 10;
        const char* name[] = {"-x", "+x", "-y", "+y"};
        const Rect loop = side == 0 ? Rect{-R, -a, 2 - r, a} : side == 1 ? Rect{r - 2, -a, R, a} : side == 2 ? Rect{-a, -R, a, 2 - r} : Rect{-a, r - 2, a, R};
        const double phi0 = side == 0 ? PI : side == 1 ? 0.0 : side == 2 ? -PI / 2 : PI / 2;
        Case c;
        c.F = grid_frame(Rect{-200, -200, 200, 200}, loop, FluxGrid{h});
        c.metal.assign(c.F.lab.size(), 1);
        std::vector<double> flux(c.F.lab.size(), 0.0);
        for (int j = 0; j < c.F.ny; ++j) for (int i = 0; i < c.F.nx; ++i) {
            const double x = c.F.x0 + (i + 0.5) * h, y = c.F.y0 + (j + 0.5) * h, d = std::hypot(x, y);
            const std::size_t k = std::size_t(j) * std::size_t(c.F.nx) + std::size_t(i);
            if (d < r) c.metal[k] = 0; else if (d < R) { c.metal[k] = -1; c.F.lab[k] = 0; flux[k] = -1e-6 * d * std::sin(std::atan2(y, x) - phi0); }
        }
        if (!weigh(c, {loop})) continue;
        double worst = 0, mis = 0;
        for (std::size_t k = 0; k < c.w.size(); ++k) {
            const double x = c.F.x0 + (double(c.M.cell[k] % std::size_t(c.F.nx)) + 0.5) * h, y = c.F.y0 + (double(c.M.cell[k] / std::size_t(c.F.nx)) + 0.5) * h;
            double t = std::atan2(y, x) - phi0; while (t < 0) t += 2 * PI;
            while (t >= 2 * PI) t -= 2 * PI;
            const double along = std::cos(phi0) * x + std::sin(phi0) * y, across = std::hypot(x, y) * std::abs(std::sin(t));
            if (across > a + 2 || along < 0) worst = std::max(worst, std::abs(c.w[k] - (t / (2 * PI) - 0.5)));          // beside the loop's arms the two differ by up to 1/2
        }
        const double m = linked(c, flux), exact = 1e-6 * ((R * R * R - r * r * r) / 3 - (R - r) * a * a / 2), v = open_junction_voltage(c.M, c.q, flux, mis);
        std::printf("  round island, SQUID at %s: weight within %.4f of phi / 2 pi - 1/2; a flux density as r sin(phi) links %.5f (closed form %.5f; %.5f without a weight); closure %.1e\n", name[side],
                    worst, m, exact, v, c.closure);
        CHECK(worst < 0.002 && std::abs(m / exact - 1) < 1e-3 && std::abs(m - v) < 1e-6, "round island, SQUID at %s: weight off by %.4f, linked flux %.6f against %.6f, %.6f without a weight", name[side],
              worst, m, exact, v);
        const auto& A = c.M.arms;
        auto at = [&](const ModeFrame::Arm& e) { return (e.along_x ? c.F.y0 : c.F.x0) + (e.at + 0.5) * h; };
        auto side_of = [&](const ModeFrame::Arm& e, int k) { return int(c.metal[std::size_t(e.along_x ? e.at : k) * std::size_t(c.F.nx) + std::size_t(e.along_x ? k : e.at)]); };
        bool ok = true;
        for (const auto& e : A) ok = ok && e.along_x == (side < 2) && e.up == (side % 2 == 0) && side_of(e, e.up ? e.lo : e.hi) == 1 && side_of(e, e.up ? e.hi : e.lo) == 0;
        CHECK(ok && std::abs(at(A[0]) + a - h / 2) < 1e-9 && std::abs(at(A[1]) - a + h / 2) < 1e-9 && A[0].in == 1 && A[1].in == -1, "SQUID at %s: arms at %.1f and %.1f um along %s, conductor on the %s side",
              name[side], at(A[0]), at(A[1]), A[0].along_x ? "x" : "y", A[0].up ? "far" : "near");
        if (side == 0) {   // what the closure reports: a junction that carries its current the wrong way, a charge that is not a number
            ModeFrame wrong = c.M; wrong.arms[1].up = !wrong.arms[1].up;
            std::vector<double> bad = c.q; bad[c.M.cell.front()] = std::numeric_limits<double>::quiet_NaN();
            double open = 0, nan = 0;
            mode_weight(wrong, c.q, open); mode_weight(c.M, bad, nan);
            CHECK(open > 0.1 && nan > 1e200, "closure of a wrong junction current %.2e, of a charge that is not a number %.2e", open, nan);
        }
    }
    {   // (b) an island with a bar across each end of an arm along y, as the qubit's -y and +y arms, and the SQUID at the left
        // end of the lower bar. The ground's corner over that bar lies past the SQUID in polar angle, but the etch between
        // bar, arm and that corner joins the SQUID's clockwise side: its weight is near +1/2. The polar-angle rule gives it
        // -1/2. The flux: 1 pH in that patch, -1 pH in its mirror image right of the arm (1 um cells)
        const double h = 1.0;
        const std::vector<Rect> island{{-8, -100, 8, 100}, {-52, -112, 52, -100}, {-52, 100, 52, 112}, {-72, -116, -52, -96}};
        const std::vector<Rect> etch{{-38, -110, 38, 110}, {-84, -142, 82, -70}, {-82, 70, 82, 142}};
        const Rect loop{-84, -116, -72, -96}, patch{-50, -98, -12, -72}, mirror{12, -98, 50, -72};
        Case c;
        c.F = grid_frame(Rect{-250, -300, 250, 300}, loop, FluxGrid{h});
        paint(c, etch, {island});
        std::vector<double> flux(c.F.lab.size(), 0.0);
        grid_paint(c.F, patch, flux, 1 / patch.area()); grid_paint(c.F, mirror, flux, -1 / mirror.area());
        if (weigh(c, {loop})) {
            auto mean = [&](auto&& w) { double s = 0; int n = 0; for (double y = patch.y0 + 0.5; y < patch.y1; y += 1) for (double x = patch.x0 + 0.5; x < patch.x1; x += 1) { s += w(x, y); ++n; } return s / n; };
            auto cell = [&](double x, double y) { return std::size_t(std::floor((y - c.F.y0) / h)) * std::size_t(c.F.nx) + std::size_t(std::floor((x - c.F.x0) / h)); };
            auto polar = [&](double x, double y) {                // the angle about the island's centre of the nearest ground metal, less the SQUID's
                double best = 1e300, a = 0;
                for (int d = 0; d < 64; ++d) for (double t = 0.5; t < best && t < 80; t += 0.5) {
                    const double gx = x + t * std::cos(2 * PI * d / 64), gy = y + t * std::sin(2 * PI * d / 64);
                    if (c.metal[cell(gx, gy)] == 1) { best = t; a = std::atan2(gy, gx); }
                }
                return a;
            };
            const double t0 = polar(loop.cx(), loop.cy());
            const double w_new = mean([&](double x, double y) { return c.W[cell(x, y)]; });
            const double w_old = mean([&](double x, double y) { double t = polar(x, y) - t0; while (t < 0) t += 2 * PI; return t / (2 * PI) - 0.5; });
            double mis = 0;
            const double m = linked(c, flux), v = open_junction_voltage(c.M, c.q, flux, mis);
            std::printf("  T-shaped island: the etch above the bar beside the SQUID counts %+.3f (polar angle %+.3f); 1 pH there and -1 pH in the mirror image link %+.6f pH, %+.6f pH without a "
                        "weight; closure %.1e, %.1e\n", w_new, w_old, m, v, c.closure, mis);
            CHECK(w_new > 0.4 && w_new < 0.5, "the etch above the bar counts %+.3f", w_new);
            CHECK(w_old < -0.4, "this case does not tell the two rules apart: the polar angle gives %+.3f", w_old);
            CHECK(std::abs(m - v) < 1e-6 && m > 0.5 && mis < 1e-9, "T-shaped island: %+.7f pH with the weight, %+.7f pH without; mismatch %.1e", m, v, mis);
            // a charge that is not the mode's gives another weight: all of it on the bar's right end
            std::vector<double> q2(c.q.size(), 0.0);
            for (std::size_t k = 0; k < q2.size(); ++k) if (c.metal[k] == 1) q2[k] = c.q[k];
            grid_paint(c.F, Rect{48, -112, 52, -100}, q2, 1.0 / 48);
            double cl = 0; const std::vector<double> w2 = mode_weight(c.M, q2, cl); double m2 = 0, mis2 = 0;
            for (std::size_t k = 0; k < w2.size(); ++k) m2 += flux[c.M.cell[k]] * w2[k];
            const double v2 = open_junction_voltage(c.M, q2, flux, mis2);
            CHECK(std::abs(m2 - v2) < 1e-6 && std::abs(m2 - m) > 0.02, "a one-sided charge: %+.6f pH with the weight, %+.6f pH without (the mode's %+.6f pH)", m2, v2, m);
            // etch that carries the owner's label and does not join its etch on the grid (a channel narrower than a cell): no weight
            Case apart = c;
            grid_paint(apart.F, Rect{150, 200, 170, 220}, apart.metal, static_cast<signed char>(-1)); grid_paint(apart.F, Rect{150, 200, 170, 220}, apart.F.lab, 0);
            apart.M = mode_frame(apart.F, 0, apart.metal, {loop});
            double far = 0;
            mode_weight(apart.M, c.q, far);
            CHECK(apart.M.note.empty() && far > 1e200, "etch apart from the owner's with its label: closure %.2e (%s)", far, apart.M.note.c_str());
        }
    }
    {   // (c) other conductors in the owner's etch, as a coupler beside a qubit where the two cut-outs join: a square island (its
        // SQUID along x, at its left), a bar right of it with a SQUID along y of its own, below, and a smaller bar above with a
        // SQUID to the ground above it. The charge that a bar receives goes back to ground through the bar's own SQUID; with
        // one of them left out, or the two exchanged, the owner's current does not close. The flux: 1 pH between island and
        // the bar at its right, -1 pH between it and the bar above (1 um cells). Then each bar as the owner
        const std::vector<Rect> island{{-40, -40, 40, 40}}, bar{{60, -40, 90, 40}}, top{{-20, 60, 30, 84}}, etch{{-70, -70, 120, 120}};
        const Rect loop{-70, -10, -40, 10}, loop2{66, -70, 84, -40}, loop3{-2, 84, 14, 120}, between{42, -30, 58, 30}, above{-18, 42, 28, 58};
        struct Owner { const char* name; std::vector<std::vector<Rect>> metal; std::vector<Rect> loops; };
        const std::vector<Owner> owners{{"the island", {island, bar, top}, {loop, loop2, loop3}}, {"the bar at its right", {bar, island, top}, {loop2, loop, loop3}}, {"the bar above it", {top, bar, island}, {loop3, loop2, loop}}};
        for (std::size_t n = 0; n < owners.size(); ++n) {
            Case c;
            c.F = grid_frame(Rect{-250, -250, 300, 300}, owners[n].loops[0], FluxGrid{1.0});
            paint(c, etch, owners[n].metal);
            std::vector<double> flux(c.F.lab.size(), 0.0);
            grid_paint(c.F, between, flux, 1 / between.area()); grid_paint(c.F, above, flux, -1 / above.area());
            if (!weigh(c, owners[n].loops)) continue;
            double mis = 0, share[2] = {0, 0};
            for (std::size_t k = 0; k < c.q.size(); ++k) if (c.metal[k] >= 2) share[c.metal[k] - 2] -= c.q[k];
            const double m = linked(c, flux), v = open_junction_voltage(c.M, c.q, flux, mis);
            ModeFrame one = c.M; one.arms.resize(4);
            for (auto& x : one.metal) if (x == 3) x = 1;
            ModeFrame other = c.M; for (std::size_t k = 2; k < other.arms.size(); ++k) other.arms[k].k = 3 - other.arms[k].k;
            double open = 0, swapped = 0;
            mode_weight(one, c.q, open); mode_weight(other, c.q, swapped);
            std::printf("  three conductors in one etch, %s as the owner: the others receive %.3f and %.3f of the charge; %+.6f pH linked, %+.6f pH without a weight; without the last one's arms the current "
                        "misses by %.3f, with the two exchanged by %.3f\n", owners[n].name, share[0], share[1], m, v, open, swapped);
            CHECK(share[0] > 0.02 && share[1] > 0.02 && std::abs(m) > 0.05 && std::abs(m - v) < 1e-6 && mis < 1e-9 && std::abs(open - share[1]) < 1e-6 && swapped > 1e-3,
                  "%s as the owner: %+.7f pH with the weight, %+.7f pH without; shares %.4f and %.4f, missing without the last one's arms %.4f, with the two exchanged %.4f", owners[n].name, m, v, share[0],
                  share[1], open, swapped);
            const bool along_x[3][3] = {{true, false, false}, {false, true, false}, {false, false, true}}, up[3][3] = {{true, true, false}, {true, true, false}, {false, true, true}};
            bool ok = c.M.arms.size() == 6;
            for (std::size_t k = 0; ok && k < 6; ++k) ok = c.M.arms[k].along_x == along_x[n][k / 2] && c.M.arms[k].up == up[n][k / 2] && c.M.arms[k].k == int(k / 2);
            CHECK(ok, "%s as the owner: the SQUIDs' arms run the wrong way", owners[n].name);
        }
        // a loop beside a step in the island's edge: its two ends bridge the etch over 30 and 10 um, and nothing says where the
        // junctions are. No arms; over 30 and 18 um the two ends are still taken as the two arms
        for (const double step : {-60.0, -52.0}) {
            Case c;
            const Rect at_step{-70, -10, -60, 10};
            c.F = grid_frame(Rect{-250, -250, 300, 300}, at_step, FluxGrid{1.0});
            paint(c, etch, {{island[0], Rect{step, 2, -40, 40}}});
            const std::string note = mode_frame(c.F, 0, c.metal, {at_step}).note;
            CHECK(step < -55 ? note.find("different lengths") != std::string::npos : note.empty(), "a loop beside a step at x = %.0f um: '%s'", step, note.c_str());
        }
    }
    {   // (d) the solve on a layout: a shorted line below a square island. The default tolerance against one a hundred times
        // tighter; then layouts whose M_cm does not exist: M is the same number as without the question, M_cm is not a number,
        // the note says why, and the T1 limit made from it reads 0. A gap of the line that opens into the owner's etch; a piece
        // of metal in that etch with no way back for its charge; a loop that is not in an etch. With a SQUID of its own (squid)
        // the piece has a way back, and the M_cm exists again
        auto make = [](bool open, bool piece, bool off, bool squid = false) {
            ChipLayout L; L.outline = {-1000, -1000, 1600, 1600};
            std::vector<Rect> fm, fh;
            cpw_path({{300, 80}, {300, 206}}, 10, 6, fm, fh, true);
            fm.push_back(rect_c(300, 60, 36, 36)); fh.push_back(rect_c(300, 60, 52, 52));
            L.islands = {{"Q1", {{250, 250, 350, 350}}}, {"FQ1", fm}};
            if (piece) L.islands.push_back({"C1-2", {{225, 290, 240, 310}}});
            L.holes = {{220, 220, 380, 380}}; L.holes.insert(L.holes.end(), fh.begin(), fh.end());
            if (open) L.holes.push_back({305, 200, 311, 222});
            L.jj = {off ? Rect{320, 420, 340, 450} : Rect{320, 220, 340, 250}}; L.jj_owner = {0};
            if (squid) { L.jj.push_back({220, 295, 225, 305}); L.jj_owner.push_back(2); }
            L.bumps = {rect_c(300, 60, 30, 30)}; L.bump_island = {1};
            std::vector<Rect> metal; for (const auto& [n, rs] : L.islands) metal.insert(metal.end(), rs.begin(), rs.end());
            L.etch = etch_of(L.holes, metal);
            analyze_connectivity(L);
            return L;
        };
        const FluxGrid g{1.0}, tight{1.0, 0.1, 1e-9};
        const ChipLayout L = make(false, false, false);
        FluxWindow fw0;
        const auto F = flux_coupling(L, "Q1", "FQ1", g, 200, 0, 0, &fw0), T = flux_coupling(L, 1, tight, 200);
        std::printf("  solve tolerance: M %.6f pH, M_cm %+.6f pH; to 1e-9: %.6f, %+.6f\n", F.M_pH, F.M_cm_signed_pH, T.M_pH, T.M_cm_signed_pH);
        CHECK(F.ok && T.ok && F.M_cm_pH > 0.1 && std::abs(F.M_cm_signed_pH - T.M_cm_signed_pH) < 1e-5 && std::abs(F.M_pH - T.M_pH) < 1e-5, "solve tolerance: M %.7f / %.7f pH, M_cm %+.7f / %+.7f pH",
              F.M_pH, T.M_pH, F.M_cm_signed_pH, T.M_cm_signed_pH);
        // the mode's charge handed over as panels (flux_cm_by_charge), in any unit: a panel that reaches from the metal into the
        // etch gives all of its charge to the metal, one that covers no metal is dropped and reported. The charge solve's
        // residual has to show what it leaves on the etch: 1.5e-7 of the owner's charge at the default tolerance here, 3.6e-6
        // when a common offset of the two potentials is left free as well
        std::vector<Rect> panel; std::vector<double> charge;
        {
            const ModeFrame& M = fw0.mode;
            double left = 0, dropped = 0, lost = 0;
            const std::vector<double> q = mode_charge(M, g, left);
            int reach = 0;
            for (std::size_t c = 0; c < q.size(); ++c) if (M.metal[c] >= 0) {
                const double x = M.x0 + double(c % std::size_t(M.nx)) * M.h, y = M.y0 + double(c / std::size_t(M.nx)) * M.h;
                const bool etch_beside = c + 1 < q.size() && M.metal[c + 1] < 0;
                reach += etch_beside;
                panel.push_back({x, y, x + (etch_beside ? 2 : 1) * M.h, y + M.h}); charge.push_back(3.7 * q[c]);
            }
            const double all = flux_cm_by_charge(fw0, panel, charge, &dropped);
            std::vector<Rect> more = panel; std::vector<double> with = charge;
            more.push_back({230, 290, 240, 300}); with.push_back(-1.85);                                  // in the etch left of the island
            const double same = flux_cm_by_charge(fw0, more, with, &lost);
            CHECK(left < 1e-6, "the charge solve leaves %.1e of the owner's charge on the etch", left);
            CHECK(reach > 100 && std::abs(all - F.M_cm_signed_pH) < 1e-6 && dropped == 0 && std::abs(same - all) < 1e-12 && std::abs(lost - 0.5) < 1e-6,
                  "the charge as panels: %+.7f pH against %+.7f pH, %.1e dropped; with a panel on the etch %+.7f pH, %.4f dropped", all, F.M_cm_signed_pH, dropped, same, lost);
        }
        FluxGrid lo = g; lo.common_mode = false;
        for (int k = 0; k < 3; ++k) {
            const char* name = k == 0 ? "a gap of the line open into the owner's etch" : k == 1 ? "a floating piece in the owner's etch" : "a loop outside the etch";
            const char* why = k == 0 ? "opens into the etch" : k == 1 ? "does not close" : "no etch in the owner's loop";
            const ChipLayout B = make(k == 0, k == 1, k == 2);
            const auto X = flux_coupling(B, 1, g, 200), Y = flux_coupling(B, 1, lo, 200), P = flux_coupling(B, 1, MeshOptions{4.0, 60.0, 2.0}, 200);
            std::printf("  %s: M %.4f pH, M_cm %s (%s)\n", name, X.M_pH, std::isnan(X.M_cm_pH) ? "not a number" : "a number", X.note.c_str());
            CHECK(X.ok && X.M_pH == Y.M_pH && (k == 2) == (X.M_pH < 1e-3) && std::isnan(X.M_cm_pH) && std::isnan(X.M_cm_signed_pH) && X.note.find(why) != std::string::npos && flux_cm_T1_us(X.M_cm_pH, 15, 5.5) == 0,
                  "%s: ok %d, M %.6f pH (%.6f pH from the loop alone), M_cm %.3f pH, '%s'", name, int(X.ok), X.M_pH, Y.M_pH, X.M_cm_pH, X.note.c_str());
            CHECK(P.ok && std::isnan(P.M_cm_pH) && P.note.find(why) != std::string::npos, "%s, method of moments: ok %d, M_cm %.3f pH, '%s'", name, int(P.ok), P.M_cm_pH, P.note.c_str());
        }
        CHECK(std::isnan(FluxCoupling{}.M_cm_pH) && std::isnan(FluxCoupling{}.M_cm_signed_pH), "an M_cm that nothing has evaluated is a number");
        {   // a window object used for a second solve keeps nothing of the first
            FluxWindow again = fw0;
            const auto X = flux_coupling(make(false, true, false), "Q1", "FQ1", g, 200, 0, 0, &again);
            CHECK(X.ok && std::isnan(X.M_cm_pH) && again.cell_x.empty() && again.mode.cell.empty() && !again.pieces.empty() && std::isnan(flux_cm_by_charge(again, panel, charge)),
                  "a window used again: %zu cells of the earlier solve, %+.4f pH from them", again.cell_x.size(), flux_cm_by_charge(again, panel, charge));
        }
        {   // the piece with a SQUID of its own: one more SQUID in the owner's etch, and the same M_cm without a weight
            FluxWindow fw;
            const auto X = flux_coupling(make(false, true, false, true), "Q1", "FQ1", g, 200, 0, 0, &fw);
            double mis = 0;
            const double v = std::isnan(X.M_cm_pH) ? 0.0 : window_voltage(fw, g, mis);
            std::printf("  the piece with a SQUID of its own: M %.4f pH, M_cm %+.6f pH, %+.6f pH without a weight; %d other SQUID in the owner's etch\n", X.M_pH, X.M_cm_signed_pH, v, X.etch_squids);
            // (the integrals along the metal differ between two ways round the etch by its net flux, which the film's solve leaves at its tolerance)
            CHECK(X.ok && X.etch_squids == 1 && fw.others.size() == 1 && fw.mode.arms.size() == 4 && std::abs(v - X.M_cm_signed_pH) < 1e-6 && mis < 1e-6 && std::abs(X.M_cm_signed_pH - F.M_cm_signed_pH) > 1e-3,
                  "a second junction owner in the etch: ok %d, %d other SQUIDs, M_cm %+.7f pH against %+.7f pH without a weight (%+.7f pH without the piece), '%s'", int(X.ok), X.etch_squids,
                  X.M_cm_signed_pH, v, F.M_cm_signed_pH, X.note.c_str());
        }
        // a solve cut short: the film's gives no result at all; the charge's no M_cm, with M as it was (the film's solve starts
        // from its own result here, so two iterations are enough for it and not for the charge)
        FluxGrid cut = g; cut.maxit = 5;
        const auto S = flux_coupling(L, 1, cut, 200);
        CHECK(!S.ok && std::isnan(S.M_cm_pH) && S.note.find("did not converge") != std::string::npos, "a solve cut short after 5 iterations: ok %d, '%s'", int(S.ok), S.note.c_str());
        GridField field;
        const auto T2 = flux_coupling_impl(L, "Q1", "FQ1", nullptr, &tight, 200, 0, 0, nullptr, nullptr, &field);
        FluxGrid two = g; two.maxit = 2;
        const auto Q2 = flux_coupling_impl(L, "Q1", "FQ1", nullptr, &two, 200, 0, 0, nullptr, &field);
        CHECK(T2.ok && Q2.ok && std::abs(Q2.M_pH - T.M_pH) < 1e-6 && std::isnan(Q2.M_cm_pH) && Q2.note.find("charge") != std::string::npos && Q2.note.find("did not converge") != std::string::npos,
              "the charge's solve cut short: ok %d, M %.7f pH (%.7f), M_cm %.3f pH, '%s'", int(Q2.ok), Q2.M_pH, T.M_pH, Q2.M_cm_pH, Q2.note.c_str());
    }
}

// ---------------------------------------------------------------- flux_reference: the grid solver on fixed AF-17 windows
// The line budget's flux solves on six windows of AF-17 (the development cells in tests/data/layout): the data qubit's
// own line on the 1 um cells of the convergence check and on the gate's 0.5 um cells, started from the 1 um solve as
// line_budget does it (flux_coupling_pair), the measure qubit's own line, the own lines of a coupler whose SQUID bridges
// its etch along x and of one that bridges it along y, and a line on a neighbour (the crosstalk solve), against recorded
// values: M as the solver gave it when it was first committed (conjugate gradients to a relative residual of 1e-8, complex
// FFTs, every solve started from zero), M_cm with the weight of the mode's current (detail::mode_weight), both solves to
// 1e-9 from zero. Until December 2026 M_cm was weighted by the polar angle, which gave 0.6339 pH for the first window:
// about 0.2 pH of the difference is the etch above the -y T-bar, counted on the wrong side of the SQUID, the rest the
// charge, taken as even in angle.
// A change made for speed must keep M and M_cm within 1e-4 pH of them. About two minutes; label smoke.
static void test_flux_reference() {
    std::puts("[flux_reference] the grid solver's M and M_cm on six AF-17 windows against recorded values (within 1e-4 pH)");
    using namespace layout;
    std::ifstream f(test_data("layout/af17_dev_cells_combined.json"));
    CHECK(bool(f), "cannot open tests/data/layout/af17_dev_cells_combined.json");
    if (!f) return;
    std::stringstream ss; ss << f.rdbuf();
    const ChipLayout L = assemble_chip(alpha1_v11(3), cells_from_json(Json::parse(ss.str())));
    struct Ref { const char* owner; const char* line; double cell, M, M_cm; };
    auto check = [](const Ref& r, const FluxCoupling& F, const char* how) {
        std::printf("  %s <- %s on %.1f um cells (%s): M %.7f pH (recorded %.7f), M_cm %+.7f pH (recorded %+.7f); %d iterations, %.1f s\n", r.owner, r.line, r.cell, how,
                    F.M_pH, r.M, F.M_cm_signed_pH, r.M_cm, F.iterations, F.seconds);
        CHECK(F.ok && std::abs(F.M_pH - r.M) < 1e-4 && std::abs(F.M_cm_signed_pH - r.M_cm) < 1e-4, "%s <- %s on %.1f um cells: M %.7f / %.7f pH, M_cm %+.7f / %+.7f pH", r.owner,
              r.line, r.cell, F.M_pH, r.M, F.M_cm_signed_pH, r.M_cm);
    };
    // the data qubit's own line as the line budget solves it: 1 um, then 0.5 um started from it
    const Ref fine{"Q8", "FQ8", 0.5, 1.9976211, 0.9528394}, coarse{"Q8", "FQ8", 1.0, 1.9439729, 0.9288486};
    FluxGrid g05 = kFluxGrid; g05.cell_um = 0.5;
    const FluxPair P = flux_coupling_pair(L, "Q8", "FQ8", g05);
    check(coarse, P.coarse, "the pair's coarse solve");
    check(fine, P.fine, "started from it");
    const Ref refs[] = {{"Q5", "FQ5", 1.0, 1.9335553, 0.9219810}, {"C5-1", "FC5-1", 1.0, 1.6137974, 0.5038225}, {"C0-2", "FC0-2", 1.0, 1.6277859, 0.5352764},
                        {"Q6", "FQ8", 1.0, 0.0030491, -0.0836412}};
    for (const Ref& r : refs) {
        FluxGrid g = kFluxGrid; g.cell_um = r.cell;
        check(r, flux_coupling(L, r.owner, r.line, g), "from zero");
    }
}
// a minimal sidecar around the members of `quantities`
static std::string sidecar_text(const std::string& quantities, const std::string& schema = "\"forge.materials.v0\"") {
    return "{\"schema\": " + schema + ", \"produced_by\": {\"tool\": \"test\"}, \"quantities\": {" + quantities + "}}";
}
// reading `text` must throw std::runtime_error with `needle` in the message
static bool sidecar_rejected(const std::string& text, const char* needle) {
    try {
        materials_from_json(Json::parse(text));
    } catch (const std::runtime_error& e) {
        if (std::string(e.what()).find(needle) != std::string::npos) return true;
        std::printf("  rejected, but with another message: %s\n", e.what());
    }
    return false;
}
static void test_materials() {
    std::puts("[materials] forge.materials.v0 sidecar: atomforge's placeholder file changes nothing, values reach analyze(), loss tangent on request only, malformed files throw");
    const ChipDesign A0 = alpha1_v11(3);
    const std::string A0_json = json_text(design_to_json(A0));
    // (a) the sidecar exactly as atomforge's writer emits it: materials_contract_json() at atomforge ee734f9, for the
    //     synthetic Cu-Au search and fixed options of its tests/test_materials_contract.cpp. All three quantities are
    //     null placeholders.
    const auto P = load_materials(test_data("materials-contract-CuAu.json"));
    CHECK(P.schema == "forge.materials.v0" && P.produced_by.tool == "atomforge" && P.produced_by.potential_or_method == "Zhou04-EAM" &&
          P.produced_by.commit == "0123456789abcdef0123456789abcdef01234567" && P.produced_by.timestamp == "2026-11-26T12:00:00+00:00" &&
          P.system == std::vector<std::string>({"Cu", "Au"}), "atomforge sidecar metadata");
    bool placeholders = P.quantities.size() == 3;
    for (const auto& q : P.quantities) placeholders = placeholders && q.placeholder && !q.value && q.status == "placeholder";
    CHECK(placeholders && P.find("Q_dielectric") && P.find("loss_tangent") && P.find("junction_gap_ueV") &&
          P.find("Q_dielectric")->unit == "dimensionless" && P.find("junction_gap_ueV")->unit == "ueV" &&
          P.find("Q_dielectric")->maps_to == "ChipDesign.materials.Q_dielectric" && P.find("loss_tangent")->maps_to.empty(),
          "atomforge sidecar: three null placeholders with their units and maps_to");
    for (bool lt : {false, true}) {
        ChipDesign A = A0;
        const auto rep = apply_materials(P, A, MaterialsApplyOptions{lt});
        CHECK(json_text(design_to_json(A)) == A0_json && A.Q_dielectric == A0.Q_dielectric && A.gap_ueV == A0.gap_ueV &&
              rep.applied() == 0 && rep.skipped() == 3, "placeholder sidecar must leave alpha1_v11(3) unchanged (loss-tangent opt-in %d)", int(lt));
    }
    {   // the qpuforge defaults quoted beside the placeholders (3e6, 180 ueV) equal Alpha-1's own values: check on other values too
        ChipDesign B = A0; B.Q_dielectric = 1.5e6; B.gap_ueV = 175;
        apply_materials(P, B);
        CHECK(B.Q_dielectric == 1.5e6 && B.gap_ueV == 175, "placeholder sidecar applied a reference default (Q %.6g, gap %.6g)", B.Q_dielectric, B.gap_ueV);
    }
    // (b) a sidecar with values (Q 1e6, gap 190 ueV) reaches the device model
    const auto V = load_materials(test_data("materials-values.json"));
    ChipDesign C = A0;
    const auto rv = apply_materials(V, C);
    CHECK(C.Q_dielectric == 1e6 && C.gap_ueV == 190 && rv.applied() == 2 && rv.skipped() == 1 && rv.lines.size() == 3 &&
          rv.lines[0].applied && rv.lines[0].before == 3e6 && rv.lines[0].after == 1e6 && !rv.lines[1].applied &&
          rv.lines[2].field == "materials.junction_gap_ueV" && rv.lines[2].after == 190, "values sidecar: fields and report");
    {
        ChipDesign C2 = C; C2.Q_dielectric = A0.Q_dielectric; C2.gap_ueV = A0.gap_ueV;
        CHECK(json_text(design_to_json(C2)) == A0_json, "a sidecar may change Q_dielectric and gap_ueV only");
    }
    const auto R0 = analyze(A0), R1 = analyze(C);
    const auto& q0 = R0.q[0]; const auto& q1 = R1.q[0];
    const double T1_formula = 1e6 / (2 * PI * q1.f01 * 1e9 / C.Q_dielectric);     // G_diel = 2 pi f / Q
    std::printf("  Q%d, Q 3e6 -> 1e6 and gap 180 -> 190 ueV: f01 %.4f -> %.4f GHz, T1_diel %.1f -> %.1f us (2 pi f / Q gives %.1f us), T1 %.1f -> %.1f us\n",
                q1.id, q0.f01, q1.f01, q0.T1_diel_us, q1.T1_diel_us, T1_formula, q0.T1_us, q1.T1_us);
    CHECK(std::abs(q1.T1_diel_us / T1_formula - 1) < 1e-12, "T1_diel %.6f us vs 2 pi f / Q %.6f us", q1.T1_diel_us, T1_formula);
    CHECK(std::abs(q1.EJ / q0.EJ - 190.0 / 180.0) < 1e-12, "E_J must scale with the gap (Ambegaokar-Baratoff): ratio %.15f", q1.EJ / q0.EJ);
    CHECK(std::abs(1 / q1.T1_us - (1 / q1.T1_diel_us + 1 / q1.T1_purcell_us)) < 1e-12 / q1.T1_us && q1.T1_us < q0.T1_us,
          "T1 must combine the new dielectric rate with Purcell decay (%.3f vs %.3f us)", q1.T1_us, q0.T1_us);
    {   // Q alone: the frequencies stay put, so every T1_diel scales exactly with Q
        ChipDesign E = A0;
        apply_materials(materials_from_json(Json::parse(sidecar_text(R"("Q_dielectric": {"value": 1.2e7, "unit": "dimensionless", "provenance": "assumed"})"))), E);
        const auto RE = analyze(E);
        double worst = 0; bool same_f = RE.q.size() == R0.q.size();
        for (std::size_t i = 0; same_f && i < RE.q.size(); ++i) {
            same_f = RE.q[i].f01 == R0.q[i].f01;
            worst = std::max(worst, std::abs(RE.q[i].T1_diel_us / R0.q[i].T1_diel_us / 4.0 - 1));
        }
        CHECK(same_f && worst < 1e-12, "Q 3e6 -> 1.2e7: f01 unchanged %d, T1_diel ratio off 4 by %.2e", int(same_f), worst);
    }
    // (c) loss tangent: Q_dielectric = 1/tan(delta) on request only, and only while Q_dielectric is null
    const auto L = load_materials(test_data("materials-loss-tangent.json"));     // Q_dielectric null, loss_tangent 2.5e-7
    {
        ChipDesign F = A0;
        const auto rf = apply_materials(L, F);
        CHECK(F.Q_dielectric == A0.Q_dielectric && rf.applied() == 0 && rf.lines.size() == 3 && rf.lines[1].quantity == "loss_tangent" && !rf.lines[1].applied,
              "loss_tangent must not be applied without the opt-in");
        ChipDesign G = A0;
        const auto rg = apply_materials(L, G, MaterialsApplyOptions{true});
        const auto RG = analyze(G);
        const double T1_tan = 1e6 / (2 * PI * RG.q[0].f01 * 1e9 * 2.5e-7);            // G_diel = 2 pi f tan(delta)
        std::printf("  loss_tangent 2.5e-7 with the opt-in: Q_dielectric %.6g, Q%d T1_diel %.1f us (2 pi f tan(delta) gives %.1f us)\n",
                    G.Q_dielectric, RG.q[0].id, RG.q[0].T1_diel_us, T1_tan);
        CHECK(G.Q_dielectric == 1.0 / 2.5e-7 && G.gap_ueV == A0.gap_ueV && rg.applied() == 1 && rg.lines[1].applied && rg.lines[1].after == G.Q_dielectric &&
              rg.lines[1].note.find("1/loss_tangent") != std::string::npos, "opt-in: Q_dielectric = 1/loss_tangent, recorded in the report");
        CHECK(std::abs(RG.q[0].T1_diel_us / T1_tan - 1) < 1e-12, "T1_diel from the loss tangent %.6f vs %.6f us", RG.q[0].T1_diel_us, T1_tan);
        ChipDesign H = A0;    // a Q_dielectric with a value wins, opt-in or not
        const auto rh = apply_materials(materials_from_json(Json::parse(sidecar_text(
            R"("loss_tangent": {"value": 1e-6, "unit": "dimensionless", "provenance": "assumed"}, "Q_dielectric": {"value": 2e6, "unit": "dimensionless", "provenance": "assumed"})"))), H, MaterialsApplyOptions{true});
        CHECK(H.Q_dielectric == 2e6 && rh.applied() == 1 && !rh.lines[0].applied, "a given Q_dielectric must win over loss_tangent (Q %.6g)", H.Q_dielectric);
    }
    // (d) malformed sidecars are rejected, each with its own message
    const std::string q_ok = R"("Q_dielectric": {"value": 1e6, "unit": "dimensionless"})";
    CHECK(sidecar_rejected(sidecar_text(q_ok, "\"forge.materials.v1\""), "schema must be \"forge.materials.v0\", got \"forge.materials.v1\"") &&
          sidecar_rejected(R"({"quantities": {}})", "no schema member") && sidecar_rejected(sidecar_text(q_ok, "0"), "non-string") &&
          sidecar_rejected("[]", "JSON object"), "a wrong or missing schema must throw");
    CHECK(sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": 1e6, "unit": "ppm"})"), "unit must be \"dimensionless\"") &&
          sidecar_rejected(sidecar_text(R"("junction_gap_ueV": {"value": 0.19, "unit": "meV"})"), "unit must be \"ueV\"") &&
          sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": 1e6})"), "unit is missing"), "a wrong or missing unit must throw");
    CHECK(sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": 0, "unit": "dimensionless"})"), "positive finite") &&
          sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": -3e6, "unit": "dimensionless"})"), "positive finite"), "a non-positive Q must throw");
    CHECK(sidecar_rejected(sidecar_text(R"("junction_gap_ueV": {"value": -180, "unit": "ueV"})"), "positive finite") &&
          sidecar_rejected(sidecar_text(R"("loss_tangent": {"value": 0, "unit": "dimensionless"})"), "positive finite") &&
          sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": "3e6", "unit": "dimensionless"})"), "number or null") &&
          sidecar_rejected(sidecar_text(R"("Q_dielectric": {"unit": "dimensionless"})"), "value is missing"), "a bad gap, loss tangent or value type must throw");
    CHECK(sidecar_rejected(sidecar_text(R"("participation_ratio": {"value": 0.1, "unit": "dimensionless"})"), "unknown quantity 'participation_ratio'"),
          "an unknown quantity must throw");
    CHECK(sidecar_rejected(sidecar_text(R"("Rn_spread_pct": {"value": 0.5, "unit": "%"})"), "not part of forge.materials.v0") &&
          sidecar_rejected(sidecar_text(R"("T_eff_mK": {"value": 35, "unit": "mK"})"), "not part of forge.materials.v0"),
          "Rn_spread_pct and the environment fields are not contract quantities");
    CHECK(sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": 3e6, "unit": "dimensionless", "status": "placeholder"})"), "placeholder must have value null") &&
          sidecar_rejected(R"({"schema": "forge.materials.v0", "placeholders": ["quantities.Q_dielectric"], "quantities": {"Q_dielectric": {"value": 3e6, "unit": "dimensionless"}}})",
                           "placeholder must have value null"), "a placeholder that carries a number must throw");
    CHECK(sidecar_rejected(sidecar_text(R"("Q_dielectric": {"value": 1e6, "unit": "dimensionless", "maps_to": "ChipDesign.materials.junction_gap_ueV"})"), "maps_to") &&
          sidecar_rejected(sidecar_text(R"("loss_tangent": {"value": 1e-6, "unit": "dimensionless", "maps_to": "ChipDesign.materials.Q_dielectric"})"), "maps_to"),
          "a maps_to naming another field must throw (loss_tangent is converted, never copied)");
    CHECK(sidecar_rejected(R"({"schema": "forge.materials.v0"})", "quantities must be an object") &&
          sidecar_rejected(sidecar_text(R"("Q_dielectric": 3e6)"), "must be an object"), "a missing quantities block or a bare number must throw");
    // (e) provenance is enumerated on v0 (decision D4), values have physical ranges, placeholder bookkeeping must agree
    {
        const auto accepted = [](const std::string& text) {
            try { materials_from_json(Json::parse(text)); return true; }
            catch (const std::runtime_error& e) { std::printf("  unexpectedly rejected: %s\n", e.what()); return false; }
        };
        const auto qd = [](const std::string& value, const std::string& extra) {
            return sidecar_text("\"Q_dielectric\": {\"value\": " + value + ", \"unit\": \"dimensionless\"" + extra + "}");
        };
        bool every = true;
        for (const char* p : {"assumed", "dft-loss-tangent", "participation-weighted"})
            every = every && accepted(qd("1e6", std::string(", \"provenance\": \"") + p + "\""));
        for (const char* p : {"literature", "measured"})
            every = every && accepted(qd("1e6", std::string(", \"provenance\": \"") + p + "\", \"reference\": \"lab notebook 7\""));
        every = every && accepted(qd("null", ", \"provenance\": \"placeholder\"")) && accepted(qd("null", ""));
        CHECK(every, "every enumerated provenance must be accepted (a null value may omit it)");
        CHECK(sidecar_rejected(qd("1e6", ", \"provenance\": \"guess\""), "unknown provenance \"guess\" (forge.materials.v0 allows placeholder, assumed, literature") &&
              sidecar_rejected(qd("null", ", \"provenance\": \"DFT\""), "unknown provenance \"DFT\"") &&
              sidecar_rejected(qd("1e6", ""), "a value needs a provenance") &&
              sidecar_rejected(qd("1e6", ", \"provenance\": \"literature\""), "needs a reference") &&
              sidecar_rejected(qd("1e6", ", \"provenance\": \"measured\", \"reference\": \"\""), "needs a reference") &&
              sidecar_rejected(qd("1e6", ", \"provenance\": \"assumed\", \"reference\": 7"), "reference must be a string"),
              "an unknown or missing provenance, or a literature/measured value without a reference, must throw");
        const std::string a = ", \"provenance\": \"assumed\"";
        const auto gap = [&](const std::string& v) { return sidecar_text("\"junction_gap_ueV\": {\"value\": " + v + ", \"unit\": \"ueV\"" + a + "}"); };
        const auto lt = [&](const std::string& v) { return sidecar_text("\"loss_tangent\": {\"value\": " + v + ", \"unit\": \"dimensionless\"" + a + "}"); };
        CHECK(sidecar_rejected(qd("500", a), "value 500 is out of range [1000, 1e+10] dimensionless") && sidecar_rejected(qd("2e10", a), "out of range") &&
              sidecar_rejected(gap("5"), "value 5 is out of range [10, 3000] ueV") && sidecar_rejected(gap("1.8e5"), "out of range") &&
              sidecar_rejected(lt("0.01"), "out of range [1e-10, 0.001]") && sidecar_rejected(lt("1e-12"), "out of range") &&
              accepted(qd("1e3", a)) && accepted(qd("1e10", a)) && accepted(gap("10")) && accepted(gap("3000")) && accepted(lt("1e-10")) && accepted(lt("1e-3")),
              "values outside the physical ranges must throw, the bounds themselves are accepted");
        const std::string ph = R"("Q_dielectric": {"value": null, "unit": "dimensionless", "provenance": "placeholder"})";
        const auto top = [&](const std::string& extra, const std::string& q) {
            return "{\"schema\": \"forge.materials.v0\", \"produced_by\": {\"tool\": \"test\"}, " + extra + "\"quantities\": {" + q + "}}";
        };
        CHECK(sidecar_rejected(top(R"("placeholders": ["quantities.loss_tangent"], )", ph), "placeholders lists \"quantities.loss_tangent\", which is not a quantity") &&
              sidecar_rejected(top(R"("placeholders": ["Q_dielectric"], )", ph), "which is not a quantity") &&
              sidecar_rejected(top(R"("contains_placeholders": false, )", ph), "contains_placeholders is false but a quantity is a placeholder") &&
              sidecar_rejected(top(R"("contains_placeholders": true, )", q_ok.substr(0, q_ok.size() - 1) + a + "}"), "contains_placeholders is true but no quantity") &&
              sidecar_rejected(top(R"("contains_placeholders": "yes", )", ph), "contains_placeholders must be true or false") &&
              sidecar_rejected(R"({"schema": "forge.materials.v0", "quantities": {}})", "produced_by.tool is missing") &&
              sidecar_rejected(R"({"schema": "forge.materials.v0", "produced_by": {"commit": "x"}, "quantities": {}})", "produced_by.tool is missing") &&
              accepted(top(R"("placeholders": ["quantities.Q_dielectric"], "contains_placeholders": true, )", ph)),
              "placeholder bookkeeping must agree with the quantities, and the producer must be named");
    }
    // (f) materials apply --out (decision D2): the written chip carries the applied values, keeps every Rn_kOhm (D1) and
    //     names its sidecar in a materials_source block that design_from_json() ignores
    {
        CHECK(materials_detail::sha256_hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" &&
              materials_detail::sha256_hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855" &&
              materials_detail::sha256_hex(std::string(1000, 'a')) == "41edece42d63e8d9bf515a9ba6932e1c20cbc9f5a5d134645adb5db1b9737ea3",
              "SHA-256 test vectors (FIPS 180-4 'abc', empty, 1000 x 'a')");
        const std::string chip = temp_path("apply_in.json"), out = temp_path("apply_out.json"), out2 = temp_path("apply_out2.json");
        save_design(A0, chip);
        const std::string sidecar = test_data("materials-values.json");
        const auto r = materials_apply_file(chip, sidecar, out);
        const ChipDesign W = load_design(out), In = load_design(chip);   // compare with the chip as read from the file
        ChipDesign CI = In;
        apply_materials(V, CI);
        bool same_rn = W.qubits.size() == In.qubits.size();
        for (std::size_t i = 0; same_rn && i < W.qubits.size(); ++i) same_rn = W.qubits[i].Rn_kOhm == In.qubits[i].Rn_kOhm;
        const auto RW = analyze(W), RC = analyze(CI);
        const bool same_json = json_text(design_to_json(W)) == json_text(design_to_json(CI));
        CHECK(W.Q_dielectric == 1e6 && W.gap_ueV == 190 && same_rn && same_json && RW.q[0].f01 == RC.q[0].f01 && RW.q[0].f01 != R0.q[0].f01 &&
              r.report.applied() == 2,
              "materials apply --out: the written chip equals the in-memory application (%d), every Rn_kOhm kept (%d), f01 %.4f -> %.4f GHz (in memory %.4f)",
              int(same_json), int(same_rn), R0.q[0].f01, RW.q[0].f01, RC.q[0].f01);
        const Json written = Json::parse(materials_detail::read_file(out));
        const Json& ms = written["materials_source"];
        const std::string sha = materials_detail::sha256_hex(materials_detail::read_file(sidecar));
        bool lines = ms["quantities"].size() == 3;
        for (std::size_t i = 0; lines && i < 3; ++i) {
            const Json& l = ms["quantities"][i];
            lines = l["quantity"].str() == rv.lines[i].quantity && l["applied"].boolean() == rv.lines[i].applied && l["after"].num() == rv.lines[i].after;
        }
        CHECK(ms["tool"].str() == "qpuforge materials apply" && ms["schema"].str() == "forge.materials.v0" && ms["sidecar"].str() == sidecar &&
              ms["sidecar_sha256"].str() == sha && ms["produced_by"]["tool"].str() == "hand-written test fixture" && lines &&
              ms["quantities"][0]["provenance"].str() == "assumed" && ms["quantities"][1]["provenance"].is_null() &&
              !ms["loss_tangent_opt_in"].boolean() && ms["gap_policy"].str().find("fixed Rn_kOhm") == 0 && !ms.has("previous"),
              "materials_source names the sidecar (sha256 %s), its producer and each quantity's provenance", sha.c_str());
        materials_apply_file(out, test_data("materials-loss-tangent.json"), out2, MaterialsApplyOptions{true});
        const Json chained = Json::parse(materials_detail::read_file(out2));
        const ChipDesign W2 = load_design(out2);
        CHECK(W2.Q_dielectric == 1.0 / 2.5e-7 && W2.gap_ueV == 190 && chained["materials_source"]["loss_tangent_opt_in"].boolean() &&
              chained["materials_source"]["previous"]["sidecar_sha256"].str() == sha,
              "a second apply keeps the first materials_source as `previous`");
        bool overwrite = false, bad_left_nothing = false;
        try { materials_apply_file(chip, sidecar, chip); } catch (const std::runtime_error& e) { overwrite = std::string(e.what()).find("would overwrite an input file") != std::string::npos; }
        const std::string bad = temp_path("apply_bad_sidecar.json"), never = temp_path("apply_never.json");
        { std::ofstream f(bad); f << sidecar_text(R"("Q_dielectric": {"value": 1e6, "unit": "dimensionless", "provenance": "guess"})"); }
        std::remove(never.c_str());
        try { materials_apply_file(chip, bad, never); } catch (const std::runtime_error& e) {
            bad_left_nothing = std::string(e.what()).find(bad + ": materials sidecar: Q_dielectric: unknown provenance") == 0 && !std::ifstream(never);
        }
        CHECK(overwrite && bad_left_nothing, "apply refuses to overwrite its input (%d) and writes nothing for a bad sidecar (%d)", int(overwrite), int(bad_left_nothing));
        for (const auto& f : {chip, out, out2, bad}) std::remove(f.c_str());
    }
    // (g) the hand-written Alpha-1 v1.1 sidecar (decision D5, first half): it loads and validates, every number is
    //     "assumed" and says why, and it repeats the committed chip's own values, so applying it changes no number
    {
        const std::string path = test_data("../../designs/alpha1-v11/materials-alpha1-v11-handwritten.json");
        const auto H = load_materials(path);
        const Json raw = Json::parse(materials_detail::read_file(path));
        bool explained = H.quantities.size() == 3 && H.find("Q_dielectric") && H.find("junction_gap_ueV") && H.find("loss_tangent");
        for (const auto& q : H.quantities)
            if (q.value) explained = explained && q.provenance == "assumed" && q.reference.empty() &&
                                     raw["quantities"][q.name]["reason"].type() == Json::Type::Str;
        CHECK(explained && *H.find("Q_dielectric")->value == 3e6 && *H.find("junction_gap_ueV")->value == 180 && !H.find("loss_tangent")->value &&
              !raw["contains_placeholders"].boolean() && H.produced_by.tool.find("hand-written") == 0,
              "hand-written Alpha-1 v1.1 sidecar: Q 3e6 and gap 180 ueV, provenance assumed with a reason, no loss tangent, no placeholders");
        const ChipDesign A = load_design(test_data("../../designs/alpha1-v11/alpha1_v11.json"));
        ChipDesign B = A;
        const auto rep = apply_materials(H, B);
        CHECK(rep.applied() == 2 && rep.skipped() == 1 && json_text(design_to_json(B)) == json_text(design_to_json(A)) &&
              rep.lines[0].note == "provenance assumed",
              "the hand-written sidecar applies both values to the committed Alpha-1 v1.1 chip and changes none of its numbers");
    }
    {   // file errors name the file; a hand-built sidecar with a bad value throws before the design is touched
        bool missing = false, named = false, threw = false;
        try { load_materials(temp_path("no_such_sidecar.json")); } catch (const std::runtime_error& e) { missing = std::string(e.what()).find("cannot open") != std::string::npos; }
        const std::string chip = temp_path("chip_as_sidecar.json");
        save_design(A0, chip);
        try { load_materials(chip); } catch (const std::runtime_error& e) { named = std::string(e.what()).find(chip + ": materials sidecar: schema") == 0; }
        std::remove(chip.c_str());
        MaterialsSidecar bad = V;
        for (auto& q : bad.quantities) if (q.name == "junction_gap_ueV") q.value = -1.0;
        ChipDesign K = A0;
        try { apply_materials(bad, K); } catch (const std::runtime_error&) { threw = true; }
        CHECK(missing && named && threw && json_text(design_to_json(K)) == A0_json,
              "file errors (missing %d, named %d); a failed apply must leave the design unchanged (threw %d)", int(missing), int(named), int(threw));
    }
}

// ---------------------------------------------------------------- lattice surgery (surgery.hpp)
// Single-fault distance check with uniform edge weights. The graph is built from every mechanism that flips one or two
// decoded detectors; parallel edges (same detectors, different observable flag) keep the flag with the larger total
// probability, then every weight is set equal. Every mechanism, hyperedges included, is then decoded. Mechanisms the
// matching gets wrong are counted with their total probability and split into coherent-ZZ twirl terms and the rest.
struct SingleFaults { std::size_t faults{0};   // mechanisms per observable's DEM
                      int uncorrected{0}, uncorrected_other{0}, undetectable{0}; double uncorrected_p{0}; };
static SingleFaults surgery_single_faults(SurgerySetup& M) {
    const auto fk = surgery_fault_signatures(M);
    SingleFaults r; DecodeScratch ws;
    r.faults = fk.empty() ? 0 : fk[0].size();
    for (std::size_t o = 0; o < fk.size(); ++o) {
        std::map<std::pair<int, int>, std::pair<double, double>> acc;   // (a, b) -> total p with observable 0 / 1
        for (const auto& f : fk[o]) {
            if (f.dets.empty() || f.dets.size() > 2) continue;
            auto& v = acc[{f.dets[0], f.dets.size() == 2 ? f.dets[1] : -1}];
            (f.obs ? v.second : v.first) += f.p;
        }
        DetectorErrorModel U; U.n_det = M.dem[o].n_det;
        for (const auto& [k, v] : acc) U.edges.push_back({k.first, k.second, v.second > v.first, 0.01});
        MatchingDecoder dec(U);
        for (const auto& f : fk[o]) {
            if (f.dets.empty()) { r.undetectable += f.obs; continue; }
            if (dec.decode(f.dets, ws) == int(f.obs)) continue;
            ++r.uncorrected; r.uncorrected_p += f.p;
            if (f.what != "ZZ") ++r.uncorrected_other;
        }
    }
    return r;
}

static bool surgery_failed(const SurgeryCheck& c) { return c.fired || c.wrong_observables || c.wrong_reference || c.random_reference; }

// leakage-on variants of a noise model, for the comparisons of the two frame runners
static NoiseModel with_leakage(const ChipDesign& D, const ChipReport& R, NoiseModel nm, bool removing_reset, bool dqlr) {
    nm.leakage = true; nm.leak_1q = 1e-3; nm.leak_transport = 0.2; nm.reset_removes_leakage = removing_reset;
    nm.dqlr = dqlr; nm.dqlr_eff = 0.98; nm.dqlr_err = 5e-4;
    for (const auto& p : R.pairs) if (p.designed) {
        const int a = D.index_of(p.a), b = D.index_of(p.b);
        const int mover = D.qubits[std::size_t(a)].role == "data" ? b : a;
        nm.leak_cz[{std::min(a, b), std::max(a, b)}] = {mover, 2e-3};
    }
    return nm;
}

// ---------------------------------------------------------------- herald weights derived from the leakage model
// The model's prior (probability that a measure qubit is leaked at its readout) against the sampler: the expected
// number of true heralds per shot is the sum of the priors times the fidelity.
static double model_true_heralds(const MemorySetup& M, double fidelity) {
    double s = 0; for (double p : M.herald_model.prior) s += p;
    return s * fidelity;
}
// failures of the streaming decoder alone on the syndromes of a herald run: heralds sampled (same draws) but not used
static long plain_stream(const MemorySetup& M, const StreamingUnionFind& S, long shots, std::uint64_t seed, FrameRunOptions o) {
    o.herald.use_in_decoder = false; o.stream = &S;
    return run_memory_frame(M, shots, seed, o).logical_errors;
}
// per-shot records (ShotRecord): failures recorded, shots on which two records hold the same syndrome, distinct syndromes
static long record_failures(const ShotRecord& r) { long n = 0; for (std::uint8_t f : r.failed) n += f; return n; }
static long record_same(const ShotRecord& a, const ShotRecord& b) {
    long n = 0;
    for (std::size_t s = 0; s < std::min(a.syndrome.size(), b.syndrome.size()); ++s) n += a.syndrome[s] == b.syndrome[s];
    return n;
}
static long record_distinct(const ShotRecord& r) {
    auto v = r.syndrome; std::sort(v.begin(), v.end());
    return long(std::unique(v.begin(), v.end()) - v.begin());
}
static void test_herald_weights() {
    std::puts("[herald weights] weights derived from the leakage model: the model's leak probabilities against the sampler, logical gain against the fixed factors");
    const auto D = surface_chip(5); const auto R = analyze(D);
    const auto nm = stressed_leakage(D, R, 2e-3);
    auto M = prepare_memory(D, R, nm, 10);
    prepare_herald_model(M);
    const auto& H = M.herald_model;
    const long shots = 20000;
    FrameRunOptions fixed; fixed.herald.on = true;
    FrameRunOptions blind = fixed; blind.herald.use_in_decoder = false;
    FrameRunOptions der = fixed; der.herald.derived = true;
    ShotRecord xb, xf, xd;                                   // per-shot records of the first three runs (part 5)
    FrameRunOptions blind_r = blind, fixed_r = fixed, der_r = der; blind_r.record = &xb; fixed_r.record = &xf; der_r.record = &xd;
    const auto rb = run_memory_frame(M, shots, 515, blind_r), rf = run_memory_frame(M, shots, 515, fixed_r), rd = run_memory_frame(M, shots, 515, der_r);
    // 1. the leakage chain against the Monte Carlo, and how much of each herald it explains
    const double mc_true = rb.heralds_per_shot * rb.herald_true_frac, model_true = model_true_heralds(M, fixed.herald.fidelity);
    std::size_t edges = 0; for (const auto& v : H.cond) edges += v.size();
    std::printf("  d=5, 10 rounds, CZ leakage 2e-3: true heralds per shot %.4f sampled, %.4f from the model (%+.1f%%); the look-back of %d rounds leaves at most %.3f of a herald unexplained\n",
                mc_true, model_true, 100 * (model_true / mc_true - 1), H.max_rounds, H.worst_unexplained);
    std::printf("  %ld consequence signatures, %zu (bit, edge) entries; conditional fault probability kept %.1f, below the pruning limit %.1f, without a graph edge %.2f\n",
                H.requests, edges, H.kept_mass, H.pruned_mass, H.dropped_mass);
    CHECK(std::abs(model_true / mc_true - 1) < 0.05, "leak probability at readout: model %.4f vs sampled %.4f true heralds per shot", model_true, mc_true);
    CHECK(H.worst_unexplained < 0.05 && H.dropped_mass < 0.02 * H.kept_mass, "leakage chain: %.3f unexplained, %.2f of %.1f without an edge", H.worst_unexplained,
          H.dropped_mass, H.kept_mass);
    // 2. logical gain on the same syndromes, exact matching and union-find
    FrameRunOptions ub = blind, uf = fixed, ud = der; ub.method = uf.method = ud.method = DecodeMethod::UnionFind;
    const auto qb = run_memory_frame(M, shots, 515, ub), qf = run_memory_frame(M, shots, 515, uf), qd = run_memory_frame(M, shots, 515, ud);
    std::printf("  same syndromes, %ld shots: exact matching %ld failures without heralds, %ld fixed factors, %ld derived weights; union-find %ld, %ld, %ld\n",
                shots, rb.logical_errors, rf.logical_errors, rd.logical_errors, qb.logical_errors, qf.logical_errors, qd.logical_errors);
    CHECK(100 * rd.logical_errors <= 102 * rf.logical_errors && 10 * rd.logical_errors < 8 * rb.logical_errors, "derived weights, exact matching: %ld (fixed %ld, none %ld)",
          rd.logical_errors, rf.logical_errors, rb.logical_errors);
    CHECK(100 * qd.logical_errors <= 102 * qf.logical_errors && 10 * qd.logical_errors < 8 * qb.logical_errors, "derived weights, union-find: %ld (fixed %ld, none %ld)",
          qd.logical_errors, qf.logical_errors, qb.logical_errors);
    // 3. heralds that never fire change nothing; the fixed-factor result does not depend on the model being built
    FrameRunOptions never = der; never.herald.fidelity = 0; never.herald.false_rate = 0;
    const auto rn = run_memory_frame(M, shots, 515, never), plain = run_memory_frame(M, shots, 515);
    const auto M0 = prepare_memory(D, R, nm, 10);
    const auto rf0 = run_memory_frame(M0, shots, 515, fixed);
    CHECK(rn.logical_errors == plain.logical_errors && rf0.logical_errors == rf.logical_errors, "no heralds: %ld vs %ld failures; fixed factors %ld vs %ld",
          rn.logical_errors, plain.logical_errors, rf0.logical_errors, rf.logical_errors);
    // 4. the streaming decoder with heralds: one window over the whole shot is the batch decoder, and a sliding window
    //    uses the heralds too (the run and its comparison are decoded by the same decoder)
    {
        const int nd = int(M.exp.detectors.size());
        const StreamingUnionFind whole(nd, M.dem.edges, M.exp.detector_round, M.exp.rounds + 2, 1), slide(nd, M.dem.edges, M.exp.detector_round, 6, 3);
        FrameRunOptions wd = der, wf = fixed, sb = blind, sd = der, sn = never; wd.stream = wf.stream = &whole; sb.stream = sd.stream = sn.stream = &slide;
        const auto a = run_memory_frame(M, shots, 515, wd), b = run_memory_frame(M, shots, 515, wf);
        const auto c = run_memory_frame(M, shots, 515, sb), e = run_memory_frame(M, shots, 515, sd), f = run_memory_frame(M, shots, 515, sn);
        std::printf("  streaming union-find with heralds: one window %ld derived, %ld fixed (batch %ld, %ld); window 6 / commit 3: %ld without heralds, %ld derived\n",
                    a.logical_errors, b.logical_errors, qd.logical_errors, qf.logical_errors, c.logical_errors, e.logical_errors);
        CHECK(a.logical_errors == qd.logical_errors && b.logical_errors == qf.logical_errors, "one window with heralds is not the batch decoder (%ld vs %ld, %ld vs %ld)",
              a.logical_errors, qd.logical_errors, b.logical_errors, qf.logical_errors);
        // heralds that are sampled and ignored, and heralds that never fire, both leave the plain streaming decoder
        CHECK(c.logical_errors != qb.logical_errors && 10 * e.logical_errors < 8 * c.logical_errors && f.logical_errors == plain_stream(M, slide, shots, 515, never),
              "streaming with heralds: blind %ld (batch %ld), never firing %ld, derived %ld", c.logical_errors, qb.logical_errors, f.logical_errors, e.logical_errors);
    }
    // 5. the per-shot records: they hold every failure, and the three runs saw the same syndrome on every shot, so
    //    they can be compared shot by shot (the decoder's input differs, the sampled shot does not)
    {
        long only_f = 0, only_b = 0;
        for (std::size_t s = 0; s < xb.failed.size(); ++s) { only_f += xf.failed[s] && !xb.failed[s]; only_b += xb.failed[s] && !xf.failed[s]; }
        const long same = std::min(record_same(xb, xf), record_same(xb, xd)), distinct = record_distinct(xb);
        std::printf("  per-shot records: the same syndrome in all three runs on %ld of %ld shots (%ld distinct syndromes); fixed against none, shot by shot: %ld fail only with the fixed factors, %ld only without heralds\n",
                    same, shots, distinct, only_f, only_b);
        CHECK(record_failures(xb) == rb.logical_errors && record_failures(xf) == rf.logical_errors && record_failures(xd) == rd.logical_errors && same == shots &&
              2 * distinct > shots && only_f - only_b == rf.logical_errors - rb.logical_errors,
              "per-shot records: failures %ld / %ld / %ld (runs %ld / %ld / %ld), the same syndrome on %ld of %ld shots, %ld distinct", record_failures(xb),
              record_failures(xf), record_failures(xd), rb.logical_errors, rf.logical_errors, rd.logical_errors, same, shots, distinct);
    }
}

// ---------------------------------------------------------------- data-qubit leakage heralding (DQLR with transfer)
static void test_dqlr_herald() {
    std::puts("[dqlr herald] DQLR that leaves the leakage on the measure qubit: sampler against the model, heralds of data-qubit leakage, logical gain");
    const auto D = surface_chip(5); const auto R = analyze(D);
    // the data qubits leak (2e-3 per CZ); leakage-removing reset and DQLR
    auto nm = noise_model(D, R);
    nm.leakage = true; nm.leak_1q = 0; nm.leak_transport = 0.05; nm.reset_removes_leakage = true; nm.dqlr = true; nm.dqlr_eff = 0.98; nm.dqlr_err = 5e-4;
    for (const auto& p : R.pairs) if (p.designed) {
        const int a = D.index_of(p.a), b = D.index_of(p.b);
        nm.leak_cz[{std::min(a, b), std::max(a, b)}] = {D.qubits[std::size_t(a)].role == "data" ? a : b, 2e-3};
    }
    const long shots = 20000;
    FrameRunOptions h; h.herald.on = true; h.herald.derived = true;
    FrameRunOptions blind = h; blind.herald.use_in_decoder = false;
    // dump (the 0.4 model): the measure-qubit readout sees almost none of the data-qubit leakage
    auto Md = prepare_memory(D, R, nm, 10);
    prepare_herald_model(Md);
    ShotRecord xdb, xtb;                                     // per-shot records of the runs without heralds
    FrameRunOptions blind_d = blind, blind_t = blind; blind_d.record = &xdb; blind_t.record = &xtb;
    const auto db = run_memory_frame(Md, shots, 616, blind_d), dd = run_memory_frame(Md, shots, 616, h);
    // transfer
    auto nt = nm; nt.dqlr_transfer = true;
    auto Mt = prepare_memory(D, R, nt, 10);
    prepare_herald_model(Mt);
    const auto tb = run_memory_frame(Mt, shots, 616, blind_t), td = run_memory_frame(Mt, shots, 616, h);
    const double mc_d = db.heralds_per_shot * db.herald_true_frac, mc_t = tb.heralds_per_shot * tb.herald_true_frac;
    const double mo_d = model_true_heralds(Md, h.herald.fidelity), mo_t = model_true_heralds(Mt, h.herald.fidelity);
    std::printf("  d=5, 10 rounds, data-qubit CZ leakage 2e-3, %.2f leakage events per shot; true heralds per shot: dump %.4f (model %.4f), transfer %.4f (model %.4f)\n",
                tb.leak_events_per_shot, mc_d, mo_d, mc_t, mo_t);
    std::printf("  leaked fraction data / measure: dump %.2e / %.2e, transfer %.2e / %.2e\n", db.leak_frac_data, db.leak_frac_meas, tb.leak_frac_data, tb.leak_frac_meas);
    std::printf("  failures of %ld: dump %ld without heralds, %ld with; transfer %ld without heralds, %ld with derived weights\n", shots, db.logical_errors, dd.logical_errors,
                tb.logical_errors, td.logical_errors);
    CHECK(std::abs(mo_t / mc_t - 1) < 0.05 && std::abs(mo_d / mc_d - 1) < 0.15, "true heralds per shot: transfer %.4f vs model %.4f, dump %.4f vs model %.4f", mc_t, mo_t, mc_d, mo_d);
    // most leakage events are now heralded one round later: about eff x fidelity of them (less those that end first)
    CHECK(mc_t > 0.8 * tb.leak_events_per_shot && mc_t > 5 * mc_d, "transfer heralds %.4f per shot for %.4f events (dump %.4f)", mc_t, tb.leak_events_per_shot, mc_d);
    CHECK(tb.leak_frac_meas > 5 * db.leak_frac_meas && tb.leak_frac_data < 1.5 * db.leak_frac_data, "leaked fractions: transfer %.2e / %.2e, dump %.2e / %.2e",
          tb.leak_frac_data, tb.leak_frac_meas, db.leak_frac_data, db.leak_frac_meas);
    CHECK(10 * td.logical_errors < 7 * tb.logical_errors, "the heralds of transferred leakage do not lower the logical error by 30%% (%ld vs %ld)", td.logical_errors, tb.logical_errors);
    CHECK(Mt.herald_model.worst_unexplained < 0.01, "transfer: %.3f of a herald unexplained", Mt.herald_model.worst_unexplained);
    // transfer off: bit for bit the sampler of before (the flag alone changes nothing without DQLR)
    auto n0 = stressed_leakage(D, R, 2e-3), n1 = n0; n1.dqlr_transfer = true;
    ShotRecord x0, x1; FrameRunOptions o0, o1; o0.record = &x0; o1.record = &x1;
    const auto r0 = run_memory_frame(prepare_memory(D, R, n0, 6), 5000, 9, o0), r1 = run_memory_frame(prepare_memory(D, R, n1, 6), 5000, 9, o1);
    CHECK(r0.logical_errors == r1.logical_errors && r0.leak_frac_meas == r1.leak_frac_meas && r0.mean_defects == r1.mean_defects, "the transfer flag without DQLR changed the run");
    // the dump and the transfer share each shot's random stream: their syndromes agree until a removal pulse finds a
    // leaked data qubit, so the shots in which none does are the same in both (paired comparisons); with the flag
    // alone (no DQLR) every shot is the same
    const long same_dt = record_same(xdb, xtb), same_01 = record_same(x0, x1);
    std::printf("  per-shot records: dump and transfer without heralds see the same syndrome on %ld of %ld shots; the flag without DQLR on %ld of 5000\n",
                same_dt, shots, same_01);
    CHECK(record_failures(xdb) == db.logical_errors && record_failures(xtb) == tb.logical_errors && 10 * same_dt > shots && same_dt < shots &&
          same_01 == 5000 && x0.failed == x1.failed,
          "per-shot records: dump %ld / %ld failures, transfer %ld / %ld, the same syndrome on %ld of %ld shots; flag alone %ld of 5000", record_failures(xdb),
          db.logical_errors, record_failures(xtb), tb.logical_errors, same_dt, shots, same_01);
}

// ---------------------------------------------------------------- operation counts of the streaming decoder
static void test_stream_ops() {
    std::puts("[stream ops] operation counters of the union-find decoders, the pre-decoder, the profile runner");
    const auto D = surface_chip(5); const auto R = analyze(D); const auto nm = noise_model(D, R);
    const auto M = prepare_memory(D, R, nm, 12);
    const int nd = int(M.exp.detectors.size());
    const auto& uf = M.decoder->union_find();
    // 1. counting changes nothing; the counts add up
    {
        Xoshiro256 rng(31);
        UFScratch a, b; StreamScratch sa, sb, sp;
        const StreamingUnionFind S(nd, M.dem.edges, M.exp.detector_round, 6, 3);
        long differ = 0, bad_counts = 0, uncleared = 0, pre_pairs = 0, trials = 3000, cleared = 0, with_defects = 0;
        std::vector<int> def; std::vector<std::uint8_t> on(static_cast<std::size_t>(nd)), got(static_cast<std::size_t>(nd));
        for (long t = 0; t < trials; ++t) {
            std::fill(on.begin(), on.end(), 0);
            for (const auto& e : M.dem.edges) if (rng.uniform() < (t % 2 ? 3 : 1) * e.p) { on[std::size_t(e.a)] ^= 1; if (e.b >= 0) on[std::size_t(e.b)] ^= 1; }
            def.clear(); for (int k = 0; k < nd; ++k) if (on[std::size_t(k)]) def.push_back(k);
            UFOpCounts c;
            const int p0 = uf.decode(def, a), p1 = uf.decode_counted(def, b, c);
            if (p0 != p1 || a.correction != b.correction) ++differ;
            if (c.loads != long(def.size()) || c.corrections != long(b.correction.size()) || c.growth_iters != b.iterations || c.finds < c.unions || c.hops < 0 ||
                c.edge_updates > c.edge_visits || (!def.empty() && c.peel_steps < c.corrections))
                ++bad_counts;
            StreamOptions so; so.count = true;
            const int q0 = S.decode(def, sa), q1 = S.decode(def, sb, so);
            if (q0 != q1 || sa.committed != sb.committed) ++differ;
            long commits = 0, loads = 0;
            for (int w = 0; w < S.n_windows(); ++w) {
                commits += sb.counts[std::size_t(w)].commits; loads += sb.counts[std::size_t(w)].loads;
                if ((sb.cleared[std::size_t(w)] == 0) != (sb.counts[std::size_t(w)].loads == 0) || sb.cleared[std::size_t(w)] == 1) ++bad_counts;
            }
            if (commits != long(sb.committed.size()) || loads < long(def.size())) ++bad_counts;
            // the pre-decoder: the committed correction still clears the syndrome
            so.predecode = true;
            S.decode(def, sp, so);
            std::fill(got.begin(), got.end(), 0);
            for (auto [x, y] : sp.committed) { got[std::size_t(x)] ^= 1; if (y >= 0) got[std::size_t(y)] ^= 1; }
            if (got != on) ++uncleared;
            for (int w = 0; w < S.n_windows(); ++w) { pre_pairs += sp.counts[std::size_t(w)].pre_pairs; cleared += sp.cleared[std::size_t(w)] == 1; with_defects += sp.cleared[std::size_t(w)] != 0; }
        }
        std::printf("  %ld syndromes (d=5, 12 rounds): counted and plain decoding differ on %ld, inconsistent counts on %ld; with the pre-decoder %ld uncleared, %ld pairs removed, %ld of %ld windows with defects cleared\n",
                    trials, differ, bad_counts, uncleared, pre_pairs, cleared, with_defects);
        CHECK(differ == 0 && bad_counts == 0, "operation counters: %ld decodings differ, %ld inconsistent counts", differ, bad_counts);
        CHECK(uncleared == 0 && pre_pairs > 0 && cleared > 0, "pre-decoder: %ld uncleared, %ld pairs, %ld windows cleared", uncleared, pre_pairs, cleared);
    }
    // 2. the profile runner decodes the syndromes of run_memory_frame, and its histograms account for every window
    {
        const StreamingUnionFind S(nd, M.dem.edges, M.exp.detector_round, 6, 3);
        UFCostModel one; one.name = "unit"; one.fixed = 5; for (long& v : one.per) v = 1;
        const long shots = 6000;
        FrameRunOptions so; so.stream = &S;
        ShotRecord xr, xp, xq; FrameRunOptions so_r = so; so_r.record = &xr;
        const auto ref = run_memory_frame(M, shots, 88, so_r);
        const auto P = run_stream_profile(M, S, shots, 88, false, {one}, &xp), Q = run_stream_profile(M, S, shots, 88, true, {one}, &xq);
        long nw = 0, empty = 0; for (const auto& [v, k] : P.cycles_hist[0]) { nw += k; if (v == one.empty) empty += k; }
        long nloads = 0; for (const auto& [v, k] : P.count_hist[0]) nloads += k;
        std::printf("  profile of %ld shots, window 6 / commit 3: %ld failures (run_memory_frame %ld); %ld windows, %.1f%% without defects; with the pre-decoder %ld failures, %.1f%% of the windows with defects cleared\n",
                    shots, P.logical_errors, ref.logical_errors, P.windows, 100.0 * double(P.windows_empty) / double(P.windows), Q.logical_errors,
                    100.0 * double(Q.windows_cleared) / double(Q.windows - Q.windows_empty));
        CHECK(P.logical_errors == ref.logical_errors, "profile runner: %ld failures, run_memory_frame %ld", P.logical_errors, ref.logical_errors);
        CHECK(P.windows == shots * S.n_windows() && nw == P.windows && nloads == P.windows && empty == P.windows_empty && P.windows_cleared == 0 &&
              P.windows_empty + P.windows_uf == P.windows && Q.windows_cleared > 0 && Q.windows_empty + Q.windows_cleared + Q.windows_uf == Q.windows,
              "profile histograms: %ld windows, %ld in the cycle histogram, %ld empty (%ld)", P.windows, nw, empty, P.windows_empty);
        CHECK(StreamProfile::mean(Q.cycles_hist[0]) < StreamProfile::mean(P.cycles_hist[0]) && StreamProfile::quantile(P.cycles_hist[0], 0.999) <= StreamProfile::max(P.cycles_hist[0]) &&
              StreamProfile::mean(P.latency_hist[0]) >= StreamProfile::mean(P.cycles_hist[0]) &&
              StreamProfile::mean(P.stream_latency_hist[0]) >= StreamProfile::mean(P.latency_hist[0]) && !P.stream_late_hist[0].empty(),
              "profile statistics (mean cycles %.2f, with the pre-decoder %.2f)", StreamProfile::mean(P.cycles_hist[0]), StreamProfile::mean(Q.cycles_hist[0]));
        // the per-shot records: the profile runner fails on the same shots as run_memory_frame with the same decoder,
        // and with and without the pre-decoder it sees the same syndromes (paired comparison)
        long only_q = 0, only_p = 0;
        for (std::size_t s = 0; s < xp.failed.size(); ++s) { only_q += xq.failed[s] && !xp.failed[s]; only_p += xp.failed[s] && !xq.failed[s]; }
        std::printf("  per-shot records: plain and run_memory_frame fail on the same shots: %s; with the pre-decoder %ld fail only with it, %ld only without\n",
                    xp.failed == xr.failed ? "yes" : "no", only_q, only_p);
        CHECK(xp.failed == xr.failed && xp.syndrome == xr.syndrome && xq.syndrome == xr.syndrome && record_failures(xq) == Q.logical_errors &&
              only_q - only_p == Q.logical_errors - P.logical_errors && record_distinct(xp) > shots / 2,
              "profile records: %ld failures recorded with the pre-decoder (%ld), same failures as run_memory_frame: %d", record_failures(xq), Q.logical_errors,
              int(xp.failed == xr.failed));
    }
}

static void test_surgery() {
    std::puts("[surgery] multi-patch geometry, ZZ / XX parity measurement: tableau check, memory equivalence, DEM, noise");
    // geometry: two d x d patches and their merged region
    for (int d : {3, 5}) {
        const auto E = surgery_parity(d, 'Z', '0', '0');
        const auto& L = E.sched.lat;
        int nd = 0; for (const auto& st : L.sites) nd += st.data;
        const auto merged = region_faces(E.sched.phases[1].regions[0], L.at);
        int seam_z = 0;
        std::set<int> sep; for (const auto& f : E.phase_faces[0]) sep.insert(f.qubit);
        for (const auto& f : merged) if (!sep.count(f.qubit)) { seam_z += f.type == 'Z'; CHECK(f.type == 'Z', "a new face of a ZZ merge is X type"); }
        CHECK(nd == d * (2 * d + 1), "ZZ lattice d=%d: %d data qubits", d, nd);
        CHECK(int(merged.size()) == d * (2 * d + 1) - 1, "merged d x (2d+1) region has %zu faces", merged.size());
        CHECK(int(E.phase_faces[0].size()) == 2 * (d * d - 1), "two separate patches: %zu faces", E.phase_faces[0].size());
        CHECK(seam_z == d + 1, "ZZ seam has %d new Z faces (expected d+1)", seam_z);
        const auto X = surgery_parity(d, 'X', '+', '+');
        std::set<int> sepx; for (const auto& f : X.phase_faces[0]) sepx.insert(f.qubit);
        int seam_x = 0;
        for (const auto& f : X.phase_faces[1]) if (!sepx.count(f.qubit)) { seam_x += f.type == 'X'; CHECK(f.type == 'X', "a new face of an XX merge is Z type"); }
        CHECK(seam_x == d + 1, "XX seam has %d new X faces (expected d+1)", seam_x);
    }
    // noiseless tableau check: logical inputs, both parities, d = 3 and 5, with and without a separate round before
    // the merge; one seed per experiment
    int runs = 0, bad = 0;
    std::uint64_t seed = 1000;
    SurgeryRounds pre0; pre0.pre = 0;
    for (int d : {3, 5})
        for (char ty : {'Z', 'X'})
            for (const char* in : {"00", "01", "10", "11", "++", "+-", "-+", "--"})
                for (const auto& rr : {SurgeryRounds{}, pre0}) {
                    if (d == 5 && rr.pre == 0) continue;
                    const auto E = surgery_parity(d, ty, in[0], in[1], rr);
                    const auto c = check_surgery_noiseless(E, d == 3 ? 4 : 2, ++seed);
                    ++runs;
                    if (surgery_failed(c)) {
                        ++bad; std::printf("    %s (pre %d): fired %d, wrong observables %d, reference %d/%d\n", E.sched.name.c_str(), rr.pre, c.fired, c.wrong_observables, c.wrong_reference, c.random_reference);
                    }
                }
    std::printf("  noiseless tableau check: %d parity experiments (8 inputs x ZZ, XX x d=3,5; d=3 also merging from the first round), %d failed\n", runs, bad);
    CHECK(bad == 0, "noiseless surgery: %d experiments with a fired detector or a wrong observable", bad);
    {
        const auto E = surgery_parity(3, 'Z', '0', '1');
        const auto c = check_surgery_noiseless(E, 2, 5);
        CHECK(c.observable_values.size() == 3 && c.observable_values[0] == 1 && c.observable_values[1] == 0 && c.observable_values[2] == 1, "ZZ on |01>: outcome m_ZZ = 1");
        const auto Xm = surgery_parity(3, 'X', '+', '-');
        const auto cx = check_surgery_noiseless(Xm, 2, 5);
        CHECK(!cx.observable_values.empty() && cx.observable_values[0] == 1, "XX on |+->: outcome m_XX = 1");
    }
    // negative controls: the check must catch a wrong observable and an inserted error
    {
        auto E = surgery_parity(3, 'Z', '+', '+');            // X_A X_B through a ZZ merge needs the gap qubit at the split
        E.observables[0].bits.pop_back();
        int wrong = 0; for (int s = 0; s < 8; ++s) wrong += check_surgery_noiseless(E, 1, std::uint64_t(100 + s)).wrong_observables;
        CHECK(wrong > 0, "dropping the split byproduct from X_A X_B went unnoticed");
        auto F = surgery_parity(3, 'Z', '0', '0');
        auto& gs = F.circuit.gates;
        std::size_t i = gs.size() / 2;
        while (gs[i].op != Op::MEASURE) ++i;
        Gate g; g.op = Op::U; g.q = {F.sched.lat.data_qubit(1, 1)}; g.u = gates::X(); g.name = "x";
        gs.insert(gs.begin() + std::ptrdiff_t(i), g);
        CHECK(check_surgery_noiseless(F, 1, 1).fired > 0, "an X error in the merged phase fired no detector");
    }
    // single patch through the surgery engine = memory_experiment on the same chip as beta1(3). The two frame runners
    // must agree shot for shot: the error counts after every prefix of 1..120 shots, and the totals over 6000 shots,
    // with plain noise and with leakage (CZ leakage 2e-3, 1q 1e-3, transport 0.2; with a plain or a leakage-removing
    // reset; with DQLR)
    {
        const auto E = surgery_memory(3, 3, 'Z');
        const auto D = surgery_chip(E.sched.lat, "beta1"), B = beta1(3);
        bool same = D.qubits.size() == B.qubits.size() && D.couplings.size() == B.couplings.size();
        for (std::size_t k = 0; same && k < D.qubits.size(); ++k)
            same = D.qubits[k].C_fF == B.qubits[k].C_fF && D.qubits[k].Rn_kOhm == B.qubits[k].Rn_kOhm && D.qubits[k].ro.f_GHz == B.qubits[k].ro.f_GHz &&
                   D.qubits[k].ro.g_MHz == B.qubits[k].ro.g_MHz && D.qubits[k].x_um == B.qubits[k].x_um && D.qubits[k].y_um == B.qubits[k].y_um &&
                   D.qubits[k].feedline == B.qubits[k].feedline && D.qubits[k].role == B.qubits[k].role;
        for (std::size_t k = 0; same && k < D.couplings.size(); ++k) same = D.couplings[k].a == B.couplings[k].a && D.couplings[k].b == B.couplings[k].b && D.couplings[k].C_fF == B.couplings[k].C_fF;
        CHECK(same, "surgery_chip of one d=3 patch differs from beta1(3)");
        const auto R = analyze(B); const auto nm0 = noise_model(B, R);
        struct Variant { const char* name; NoiseModel nm; };
        const std::vector<Variant> variants = {{"plain", nm0}, {"leakage, plain reset", with_leakage(B, R, nm0, false, false)},
                                               {"leakage, leakage-removing reset", with_leakage(B, R, nm0, true, false)},
                                               {"leakage, DQLR", with_leakage(B, R, nm0, true, true)}};
        for (const auto& v : variants)
            for (char basis : {'Z', 'X'}) {
                if (std::string(v.name) == "leakage, DQLR" && basis == 'X') continue;
                const auto Em = basis == 'Z' ? E : surgery_memory(3, 3, 'X');
                const auto M = prepare_memory(B, R, v.nm, 3, basis);
                const auto S = prepare_surgery(B, R, v.nm, Em, basis);
                const auto a = run_memory_frame(M, 6000, 21);
                const auto b = run_surgery_frame(S, 6000, 21);
                int prefix_diff = 0;
                for (long n = 1; n <= 120; ++n) prefix_diff += run_memory_frame(M, n, 33).logical_errors != run_surgery_frame(S, n, 33).errors[0];
                std::printf("  single patch d=3 memory-%c, %s: run_memory_frame %ld errors (detection %.5f, %.3f leakage events/shot), run_surgery_frame %ld (%.5f, %.3f); per-shot prefixes differing %d/120\n",
                            basis, v.name, a.logical_errors, a.detection_rate, a.leak_events_per_shot, b.errors[0], b.detection_rate, b.leak_events_per_shot, prefix_diff);
                CHECK(a.logical_errors == b.errors[0] && a.detection_rate == b.detection_rate && a.leak_events_per_shot == b.leak_events_per_shot && b.errors[0] > 0,
                      "surgery engine differs from the memory experiment (%c, %s)", basis, v.name);
                CHECK(prefix_diff == 0, "surgery engine differs shot by shot (%c, %s)", basis, v.name);
                CHECK(!v.nm.leak_cz.empty() == (a.leak_events_per_shot > 0), "variant %s: leakage events %.3f per shot", v.name, a.leak_events_per_shot);
            }
    }
    // d = 3 ZZ measurement on a Beta-1 physics chip: which observables each basis decodes, graph-like DEM, single-fault
    // distance, noiseless runs clean
    {
        const auto E = surgery_parity(3, 'Z', '0', '0');
        const auto D = surgery_chip(E.sched.lat, "beta1"); const auto R = analyze(D); const auto nm = noise_model(D, R);
        auto quiet = nm; quiet.disable("all");
        const auto Q = prepare_surgery(D, R, quiet, E, 'Z');
        const auto q = run_surgery_frame(Q, 300, 1);
        CHECK(q.any_errors == 0 && q.mean_defects == 0, "noiseless frame run of a ZZ measurement is not clean");
        for (char ty : {'Z', 'X'}) {
            const auto Ey = ty == 'Z' ? E : surgery_parity(3, 'Z', '+', '+');
            auto M = prepare_surgery(D, R, nm, Ey, ty);
            const auto sf = surgery_single_faults(M);
            const auto r = run_surgery_frame(M, 4000, 7);
            std::string names; for (const auto& n : r.names) names += (names.empty() ? "" : ",") + n;
            std::printf("  d=3 ZZ measurement (%c-type decoding: %s): %d detectors, %zu fault mechanisms, hyperedges %d, undetectable %d; uniform-weight decoding "
                        "leaves %d uncorrected (summed over the decoders) (total p %.2e, %d not ZZ-twirl terms);", ty, names.c_str(), r.n_detectors, sf.faults, r.hyperedge_faults,
                        r.undetectable_logical, sf.uncorrected, sf.uncorrected_p, sf.uncorrected_other);
            for (std::size_t k = 0; k < r.names.size(); ++k) std::printf(" %s %.4f", r.names[k].c_str(), r.p[k]);
            std::printf("\n");
            CHECK(names == (ty == 'Z' ? "m_ZZ,Z_A,Z_B" : "X_A X_B"), "ZZ measurement (%c) decodes %s", ty, names.c_str());
            CHECK(r.hyperedge_faults == 0 && r.undetectable_logical == 0 && sf.undetectable == 0, "ZZ measurement DEM (%c) is not graph-like", ty);
            CHECK(sf.uncorrected_other == 0 && sf.uncorrected_p < 1e-7, "ZZ measurement (%c): %d uncorrected single faults (p %.2e)", ty, sf.uncorrected, sf.uncorrected_p);
            CHECK(r.p_any > 0 && r.p_any < 0.05, "ZZ measurement (%c): implausible logical error %.4f", ty, r.p_any);
        }
        // XX on |++> decodes m_XX and both patch logicals; an observable of the wrong type is refused at setup
        {
            const auto Ex = surgery_parity(3, 'X', '+', '+');
            const auto Dx = surgery_chip(Ex.sched.lat, "beta1"); const auto Rx = analyze(Dx);
            const auto Mx = prepare_surgery(Dx, Rx, noise_model(Dx, Rx), Ex, 'X');
            std::string names; for (int k : Mx.obs) names += (names.empty() ? "" : ",") + Ex.observables[std::size_t(k)].name;
            CHECK(names == "m_XX,X_A,X_B", "XX measurement decodes %s", names.c_str());
        }
        auto Bad = E; Bad.observables[0].type = 'X';            // m_ZZ mis-typed: decoded with X-type detectors
        bool threw = false;
        try { prepare_surgery(D, R, nm, Bad, 'X'); } catch (const std::exception&) { threw = true; }
        CHECK(threw, "an observable decoded with detectors of the wrong type was accepted");
    }
}

static void test_surgery_cnot() {
    std::puts("[surgery-cnot] three-patch lattice-surgery CNOT: logical stabiliser states and reference qubits (tableau), DEM distance, noise");
    int runs = 0, bad = 0;
    const char* zin[] = {"00", "01", "10", "11"};
    const char* xin[] = {"++", "+-", "-+", "--"};
    const char* mix[] = {"+0", "+1", "-0", "-1", "0+", "1+", "0-", "1-"};
    std::uint64_t seed = 2000;
    SurgeryRounds pre0; pre0.pre = 0;
    for (int d : {3, 5}) {
        auto run = [&](char c, char t, char ro, SurgeryRounds rr) {
            const auto E = surgery_cnot(d, c, t, ro, rr);
            const auto k = check_surgery_noiseless(E, d == 3 ? 6 : 2, ++seed);
            ++runs;
            if (surgery_failed(k)) {
                ++bad; std::printf("    %s readout %c (pre %d): fired %d, wrong observables %d\n", E.sched.name.c_str(), ro ? ro : '-', rr.pre, k.fired, k.wrong_observables);
            }
        };
        for (const char* in : zin) run(in[0], in[1], 0, {});
        for (const char* in : xin) run(in[0], in[1], 0, {});
        if (d == 3) {
            for (const char* in : mix) { run(in[0], in[1], 'Z', {}); run(in[0], in[1], 'X', {}); }
            for (const char* in : {"00", "11", "+-", "-+"}) run(in[0], in[1], 0, pre0);
        }
    }
    std::printf("  noiseless tableau check: %d CNOT experiments (Z and X basis inputs at d=3,5; Bell-pair inputs and merging from the first round at d=3), %d failed\n", runs, bad);
    CHECK(bad == 0, "noiseless CNOT: %d experiments with a fired detector or a wrong observable", bad);
    // process check with reference qubits: every patch logical random, Bell pairs with two reference qubits
    {
        int rbad = 0, rruns = 0;
        for (int d : {3, 5}) for (char prep : {'Z', 'X'}) for (char ro : {'Z', 'X'}) {
            const auto E = surgery_cnot_reference(d, prep, ro);
            const auto c = check_surgery_noiseless(E, d == 3 ? 8 : 2, ++seed);
            ++rruns;
            if (surgery_failed(c)) { ++rbad; std::printf("    %s: fired %d, wrong observables %d\n", E.sched.name.c_str(), c.fired, c.wrong_observables); }
        }
        std::printf("  reference-qubit process check: %d experiments (Z- and X-basis patches, Z and X readout, d=3,5), %d failed\n", rruns, rbad);
        CHECK(rbad == 0, "reference-qubit CNOT check: %d experiments failed", rbad);
        // mis-assembled frames the fixed-input checks cannot see: an input patch's round-0 faces of the readout type
        // appended to the corrected logical (random for that patch, so the reference correlation breaks)
        for (char ro : {'X', 'Z'}) {
            auto M = surgery_cnot_reference(3, ro == 'X' ? 'Z' : 'X', ro);
            const auto& L = M.sched.lat;
            for (const auto& f : region_faces(L.patch_region(0), L.at)) if (f.type == ro) M.observables[0].bits.push_back(M.face_bit.at({f.qubit, 0}));
            int caught = 0; for (int s = 0; s < 16; ++s) caught += check_surgery_noiseless(M, 1, std::uint64_t(300 + s)).wrong_observables > 0;
            CHECK(caught > 0, "control's round-0 %c faces in the %c observable went unnoticed (%d/16)", ro, ro, caught);
        }
    }
    {
        // truth table: |10> -> |11>, and a Bell pair from |+0>
        const auto c = check_surgery_noiseless(surgery_cnot(3, '1', '0'), 1, 2);
        CHECK(c.observable_values.size() == 2 && c.observable_values[0] == 1 && c.observable_values[1] == 1, "CNOT |10> -> |11>");
        const auto b = check_surgery_noiseless(surgery_cnot(3, '+', '0', 'Z'), 1, 2);
        CHECK(b.observable_values.size() == 1 && b.observable_values[0] == 0, "CNOT |+0>: Z_C Z_T = +1 (Bell state)");
    }
    {
        const auto E = surgery_cnot(3, '0', '0');
        const auto D = surgery_chip(E.sched.lat, "beta1"); const auto R = analyze(D); const auto nm = noise_model(D, R);
        for (char ty : {'Z', 'X'}) {
            const auto Ey = ty == 'Z' ? E : surgery_cnot(3, '+', '+');
            auto M = prepare_surgery(D, R, nm, Ey, ty);
            const auto sf = surgery_single_faults(M);
            const auto r = run_surgery_frame(M, 3000, 5);
            std::string names; for (const auto& n : r.names) names += (names.empty() ? "" : ",") + n;
            std::printf("  d=3 CNOT (%c basis: %s): %d detectors, %zu fault mechanisms, hyperedges %d (p %.1e), undetectable %d; uniform-weight decoding leaves "
                        "%d uncorrected (summed over the decoders) (total p %.2e, %d not ZZ-twirl terms);", ty, names.c_str(), r.n_detectors, sf.faults, r.hyperedge_faults, r.hyperedge_p,
                        r.undetectable_logical, sf.uncorrected, sf.uncorrected_p, sf.uncorrected_other);
            for (std::size_t k = 0; k < r.names.size(); ++k) std::printf(" %s %.4f", r.names[k].c_str(), r.p[k]);
            std::printf("\n");
            CHECK(names == (ty == 'Z' ? "Z_C,Z_T" : "X_C,X_T"), "CNOT (%c) decodes %s", ty, names.c_str());
            CHECK(r.undetectable_logical == 0 && sf.undetectable == 0 && r.hyperedge_p < 1e-5, "CNOT DEM (%c): undetectable logicals or hyperedge mass", ty);
            CHECK(sf.uncorrected_other == 0 && sf.uncorrected_p < 1e-6, "CNOT (%c): %d uncorrected single faults (p %.2e)", ty, sf.uncorrected, sf.uncorrected_p);
            CHECK(r.p_any > 0 && r.p_any < 0.1, "CNOT (%c): implausible logical error %.4f", ty, r.p_any);
        }
    }
}

// Joint version of surgery_single_faults: one graph with uniform weights whose edges carry the observable mask of the
// more likely class; every mechanism, hyperedges included, is decoded once and all its observables are compared.
static SingleFaults surgery_single_faults_joint(const std::vector<SurgeryFault>& faults, int n_det) {
    SingleFaults r; DecodeScratch ws;
    r.faults = faults.size();
    auto J = build_joint_dem(faults, n_det);
    for (auto& e : J.edges) e.p = 0.01;
    const MatchingDecoder dec(J.n_det, J.edges);
    for (const auto& f : faults) {
        if (f.dets.empty()) { r.undetectable += f.mask != 0; continue; }
        if (dec.decode(f.dets, ws) == int(f.mask)) continue;
        ++r.uncorrected; r.uncorrected_p += f.p;
        if (f.what != "ZZ") ++r.uncorrected_other;
    }
    return r;
}

// Every tally of run_surgery_decoders, recounted shot by shot outside it: the same per-shot sampling
// (frame_detail::sample_shot seeded from frame_shot_seed), each decoder called directly with its own method.
struct SurgeryRecount { std::vector<std::vector<long>> err, differ; std::vector<long> any, fixed, broken; };
static SurgeryRecount surgery_recount(const SurgerySetup& M, long shots, std::uint64_t seed, const std::vector<SurgeryDecoder>& modes) {
    const auto& F = M.frame;
    const std::size_t no = M.obs.size(), nm = modes.size();
    SurgeryRecount c;
    c.err.assign(nm, std::vector<long>(no, 0)); c.differ.assign(nm, std::vector<long>(nm, 0));
    c.any.assign(nm, 0); c.fixed.assign(nm, 0); c.broken.assign(nm, 0);
    std::vector<std::uint8_t> x(std::size_t(F.n)), z(std::size_t(F.n)), flips(std::size_t(std::max(F.nclbits, 1))), L(std::size_t(F.n));
    std::vector<std::vector<DecodeScratch>> ws(nm, std::vector<DecodeScratch>(std::max<std::size_t>(no, 1)));
    UFScratch ows;
    auto fired_of = [&](const std::vector<std::vector<int>>& dets) {
        std::vector<int> f;
        for (std::size_t d = 0; d < dets.size(); ++d) { std::uint8_t v = 0; for (int b : dets[d]) v ^= flips[std::size_t(b)]; if (v) f.push_back(int(d)); }
        return f;
    };
    for (long s = 0; s < shots; ++s) {
        Xoshiro256 rng(frame_shot_seed(seed, std::uint64_t(s)));
        std::fill(x.begin(), x.end(), 0); std::fill(z.begin(), z.end(), 0); std::fill(flips.begin(), flips.end(), 0); std::fill(L.begin(), L.end(), 0);
        long lev = 0; double ld = 0, lm = 0;
        frame_detail::sample_shot(F, M.is_data, rng, x, z, flips, L, lev, ld, lm);
        const auto fired = fired_of(M.view.detectors), other = fired_of(M.other_detectors);
        unsigned truth = 0;
        for (std::size_t k = 0; k < no; ++k) {
            std::uint8_t v = 0; for (int b : M.exp.observables[std::size_t(M.obs[k])].bits) v ^= flips[std::size_t(b)];
            truth |= unsigned(v) << k;
        }
        std::vector<unsigned> pred(nm, 0);
        for (std::size_t m = 0; m < nm; ++m) {
            switch (modes[m]) {
            case SurgeryDecoder::Separate: for (std::size_t k = 0; k < no; ++k) pred[m] |= unsigned(M.decoder[k]->decode(fired, ws[m][k])) << k; break;
            case SurgeryDecoder::SeparateUF: for (std::size_t k = 0; k < no; ++k) pred[m] |= unsigned(M.decoder[k]->decode(fired, ws[m][k], DecodeMethod::UnionFind)) << k; break;
            case SurgeryDecoder::Joint: pred[m] = unsigned(M.joint->decode(fired, ws[m][0], DecodeMethod::Auto)); break;
            case SurgeryDecoder::JointUF: pred[m] = unsigned(M.joint->decode(fired, ws[m][0], DecodeMethod::UnionFind)); break;
            case SurgeryDecoder::Correlated: {
                std::vector<std::pair<int, double>> scaled;
                if (!other.empty()) { M.other_uf->decode(other, ows); for (int e : ows.correction) for (const auto& ef : M.correlated[std::size_t(e)]) scaled.push_back(ef); }
                pred[m] = unsigned(M.joint->decode_scaled(fired, scaled, ws[m][0]));
                break;
            }
            }
        }
        for (std::size_t m = 0; m < nm; ++m) {
            const unsigned wrong = pred[m] ^ truth, wrong0 = pred[0] ^ truth;
            for (std::size_t k = 0; k < no; ++k) c.err[m][k] += (wrong >> k) & 1;
            c.any[m] += wrong != 0; c.fixed[m] += wrong0 && !wrong; c.broken[m] += !wrong0 && wrong;
            for (std::size_t k = 0; k < nm; ++k) c.differ[m][k] += pred[m] != pred[k];
        }
    }
    return c;
}

static void test_surgery_joint() {
    std::puts("[surgery-joint] one decoder pass for all observables (matching, union-find), two-pass correlated decoding");
    // a matching decoder built from an edge list whose obs is a mask: chain boundary -0- d0 -1- d1 -2- d2 -4- boundary
    {
        const std::vector<JointEdge> chain = {{0, -1, 1, 0.01}, {0, 1, 2, 0.01}, {1, 2, 4, 0.01}, {2, -1, 8, 0.001}};
        const MatchingDecoder dec(3, chain);
        DecodeScratch ws;
        CHECK(dec.decode({0}, ws) == 1 && dec.decode({1}, ws) == 3 && dec.decode({2}, ws) == 8 && dec.decode({0, 2}, ws) == 6 && dec.decode({0, 1, 2}, ws) == (1 ^ 4),
              "mask decoding on a chain (matching): %d %d %d %d %d", dec.decode({0}, ws), dec.decode({1}, ws), dec.decode({2}, ws), dec.decode({0, 2}, ws), dec.decode({0, 1, 2}, ws));
        const auto U = DecodeMethod::UnionFind;
        CHECK(dec.decode({0}, ws, U) == 1 && dec.decode({2}, ws, U) == 8 && dec.decode({0, 1}, ws, U) == 2 && dec.decode({1, 2}, ws, U) == 4, "mask decoding on a chain (union-find)");
        // build_joint_dem: total probability of a pair, mask of its most likely class
        std::vector<SurgeryFault> fs(4);
        fs[0].dets = {0, 1}; fs[0].mask = 1; fs[0].p = 0.01;
        fs[1].dets = {0, 1}; fs[1].mask = 2; fs[1].p = 0.03;
        fs[2].dets = {0, 1}; fs[2].mask = 1; fs[2].p = 0.01;
        fs[3].dets = {0, 1, 2}; fs[3].mask = 3; fs[3].p = 0.5;
        const auto J = build_joint_dem(fs, 3);
        const double p1 = 0.01 * 0.99 + 0.99 * 0.01, tot = p1 * 0.97 + 0.03 * (1 - p1);
        CHECK(J.edges.size() == 1 && J.edges[0].obs == 2 && std::abs(J.edges[0].p - tot) < 1e-15 && J.mixed_edges == 1 && std::abs(J.minority_p - p1) < 1e-15 &&
              J.hyperedge_faults == 1 && J.hyperedge_p == 0.5, "build_joint_dem on a hand-made list");
        // a graph where weighted union-find and exact matching disagree, so the union-find paths below can be told
        // apart from matching: defects 0 and 1. Matching pairs them along 0-4-1 (weight 3.888, mask 4 ^ 4 = 0); union-find
        // grows 0-B and 1-4 first, reaches the boundary through 0-2 and 0-4, and peels 1-2 and 0-2 (mask 2 ^ 6 = 4).
        const std::vector<JointEdge> tri = {{0, -1, 4, 0.1732}, {0, 2, 6, 0.1193}, {0, 4, 4, 0.0870}, {1, 2, 2, 0.1253}, {1, 4, 4, 0.1769}, {2, 3, 6, 0.1382}, {4, -1, 0, 0.0808}};
        const MatchingDecoder dt(5, tri);
        CHECK(dt.decode({0, 1}, ws) == 0 && dt.decode({0, 1}, ws, U) == 4, "union-find against matching on the hand-made graph: %d %d", dt.decode({0, 1}, ws), dt.decode({0, 1}, ws, U));
    }
    // build_correlations on a hand-made list: two mechanisms that flip a decoded pair and an other-type pair at once.
    // Each other-type edge o lists the joint edges e it shares mechanisms with, with the factor log((1-c)/c) / w0(e),
    // c = p(e and o) / p(o), w0(e) the joint edge's weight
    {
        SurgerySetup M;
        std::vector<SurgeryFault> fs(5);
        fs[0].dets = {0, 1}; fs[0].other = {0, 1}; fs[0].mask = 1; fs[0].p = 0.01;    // a Y-like mechanism
        fs[1].dets = {0, 1}; fs[1].mask = 1; fs[1].p = 0.02;                          // the same decoded pair alone
        fs[2].other = {0, 1}; fs[2].p = 0.03;                                         // the same other pair alone
        fs[3].dets = {1, 2}; fs[3].other = {1}; fs[3].p = 0.005;                      // other boundary edge, always with (1, 2)
        fs[4].dets = {2}; fs[4].mask = 2; fs[4].p = 0.01;
        M.jdem = build_joint_dem(fs, 3);
        M.joint = std::make_unique<MatchingDecoder>(M.jdem.n_det, M.jdem.edges);
        M.other_detectors.resize(2);
        surgery_detail::build_correlations(M, fs);
        auto xor_p = [](double a, double b) { return a * (1 - b) + b * (1 - a); };
        auto w = [](double p) { p = std::clamp(p, 1e-15, 0.5 - 1e-12); return std::log((1 - p) / p); };
        const auto& J = M.joint->union_find();
        const int o01 = M.other_uf->edge_index(0, 1), o1b = M.other_uf->edge_index(1, -1), e01 = J.edge_index(0, 1), e12 = J.edge_index(1, 2);
        const double f1 = w(0.01 / xor_p(0.01, 0.03)) / w(xor_p(0.01, 0.02)), f2 = w(0.005 / 0.005) / w(0.005);
        bool ok = o01 >= 0 && o1b >= 0 && e01 >= 0 && e12 >= 0 && M.correlated.size() == M.other_uf->edge.size() && M.correlated_pairs == 2 && std::abs(M.correlated_p - 0.015) < 1e-15;
        ok = ok && M.correlated[std::size_t(o01)].size() == 1 && M.correlated[std::size_t(o1b)].size() == 1;
        ok = ok && M.correlated[std::size_t(o01)][0].first == e01 && std::abs(M.correlated[std::size_t(o01)][0].second - f1) < 1e-12;
        ok = ok && M.correlated[std::size_t(o1b)][0].first == e12 && std::abs(M.correlated[std::size_t(o1b)][0].second / f2 - 1) < 1e-9;   // f2 is 7.6e-13: relative
        auto factor = [&](int o) { return o >= 0 && std::size_t(o) < M.correlated.size() && !M.correlated[std::size_t(o)].empty() ? M.correlated[std::size_t(o)][0].second : -1.0; };
        CHECK(ok, "build_correlations on a hand-made list: factors %.6f / %.3e expected %.6f / %.3e (%d pairs, p %.3g)", factor(o01), factor(o1b), f1, f2,
              M.correlated_pairs, M.correlated_p);
    }
    for (const char* op : {"zz", "cnot"}) {
        const std::string name = std::string(op) == "zz" ? "ZZ" : "CNOT";
        for (char ty : {'Z', 'X'}) {
            const auto E = surgery_experiment(op, 3, ty == 'Z' ? "00" : (name == "ZZ" ? "++" : "++"));
            const auto D = surgery_chip(E.sched.lat, "beta1"); const auto R = analyze(D); const auto nm = noise_model(D, R);
            auto M = prepare_surgery(D, R, nm, E, ty, true);
            const auto faults = surgery_faults(M, true);
            // the joint model against the per-observable ones: same detectors, same mechanisms left out, and for every
            // pair the total probability of its two classes
            bool same = M.jdem.n_det == M.dem[0].n_det && M.jdem.hyperedge_faults == M.dem[0].hyperedge_faults && M.jdem.undetectable_logical == 0;
            double worst = 0;
            for (std::size_t o = 0; o < M.dem.size(); ++o) {
                std::map<std::pair<int, int>, std::array<double, 2>> cls;
                for (const auto& e : M.dem[o].edges) cls[{e.a, e.b}][e.obs ? 1 : 0] = e.p;
                same = same && cls.size() == M.jdem.edges.size();
                for (const auto& e : M.jdem.edges) {
                    const auto it = cls.find({e.a, e.b});
                    if (it == cls.end()) { same = false; continue; }
                    const double p0 = it->second[0], p1 = it->second[1];
                    worst = std::max(worst, std::abs(e.p - (p0 * (1 - p1) + p1 * (1 - p0))));
                    // the edge's mask bit is the likelier class of this observable unless another mask wins overall
                    if (int((e.obs >> o) & 1) != (p1 > p0 ? 1 : 0) && std::max(p0, p1) > 3 * std::min(p0, p1)) same = false;
                }
            }
            CHECK(same && worst < 1e-12, "%s d=3 (%c): joint model differs from the per-observable models (%.1e)", name.c_str(), ty, worst);
            // each fault's observable mask, bit by bit, against enumerate_faults with that observable alone as the memory
            // observable (a separate path through the fault enumeration)
            {
                int bad_bits = 0;
                for (std::size_t k = 0; k < M.obs.size(); ++k) {
                    MemoryExperiment V = M.view;
                    V.observable = M.exp.observables[std::size_t(M.obs[k])].bits;
                    const auto fk = enumerate_faults(M.frame, V);
                    if (fk.size() != faults.size()) { ++bad_bits; continue; }
                    for (std::size_t i = 0; i < fk.size(); ++i) bad_bits += fk[i].obs != bool((faults[i].mask >> k) & 1) || fk[i].dets != faults[i].dets;
                }
                CHECK(bad_bits == 0, "%s d=3 (%c): %d fault masks disagree with the per-observable enumeration", name.c_str(), ty, bad_bits);
            }
            const auto sf = surgery_single_faults_joint(faults, M.jdem.n_det);
            // the correlation tables: every entry lowers a weight, and points at edges of the two graphs
            bool tables = M.other_uf && M.correlated.size() == M.other_uf->edge.size() && M.correlated_pairs > 0;
            for (const auto& v : M.correlated) for (const auto& ef : v) tables = tables && ef.first >= 0 && ef.first < int(M.joint->union_find().edge.size()) && ef.second > 0 && ef.second < 1;
            CHECK(tables, "%s d=3 (%c): correlation tables", name.c_str(), ty);
            const long shots = 10000;
            const std::vector<SurgeryDecoder> all = {SurgeryDecoder::Separate, SurgeryDecoder::Joint, SurgeryDecoder::SeparateUF, SurgeryDecoder::JointUF, SurgeryDecoder::Correlated};
            const auto rs = run_surgery_decoders(M, shots, 11, all);
            const auto rc = surgery_recount(M, shots, 11, all);
            const auto ref = run_surgery_frame(M, shots, 11);
            const auto one = run_surgery_frame(M, shots, 11, SurgeryDecoder::Joint);
            std::printf("  d=3 %s (%c): %d detectors + %zu of the other type, %zu joint edges (%d with mixed masks, minority p %.1e), %d correlated edge pairs; joint uniform-weight "
                        "decoding leaves %d single faults uncorrected (p %.2e, %d not ZZ-twirl terms)\n", name.c_str(), ty, M.jdem.n_det, M.other_detectors.size(), M.jdem.edges.size(),
                        M.jdem.mixed_edges, M.jdem.minority_p, M.correlated_pairs, sf.uncorrected, sf.uncorrected_p, sf.uncorrected_other);
            for (const auto& r : rs)
                std::printf("    %-26s any wrong %.4f (%ld), differs from separate matching in %ld shots (%ld fixed, %ld broken), %.2f us per shot\n", surgery_decoder_name(r.decoder),
                            r.p_any, r.any_errors, r.differ, r.any_fixed, r.any_broken, r.decode_ns / 1e3);
            CHECK(sf.undetectable == 0 && sf.uncorrected_other == 0 && sf.uncorrected_p < 1e-6, "%s (%c): joint decoder leaves %d single faults uncorrected (p %.2e)", name.c_str(), ty, sf.uncorrected, sf.uncorrected_p);
            CHECK(rs[0].errors == ref.errors && rs[0].any_errors == ref.any_errors && rs[0].mean_defects == ref.mean_defects, "%s (%c): run_surgery_decoders differs from run_surgery_frame", name.c_str(), ty);
            CHECK(rs[1].errors == one.errors && rs[1].any_errors == one.any_errors && one.decoder == SurgeryDecoder::Joint, "%s (%c): joint decoding alone differs from joint decoding in a comparison", name.c_str(), ty);
            // every tally against the shot-by-shot recount; then the claims of the study on these shots: joint matching
            // predicts what the separate decoders predict, so does joint union-find against separate union-find, and
            // union-find and the correlated decoder do differ from matching (so the recount can tell them apart)
            {
                bool match = true;
                for (std::size_t m = 0; m < all.size(); ++m) {
                    match = match && rs[m].errors == rc.err[m] && rs[m].any_errors == rc.any[m] && rs[m].any_fixed == rc.fixed[m] && rs[m].any_broken == rc.broken[m];
                    match = match && rs[m].differ == rc.differ[m][0] && rs[m].differ_with == rc.differ[m];
                }
                CHECK(match, "%s (%c): run_surgery_decoders differs from the shot-by-shot recount", name.c_str(), ty);
                std::printf("    per shot: joint vs separate matching differ in %ld, joint vs separate union-find in %ld, union-find vs matching in %ld, correlated vs joint in %ld\n",
                            rc.differ[1][0], rc.differ[3][2], rc.differ[2][0], rc.differ[4][1]);
                CHECK(rc.differ[1][0] == 0 && rc.differ[3][2] == 0, "%s (%c): joint decoding differs from the separate decoders in %ld (matching) / %ld (union-find) shots",
                      name.c_str(), ty, rc.differ[1][0], rc.differ[3][2]);
                CHECK(rc.differ[2][0] > 0 && rc.differ[4][1] > 0, "%s (%c): union-find or correlated decoding never differs from matching", name.c_str(), ty);
            }
            CHECK(rs[3].any_errors <= rs[1].any_errors * 13 / 10 + 5 && rs[2].any_errors <= rs[0].any_errors * 13 / 10 + 5, "%s (%c): union-find any wrong %ld (joint) / %ld (separate) against matching %ld",
                  name.c_str(), ty, rs[3].any_errors, rs[2].any_errors, rs[1].any_errors);
            CHECK(rs[4].any_errors < rs[1].any_errors && rs[4].any_fixed > rs[4].any_broken, "%s (%c): correlated decoding does not help (any wrong %ld vs %ld; %ld fixed, %ld broken)",
                  name.c_str(), ty, rs[4].any_errors, rs[1].any_errors, rs[4].any_fixed, rs[4].any_broken);
            for (std::size_t m = 0; m < rs.size(); ++m) {
                const auto& r = rs[m];
                long sum = 0, mx = 0; for (long e : r.errors) { sum += e; mx = std::max(mx, e); }
                bool sym = r.differ_with.size() == rs.size() && r.differ_with[m] == 0 && r.differ_with[0] == r.differ;
                for (std::size_t k = 0; sym && k < rs.size(); ++k) sym = r.differ_with[k] == rs[k].differ_with[m];
                CHECK(r.any_errors >= mx && r.any_errors <= sum && r.any_fixed - r.any_broken == rs[0].any_errors - r.any_errors && r.differ >= r.any_fixed + r.any_broken && sym,
                      "%s (%c), %s: inconsistent tallies", name.c_str(), ty, surgery_decoder_name(r.decoder));
            }
            if (name == "CNOT" && ty == 'Z') {
                // without noise every decoder is silent; the correlated decoder needs its tables
                auto quiet = nm; quiet.disable("all");
                const auto Q = prepare_surgery(D, R, quiet, E, ty, true);
                long bad = 0;
                for (const auto& r : run_surgery_decoders(Q, 200, 1, {SurgeryDecoder::Joint, SurgeryDecoder::JointUF, SurgeryDecoder::Correlated})) bad += r.any_errors + r.differ;
                CHECK(bad == 0, "noiseless CNOT: a joint decoder reports errors");
                const auto P = prepare_surgery(D, R, nm, E, ty);
                bool threw = false;
                try { run_surgery_frame(P, 10, 1, SurgeryDecoder::Correlated); } catch (const std::exception&) { threw = true; }
                CHECK(threw && !P.other_uf, "correlated decoding ran without its tables");
            }
        }
    }
}

// FNV-1a digest of lattice-surgery circuits: gates (op, qubits, classical bit, name), detectors with their type and
// round, reference bits, observables (name, type, bits, expected value) and the round count. Labels are left out.
struct SurgeryDigest {
    std::uint64_t h{1469598103934665603ULL};
    void byte(unsigned char c) { h ^= c; h *= 1099511628211ULL; }
    void i32(long long v) { const auto u = std::uint32_t(std::int32_t(v)); for (int k = 0; k < 4; ++k) byte((u >> (8 * k)) & 0xff); }
    void str(const std::string& t) { i32((long long)t.size()); for (char c : t) byte((unsigned char)c); }
    void vec(const std::vector<int>& v) { i32((long long)v.size()); for (int x : v) i32(x); }
    void add(const SurgeryExperiment& E) {
        i32(E.circuit.n); i32(E.circuit.nclbits); i32((long long)E.circuit.gates.size());
        for (const auto& g : E.circuit.gates) { i32(int(g.op)); vec(g.q); i32(g.cbit); str(g.name); }
        i32((long long)E.detectors.size());
        for (std::size_t k = 0; k < E.detectors.size(); ++k) { vec(E.detectors[k]); i32(E.detector_type[k]); i32(E.detector_round[k]); }
        vec(E.reference);
        i32((long long)E.observables.size());
        for (const auto& o : E.observables) { str(o.name); i32(o.type); vec(o.bits); i32(o.expected); }
        i32(E.total_rounds);
    }
};

static void test_surgery_routing() {
    std::puts("[surgery-routing] ZZ / XX and the CNOT between patches joined through a routing strip: geometry, tableau check, DEM, noise");
    // geometry: the strip adds d x gap data qubits, (d+1)(gap+1)/2 seam faces of the measured type, and (d-1)(gap-1)/2
    // faces of the other type that lie inside the strip and are closed at the split
    for (int d : {3, 5})
        for (int gap : {1, 3, 5}) {
            const auto E = surgery_parity(d, 'Z', '0', '0', {}, gap);
            const auto& L = E.sched.lat;
            int nd = 0; for (const auto& st : L.sites) nd += st.data;
            std::set<int> sep; for (const auto& f : E.phase_faces[0]) sep.insert(f.qubit);
            int seam_z = 0, strip_x = 0, split = 0, split_x = 0;
            for (const auto& f : E.phase_faces[1]) if (!sep.count(f.qubit)) { seam_z += f.type == 'Z'; strip_x += f.type == 'X'; }
            for (std::size_t k = 0; k < E.detectors.size(); ++k)
                if (E.detector_label[k].find("split") != std::string::npos) { ++split; split_x += E.detector_type[k] == 'X' && int(E.detectors[k].size()) == 5; }
            CHECK(nd == d * (2 * d + gap) && L.patches[1].j0 == d + gap, "ZZ lattice d=%d strip %d: %d data qubits", d, gap, nd);
            CHECK(seam_z == (d + 1) * (gap + 1) / 2 && strip_x == (d - 1) * (gap - 1) / 2, "ZZ d=%d strip %d: %d new Z faces, %d new X faces", d, gap, seam_z, strip_x);
            CHECK(split == strip_x && split_x == split, "ZZ d=%d strip %d: %d closing detectors at the split for %d strip faces", d, gap, split, strip_x);
            const auto X = surgery_parity(d, 'X', '+', '+', {}, gap);
            int nx = 0; for (const auto& st : X.sched.lat.sites) nx += st.data;
            CHECK(nx == nd && X.sched.lat.patches[1].i0 == d + gap && X.detectors.size() == E.detectors.size(), "XX lattice d=%d strip %d", d, gap);
        }
    {
        int refused = 0;
        for (int g : {2, 0, -1, 1001, std::numeric_limits<int>::max()}) {
            try { surgery_parity(3, 'Z', '0', '0', {}, g); } catch (const std::exception&) { ++refused; }
            try { surgery_cnot(3, '0', '0', 0, {}, true, g); } catch (const std::exception&) { ++refused; }
        }
        CHECK(refused == 10, "a strip length that is even, below 1 or above 999 was accepted (%d of 10 refused)", refused);
        // strip length 1 is the adjacent-patch protocol of PR #21: a frozen digest of 94 circuits (ZZ and XX on the eight
        // inputs at d = 3 and 5, at d = 3 also merging from the first round; the CNOT on Z- and X-basis inputs at d = 3
        // and 5, on Bell-pair inputs with both readouts and merging from the first round at d = 3; the reference-qubit
        // CNOT at d = 3 and 5; one patch of memory in each basis), computed on the tree before PR #30 (1f39fef)
        SurgeryDigest h; int n = 0;
        SurgeryRounds p0; p0.pre = 0;
        for (int d : {3, 5}) {
            for (char ty : {'Z', 'X'})
                for (const char* in : {"00", "01", "10", "11", "++", "+-", "-+", "--"}) {
                    h.add(surgery_parity(d, ty, in[0], in[1], {}, 1)); ++n;
                    if (d == 3) { h.add(surgery_parity(d, ty, in[0], in[1], p0, 1)); ++n; }
                }
            for (const char* in : {"00", "01", "10", "11", "++", "+-", "-+", "--"}) { h.add(surgery_cnot(d, in[0], in[1], 0, {}, true, 1)); ++n; }
            if (d == 3) {
                for (const char* in : {"+0", "+1", "-0", "-1", "0+", "1+", "0-", "1-"}) { h.add(surgery_cnot(d, in[0], in[1], 'Z')); h.add(surgery_cnot(d, in[0], in[1], 'X')); n += 2; }
                for (const char* in : {"00", "11", "+-", "-+"}) { h.add(surgery_cnot(d, in[0], in[1], 0, p0)); ++n; }
            }
            for (char prep : {'Z', 'X'}) for (char ro : {'Z', 'X'}) { h.add(surgery_cnot_reference(d, prep, ro, {}, 1)); ++n; }
        }
        h.add(surgery_memory(3, 3, 'Z')); h.add(surgery_memory(3, 3, 'X')); n += 2;
        CHECK(n == 94 && h.h == 0x17b909dc51560531ULL, "the adjacent-patch circuits (strip length 1) differ from PR #21's: digest %016llx over %d experiments",
              (unsigned long long)h.h, n);
    }
    // noiseless tableau check: every logical input, strips of length 3 and 5 at d = 3 and 3 at d = 5; one seed each
    int runs = 0, bad = 0;
    std::uint64_t seed = 4000;
    SurgeryRounds pre0; pre0.pre = 0;
    auto tab = [&](const SurgeryExperiment& E, int samples) {
        const auto c = check_surgery_noiseless(E, samples, ++seed);
        ++runs;
        if (surgery_failed(c)) { ++bad; std::printf("    %s: fired %d, wrong observables %d, reference %d/%d\n", E.sched.name.c_str(), c.fired, c.wrong_observables, c.wrong_reference, c.random_reference); }
    };
    for (int d : {3, 5})
        for (int gap : {3, 5}) {
            if (d == 5 && gap == 5) continue;
            for (char ty : {'Z', 'X'})
                for (const char* in : {"00", "01", "10", "11", "++", "+-", "-+", "--"}) {
                    tab(surgery_parity(d, ty, in[0], in[1], {}, gap), d == 3 ? 4 : 2);
                    if (d == 3 && gap == 3) tab(surgery_parity(d, ty, in[0], in[1], pre0, gap), 2);
                }
            for (const char* in : {"00", "01", "10", "11", "++", "+-", "-+", "--"}) tab(surgery_cnot(d, in[0], in[1], 0, {}, true, gap), d == 3 ? 4 : 2);
            if (d == 3)
                for (const char* in : {"+0", "+1", "-0", "-1", "0+", "1-"}) { tab(surgery_cnot(d, in[0], in[1], 'Z', {}, true, gap), 2); tab(surgery_cnot(d, in[0], in[1], 'X', {}, true, gap), 2); }
            for (char prep : {'Z', 'X'}) for (char ro : {'Z', 'X'}) tab(surgery_cnot_reference(d, prep, ro, {}, gap), d == 3 ? 6 : 2);
        }
    std::printf("  noiseless tableau check: %d experiments through routing strips (ZZ, XX, CNOT with fixed, Bell-pair and reference-qubit inputs), %d failed\n", runs, bad);
    CHECK(bad == 0, "noiseless routing: %d experiments with a fired detector or a wrong observable", bad);
    {
        const auto c = check_surgery_noiseless(surgery_cnot(3, '1', '0', 0, {}, true, 3), 1, 2);
        CHECK(c.observable_values.size() == 2 && c.observable_values[0] == 1 && c.observable_values[1] == 1, "CNOT through strips: |10> -> |11>");
        const auto m = check_surgery_noiseless(surgery_parity(3, 'Z', '0', '1', {}, 5), 2, 5);
        CHECK(m.observable_values.size() == 3 && m.observable_values[0] == 1, "ZZ through a strip on |01>: outcome m_ZZ = 1");
    }
    // negative controls: every strip qubit of the logical column belongs to X_A X_B; an error inside the strip fires
    {
        int missed = 0;
        for (int k = 0; k < 3; ++k) {
            auto E = surgery_parity(3, 'Z', '+', '+', {}, 3);
            auto& bits = E.observables[0].bits;
            bits.erase(bits.end() - 1 - k);
            int wrong = 0; for (int s = 0; s < 8; ++s) wrong += check_surgery_noiseless(E, 1, std::uint64_t(500 + s)).wrong_observables;
            missed += wrong == 0;
        }
        CHECK(missed == 0, "dropping a strip qubit from X_A X_B went unnoticed (%d of 3)", missed);
        auto F = surgery_parity(3, 'Z', '0', '0', {}, 3);
        auto& gs = F.circuit.gates;
        std::size_t i = gs.size() / 2;
        while (gs[i].op != Op::MEASURE) ++i;
        Gate g; g.op = Op::U; g.q = {F.sched.lat.data_qubit(1, 4)}; g.u = gates::X(); g.name = "x";   // the middle of the strip
        gs.insert(gs.begin() + std::ptrdiff_t(i), g);
        CHECK(check_surgery_noiseless(F, 1, 1).fired > 0, "an X error inside the strip fired no detector");
    }
    // just-in-time preparation of the qubits that join at a merge (SurgerySchedule::just_in_time): the compiled
    // schedule with and without it, on the two-patch ZZ measurement (one separate round before the merge) and the CNOT
    {
        auto E = surgery_parity(3, 'Z', '0', '0');
        auto C = surgery_cnot(3, '0', '0');
        SurgeryRounds p0; p0.pre = 0;
        SurgeryRounds p2; p2.pre = 2;
        auto C2 = surgery_cnot(3, '0', '0', 0, p2);   // two separate rounds: the ZZ merge's releases delay what the XX merge waits for
        bool joins = E.joining.size() == 7 && C.joining.size() == 14 && C2.joining.size() == 14 && surgery_parity(3, 'Z', '0', '0', p0).joining.empty() &&
                     surgery_memory(3, 3, 'Z').joining.empty();
        for (const auto& j : E.joining) joins = joins && j.phase == 1 && j.region == 0;
        int c1 = 0, c2 = 0;
        for (const auto& j : C.joining) { c1 += j.phase == 1 && j.region == 0; c2 += j.phase == 2 && j.region == 1; }
        CHECK(joins && c1 == 7 && c2 == 7, "joining qubits: %zu (ZZ), %zu (CNOT: %d at the ZZ merge, %d at the XX merge)", E.joining.size(), C.joining.size(), c1, c2);
        // how long before its region has finished the previous phase a joining qubit is prepared in schedule S (the
        // largest margin, negative if every one is ready only after): written out here, apart from retime_joining
        auto lead_of = [](const std::vector<ScheduledOp>& S, const SurgeryExperiment& X) {
            const std::size_t nq = std::size_t(X.circuit.n);
            std::vector<std::size_t> at(X.joining.size(), S.size());
            std::vector<int> nres(nq, 0);
            for (std::size_t i = 0; i < S.size(); ++i) {
                if (S[i].g.op != Op::RESET) continue;
                const int q = S[i].g.q[0], k = nres[std::size_t(q)]++;
                for (std::size_t j = 0; j < X.joining.size(); ++j) if (X.joining[j].qubit == q && X.joining[j].reset == k) at[j] = i;
            }
            double lead = -std::numeric_limits<double>::infinity();
            for (std::size_t j = 0; j < X.joining.size(); ++j) {
                if (at[j] == S.size()) return std::numeric_limits<double>::infinity();
                const auto& R = X.sched.phases[std::size_t(X.joining[j].phase)].regions[std::size_t(X.joining[j].region)];
                std::set<int> mates, region;   // the qubits that join with this one, and the rest of the region
                std::size_t b = at[j];
                for (std::size_t k = 0; k < X.joining.size(); ++k)
                    if (X.joining[k].phase == X.joining[j].phase && X.joining[k].region == X.joining[j].region) { mates.insert(X.joining[k].qubit); b = std::min(b, at[k]); }
                for (int y = R.j0; y < R.j0 + R.h; ++y) for (int x = R.i0; x < R.i0 + R.w; ++x) { const int q = X.sched.lat.data_qubit(x, y); if (q >= 0 && !mates.count(q)) region.insert(q); }
                for (const auto& f : region_faces(R, X.sched.lat.at)) if (f.qubit >= 0 && !mates.count(f.qubit)) region.insert(f.qubit);
                double done = 0;
                for (std::size_t i = 0; i < b; ++i) for (int q : S[i].g.q) if (region.count(q)) done = std::max(done, S[i].end);
                lead = std::max(lead, done - S[at[j]].end);
            }
            return lead;
        };
        for (auto* X : {&E, &C, &C2}) {
            const auto D = surgery_chip(X->sched.lat, "beta1"); const auto R = analyze(D);
            const auto G = chip_graph(D, R);
            std::vector<ScheduledOp> asap, jit, again;
            SurgeryTiming T;
            CompileOptions co; co.layout = "trivial";
            co.retime = [&](std::vector<ScheduledOp>& P) { asap = P; T = surgery_detail::retime_joining(P, *X, true); jit = P; };
            const auto prog = compile(X->circuit, G, co);
            // the ASAP re-run without releases reproduces compile()'s schedule bit for bit
            again = asap;
            const int moved0 = surgery_detail::asap_with_release(again, std::vector<double>(again.size(), 0.0), std::size_t(X->circuit.n));
            bool same = moved0 == 0 && again.size() == asap.size();
            for (std::size_t i = 0; same && i < asap.size(); ++i) same = again[i].start == asap[i].start && again[i].end == asap[i].end;
            // nothing earlier, durations kept; an op that starts before the first joining reset does keeps its time
            bool later = jit.size() == asap.size();
            for (std::size_t i = 0; later && i < asap.size(); ++i)
                later = jit[i].start >= asap[i].start && std::abs((jit[i].end - jit[i].start) - (asap[i].end - asap[i].start)) < 1e-9;
            double first_release = std::numeric_limits<double>::infinity();
            {
                std::vector<int> nres(std::size_t(X->circuit.n), 0);
                for (std::size_t i = 0; i < jit.size(); ++i) {
                    if (jit[i].g.op != Op::RESET) continue;
                    const int q = jit[i].g.q[0], k = nres[std::size_t(q)]++;
                    for (const auto& j : X->joining) if (j.qubit == q && j.reset == k) first_release = std::min(first_release, jit[i].start);
                }
            }
            int early_moved = 0;
            for (std::size_t i = 0; later && i < asap.size(); ++i) early_moved += jit[i].start < first_release - 1e-9 && jit[i].start != asap[i].start;
            // the hook that only measures leaves compile()'s output as it is
            CompileOptions plain; plain.layout = "trivial";
            CompileOptions measure = plain;
            SurgeryTiming Tm;
            measure.retime = [&](std::vector<ScheduledOp>& P) { Tm = surgery_detail::retime_joining(P, *X, false); };
            const auto a = compile(X->circuit, G, plain), b = compile(X->circuit, G, measure);
            bool inert = a.moments.size() == b.moments.size() && a.duration_ns == b.duration_ns;
            for (std::size_t k = 0; inert && k < a.moments.size(); ++k) inert = a.moments[k].duration_ns == b.moments[k].duration_ns && a.moments[k].ops.size() == b.moments[k].ops.size() && a.moments[k].busy == b.moments[k].busy;
            std::printf("  %s%s: %d joining qubits, prepared up to %.0f ns ahead of their region as soon as possible, %.0f just in time; %d ops delayed; duration %.1f -> %.1f ns\n",
                        X->sched.name.c_str(), X == &C2 ? " (two separate rounds)" : "", T.joining, T.ahead_asap_ns, T.ahead_ns, T.moved, a.duration_ns, prog.duration_ns);
            CHECK(same && later && inert, "%s: the just-in-time schedule moved an op earlier or changed a duration (%d), the ASAP re-run differs (%d), or the hook that only "
                  "measures changed compile()'s output (%d)", X->sched.name.c_str(), int(later), int(same), int(inert));
            const double lead_asap = lead_of(asap, *X), lead_jit = lead_of(jit, *X);
            CHECK(T.ahead_asap_ns > (X == &E ? 500.0 : 2500.0) && std::abs(T.ahead_asap_ns - lead_asap) < 1e-6 && T.ahead_ns < 1e-6 && lead_jit < 1e-6 && T.moved > 0 &&
                  early_moved == 0 && first_release > 400.0,
                  "%s: joining qubits ahead by %.0f ns as soon as possible (%.0f counted here), %.3g just in time (%.3g counted here); first release %.0f ns, %d ops before it moved",
                  X->sched.name.c_str(), T.ahead_asap_ns, lead_asap, T.ahead_ns, lead_jit, first_release, early_moved);
            CHECK(prog.duration_ns >= a.duration_ns && prog.duration_ns <= 1.02 * a.duration_ns && std::abs(T.duration_asap_ns - a.duration_ns) < 1e-6,
                  "%s: just in time takes %.1f ns against %.1f (%.1f recorded)", X->sched.name.c_str(), prog.duration_ns, a.duration_ns, T.duration_asap_ns);
            // measuring only: nothing moves, and the margin is the one of the ASAP schedule
            CHECK(Tm.moved == 0 && std::abs(Tm.ahead_ns - lead_asap) < 1e-6 && std::abs(Tm.ahead_asap_ns - lead_asap) < 1e-6 && std::abs(Tm.duration_asap_ns - a.duration_ns) < 1e-6,
                  "%s: the measuring hook reports %d ops moved, %.1f / %.1f ns ahead against %.1f", X->sched.name.c_str(), Tm.moved, Tm.ahead_ns, Tm.ahead_asap_ns, lead_asap);
        }
    }
    // compile() refuses a retime hook that breaks its contract, and an empty hook changes nothing
    {
        Circuit C; C.n = 2; C.nclbits = 2;
        C.h(0); C.cz(0, 1); C.h(0); C.measure(0, 0); C.reset(0); C.h(0); C.cz(0, 1); C.measure(0, 1);
        ChipGraph G; G.n = 2; G.adj = {{1}, {0}}; G.t_cz_ns[{0, 1}] = 40; G.finalize();
        auto first_physical = [](std::vector<ScheduledOp>& P) -> ScheduledOp& { for (auto& o : P) if (o.g.op != Op::RZ) return o; return P[0]; };
        const std::vector<std::function<void(std::vector<ScheduledOp>&)>> bad = {
            [](std::vector<ScheduledOp>& P) { P.pop_back(); },
            [&](std::vector<ScheduledOp>& P) { auto& o = first_physical(P); o.start = o.end = std::nan(""); },
            [](std::vector<ScheduledOp>& P) { for (auto& o : P) if (o.g.op == Op::MEASURE) { o.g.cbit = 1 - o.g.cbit; break; } },
            [](std::vector<ScheduledOp>& P) { for (auto& o : P) if (o.g.op == Op::RZ) { o.g.theta += 0.1; break; } },
            [](std::vector<ScheduledOp>& P) { for (auto& o : P) if (o.g.op == Op::MEASURE) { o.g.q[0] = 1; break; } },
            [](std::vector<ScheduledOp>& P) { for (auto& o : P) if (o.g.op == Op::RESET) { o.start -= 10; o.end -= 10; break; } },
            [](std::vector<ScheduledOp>& P) { for (auto& o : P) if (o.g.op == Op::RESET) { o.end += 10; break; } },
            [](std::vector<ScheduledOp>& P) { for (auto& o : P) if (o.g.op == Op::MEASURE) { o.start += 50; o.end += 50; break; } },   // into the reset after it
        };
        int refused = 0;
        for (const auto& h : bad) {
            CompileOptions co; co.layout = "trivial"; co.retime = h;
            try { (void)compile(C, G, co); } catch (const std::runtime_error&) { ++refused; }
        }
        CompileOptions plain; plain.layout = "trivial";
        CompileOptions idle = plain; idle.retime = [](std::vector<ScheduledOp>&) {};
        const auto a = compile(C, G, plain), b = compile(C, G, idle);
        bool same = a.moments.size() == b.moments.size() && a.duration_ns == b.duration_ns;
        for (std::size_t k = 0; same && k < a.moments.size(); ++k) {
            same = a.moments[k].duration_ns == b.moments[k].duration_ns && a.moments[k].ops.size() == b.moments[k].ops.size();
            for (std::size_t i = 0; same && i < a.moments[k].ops.size(); ++i) same = a.moments[k].ops[i].op == b.moments[k].ops[i].op && a.moments[k].ops[i].q == b.moments[k].ops[i].q;
        }
        CHECK(refused == int(bad.size()) && same, "compile() refused %d of %zu hooks that break the retime contract; an empty hook %s the output", refused, bad.size(),
              same ? "keeps" : "changes");
    }
    // the chip account of the study at d = 5 for two adjacent patches (109 qubits): the qubit, coupler, feedline and line
    // counts of a d x (2d+1) region, and Beta-1's frequency plan on it without a collision
    {
        const auto E = surgery_parity(5, 'Z', '0', '0');
        const auto D = surgery_chip(E.sched.lat, "beta1"); const auto R = analyze(D);
        const int w = 5, hh = 11, n = int(D.qubits.size());
        int nd = 0; std::set<int> feeds, freqs; std::set<std::pair<int, int>> combos;
        for (const auto& q : D.qubits) { nd += q.role == "data"; feeds.insert(q.feedline); }
        for (const auto& q : R.q) freqs.insert(int(std::lround(q.f01 * 1e3)));
        for (const auto& pr : R.pairs) if (pr.designed) {
            int fa = int(std::lround(R.q[std::size_t(D.index_of(pr.a))].f01 * 1e3)), fb = int(std::lround(R.q[std::size_t(D.index_of(pr.b))].f01 * 1e3));
            if (fa < fb) std::swap(fa, fb);
            combos.insert({fa, fb});
        }
        const int couplers = 4 * (w - 1) * (hh - 1) + 2 * (w + hh - 2), lines = 2 * n + int(D.couplings.size()) + 2 * int(feeds.size());
        std::printf("  chip account, d=5, two adjacent patches: %d qubits (%d data), %zu couplers, %zu feedlines, %d lines, %zu design frequencies, %zu CZ combinations, %d collisions, max |ZZ| %.2f kHz\n",
                    n, nd, D.couplings.size(), feeds.size(), lines, freqs.size(), combos.size(), R.n_collisions, R.max_abs_zz_kHz);
        CHECK(n == 109 && nd == 55 && int(D.couplings.size()) == couplers && couplers == 188 && int(feeds.size()) == (n + 8) / 9 && lines == 432,
              "d=5 chip account: %d qubits, %d data, %zu couplers, %zu feedlines, %d lines", n, nd, D.couplings.size(), feeds.size(), lines);
        CHECK(freqs.size() == 8 && combos.size() == 16 && R.n_collisions == 0 && R.max_abs_zz_kHz < 5.5, "d=5 chip account: %zu frequencies, %zu CZ combinations, %d collisions, "
              "max |ZZ| %.2f kHz", freqs.size(), combos.size(), R.n_collisions, R.max_abs_zz_kHz);
    }
    // d = 3, strips of length 3 on a Beta-1 physics chip: decoded observables, DEM, single-fault distance (separate and
    // joint decoders), and the cost of the strip
    for (const char* op : {"zz", "cnot"}) {
        const std::string name = std::string(op) == "zz" ? "ZZ" : "CNOT";
        const auto E0 = surgery_experiment(op, 3, "00", 0, {}, 3);
        const auto D = surgery_chip(E0.sched.lat, "beta1"); const auto R = analyze(D); const auto nm = noise_model(D, R);
        CHECK(R.n_collisions == 0 && int(D.qubits.size()) == E0.circuit.n, "%s strip chip: %d frequency collisions", name.c_str(), R.n_collisions);
        for (char ty : {'Z', 'X'}) {
            const auto E = ty == 'Z' ? E0 : surgery_experiment(op, 3, "++", 0, {}, 3);
            auto M = prepare_surgery(D, R, nm, E, ty);
            const auto sf = surgery_single_faults(M);
            const auto sj = surgery_single_faults_joint(surgery_faults(M), M.jdem.n_det);
            const auto r = run_surgery_frame(M, 4000, 9, SurgeryDecoder::Joint);
            std::string names; for (const auto& n : r.names) names += (names.empty() ? "" : ",") + n;
            std::printf("  d=3 %s, strip 3 (%c: %s): %d qubits, %d detectors, %zu fault mechanisms, hyperedges %d (p %.1e); uniform-weight decoding leaves %d (separate) / %d (joint) "
                        "single faults uncorrected (p %.2e / %.2e, %d not ZZ-twirl terms);", name.c_str(), ty, names.c_str(), E.circuit.n, r.n_detectors, sf.faults, r.hyperedge_faults,
                        r.hyperedge_p, sf.uncorrected, sj.uncorrected, sf.uncorrected_p, sj.uncorrected_p, sf.uncorrected_other + sj.uncorrected_other);
            for (std::size_t k = 0; k < r.names.size(); ++k) std::printf(" %s %.4f", r.names[k].c_str(), r.p[k]);
            std::printf("\n");
            const std::string want = name == "ZZ" ? (ty == 'Z' ? "m_ZZ,Z_A,Z_B" : "X_A X_B") : (ty == 'Z' ? "Z_C,Z_T" : "X_C,X_T");
            CHECK(names == want, "%s through a strip (%c) decodes %s", name.c_str(), ty, names.c_str());
            CHECK(r.undetectable_logical == 0 && sf.undetectable == 0 && sj.undetectable == 0 && r.hyperedge_p < 1e-5, "%s strip DEM (%c): undetectable logicals or hyperedge mass", name.c_str(), ty);
            CHECK(sf.uncorrected_other == 0 && sj.uncorrected_other == 0 && sf.uncorrected_p < 1e-6 && sj.uncorrected_p < 1e-6, "%s through a strip (%c): %d / %d uncorrected single faults (p %.2e / %.2e)",
                  name.c_str(), ty, sf.uncorrected, sj.uncorrected, sf.uncorrected_p, sj.uncorrected_p);
            CHECK(r.p_any > 0 && r.p_any < 0.1, "%s through a strip (%c): implausible logical error %.4f", name.c_str(), ty, r.p_any);
            if (name == "ZZ" && ty == 'X') {
                // without the closing detectors of the strip faces, a readout error on a strip qubit flips X_A X_B unseen
                auto Open = E;
                for (std::size_t k = Open.detectors.size(); k-- > 0;)
                    if (Open.detector_label[k].find("split") != std::string::npos) {
                        Open.detectors.erase(Open.detectors.begin() + std::ptrdiff_t(k)); Open.detector_type.erase(Open.detector_type.begin() + std::ptrdiff_t(k));
                        Open.detector_label.erase(Open.detector_label.begin() + std::ptrdiff_t(k)); Open.detector_round.erase(Open.detector_round.begin() + std::ptrdiff_t(k));
                    }
                bool threw = false;
                try { prepare_surgery(D, R, nm, Open, 'X'); } catch (const std::exception&) { threw = true; }
                CHECK(threw && Open.detectors.size() + 2 == E.detectors.size(), "X_A X_B through a strip was accepted without the strip's closing detectors");
            }
            if (name == "CNOT" && ty == 'Z') {
                // preparing the joining qubits as soon as possible charges their wait to the strip: the observable that
                // carries the corrections (Z_T) is wrong more often than with just-in-time preparation, same shots
                auto Easap = E; Easap.sched.just_in_time = false;
                const auto Ma = prepare_surgery(D, R, nm, Easap, ty);
                const auto Mj = prepare_surgery(D, R, nm, E, ty);
                const auto ra = run_surgery_frame(Ma, 100000, 13, SurgeryDecoder::Joint), rj = run_surgery_frame(Mj, 100000, 13, SurgeryDecoder::Joint);
                std::printf("  d=3 CNOT, strips 3, Z_T wrong: %.4f +- %.4f as soon as possible, %.4f +- %.4f just in time (%d joining qubits ready up to %.2f us early, now 0)\n",
                            ra.p[1], ra.p_sem[1], rj.p[1], rj.p_sem[1], Ma.timing.joining, Ma.timing.ahead_asap_ns / 1e3);
                CHECK(rj.p[1] + 3 * std::hypot(ra.p_sem[1], rj.p_sem[1]) < ra.p[1] && Mj.timing.ahead_ns <= 0 && Ma.timing.ahead_ns > 1000,
                      "just-in-time preparation does not lower Z_T through strips (%.4f vs %.4f)", rj.p[1], ra.p[1]);
            }
            if (name == "ZZ" && ty == 'Z') {
                // the strip costs logical error: the merge outcome through a strip of 5 against adjacent patches
                const auto Ea = surgery_parity(3, 'Z', '0', '0'), Eb = surgery_parity(3, 'Z', '0', '0', {}, 5);
                const auto Da = surgery_chip(Ea.sched.lat, "beta1"), Db = surgery_chip(Eb.sched.lat, "beta1");
                const auto Ra = analyze(Da), Rb = analyze(Db);
                const auto ra = run_surgery_frame(prepare_surgery(Da, Ra, noise_model(Da, Ra), Ea, 'Z'), 8000, 9, SurgeryDecoder::Joint);
                const auto rb = run_surgery_frame(prepare_surgery(Db, Rb, noise_model(Db, Rb), Eb, 'Z'), 8000, 9, SurgeryDecoder::Joint);
                std::printf("  d=3 ZZ, m_ZZ wrong: adjacent %.4f, strip 3 %.4f, strip 5 %.4f (%d, %d, %d qubits; same %d rounds)\n", ra.p[0], r.p[0], rb.p[0], Ea.circuit.n, E.circuit.n, Eb.circuit.n, rb.rounds);
                CHECK(rb.p[0] > 1.5 * ra.p[0] && rb.rounds == ra.rounds && Eb.circuit.n > Ea.circuit.n, "a strip of 5 does not raise the ZZ error (%.4f vs %.4f)", rb.p[0], ra.p[0]);
            }
        }
    }
}

// q18 (docs/design/flux-line-distortion.md): the opt-in flux-line distortion term. Off by default and then invisible
// (no key written, the same bits); on, it is added on top of residual_ctrl_err and reaches err_2q_ctrl (what the
// emulators read). No pulse simulation here: the Alpha-1 v1.1 calibrations come from a copy of results/cz_cache.json.
static void test_flux_line() {
    std::puts("[pulse] q18 flux-line distortion term: opt-in, additive to residual_ctrl_err, sensitivity table from the cz cache");
    auto dump = [](const Json& j) { std::ostringstream os; j.dump(os); return os.str(); };
    // design files: off by default, not written when off, round trip when on, malformed tails refused
    {
        CHECK(!alpha1_v11(3).flux_line.enabled && !alpha1(3).flux_line.enabled && !beta1(5).flux_line.enabled, "flux_line is off in every preset");
        CHECK(!design_to_json(alpha1_v11(3))["tunable_coupler"].has("flux_line"), "flux_line not written when off");
        auto D = alpha1_v11(3);
        D.flux_line.enabled = true; D.flux_line.static_offset = 3e-4; D.flux_line.tails = {{2e-3, 15.0}, {-5e-4, 400.0}};
        const auto B = design_from_json(Json::parse(dump(design_to_json(D))));
        CHECK(B.flux_line.enabled && B.flux_line.static_offset == 3e-4 && B.flux_line.tails.size() == 2 &&
              B.flux_line.tails[1].amplitude == -5e-4 && B.flux_line.tails[1].tau_ns == 400.0, "flux_line round trip");
        const auto off = design_from_json(Json::parse(R"({"tunable_coupler": {"flux_line": {"enabled": false, "static_offset": 1e-3}}})"));
        CHECK(!off.flux_line.enabled && !design_to_json(off)["tunable_coupler"].has("flux_line"), "enabled:false reads as off and is not written back");
        bool threw = false;
        try { design_from_json(Json::parse(R"({"tunable_coupler": {"flux_line": {"enabled": true, "tails": [{"amplitude": 1e-3, "tau_ns": 0}]}}})")); }
        catch (const std::exception&) { threw = true; }
        CHECK(threw, "a tail with tau_ns <= 0 is refused");
    }
    // effective error over the hold: closed forms
    {
        FluxLineSpec L; L.enabled = true; L.static_offset = -2e-4;
        CHECK(std::abs(flux_line_eps_eff(L, 30) - 2e-4) < 1e-18, "static offset taken as is (magnitude)");
        L.static_offset = 0; L.tails = {{1e-3, 1e6}};
        CHECK(std::abs(flux_line_eps_eff(L, 30) - 1e-3) < 1e-7, "slow tail ~ its amplitude over the hold");
        L.tails = {{1e-3, 0.5}};
        CHECK(std::abs(flux_line_eps_eff(L, 30) - 1e-3 * 0.5 / 30) < 1e-12, "fast tail averages to a*tau/T");
        L.tails = {{1e-3, 20.0}};
        CHECK(std::abs(flux_line_eps_eff(L, 40) - 1e-3 * 0.5 * (1 - std::exp(-2.0))) < 1e-15, "a*(tau/T)(1-exp(-T/tau))");
        L.static_offset = 1e-3 * 0.5 * (1 - std::exp(-2.0)); L.tails = {{-1e-3, 20.0}};
        CHECK(flux_line_eps_eff(L, 40) < 1e-15, "a static offset cancels an opposite averaged tail");
    }
    // the sensitivity table of docs/design/q17-q18-feasibility.md, from the committed calibrations (16 pair classes)
    const std::string cache_src = std::string(QPUFORGE_SOURCE_DIR) + "/results/cz_cache.json";
    std::vector<CZCalibration> ents;
    {
        std::ifstream f(cache_src); std::stringstream ss; ss << f.rdbuf();
        const Json j = Json::parse(ss.str());
        for (const auto& kv : j["entries"].items()) ents.push_back(cz_coherent_from_json(kv.second));
        CHECK(ents.size() == 16, "cz cache has the 16 Alpha-1 v1.1 pair classes (%zu)", ents.size());
        for (double eps : {1e-4, 3e-4, 1e-3}) {
            std::vector<double> e;
            for (const auto& c : ents) e.push_back(flux_distortion_err(c.err_flux_quasistatic, c.pulse, eps));
            std::sort(e.begin(), e.end());
            const double med = 0.5 * (e[7] + e[8]), worst = e.back();
            std::printf("  eps %.0e: median %.2e, worst pair %.2e (upper bound: both lines at the larger step)\n", eps, med, worst);
            const double s = (eps / 1e-4) * (eps / 1e-4);
            CHECK(std::abs(med / s - 4.82e-5) < 0.01e-5 && std::abs(worst / s - 9.78e-5) < 0.01e-5, "table at eps %.0e", eps);
        }
    }
    // through calibrate_chip_cz (cached, no simulation): off = the same bits, on = additive and reaches err_2q_ctrl
    {
        const std::string cache = temp_path("flux_line_cz_cache.json");
        std::filesystem::copy_file(cache_src, cache, std::filesystem::copy_options::overwrite_existing);
        const auto D0 = load_design(std::string(QPUFORGE_SOURCE_DIR) + "/designs/alpha1-v11/alpha1_v11.json");
        auto run = [&](const ChipDesign& D, ChipReport& R) { R = analyze(D); return calibrate_chip_cz(D, R, false, cache); };
        ChipReport R0, Rz, Rd, Ron;
        const auto c0 = run(D0, R0);
        auto Dz = D0; Dz.flux_line.enabled = true;                               // on, zero error
        auto Dd = D0; Dd.flux_line.enabled = false; Dd.flux_line.static_offset = 1e-3;   // configured but off
        auto Don = D0; Don.flux_line.enabled = true; Don.flux_line.static_offset = 3e-4; Don.flux_line.tails = {{1e-3, 200.0}};
        const auto cz = run(Dz, Rz), cd = run(Dd, Rd), con = run(Don, Ron);
        CHECK(dump(cz_calibration_json(cd)) == dump(cz_calibration_json(c0)), "off (even with values set): calibration JSON byte-identical");
        CHECK(dump(cz_calibration_json(c0)).find("err_distortion") == std::string::npos, "off: no err_distortion key");
        bool same = c0.size() == cz.size() && c0.size() == con.size() && !c0.empty();
        bool additive = same, pairs_ok = true, leak_same = true;
        double worst = 0;
        for (std::size_t i = 0; same && i < c0.size(); ++i) {
            same = same && cz[i].err_ctrl == c0[i].err_ctrl && cz[i].err_total == c0[i].err_total && cz[i].err_distortion == 0.0;
            const double d = con[i].err_distortion;
            worst = std::max(worst, d);
            additive = additive && d > 0 && con[i].err_residual == c0[i].err_residual && con[i].err_flux_quasistatic == c0[i].err_flux_quasistatic &&
                       std::abs((con[i].err_ctrl - c0[i].err_ctrl) - d) < 1e-15 && std::abs((con[i].err_total - c0[i].err_total) - d) < 1e-15;
            const double eps = flux_line_eps_eff(Don.flux_line, con[i].t_flat_ns);
            additive = additive && con[i].flux_eps_eff == eps && eps > 3e-4 && eps < 1.3e-3;
        }
        for (std::size_t k = 0; k < R0.pairs.size(); ++k) {
            const auto& p0 = R0.pairs[k]; const auto& p1 = Ron.pairs[k];
            if (!p0.designed) continue;
            pairs_ok = pairs_ok && p1.err_2q_ctrl > p0.err_2q_ctrl && Rz.pairs[k].err_2q_ctrl == p0.err_2q_ctrl;
            leak_same = leak_same && p1.leak_2q == p0.leak_2q;
        }
        std::printf("  Alpha-1 v1.1, static 3e-4 + tail 1e-3 @ 200 ns: worst-pair err_distortion %.2e on top of residual %.1e\n",
                    worst, D0.coupler.residual_ctrl_err);
        CHECK(same, "enabled with zero error: err_ctrl / err_total bit-identical to off");
        CHECK(additive, "on: err_distortion added on top of the unchanged terms (residual_ctrl_err not carved out)");
        CHECK(pairs_ok && leak_same, "on: err_2q_ctrl (emulator input) grows, leak_2q unchanged; zero error leaves err_2q_ctrl alone");
        const auto n0 = noise_model(D0, R0), n1 = noise_model(Don, Ron);
        bool nm = !n0.err_2q_pair.empty();
        for (const auto& [k, v] : n1.err_2q_pair) nm = nm && v > n0.err_2q_pair.at(k);
        CHECK(nm, "on: the emulators' per-pair control error includes the term");
        CHECK(dump(cz_calibration_json(con)).find("\"err_distortion\"") != std::string::npos, "on: err_distortion written to the calibration JSON");
        std::error_code ec; std::filesystem::remove(cache, ec);
    }
}

// q36 (docs/design/cz-spectators.md): the calibrated CZ with its nearest spectator qubits (spectator.hpp). Pulses come
// from the committed cache; nothing is calibrated here.
static void test_cz_spectators() {
    std::puts("[pulse] q36 CZ with spectators: decoupled limit = simulate_cz, Landau-Zener crossing, propagators, truncation, opt-in term");
    // Reduced mode, for sanitizer builds only (CMake sets QPUFORGE_SANITIZER_REDUCED on this entry when CMAKE_CXX_FLAGS
    // has -fsanitize): every check below still runs, on less work. The test's own propagations use a 0.4 ns ramp step
    // (both sides of each comparison use the same step); the decoupled-limit and coupling-scale comparisons of (1) use
    // the pulse with a quarter of its flat top on both sides (the limit holds for any pulse); (1) sweeps the coupling
    // scales 0.1 and 0.01 (still a monotonic fall to < 1e-5); and the chip term of (5) models the mover's spectators
    // only (target_side false). Sections (2), (3), (4) keep the calibrated pulse. Normal builds run the full workload.
    const bool reduced = std::getenv("QPUFORGE_SANITIZER_REDUCED") != nullptr;
    const double dt = reduced ? 0.4 : 0.1;
    if (reduced) std::puts("  reduced mode (sanitizer build): ramp step 0.4 ns, quarter flat top in (1), coupling scales 0.1 and 0.01, chip term mover side only");
    auto dump = [](const Json& j) { std::ostringstream os; j.dump(os); return os.str(); };
    const std::string cache_src = std::string(QPUFORGE_SOURCE_DIR) + "/results/cz_cache.json";
    const std::string cache = temp_path("spectator_cz_cache.json");
    std::filesystem::copy_file(cache_src, cache, std::filesystem::copy_options::overwrite_existing);
    const auto D0 = load_design(std::string(QPUFORGE_SOURCE_DIR) + "/designs/alpha1-v11/alpha1_v11.json");
    ChipReport R0 = analyze(D0);
    const auto c0 = calibrate_chip_cz(D0, R0, false, cache);
    auto qr = [&](int id) { return R0.q[std::size_t(D0.index_of(id))]; };
    auto g12_of = [&](int a, int b) { for (const auto& c : c0) if ((c.a == a && c.b == b) || (c.a == b && c.b == a)) return c.g12_MHz * 1e-3; return 0.0; };
    // pair 5-1 (mover 5.99, target 5.11 GHz); mover-side spectators 2, 7, 8 (5.17, 5.23, 5.29 GHz), target side 4 (5.93)
    const CZCalibration* C = nullptr;
    for (const auto& c : c0) if (c.mover == 5 && c.target == 1) C = &c;
    CHECK(C != nullptr, "Alpha-1 v1.1 has the pair 5-1");
    if (!C) return;
    const double am = qr(5).alpha, at = qr(1).alpha;
    const CZSystem Sp = cz_system_of(*C, am, at, D0.coupler);
    const CZPulse P = C->pulse;
    CZPulse P1 = P;                                                    // the pulse of (1)
    if (reduced) P1.t_flat = 0.25 * P.t_flat;
    const auto r0 = simulate_cz(Sp, P, dt);
    const auto r1 = reduced ? simulate_cz(Sp, P1, dt) : r0;
    auto spec = [&](int id, int anchor) {
        const int a = anchor == 0 ? 5 : 1;
        return make_spectator(id, anchor, qr(a).f01, qr(a).alpha, qr(id).f01, qr(id).alpha, D0.coupler, g12_of(a, id));
    };
    // (1) decoupled spectators (the infinitely detuned limit): every spectator state reproduces simulate_cz
    {
        SpectatorCZSystem S; S.pair = Sp; S.spec = {spec(8, 0)}; S.Ls = 3; S.Lsc = 2; S.spectator_coupling = 0; S.propagator = SpectatorPropagator::dense;
        double dF = 0, dL = 0, dP = 0;
        const auto r = simulate_cz_spectators(S, P1, dt);
        for (std::size_t s = 0; s < r.fid_sigma.size(); ++s) {
            dF = std::max(dF, std::abs(r.fid_sigma[s] - r1.fidelity)); dL = std::max(dL, std::abs(r.leak_sigma[s] - r1.leakage));
            dP = std::max(dP, std::abs(r.cphase_sigma[s] - r1.cphase));
        }
        const double dE = std::abs(r.err_2q_equiv - cz_err_2q_free_z(r1));
        SpectatorCZSystem S2 = S; S2.spec = {spec(8, 0), spec(7, 0)}; S2.Ls = 2; S2.propagator = SpectatorPropagator::chebyshev;
        const auto r2 = simulate_cz_spectators(S2, P1, dt);
        double dF2 = 0, dL2 = 0, dP2 = 0;
        for (std::size_t s = 0; s < r2.fid_sigma.size(); ++s) {
            dF2 = std::max(dF2, std::abs(r2.fid_sigma[s] - r1.fidelity)); dL2 = std::max(dL2, std::abs(r2.leak_sigma[s] - r1.leakage));
            dP2 = std::max(dP2, std::abs(r2.cphase_sigma[s] - r1.cphase));
        }
        std::printf("  decoupled: k=1 (dim %d, dense) |dF| %.1e |dleak| %.1e |dphase| %.1e rad, register error vs pair %.1e; k=2 (dim %d, Chebyshev) %.1e %.1e %.1e\n",
                    S.dim(), dF, dL, dP, dE, S2.dim(), dF2, dL2, dP2);
        CHECK(dF < 1e-10 && dL < 1e-10 && dP < 1e-8 && dE < 1e-10, "k=1 decoupled limit vs simulate_cz: %.1e %.1e %.1e %.1e", dF, dL, dP, dE);
        CHECK(dF2 < 1e-9 && dL2 < 1e-9 && dP2 < 1e-7, "k=2 decoupled limit vs simulate_cz: %.1e %.1e %.1e", dF2, dL2, dP2);
        // physical couplings scaled down (lambda -> 0, keeping the designed exchange null): the pair block in every
        // spectator state approaches simulate_cz
        double prev = 1;
        bool mono = true;
        const std::vector<double> lams = reduced ? std::vector<double>{0.1, 0.01} : std::vector<double>{0.3, 0.1, 0.01};
        for (double lam : lams) {
            SpectatorCZSystem Sl = S; Sl.spectator_coupling = lam; Sl.Lsc = 4; Sl.propagator = SpectatorPropagator::automatic;
            const auto rl = simulate_cz_spectators(Sl, carry_pulse(Sl, P1), dt);
            const double dev = std::max({std::abs(rl.fid_sigma[0] - r1.fidelity), std::abs(rl.fid_sigma[1] - r1.fidelity), std::abs(rl.cphase_sigma[1] - r1.cphase)});
            std::printf("  couplings x %.2f: largest deviation from simulate_cz %.2e\n", lam, dev);
            mono = mono && dev < prev; prev = dev;
        }
        CHECK(mono && prev < 1e-5, "deviation must fall with the coupling scale (last %.2e)", prev);
    }
    // (2) a physical far-detuned spectator (3.6 GHz on the mover, own coupler, designed g12): no spectator term
    {
        const double g12 = designed_g12(qr(5).f01, am, 3.6, -0.22, D0.coupler);
        const auto t = cz_spectator_term(Sp, P, 0, qr(5).f01, am, 3.6, -0.22, D0.coupler, g12);
        std::printf("  spectator at 3.6 GHz: added error %.1e, leakage %.1e per CZ (crossing shift %.5f Phi0)\n", t.err_2q, t.leak, t.flux_shift);
        CHECK(t.err_2q < 1e-6 && t.leak < 1e-7, "far-detuned spectator term %.2e / %.2e", t.err_2q, t.leak);
    }
    // (3) Landau-Zener: spectator 7 (5.23 GHz) is crossed on the ramp; g12 off its nulled value opens the gap
    {
        const double g0 = g12_of(5, 7);
        std::vector<double> ps, gaps;
        bool ok = true;
        for (double dg : {1e-3, 2e-3}) {
            SpectatorCZSystem S; S.pair = Sp; S.Ls = 3; S.Lsc = 4; S.max_excitations = 7;
            S.spec = {make_spectator(7, 0, qr(5).f01, am, qr(7).f01, qr(7).alpha, D0.coupler, g0 + dg)};
            const auto X = spectator_crossing(S, carry_pulse(S, P), 0, dt);
            // calibrate_chip_cz's formula: parked residual gap of the (5, 7) pair, mover f01 slope, two passages
            const auto Pms = pair_system(qr(5).f01, am, qr(7).f01, qr(7).alpha, D0.coupler, g0 + dg);
            const double gres = cz_avoided_crossing(Pms, 0.0).second;
            const FluxTransmon tm = FluxTransmon::from_target(qr(5).f01, am);
            const double phx = tm.flux_for_f01(qr(7).f01 - am), hh = 1e-4, sx = phx / P.flux1_int;
            const double v = std::abs(tm.f01(phx + hh) - tm.f01(phx - hh)) / (2 * hh) * P.flux1_int * PI / P.t_rise * std::sqrt(sx * (1 - sx));
            const double p_chip = 2 * PI * PI * gres * gres / v;
            std::printf("  g12 + %.0f MHz: gap %.3f MHz (parked pair %.3f), sweep %.4f GHz/ns: one passage simulated %.4e, Landau-Zener %.4e (%+.2f%%); chip formula per CZ %.3e = %.3f x 2 passages\n",
                        dg * 1e3, X.gap_GHz * 1e3, gres * 1e3, X.rate_GHz_per_ns, X.p_sim, X.p_lz, 100 * (X.p_sim / X.p_lz - 1), p_chip, p_chip / (2 * X.p_lz));
            ok = ok && X.found && std::abs(X.p_sim / X.p_lz - 1) < 0.02 && std::abs(gres / X.gap_GHz - 1) < 0.02 && std::abs(p_chip / (2 * X.p_lz) - 1) < 0.05;
            ps.push_back(X.p_sim); gaps.push_back(X.gap_GHz);
        }
        CHECK(ok, "Landau-Zener transfer, gap or chip formula off");
        const double scal = (ps[1] / ps[0]) / std::pow(gaps[1] / gaps[0], 2);
        CHECK(std::abs(scal - 1) < 0.02, "transfer not proportional to gap^2 (%.3f)", scal);
        SpectatorCZSystem S; S.pair = Sp; S.Ls = 3; S.Lsc = 4; S.max_excitations = 7; S.spec = {spec(7, 0)};
        const auto X0 = spectator_crossing(S, carry_pulse(S, P), 0, dt);
        std::printf("  designed g12 (crossing nulled): gap %.1e MHz, transfer %.1e\n", X0.gap_GHz * 1e3, X0.p_sim);
        CHECK(X0.found && X0.p_sim < 1e-10, "designed spectator crossing transfers %.2e", X0.p_sim);
    }
    // (4) propagators and truncation on the spectator with the largest effect (8 at 5.29 GHz)
    {
        SpectatorCZSystem S; S.pair = Sp; S.Ls = 3; S.Lsc = 4; S.max_excitations = 7; S.spec = {spec(8, 0)};
        const CZPulse Pc = carry_pulse(S, P);
        S.propagator = SpectatorPropagator::dense;
        const auto a = simulate_cz_spectators(S, Pc, dt);
        S.propagator = SpectatorPropagator::chebyshev;
        const auto b = simulate_cz_spectators(S, Pc, dt);
        double dm = 0;
        for (std::size_t i = 0; i < a.M.size(); ++i) dm = std::max(dm, std::abs(a.M[i] - b.M[i]));
        SpectatorCZSystem F = S; F.max_excitations = 0;               // full product basis, 768 states
        const auto f = simulate_cz_spectators(F, Pc, dt);
        double dF = 0, dP = 0;
        for (std::size_t s = 0; s < 2; ++s) { dF = std::max(dF, std::abs(f.fid_sigma[s] - b.fid_sigma[s])); dP = std::max(dP, std::abs(f.cphase_sigma[s] - b.cphase_sigma[s])); }
        std::printf("  dense vs Chebyshev: max |dM| %.1e; levels <= 7 (%d states) vs the full basis (%d): |dF| %.1e, |dphase| %.1e rad, |dleak| %.1e\n",
                    dm, S.dim(), F.dim(), dF, dP, std::abs(f.leak_full - b.leak_full));
        CHECK(dm < 1e-9, "dense and Chebyshev propagators differ by %.2e", dm);
        CHECK(dF < 1e-6 && dP < 1e-4 && std::abs(f.leak_full - b.leak_full) < 1e-6, "excitation truncation not converged: %.2e %.2e", dF, dP);
        std::printf("  spectator 8 in |1>: pair-block leakage %.2e (spectator in |0>: %.2e), conditional phase %+.2e rad, register error %.2e vs pair %.2e\n",
                    b.leak_sigma[1], b.leak_sigma[0], b.cphase_sigma[1] - b.cphase_sigma[0], b.err_2q_equiv, cz_err_2q_free_z(r0));
        CHECK(b.leak_sigma[1] > 10 * b.leak_sigma[0], "the |2_m 1_s> <-> |1_m 2_s> leakage channel of spectator 8 is gone (%.2e)", b.leak_sigma[1]);
    }
    // (5) the opt-in budget term through calibrate_chip_cz (cached pulses): off = the same bits, on = additive
    {
        CHECK(!alpha1_v11(3).spectators.enabled && !beta1(5).spectators.enabled, "spectators off in every preset");
        CHECK(!design_to_json(alpha1_v11(3))["tunable_coupler"].has("spectators"), "spectators not written when off");
        auto Dj = alpha1_v11(3); Dj.spectators.enabled = true; Dj.spectators.target_side = false;
        const auto B = design_from_json(Json::parse(dump(design_to_json(Dj))));
        CHECK(B.spectators.enabled && !B.spectators.target_side, "spectators round trip");
        auto run = [&](const ChipDesign& D, ChipReport& R) { R = analyze(D); return calibrate_chip_cz(D, R, false, cache); };
        auto Dd = D0; Dd.spectators.target_side = false;               // configured but off
        auto Don = D0; Don.spectators.enabled = true;
        if (reduced) Don.spectators.target_side = false;        // reduced mode: mover side only
        ChipReport Rd, Ron;
        const auto cd = run(Dd, Rd), con = run(Don, Ron);
        CHECK(dump(cz_calibration_json(cd)) == dump(cz_calibration_json(c0)), "off: calibration JSON byte-identical");
        CHECK(dump(cz_calibration_json(c0)).find("spectator_sim") == std::string::npos, "off: no spectator keys");
        bool additive = con.size() == c0.size() && !c0.empty();
        double worst_l = 0, worst_e = 0;
        std::vector<double> ls;
        for (std::size_t i = 0; additive && i < c0.size(); ++i) {
            const auto& x = con[i];
            additive = additive && x.spectators_modeled && x.err_residual == c0[i].err_residual && x.leak_spectators == c0[i].leak_spectators &&
                       std::abs((x.err_ctrl - c0[i].err_ctrl) - x.err_spectator) < 1e-15 &&
                       std::abs((x.err_total - c0[i].err_total) - x.err_spectator - x.leak_spectator_sim) < 1e-15;
            worst_l = std::max(worst_l, x.leak_spectator_sim); worst_e = std::max(worst_e, x.err_spectator);
            ls.push_back(x.leak_spectator_sim);
        }
        bool pairs_ok = true;
        for (std::size_t k = 0; k < R0.pairs.size(); ++k) {
            if (!R0.pairs[k].designed) continue;
            pairs_ok = pairs_ok && Ron.pairs[k].err_2q_ctrl >= R0.pairs[k].err_2q_ctrl && Ron.pairs[k].leak_2q >= R0.pairs[k].leak_2q;
        }
        std::sort(ls.begin(), ls.end());
        const double med = ls.empty() ? 0 : ls[ls.size() / 2];
        int over = 0; for (double l : ls) over += l > CZModel::leak_limit;
        std::printf("  Alpha-1 v1.1, term on: spectator error worst %.1e; spectator leakage median %.1e, worst %.1e per CZ, %d of %zu pairs above %.0e\n",
                    worst_e, med, worst_l, over, ls.size(), CZModel::leak_limit);
        CHECK(additive, "on: err_spectator / leak_spectator_sim added on top of the unchanged terms");
        CHECK(pairs_ok, "on: err_2q_ctrl and leak_2q (emulator inputs) do not decrease");
        CHECK(worst_l > CZModel::leak_limit && med < 1e-5 && worst_e < 1e-5, "Alpha-1 v1.1 spectator terms moved: median %.2e worst %.2e error %.2e", med, worst_l, worst_e);
        CHECK(dump(cz_calibration_json(con)).find("\"leak_spectator_sim\"") != std::string::npos, "on: terms written to the calibration JSON");
        const auto n0 = noise_model(D0, R0), n1 = noise_model(Don, Ron);
        bool nm = !n0.err_2q_pair.empty();
        for (const auto& [k, v] : n1.err_2q_pair) nm = nm && v >= n0.err_2q_pair.at(k);
        CHECK(nm, "on: the emulators' per-pair control error includes the term");
    }
    std::error_code ec; std::filesystem::remove(cache, ec);
}

// q17 (docs/design/q17-q18-feasibility.md): FEM reference cross-check scaffold. Importers for Elmer and Palace
// exports, the qpuforge.fem_crosscheck.v0 format, and the model-vs-reference deviation, which is reported against the
// stated tolerance and never enforced. Fixtures in tests/data/fem are SYNTHETIC (no solver run); no solver is needed.
static void test_fem() {
    std::puts("[layout] q17 FEM cross-check scaffold: Elmer / Palace importers, fem_crosscheck.v0, reported deviation");
    using namespace layout;
    const std::string dir = std::string(QPUFORGE_TEST_DATA) + "/fem/";
    auto slurp = [](const std::string& p) { std::ifstream f(p); std::stringstream ss; ss << f.rdbuf(); return ss.str(); };
    auto dump = [](const Json& j) { std::ostringstream os; j.dump(os); return os.str(); };
    const std::vector<std::string> names{"qa", "coupler", "bus", "qb"};
    const auto E = fem::import_elmer(slurp(dir + "pair_elmer_CapacitanceMatrix.dat"), names, "synthetic");
    const auto P = fem::import_palace(slurp(dir + "pair_palace_terminal-C.csv"), names, "synthetic");
    const auto J = fem::load_reference(dir + "pair_reference.json");
    {
        double d = 0;
        for (int i = 0; i < 4; ++i) for (int k = 0; k < 4; ++k) d = std::max({d, std::abs(E.at(i, k) - J.at(i, k)), std::abs(P.at(i, k) - J.at(i, k))});
        std::printf("  Elmer (lumped, flipped) and Palace (Maxwell) fixtures vs the v0 JSON: max |dC| %.1e fF\n", d);
        CHECK(d < 1e-10, "both importers give the committed Maxwell matrix (%.2e fF)", d);
        CHECK(E.solver == "elmer" && P.solver == "palace" && J.solver == "palace" && J.cell == "pair" && J.mesh.has("note"), "solver / cell / provenance carried");
        CHECK(E.at(0, 1) < 0 && E.at(0, 0) == J.at(0, 0) && E.asymmetry == 0, "Elmer lumped off-diagonals flipped to Maxwell, diagonal kept");
        const auto R2 = fem::reference_from_json(Json::parse(dump(fem::reference_to_json(P))));
        bool same = R2.names == P.names && R2.C_fF.size() == P.C_fF.size() && R2.solver == "palace";
        for (std::size_t k = 0; same && k < P.C_fF.size(); ++k) same = std::abs(R2.C_fF[k] - P.C_fF[k]) <= 1e-9 * std::abs(P.C_fF[k]);
        CHECK(same, "fem_crosscheck.v0 round trip");
        // the Maxwell convention read as is: the same matrix written with negative off-diagonals
        std::string mx;
        for (int i = 0; i < 4; ++i) { for (int k = 0; k < 4; ++k) { char b[40]; std::snprintf(b, sizeof b, "%.9e ", J.at(i, k) * 1e-15); mx += b; } mx += "\n"; }
        const auto Em = fem::import_elmer(mx, names, "", false);
        CHECK(std::abs(Em.at(1, 3) - J.at(1, 3)) < 1e-9, "Elmer file in the Maxwell convention (lumped = false)");
    }
    // malformed inputs are refused with a message
    {
        auto refused = [](auto&& f) { try { f(); } catch (const std::exception&) { return true; } return false; };
        CHECK(refused([&] { fem::import_elmer("1e-13 2e-15\n2e-15 1e-13\n", names); }), "Elmer: row length vs names");
        CHECK(refused([&] { fem::import_elmer("1e-13 x\n2e-15 1e-13\n", {"a", "b"}); }), "Elmer: non-number");
        CHECK(refused([&] { fem::import_elmer("1e-13 -2e-15\n-2e-15 1e-13\n", {"a", "b"}); }), "Elmer: Maxwell file read as lumped is caught");
        CHECK(refused([&] { fem::import_palace("i, C1, C2\n2, 1e-13, -1e-15\n1, -1e-15, 1e-13\n", {"a", "b"}); }), "Palace: terminal index order");
        CHECK(refused([&] { fem::import_palace("i, C1, C2\n1, 1e-13, -1e-15\n2, -1e-15\n", {"a", "b"}); }), "Palace: column count");
        CHECK(refused([&] { fem::import_palace("i, C1, C2\n1, 1e-13, -1e-15\n2, -1e-15, 1e-13\n", {"a", "a"}); }), "duplicate conductor name");
        CHECK(refused([&] { fem::import_palace("i, C1, C2\n1, 1e-13, -1e-14\n2, -1e-15, 1e-13\n", {"a", "b"}); }), "asymmetry above 5 %%");
        CHECK(refused([&] { fem::reference_from_json(Json::parse(R"({"schema": "qpuforge.fem_crosscheck.v1"})")); }), "wrong schema");
        CHECK(refused([&] { fem::reference_from_json(Json::parse(R"({"schema": "qpuforge.fem_crosscheck.v0", "solver": {"name": "comsol"}, "conductors": ["a"], "maxwell_fF": [[1]]})")); }),
              "unknown solver");
        CHECK(refused([&] { fem::reference_from_json(Json::parse(R"({"schema": "qpuforge.fem_crosscheck.v0", "solver": {"name": "elmer"}, "units": "pF", "conductors": ["a"], "maxwell_fF": [[1]]})")); }),
              "units other than fF");
        const auto ok = fem::reference_from_json(Json::parse(R"({"schema": "qpuforge.fem_crosscheck.v0", "solver": {"name": "elmer"}, "conductors": ["a", "b"], "maxwell_fF": [[10, -1], [-1.0001, 12]]})"));
        CHECK(ok.asymmetry > 0 && ok.at(0, 1) == ok.at(1, 0), "small asymmetry kept as an indicator, matrix symmetrised");
    }
    // deviation: a model 1 % above the reference everywhere -> dC +1 %, dE_C and dG = 1/1.01 - 1; ground is model-only
    {
        CapacitanceMatrix M; M.n = 5; M.names = {"qa", "coupler", "bus", "qb", "ground"};
        M.C_fF.assign(25, 0.0);
        for (int i = 0; i < 4; ++i) for (int k = 0; k < 4; ++k) M.C_fF[std::size_t(i) * 5 + std::size_t(k)] = 1.01 * J.at(i, k);
        for (int i = 0; i < 4; ++i) { M.C_fF[std::size_t(i) * 5 + 4] = M.C_fF[std::size_t(4) * 5 + std::size_t(i)] = -50; }
        M.C_fF[24] = 400;
        const auto c = fem::compare_fem(M, J);
        std::printf("  %s\n", fem::comparison_summary(c).c_str());
        const double r = 1 / 1.01 - 1;
        CHECK(c.shared.size() == 4 && c.model_only == std::vector<std::string>{"ground"} && c.C.size() == 10 && c.EC.size() == 4 && c.G.size() == 6,
              "shared conductors / ground dropped (0 V boundary = sub-matrix)");
        CHECK(std::abs(c.max_rel_C - 0.01) < 1e-12 && std::abs(c.max_rel_EC - r) < 1e-12 && std::abs(c.max_rel_G - r) < 1e-12,
              "deviations %.3e / %.3e / %.3e", c.max_rel_C, c.max_rel_EC, c.max_rel_G);
        CHECK(c.within() && !c.tol.enforced, "1 %% is within the stated 2/2/5 %% tolerance, which is reported only");
        fem::FemTolerance tight; tight.rel_C = tight.rel_EC = tight.rel_G = 0.005;
        const auto t = fem::compare_fem(M, J, tight);
        const Json tj = fem::comparison_json(t);
        CHECK(!t.within() && !tj.get("within_tolerance", true) && !tj["tolerance"].get("enforced", true) &&
              fem::comparison_summary(t).find("outside, reported only") != std::string::npos,
              "outside a tighter tolerance: reported (JSON and summary), not a failure");
        // E_C from the reference agrees with layout::triple_circuit on a 3x3 matrix (same convention)
        std::array<double, 9> C3{}; for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) C3[std::size_t(i) * 3 + std::size_t(k)] = J.at(i == 2 ? 3 : i, k == 2 ? 3 : k);
        std::vector<double> sub(9); for (int k = 0; k < 9; ++k) sub[std::size_t(k)] = C3[std::size_t(k)];
        std::vector<double> ec, g; fem::circuit_of(sub, 3, ec, g);
        const auto tc = triple_circuit(C3);
        CHECK(std::abs(ec[0] - tc.EC_m) < 1e-12 && std::abs(ec[1] - tc.EC_c) < 1e-12 && std::abs(g[1] - tc.G_mc) < 1e-12 && std::abs(g[2] - tc.G_md) < 1e-12,
              "E_C / G convention of layout::triple_circuit");
        bool threw = false;
        try { auto Jx = J; Jx.names[1] = "nope"; fem::compare_fem(M, Jx); } catch (const std::exception&) { threw = true; }
        CHECK(threw, "a reference conductor missing from the model cell is an error");
    }
    // end to end with a real MoM extraction (two pads in a ground cut-out): its own export, through Palace's CSV, is a
    // zero deviation, and the ground conductor is dropped
    {
        Conductor a; a.name = "a"; a.rects = {{-150, -50, -50, 50}};
        Conductor b; b.name = "b"; b.rects = {{50, -50, 150, 50}};
        Conductor G; G.name = "ground"; G.ground = true; G.outline = {-300, -200, 300, 200}; G.holes = {{-200, -100, 200, 100}};
        const auto M = extract_capacitance({a, b, G}, 11.45, MeshOptions{2.0, 40, 1.6});
        std::string csv = "i, C[i][1] (F), C[i][2] (F)\n";
        for (int i = 0; i < 2; ++i) { char l[128]; std::snprintf(l, sizeof l, "%d, %.12e, %.12e\n", i + 1, M.at(i, 0) * 1e-15, M.at(i, 1) * 1e-15); csv += l; }
        auto ref = fem::import_palace(csv, {"a", "b"}); ref.cell = "two_pad";
        const auto c = fem::compare_fem(M, ref);
        std::printf("  MoM two-pad cell (%d panels, C_aa %.2f fF, C_ab %.3f fF) vs its own Palace-format export: %s\n", M.panels, M.at(0, 0), -M.at(0, 1),
                    fem::comparison_summary(c).c_str());
        CHECK(std::abs(c.max_rel_C) < 1e-9 && std::abs(c.max_rel_EC) < 1e-9 && std::abs(c.max_rel_G) < 1e-9 && c.model_only == std::vector<std::string>{"ground"},
              "MoM vs its own export: zero deviation");
    }
}

static const std::vector<std::pair<const char*, void (*)()>> kTests = {
    {"decomposition", test_decomposition},
    {"transmon", test_transmon},
    {"coupler_and_flux", test_coupler_and_flux},
    {"zz_and_inverse_design", test_zz_and_inverse_design},
    {"qasm", test_qasm},
    {"compiler", test_compiler},
    {"decoherence", test_decoherence},
    {"exchange", test_exchange},
    {"trajectories_vs_exact", test_trajectories_vs_exact},
    {"ghz_metric", test_ghz_metric},
    {"xeb", test_xeb},
    {"dynamic_circuits", test_dynamic_circuits},
    {"surface_geometry", test_surface_geometry},
    {"qec_circuits", test_qec_circuits},
    {"frame_vs_statevector", test_frame_vs_statevector},
    {"eigensolver", test_eigensolver},
    {"pulse_cz", test_pulse_cz},
    {"flux_predistortion", test_flux_predistortion},
    {"leakage_frame", test_leakage_frame},
    {"calibrated_noise_plumbing", test_calibrated_noise_plumbing},
    {"layout", test_layout},
    {"layout_geometry", test_layout_geometry},
    {"layout_checks", test_layout_checks},
    {"layout_presets", test_layout_presets},
    {"flux_common_mode", test_flux_common_mode},
    {"flux_reference", test_flux_reference},
    {"json_rfc", test_json_rfc},
    {"json_depth", test_json_depth},
    {"gds_write", test_gds_write},
    {"json", test_json},
    {"gds", test_gds},
    {"matching", test_matching},
    {"fault_enumeration", test_fault_enumeration},
    {"memory_bases", test_memory_bases},
    {"bursts", test_bursts},
    {"characterisation", test_characterisation},
    {"designs_v04", test_designs_v04},
    {"materials", test_materials},
    {"union_find", test_union_find},
    {"heralds", test_heralds},
    {"impact_veto", test_impact_veto},
    {"streaming_uf", test_streaming_uf},
    {"herald_weights", test_herald_weights},
    {"dqlr_herald", test_dqlr_herald},
    {"stream_ops", test_stream_ops},
    {"surgery", test_surgery},
    {"surgery_cnot", test_surgery_cnot},
    {"surgery_joint", test_surgery_joint},
    {"surgery_routing", test_surgery_routing},
    {"flux_line", test_flux_line},
    {"cz_spectators", test_cz_spectators},
    {"fem", test_fem},
};

// test_qpuforge            run every test
// test_qpuforge NAME...    run the named tests (CTest runs one test per entry, see CMakeLists.txt)
// test_qpuforge --list     print the test names
int main(int argc, char** argv) {
    std::vector<std::string> want(argv + 1, argv + argc);
    if (want.size() == 1 && want[0] == "--list") { for (const auto& t : kTests) std::puts(t.first); return 0; }
    int ran = 0;
    for (const auto& [name, fn] : kTests) {
        if (!want.empty() && std::find(want.begin(), want.end(), name) == want.end()) continue;
        const auto t0 = std::chrono::steady_clock::now();
        fn(); ++ran;
        std::printf("  (%s: %.1f s)\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    if (ran == 0 || (!want.empty() && ran != int(want.size()))) { std::printf("unknown test name(s)\n"); return 2; }
    std::printf("\n%d checks passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
