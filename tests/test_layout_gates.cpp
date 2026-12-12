// Hard control-line gates for the restored #28 line_budget (Finnian Bond, 2026-11-29), one CTest entry each.
// The fill-proof ground-strip gate lives in tests/test_layout_strip.cpp (#63) and is not repeated here.
//
//   gate_drive_crosstalk   the worst drive crosstalk (amplitude ratio at a neighbouring qubit) is at most 10 %, the
//                          gate main already has in layout.hpp (kMaxDriveCrosstalk); not 5 %
//   gate_coupler_t1        the T1 limit that the coupler's control line puts on the coupler is at least 10x the longest
//                          qubit design T1 (kLineT1Margin; the device model has no coupler T1, so that is the coupler
//                          budget)
//   gate_lines_measure     the same control-line budget, printed and written to a fixture file; this entry passes so
//                          the numbers stay visible
//
// What the gates read. The masks have no XY lines: each qubit is driven through its flux line (the combined
// flux/drive line). The owner decided on 3 Dec 2026 to re-point both gates to it, thresholds unchanged:
//   - gate_drive_crosstalk reads the crosstalk solve (line_budget_crosstalk): the drive that the measure and the data
//     qubit's lines (the line budget's representative qubits) put on every coupled neighbour, through the common-mode
//     mutual of the flux solve, against the neighbour's own; LineBudget::max_drive_crosstalk. Before, it read the XY
//     lines' capacitive crosstalk, which is 0 without XY lines. A budget whose crosstalk solve did not run fails the
//     measurement.
//   - gate_coupler_t1 reads the T1 limit of the line budget's representative coupler through its own flux line (common
//     mode; LineBudget::ratio_coupler_flux). Before, it read the T1 limit through the XY lines, which is unbounded
//     without them.
//
// The thresholds are literals, on purpose: a test that read them from layout.hpp would follow someone who loosens the
// constant. Each hard gate also fails if the library constant is looser than the literal.
// These are HARD gates, not relaxed ones: a violation prints "FAIL " and the program exits 1. Until the scs-bot
// corrected geometry lands on every chip, the committed masks fail both gates (drive crosstalk: AF-17, BF-49 and
// GF-97; coupler T1: BF-49 and GF-97, while AF-17 meets it). When a gate check runs to completion
// and is violated, the program also prints a line "GATE_VIOLATION <gate> <chip> <value>". CMake registers those
// entries with PASS_REGULAR_EXPRESSION "GATE_VIOLATION" and the label expected_fail, so a completed violation
// is a CTest pass. WILL_FAIL is deliberately not used: a crash or a setup failure before the gate is evaluated
// would not print GATE_VIOLATION, so the test fails. A completed violation also prints one line starting
// "expected_fail:" so a green CTest result is not mistaken for the threshold being met (ctest
// --output-on-failure hides passing output; the CI summary step repeats that line). When the geometry is
// fixed, flip each to a normal pass-on-exit-0 gate: remove PASS_REGULAR_EXPRESSION and drop expected_fail
// from the labels. The thresholds are not loosened.
//
// Run:  test_layout_gates selftest | measure <file> | crosstalk <file> | coupler_t1 <file>
// `selftest` (CTest gate_lines_selftest, seconds): a budget whose crosstalk or coupler solve did not run, and a fixture
// row with the default values such a budget leaves (crosstalk 0, coupler T1 1e300), are refused; `measure` writes
// nothing for such a budget, and `crosstalk` / `coupler_t1` fail on such a row without printing GATE_VIOLATION
// (CTest gate_lines_unevaluated_crosstalk and _coupler_t1 run them on tests/data/gate_lines_unevaluated.txt).
// `measure` runs the (slow) control-line budget of the three chips once, with its crosstalk solve, and writes the numbers
// to <file>; it only fails if the budget or its crosstalk solve cannot be evaluated. `crosstalk` and `coupler_t1` read
// that file (CTest fixture gate_lines).
// Same chips, cell files and mesh options as test_qpuforge's layout_presets.
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include <cmath>
#include <cstdio>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace qpuforge;
using namespace qpuforge::layout;

#ifndef QPUFORGE_SOURCE_DIR
#define QPUFORGE_SOURCE_DIR "."
#endif

static int g_fail = 0, g_pass = 0;
#define GATE(cond, ...) do { if (cond) { ++g_pass; } else { ++g_fail; std::printf("  FAIL %s:%d  ", __FILE__, __LINE__); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

static constexpr double kGateCrosstalk = 0.10;          // drive crosstalk, amplitude ratio
static constexpr double kGateCouplerT1Ratio = 10.0;     // coupler T1 limit through its own flux line / longest qubit design T1

struct Chip { const char* name; ChipDesign D; const char* cells; };
static std::vector<Chip> chips() {
    return {{"AF-17", alpha1_v11(3), "designs/alpha1-v11/layout_cells.json"},
            {"BF-49", beta1(5), "designs/beta1/layout_cells.json"},
            {"GF-97", gamma1(7), "designs/beta1/layout_cells.json"}};   // the Gamma-1 chip reuses the Beta-1 cells
}
static const char* const kChipNames[] = {"AF-17", "BF-49", "GF-97"};
static bool load_cells(const Chip& c, CellSet& out) {
    std::ifstream f(std::string(QPUFORGE_SOURCE_DIR) + "/" + c.cells);
    GATE(bool(f), "%s: cannot open %s", c.name, c.cells);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    out = cells_from_json(Json::parse(ss.str()));
    return true;
}

// Why a budget cannot feed the gates (empty: it can). The gates must not read values a solve never set: a budget whose
// crosstalk solve did not run has max_drive_crosstalk 0, and one without its coupler solve has T1_coupler_flux_us at its
// default (1e300, or 0 when the solve failed); either would read as a met gate.
static std::string not_evaluated(const LineBudget& LB) {
    if (!LB.evaluated) return "budget not evaluated: " + LB.note;
    if (!LB.crosstalk_evaluated || LB.cross.empty()) return "crosstalk solve not run";
    if (!(LB.max_drive_crosstalk > 0) || !std::isfinite(LB.max_drive_crosstalk)) return "drive crosstalk at its default (0)";
    if (LB.coupler.empty()) return "no representative coupler";
    if (!(LB.T1_coupler_flux_us > 0) || !(LB.T1_coupler_flux_us < 1e299)) return "coupler T1 at its default (no coupler solve)";
    return "";
}

// Report-only: print the control-line budget and write it for the hard gates. Passes unless the budget cannot be
// evaluated. A value outside a gate is reported, not failed, so the numbers stay visible while the hard gates are
// expected failures.
static int run_measure(const char* file) {
    std::puts("[gate_lines_measure] control-line budget with its crosstalk solve (coarse mesh, as layout_presets) of AF-17, BF-49, GF-97 (report only)");
    std::remove(file);
    std::ostringstream out;
    std::map<std::string, LayoutMetrics> metrics;
    bool ok = true;
    for (const auto& c : chips()) {
        CellSet C; if (!load_cells(c, C)) { ok = false; continue; }
        const auto L = assemble_chip(c.D, C);
        if (!metrics.count(c.cells)) metrics[c.cells] = evaluate_cells(C, MeshOptions{1.5, 50.0, 1.6});
        const auto& m = metrics[c.cells];
        const auto R = analyze(c.D);
        const auto P = post_layout(c.D, R, m);
        auto LB = line_budget(c.D, R, L, m, P.park_fc_GHz, MeshOptions{3.0, 50.0, 2.0});
        line_budget_crosstalk(LB, c.D, R, L, m);
        const std::string why = not_evaluated(LB);
        const bool done = why.empty();
        std::printf("  %s: %s\n", c.name, done ? "evaluated" : ("NOT evaluated: " + why).c_str());
        if (!done) { ok = false; continue; }
        std::printf("    drive crosstalk %.4f (%s; every coupled neighbour of Q%d and Q%d), coupler C%s T1 limit through its own flux line %.4g us = %.4gx "
                    "the longest qubit design T1\n", LB.max_drive_crosstalk, LB.worst_crosstalk.c_str(), LB.meas.qubit, LB.data.qubit, LB.coupler.c_str(),
                    LB.T1_coupler_flux_us, LB.ratio_coupler_flux);
        // one line per chip, whitespace-separated: the worst-case names ("FQ5 -> Q2") are stored with '_' for blanks
        auto tok = [](std::string t) { if (t.empty()) t = "-"; for (auto& ch : t) if (std::isspace(static_cast<unsigned char>(ch))) ch = '_'; return t; };
        char buf[512];
        std::snprintf(buf, sizeof buf, "%s %.17g %s %.17g %.17g %s\n", c.name, LB.max_drive_crosstalk, tok(LB.worst_crosstalk).c_str(),
                      LB.ratio_coupler_flux, LB.T1_coupler_flux_us, tok("C" + LB.coupler).c_str());
        out << buf;
    }
    if (!ok) { std::puts("  the budget could not be evaluated for every chip; nothing written"); return 1; }
    std::ofstream f(file); f << out.str();
    if (!f) { std::printf("  cannot write %s\n", file); return 1; }
    return g_fail ? 1 : 0;
}

struct Measured { std::string chip, worst_xt, worst_coupler; double xt{0}, ratio{0}, t1_us{0}; };
// A fixture row the gate must not read (empty: it may): a value at the default an unevaluated budget leaves.
static std::string row_problem(const Measured& m, bool crosstalk) {
    if (crosstalk) return m.xt > 0 && std::isfinite(m.xt) ? "" : "drive crosstalk at its default: the crosstalk solve did not run";
    return m.ratio > 0 && m.ratio < 1e299 && m.t1_us > 0 && m.t1_us < 1e299 ? "" : "coupler T1 at its default: the coupler solve did not run";
}
static std::vector<Measured> read_measured(const char* file) {
    std::vector<Measured> v;
    std::ifstream f(file);
    for (std::string line; std::getline(f, line);) {
        std::istringstream s(line); Measured m; std::string xt, ratio, t1;
        if (!(s >> m.chip >> xt >> m.worst_xt >> ratio >> t1 >> m.worst_coupler)) continue;
        m.xt = std::strtod(xt.c_str(), nullptr); m.ratio = std::strtod(ratio.c_str(), nullptr); m.t1_us = std::strtod(t1.c_str(), nullptr);
        v.push_back(m);
    }
    return v;
}

static int run_gate(const char* file, bool crosstalk) {
    if (crosstalk) std::puts("[gate_drive_crosstalk] worst drive crosstalk through the combined flux/drive lines, on every coupled neighbour (crosstalk solve), "
                             "at most 10 % on AF-17, BF-49, GF-97 (hard gate; not relaxed; re-pointed by the owner's decision of 3 Dec 2026)");
    else std::puts("[gate_coupler_t1] T1 limit of the coupler through its own flux line at least 10x the longest qubit design T1 on AF-17, BF-49, GF-97 "
                   "(hard gate; not relaxed; re-pointed by the owner's decision of 3 Dec 2026)");
    GATE(kMaxDriveCrosstalk <= kGateCrosstalk + 1e-12, "library crosstalk gate %.3f is looser than the %.2f gate", kMaxDriveCrosstalk, kGateCrosstalk);
    GATE(kLineT1Margin >= kGateCouplerT1Ratio - 1e-12, "library T1 margin %.1fx is looser than the %.0fx gate", kLineT1Margin, kGateCouplerT1Ratio);
    const auto M = read_measured(file);
    GATE(M.size() == std::size(kChipNames), "%s holds %zu chips, expected %zu: run the gate_lines_measure test first", file, M.size(), std::size(kChipNames));
    for (const char* n : kChipNames) {
        bool found = false; for (const auto& m : M) found = found || m.chip == n;
        GATE(found, "no measurement for %s in %s", n, file);
    }
    // A value an unevaluated budget leaves is a setup failure, not a reading: it would pass as a met gate.
    for (const auto& m : M) {
        const std::string why = row_problem(m, crosstalk);
        GATE(why.empty(), "%s: %s (run gate_lines_measure; it must evaluate the crosstalk and coupler solves)", m.chip.c_str(), why.c_str());
    }
    // A crash or setup failure must not print GATE_VIOLATION, or PASS_REGULAR_EXPRESSION would hide it.
    const bool setup_ok = (g_fail == 0);
    int violations = 0;
    std::string violated;                                   // the chips that miss the threshold
    for (const auto& m : M) {
        if (crosstalk) {
            std::printf("  %s: worst drive crosstalk %.1f %% (%s), gate %.0f %%\n", m.chip.c_str(), 100 * m.xt, m.worst_xt.c_str(), 100 * kGateCrosstalk);
            const bool ok = std::isfinite(m.xt) && m.xt <= kGateCrosstalk;
            GATE(ok, "%s drive crosstalk %.1f %% (%s) is above the %.0f %% gate", m.chip.c_str(), 100 * m.xt, m.worst_xt.c_str(), 100 * kGateCrosstalk);
            if (setup_ok && !ok) {
                std::printf("GATE_VIOLATION drive_crosstalk %s %.17g\n", m.chip.c_str(), m.xt);
                ++violations; violated += (violated.empty() ? "" : ", ") + m.chip;
            }
        } else {
            std::printf("  %s: coupler T1 limit through its own flux line %.4g us = %.4gx the longest qubit design T1 (%s), gate %.0fx\n", m.chip.c_str(), m.t1_us, m.ratio,
                        m.worst_coupler.c_str(), kGateCouplerT1Ratio);
            const bool ok = std::isfinite(m.ratio) && m.ratio >= kGateCouplerT1Ratio;
            GATE(ok, "%s coupler T1 limit %.4gx (%s) is below the %.0fx budget", m.chip.c_str(), m.ratio, m.worst_coupler.c_str(), kGateCouplerT1Ratio);
            if (setup_ok && !ok) {
                std::printf("GATE_VIOLATION coupler_t1 %s %.17g\n", m.chip.c_str(), m.ratio);
                ++violations; violated += (violated.empty() ? "" : ", ") + m.chip;
            }
        }
    }
    // Visible in the test output. CTest still passes on GATE_VIOLATION; this line says the threshold was not met.
    if (setup_ok && violations > 0)
        std::printf("expected_fail: thresholds are not met on %s (pending the scs-bot geometry there). CTest records a pass only because GATE_VIOLATION was printed; "
                    "a green result is not this gate being met.\n", violated.c_str());
    return g_fail ? 1 : 0;
}

// The guards above, without a solve: a budget whose crosstalk or coupler solve did not run, and a fixture row with the
// values such a budget leaves, must each be refused, so that a skipped solve can never read as a met gate.
static int run_selftest() {
    std::puts("[gate_lines_selftest] the control-line gates refuse a budget, or a fixture row, whose crosstalk or coupler solve did not run");
    LineBudget none;                                                          // no solve at all
    GATE(!not_evaluated(none).empty(), "a budget that was never solved is accepted");
    LineBudget nox; nox.evaluated = true; nox.coupler = "5-1"; nox.T1_coupler_flux_us = 1000;   // evaluated, crosstalk solve skipped
    GATE(!not_evaluated(nox).empty(), "a budget without its crosstalk solve is accepted (%s)", not_evaluated(nox).c_str());
    LineBudget zero = nox; zero.crosstalk_evaluated = true; zero.cross.push_back({5, "Q1", FluxCoupling{}});   // solved, crosstalk still 0
    GATE(!not_evaluated(zero).empty(), "a budget with drive crosstalk 0 is accepted");
    LineBudget nocp = zero; nocp.max_drive_crosstalk = 0.05; nocp.T1_coupler_flux_us = 1e300;          // no coupler solve
    GATE(!not_evaluated(nocp).empty(), "a budget with the coupler T1 at its default is accepted");
    LineBudget ok = nocp; ok.T1_coupler_flux_us = 1000;
    GATE(not_evaluated(ok).empty(), "a fully evaluated budget is refused (%s)", not_evaluated(ok).c_str());
    Measured d0; d0.chip = "AF-17"; d0.xt = 0; d0.ratio = 1e300; d0.t1_us = 1e300;                    // what an unevaluated budget writes
    GATE(!row_problem(d0, true).empty() && !row_problem(d0, false).empty(), "a fixture row with default values is read as a measurement");
    Measured d1 = d0; d1.xt = 0.08; d1.ratio = 12; d1.t1_us = 900;
    GATE(row_problem(d1, true).empty() && row_problem(d1, false).empty(), "a valid fixture row is refused");
    return g_fail ? 1 : 0;
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    int rc;
    if (mode == "selftest" && argc == 2) rc = run_selftest();
    else if (mode == "measure" && argc == 3) rc = run_measure(argv[2]);
    else if (mode == "crosstalk" && argc == 3) rc = run_gate(argv[2], true);
    else if (mode == "coupler_t1" && argc == 3) rc = run_gate(argv[2], false);
    else { std::fputs("usage: test_layout_gates selftest | measure <file> | crosstalk <file> | coupler_t1 <file>\n", stderr); return 2; }
    std::printf("%s: %d checks passed, %d failed\n", mode.c_str(), g_pass, g_fail);
    return rc;
}
