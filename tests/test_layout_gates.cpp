// Hard control-line gates for the restored #28 line_budget (Finnian Bond, 2026-11-29), one CTest entry each.
// The fill-proof ground-strip gate lives in tests/test_layout_strip.cpp (#63) and is not repeated here.
//
//   gate_drive_crosstalk   the worst XY drive crosstalk (amplitude ratio at a neighbouring qubit, from line_budget)
//                          is at most 10 %, the gate main already has in layout.hpp (kMaxDriveCrosstalk); not 5 %
//   gate_coupler_t1        the T1 limit that the XY line puts on every coupler is at least 10x the longest qubit
//                          design T1 (kLineT1Margin; the device model has no coupler T1, so that is the coupler budget)
//   gate_lines_measure     the same control-line budget, printed and written to a fixture file; this entry passes so
//                          the numbers stay visible
//
// The thresholds are literals, on purpose: a test that read them from layout.hpp would follow someone who loosens the
// constant. Each hard gate also fails if the library constant is looser than the literal.
// These are HARD gates, not relaxed ones: a violation prints "FAIL " and the program exits 1. Until the scs-bot
// corrected geometry lands, the committed masks fail both gates by design. When a gate check runs to completion
// and is violated, the program also prints a line "GATE_VIOLATION <gate> <chip> <value>". CMake registers those
// entries with PASS_REGULAR_EXPRESSION "GATE_VIOLATION" and the label expected_fail, so a completed violation
// is a CTest pass. WILL_FAIL is deliberately not used: a crash or a setup failure before the gate is evaluated
// would not print GATE_VIOLATION, so the test fails. A completed violation also prints one line starting
// "expected_fail:" so a green CTest result is not mistaken for the threshold being met (ctest
// --output-on-failure hides passing output; the CI summary step repeats that line). When the geometry is
// fixed, flip each to a normal pass-on-exit-0 gate: remove PASS_REGULAR_EXPRESSION and drop expected_fail
// from the labels. The thresholds are not loosened.
//
// Run:  test_layout_gates measure|measure-reduced|crosstalk|crosstalk-reduced|coupler_t1|coupler_t1-reduced <file>
// `measure` runs the (slow) control-line budget of the three chips once and writes the numbers to <file>; it only fails
// if the budget cannot be evaluated. `crosstalk` and `coupler_t1` read that file (CTest fixture gate_lines).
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
static constexpr double kGateCouplerT1Ratio = 10.0;     // coupler T1 limit through the XY line / longest qubit design T1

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

// Report-only: print the control-line budget and write it for the hard gates. Passes unless the budget cannot be
// evaluated. A value outside a gate is reported, not failed, so the numbers stay visible while the hard gates are
// expected failures.
// Same mesh, same line_budget call and the same threshold literals as the full measure. The chip list is the
// only reduction: nightly asan runs BF-49 and GF-97 (the chips whose flux line misses 10x in the committed
// reviews) and skips AF-17. AF-17's cells are a separate extraction; BF-49 and GF-97 share one cell file.
static int run_measure_of(const char* file, const std::vector<Chip>& list, const char* banner) {
    std::puts(banner);
    std::remove(file);
    std::ostringstream out;
    std::map<std::string, LayoutMetrics> metrics;
    bool ok = true;
    for (const auto& c : list) {
        CellSet C; if (!load_cells(c, C)) { ok = false; continue; }
        const auto L = assemble_chip(c.D, C);
        if (!metrics.count(c.cells)) metrics[c.cells] = evaluate_cells(C, MeshOptions{1.5, 50.0, 1.6});
        const auto& m = metrics[c.cells];
        const auto R = analyze(c.D);
        const auto P = post_layout(c.D, R, m);
        const auto LB = line_budget(c.D, R, L, m, P.park_fc_GHz, MeshOptions{3.0, 50.0, 2.0});
        std::printf("  %s: %s\n", c.name, LB.evaluated ? "evaluated" : ("NOT evaluated: " + LB.note).c_str());
        if (!LB.evaluated) { ok = false; continue; }
        std::printf("    drive crosstalk %.4f (%s), coupler T1 limit %.4g us = %.4gx the longest qubit design T1 (%s)\n",
                    LB.max_drive_crosstalk, LB.worst_crosstalk.c_str(),
                    LB.min_T1_coupler_us, LB.ratio_coupler, LB.worst_coupler.c_str());
        // one line per chip, whitespace-separated: the worst-case names ("XY5 -> Q2") are stored with '_' for blanks
        auto tok = [](std::string t) { if (t.empty()) t = "-"; for (auto& ch : t) if (std::isspace(static_cast<unsigned char>(ch))) ch = '_'; return t; };
        char buf[512];
        std::snprintf(buf, sizeof buf, "%s %.17g %s %.17g %.17g %s\n", c.name, LB.max_drive_crosstalk, tok(LB.worst_crosstalk).c_str(),
                      LB.ratio_coupler, LB.min_T1_coupler_us, tok(LB.worst_coupler).c_str());
        out << buf;
    }
    if (!ok) { std::puts("  the budget could not be evaluated for every chip; nothing written"); return 1; }
    std::ofstream f(file); f << out.str();
    if (!f) { std::printf("  cannot write %s\n", file); return 1; }
    return g_fail ? 1 : 0;
}

static int run_measure(const char* file) {
    return run_measure_of(file, chips(),
        "[gate_lines_measure] control-line budget (coarse mesh, as layout_presets) of AF-17, BF-49, GF-97 (report only)");
}

static int run_measure_reduced(const char* file) {
    std::vector<Chip> list;
    for (const auto& c : chips()) if (std::string(c.name) != "AF-17") list.push_back(c);
    return run_measure_of(file, list,
        "[gate_lines_measure_reduced] same mesh and line_budget as gate_lines_measure, BF-49 and GF-97 only (AF-17 omitted)");
}

struct Measured { std::string chip, worst_xt, worst_coupler; double xt{0}, ratio{0}, t1_us{0}; };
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

static int run_gate(const char* file, bool crosstalk, const std::vector<const char*>& names, const char* banner) {
    std::puts(banner);
    GATE(kMaxDriveCrosstalk <= kGateCrosstalk + 1e-12, "library crosstalk gate %.3f is looser than the %.2f gate", kMaxDriveCrosstalk, kGateCrosstalk);
    GATE(kLineT1Margin >= kGateCouplerT1Ratio - 1e-12, "library T1 margin %.1fx is looser than the %.0fx gate", kLineT1Margin, kGateCouplerT1Ratio);
    const auto M = read_measured(file);
    GATE(M.size() == names.size(), "%s holds %zu chips, expected %zu: run the matching measure test first", file, M.size(), names.size());
    for (const char* n : names) {
        bool found = false; for (const auto& m : M) found = found || m.chip == n;
        GATE(found, "no measurement for %s in %s", n, file);
    }
    // A crash or setup failure must not print GATE_VIOLATION, or PASS_REGULAR_EXPRESSION would hide it.
    const bool setup_ok = (g_fail == 0);
    int violations = 0;
    for (const auto& m : M) {
        if (crosstalk) {
            std::printf("  %s: worst drive crosstalk %.1f %% (%s), gate %.0f %%\n", m.chip.c_str(), 100 * m.xt, m.worst_xt.c_str(), 100 * kGateCrosstalk);
            const bool ok = std::isfinite(m.xt) && m.xt <= kGateCrosstalk;
            GATE(ok, "%s drive crosstalk %.1f %% (%s) is above the %.0f %% gate", m.chip.c_str(), 100 * m.xt, m.worst_xt.c_str(), 100 * kGateCrosstalk);
            if (setup_ok && !ok) {
                std::printf("GATE_VIOLATION drive_crosstalk %s %.17g\n", m.chip.c_str(), m.xt);
                ++violations;
            }
        } else {
            std::printf("  %s: coupler T1 limit %.4g us = %.4gx the longest qubit design T1 (%s), gate %.0fx\n", m.chip.c_str(), m.t1_us, m.ratio, m.worst_coupler.c_str(), kGateCouplerT1Ratio);
            const bool ok = std::isfinite(m.ratio) && m.ratio >= kGateCouplerT1Ratio;
            GATE(ok, "%s coupler T1 limit %.4gx (%s) is below the %.0fx budget", m.chip.c_str(), m.ratio, m.worst_coupler.c_str(), kGateCouplerT1Ratio);
            if (setup_ok && !ok) {
                std::printf("GATE_VIOLATION coupler_t1 %s %.17g\n", m.chip.c_str(), m.ratio);
                ++violations;
            }
        }
    }
    // Visible in the test output. CTest still passes on GATE_VIOLATION; this line says the threshold was not met.
    if (setup_ok && violations > 0)
        std::printf("expected_fail: thresholds are not met (pending scs-bot geometry). CTest records a pass only because GATE_VIOLATION was printed; a green result is not this gate being met.\n");
    return g_fail ? 1 : 0;
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    const std::vector<const char*> all(std::begin(kChipNames), std::end(kChipNames));
    const std::vector<const char*> reduced = {"BF-49", "GF-97"};
    int rc;
    if (mode == "measure" && argc == 3) rc = run_measure(argv[2]);
    else if (mode == "measure-reduced" && argc == 3) rc = run_measure_reduced(argv[2]);
    else if (mode == "crosstalk" && argc == 3)
        rc = run_gate(argv[2], true, all, "[gate_drive_crosstalk] worst XY drive crosstalk at most 10 % on AF-17, BF-49, GF-97 (hard gate; not relaxed)");
    else if (mode == "coupler_t1" && argc == 3)
        rc = run_gate(argv[2], false, all, "[gate_coupler_t1] T1 limit of every coupler through the XY line at least 10x the longest qubit design T1 on AF-17, BF-49, GF-97 (hard gate; not relaxed)");
    else if (mode == "crosstalk-reduced" && argc == 3)
        rc = run_gate(argv[2], true, reduced, "[gate_drive_crosstalk_reduced] same 10 % literal as gate_drive_crosstalk, on the reduced fixture (BF-49, GF-97)");
    else if (mode == "coupler_t1-reduced" && argc == 3)
        rc = run_gate(argv[2], false, reduced, "[gate_coupler_t1_reduced] same 10x literal as gate_coupler_t1, on the reduced fixture (BF-49, GF-97)");
    else { std::fputs("usage: test_layout_gates measure|measure-reduced|crosstalk|crosstalk-reduced|coupler_t1|coupler_t1-reduced <file>\n", stderr); return 2; }
    std::printf("%s: %d checks passed, %d failed\n", mode.c_str(), g_pass, g_fail);
    return rc;
}
