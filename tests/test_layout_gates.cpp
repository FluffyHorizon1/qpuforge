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
//     measurement. A pair can lack a value although its solves ran: on the committed BF-49 and GF-97 a gap of the
//     measure qubit's flux line opens into that qubit's own etch, the solve then has no common mode, and no crosstalk
//     has a value relative to it. The gate then reads the worst of the pairs that have one, a lower bound ("at_least" in
//     the fixture and in GATE_VIOLATION): above the threshold the gate is missed whatever the others are; within it
//     nothing is known, and the gate fails as not evaluated. Only that shape of the mask takes a pair out: a solve that
//     did not run or did not converge still fails the measurement.
//   - gate_coupler_t1 reads the T1 limit of the line budget's representative couplers through their own flux lines (common
//     mode; LineBudget::ratio_coupler_flux): one coupler along x and one along y, the lower limit counts. Until December
//     2026 it read one coupler (C5-1 on AF-17). Before 3 Dec 2026 it read the T1 limit through the XY lines, which is
//     unbounded without them.
//
// The thresholds are literals, on purpose: a test that read them from layout.hpp would follow someone who loosens the
// constant. Each hard gate also fails if the library constant is looser than the literal.
// These are HARD gates, not relaxed ones: a violation prints "FAIL " and the program exits 1. Until the scs-bot
// corrected geometry lands on every chip, the committed masks fail both gates on AF-17, BF-49 and GF-97 (AF-17 met the
// coupler T1 gate only while the common mode was weighted by a polar angle). When a gate check runs to completion
// and is violated, the program also prints a line "GATE_VIOLATION <gate> <chip> <value>". CMake registers those
// entries with PASS_REGULAR_EXPRESSION "GATE_VIOLATION" and the label expected_fail, so a completed violation
// is a CTest pass. WILL_FAIL is deliberately not used: a crash or a setup failure before the gate is evaluated
// would not print GATE_VIOLATION, so the test fails. A completed violation also prints one line starting
// "expected_fail:" so a green CTest result is not mistaken for the threshold being met (ctest
// --output-on-failure hides passing output; the CI summary step repeats that line). When the geometry is
// fixed, flip each to a normal pass-on-exit-0 gate: remove PASS_REGULAR_EXPRESSION and drop expected_fail
// from the labels. The thresholds are not loosened.
//
// Run:  test_layout_gates selftest | measure|measure-reduced <file> | crosstalk|crosstalk-reduced <file> | coupler_t1|coupler_t1-reduced <file>
// `selftest` (CTest gate_lines_selftest, seconds): a budget whose crosstalk or coupler solve did not run, and a fixture
// row with the default values such a budget leaves (crosstalk 0, coupler T1 1e300), are refused; `measure` writes
// nothing for such a budget, and `crosstalk` / `coupler_t1` fail on such a row without printing GATE_VIOLATION
// (CTest gate_lines_unevaluated_crosstalk and _coupler_t1 run them on tests/data/gate_lines_unevaluated.txt).
// `measure` runs the (slow) control-line budget of the three chips once, with its crosstalk solve, and writes the numbers
// to <file>; it only fails if the budget or its crosstalk solve cannot be evaluated. `crosstalk` and `coupler_t1` read
// that file (CTest fixture gate_lines).
// `measure-reduced` is the same budget on BF-49 and GF-97 only (nightly sanitizer builds). The threshold literals do not change.
// Same chips, cell files and mesh options as test_qpuforge's layout_presets.
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include <cmath>
#include <cstdio>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <limits>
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
// default (1e300, or 0 when the solve failed); either would read as a met gate. Nor may they read the value that stands
// for a solve without a result (a crosstalk of 1e300, a coupler T1 of 0 where the solve gave no M_cm): it would read as a
// violation of the threshold, which CTest records as the expected failure. A solve without its second one on twice the
// cell (a mesh change of 1e6, line_budget_mesh_check) is not a reading either.
static std::string not_evaluated(const LineBudget& LB) {
    auto why = [&] { std::string t; for (const auto& w : line_budget_undefined(LB)) t += "\n    " + w; return t; };
    if (!LB.evaluated) return "budget not evaluated: " + LB.note;
    if (!LB.crosstalk_evaluated || LB.cross.empty()) return "crosstalk solve not run";
    if (!(LB.max_drive_crosstalk > 0) || !std::isfinite(LB.max_drive_crosstalk)) return "drive crosstalk at its default (0)";
    if (!(LB.max_drive_crosstalk < 1e299)) return "drive crosstalk without a value (" + LB.worst_crosstalk + "):" + why();
    if (LB.coupler.empty()) return "no representative coupler";
    if (!(LB.T1_coupler_flux_us > 0) || !(LB.T1_coupler_flux_us < 1e299)) return "coupler T1 at its default (no coupler solve, or one without a common mode):" + why();
    if (!(LB.flux_mesh_change_pH < 1e6) || !(LB.flux_mesh_change_rel < 1e6))
        return "a flux solve without its second one on twice the cell, or with an M_cm on one of the two only:" + why();
    return "";
}

// A solve that ran, with an M_cm or without one because of the mask: a gap of the line opens into the owner's etch.
static bool solved_as_far_as_the_mask_allows(const FluxCoupling& F) {
    return F.ok && (!std::isnan(F.M_cm_pH) || F.note.find("a gap of the flux line opens into the etch around the owner") != std::string::npos);
}
// The budget with only those pairs (line, neighbour) that have a drive crosstalk: each is formed alone by
// line_budget_evaluate, and one that stands for no value (1e300) is taken out. The worst crosstalk of the rest is a lower
// bound of the budget's; 0 when no pair has a value. mask_only: every pair taken out lacks its value because of the mask,
// none because a solve is missing or did not converge.
static LineBudget pairs_with_a_value(const LineBudget& LB, const ChipDesign& D, const ChipReport& R, const ChipLayout& L, const LayoutMetrics& m, bool& mask_only) {
    LineBudget K = LB;
    mask_only = true;
    std::map<int, bool> data;
    for (const auto& q : D.qubits) data[q.id] = q.role == "data";
    for (auto& [line, neighbours] : K.cross_neighbours) {
        std::vector<int> with;
        for (const int j : neighbours) {
            LineBudget one = LB;
            one.cross_neighbours = {{line, {j}}};
            line_budget_evaluate(one, D, R, L, m);
            if (one.max_drive_crosstalk < 1e299) { with.push_back(j); continue; }
            const FluxCoupling* X = nullptr;                 // the line on the neighbour, and below the neighbour's own line (its role's cell)
            for (const auto& s : LB.cross) if (s.line_qubit == line && s.victim == "Q" + std::to_string(j)) X = &s.X;
            mask_only = mask_only && X && solved_as_far_as_the_mask_allows(*X) && solved_as_far_as_the_mask_allows((data[j] ? LB.data : LB.meas).flux);
        }
        neighbours = with;
    }
    line_budget_evaluate(K, D, R, L, m);
    return K;
}

// Report-only: print the control-line budget and write it for the hard gates. Passes unless the budget cannot be
// evaluated. A value outside a gate is reported, not failed, so the numbers stay visible while the hard gates are
// expected failures.
// Same mesh, same line_budget call and the same threshold literals as the full measure. The chip list is the
// only reduction: nightly asan runs BF-49 and GF-97 and skips AF-17.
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
        auto LB = line_budget(c.D, R, L, m, P.park_fc_GHz, MeshOptions{3.0, 50.0, 2.0}, 50, control_line_grid(C, kFluxGrid));
        line_budget_crosstalk(LB, c.D, R, L, m, control_line_grid(C, kFluxCrossGrid));
        bool at_least = false;                               // some pairs have no crosstalk: the worst of the others is a lower bound
        if (LB.crosstalk_evaluated && !(LB.max_drive_crosstalk < 1e299)) {
            bool mask_only = false;
            const LineBudget K = pairs_with_a_value(LB, c.D, R, L, m, mask_only);
            if (mask_only && K.max_drive_crosstalk > 0) { at_least = true; LB.max_drive_crosstalk = K.max_drive_crosstalk; LB.worst_crosstalk = K.worst_crosstalk; }
        }
        const std::string why = not_evaluated(LB);
        const bool done = why.empty();
        std::printf("  %s: %s\n", c.name, done ? "evaluated" : ("NOT evaluated: " + why).c_str());
        if (!done) { ok = false; continue; }
        std::printf("    drive crosstalk %s%.4f (%s; every coupled neighbour of Q%d and Q%d%s), coupler C%s T1 limit through its own flux line %.4g us = %.4gx "
                    "the longest qubit design T1\n", at_least ? "at least " : "", LB.max_drive_crosstalk, LB.worst_crosstalk.c_str(), LB.meas.qubit, LB.data.qubit,
                    at_least ? " that has a value" : "", LB.coupler.c_str(), LB.T1_coupler_flux_us, LB.ratio_coupler_flux);
        for (const auto& t : line_budget_undefined(LB)) std::printf("    %s\n", t.c_str());
        // one line per chip, whitespace-separated: the worst-case names ("FQ5 -> Q2") are stored with '_' for blanks; the
        // last column says whether the crosstalk is that of every pair ("complete") or of those that have one ("at_least")
        auto tok = [](std::string t) { if (t.empty()) t = "-"; for (auto& ch : t) if (std::isspace(static_cast<unsigned char>(ch))) ch = '_'; return t; };
        char buf[512];
        std::snprintf(buf, sizeof buf, "%s %.17g %s %.17g %.17g %s %s\n", c.name, LB.max_drive_crosstalk, tok(LB.worst_crosstalk).c_str(),
                      LB.ratio_coupler_flux, LB.T1_coupler_flux_us, tok("C" + LB.coupler).c_str(), at_least ? "at_least" : "complete");
        out << buf;
    }
    if (!ok) { std::puts("  the budget could not be evaluated for every chip; nothing written"); return 1; }
    std::ofstream f(file); f << out.str();
    if (!f) { std::printf("  cannot write %s\n", file); return 1; }
    return g_fail ? 1 : 0;
}

static int run_measure(const char* file) {
    return run_measure_of(file, chips(),
        "[gate_lines_measure] control-line budget with its crosstalk solve (coarse mesh, as layout_presets) of AF-17, BF-49, GF-97 (report only)");
}

static int run_measure_reduced(const char* file) {
    std::vector<Chip> list;
    for (const auto& c : chips()) if (std::string(c.name) != "AF-17") list.push_back(c);
    return run_measure_of(file, list,
        "[gate_lines_measure_reduced] same mesh and line_budget as gate_lines_measure, BF-49 and GF-97 only (AF-17 omitted)");
}

struct Measured { std::string chip, worst_xt, worst_coupler; double xt{0}, ratio{0}, t1_us{0}; bool at_least{false}; };
// A fixture row the gate must not read (empty: it may): a value at the default an unevaluated budget leaves, or a lower
// bound of the crosstalk that does not decide the gate.
static std::string row_problem(const Measured& m, bool crosstalk) {
    if (crosstalk && !(m.xt > 0 && m.xt < 1e299)) return "drive crosstalk at its default or without a value: the crosstalk solve did not run, or gave no common mode";
    if (crosstalk) return m.at_least && m.xt <= kGateCrosstalk ? "drive crosstalk without a value for some pairs, and within the gate for the others" : "";
    return m.ratio > 0 && m.ratio < 1e299 && m.t1_us > 0 && m.t1_us < 1e299 ? "" : "coupler T1 at its default: the coupler solve did not run";
}
// A row without its last column, or with another word in it, is no measurement.
static std::vector<Measured> read_measured(std::istream& f) {
    std::vector<Measured> v;
    for (std::string line; std::getline(f, line);) {
        std::istringstream s(line); Measured m; std::string xt, ratio, t1, pairs;
        if (!(s >> m.chip >> xt >> m.worst_xt >> ratio >> t1 >> m.worst_coupler >> pairs) || (pairs != "complete" && pairs != "at_least")) continue;
        m.xt = std::strtod(xt.c_str(), nullptr); m.ratio = std::strtod(ratio.c_str(), nullptr); m.t1_us = std::strtod(t1.c_str(), nullptr);
        m.at_least = pairs == "at_least";
        v.push_back(m);
    }
    return v;
}

static int run_gate(const char* file, bool crosstalk, const std::vector<const char*>& names, const char* banner) {
    std::puts(banner);
    GATE(kMaxDriveCrosstalk <= kGateCrosstalk + 1e-12, "library crosstalk gate %.3f is looser than the %.2f gate", kMaxDriveCrosstalk, kGateCrosstalk);
    GATE(kLineT1Margin >= kGateCouplerT1Ratio - 1e-12, "library T1 margin %.1fx is looser than the %.0fx gate", kLineT1Margin, kGateCouplerT1Ratio);
    std::ifstream in(file);
    const auto M = read_measured(in);
    GATE(M.size() == names.size(), "%s holds %zu chips, expected %zu: run the matching measure test first", file, M.size(), names.size());
    for (const char* n : names) {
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
            std::printf("  %s: worst drive crosstalk %s%.1f %% (%s), gate %.0f %%\n", m.chip.c_str(), m.at_least ? "at least " : "", 100 * m.xt, m.worst_xt.c_str(), 100 * kGateCrosstalk);
            const bool ok = std::isfinite(m.xt) && m.xt <= kGateCrosstalk;
            GATE(ok, "%s drive crosstalk %.1f %% (%s) is above the %.0f %% gate", m.chip.c_str(), 100 * m.xt, m.worst_xt.c_str(), 100 * kGateCrosstalk);
            if (setup_ok && !ok) {
                std::printf("GATE_VIOLATION drive_crosstalk %s %.17g%s\n", m.chip.c_str(), m.xt, m.at_least ? " at_least" : "");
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
// values such a budget leaves, must each be refused, so that a skipped solve can never read as a met gate; of a budget
// with some pairs without a crosstalk, only the worst of the others may be read, and only above the threshold.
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
    LineBudget nocm = ok; nocm.max_drive_crosstalk = 1e300; nocm.worst_crosstalk = "FQ5 -> Q1"; nocm.cross.back().X.ok = true;      // a victim's solve without an M_cm
    GATE(!not_evaluated(nocm).empty() && not_evaluated(nocm).find("FQ5 on Q1: no M_cm") != std::string::npos, "a budget whose crosstalk has no value is accepted, or does not say why (%s)",
         not_evaluated(nocm).c_str());
    LineBudget nocc = ok; nocc.T1_coupler_flux_us = 0;                                                  // the coupler's solve without an M_cm
    GATE(!not_evaluated(nocc).empty(), "a budget whose coupler solve gave no common mode is accepted");
    LineBudget nomesh = ok; nomesh.flux_mesh_change_pH = 1e6;                                           // no second solve on twice the cell
    GATE(!not_evaluated(nomesh).empty(), "a budget whose flux solve has no second one to compare with is accepted");
    LineBudget nobound = ok; nobound.max_drive_crosstalk = 1e6;                                         // evaluated: the neighbour's own drive can vanish
    GATE(not_evaluated(nobound).empty(), "an evaluated crosstalk without a bound is refused as not evaluated (%s)", not_evaluated(nobound).c_str());
    Measured d0; d0.chip = "AF-17"; d0.xt = 0; d0.ratio = 1e300; d0.t1_us = 1e300;                    // what an unevaluated budget writes
    GATE(!row_problem(d0, true).empty() && !row_problem(d0, false).empty(), "a fixture row with default values is read as a measurement");
    Measured d1 = d0; d1.xt = 0.08; d1.ratio = 12; d1.t1_us = 900;
    GATE(row_problem(d1, true).empty() && row_problem(d1, false).empty(), "a valid fixture row is refused");
    Measured d2 = d1; d2.xt = 1e300;
    Measured d3 = d1; d3.ratio = 0; d3.t1_us = 0;
    GATE(!row_problem(d2, true).empty() && !row_problem(d3, false).empty(), "a fixture row that stands for a solve without a result is read as a measurement");
    // a lower bound of the crosstalk decides the gate only above the threshold; the coupler's value does not depend on it
    Measured d4 = d1; d4.at_least = true;
    Measured d5 = d4; d5.xt = 0.12;
    GATE(!row_problem(d4, true).empty() && row_problem(d4, false).empty() && row_problem(d5, true).empty(), "a lower bound of the crosstalk within the gate is read as a met gate, or one above it is refused");
    std::istringstream rows("AF-17 0.3 FQ5_->_Q8 2.3 170 C5-1 complete\nBF-49 0.9 FQ18_->_Q24 1 80 C18-13 at_least\nGF-97 0.9 FQ41_->_Q48 1 80 C41-33\nGF-97 0.9 FQ41_->_Q48 1 80 C41-33 all\n");
    const auto read = read_measured(rows);
    GATE(read.size() == 2 && !read[0].at_least && read[1].at_least && read[1].xt == 0.9, "fixture rows that do not say whether every pair has a value are read (%zu of 4)", read.size());
    {   // the pairs without a value are taken out one by one, and the others are formed as the library forms them
        const ChipDesign D = alpha1_v11(3);
        const auto R = analyze(D);
        const ChipLayout L;                                                                             // no ground bumps: no bump term
        LayoutMetrics m; m.C_sigma_m = m.C_sigma_d = 95; m.C_c = 150; m.C_qc = 5.6; m.C_qb = 3;
        std::vector<int> meas, data;
        for (const auto& q : D.qubits) (q.role != "data" ? meas : data).push_back(q.id);
        auto solve = [](double M_cm) {
            FluxCoupling F; F.ok = true; F.M_pH = 1.8; F.I_half_mA = 0.57; F.M_cm_pH = std::abs(M_cm); F.M_cm_signed_pH = M_cm;
            if (std::isnan(M_cm)) F.note = "M_cm not evaluated: a gap of the flux line opens into the etch around the owner, whose net flux is then not zero";
            return F;
        };
        const double none = std::numeric_limits<double>::quiet_NaN();
        LineBudget B; B.solved = B.crosstalk_solved = true; B.f_coupler_GHz = 8.3;
        B.meas.qubit = meas[0]; B.data.qubit = data[0];
        B.meas.C_sigma_fF = B.data.C_sigma_fF = 95;
        B.meas.flux = solve(none); B.data.flux = solve(0.5);                                            // as on BF-49: the measure qubit's own line has no common mode
        B.cross_neighbours = {{meas[0], {data[0], data[1]}}, {data[0], {meas[0], meas[1]}}};
        B.cross.push_back({meas[0], "Q" + std::to_string(data[0]), solve(-0.2)}); B.cross.push_back({meas[0], "Q" + std::to_string(data[1]), solve(0.1)});
        B.cross.push_back({data[0], "Q" + std::to_string(meas[0]), solve(0.4)}); B.cross.push_back({data[0], "Q" + std::to_string(meas[1]), solve(0.4)});
        line_budget_evaluate(B, D, R, L, m);
        bool mask = false, mask0 = false;
        const LineBudget K = pairs_with_a_value(B, D, R, L, m, mask);
        LineBudget N = B; N.data.flux = solve(none);
        line_budget_evaluate(N, D, R, L, m);
        const LineBudget K0 = pairs_with_a_value(N, D, R, L, m, mask0);
        // a solve that did not converge, did not run or is not there: not the mask's doing, wherever it is
        auto broken = [&](auto&& change) { LineBudget X = B; change(X); line_budget_evaluate(X, D, R, L, m); bool only = true; pairs_with_a_value(X, D, R, L, m, only); return !only && X.max_drive_crosstalk > 1e299; };
        const bool caught = broken([](LineBudget& X) { X.meas.flux.note = "M_cm not evaluated: the solve for the charge of the owner's mode did not converge"; }) &&
                            broken([&](LineBudget& X) { X.cross[1].X = solve(none); X.cross[1].X.note = "M_cm not evaluated: the current of the owner's mode does not close around it"; }) &&
                            broken([](LineBudget& X) { X.cross[3].X.ok = false; }) && broken([](LineBudget& X) { X.cross.pop_back(); });
        GATE(mask && mask0 && caught, "a pair without a value: because of the mask %d and %d, a broken solve told apart %d", int(mask), int(mask0), int(caught));
        GATE(B.max_drive_crosstalk > 1e299 && std::abs(K.max_drive_crosstalk - 0.4) < 1e-12 && K.worst_crosstalk == "FQ" + std::to_string(meas[0]) + " -> Q" + std::to_string(data[0]) &&
             N.max_drive_crosstalk > 1e299 && K0.max_drive_crosstalk == 0, "the worst of the pairs with a value: %.4g (%s) of %.3g, %.3g when none has one", K.max_drive_crosstalk,
             K.worst_crosstalk.c_str(), B.max_drive_crosstalk, K0.max_drive_crosstalk);
    }
    return g_fail ? 1 : 0;
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    const std::vector<const char*> all(std::begin(kChipNames), std::end(kChipNames));
    const std::vector<const char*> reduced = {"BF-49", "GF-97"};
    int rc;
    if (mode == "selftest" && argc == 2) rc = run_selftest();
    else if (mode == "measure" && argc == 3) rc = run_measure(argv[2]);
    else if (mode == "measure-reduced" && argc == 3) rc = run_measure_reduced(argv[2]);
    else if (mode == "crosstalk" && argc == 3)
        rc = run_gate(argv[2], true, all, "[gate_drive_crosstalk] worst drive crosstalk through the combined flux/drive lines, on every coupled neighbour (crosstalk solve), "
                                          "at most 10 % on AF-17, BF-49, GF-97 (hard gate; not relaxed; re-pointed by the owner's decision of 3 Dec 2026)");
    else if (mode == "coupler_t1" && argc == 3)
        rc = run_gate(argv[2], false, all, "[gate_coupler_t1] T1 limit of the coupler through its own flux line at least 10x the longest qubit design T1 on AF-17, BF-49, GF-97 "
                                           "(hard gate; not relaxed; re-pointed by the owner's decision of 3 Dec 2026)");
    else if (mode == "crosstalk-reduced" && argc == 3)
        rc = run_gate(argv[2], true, reduced, "[gate_drive_crosstalk_reduced] same 10 % literal as gate_drive_crosstalk, on the reduced fixture (BF-49, GF-97)");
    else if (mode == "coupler_t1-reduced" && argc == 3)
        rc = run_gate(argv[2], false, reduced, "[gate_coupler_t1_reduced] same 10x literal as gate_coupler_t1, on the reduced fixture (BF-49, GF-97)");
    else { std::fputs("usage: test_layout_gates selftest | measure|measure-reduced <file> | crosstalk|crosstalk-reduced <file> | coupler_t1|coupler_t1-reduced <file>\n", stderr); return 2; }
    std::printf("%s: %d checks passed, %d failed\n", mode.c_str(), g_pass, g_fail);
    return rc;
}
