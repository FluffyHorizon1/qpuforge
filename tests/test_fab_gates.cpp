// Fabrication gates (include/qpuforge/fab_gates.hpp): the LVS plane-ground rule, the strap load / inductance gate and the
// flux-reach gate, with the three mutants of the review that each must be caught.
//
//   fab_gates_mutants   synthetic layouts: a clean reference passes every gate; the mutants (shared strap, too-far flux
//                       short, SQUID landed on the XY pad, and on a shorted flux line) are each caught by their gate.
//                       A normal test: it must pass.
//   gate_lvs_plane      LVS plane-ground rule on the committed AF-17 v1.1 mask (hard)
//   gate_strap_load     strap load / inductance gate on the committed AF-17 v1.1 mask (hard)
//   gate_flux_reach     flux-reach gate on the committed AF-17 v1.1 mask (hard)
//   fab_gates_measure   the same numbers on AF-17, printed; passes unless the measurement cannot be made
//
// A violation prints "FAIL " and the program exits 1. An AF-17 gate that has fully run (after its AF-17 count asserts)
// and found a violation also prints "GATE_VIOLATION <gate> AF-17 <value>". The committed mask fails these gates by
// design, so CMakeLists.txt registers them with PASS_REGULAR_EXPRESSION "GATE_VIOLATION" (no WILL_FAIL: a crash or an
// early exit prints no such line and fails): TEMPORARY hard gates pending the scs-bot/fab-readiness geometry, not
// relaxed gates. When that geometry lands, drop the regex and the expected_fail label so the gate is a normal exit-0 test.
//
// Run:  test_fab_gates mutants | lvs | strap | flux | measure
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include "qpuforge/fab_gates.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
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

// flux-solve mesh for the gates (the one line_budget's callers use for the chip windows)
static const MeshOptions kFluxMesh{3.0, 50.0, 2.0};

namespace {
void finish(ChipLayout& L) {
    std::vector<Rect> metal; for (const auto& [n, rs] : L.islands) metal.insert(metal.end(), rs.begin(), rs.end());
    L.etch = detail::etch_of(L.holes, metal);
    analyze_connectivity(L);
}

// Reference cell: Q1 (a square island) in its cut-out with its SQUID landing on the plane below it, a flux line FQ1
// from a bump, shorted to the plane `short_y` (below the cut-out at y = 220), and an open XY line XY1 from its own bump.
// `loop_x`: the SQUID's x (the flux line runs at x = 300). 320, 20 um from the line's axis: under the corrected flux
// model (docs/design/mask-connectivity.md) the reference needs 1.39 mA for Phi0/2; at 340 it needed 2.39 mA.
struct Cell { double short_y{212}, loop_x{320}; };
ChipLayout reference(const Cell& c = {}) {
    ChipLayout L; L.outline = {0, 0, 700, 600};
    std::vector<Rect> fm, fh, xm, xh;
    detail::cpw_path({{300, 80}, {300, c.short_y}}, 10, 6, fm, fh, true);
    fm.push_back(rect_c(300, 60, 36, 36)); fh.push_back(rect_c(300, 60, 52, 52));
    detail::cpw_path({{560, 80}, {560, 150}}, 10, 6, xm, xh, false);
    xm.push_back(rect_c(560, 60, 36, 36)); xh.push_back(rect_c(560, 60, 52, 52));
    L.islands = {{"Q1", {{250, 250, 350, 350}}}, {"FQ1", fm}, {"XY1", xm}};
    L.holes = {{220, 220, 380, 380}};
    L.holes.insert(L.holes.end(), fh.begin(), fh.end()); L.holes.insert(L.holes.end(), xh.begin(), xh.end());
    L.jj = {{c.loop_x - 10, 220, c.loop_x + 10, 250}}; L.jj_owner = {0};
    L.bumps = {rect_c(300, 60, 30, 30), rect_c(560, 60, 30, 30)}; L.bump_island = {1, 2};
    finish(L);
    return L;
}

// Pocket cell: two coupler islands, each with its SQUID landing on an enclosed pocket of ground; the pocket reaches the
// plane only through ground straps. `second`: the second coupler is present; `straps`: 1 or 2 straps; `long_strap`: the
// strap spans 160 um instead of 30 um.
ChipLayout pocket(bool second, int straps, bool long_strap = false) {
    ChipLayout L; L.outline = {0, 0, 500, 400};
    L.islands = {{"C2-3", {{214, 190, 226, 210}}}};
    if (second) L.islands.push_back({"C3-4", {{284, 190, 296, 210}}});
    // etch ring around the pocket {240, 180, 280, 220}
    L.holes = {{210, 160, 300, 180}, {210, 220, 300, 240}, {210, 180, 240, 220}, {280, 180, 300, 220}};
    L.jj = {{226, 198, 240, 202}}; L.jj_owner = {0};
    if (second) { L.jj.push_back({280, 198, 284, 202}); L.jj_owner.push_back(1); }
    if (long_strap) {                                  // a long bridge: pocket -> plane far below, across a long slot
        L.holes.push_back({245, 30, 255, 160});
        L.straps.push_back({{250 - 5, 20, 250 + 5, 190}, rect_c(250, 185, 10, 10), rect_c(250, 25, 10, 10), 0, 0});
    } else {
        L.straps.push_back({{245, 150, 255, 190}, rect_c(250, 185, 10, 10), rect_c(250, 155, 10, 10), 0, 0});
    }
    if (straps > 1) L.straps.push_back({{265, 150, 275, 190}, rect_c(270, 185, 10, 10), rect_c(270, 155, 10, 10), 0, 0});
    finish(L);
    return L;
}

void print(const char* name, const FabGates& G) {
    std::printf("  %s:\n    ", name);
    for (char ch : fab_gates_summary(G)) { std::putchar(ch); if (ch == '\n') std::fputs("    ", stdout); }
    std::putchar('\n');
    for (const auto& s : G.lvs_offenders) std::printf("      lvs: %s\n", s.c_str());
    for (const auto& s : G.strap_offenders) std::printf("      strap: %s\n", s.c_str());
}

bool load_af17(ChipLayout& L) {
    const std::string path = std::string(QPUFORGE_SOURCE_DIR) + "/designs/alpha1-v11/layout_cells.json";
    std::ifstream f(path);
    GATE(bool(f), "cannot open %s", path.c_str());
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    L = assemble_chip(alpha1_v11(3), cells_from_json(Json::parse(ss.str())));
    GATE(L.conn.junctions > 0 && L.conn.qubit_squids == 17 && L.conn.flux_lines == 17 && !L.straps.empty(),
         "AF-17: %d junctions, %d qubit SQUIDs, %d flux lines, %zu straps: the gate would be vacuous (names or assembly changed?)",
         L.conn.junctions, L.conn.qubit_squids, L.conn.flux_lines, L.straps.size());
    return true;
}
}  // namespace

static int run_mutants() {
    std::puts("[fab_gates_mutants] LVS plane-ground, strap load / inductance and flux-reach gates on synthetic layouts and their mutants");
    // formulas
    const double l100 = grover_bar_pH(100, 10, 0.5);
    GATE(std::abs(l100 - 0.2 * 100 * (std::log(200 / 10.5) + 0.5 + 0.2235 * 10.5 / 100)) < 1e-12 && l100 > 60 && l100 < 80, "Grover bar 100 x 10 x 0.5 um: %.2f pH", l100);
    GATE(grover_bar_pH(200, 10) > 2 * l100 && grover_bar_pH(100, 20) < l100 && grover_bar_pH(0, 10) == 0, "Grover bar scaling");
    const detail::Strap sv{{245, 150, 255, 190}, rect_c(250, 185, 10, 10), rect_c(250, 155, 10, 10), 0, 0};
    GATE(std::abs(strap_length_um(sv) - 30) < 1e-12 && std::abs(strap_width_um(sv) - 10) < 1e-12, "strap 30 x 10 um measured %.1f x %.1f um", strap_length_um(sv), strap_width_um(sv));

    // the reference passes every gate
    const ChipLayout R = reference();
    const FabGates Gr = fab_gates(R, &kFluxMesh);
    print("reference", Gr);
    GATE(R.conn.nets_clean() && Gr.lvs_ok() && Gr.strap_ok() && Gr.flux_ok() && Gr.flux_qubits == 1 && Gr.qubit_squids == 1 && Gr.flux_lines == 1,
         "reference cell: nets %d, LVS %d, strap %d, flux %d (I(Phi0/2) %.3g mA)", int(R.conn.nets_clean()), int(Gr.lvs_ok()), int(Gr.strap_ok()), int(Gr.flux_ok()), Gr.max_I_half_mA);

    // mutant 1, shared strap: two coupler SQUIDs return through one strap into an enclosed pocket
    {
        const FabGates G1 = fab_gates(pocket(false, 1)), G2 = fab_gates(pocket(true, 1)), G2b = fab_gates(pocket(true, 2)), Gl = fab_gates(pocket(false, 1, true));
        print("one coupler SQUID behind one short strap", G1);
        print("mutant: shared strap (two coupler SQUIDs, one strap)", G2);
        print("one coupler SQUID behind one long strap", Gl);
        GATE(G1.max_returns_per_strap == 1 && G1.max_path_pH > 5 && G1.max_path_pH < kMaxReturnStrap_pH && G1.strap_ok() && !G1.lvs_ok() && G1.coupler_squids_on_plane == 0,
             "one return on one short strap: returns %d, %.1f pH, strap gate %d, LVS %d (coupler SQUID behind a strap)", G1.max_returns_per_strap, G1.max_path_pH, int(G1.strap_ok()), int(G1.lvs_ok()));
        GATE(G2.max_returns_per_strap == 2 && G2.shared_straps == 1 && !G2.strap_ok() && !G2.strap_offenders.empty(),
             "shared strap not caught: returns %d, shared %d, strap gate %d", G2.max_returns_per_strap, G2.shared_straps, int(G2.strap_ok()));
        GATE(!G2b.strap_ok() && G2b.max_returns_per_strap == 2, "a second strap in parallel does not split the returns: both circuits still share the pocket's bridge (returns %d)", G2b.max_returns_per_strap);
        GATE(Gl.max_returns_per_strap == 1 && Gl.max_path_pH > kMaxReturnStrap_pH && !Gl.strap_ok(), "long strap: %.1f pH, strap gate %d", Gl.max_path_pH, int(Gl.strap_ok()));
    }
    // mutant 2, too-far flux: the flux line shorted 80 um further from the SQUID
    {
        const ChipLayout M = reference({140, 320});
        const FabGates G = fab_gates(M, &kFluxMesh);
        print("mutant: flux short too far from the SQUID", G);
        GATE(M.conn.nets_clean() && G.lvs_ok() && G.strap_ok(), "too-far flux mutant: nets %d, LVS %d, strap %d (it must differ from the reference only in flux reach)",
             int(M.conn.nets_clean()), int(G.lvs_ok()), int(G.strap_ok()));
        GATE(!G.flux_ok() && G.flux_too_far == 1 && G.max_I_half_mA > kMaxHalfFluxQuantum_mA && G.max_I_half_mA > 2 * Gr.max_I_half_mA,
             "too-far flux not caught: I(Phi0/2) %.3g mA (reference %.3g mA, limit %.1f mA)", G.max_I_half_mA, Gr.max_I_half_mA, kMaxHalfFluxQuantum_mA);
    }
    // mutant 3, SQUID on the XY pad: Q1's junction region lands on the XY line (brought into the cut-out) instead of the plane
    {
        ChipLayout M = reference();
        std::vector<Rect> xm, xh;
        detail::cpw_path({{620, 300}, {365, 300}}, 10, 6, xm, xh, false);
        xm.push_back(rect_c(640, 300, 36, 36)); xh.push_back(rect_c(640, 300, 52, 52));
        M.islands[2].second = xm;
        M.holes = {{220, 220, 380, 380}};
        { std::vector<Rect> fm, fh; detail::cpw_path({{300, 80}, {300, 212}}, 10, 6, fm, fh, true); fh.push_back(rect_c(300, 60, 52, 52)); M.holes.insert(M.holes.end(), fh.begin(), fh.end()); }
        M.holes.insert(M.holes.end(), xh.begin(), xh.end());
        M.bumps[1] = rect_c(640, 300, 30, 30);
        M.jj = {{350, 297, 365, 303}};
        finish(M);
        const FabGates G = fab_gates(M);
        print("mutant: SQUID on the XY pad", G);
        GATE(!G.lvs_ok() && G.junctions_on_lines == 1 && G.junctions_landed == 0, "SQUID on the XY pad not caught: touching another island %d, landed %d/%d", G.junctions_on_lines,
             G.junctions_landed, G.junctions);
        // ... and on the shorted flux line: the component analysis sees plane metal (a shorted line is in the plane's
        // component), only the geometric rule sees the line
        ChipLayout F = reference();
        F.jj = {{296, 205, 304, 250}};
        finish(F);
        const FabGates Gf = fab_gates(F);
        print("mutant: SQUID on the shorted flux line", Gf);
        GATE(F.conn.nets_clean() && F.conn.junctions_landed == 1 && Gf.junctions_on_lines == 1 && !Gf.lvs_ok(),
             "SQUID on the flux line: nets %d, landed %d, touching another island %d, LVS %d", int(F.conn.nets_clean()), F.conn.junctions_landed, Gf.junctions_on_lines, int(Gf.lvs_ok()));
    }
    return g_fail ? 1 : 0;
}

static int run_chip(const std::string& gate) {
    std::printf("[gate_%s] %s on the committed AF-17 v1.1 mask (hard gate)\n", gate.c_str(),
                gate == "lvs" ? "LVS plane-ground rule" : gate == "strap" ? "strap load / inductance gate" : "flux-reach gate");
    ChipLayout L; if (!load_af17(L)) return 1;
    const int setup_failures = g_fail;                 // the AF-17 count asserts above: no GATE_VIOLATION after any of them fails
    const FabGates G = fab_gates(L, gate == "flux" ? &kFluxMesh : nullptr);
    print("AF-17", G);
    // A gate that has fully run and found a violation prints "GATE_VIOLATION <gate> <chip> <value>": CTest requires that
    // line (PASS_REGULAR_EXPRESSION) while the gate is an expected failure, so a crash or an early exit cannot pass.
    bool ok = true; char value[96] = "";
    if (gate == "lvs") {
        ok = G.lvs_ok();
        GATE(ok, "AF-17: LVS plane-ground rule violated (%zu offenders listed)", G.lvs_offenders.size());
        std::snprintf(value, sizeof value, "%d/%d-qubit-SQUIDs-on-plane,%d/%d-coupler,%d/%d-flux-shorts,%d-junctions-on-lines", G.qubit_squids_on_plane, G.qubit_squids,
                      G.coupler_squids_on_plane, G.coupler_squids, G.flux_shorts_on_plane, G.flux_lines, G.junctions_on_lines);
    } else if (gate == "strap") {
        ok = G.strap_ok();
        GATE(ok, "AF-17: strap gate violated: max returns per strap %d (limit %d), %.1f pH in %s (limit %.0f pH)", G.max_returns_per_strap,
             kMaxReturnsPerStrap, G.max_path_pH, G.worst_path.c_str(), kMaxReturnStrap_pH);
        std::snprintf(value, sizeof value, "%.0fpH,%d-returns-per-strap", G.max_path_pH, G.max_returns_per_strap);
    } else {
        ok = G.flux_ok();
        GATE(ok, "AF-17: %d of %d flux lines need more than %.1f mA for Phi0/2 (largest %s mA, %s)", G.flux_too_far, G.flux_qubits,
             kMaxHalfFluxQuantum_mA, fmt_mA(G.max_I_half_mA).c_str(), G.worst_flux.c_str());
        const std::string I = fmt_mA(G.max_I_half_mA);
        std::snprintf(value, sizeof value, "%s%s,%d/%d-lines-too-far", I.c_str(), I == "inf" ? "" : "mA", G.flux_too_far, G.flux_qubits);
    }
    const std::string name = gate == "lvs" ? "lvs_plane" : gate == "strap" ? "strap_load" : "flux_reach";
    if (!ok && setup_failures == 0) std::printf("GATE_VIOLATION %s AF-17 %s\n", name.c_str(), value);
    return g_fail ? 1 : 0;
}

static int run_measure() {
    std::puts("[fab_gates_measure] LVS plane-ground and strap gate numbers on the committed AF-17 v1.1 mask (report only)");
    ChipLayout L; if (!load_af17(L)) return 1;
    print("AF-17", fab_gates(L));
    return g_fail ? 1 : 0;
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    int rc;
    if (mode == "mutants" && argc == 2) rc = run_mutants();
    else if ((mode == "lvs" || mode == "strap" || mode == "flux") && argc == 2) rc = run_chip(mode);
    else if (mode == "measure" && argc == 2) rc = run_measure();
    else { std::fputs("usage: test_fab_gates mutants | lvs | strap | flux | measure\n", stderr); return 2; }
    std::printf("%s: %d checks passed, %d failed\n", mode.c_str(), g_pass, g_fail);
    return rc;
}
