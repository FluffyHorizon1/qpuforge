// Hard fill-proof ground-strip gate (Finnian Bond, 2026-11-29).
//
//   gate_ground_strip   every ground strip between a drive line and a coupler or bus pad that the mask
//                       clean-up leaves is at least 4 um wide (fill-proof: measured on the final etch layer, after
//                       the ground-sliver fill), on AF-17, BF-49 and GF-97
//   gate_strip_measure  the same measurement, printed; this entry passes so the widths stay visible in CI
//
// What the gate reads: the drive line is the XY line on a chip that has XY lines, and otherwise the combined flux and
// drive line of each qubit (island FQ<n>: the qubits are driven through their flux lines and the masks have no XY
// lines). The owner decided on 3 Dec 2026 that the 4 um gate applies to the combined flux/drive line; the threshold
// and the 60 um search distance are unchanged. On all three masks no combined line comes within 60 um of a coupler or
// bus pad (nearest metal 87-89 um), so no ground strip there can be narrower than 4 um: the gate is met, and it prints
// the nearest distance. It is vacuous, and fails as a setup error, only when a chip has no drive line or no coupler /
// bus island at all.
//
// The 4 um threshold is a literal, on purpose: a test that read it from layout.hpp would follow someone who
// loosens DrcRules. The hard gate also fails if the library sliver threshold is looser than the literal.
// A violation prints "FAIL " and the program exits 1; when the gate check runs to completion and is violated, it
// also prints "GATE_VIOLATION <gate> <chip> <value>". With XY lines the committed masks failed this gate (narrowest
// strip 0 um) and it was registered as an expected failure (PASS_REGULAR_EXPRESSION "GATE_VIOLATION", label
// expected_fail). Re-pointed to the combined lines it passes on all three chips, so CMake registers it as a normal
// gate (FAIL_REGULAR_EXPRESSION "FAIL ", pass on exit 0).
//
// Run:  test_layout_strip strip [CHIP] | measure
// An optional CHIP (AF-17, BF-49 or GF-97) limits the hard gate to that chip. Sanitizer CI
// uses AF-17 only so the 4 um check still runs, without the cost of BF-49 and GF-97. The
// threshold is unchanged.
// Uses ChipLayout, assemble_chip and slivers_filled (on main from #45). Does not use #28's line_budget.
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include <algorithm>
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

static constexpr double kGateStripUm = 4.0;      // ground strip between a drive line and a coupler / bus pad
static constexpr double kStripSearchUm = 60.0;   // drive line and pad closer than this are checked

struct Chip { const char* name; ChipDesign D; const char* cells; };
static std::vector<Chip> chips() {
    return {{"AF-17", alpha1_v11(3), "designs/alpha1-v11/layout_cells.json"},
            {"BF-49", beta1(5), "designs/beta1/layout_cells.json"},
            {"GF-97", gamma1(7), "designs/beta1/layout_cells.json"}};   // the Gamma-1 chip reuses the Beta-1 cells
}
static bool load_cells(const Chip& c, CellSet& out) {
    std::ifstream f(std::string(QPUFORGE_SOURCE_DIR) + "/" + c.cells);
    GATE(bool(f), "%s: cannot open %s", c.name, c.cells);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    out = cells_from_json(Json::parse(ss.str()));
    return true;
}

namespace {
// uniform grid over rectangles (etch and island metal), for point-in-any queries
struct RectGrid {
    double x0{0}, y0{0}, cell{50}; int nx{1}, ny{1};
    std::vector<std::vector<int>> b; std::vector<Rect> rs;
    RectGrid(const Rect& outline, const std::vector<Rect>& rects) : x0(outline.x0), y0(outline.y0), rs(rects) {
        nx = std::max(1, int(std::ceil(outline.w() / cell))); ny = std::max(1, int(std::ceil(outline.h() / cell)));
        b.resize(std::size_t(nx) * std::size_t(ny));
        for (std::size_t i = 0; i < rs.size(); ++i) {
            const int a0 = clampx(rs[i].x0), a1 = clampx(rs[i].x1), c0 = clampy(rs[i].y0), c1 = clampy(rs[i].y1);
            for (int ix = a0; ix <= a1; ++ix) for (int iy = c0; iy <= c1; ++iy) b[std::size_t(ix) * std::size_t(ny) + std::size_t(iy)].push_back(int(i));
        }
    }
    int clampx(double x) const { return std::clamp(int((x - x0) / cell), 0, nx - 1); }
    int clampy(double y) const { return std::clamp(int((y - y0) / cell), 0, ny - 1); }
    bool contains(double x, double y) const {
        for (int i : b[std::size_t(clampx(x)) * std::size_t(ny) + std::size_t(clampy(y))]) {
            const Rect& r = rs[std::size_t(i)];
            if (x > r.x0 && x < r.x1 && y > r.y0 && y < r.y1) return true;
        }
        return false;
    }
};
// nearest points of two rectangles (inside the overlap of their projections, at its middle)
void nearest_points(const Rect& a, const Rect& b, double& px, double& py, double& qx, double& qy) {
    auto axis = [](double a0, double a1, double b0, double b1, double& p, double& q) {
        if (a1 <= b0) { p = a1; q = b0; } else if (b1 <= a0) { p = a0; q = b1; } else { p = q = 0.5 * (std::max(a0, b0) + std::min(a1, b1)); }
    };
    axis(a.x0, a.x1, b.x0, b.x1, px, qx); axis(a.y0, a.y1, b.y0, b.y1, py, qy);
}
bool is_xy(const std::string& n) { return n.rfind("XY", 0) == 0; }
bool is_flux_drive(const std::string& n) { return n.rfind("FQ", 0) == 0; }                          // combined flux/drive line
bool is_coupler_or_bus(const std::string& n) { return !n.empty() && (n[0] == 'C' || n[0] == 'B'); }   // not Q, R, FQ, FC, XY

struct StripResult {
    int pairs{0}, below{0}, drive_lines{0}, pads{0};      // pairs within kStripSearchUm; drive-line and coupler / bus islands on the chip
    double min_um{1e300}, nearest_um{1e300};              // narrowest strip of those pairs; nearest drive-line-to-pad metal of any pair
    std::string worst, nearest, drive; std::vector<std::string> first;
};
// For every drive line island and every coupler / bus island within kStripSearchUm: the ground metal that lies between
// them on the straight line joining their nearest points, in the final etch layer (assemble_chip's mask after the
// ground-sliver fill). A strip the fill removed, or never left, is 0 um. The drive lines are the XY lines if the layout
// has any, else the combined flux/drive lines (FQ).
StripResult measure_strips(const ChipLayout& L) {
    std::vector<Rect> blocked = L.etch;
    for (const auto& [n, rs] : L.islands) blocked.insert(blocked.end(), rs.begin(), rs.end());
    const RectGrid G(L.outline, blocked);
    StripResult R;
    bool has_xy = false;
    for (const auto& isl : L.islands) has_xy = has_xy || is_xy(isl.first);
    R.drive = has_xy ? "XY" : "FQ (combined flux/drive)";
    for (const auto& isl : L.islands) R.pads += is_coupler_or_bus(isl.first);
    for (const auto& [xn, xr] : L.islands) {
        if (has_xy ? !is_xy(xn) : !is_flux_drive(xn)) continue;
        ++R.drive_lines;
        for (const auto& [cn, cr] : L.islands) {
            if (!is_coupler_or_bus(cn)) continue;
            double best_d = 1e300, bpx = 0, bpy = 0, bqx = 0, bqy = 0;
            for (const auto& a : xr) for (const auto& b : cr) {
                double px, py, qx, qy; nearest_points(a, b, px, py, qx, qy);
                const double d = std::hypot(qx - px, qy - py);
                if (d < best_d) { best_d = d; bpx = px; bpy = py; bqx = qx; bqy = qy; }
            }
            if (best_d < R.nearest_um) { R.nearest_um = best_d; R.nearest = xn + " - " + cn; }
            if (best_d > kStripSearchUm) continue;
            const int n = std::max(1, int(std::ceil(best_d / 0.05)));
            int ground = 0;
            for (int i = 0; i < n; ++i) {
                const double t = (i + 0.5) / n;
                if (!G.contains(bpx + t * (bqx - bpx), bpy + t * (bqy - bpy))) ++ground;
            }
            const double strip = best_d * ground / n;
            ++R.pairs;
            if (strip < R.min_um) { R.min_um = strip; R.worst = xn + " - " + cn; }
            if (strip < kGateStripUm - 1e-9) {
                ++R.below;
                if (R.first.size() < 6) { char buf[160]; std::snprintf(buf, sizeof buf, "%s - %s: ground strip %.2f um over a %.2f um gap", xn.c_str(), cn.c_str(), strip, best_d); R.first.push_back(buf); }
            }
        }
    }
    return R;
}
}  // namespace

// the measurement itself, on a hand-made layout: a drive-line pad (XY, or FQ for the combined line) and a coupler pad 30 um
// apart, each in its cut-out, with a ground strip of `strip` um left between the cut-outs (0: the cut-outs merged, as
// after the ground-sliver fill)
static StripResult synthetic_strip(double strip, const char* line = "XY0") {
    ChipLayout L; L.outline = {0, 0, 200, 100};
    const double cut = 8, gap = 30;                                    // cut-out ring around a pad; pad-to-pad distance
    const Rect xy{40, 40, 60, 60}, cp{60 + gap, 40, 80 + gap, 60};
    L.islands.push_back({line, {xy}}); L.islands.push_back({"C0-1", {cp}});
    const double mid = 0.5 * (xy.x1 + cp.x0);
    const double e0 = mid - 0.5 * strip, e1 = mid + 0.5 * strip;       // ground between e0 and e1; etch either side
    const double y0 = 40 - cut, y1 = 60 + cut;
    if (strip <= 0) L.etch.push_back({xy.x1, y0, cp.x0, y1});
    else { L.etch.push_back({xy.x1, y0, e0, y1}); L.etch.push_back({e1, y0, cp.x0, y1}); }
    return measure_strips(L);
}
static void selftest_strip() {
    for (const char* line : {"XY0", "FQ0"})
        for (double w : {0.0, 2.0, 3.9, 4.0, 6.0, 10.0}) {
            const auto r = synthetic_strip(w, line);
            GATE(r.pairs == 1 && std::abs(r.min_um - w) < 0.06, "gate self-test (%s): a %.1f um strip measured as %.2f um (%d pairs)", line, w, r.min_um, r.pairs);
            GATE((r.below == 0) == (w >= kGateStripUm), "gate self-test (%s): a %.1f um strip must %s the %.1f um gate", line, w, w >= kGateStripUm ? "pass" : "fail", kGateStripUm);
        }
}

static void print_strip(const char* name, const StripResult& R, int slivers_filled) {
    std::printf("  %s: drive lines %s (%d, against %d coupler / bus islands); %d pairs within %.0f um, narrowest ground strip %.2f um (%s), %d below %.1f um; "
                "nearest drive-line-to-coupler/bus metal %.1f um (%s); %d sliver fills\n", name, R.drive.c_str(), R.drive_lines, R.pads, R.pairs, kStripSearchUm,
                R.pairs ? R.min_um : 0.0, R.pairs ? R.worst.c_str() : "-", R.below, kGateStripUm, R.nearest_um < 1e299 ? R.nearest_um : 0.0, R.nearest.c_str(), slivers_filled);
    if (R.drive_lines > 0 && R.pads > 0 && R.pairs == 0)
        std::printf("    no drive line comes within %.0f um of a coupler or bus pad: no ground strip there can be narrower than %.1f um\n", kStripSearchUm, kGateStripUm);
    for (const auto& line : R.first) std::printf("    %s\n", line.c_str());
}
// The gate is vacuous when the chip has no drive line or no coupler / bus island (renamed islands, a broken assembly):
// a setup failure. Drive lines that all keep further than kStripSearchUm from every coupler and bus pad are not: the
// combined flux/drive lines do on all three masks (nearest 87-89 um), and then no strip below 4 um can exist.
static bool vacuous(const StripResult& R) { return R.drive_lines == 0 || R.pads == 0; }

static int run_strip(const std::string& only) {
    std::puts("[gate_ground_strip] ground strip between each drive line (XY, or the combined flux/drive line FQ where there are no XY lines; owner's "
              "decision of 3 Dec 2026) and each coupler / bus pad within 60 um, final mask, at least 4 um");
    selftest_strip();
    GATE(DrcRules{}.etch_min_space_um >= kGateStripUm, "library ground-sliver threshold %.2f um is below the %.1f um gate", DrcRules{}.etch_min_space_um, kGateStripUm);
    std::vector<Chip> wanted;
    for (const auto& c : chips()) if (only.empty() || only == c.name) wanted.push_back(c);
    GATE(!wanted.empty(), "unknown chip '%s' (expected AF-17, BF-49 or GF-97)", only.c_str());
    if (wanted.empty()) return 1;   // no GATE_VIOLATION: this is a setup error
    struct ChipStrip { const char* name; StripResult R; int slivers_filled; bool loaded; };
    std::vector<ChipStrip> measured;
    for (const auto& c : wanted) {
        ChipStrip s{c.name, {}, 0, false};
        CellSet C; if (!load_cells(c, C)) { measured.push_back(s); continue; }
        const auto L = assemble_chip(c.D, C);
        s.R = measure_strips(L);
        s.slivers_filled = L.slivers_filled;
        s.loaded = true;
        measured.push_back(s);
        print_strip(c.name, s.R, s.slivers_filled);
        GATE(!vacuous(s.R), "%s: %d drive lines, %d coupler / bus islands: the gate would be vacuous (island names or assembly changed?)", c.name, s.R.drive_lines, s.R.pads);
    }
    // A crash or setup failure (self-test, looser library threshold, missing cells, vacuous chip) must not
    // print GATE_VIOLATION, or PASS_REGULAR_EXPRESSION would hide it.
    const bool setup_ok = (g_fail == 0);
    for (const auto& s : measured) {
        if (!s.loaded || s.R.pairs == 0) continue;
        const bool ok = (s.R.below == 0);
        GATE(ok, "%s: %d drive-line-to-coupler/bus ground strips narrower than %.1f um (narrowest %.2f um, %s); e.g. %s", s.name, s.R.below, kGateStripUm, s.R.min_um,
             s.R.worst.c_str(), s.R.first.empty() ? "-" : s.R.first.front().c_str());
        if (setup_ok && !ok)
            std::printf("GATE_VIOLATION ground_strip %s %.2f\n", s.name, s.R.min_um);
    }
    return g_fail ? 1 : 0;
}

// Report-only: print the same widths as the hard gate, and pass unless the measurement itself cannot be made
// (missing cell file, a broken ruler, or no drive line or no coupler / bus island). A strip below 4 um is reported, not
// failed, so the numbers stay visible in CI whatever the gate's state.
static int run_measure() {
    std::puts("[gate_strip_measure] fill-proof ground-strip widths on the final mask of AF-17, BF-49, GF-97 (report only)");
    selftest_strip();
    GATE(DrcRules{}.etch_min_space_um >= kGateStripUm, "library ground-sliver threshold %.2f um is below the %.1f um gate", DrcRules{}.etch_min_space_um, kGateStripUm);
    for (const auto& c : chips()) {
        CellSet C; if (!load_cells(c, C)) continue;
        const auto L = assemble_chip(c.D, C);
        const auto R = measure_strips(L);
        print_strip(c.name, R, L.slivers_filled);
        GATE(!vacuous(R), "%s: %d drive lines, %d coupler / bus islands: nothing to measure (island names or assembly changed?)", c.name, R.drive_lines, R.pads);
    }
    return g_fail ? 1 : 0;
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    const std::string only = argc > 2 ? argv[2] : "";
    int rc;
    if (mode == "strip" && (argc == 2 || argc == 3)) rc = run_strip(only);
    else if (mode == "measure" && argc == 2) rc = run_measure();
    else { std::fputs("usage: test_layout_strip strip [CHIP] | measure\n", stderr); return 2; }
    std::printf("%s: %d checks passed, %d failed\n", mode.c_str(), g_pass, g_fail);
    return rc;
}
