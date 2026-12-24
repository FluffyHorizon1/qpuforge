// Fabrication gates on an assembled mask (ChipLayout): the LVS plane-ground rule, the strap load / inductance gate and
// the flux-reach gate. They read the measurements of layout.hpp (analyze_connectivity: ConnectivityReport, the ground
// reference of every SQUID and shorted line end, the returns per strap; flux_coupling) and decide pass / fail.
//
// Not in qpuforge.hpp; include it with layout.hpp. These gates are HARD: nothing here is relaxed to make a mask pass.
// The masks committed on main (AF-17 v1.1) fail the LVS and strap gates by design (the shared ground bridge of the
// review, docs/design/mask-connectivity.md) until the corrected geometry of scs-bot/fab-readiness lands; the CTest
// entries that run them on AF-17 are registered as expected failures (PASS_REGULAR_EXPRESSION "GATE_VIOLATION") until then (see CMakeLists.txt, tests/test_fab_gates.cpp).
#pragma once
#include "qpuforge/layout.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace qpuforge::layout {

// Strap load: no ground strap (modelled airbridge) carries the return of more than one circuit (SQUID ground or shorted
// line end). A strap shared by two returns is the "shared ground bridge" finding: the qubit plasma current and the flux
// line's 50-ohm return through one inductance.
inline constexpr int kMaxReturnsPerStrap = 1;
// Strap inductance: the series strap inductance in any circuit's return path at most kMaxReturnStrap_pH = 30 pH:
// Finnian's decision, 29 Nov 2026 (about 0.3 % of a 9 nH junction inductance, the size of a single short bridge,
// ~50 um x 10 um).
inline constexpr double kMaxReturnStrap_pH = 30.0;
// Strap metal thickness for the inductance estimate. ASSUMPTION: 0.5 um, a typical airbridge film; not modelled in GDS.
inline constexpr double kStrapThickness_um = 0.5;

// Self inductance of a straight rectangular bar (Grover's approximation, return path far away):
// L = 0.2 l [ln(2 l / (w + t)) + 0.5 + 0.2235 (w + t) / l] pH, l, w, t in um (0.2 pH/um = 2 nH/cm).
inline double grover_bar_pH(double l_um, double w_um, double t_um = kStrapThickness_um) {
    if (l_um <= 0 || w_um + t_um <= 0) return 0;
    const double s = w_um + t_um;
    return 0.2 * l_um * (std::log(2 * l_um / s) + 0.5 + 0.2235 * s / l_um);
}
// A strap's length (foot centre to foot centre) and width (the span across that direction).
inline double strap_length_um(const detail::Strap& s) { return std::hypot(s.foot_b.cx() - s.foot_a.cx(), s.foot_b.cy() - s.foot_a.cy()); }
inline double strap_width_um(const detail::Strap& s) {
    return std::abs(s.foot_b.cx() - s.foot_a.cx()) >= std::abs(s.foot_b.cy() - s.foot_a.cy()) ? s.span.h() : s.span.w();
}
inline double strap_inductance_pH(const detail::Strap& s) { return grover_bar_pH(strap_length_um(s), strap_width_um(s)); }

struct FabGates {
    // LVS plane-ground rule
    int junctions{0}, junctions_landed{0}, junction_owner_errors{0};
    int junctions_on_lines{0};                    // junction regions that touch metal of an island other than their owner
    int qubit_squids{0}, qubit_squids_on_plane{0}, coupler_squids{0}, coupler_squids_on_plane{0};
    int flux_lines{0}, flux_shorts_on_plane{0}, flux_returns_continuous{0};
    std::vector<std::string> lvs_offenders;       // first offenders, for the report
    // strap load / inductance
    int straps{0}, shared_straps{0}, max_returns_per_strap{0};
    double max_strap_pH{0}, max_path_pH{0};       // largest single strap; largest series strap inductance in a return path
    int unreachable_grounds{0};                   // SQUID grounds / shorted line ends with no path to plane metal
    std::string worst_path;
    std::vector<std::string> strap_offenders;
    // flux reach (optional: needs a field solve per qubit)
    bool flux_evaluated{false};
    int flux_qubits{0}, flux_too_far{0};
    double max_I_half_mA{0};
    std::string worst_flux, flux_note;

    // coupler SQUIDs must sit on plane metal like qubit SQUIDs: Finnian's decision, 29 Nov 2026
    bool lvs_ok() const {
        return junctions_landed == junctions && junction_owner_errors == 0 && junctions_on_lines == 0 && qubit_squids_on_plane == qubit_squids &&
               coupler_squids_on_plane == coupler_squids && flux_shorts_on_plane == flux_lines && flux_returns_continuous == flux_lines;
    }
    bool strap_ok() const { return max_returns_per_strap <= kMaxReturnsPerStrap && max_path_pH <= kMaxReturnStrap_pH && unreachable_grounds == 0; }
    bool flux_ok() const { return flux_evaluated && flux_qubits > 0 && flux_too_far == 0 && max_I_half_mA <= kMaxHalfFluxQuantum_mA; }
};

namespace detail {
inline bool rect_overlap(const Rect& a, const Rect& b) { return std::min(a.x1, b.x1) - std::max(a.x0, b.x0) > 1e-9 && std::min(a.y1, b.y1) - std::max(a.y0, b.y0) > 1e-9; }
inline void note_first(std::vector<std::string>& v, const std::string& s) { if (v.size() < 8) v.push_back(s); }
}

// LVS and strap gates from the connectivity analysis already in L (assemble_chip / analyze_connectivity). With
// flux_mo, also the flux-reach gate: every qubit with a flux line FQ<id> needs at most kMaxHalfFluxQuantum_mA for half a
// flux quantum in its SQUID loop (flux_coupling, a field solve per qubit).
inline FabGates fab_gates(const ChipLayout& L, const MeshOptions* flux_mo = nullptr) {
    FabGates G;
    const auto& C = L.conn;
    G.junctions = C.junctions; G.junctions_landed = C.junctions_landed; G.junction_owner_errors = C.junction_owner_errors;
    G.qubit_squids = C.qubit_squids; G.qubit_squids_on_plane = C.qubit_squids_on_plane;
    G.coupler_squids = C.coupler_squids; G.coupler_squids_on_plane = C.coupler_squids_on_plane;
    G.flux_lines = C.flux_lines; G.flux_shorts_on_plane = C.qubit_flux_on_plane; G.flux_returns_continuous = C.flux_returns_continuous;
    // a junction region touching another island's metal: its ground side is (part of) that island, not the plane,
    // whatever the component analysis says (a shorted line is in the plane's component)
    for (std::size_t k = 0; k < L.jj.size(); ++k) {
        const int o = k < L.jj_owner.size() ? L.jj_owner[k] : -1;
        for (std::size_t i = 0; i < L.islands.size(); ++i) {
            if (int(i) == o) continue;
            bool hit = false;
            for (const auto& r : L.islands[i].second) if (detail::rect_overlap(r, L.jj[k].grow(0.5))) { hit = true; break; }
            if (hit) {
                G.junctions_on_lines++;
                detail::note_first(G.lvs_offenders, "junction of " + (o >= 0 && o < int(L.islands.size()) ? L.islands[std::size_t(o)].first : std::string("?")) +
                                                        " touches " + L.islands[i].first);
                break;
            }
        }
    }
    for (const auto& g : L.grounds) {
        const bool squid_or_flux = g.name.rfind("SQ", 0) == 0 || g.name.rfind("SC", 0) == 0 || g.name.rfind("FQ", 0) == 0;
        if (squid_or_flux && !g.on_plane)
            detail::note_first(G.lvs_offenders, g.name + (g.straps > 0 ? " ground behind " + std::to_string(g.straps) + " strap(s)" : std::string(" ground side not on ground metal")));
    }
    if (G.junctions_landed != G.junctions) detail::note_first(G.lvs_offenders, std::to_string(G.junctions - G.junctions_landed) + " junction(s) not landed island-to-plane");
    // straps
    G.straps = int(L.straps.size());
    double w_min = 1e300;
    for (const auto& s : L.straps) { G.max_strap_pH = std::max(G.max_strap_pH, strap_inductance_pH(s)); w_min = std::min(w_min, strap_width_um(s)); }
    for (std::size_t s = 0; s < L.strap_returns.size(); ++s) {
        G.max_returns_per_strap = std::max(G.max_returns_per_strap, L.strap_returns[s]);
        if (L.strap_returns[s] > kMaxReturnsPerStrap) {
            G.shared_straps++;
            char b[160]; std::snprintf(b, sizeof b, "strap %zu carries %d returns", s, L.strap_returns[s]);
            detail::note_first(G.strap_offenders, b);
        }
    }
    // series strap inductance of a return path: n straps of the path's mean length, at the narrowest strap width
    // (analyze_connectivity keeps the path's strap count and summed span, not the straps themselves)
    for (const auto& g : L.grounds) {
        if (g.comp >= 0 && g.straps < 0) { G.unreachable_grounds++; detail::note_first(G.strap_offenders, g.name + " has no path to plane metal"); continue; }
        if (g.straps <= 0 || w_min > 1e299) continue;
        const double l = g.span_um / g.straps, pH = g.straps * grover_bar_pH(l, w_min);
        if (pH > G.max_path_pH) { G.max_path_pH = pH; G.worst_path = g.name; }
        if (pH > kMaxReturnStrap_pH) {
            char b[160]; std::snprintf(b, sizeof b, "%s returns through %d strap(s), %.0f um, ~%.0f pH", g.name.c_str(), g.straps, g.span_um, pH);
            detail::note_first(G.strap_offenders, b);
        }
    }
    if (flux_mo) {
        G.flux_evaluated = true;
        for (const auto& [n, rs] : L.islands) {
            if (n.rfind("FQ", 0) != 0) continue;
            int id = -1;
            try { id = std::stoi(n.substr(2)); } catch (...) { continue; }
            const FluxCoupling F = flux_coupling(L, id, *flux_mo, 150, 0, false);      // the flux in the loop only
            G.flux_qubits++;
            if (!F.ok) { G.flux_too_far++; G.flux_note = n + ": " + F.note; if (G.worst_flux.empty()) G.worst_flux = n; G.max_I_half_mA = std::max(G.max_I_half_mA, 1e300); continue; }
            if (F.I_half_mA > G.max_I_half_mA) { G.max_I_half_mA = F.I_half_mA; G.worst_flux = "Q" + std::to_string(id); }
            if (F.I_half_mA > kMaxHalfFluxQuantum_mA) G.flux_too_far++;
        }
    }
    return G;
}

// a current for the report: "inf" when no current reaches the loop (flux_coupling's 1e300 sentinel)
inline std::string fmt_mA(double mA) {
    if (!(mA < 1e299)) return "inf";
    char b[32]; std::snprintf(b, sizeof b, "%.3g", mA); return b;
}
inline std::string fab_gates_summary(const FabGates& G) {
    char b[1024];
    std::snprintf(b, sizeof b,
                  "LVS plane-ground %s: junctions landed %d/%d, owner errors %d, touching another island %d; qubit SQUIDs on plane metal %d/%d, "
                  "coupler SQUIDs %d/%d; flux shorts on plane metal %d/%d, returns continuous %d/%d\n"
                  "strap gate %s: %d straps, max returns per strap %d (limit %d, %d shared), largest strap %.1f pH, largest series strap "
                  "inductance in a return %.1f pH (%s; limit %.0f pH), unreachable grounds %d",
                  G.lvs_ok() ? "PASS" : "FAIL", G.junctions_landed, G.junctions, G.junction_owner_errors, G.junctions_on_lines, G.qubit_squids_on_plane,
                  G.qubit_squids, G.coupler_squids_on_plane, G.coupler_squids, G.flux_shorts_on_plane, G.flux_lines, G.flux_returns_continuous, G.flux_lines,
                  G.strap_ok() ? "PASS" : "FAIL", G.straps, G.max_returns_per_strap, kMaxReturnsPerStrap, G.shared_straps, G.max_strap_pH, G.max_path_pH,
                  G.worst_path.empty() ? "-" : G.worst_path.c_str(), kMaxReturnStrap_pH, G.unreachable_grounds);
    std::string s = b;
    if (G.flux_evaluated) {
        std::snprintf(b, sizeof b, "\nflux-reach gate %s: %d flux lines, %d above %.1f mA for Phi0/2, largest %s mA (%s)%s%s", G.flux_ok() ? "PASS" : "FAIL",
                      G.flux_qubits, G.flux_too_far, kMaxHalfFluxQuantum_mA, fmt_mA(G.max_I_half_mA).c_str(), G.worst_flux.empty() ? "-" : G.worst_flux.c_str(),
                      G.flux_note.empty() ? "" : "; ", G.flux_note.c_str());
        s += b;
    }
    return s;
}

inline Json fab_gates_json(const FabGates& G) {
    Json j = Json::object();
    j.set("lvs_ok", G.lvs_ok()); j.set("strap_ok", G.strap_ok());
    j.set("junctions", G.junctions); j.set("junctions_landed", G.junctions_landed); j.set("junction_owner_errors", G.junction_owner_errors);
    j.set("junctions_on_lines", G.junctions_on_lines);
    j.set("qubit_squids", G.qubit_squids); j.set("qubit_squids_on_plane", G.qubit_squids_on_plane);
    j.set("coupler_squids", G.coupler_squids); j.set("coupler_squids_on_plane", G.coupler_squids_on_plane);
    j.set("flux_lines", G.flux_lines); j.set("flux_shorts_on_plane", G.flux_shorts_on_plane); j.set("flux_returns_continuous", G.flux_returns_continuous);
    j.set("straps", G.straps); j.set("max_returns_per_strap", G.max_returns_per_strap); j.set("shared_straps", G.shared_straps);
    j.set("max_strap_pH", G.max_strap_pH); j.set("max_path_pH", G.max_path_pH); j.set("unreachable_grounds", G.unreachable_grounds);
    j.set("limit_returns_per_strap", kMaxReturnsPerStrap); j.set("limit_path_pH", kMaxReturnStrap_pH);
    if (G.flux_evaluated) {
        j.set("flux_ok", G.flux_ok()); j.set("flux_qubits", G.flux_qubits); j.set("flux_too_far", G.flux_too_far);
        j.set("max_I_half_mA", G.max_I_half_mA); j.set("limit_I_half_mA", kMaxHalfFluxQuantum_mA);
    }
    return j;
}

}  // namespace qpuforge::layout
