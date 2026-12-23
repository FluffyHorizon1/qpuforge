// AF-17 lever study (study only): the T1 limit of a coupler through its own flux line and through every combined
// flux/drive line (FQ) within 1.6 pitches, each with the common-mode and SQUID-loop amplitudes added (|M_cm| + bump term
// + d M / 2, d = kAssumedSquidAsymmetry), the rates of the lines summed.
// Needs layout.hpp with patches/01 and 02 applied (see README.md).
// usage: coupler_lines_t1 cells.json meas_slot_A meas_slot_B data_slot_A data_slot_B coupler_slot_short_side coupler...
//   coupler: "5-1", "6-8", ...; environment: DATA_NSLOT, MEAS_NSLOT, DATA_BUMPSIDE, MEAS_BUMPSIDE as in full_check.cpp
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include <fstream>
#include <sstream>
using namespace qpuforge; using namespace qpuforge::layout;
int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf();
    CellSet C = cells_from_json(Json::parse(ss.str()));
    C.meas.slot_down = std::atof(argv[2]); C.meas.slot_down_open = std::atof(argv[3]);
    C.data.slot_down = std::atof(argv[4]); C.data.slot_down_open = std::atof(argv[5]); C.cg.slot_lo = std::atof(argv[6]);
    if (const char* e = std::getenv("DATA_NSLOT")) C.data.flux_slot_squares = std::atoi(e);
    if (const char* e = std::getenv("DATA_BUMPSIDE")) C.data.flux_bump_side = std::atoi(e);
    if (const char* e = std::getenv("MEAS_NSLOT")) C.meas.flux_slot_squares = std::atoi(e);
    if (const char* e = std::getenv("MEAS_BUMPSIDE")) C.meas.flux_bump_side = std::atoi(e);
    const ChipDesign D = alpha1_v11(3);
    const ChipLayout L = assemble_chip(D, C);
    const ChipReport R = analyze(D);
    const LayoutMetrics m = evaluate_cells(C, MeshOptions{1.5, 50.0, 1.6});
    const auto P = post_layout(D, R, m);
    double T1max = 0; for (const auto& q : R.q) T1max = std::max(T1max, q.T1_us);
    const FluxTransmon ct = FluxTransmon::from_target(D.coupler.f_max_GHz, D.coupler.alpha_GHz);
    const double fc = P.park_fc_GHz, EJc = ct.EJ(ct.flux_for_f01(fc)), dd = kAssumedSquidAsymmetry;
    for (int a = 7; a < argc; ++a) {
        const std::string c = argv[a];
        const FluxPair own = flux_coupling_pair(L, "C" + c, "FC" + c, kFluxGrid);
        const double mbc = kBumpOwnFraction * bump_return_pH(L, "SC" + c);
        const double m_own_cm = std::abs(own.fine.M_cm_signed_pH) + mbc, m_own = m_own_cm + dd * own.fine.M_pH / 2;
        const double t_own_cm = flux_cm_T1_us(m_own_cm, EJc, fc, 50), t_own = flux_cm_T1_us(m_own, EJc, fc, 50);
        std::printf("C%s at %.3f GHz: own line M %.4f pH, M_cm %+.4f pH: T1 %.3g us = %.2fx (common mode only %.2fx)\n", c.c_str(), fc, own.fine.M_pH,
                    own.fine.M_cm_signed_pH, t_own, t_own / T1max, t_own_cm / T1max);
        double rate = 1 / t_own, rate_cm = 1 / t_own_cm;
        // coupler centre: its island's bounding box
        const Rect cb = bbox_of(L.islands[std::size_t(L.island("C" + c))].second);
        for (const auto& q : D.qubits) {
            const Rect qb = bbox_of(L.islands[std::size_t(L.island("Q" + std::to_string(q.id)))].second);
            if (std::hypot(qb.cx() - cb.cx(), qb.cy() - cb.cy()) > 1.6 * L.pitch_um) continue;
            const FluxCoupling X = flux_coupling(L, "C" + c, "FQ" + std::to_string(q.id), kFluxCrossGrid, kFluxMargin_um);
            const double mb = kBumpNeighbourFraction * bump_return_pH(L, "SQ" + std::to_string(q.id));
            const double mcm = std::abs(X.M_cm_signed_pH) + mb, me = mcm + dd * X.M_pH / 2;
            const double t = flux_cm_T1_us(me, EJc, fc, 50), tcm = flux_cm_T1_us(mcm, EJc, fc, 50);
            rate += 1 / t; rate_cm += 1 / tcm;
            std::printf("  FQ%-2d -> C%s: M %.4f pH, M_cm %+.4f pH: T1 %.3g us = %.1fx\n", q.id, c.c_str(), X.M_pH, X.M_cm_signed_pH, t, t / T1max);
        }
        std::printf("C%s summed over its own and the combined lines: T1 %.3g us = %.2fx (common mode only %.2fx)\n", c.c_str(), 1 / rate, 1 / rate / T1max, 1 / rate_cm / T1max);
    }
}
