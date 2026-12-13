[... earlier output omitted: 3421 lines, 264117 characters dropped from the start ...]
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
    {"parallel_windows", test_parallel_windows},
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
