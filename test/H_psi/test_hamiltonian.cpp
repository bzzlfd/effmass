// Test: Hamiltonian step-by-step loading + loadFromDirectory + error handling.
//
// WORKING_DIRECTORY: ${CMAKE_SOURCE_DIR} (project root)
// Uses test data under test/data_scf/

import std;
import io;
import utils.vector3d;
import H_psi;

auto main() -> int {
    // =====================================================================
    //  1. Default construction (base_dir = cwd)
    // =====================================================================
    {
        Hamiltonian h;
        if (h.hasGKK() || h.hasWG() || h.hasVR() ||
            h.hasATOM() || h.hasEIGEN() || h.hasLattice())
        {
            std::println("FAIL: default-constructed Hamiltonian should have no data");
            return 1;
        }
        std::println("PASS: default construction, all data absent");
    }

    // =====================================================================
    //  2. Step-by-step load — nonlocal AlN data
    // =====================================================================
    {
        Hamiltonian h("test/data_scf");
        h.loadATOM("atom.config");
        if (!h.hasATOM()) { std::println("FAIL: ATOM not loaded"); return 1; }
        if (!h.hasLattice()) { std::println("FAIL: lattice should be set by ATOM"); return 1; }
        if (h.hasGKK())  { std::println("FAIL: GKK should not be loaded yet"); return 1; }
        if (h.lattice().volume() <= 0.0) { std::println("FAIL: ATOM lattice volume must be positive"); return 1; }
        if (std::abs(h.cellVolume() - h.lattice().volume()) > 1e-12) {
            std::println("FAIL: cellVolume() must equal lattice().volume()");
            return 1;
        }
        std::println("PASS: ATOM loaded, lattice/cellVolume available, GKK absent");
    }

    {
        Hamiltonian h("test/data_scf");
        h.loadATOM("atom.config");
        h.loadNCPP("Al.SG15.PBE.UPF");
        h.loadNCPP("N.SG15.PBE.UPF");
        if (!h.hasATOM()) { std::println("FAIL: ATOM not loaded"); return 1; }
        std::println("PASS: ATOM + NCPP loaded");

        // ATOM species: Al (Z=13), N (Z=7)
        auto ncpp_al = h.ncpp(13);
        auto ncpp_n  = h.ncpp(7);
        if (ncpp_al.meta.element != "Al") { std::println("FAIL: NCPP Al not found"); return 1; }
        if (ncpp_n.meta.element  != "N")  { std::println("FAIL: NCPP N not found"); return 1; }
        std::println("PASS: NCPP lookup by atomic number");
    }

    {
        // Duplicate element → should throw with both file paths.
        Hamiltonian h("test/data_scf");
        h.loadNCPP("Al.SG15.PBE.UPF");
        bool threw = false;
        try {
            h.loadNCPP("Al.SG15.PBE.UPF");
        } catch (const std::runtime_error& e) {
            threw = true;
            std::string msg = e.what();
            if (!msg.contains("duplicate NCPP") || !msg.contains("Al") || !msg.contains("Z=13")) {
                std::println("FAIL: duplicate error message missing details:\n{}", msg);
                return 1;
            }
            if (!msg.contains("file 1:") || !msg.contains("file 2:")) {
                std::println("FAIL: duplicate error message missing file paths:\n{}", msg);
                return 1;
            }
        }
        if (!threw) { std::println("FAIL: duplicate NCPP should throw"); return 1; }
        std::println("PASS: duplicate NCPP detected");
    }

    {
        Hamiltonian h("test/data_scf");
        h.loadATOM ("atom.config");
        h.loadNCPP("Al.SG15.PBE.UPF");
        h.loadNCPP("N.SG15.PBE.UPF");
        h.loadGKK  ("OUT.GKK");
        h.loadWG   ("OUT.WG");
        h.loadVR   ("OUT.VR");

        if (!h.hasGKK() || !h.hasWG() || !h.hasVR()) {
            std::println("FAIL: data missing after loading all required files");
            return 1;
        }

        const auto& gkk_meta = h.gkk().meta;
        const auto& wg_meta  = h.wg().meta;
        const auto& vr_meta  = h.vr().meta;

        if (gkk_meta.nkpt < 1) { std::println("FAIL: no k-points in GKK"); return 1; }
        if (wg_meta.nband < 1)    { std::println("FAIL: no bands in WG"); return 1; }
        if (vr_meta.n1 < 1)   { std::println("FAIL: VR grid empty"); return 1; }

        std::println("PASS: step-by-step load (ATOM + NCPPs + GKK + WG + VR)");
    }

    // =====================================================================
    //  3. loadFromDirectory convenience
    // =====================================================================
    {
        Hamiltonian h("test/data_scf");
        h.loadFromDirectory();

        if (!h.hasGKK() || !h.hasWG() || !h.hasVR() ||
            !h.hasATOM() || !h.hasEIGEN())
        {
            std::println("FAIL: loadFromDirectory missing some data");
            return 1;
        }

        // Verify some cross-file consistency by accessing loaded data
        if (h.gkk().meta.nkpt != h.wg().meta.nkpt) {
            std::println("FAIL: nkpt mismatch after loadFromDirectory");
            return 1;
        }
        if (std::abs(h.cellVolume() - h.lattice().volume()) > 1e-12) {
            std::println("FAIL: cellVolume() must equal lattice().volume()");
            return 1;
        }
        if (std::abs(h.lattice().volume() - h.gkk().meta.lattice.volume()) > 1e-12) {
            std::println("FAIL: Hamiltonian lattice must match GKK lattice");
            return 1;
        }
        std::println("PASS: loadFromDirectory (GKK + WG + VR + ATOM + EIGEN)");
    }

    // =====================================================================
    //  4. Accessor throws when data not loaded
    // =====================================================================
    {
        Hamiltonian h;
        bool threw = false;
        try { (void)h.gkk(); }
        catch (const std::runtime_error&) { threw = true; }
        if (!threw) { std::println("FAIL: gkk() should throw when not loaded"); return 1; }

        threw = false;
        try { (void)h.lattice(); }
        catch (const std::runtime_error&) { threw = true; }
        if (!threw) { std::println("FAIL: lattice() should throw when not loaded"); return 1; }

        threw = false;
        try { (void)h.wg(); }
        catch (const std::runtime_error&) { threw = true; }
        if (!threw) { std::println("FAIL: wg() should throw when not loaded"); return 1; }

        // ncpp with missing element
        Hamiltonian h2("test/data_scf");
        h2.loadATOM("atom.config");
        h2.loadNCPP("Al.SG15.PBE.UPF");
        h2.loadNCPP("N.SG15.PBE.UPF");
        threw = false;
        try { (void)h2.ncpp(999); }
        catch (const std::out_of_range&) { threw = true; }
        if (!threw) { std::println("FAIL: ncpp(999) should throw"); return 1; }

        std::println("PASS: missing-data accessors throw correctly");
    }

    // =====================================================================
    //  5. EIGEN is truly optional — H|ψ⟩ does not require it
    // =====================================================================
    {
        Hamiltonian h("test/data_scf");
        h.loadFromDirectory();

        // at_k should succeed even though eigen is loaded — it's optional (extra)
        // But the important test: at_k doesn't check eigen
        auto callable = h.at_k(0);
        (void)callable;
        std::println("PASS: at_k() works with EIGEN present (optional)");

        // H without EIGEN
        Hamiltonian h2("test/data_scf");
        h2.loadATOM ("atom.config");
        h2.loadNCPP("Al.SG15.PBE.UPF");
        h2.loadNCPP("N.SG15.PBE.UPF");
        h2.loadGKK  ("OUT.GKK");
        h2.loadWG   ("OUT.WG");
        h2.loadVR   ("OUT.VR");
        // Note: no loadEIGEN
        h2.finalize();
        auto callable2 = h2.at_k(0);
        (void)callable2;
        std::println("PASS: at_k() works without EIGEN");
    }

    // =====================================================================
    //  5b. Lifecycle gate: services require finalize(); reload invalidates
    //      live Callables; re-finalize + set_ikpt recovers.
    // =====================================================================
    {
        Hamiltonian h("test/data_scf");
        h.loadATOM ("atom.config");
        h.loadNCPP("Al.SG15.PBE.UPF");
        h.loadNCPP("N.SG15.PBE.UPF");
        h.loadGKK  ("OUT.GKK");
        h.loadWG   ("OUT.WG");
        h.loadVR   ("OUT.VR");

        // (a) at_k before finalize throws, with an actionable message
        bool threw = false;
        try {
            auto c = h.at_k(0);
            (void)c;
        } catch (const std::runtime_error& e) {
            threw = true;
            if (!std::string(e.what()).contains("finalize")) {
                std::println("FAIL: at_k-before-finalize error not informative:\n{}", e.what());
                return 1;
            }
        }
        if (!threw) { std::println("FAIL: at_k() before finalize() should throw"); return 1; }
        std::println("PASS: at_k() before finalize() throws");

        // (b) after finalize, the service works end-to-end
        h.finalize();
        auto c = h.at_k(0);
        int ng = c.dim();
        if (ng < 1) { std::println("FAIL: dim() after finalize"); return 1; }
        std::vector<std::complex<double>> psi(static_cast<std::size_t>(ng), {0.5, 0.25});
        std::vector<std::complex<double>> hpsi(static_cast<std::size_t>(ng), {0.0, 0.0});
        c(psi, hpsi);

        // Callable-owned workspaces must be reset between repeated actions.
        auto first_hpsi = hpsi;
        std::fill(hpsi.begin(), hpsi.end(), std::complex<double>{});
        c(psi, hpsi);
        double max_repeat_delta = 0.0;
        for (int ig = 0; ig < ng; ++ig)
            max_repeat_delta = std::max(
                max_repeat_delta,
                std::abs(hpsi[static_cast<std::size_t>(ig)]
                         - first_hpsi[static_cast<std::size_t>(ig)]));
        if (max_repeat_delta > 1e-12) {
            std::println("FAIL: repeated Callable action changed result (max delta {:.3e})",
                         max_repeat_delta);
            return 1;
        }
        std::println("PASS: repeated Callable action reuses clean workspace");

        // (c) a loadXxx after finalize unfinalizes → live Callable refuses
        h.loadVR("OUT.VR");
        threw = false;
        try { c(psi, hpsi); }
        catch (const std::runtime_error&) { threw = true; }
        if (!threw) { std::println("FAIL: Callable should throw after data reload"); return 1; }

        // (d) set_ikpt also refuses while unfinalized
        threw = false;
        try { c.set_ikpt(0); }
        catch (const std::runtime_error&) { threw = true; }
        if (!threw) { std::println("FAIL: set_ikpt should throw while unfinalized"); return 1; }
        std::println("PASS: reload invalidates live Callable (operator()/set_ikpt throw)");

        // (e) re-finalize bumps the epoch; set_ikpt rebuilds under it
        h.finalize();
        c.set_ikpt(0);
        std::fill(hpsi.begin(), hpsi.end(), std::complex<double>{0.0, 0.0});
        c(psi, hpsi);

        // (f) finalize() without an intervening load keeps the Callable valid
        //     (epoch must not bump spuriously)
        h.finalize();
        c(psi, hpsi);
        std::println("PASS: finalize + set_ikpt recovers; no-op finalize keeps Callable valid");
    }

    // =====================================================================
    //  6. Constructor throws when base_dir does not exist
    // =====================================================================
    {
        bool threw = false;
        try { Hamiltonian h("nonexistent-directory"); }
        catch (const std::runtime_error&) { threw = true; }
        if (!threw) {
            std::println("FAIL: constructor should throw for nonexistent directory");
            return 1;
        }
        std::println("PASS: constructor rejects nonexistent directory");
    }

    // =====================================================================
    //  7. checkConsistencyExtended  —  Part 3 heavy checks
    // =====================================================================
    {
        Hamiltonian h("test/data_scf");
        h.loadFromDirectory();

        // All checks
        h.checkConsistencyExtended();

        // Individual checks
        h.checkConsistencyExtended({ExtendedCheck::RHOReconstruct});
        h.checkConsistencyExtended({ExtendedCheck::ValenceCount});

        // Duplicate entries should be deduped
        h.checkConsistencyExtended({
            ExtendedCheck::RHOReconstruct,
            ExtendedCheck::RHOReconstruct,
        });

        std::println("PASS: checkConsistencyExtended with all data");
    }

    {
        // Partial data — checks that can't run should skip gracefully
        Hamiltonian h("test/data_scf");
        h.loadATOM("atom.config");
        h.loadGKK("OUT.GKK");
        h.checkConsistencyExtended();   // all skip (no WG/OCC/RHO/NCPPs)
        std::println("PASS: checkConsistencyExtended skips when data missing");
    }

    std::println("\nAll tests passed.");
    return 0;
}
