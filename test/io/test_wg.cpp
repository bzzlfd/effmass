import io;
import std;


auto main() -> int {
    try {
        WG wg("test/data_scf/OUT.WG");

        const auto& m = wg.meta;

        // Metadata checks
        if (m.n1 != 20)     throw std::runtime_error("n1 mismatch: expected 20");
        if (m.n2 != 20)     throw std::runtime_error("n2 mismatch: expected 20");
        if (m.n3 != 32)     throw std::runtime_error("n3 mismatch: expected 32");
        if (m.nband != 26)     throw std::runtime_error("nband mismatch: expected 26");
        if (m.mg_nx != 1984) throw std::runtime_error("mg_nx mismatch: expected 1984");
        if (m.nnode != 1)  throw std::runtime_error("nnode mismatch: expected 1");
        if (m.nkpt != 10)   throw std::runtime_error("nkpt mismatch: expected 10");
        if (m.is_SO != 0)   throw std::runtime_error("is_SO mismatch: expected 0");
        if (m.islda != 1)   throw std::runtime_error("islda mismatch: expected 1");
        if (std::abs(m.Ecut - 25.0) > 1e-12) {
            throw std::runtime_error("Ecut mismatch: expected 25.0");
        }

        // ng_tot_per_kpt checks
        if (m.ng_tot_per_kpt.size() != 10) {
            throw std::runtime_error("ng_tot_per_kpt size mismatch");
        }
        const std::vector<int> expected_ng = {1737, 1714, 1719, 1716, 1704,
                                              1718, 1729, 1710, 1702, 1708};
        for (int ikpt = 0; ikpt < 10; ++ikpt) {
            if (m.ng_tot_per_kpt[ikpt] != expected_ng[ikpt]) {
                throw std::runtime_error(
                    "ng_tot_per_kpt[" + std::to_string(ikpt) + "] mismatch: expected " +
                    std::to_string(expected_ng[ikpt]) + ", got " +
                    std::to_string(m.ng_tot_per_kpt[ikpt])
                );
            }
        }

        // Load band (kpt=0, band=0)
        const auto& wfc00 = wg.loadBand(0, 0);
        if (wg.current_ikpt() != 0) {
            throw std::runtime_error("current_ikpt should be 0 after loadBand(0,0)");
        }
        if (wg.current_iband() != 0) {
            throw std::runtime_error("current_iband should be 0 after loadBand(0,0)");
        }
        if (wfc00.up.size() != 1737) {
            throw std::runtime_error("wfc up size mismatch: expected 1737");
        }
        if (!wfc00.down.empty()) {
            throw std::runtime_error("wfc down should be empty when is_SO==0");
        }

        // Spot-check first few coefficients
        auto check_cplx = [](std::complex<double> a, std::complex<double> b, double tol, const std::string& msg) {
            if (std::abs(a - b) > tol) {
                throw std::runtime_error(msg + ": expected " + std::to_string(b.real()) +
                    "+" + std::to_string(b.imag()) + "i, got " +
                    std::to_string(a.real()) + "+" + std::to_string(a.imag()) + "i");
            }
        };

        check_cplx(wfc00.up[0],   std::complex<double>(-4.065623041242361e-03, -3.809586400166154e-03), 1e-15, "wfc[0]");
        check_cplx(wfc00.up[1],   std::complex<double>(4.679061006754637e-03,  4.376962315291166e-03), 1e-15, "wfc[1]");
        check_cplx(wfc00.up[2],   std::complex<double>(-9.637266630306840e-04, -8.999732672236860e-04), 1e-15, "wfc[2]");
        check_cplx(wfc00.up[100], std::complex<double>(5.078330868855119e-04, -5.376931512728334e-04), 1e-15, "wfc[100]");

        // Cache test: loading same band again should return identical data
        // Note: loadBand returns a reference; subsequent calls invalidate prior references
        auto first_coeff_b0 = wfc00.up[0];
        const auto& wfc00_cached = wg.loadBand(0, 0);
        if (wfc00_cached.up.size() != 1737) {
            throw std::runtime_error("cached wfc size mismatch");
        }
        if (std::abs(wfc00_cached.up[0] - first_coeff_b0) > 1e-15) {
            throw std::runtime_error("cached wfc[0] mismatch");
        }

        // Load a different band at the same k-point
        const auto& wfc01 = wg.loadBand(0, 1);
        if (wg.current_iband() != 1) {
            throw std::runtime_error("current_iband should be 1 after loadBand(0,1)");
        }
        if (wfc01.up.size() != 1737) {
            throw std::runtime_error("band 1 wfc size mismatch");
        }
        // Band 0 and band 1 should have different coefficients
        if (std::abs(wfc01.up[0] - first_coeff_b0) < 1e-15) {
            throw std::runtime_error("band 0 and band 1 should have different coefficients");
        }

        // Load a band at a different k-point
        const auto& wfc10 = wg.loadBand(1, 0);
        if (wg.current_ikpt() != 1) {
            throw std::runtime_error("current_ikpt should be 1 after loadBand(1,0)");
        }
        if (wfc10.up.size() != 1714) {
            throw std::runtime_error("kpt 1 wfc size mismatch: expected 1714");
        }

        // Cache should still hold previously loaded entries (capacity=4 default)
        const auto& wfc00_reload = wg.loadBand(0, 0);
        if (wfc00_reload.up.size() != 1737) {
            throw std::runtime_error("kpt 0 band 0 reload size mismatch");
        }

        // ===== SOC dataset (test/data_nonscf/_SOC.WG) =====
        // is_SO == 1 layout: each band record holds [up: ng][down: ng]
        // back-to-back at the record start, zero-padded to mg_nx complex
        // numbers. mg_nx is NOT halved; only the header ngtotnod counts are
        // doubled (and halved on read). The checks below assert format and
        // physics invariants rather than file-specific values, so they keep
        // working when the data file is regenerated.
        WG wg_soc("test/data_nonscf/_SOC.WG");
        const auto& ms = wg_soc.meta;

        if (ms.is_SO != 1) {
            throw std::runtime_error("[SOC] is_SO mismatch: expected 1");
        }
        if (ms.nkpt < 1 || ms.nband < 1 || ms.nnode < 1) {
            throw std::runtime_error("[SOC] need nkpt/nband/nnode >= 1");
        }

        // Regression guard: the record capacity mg_nx must be able to hold
        // BOTH spinor components of the largest node (2*ng_max <= mg_nx, and
        // ng_max >= ng_tot/nnode). Fails if mg_nx ever gets halved again.
        if (static_cast<double>(ms.mg_nx) <
            2.0 * static_cast<double>(ms.ng_tot_per_kpt[0]) / ms.nnode) {
            throw std::runtime_error("[SOC] mg_nx cannot hold both spinor components (halved by mistake?)");
        }

        // Normalization invariant for EVERY band:
        //     ⟨ψ|ψ⟩ == 1, i.e. (Σ_i |up_i|² + |down_i|²) * Ω == 1
        // PWmat stores the raw coefficient sum only (ν = 1/Ω), so the sum over
        // all coefficients (both spinor components, 1..ngtotnod of each record)
        // needs the cell-volume factor to form the physical inner product, and
        // that product must be exactly 1. This pins the record layout: reading
        // `down` from the wrong offset (the old capacity-boundary split) picks
        // up zero padding and breaks the sum. Bands are copied out for the
        // orthogonality check below (loadBand references are invalidated by
        // later loads).
        const int ng_tot_soc = ms.ng_tot_per_kpt[0];
        const double volume = ms.lattice.volume();
        std::vector<std::vector<std::complex<double>>> band_up(ms.nband), band_down(ms.nband);
        for (int ib = 0; ib < ms.nband; ++ib) {
            const auto& w = wg_soc.loadBand(0, ib);
            if (w.up.size() != static_cast<std::size_t>(ng_tot_soc) ||
                w.down.size() != static_cast<std::size_t>(ng_tot_soc)) {
                throw std::runtime_error("[SOC] band " + std::to_string(ib) +
                    ": array sizes != ng_tot_per_kpt[0]");
            }
            double nu = 0.0;
            for (std::size_t i = 0; i < w.up.size(); ++i) {
                if (!std::isfinite(w.up[i].real()) || !std::isfinite(w.up[i].imag()) ||
                    !std::isfinite(w.down[i].real()) || !std::isfinite(w.down[i].imag()) ||
                    !std::isfinite(nu)) {
                    throw std::runtime_error("[SOC] band " + std::to_string(ib) +
                        ": non-finite coefficient at index " + std::to_string(i));
                }
                nu += std::norm(w.up[i]) + std::norm(w.down[i]);
            }
            if (std::abs(nu * volume - 1.0) > 1e-6) {
                throw std::runtime_error("[SOC] band " + std::to_string(ib) +
                    ": <psi|psi> != 1, got " + std::to_string(nu * volume));
            }
            band_up[ib].assign(w.up.begin(), w.up.end());
            band_down[ib].assign(w.down.begin(), w.down.end());
        }

        // Orthogonality: bands at one k-point are eigenvectors of the same
        // Hermitian operator, so ⟨ψ_i|ψ_j⟩ == 0 for i != j (the physical
        // overlap — the raw coefficient sum × Ω). This also
        // validates the node-merged G-vector ordering shared by both spinor
        // components (a mis-merged layout gives O(1) overlaps).
        for (int i = 0; i < ms.nband; ++i) {
            for (int j = i + 1; j < ms.nband; ++j) {
                std::complex<double> ip = 0.0;
                for (std::size_t g = 0; g < band_up[i].size(); ++g) {
                    ip += std::conj(band_up[i][g]) * band_up[j][g]
                        + std::conj(band_down[i][g]) * band_down[j][g];
                }
                if (std::abs(ip) * volume > 1e-6) {
                    throw std::runtime_error("[SOC] bands " + std::to_string(i) + "," +
                        std::to_string(j) + " not orthogonal: |<i|j>| = " +
                        std::to_string(std::abs(ip) * volume));
                }
            }
        }

        // Cache round-trip: after loading other bands, reloading band 0 must
        // reproduce identical data bit-for-bit.
        for (int ib = 1; ib <= 4 && ib < ms.nband; ++ib) {
            (void)wg_soc.loadBand(0, ib);
        }
        const auto& w0_reload = wg_soc.loadBand(0, 0);
        bool same = w0_reload.up.size() == band_up[0].size() &&
                    w0_reload.down.size() == band_down[0].size();
        for (std::size_t i = 0; same && i < band_up[0].size(); ++i) {
            same = (w0_reload.up[i] == band_up[0][i]) && (w0_reload.down[i] == band_down[0][i]);
        }
        if (!same) {
            throw std::runtime_error("[SOC] cache round-trip mismatch");
        }

        std::println("All WG tests passed!");
        return 0;
    } catch (const std::exception& e) {
        std::println(std::cerr, "Test failed: {}", e.what());
        return 1;
    }
}
