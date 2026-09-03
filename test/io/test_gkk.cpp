import io;
import std;


auto main() -> int {
    try {
        GKK gkk("test/data_scf/OUT.GKK");

        const auto& m = gkk.meta;

        // Metadata checks
        if (m.n1 != 20)     throw std::runtime_error("n1 mismatch: expected 20");
        if (m.n2 != 20)     throw std::runtime_error("n2 mismatch: expected 20");
        if (m.n3 != 32)     throw std::runtime_error("n3 mismatch: expected 32");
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

        // Default view is Cartesian
        if (gkk.currentView() != KVecsView::Cartesian) {
            throw std::runtime_error("default view should be Cartesian");
        }

        // Load k-point 0
        const auto& kv0 = gkk.loadKPoint(0);
        if (gkk.current_ikpt() != 0) {
            throw std::runtime_error("current_ikpt should be 0 after loadKPoint(0)");
        }
        if (kv0.kinetic.size() != 1737) {
            throw std::runtime_error("kpt 0 kinetic size mismatch: expected 1737");
        }
        if (kv0.Kx.size() != 1737 || kv0.Ky.size() != 1737 || kv0.Kz.size() != 1737) {
            throw std::runtime_error("kpt 0 Kx/Ky/Kz size mismatch");
        }

        // Spot-check some values
        if (std::abs(kv0.kinetic[0] - 0.7529635525206351) > 1e-12) {
            throw std::runtime_error("kinetic[0] mismatch: expected ~0.7529635525206351");
        }
        if (std::abs(kv0.kinetic[1] - 2.258890654552743) > 1e-12) {
            throw std::runtime_error("kinetic[1] mismatch: expected ~2.258890654552743");
        }
        if (std::abs(kv0.kinetic[2] - 5.270744861626122) > 1e-12) {
            throw std::runtime_error("kinetic[2] mismatch: expected ~5.270744861626122");
        }
        if (std::abs(kv0.Kx[0] - -1.062753653146566) > 1e-12) {
            throw std::runtime_error("Kx[0] mismatch: expected ~-1.062753653146566");
        }
        if (std::abs(kv0.Kx[1] - -2.125507306293132) > 1e-12) {
            throw std::runtime_error("Kx[1] mismatch: expected ~-2.125507306293132");
        }
        if (std::abs(kv0.Ky[0] - -0.6135811093611817) > 1e-12) {
            throw std::runtime_error("Ky[0] mismatch: expected ~-0.6135811093611817");
        }
        if (std::abs(kv0.Kz[0] - 0.0) > 1e-15) {
            throw std::runtime_error("Kz[0] mismatch: expected 0.0");
        }

        // No node-merge test (data_scf has nnode=1)

        // Spherical and Integer views should not be available yet
        if (!kv0.q.empty() || !kv0.theta.empty() || !kv0.phi.empty()) {
            throw std::runtime_error("Spherical data should not be available without setDataView");
        }
        if (!kv0.g_idx.empty()) {
            throw std::runtime_error("Integer data should not be available without setDataView");
        }

        // Cache test: loading same k-point again should work
        const auto& kv0_cached = gkk.loadKPoint(0);
        if (kv0_cached.kinetic.size() != 1737) {
            throw std::runtime_error("cached kpt 0 kinetic size mismatch");
        }
        if (std::abs(kv0_cached.kinetic[0] - kv0.kinetic[0]) > 1e-15) {
            throw std::runtime_error("cached data mismatch");
        }

        // Test Spherical view
        gkk.setDataView(KVecsView::Cartesian | KVecsView::Spherical);
        const auto& kv_sph = gkk.loadKPoint(0);
        if (kv_sph.q.empty() || kv_sph.theta.empty() || kv_sph.phi.empty()) {
            throw std::runtime_error("Spherical data should be available after setDataView");
        }
        if (kv_sph.q.size() != 1737) {
            throw std::runtime_error("spherical r size mismatch");
        }
        // Verify spherical relationship: r = sqrt(Kx^2 + Ky^2 + Kz^2)
        for (int i = 0; i < 10; ++i) {
            double r_expected = std::sqrt(
                kv_sph.Kx[i] * kv_sph.Kx[i] +
                kv_sph.Ky[i] * kv_sph.Ky[i] +
                kv_sph.Kz[i] * kv_sph.Kz[i]
            );
            if (std::abs(kv_sph.q[i] - r_expected) > 1e-12) {
                throw std::runtime_error("spherical r[" + std::to_string(i) + "] mismatch");
            }
        }

        // Test Integer view
        gkk.setDataView(KVecsView::Cartesian | KVecsView::Spherical | KVecsView::Integer);
        const auto& kv_int = gkk.loadKPoint(0);
        if (kv_int.g_idx.empty()) {
            throw std::runtime_error("Integer data should be available after setDataView");
        }
        if (kv_int.g_idx.size() != 1737) {
            throw std::runtime_error("integer g_idx size mismatch");
        }
        // Verify G-vectors are centered around origin: both signs present,
        // and each component's sum is near zero (indicating no systematic offset).
        {
            const auto& gs = kv_int.g_idx;
            int cnt_pos_x = 0, cnt_neg_x = 0;
            int cnt_pos_y = 0, cnt_neg_y = 0;
            int cnt_pos_z = 0, cnt_neg_z = 0;
            long long sum_x = 0, sum_y = 0, sum_z = 0;

            for (const auto& g : gs) {
                     if (g.x > 0) ++cnt_pos_x; else if (g.x < 0) ++cnt_neg_x;
                     if (g.y > 0) ++cnt_pos_y; else if (g.y < 0) ++cnt_neg_y;
                     if (g.z > 0) ++cnt_pos_z; else if (g.z < 0) ++cnt_neg_z;
                sum_x += g.x; sum_y += g.y; sum_z += g.z;
            }
            std::println("sum_x={}, sum_y={}, sum_z={} (ng={})", sum_x, sum_y, sum_z, gs.size());

            if (cnt_pos_x == 0 || cnt_neg_x == 0)
                throw std::runtime_error("g_idx.x must have both positive and negative values");
            if (cnt_pos_y == 0 || cnt_neg_y == 0)
                throw std::runtime_error("g_idx.y must have both positive and negative values");
            if (cnt_pos_z == 0 || cnt_neg_z == 0)
                throw std::runtime_error("g_idx.z must have both positive and negative values");

            int ng = static_cast<int>(gs.size());
            if (std::abs(sum_x) > ng)
                throw std::runtime_error("g_idx.x sum too large: "
                    + std::to_string(sum_x) + " (|sum| > ng=" + std::to_string(ng) + ")");
            if (std::abs(sum_y) > ng)
                throw std::runtime_error("g_idx.y sum too large: "
                    + std::to_string(sum_y) + " (|sum| > ng=" + std::to_string(ng) + ")");
            if (std::abs(sum_z) > ng)
                throw std::runtime_error("g_idx.z sum too large: "
                    + std::to_string(sum_z) + " (|sum| > ng=" + std::to_string(ng) + ")");
        }
        // Per-k-point metadata available in Integer view
        // kpt=0 is Gamma (0,0,0)

        // Load different k-point
        const auto& kv5 = gkk.loadKPoint(5);
        if (gkk.current_ikpt() != 5) {
            throw std::runtime_error("current_ikpt should be 5 after loadKPoint(5)");
        }
        if (kv5.kinetic.size() != 1718) {
            throw std::runtime_error("kpt 5 kinetic size mismatch: expected 1718");
        }

        // ===== SOC dataset (test/data_nonscf/_SOC.GKK) =====
        // is_SO == 1 layout: the header ngtotnod counts are doubled; each
        // per-node record stores the G-list TWICE ([0..ng) == [ng..2ng),
        // bit-for-bit), zero-padded to mg_nx doubles. The reader keeps only
        // the first ng doubles of each record, so the merged arrays hold each
        // G-vector exactly once. mg_nx is NOT halved. The checks below assert
        // structural and physical invariants, not file-specific values.
        GKK gkk_soc("test/data_nonscf/_SOC.GKK");
        const auto& gs = gkk_soc.meta;

        if (gs.is_SO != 1) {
            throw std::runtime_error("[SOC] is_SO mismatch: expected 1");
        }

        const auto& kv_soc = gkk_soc.loadKPoint(0);
        const auto ng_tot_soc = static_cast<std::size_t>(gs.ng_tot_per_kpt[0]);
        if (kv_soc.kinetic.size() != ng_tot_soc || kv_soc.Kx.size() != ng_tot_soc ||
            kv_soc.Ky.size() != ng_tot_soc || kv_soc.Kz.size() != ng_tot_soc) {
            throw std::runtime_error("[SOC] merged array sizes != ng_tot_per_kpt[0]");
        }

        // Raw structural verification of the first node's four records
        // (kinetic, Kx, Ky, Kz), bypassing the reader:
        //   - record length == mg_nx doubles (capacity-sized record),
        //   - the two halves of the stored data are identical bit-for-bit
        //     (the "G-list stored twice" layout),
        //   - Σ(ngtotnod/2) == ng_tot_per_kpt[0] from the reader metadata,
        //   - the first half == the reader's node0 slice of `kinetic`
        //     (i.e. the reader really keeps only the first half).
        {
            std::FILE* fp = std::fopen("test/data_nonscf/_SOC.GKK", "rb");
            if (!fp) {
                throw std::runtime_error("[SOC] cannot reopen GKK for raw check");
            }
            auto read_i32 = [&fp]() -> int {
                int v;
                if (std::fread(&v, sizeof(int), 1, fp) != 1) {
                    throw std::runtime_error("[SOC] raw read failed");
                }
                return v;
            };
            auto skip_record = [&read_i32, &fp]() {
                int len = read_i32();
                int remaining = len;
                char discard[512];
                while (remaining > 0) {
                    int chunk = remaining < static_cast<int>(sizeof(discard))
                              ? remaining : static_cast<int>(sizeof(discard));
                    if (std::fread(discard, 1, static_cast<std::size_t>(chunk), fp) !=
                        static_cast<std::size_t>(chunk)) {
                        throw std::runtime_error("[SOC] raw skip failed");
                    }
                    remaining -= chunk;
                }
                if (read_i32() != len) {
                    throw std::runtime_error("[SOC] raw record markers mismatch");
                }
            };

            skip_record();  // header ints
            skip_record();  // Ecut
            skip_record();  // AL

            // record 4: nnode + ngtotnod — parse kpt0's per-node counts
            int len4 = read_i32();
            if (read_i32() != gs.nnode) {
                throw std::runtime_error("[SOC] raw nnode mismatch");
            }
            std::vector<int> ng_node(gs.nnode);
            int ng_sum = 0;
            for (int n = 0; n < gs.nnode; ++n) {
                ng_node[n] = read_i32() / 2;  // ngtotnod is doubled under SOC
                ng_sum += ng_node[n];
            }
            // remaining ngtotnod entries of other k-points: read and discard
            for (int i = 0; i < (gs.nkpt - 1) * gs.nnode; ++i) {
                (void)read_i32();
            }
            if (read_i32() != len4) {
                throw std::runtime_error("[SOC] raw record 4 markers mismatch");
            }
            if (ng_sum != gs.ng_tot_per_kpt[0]) {
                throw std::runtime_error("[SOC] sum(ngtotnod/2) != reader ng_tot_per_kpt[0]");
            }

            const int ng0 = ng_node[0];
            std::vector<double> buf(static_cast<std::size_t>(gs.mg_nx));
            for (int rec = 0; rec < 4; ++rec) {
                int len = read_i32();
                if (len != gs.mg_nx * static_cast<int>(sizeof(double))) {
                    throw std::runtime_error("[SOC] record length != mg_nx doubles");
                }
                if (std::fread(buf.data(), sizeof(double), buf.size(), fp) != buf.size()) {
                    throw std::runtime_error("[SOC] raw read failed (data record)");
                }
                if (read_i32() != len) {
                    throw std::runtime_error("[SOC] raw data record markers mismatch");
                }
                if (std::memcmp(buf.data(), buf.data() + ng0,
                                static_cast<std::size_t>(ng0) * sizeof(double)) != 0) {
                    throw std::runtime_error("[SOC] record " + std::to_string(rec) +
                        ": two halves differ (expected G-list stored twice)");
                }
                if (rec == 0) {
                    for (int i = 0; i < ng0; ++i) {
                        if (buf[static_cast<std::size_t>(i)] !=
                            kv_soc.kinetic[static_cast<std::size_t>(i)]) {
                            throw std::runtime_error("[SOC] reader kinetic != raw first half at index " +
                                std::to_string(i));
                        }
                    }
                }
            }
            std::fclose(fp);
        }

        // Physical invariants on the merged data (catch duplicated halves or
        // zero padding leaking into the arrays): kinetic == 0.5*|K|^2.
        gkk_soc.validateKineticConsistency();

        // Spherical view invariant: q == |K| for every merged G-vector.
        gkk_soc.setDataView(KVecsView::Cartesian | KVecsView::Spherical);
        const auto& kv_soc_sph = gkk_soc.loadKPoint(0);
        if (kv_soc_sph.q.size() != ng_tot_soc) {
            throw std::runtime_error("[SOC] spherical q size mismatch");
        }
        for (std::size_t i = 0; i < ng_tot_soc; ++i) {
            double q_expected = std::sqrt(kv_soc_sph.Kx[i] * kv_soc_sph.Kx[i] +
                                          kv_soc_sph.Ky[i] * kv_soc_sph.Ky[i] +
                                          kv_soc_sph.Kz[i] * kv_soc_sph.Kz[i]);
            if (std::abs(kv_soc_sph.q[i] - q_expected) > 1e-12) {
                throw std::runtime_error("[SOC] spherical q != |K| at index " + std::to_string(i));
            }
        }

        std::println("All GKK tests passed!");
        return 0;
    } catch (const std::exception& e) {
        std::println(std::cerr, "Test failed: {}", e.what());
        return 1;
    }
}
