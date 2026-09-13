// Test: StructureFactor — None and Separable modes.
//
// WORKING_DIRECTORY: ${CMAKE_SOURCE_DIR} (project root)
// Uses test data under test/data_scf/

import std;
import io;
import utils.vector3d;
import H_psi;

auto main() -> int {
    // =====================================================================
    //  StructureFactor — None and Separable modes
    // =====================================================================
    {
        Hamiltonian h("test/data_scf");
        h.loadFromDirectory();
        auto& gkk = h.gkk();
        gkk.setDataView(KVecsView::Cartesian | KVecsView::Integer);
        const auto& kv = gkk.loadKPoint(0);
        double eps = 1e-12;

        auto n1 = h.vr().meta.n1;
        auto n2 = h.vr().meta.n2;
        auto n3 = h.vr().meta.n3;

        // 1. None mode, τ=(0,0,0) → S=1.0 for any (g,k)
        {
            StructureFactor sf({0.0, 0.0, 0.0}, 0, 0, 0, StructureFactor::CacheMode::None);
            vector3d<int>   g{5, -3, 2};
            vector3d<double> k{0.1, 0.2, 0.3};
            auto val = sf(g, k);
            if (std::abs(val - 1.0) > eps) {
                std::println("FAIL: τ=0 should give S=1.0, got ({}, {})", val.real(), val.imag());
                return 1;
            }
            std::println("PASS: τ=0 gives S=1.0 (None mode)");
        }

        // 2. reset_tau, verify with manual reference
        {
            StructureFactor sf({0.0, 0.0, 0.0}, 0, 0, 0, StructureFactor::CacheMode::None);
            sf.reset_tau({0.125, 0.25, 0.375});

            vector3d<int>   g{2, -1, 3};
            vector3d<double> k{0.1, 0.2, 0.3};
            auto val = sf(g, k);

            double arg = -2.0 * std::numbers::pi
                       * ((k.x + g.x) * 0.125
                        + (k.y + g.y) * 0.25
                        + (k.z + g.z) * 0.375);
            std::complex<double> expected(std::cos(arg), std::sin(arg));
            if (std::abs(val - expected) > eps) {
                std::println("FAIL: single-G S mismatch, got ({}, {}) expected ({}, {})",
                             val.real(), val.imag(), expected.real(), expected.imag());
                return 1;
            }
            std::println("PASS: single-G operator() matches manual (None mode)");
        }

        // 3. Separable mode matches None mode for GKK g_idx
        {
            const auto& g_idx = kv.g_idx;
            int ng = static_cast<int>(g_idx.size());

            vector3d<double> tau{0.125, 0.25, 0.375};
            StructureFactor sf_sep(tau, n1, n2, n3, StructureFactor::CacheMode::Separable);
            StructureFactor sf_none(tau, 0, 0, 0, StructureFactor::CacheMode::None);

            vector3d<double> k{0.1, 0.2, 0.3};
            for (int ig = 0; ig < std::min(ng, 20); ++ig) {
                auto cached = sf_sep(g_idx[ig], k);
                auto direct = sf_none(g_idx[ig], k);
                if (std::abs(cached - direct) > eps) {
                    std::println("FAIL: Separable ig={} mismatch with None, "
                                 "g=({},{},{}), sep=({},{}), ref=({},{})",
                                 ig, g_idx[ig].x, g_idx[ig].y, g_idx[ig].z,
                                 cached.real(), cached.imag(),
                                 direct.real(), direct.imag());
                    return 1;
                }
            }
            std::println("PASS: Separable mode matches None mode");
        }

        // 4. |S| = 1.0 for all (Separable mode)
        {
            const auto& g_idx = kv.g_idx;
            int ng = static_cast<int>(g_idx.size());
            vector3d<double> tau{0.125, 0.25, 0.375};
            StructureFactor sf(tau, n1, n2, n3, StructureFactor::CacheMode::Separable);
            vector3d<double> k{0.125, 0.25, 0.375};
            for (int ig = 0; ig < std::min(ng, 50); ++ig) {
                auto val = sf(g_idx[ig], k);
                double mag = std::abs(val);
                if (std::abs(mag - 1.0) > eps) {
                    std::println("FAIL: |S| != 1.0 at ig={}, got {}", ig, mag);
                    return 1;
                }
            }
            std::println("PASS: |S| = 1.0 for all checked G-vectors (Separable mode)");
        }

        // 5. reset_frac_atomic_position alias matches reset_tau
        {
            StructureFactor sf_a({0.0, 0.0, 0.0}, 0, 0, 0, StructureFactor::CacheMode::None);
            StructureFactor sf_b({0.0, 0.0, 0.0}, 0, 0, 0, StructureFactor::CacheMode::None);
            sf_a.reset_tau({0.2, 0.3, 0.4});
            sf_b.reset_frac_atomic_position({0.2, 0.3, 0.4});
            vector3d<int>   g{1, 2, 3};
            vector3d<double> k{0.1, 0.1, 0.1};
            auto va = sf_a(g, k);
            auto vb = sf_b(g, k);
            if (std::abs(va - vb) > eps) {
                std::println("FAIL: reset_frac_atomic_position != reset_tau");
                return 1;
            }
            std::println("PASS: reset_frac_atomic_position matches reset_tau");
        }

        // 6. reset_tau in Separable mode rebuilds cache correctly
        {
            const auto& g_idx = kv.g_idx;
            StructureFactor sf({0.0, 0.0, 0.0}, n1, n2, n3, StructureFactor::CacheMode::Separable);
            sf.reset_tau({0.125, 0.25, 0.375});

            StructureFactor sf_ref({0.125, 0.25, 0.375}, n1, n2, n3, StructureFactor::CacheMode::Separable);

            vector3d<double> k{0.1, 0.2, 0.3};
            for (int ig = 0; ig < std::min(static_cast<int>(g_idx.size()), 20); ++ig) {
                auto va = sf(g_idx[ig], k);
                auto vb = sf_ref(g_idx[ig], k);
                if (std::abs(va - vb) > eps) {
                    std::println("FAIL: reset_tau in Separable mode mismatch at ig={}", ig);
                    return 1;
                }
            }
            std::println("PASS: reset_tau rebuilds cache in Separable mode");
        }

        // 7. k-free operator()(g): equals operator()(g, k=0) and the manual
        //    exp(-i·2π·g·τ), in both cache modes
        {
            const auto& g_idx = kv.g_idx;
            int ng = static_cast<int>(g_idx.size());
            vector3d<double> tau{0.125, 0.25, 0.375};
            StructureFactor sf_sep(tau, n1, n2, n3, StructureFactor::CacheMode::Separable);
            StructureFactor sf_none(tau, 0, 0, 0, StructureFactor::CacheMode::None);
            vector3d<double> k0{0.0, 0.0, 0.0};

            for (int ig = 0; ig < std::min(ng, 50); ++ig) {
                auto sep_kfree  = sf_sep(g_idx[ig]);
                auto none_kfree = sf_none(g_idx[ig]);
                auto via_k0     = sf_sep(g_idx[ig], k0);

                double arg = -2.0 * std::numbers::pi
                           * (g_idx[ig].x * 0.125 + g_idx[ig].y * 0.25 + g_idx[ig].z * 0.375);
                std::complex<double> expected(std::cos(arg), std::sin(arg));

                if (std::abs(sep_kfree - none_kfree) > eps
                    || std::abs(sep_kfree - via_k0) > eps
                    || std::abs(sep_kfree - expected) > eps) {
                    std::println("FAIL: k-free S_g mismatch at ig={}: sep=({},{}), none=({},{}), "
                                 "k=0 path=({},{}), manual=({},{})",
                                 ig, sep_kfree.real(), sep_kfree.imag(),
                                 none_kfree.real(), none_kfree.imag(),
                                 via_k0.real(), via_k0.imag(),
                                 expected.real(), expected.imag());
                    return 1;
                }
            }
            std::println("PASS: k-free operator()(g) consistent across modes and manual");
        }

        // 8. Factorization identity:  S(g,k) = k_phase(k) · S_g(g)
        {
            const auto& g_idx = kv.g_idx;
            vector3d<double> tau{0.125, 0.25, 0.375};
            StructureFactor sf(tau, n1, n2, n3, StructureFactor::CacheMode::Separable);

            std::vector<vector3d<double>> kvecs{
                {0.0, 0.0, 0.0}, {0.1, 0.2, 0.3}, {-0.25, 0.5, 0.125}, {0.333, -0.111, 0.077}
            };
            for (const auto& k : kvecs) {
                auto phi = sf.k_phase(k);
                for (int ig = 0; ig < std::min(static_cast<int>(g_idx.size()), 20); ++ig) {
                    auto full = sf(g_idx[ig], k);
                    auto fact = phi * sf(g_idx[ig]);
                    if (std::abs(full - fact) > eps) {
                        std::println("FAIL: factorization S(g,k) != k_phase(k)*S_g(g) at k=({},{},{}), ig={}",
                                     k.x, k.y, k.z, ig);
                        return 1;
                    }
                }
            }
            std::println("PASS: S(g,k) = k_phase(k) · S_g(g)");
        }

        // 9. Cross-k phase ratio:  k_phase(k2)·k_phase(k1)*  =  exp(-i·2π·(k2-k1)·τ)
        //    (the only k-dependent object a ⟨ψ_{k2}|V_NL|ψ_{k1}⟩ matrix element needs)
        {
            vector3d<double> tau{0.125, 0.25, 0.375};
            StructureFactor sf(tau, n1, n2, n3, StructureFactor::CacheMode::Separable);

            vector3d<double> k1{0.1, -0.2, 0.3};
            vector3d<double> k2{-0.05, 0.15, 0.42};
            auto ratio = sf.k_phase(k2) * std::conj(sf.k_phase(k1));

            double arg = -2.0 * std::numbers::pi
                       * ((k2.x - k1.x) * 0.125 + (k2.y - k1.y) * 0.25 + (k2.z - k1.z) * 0.375);
            std::complex<double> expected(std::cos(arg), std::sin(arg));
            if (std::abs(ratio - expected) > eps) {
                std::println("FAIL: k-phase ratio mismatch: got ({},{}), expected ({},{})",
                             ratio.real(), ratio.imag(), expected.real(), expected.imag());
                return 1;
            }
            std::println("PASS: k_phase(k2)·k_phase(k1)* = exp(-i·2π·(k2-k1)·τ)");
        }

        std::println("PASS: StructureFactor section complete");
    }

    std::println("\nAll tests passed.");
    return 0;
}
