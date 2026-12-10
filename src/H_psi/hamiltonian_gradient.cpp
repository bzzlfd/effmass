module H_psi.hamiltonian;

import math;
import H_psi.structure_factor;

// =============================================================================
//  Hamiltonian::Gradient  —  ∂H/∂k_α|ψ⟩ at fixed k
//
//  The Callable computes all three Cartesian gradient directions (X/Y/Z) in
//  one batch, because the nonlocal pseudopotential term shares spherical-
//  gradient computation (g_q, g_θ, g_φ) across all three directions.
// =============================================================================

Hamiltonian::Gradient::Gradient(const Hamiltonian* parent)
    : parent_(parent) {}

//  ------- nested Callable -------

Hamiltonian::Gradient::Callable::Callable(
    const Hamiltonian* parent, int ikpt)
    : parent_(parent), ikpt_(ikpt)
{
    if (!parent_->finalized_)
        throw std::runtime_error("gradient H|ψ⟩ requires finalize() first (data loading still open)");
    if (!parent_->gkk_)  throw std::runtime_error("gradient H|ψ⟩ requires GKK");
    if (!parent_->wg_)   throw std::runtime_error("gradient H|ψ⟩ requires WG");
    if (!parent_->vr_)   throw std::runtime_error("gradient H|ψ⟩ requires VR");
    if (!parent_->atom_) throw std::runtime_error("gradient H|ψ⟩ requires ATOM");

    // FFT grid dimensions are k-point-independent.
    n1_ = parent_->canonical_fft_grid_->n1;
    n2_ = parent_->canonical_fft_grid_->n2;
    n3_ = parent_->canonical_fft_grid_->n3;

    // Reuse the nonlocal intermediates across band and iterative-solver calls.
    if (parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal)) {
        auto ng_max = static_cast<std::size_t>(parent_->ng_max_);
        workspace_.psi_rot.resize(ng_max);
        workspace_.dvnl_acc_rot_x.resize(ng_max);
        workspace_.dvnl_acc_rot_y.resize(ng_max);
        workspace_.dvnl_acc_rot_z.resize(ng_max);
        workspace_.beta_ylm.resize(ng_max);
        workspace_.gx.resize(ng_max);
        workspace_.gy.resize(ng_max);
        workspace_.gz.resize(ng_max);
    }

    // Validate NCPP, BetaqTables, and DBetaqTables for all element types.
    // Catches missing/broken element data at construction time, so operator()
    // can use bare access without try/catch noise.
    if (parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal)) {
        for (auto&& type : parent_->atom().eachType()) {
            try {
                const auto& ncp = parent_->ncpp(type.z);
                if (ncp.meta.l_max >= 0) {
                    parent_->betaqTables(type.z);
                    parent_->dbetaqTables(type.z);
                }
            } catch (const std::exception&) {
                std::throw_with_nested(std::runtime_error(
                    std::format("grad H|ψ⟩ (ikpt={}, element={})",
                        ikpt_, ATOM::elementName(type.z))));
            }
        }
    }

    // Delegate k-point-dependent setup (loadKPoint, trig arrays, Ylm) to set_ikpt.
    set_ikpt(ikpt);
}


// -----------------------------------------------------------------------------
//  dim  —  number of G-vectors for the bound k-point
// -----------------------------------------------------------------------------
auto Hamiltonian::Gradient::Callable::dim() const -> int {
    return ng_;
}

// -----------------------------------------------------------------------------
//  set_ikpt  —  rebind to a different k-point
//
//  Reloads k-point data, recomputes trig arrays for in-loop Cartesian
//  rotation, and (re)initialises the Ylm engine when nonlocal projectors
//  are present.
// -----------------------------------------------------------------------------
auto Hamiltonian::Gradient::Callable::set_ikpt(int ikpt) -> void {
    if (!parent_->finalized_)
        throw std::runtime_error(
            "Gradient::Callable::set_ikpt: data changed since finalize() — re-run finalize() first");

    ikpt_ = ikpt;

    parent_->gkk().setDataView(KVecsView::Cartesian | KVecsView::Integer | KVecsView::Spherical);
    const auto& kv = parent_->gkk().loadKPoint(ikpt_);
    parent_->gkk().validateKineticConsistency();

    ng_ = static_cast<int>(kv.kinetic.size());

    // Cache hit — the Ylm engine and projector caches were built by an earlier
    // set_ikpt(ikpt) under the same data generation (epoch), and a generation
    // can only change via loadXxx() + finalize(), so they remain valid.  Only
    // the GKK rebind above was needed.  NB: ikpt_ cannot serve as the hit key
    // — the constructor assigns it before the first set_ikpt().
    if (ikpt == cached_ikpt_ && parent_->epoch_ == epoch_at_build_) return;

    // --- Ylm engine (only when nonlocal projectors exist) --------------------
    if ((parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal))
        && parent_->l_max_ >= 0)
    {
        if (!(parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::DBetaq)))
            throw std::runtime_error("gradient H|ψ⟩ requires PSPFeature::DBetaq for nonlocal contribution");

        if (engine_) {
            engine_->reinit(kv.theta, kv.phi);
            engine_->setLMax(parent_->l_max_);
        } else {
            engine_.emplace(kv.theta, kv.phi, parent_->l_max_);
            engine_->reserveNg(parent_->ng_max_);
            ylm_data_.reserveNg(parent_->ng_max_);
            ylm_ang_grad_theta_data_.reserveNg(parent_->ng_max_);
            ylm_ang_grad_phi_data_.reserveNg(parent_->ng_max_);
        }
    }

    // --- nonlocal projector caches (wavefunction-independent) ----------------
    // β/β′/β/q (via q = |G+k|) depend on the k-point only, and spline
    // interpolation is the expensive part — tabulate them once per k-point
    // here so operator() (called once per band in matrix-element workloads)
    // reads tables instead of re-interpolating. The structure factor is not
    // cached at all: operator() builds a per-atom Separable StructureFactor
    // on the fly (measured cheaper than maintaining cached state).
    beta_grad_cache_.clear();
    if (parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal)) {
        const auto& atom = parent_->atom();
        beta_grad_cache_.resize(static_cast<std::size_t>(atom.ntyp));

        for (auto&& type : atom.eachType()) {
            const auto& ncp = parent_->ncpp(type.z);
            auto& bc = beta_grad_cache_[static_cast<std::size_t>(type.ityp)];
            int l_max = ncp.meta.l_max;
            if (l_max >= 0) {
                const auto& betaq_tables  = parent_->betaqTables(type.z);
                const auto& dbetaq_tables = parent_->dbetaqTables(type.z);

                for (int l = 0; l <= l_max; ++l) {
                    auto pb = ncp.projectorBlock(l);
                    if (pb.B.rows <= 0) continue;

                    for (int ib = 0; ib < pb.B.rows; ++ib) {
                        double lambda = pb.B[ib, ib];
                        if (std::abs(lambda) < 1e-15) continue;

                        double dbeta_at_0 = dbetaq_tables.interpolate(l, ib, 0.0);

                        std::vector<double> beta_q(static_cast<std::size_t>(ng_));
                        std::vector<double> dbeta_q(static_cast<std::size_t>(ng_));
                        std::vector<double> beta_over_q(static_cast<std::size_t>(ng_));
                        for (int ig = 0; ig < ng_; ++ig) {
                            double q = kv.q[ig];
                            beta_q[ig]  = betaq_tables.interpolate(l, ib, q);
                            dbeta_q[ig] = dbetaq_tables.interpolate(l, ib, q);
                            // β/q with the q→0 limit β′(0) folded in — avoids a
                            // division per (m, atom) in the hot loop.
                            beta_over_q[ig] = (q > 1e-12) ? beta_q[ig] / q : dbeta_at_0;
                        }

                        bc.push_back({l, ib, lambda,
                                      std::move(beta_q), std::move(dbeta_q),
                                      std::move(beta_over_q)});
                    }
                }
            }

            // (No per-atom structure factor state: types with no projectors
            // simply contribute an empty beta_grad_cache_ entry, which
            // operator() skips.)
        }
    }
    cached_ikpt_ = ikpt;   // set only after the full rebuild (exception-safe hit key)
    epoch_at_build_ = parent_->epoch_;
}


// -----------------------------------------------------------------------------
//  operator()  —  ∂H/∂k_α|ψ⟩  at fixed k  (all three directions)
//
//  The Hamiltonian k-gradient has two non-zero contributions:
//
//    1. Kinetic:  ∂T/∂k_α = (k+G)_α = K_α   (diagonal in G-space; GKK stores K = (G+k))
//    2. Nonlocal pseudopotential:
//         ∂(V_NL)/∂k_α  involves differentiating  β(q)·Y_lm(θ,φ)·S(g,k)
//         via the product rule  ∂(⟨p|ψ⟩·|p⟩) = ⟨∂p|ψ⟩·|p⟩ + ⟨p|ψ⟩·|∂p⟩.
//
//  The local potential V_loc(r) is k-independent — no contribution.
//
//  Only directions with non-empty spans in `out` are computed; all three
//  share the direction-independent spherical gradient (g_q, g_θ, g_φ).
// -----------------------------------------------------------------------------
void Hamiltonian::Gradient::Callable::operator()(
    std::span<const std::complex<double>> psi,
    GradHPsi out) const
{
    // Guard: parent data generation must match the one this Callable's engine
    // and caches were built for — a loadXxx() + finalize() cycle since
    // construction invalidates them.
    if (!parent_->finalized_ || parent_->epoch_ != epoch_at_build_)
        throw std::runtime_error(
            "Gradient::Callable: Hamiltonian data changed since construction — "
            "finalize() (if pending), then set_ikpt() to rebind");

    // Guard: ensure no external code changed GKK's loaded k-point since
    // construction (which would make our precomputed trig arrays and Ylm
    // engine inconsistent with the current GKK internal data).
    if (parent_->gkk().current_ikpt() != ikpt_)
        throw std::runtime_error(
            "Gradient::Callable: GKK k-point changed externally — expected "
            + std::to_string(ikpt_) + ", got "
            + std::to_string(parent_->gkk().current_ikpt()));

    const auto& kv = parent_->gkk().currentData();

    bool need_x = !out.x.empty();
    bool need_y = !out.y.empty();
    bool need_z = !out.z.empty();

    // --- 1. kinetic-energy contribution --------------------------------------------
    //  ∂/∂k_α ( |G+k|²/2 ) = (G+k)_α = K_α
    //  (Cartesian coords are  K = (G+k).)
    // --------------------------------------------------------------------------------
    if (need_x) for (int ig = 0; ig < ng_; ++ig) out.x[ig] += kv.Kx[ig] * psi[ig];
    if (need_y) for (int ig = 0; ig < ng_; ++ig) out.y[ig] += kv.Ky[ig] * psi[ig];
    if (need_z) for (int ig = 0; ig < ng_; ++ig) out.z[ig] += kv.Kz[ig] * psi[ig];

    // --- 2. nonlocal pseudopotential contribution -----------------------------------
    //  After diagonalizeNonlocal() (called in finalize), D_ij = λ_i δ_ij, so:
    //
    //    V_NL|ψ⟩ = Σ_{a} Σ_{lm} Σ_{i} λ_i · ⟨p_i|ψ⟩ · |p_i⟩
    //
    //  where  |p_i⟩ = β_i(q) · Y_lm(θ,φ) · S(g,k).
    //
    //  The k-gradient of this term involves the product rule:
    //
    //    ∂ (V_NL|ψ⟩) / ∂k_α
    //      = Σ λ_i · ⟨∂p_i/∂k_α|ψ⟩ · |p_i⟩  +  Σ λ_i · ⟨p_i|ψ⟩ · |∂p_i/∂k_α⟩
    //
    //  Spherical gradient components (direction-independent, shared across α):
    //    grad_q     = β′(q)           · Y_lm
    //    grad_θ     = (β(q)/q)        · ∂Y_lm/∂θ
    //    grad_φ     = (β(q)/q)        · (1/sinθ)·∂Y_lm/∂φ
    //
    //  Cartesian projection (direction-dependent):
    //    ∇_α =  R_α_q · grad_q  +  R_α_θ · grad_θ  +  R_α_φ · grad_φ
    //
    //  ∂S/∂k_α terms cancel between the two product-rule branches (required
    //  by τ-translation invariance), so the projector derivative reduces to
    //  the spherical-gradient derivative alone:
    //
    //    ∂p_i/∂k_α  =  ∇_α[β_i(q)·Y_lm(θ,φ)] · S(g,k)
    // --------------------------------------------------------------------------------

    if (!(parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal))) return;

    // Trig views from the Ylm engine — avoids redundant storage and sin/cos
    // evaluation (RealSphericalHarmonicsEngine precomputes these internally).
    const auto& sin_theta = engine_->sinTheta();
    const auto& cos_theta = engine_->cosTheta();
    const auto& sin_phi   = engine_->sinPhi();
    const auto& cos_phi   = engine_->cosPhi();

    const auto& atom = parent_->atom();

    // --- phase-hoisted evaluation -------------------------------------------
    //  Goal: keep complex×complex multiplication out of the hot G loops —
    //  std::complex operator* carries a C99 Annex-G NaN fallback that
    //  defeats vectorization, while real×complex is component-wise and
    //  SIMD-friendly.
    //
    //  Per atom, the contribution to accumulate into out_α is (product
    //  rule on the callable's expression, with g_α := ∂_α(β·Y_lm) ∈ ℝ;
    //  S is k-free — the k-phase cancels between bra and ket of the
    //  same-k action, so ∂_α[(β·Y_lm)·S] = g_α·S):
    //      S · Σ_{l,m} λ · ( ⟨g_α·S|ψ⟩·(β·Y_lm) + ⟨(β·Y_lm)·S|ψ⟩·g_α )
    //  with β·Y_lm = β(q)·Y_lm(q̂) ∈ ℝ the real form factor (tabulated per
    //  (l,m) in beta_ylm_buf) and S the structure factor — the only complex
    //  factor, appearing on both bra and ket side.
    //
    //  Regrouping to push complex work out of the channel loops:
    //   1. Bra side: ⟨x·S|ψ⟩ = Σ_G x·(S*·ψ) for the real x ∈ {β·Y_lm, g_α}.
    //      Fold S* into ψ once per atom; every inner product is then
    //      real×complex.
    //   2. Ket side: S is a common factor of every (l,m) channel — hoist it
    //      out of the Σ_{l,m} and apply one complex rotation per atom and
    //      direction instead of per channel per G.
    //
    //  Intermediates:
    //      beta_ylm_buf, gx/gy/gz_buf — per-G β·Y_lm and g_α of the current
    //          channel (real)
    //      psi_rot   — per-G S*·ψ  (input side; rebuilt per atom)
    //      inner, inner_dp_x/y/z — Σ_G x·psi_rot, one scalar per channel
    //          for x = β·Y_lm and x = g_α
    //      dvnl_acc_rot_x/y/z — per-G output side of direction α; zeroed
    //          per atom, folded back once per atom: out_α += S·dvnl_acc_rot_α
    auto ng_sz = static_cast<std::size_t>(ng_);
    if (workspace_.psi_rot.size() < ng_sz
        || workspace_.dvnl_acc_rot_x.size() < ng_sz
        || workspace_.dvnl_acc_rot_y.size() < ng_sz
        || workspace_.dvnl_acc_rot_z.size() < ng_sz
        || workspace_.beta_ylm.size() < ng_sz
        || workspace_.gx.size() < ng_sz
        || workspace_.gy.size() < ng_sz
        || workspace_.gz.size() < ng_sz) {
        throw std::runtime_error(
            std::format("gradient H|psi>: nonlocal workspace too small for ng={} "
                        "(allocated from ng_max={})",
                        ng_, parent_->ng_max_));
    }
    auto& psi_rot = workspace_.psi_rot;
    auto& dvnl_acc_rot_x = workspace_.dvnl_acc_rot_x;
    auto& dvnl_acc_rot_y = workspace_.dvnl_acc_rot_y;
    auto& dvnl_acc_rot_z = workspace_.dvnl_acc_rot_z;
    auto& beta_ylm_buf = workspace_.beta_ylm;
    auto& gx_buf = workspace_.gx;
    auto& gy_buf = workspace_.gy;
    auto& gz_buf = workspace_.gz;

    for (auto&& type : atom.eachType()) {
        // β/β′ tables come from the cache built in set_ikpt()
        // (wavefunction-independent). An empty entry covers both l_max < 0
        // and projector-free elements.
        const auto& beta_cache = beta_grad_cache_[static_cast<std::size_t>(type.ityp)];
        if (beta_cache.empty()) continue;

        // Loop over atoms of this type
        for (auto&& ad : atom.eachTypeAtom(type.ityp)) {
            // Per-atom Separable structure factor — three tiny 1D phase
            // tables (≈ 3×(n_i+8) exps per atom per call, measured
            // negligible); S_g is composed from them per G below. k-free:
            // the exp(-i·2π·k·τ) phase cancels between the bra and ket
            // projectors of the same-k gradient (and τ-translation
            // invariance kills the ∂S/∂k product-rule terms as well).
            StructureFactor sf(ad.coord, n1_, n2_, n3_);

            // ψ_rot = S*·ψ — S is composed on the fly from the atom's
            // Separable tables; all products are written with real components
            // to stay vectorizable (std::complex multiplication carries a
            // C99 Annex-G NaN fallback).
            for (int ig = 0; ig < ng_; ++ig) {
                auto S = sf(kv.g_idx[ig]);
                auto p = psi[static_cast<std::size_t>(ig)];
                psi_rot[static_cast<std::size_t>(ig)] = {
                    S.real() * p.real() + S.imag() * p.imag(),
                    S.real() * p.imag() - S.imag() * p.real()
                };
            }
            if (need_x) std::fill_n(dvnl_acc_rot_x.begin(), ng_sz, std::complex<double>{});
            if (need_y) std::fill_n(dvnl_acc_rot_y.begin(), ng_sz, std::complex<double>{});
            if (need_z) std::fill_n(dvnl_acc_rot_z.begin(), ng_sz, std::complex<double>{});

            for (const auto& bc : beta_cache) {
                for (int m = -bc.l; m <= bc.l; ++m) {
                    const auto& ylm         = ylm_data_.get(*engine_, bc.l, m);
                    const auto& ylm_ang_grad_theta  = ylm_ang_grad_theta_data_.get(*engine_, bc.l, m);
                    const auto& ylm_ang_grad_phi    = ylm_ang_grad_phi_data_.get(*engine_, bc.l, m);

                    // Pass 1: real projector/gradient parts + inner products
                    // (β/q comes from the cache, q→0 limit β′(0) folded in).
                    std::complex<double> inner = 0.0;
                    std::complex<double> inner_dp_x = 0.0, inner_dp_y = 0.0, inner_dp_z = 0.0;
                    for (int ig = 0; ig < ng_; ++ig) {
                        auto j = static_cast<std::size_t>(ig);
                        double beta_ylm = bc.beta_q[j] * ylm[j];

                        // Spherical gradient components of β·Y_lm
                        double grad_q     = bc.dbeta_q[j] * ylm[j];
                        double grad_theta = bc.beta_over_q[j] * ylm_ang_grad_theta[j];
                        double grad_phi   = bc.beta_over_q[j] * ylm_ang_grad_phi[j];

                        // Spherical→Cartesian rotation
                        double s_th = sin_theta[j], c_th = cos_theta[j];
                        double s_ph = sin_phi[j],   c_ph = cos_phi[j];

                        double gx = s_th * c_ph * grad_q + c_th * c_ph * grad_theta - s_ph * grad_phi;
                        double gy = s_th * s_ph * grad_q + c_th * s_ph * grad_theta + c_ph * grad_phi;
                        double gz = c_th * grad_q - s_th * grad_theta;

                        beta_ylm_buf[j] = beta_ylm;
                        gx_buf[j] = gx;  gy_buf[j] = gy;  gz_buf[j] = gz;

                        auto c = psi_rot[j];
                        inner      += beta_ylm * c;
                        inner_dp_x += gx * c;
                        inner_dp_y += gy * c;
                        inner_dp_z += gz * c;
                    }

                    // Pass 2:  dvnl_acc_rot_α += λ · (⟨∂p/∂α|ψ⟩·(β·Y_lm) + ⟨p|ψ⟩·g_α)   (real × complex)
                    for (int ig = 0; ig < ng_; ++ig) {
                        auto j = static_cast<std::size_t>(ig);
                        if (need_x) dvnl_acc_rot_x[j] += bc.lambda * (inner_dp_x * beta_ylm_buf[j] + inner * gx_buf[j]);
                        if (need_y) dvnl_acc_rot_y[j] += bc.lambda * (inner_dp_y * beta_ylm_buf[j] + inner * gy_buf[j]);
                        if (need_z) dvnl_acc_rot_z[j] += bc.lambda * (inner_dp_z * beta_ylm_buf[j] + inner * gz_buf[j]);
                    }
                }
            }

            // Fold the phase back in — once per atom, not per (l,m).
            // (real components: keeps the Annex-G branch out of the hot loop)
            for (int ig = 0; ig < ng_; ++ig) {
                auto j = static_cast<std::size_t>(ig);
                auto S = sf(kv.g_idx[ig]);
                double sr = S.real(), si = S.imag();
                if (need_x) {
                    const auto& a = dvnl_acc_rot_x[j];
                    out.x[j] += std::complex<double>{sr * a.real() - si * a.imag(),
                                                     sr * a.imag() + si * a.real()};
                }
                if (need_y) {
                    const auto& a = dvnl_acc_rot_y[j];
                    out.y[j] += std::complex<double>{sr * a.real() - si * a.imag(),
                                                     sr * a.imag() + si * a.real()};
                }
                if (need_z) {
                    const auto& a = dvnl_acc_rot_z[j];
                    out.z[j] += std::complex<double>{sr * a.real() - si * a.imag(),
                                                     sr * a.imag() + si * a.real()};
                }
            }
        }
    }
}
