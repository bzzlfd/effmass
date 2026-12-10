module H_psi.hamiltonian;

import math;
import H_psi.structure_factor;

// =============================================================================
//  Hamiltonian::Callable  —  H|ψ⟩ at fixed k
// =============================================================================

Hamiltonian::Callable::Callable(const Hamiltonian* parent, int ikpt)
    : parent_(parent), ikpt_(ikpt)
{
    if (!parent_->finalized_)
        throw std::runtime_error("H|ψ⟩ requires finalize() first (data loading still open)");
    if (!parent_->gkk_)  throw std::runtime_error("H|ψ⟩ requires GKK");
    if (!parent_->vr_)   throw std::runtime_error("H|ψ⟩ requires VR");
    if (!parent_->atom_) throw std::runtime_error("H|ψ⟩ requires ATOM");

    // FFT grid dimensions are k-point-independent — set once from the canonical
    // FFT grid (initialised during checkPart1 from whichever file was loaded
    // first among GKK / WG / VR / RHO).
    n1_ = parent_->canonical_fft_grid_->n1;
    n2_ = parent_->canonical_fft_grid_->n2;
    n3_ = parent_->canonical_fft_grid_->n3;

    // operator() is called repeatedly for bands and iterative solvers. Keep
    // its large temporary arrays alive for the Callable's lifetime instead of
    // allocating them on every action.
    auto grid_size = static_cast<std::size_t>(n1_)
                   * static_cast<std::size_t>(n2_)
                   * static_cast<std::size_t>(n3_);
    workspace_.fft_grid.resize(grid_size);

    if (parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal)) {
        auto ng_max = static_cast<std::size_t>(parent_->ng_max_);
        workspace_.psi_rot.resize(ng_max);
        workspace_.vnl_acc_rot.resize(ng_max);
        workspace_.beta_ylm.resize(ng_max);
    }

    // Validate NCPP and BetaqTables for all element types.
    // Catches missing/broken element data at construction time, so operator()
    // can use bare access without try/catch noise.
    if (parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal)) {
        for (auto&& type : parent_->atom().eachType()) {
            try {
                const auto& ncp = parent_->ncpp(type.z);
                if (ncp.meta.l_max >= 0)
                    parent_->betaqTables(type.z);
            } catch (const std::exception&) {
                std::throw_with_nested(std::runtime_error(
                    std::format("H|ψ⟩ (ikpt={}, element={})",
                        ikpt_, ATOM::elementName(type.z))));
            }
        }
    }

    // Delegate k-point-dependent setup (loadKPoint, kinetic validation,
    // Ylm construction) to set_ikpt.
    set_ikpt(ikpt);
}

// -----------------------------------------------------------------------------
//  dim  —  number of G-vectors for the bound k-point
// -----------------------------------------------------------------------------
auto Hamiltonian::Callable::dim() const -> int {
    return ng_;
}

// -----------------------------------------------------------------------------
//  set_ikpt  —  rebind to a different k-point
//
//  Reloads k-point-dependent data and reconstructs Ylm from the new spherical
//  coordinates.  The FFT grid dimensions (n1_, n2_, n3_) are unchanged since
//  they are independent of k.  Ylm::reinit() reuses pre-allocated internal
//  buffers (set by reserve() in the constructor), so no heap reallocation
//  occurs when ng_ <= parent_->ng_max_.
// -----------------------------------------------------------------------------
auto Hamiltonian::Callable::set_ikpt(int ikpt) -> void {
    if (!parent_->finalized_)
        throw std::runtime_error(
            "Callable::set_ikpt: data changed since finalize() — re-run finalize() first");

    ikpt_ = ikpt;

    parent_->gkk().setDataView(KVecsView::Cartesian | KVecsView::Integer | KVecsView::Spherical);
    const auto& kv = parent_->gkk().loadKPoint(ikpt_);
    parent_->gkk().validateKineticConsistency();

    ng_ = static_cast<int>(kv.kinetic.size());
    // n1_, n2_, n3_ unchanged (FFT grid is k-point-independent)

    // Cache hit — the Ylm engine and projector caches were built by an earlier
    // set_ikpt(ikpt) under the same data generation (epoch), and a generation
    // can only change via loadXxx() + finalize(), so they remain valid.  Only
    // the GKK rebind above was needed: operator()'s guard requires GKK's
    // current k-point to match, and loadKPoint() fast-paths when it already
    // does.  NB: ikpt_ cannot serve as the hit key — the constructor assigns
    // it before the first set_ikpt() call.
    if (ikpt == cached_ikpt_ && parent_->epoch_ == epoch_at_build_) return;

    // Ylm — construct Engine on first call, reinit on subsequent calls.
    // Data (ylm_data_) is a direct member, no lazy init needed.
    if ((parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal))
        && parent_->l_max_ >= 0) {
        if (engine_) {
            engine_->reinit(kv.theta, kv.phi);
            engine_->setLMax(parent_->l_max_);
        } else {
            engine_.emplace(kv.theta, kv.phi, parent_->l_max_);
            engine_->reserveNg(parent_->ng_max_);
            ylm_data_.reserveNg(parent_->ng_max_);
        }
    }

    // --- nonlocal projector caches (wavefunction-independent) ----------------
    // β(q) depends on q = |G+k|, and its spline interpolation is the expensive
    // part — tabulate it once per k-point here so operator() (called once per
    // band in per-state workloads) reads tables instead of re-interpolating.
    // The structure factor is not cached at all: operator() builds a
    // per-atom Separable StructureFactor on the fly (measured cheaper than
    // maintaining cached state).
    beta_cache_.clear();
    if (parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal)) {
        const auto& atom = parent_->atom();
        beta_cache_.resize(static_cast<std::size_t>(atom.ntyp));

        for (auto&& type : atom.eachType()) {
            const auto& ncp = parent_->ncpp(type.z);
            auto& bc = beta_cache_[static_cast<std::size_t>(type.ityp)];
            int l_max = ncp.meta.l_max;
            if (l_max >= 0) {
                const auto& betaq_tables = parent_->betaqTables(type.z);

                for (int l = 0; l <= l_max; ++l) {
                    auto pb = ncp.projectorBlock(l);
                    if (pb.B.rows <= 0) continue;

                    for (int ib = 0; ib < pb.B.rows; ++ib) {
                        double lambda = pb.B[ib, ib];
                        if (std::abs(lambda) < 1e-15) continue;

                        std::vector<double> beta_q(static_cast<std::size_t>(ng_));
                        for (int ig = 0; ig < ng_; ++ig)
                            beta_q[static_cast<std::size_t>(ig)] =
                                betaq_tables.interpolate(l, ib, kv.q[ig]);

                        bc.push_back({l, ib, lambda, std::move(beta_q)});
                    }
                }
            }

            // (No per-atom structure factor state: types with no projectors
            // simply contribute an empty beta_cache_ entry, which operator()
            // skips.)
        }
    }
    cached_ikpt_ = ikpt;   // set only after the full rebuild (exception-safe hit key)
    epoch_at_build_ = parent_->epoch_;
}

// -----------------------------------------------------------------------------
//  operator()  —  H|ψ⟩ at fixed k
//
//  The caller is responsible for zeroing hpsi before calling, or for ensuring
//  that other terms (local potential, non-local pseudopotential) have already
//  been accumulated.
// -----------------------------------------------------------------------------
void Hamiltonian::Callable::operator()(
    std::span<const std::complex<double>> psi,
    std::span<std::complex<double>> hpsi) const
{
    // Guard: parent data generation must match the one this Callable's engine
    // and caches were built for — a loadXxx() + finalize() cycle since
    // construction invalidates them (an unfinalized reload bumps nothing yet,
    // hence the explicit finalized_ check).
    if (!parent_->finalized_ || parent_->epoch_ != epoch_at_build_)
        throw std::runtime_error(
            "Callable: Hamiltonian data changed since construction — "
            "finalize() (if pending), then set_ikpt() to rebind");

    // Guard: ensure GKK's internal k-point data hasn't been externally
    // mutated since construction (the Ylm engine was built from theta/phi
    // at that time and would be inconsistent otherwise).
    if (parent_->gkk().current_ikpt() != ikpt_)
        throw std::runtime_error(
            "Callable: GKK k-point changed externally — expected "
            + std::to_string(ikpt_) + ", got "
            + std::to_string(parent_->gkk().current_ikpt()));

    // Guard passed — currentData() returns the (verified) k-point data.
    const auto& kv = parent_->gkk().currentData();

    // --- kinetic-energy contribution ------------------------------------------
    //  T|ψ⟩[ig]  +=  kinetic[ig] * ψ[ig]
    //  kinetic[ig] = |G+k|²/2, read from OUT.GKK.  Since T is diagonal in
    //  G-space, each plane-wave coefficient is multiplied independently.
    // ---------------------------------------------------------------------------
#if HPSI_DEBUG >= 1
    double dbg_psi_norm2 = 0.0;
    double dbg_e_kin = 0.0;
#endif
    for (int ig = 0; ig < ng_; ++ig) {
#if HPSI_DEBUG >= 1
        auto nrm = std::norm(psi[ig]);
        dbg_psi_norm2 += nrm;
        dbg_e_kin += kv.kinetic[ig] * nrm;
#endif
        hpsi[ig] += kv.kinetic[ig] * psi[ig];
    }

    // --- local-potential contribution ------------------------------------------
    //  ψ(r) = Σ ψ[G] exp(iG·r)
    //  V_loc|ψ⟩ = FFT[ V_loc(r) · ψ(r) ]
    //
    //  1. Place ψ[G] onto the FFT grid at the correct G-vector positions
    //  2. FFT G2R  (plane-wave → real-space grid)
    //  3. Multiply by VR(r) in real space
    //  4. FFT R2G  (real-space grid → plane-wave coefficients)
    //  5. Extract the relevant G-vector coefficients into hpsi
    // ---------------------------------------------------------------------------
    auto& grid = workspace_.fft_grid;
    std::fill(grid.begin(), grid.end(), std::complex<double>{});

    for (int ig = 0; ig < ng_; ++ig) {
        auto i = ((kv.g_idx[ig].x % n1_) + n1_) % n1_;
        auto j = ((kv.g_idx[ig].y % n2_) + n2_) % n2_;
        auto k = ((kv.g_idx[ig].z % n3_) + n3_) % n3_;
        auto idx = static_cast<std::size_t>(i) * n2_ * n3_
                 + static_cast<std::size_t>(j) * n3_
                 + static_cast<std::size_t>(k);
        grid[idx] = psi[ig];
    }

    const FFT3D& fft = *parent_->fft_;
    fft(grid, G2R);

    const auto& vr = parent_->vr();
    for (int i = 0; i < n1_; ++i) {
        for (int j = 0; j < n2_; ++j) {
            auto base = static_cast<std::size_t>(i) * n2_ * n3_
                      + static_cast<std::size_t>(j) * n3_;
            for (int k = 0; k < n3_; ++k) {
                grid[base + k] *= vr[i, j, k];
            }
        }
    }

    fft(grid, R2G);

#if HPSI_DEBUG >= 1
    std::vector<std::complex<double>> dbg_vloc_contrib(
        static_cast<std::size_t>(ng_));
#endif
    for (int ig = 0; ig < ng_; ++ig) {
        auto i = ((kv.g_idx[ig].x % n1_) + n1_) % n1_;
        auto j = ((kv.g_idx[ig].y % n2_) + n2_) % n2_;
        auto k = ((kv.g_idx[ig].z % n3_) + n3_) % n3_;
        auto idx = static_cast<std::size_t>(i) * n2_ * n3_
                 + static_cast<std::size_t>(j) * n3_
                 + static_cast<std::size_t>(k);
#if HPSI_DEBUG >= 1
        dbg_vloc_contrib[ig] = grid[idx];
#endif
        hpsi[ig] += grid[idx];
    }

    // --- nonlocal pseudopotential contribution ---------------------------------
    //  V_NL = Σ_{a} Σ_{lm} Σ_{ij} D_{ij} |β_i Y_lm S_a⟩ ⟨β_j Y_lm S_a|
    //
    //  After diagonalizeNonlocal() (called during NCPP loading), D_ij =
    //  λ_i δ_{ij} is diagonal, so each projector contributes independently:
    //
    //    H|ψ⟩ += λ_i · ⟨p_i|ψ⟩ · |p_i⟩
    //
    //  where |p_i⟩ = β_i(q) · Y_lm(θ,φ) · S(g,k,τ_a)  per G-vector.
    //
    //  Y_lm and S(g,k,τ) are independent of β_i, so we precompute S(g,k,τ)
    //  once per atom and re-evaluate β_i(q) per projector.
    // ---------------------------------------------------------------------------
    // Check whether any pseudopotential has nonlocal projectors.
    // If none, the nonlocal contribution is zero.  Ylm was constructed
    // in the Callable constructor when PSPFeature::Nonlocal is set.
    if (!(parent_->psp_features_ & static_cast<std::uint64_t>(PSPFeature::Nonlocal))) return;

    const auto& atom = parent_->atom();

    // --- phase-hoisted evaluation ---------------------------------------------
    //  Goal: keep complex×complex multiplication out of the hot G loops —
    //  std::complex operator* carries a C99 Annex-G NaN fallback that
    //  defeats vectorization, while real×complex is component-wise and
    //  SIMD-friendly.
    //
    //  Per atom, the contribution to accumulate into hpsi is
    //      S · Σ_{l,m} (β·Y_lm) · λ · ⟨(β·Y_lm)·S | ψ⟩
    //  with β·Y_lm = β(q)·Y_lm(q̂) ∈ ℝ the real form factor (tabulated per
    //  (l,m) in beta_ylm_buf) and S the structure factor — the only complex
    //  factor, appearing on both bra and ket side.
    //
    //  Regrouping to push complex work out of the channel loops:
    //   1. Bra side: ⟨(β·Y_lm)·S|ψ⟩ = Σ_G (β·Y_lm)·(S*·ψ).  Fold S* into ψ
    //      once per atom; every inner product is then real×complex.
    //   2. Ket side: S is a common factor of every (l,m) channel — hoist it
    //      out of the Σ_{l,m} and apply one complex rotation per atom
    //      (hpsi += S·Σ_{l,m}) instead of per channel per G.
    //
    //  Intermediates:
    //      beta_ylm_buf — per-G β·Y_lm of the current channel (real)
    //      psi_rot      — per-G S*·ψ  (input side; rebuilt per atom)
    //      inner        — Σ_G (β·Y_lm)·psi_rot, one scalar per channel
    //      vnl_acc_rot  — per-G Σ_{l,m} (β·Y_lm)·λ·inner  (output side;
    //                     zeroed per atom, folded back once per atom)
    auto ng_sz = static_cast<std::size_t>(ng_);
    if (workspace_.psi_rot.size() < ng_sz
        || workspace_.vnl_acc_rot.size() < ng_sz
        || workspace_.beta_ylm.size() < ng_sz) {
        throw std::runtime_error(
            std::format("H|psi>: nonlocal workspace too small for ng={} "
                        "(allocated from ng_max={})",
                        ng_, parent_->ng_max_));
    }
    auto& psi_rot = workspace_.psi_rot;
    auto& vnl_acc_rot = workspace_.vnl_acc_rot;
    auto& beta_ylm_buf = workspace_.beta_ylm;

#if HPSI_DEBUG >= 1
    double dbg_e_nl = 0.0;
#endif
#if HPSI_DEBUG >= 2
    int dbg_natom = atom.natom;
#endif

    for (auto&& type : atom.eachType()) {
        // β(q) tables come from the cache built in set_ikpt()
        // (wavefunction-independent). An empty entry covers both l_max < 0
        // and projector-free elements.
        const auto& beta_cache = beta_cache_[static_cast<std::size_t>(type.ityp)];
        if (beta_cache.empty()) continue;

        // Loop over atoms of this type
        for (auto&& ad : atom.eachTypeAtom(type.ityp)) {
            // Per-atom Separable structure factor — three tiny 1D phase
            // tables (≈ 3×(n_i+8) exps per atom per call, measured
            // negligible); S_g is composed from them per G below. k-free:
            // the exp(-i·2π·k·τ) phase cancels between the bra and ket
            // projectors of the same-k action.
            StructureFactor sf(ad.coord, n1_, n2_, n3_);

#if HPSI_DEBUG >= 2
            double dbg_nl_this_atom = 0.0;
            double vol = parent_->lattice().volume();
            std::println("[HPSI_DEBUG:2]   atom {}#{} tau=({:.6f},{:.6f},{:.6f})",
                         parent_->ncpp(type.z).meta.element, type.ityp,
                         ad.coord.x, ad.coord.y, ad.coord.z);
#endif

            // ψ_rot = S*·ψ — ψ rotated into the atom's phase frame. The
            // conjugation is the bra-side one of ⟨p|ψ⟩ (β·Y_lm real ⟹
            // conj((β·Y_lm)·S) = (β·Y_lm)·S*); the fold-back below uses S unconjugated
            // (ket side). S is composed on the fly from the atom's Separable
            // tables; all products are written with real components to stay
            // vectorizable (std::complex multiplication carries a C99
            // Annex-G NaN fallback).
            for (int ig = 0; ig < ng_; ++ig) {
                auto S = sf(kv.g_idx[ig]);
                auto p = psi[static_cast<std::size_t>(ig)];
                psi_rot[static_cast<std::size_t>(ig)] = {
                    S.real() * p.real() + S.imag() * p.imag(),
                    S.real() * p.imag() - S.imag() * p.real()
                };
            }
            std::fill(vnl_acc_rot.begin(), vnl_acc_rot.end(), 0.0);

            for (const auto& bc : beta_cache) {
                for (int m = -bc.l; m <= bc.l; ++m) {
                    const auto& ylm_lm = ylm_data_.get(*engine_, bc.l, m);

                    // First pass:  inner = ⟨projector|ψ⟩ = Σ (β·Y_lm)·ψ_rot
                    std::complex<double> inner = 0.0;
                    for (int ig = 0; ig < ng_; ++ig) {
                        double beta_ylm = bc.beta_q[static_cast<std::size_t>(ig)]
                                        * ylm_lm[static_cast<std::size_t>(ig)];
                        beta_ylm_buf[static_cast<std::size_t>(ig)] = beta_ylm;
                        inner += beta_ylm * psi_rot[static_cast<std::size_t>(ig)];
                    }

#if HPSI_DEBUG >= 1
                    dbg_e_nl += bc.lambda * std::norm(inner);
#endif

#if HPSI_DEBUG >= 2
                    double proj_norm2 = 0.0;
                    for (int ig = 0; ig < ng_; ++ig) {
                        auto p = std::complex<double>(
                            bc.beta_q[ig] * ylm_lm[ig], 0.0) * sf(kv.g_idx[ig]);
                        proj_norm2 += std::norm(p);
                    }
                    dbg_nl_this_atom += bc.lambda * std::norm(inner);
                    double dbg_ip_scaled = std::norm(inner) * vol;
                    double dbg_threshold = 1e-8 / dbg_natom;
                    if (dbg_ip_scaled > dbg_threshold)
                        std::println("[HPSI_DEBUG:2]     l={} m={:+d} ib={}  lambda={:.10f}  |<p|psi>|^2={:.12e}  <p|p>={:.12e}",
                                     bc.l, m, bc.ib, bc.lambda,
                                     dbg_ip_scaled, proj_norm2);
#endif

                    // Second pass:  vnl_acc_rot += λ·inner·(β·Y_lm)   (real × complex)
                    for (int ig = 0; ig < ng_; ++ig) {
                        vnl_acc_rot[static_cast<std::size_t>(ig)] +=
                            bc.lambda * inner * beta_ylm_buf[static_cast<std::size_t>(ig)];
                    }
                }
            }

            // Fold the phase back in — once per atom, not per (l,m).
            // (real components: keeps the Annex-G branch out of the hot loop)
            for (int ig = 0; ig < ng_; ++ig) {
                auto S = sf(kv.g_idx[ig]);
                const auto& a = vnl_acc_rot[static_cast<std::size_t>(ig)];
                hpsi[static_cast<std::size_t>(ig)] +=
                    std::complex<double>{S.real() * a.real() - S.imag() * a.imag(),
                                         S.real() * a.imag() + S.imag() * a.real()};
            }
#if HPSI_DEBUG >= 2
            std::println("[HPSI_DEBUG:2]   total_V_NL(atom)={:.12e}  ×Ω={:.12e}",
                         dbg_nl_this_atom, dbg_nl_this_atom * vol);
#endif
        }
    }

#if HPSI_DEBUG >= 1
    // --- debug: per-term expectation values (all include ×Ω) ---
    //  ⟨ψ|O|ψ⟩ = Ω · Σ_g ψ*[g] · (O|ψ⟩)[g]
    //  where Ω is the cell volume.
    //
    //  Eigenvalue:  E = ⟨ψ|H|ψ⟩ / ⟨ψ|ψ⟩
    // -----------------------------------------------------------------------
    std::complex<double> dbg_e_loc = 0.0;
    for (int ig = 0; ig < ng_; ++ig) {
        dbg_e_loc += std::conj(psi[ig]) * dbg_vloc_contrib[ig];
    }

    std::complex<double> dbg_e_total = 0.0;
    for (int ig = 0; ig < ng_; ++ig) {
        dbg_e_total += std::conj(psi[ig]) * hpsi[ig];
    }

    double vol = parent_->lattice().volume();

    // True expectation values (include cell volume)
    double exp_psi   = dbg_psi_norm2 * vol;          // ⟨ψ|ψ⟩  — should be 1
    double exp_T     = dbg_e_kin     * vol;          // ⟨ψ|T|ψ⟩
    double exp_V     = std::real(dbg_e_loc) * vol;   // ⟨ψ|V_loc|ψ⟩
    double exp_NL    = dbg_e_nl      * vol;          // ⟨ψ|V_NL|ψ⟩
    double exp_H     = std::real(dbg_e_total) * vol; // ⟨ψ|H|ψ⟩

    // Normalised eigenvalue contributions (divide by ⟨ψ|ψ⟩)
    double e_kin     = exp_T  / exp_psi;
    double e_loc     = exp_V  / exp_psi;
    double e_nl      = exp_NL / exp_psi;
    double e_sum     = (exp_T + exp_V + exp_NL) / exp_psi;
    double e_total   = exp_H / exp_psi;

    int wg_iband = parent_->hasWG() ? parent_->wg().current_iband() : -1;
    std::println("");
    std::println("[HPSI_DEBUG] ikpt={}  iband(WG)={}  ng={}", ikpt_, wg_iband, ng_);
    std::println("[HPSI_DEBUG]   ⟨ψ|ψ⟩       = {:>18.10f}  (should = 1)", exp_psi);
    std::println("[HPSI_DEBUG]   ─────────────── expectation values ───────────────");
    std::println("[HPSI_DEBUG]   ⟨ψ|T|ψ⟩     = {:>18.10f}", exp_T);
    std::println("[HPSI_DEBUG]   ⟨ψ|V_loc|ψ⟩ = {:>18.10f}", exp_V);
    std::println("[HPSI_DEBUG]   ⟨ψ|V_NL|ψ⟩  = {:>18.10f}", exp_NL);
    std::println("[HPSI_DEBUG]   ─────────────── eigenvalues (÷⟨ψ|ψ⟩) ─────────────");
    std::println("[HPSI_DEBUG]   E_kin       = {:>18.10f}", e_kin);
    std::println("[HPSI_DEBUG]   E_loc       = {:>18.10f}", e_loc);
    std::println("[HPSI_DEBUG]   E_NL        = {:>18.10f}", e_nl);
    std::println("[HPSI_DEBUG]   ──────────────────────────────────────────────────");
    std::println("[HPSI_DEBUG]   E_sum       = {:>18.10f}", e_sum);
    std::println("[HPSI_DEBUG]   E_total     = {:>18.10f}  (Rayleigh)", e_total);
    std::println("[HPSI_DEBUG]   Im(E_total) = {:>18.10e}", std::imag(dbg_e_total) / dbg_psi_norm2);
#endif
}
