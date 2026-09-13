module;

export module support.psi_derivative;

import std;
import io;
import H_psi;
import math;
import utils.logger;

/// Default for the energyDegeneracyTol parameter of every entry point: the
/// gap (Hartree) below which two bands count as degenerate. 
/// Defined before the export block because default arguments resolve names 
/// at their point of declaration.
constexpr double DEFAULT_DEGENERACY_TOL = 1e-8;

export {

// ===========================================================================
//  CgResults — CG outcome per requested Cartesian direction
// ===========================================================================

/// CG outcome of the ∂ψ/∂k solves, keyed by Cartesian direction — the
/// return type of the multi-direction orchestrator; the per-direction
/// primitive returns a bare CGResult.
///
/// `math.linalg`'s CGResult {converged, iterations, residual_norm} is the
/// solver's own result type, reused verbatim — this module adds no per-solve
/// data of its own (the former PsiDerivativeConvergence wrapper duplicated
/// it field for field).  A direction not requested (no output span
/// supplied) holds std::nullopt.
struct CgResults {
    std::optional<CGResult> x;
    std::optional<CGResult> y;
    std::optional<CGResult> z;
};

/// ψ^α = ∂ψ_n/∂k_α per Cartesian direction — the direction-set carrier of
/// the multi-direction paths: the self-contained entry points' output and
/// computePsiDerivative's output, doubling as the request mask of every
/// batched gradient (a direction is requested if its span is non-empty).
/// An alias of H_psi's GradHPsi: structurally the same container
/// (per-direction spans, span may exceed ng), but GradHPsi's name means
/// (∂H/∂k_α)|ψ⟩ — H^α|ψ⟩ — which is what flows IN, not OUT.  The
/// grad-supplying overloads below left this protocol behind: they take
/// plain spans, one Cartesian direction per call.
using GradPsi = GradHPsi;

// ===========================================================================
//  addSingleStateContribution — one spectral term |ψ_n'⟩⟨ψ_n'|H^α|ψ_n⟩/(ε_n − ε_n')
// ===========================================================================

/// Add the single-state contribution of band n' to the first-order
/// wavefunction perturbation of band n — one term of the eigenstate
/// expansion
///
///   out_α[ig] += ⟨ψ_n'| (∂H/∂k_α) |ψ_n⟩ / (ε_n − ε_n') · ψ_n'[ig]
///
/// Valid for any n' non-degenerate with the target band n
/// (|ε_n − ε_n'| > energyDegeneracyTol); ε_n' may lie below or above ε_n.
///
/// Two overloads share this name, split at who owns the (∂H/∂k_α)|ψ_n⟩
/// evaluation — and the gradient operator is efficiently evaluated for ALL
/// requested directions at once (the nonlocal term's spherical-gradient
/// work is shared across x/y/z):
///   - self-contained (GradPsi out, multi-direction): computes the gradient
///     internally — ONE batched evaluation for every requested direction,
///     then the per-direction kernel on each; the convenience entry;
///   - grad (span gradHPsiAlpha, span out): the per-direction kernel — ONE
///     Cartesian direction α per call, taking caller-supplied H^α|ψ_n⟩;
///     the batch entry for callers holding the gradient already
///     (computePsiDerivative: one batched gradient reused across every n'
///     and every stage).
///
/// Guards (throw std::runtime_error on violation; checked before any
/// wavefunction load, except the span-size checks which need ng first):
///   - ikpt ∈ [0, nkpt), iband ∈ [0, nband), ibandContributor ∈ [0, nband);
///   - |ε_n − ε_n'| > energyDegeneracyTol — the expansion needs a
///     non-degenerate pair; the diagonal n' = n (zero gap) violates the
///     same condition and is rejected by it (formerly a separate guard);
///   - self-contained: an empty request (all `out` spans empty) logs a
///     warning and is a no-op;
///   - grad: gradHPsiAlpha.size() ≥ ng and out.size() ≥ ng.
///
/// \param h                Hamiltonian (must have k-gradient capability)
/// \param ikpt             k-point index (0-based)
/// \param iband            target band n (0-based)
/// \param ibandContributor contributing band n' (0-based)
/// \param gradHPsiAlpha    H^α|ψ_n⟩ coefficients, ≥ ng entries (grad
///                         overload)
/// \param out              output spans / span (ACCUMULATES — caller
///                         zeroes first)
/// \param energyDegeneracyTol  gap (Hartree) below which the pair counts as
///                         degenerate
auto addSingleStateContribution(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    int ibandContributor,
    GradPsi out,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> void;

auto addSingleStateContribution(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    int ibandContributor,
    std::span<const std::complex<double>> gradHPsiAlpha,
    std::span<      std::complex<double>> out,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> void;

// ===========================================================================
//  solveRemainderCg — CG remainder on the complement of an excluded band set
// ===========================================================================

/// Solve the remainder of ∂ψ_n/∂k_α on the complement of an excluded band
/// set E via conjugate gradient, and accumulate it into `out`.
///
/// With P̂_E the projector onto E and Q̂_E = 1 − P̂_E, solves
///
///   Q̂_E (H − ε_n) Q̂_E |x⟩ = − Q̂_E (∂H/∂k_α)|ψ_n⟩,    |x⟩ ∈ ran(Q̂_E)
///
/// — Q̂_E (H − ε_n) is positive definite on ran(Q̂_E), so CG works.  The
/// guard below forces n ∈ E, so this single projector removes |ψ_n⟩ too and
/// the Sternheimer velocity term ∂ε_n/∂k_α·|ψ_n⟩ of the textbook right side
/// drops out.
///
/// Per-direction kernel: the caller loops over the Cartesian directions it
/// wants.  Two overloads share this name, split at who owns the gradient
/// exactly like addSingleStateContribution: self-contained (GradPsi out,
/// multi-direction; ONE internal batched gradient, then the per-direction
/// kernel on each requested direction) and grad (span gradHPsiAlpha, span out;
/// ONE Cartesian direction α per call).
///
/// Guards (throw std::runtime_error on violation):
///   - ikpt ∈ [0, nkpt), iband ∈ [0, nband);
///   - every band in `excluded` satisfies 0 ≤ ib < nband — the excluded set
///     must belong to the data file's provided bands (indices are
///     deduplicated internally);
///   - `excluded` must cover every band ib with ε_ib ≤ ε_n + energyDegeneracyTol,
///     so that (H − ε_n) is positive-definite on the complement — the CG
///     premise.
///     Strict by default: throws, listing the missing bands.  Pass
///     autoIncludeLower=true to print an info message and auto-extend the
///     excluded set with those bands;
///   - self-contained: an empty request (all `out` spans empty) logs a
///     warning and is a no-op;
///   - grad: gradHPsiAlpha.size() ≥ ng and out.size() ≥ ng.
///
/// The guard checks all the energy values in EIGEN, so the computation stays
/// correct if the band is out of order.
///
/// \param h                Hamiltonian (must have k-gradient capability)
/// \param ikpt             k-point index (0-based)
/// \param iband            target band n (0-based)
/// \param excluded         band indices to project out (the set E; after the
///                         guard, E contains |ψ_n⟩ and every band with
///                         ε_ib ≤ ε_n + energyDegeneracyTol)
/// \param gradHPsiAlpha    H^α|ψ_n⟩ coefficients, ≥ ng entries (grad
///                         overload)
/// \param out              output spans / span (ACCUMULATES — caller
///                         zeroes first)
/// \param autoIncludeLower if true, auto-add missing bands with ε ≤ ε_n to E
/// \return                 self-contained: one CGResult per requested
///                         direction (not requested → std::nullopt);
///                         grad: this direction's CGResult
auto solveRemainderCg(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    std::span<const int> excluded,
    GradPsi out,
    bool autoIncludeLower = false,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> CgResults;

auto solveRemainderCg(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    std::span<const int> excluded,
    std::span<const std::complex<double>> gradHPsiAlpha,
    std::span<      std::complex<double>> out,
    bool autoIncludeLower = false,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> CGResult;

// ===========================================================================
//  computePsiDerivative — the orchestrator
// ===========================================================================

/// Compute ∂ψ_nk/∂k_α, for every direction α requested in `out`.
///
/// The single state contr. / CG split is by ENERGY, not by band index
///
/// The gradient (∂H/∂k_α)|ψ_n⟩ is computed internally exactly once — ONE
/// batched ∂H/∂k evaluation for all requested directions — and reused by
/// both parts.  A final ψ_n-projection enforces the parallel-transport gauge
/// ⟨ψ_n|∂ψ_n/∂k_α⟩ = 0.
///
/// Guards: an empty request (all `out` spans empty) logs a warning and is a
/// no-op; every requested direction needs out.size() ≥ ng.  See solveRemainderCg /
/// addSingleStateContribution for the per-band guards applied on top.
///
/// \param h      Hamiltonian (must have k-gradient capability)
/// \param ikpt   k-point index (0-based)
/// \param iband  band index n (0-based; may be degenerate — see above for the
///               gauge the returned derivative then carries)
/// \param out    per-direction output spans, each size ≥ ng (zeroed
///               internally)
/// \param energyDegeneracyTol  gap (Hartree) below which the pair counts as
///               degenerate
/// \return       one CGResult per requested direction; a direction not
///               requested holds std::nullopt
auto computePsiDerivative(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    GradPsi out,
    double energyDegeneracyTol = DEFAULT_DEGENERACY_TOL
) -> CgResults;

} // export


// =============================================================================
//  Implementation
// =============================================================================

namespace {

/// The x/y/z span of a GradHPsi/GradPsi (aliases — same type) by axis index
/// (0/1/2) — the bridge between the named fields and per-axis loops.
/// Returns a REFERENCE so the member span can be reseated (the one caller
/// that needs it: computeGradHPsi's storage.view wiring); see the const
/// overload for why its counterpart returns by value instead.
auto axisSpan(GradHPsi& grad, int axis) -> std::span<std::complex<double>>& {
    switch (axis) {
        case 0: return grad.x;
        case 1: return grad.y;
        case 2: return grad.z;
        default:
            throw std::out_of_range(std::format(
                "axisSpan: axis {} out of range [0, 3)", axis));
    }
}

/// Const overload.  Returns the span BY VALUE, deliberately not as
/// `const std::span&`: the result is a self-contained {pointer, size}
/// copy, so once the call returns it no longer depends on `grad` at all —
/// a caller holding it need not track the GradHPsi it came from.  A
/// reference return would alias the parameter's member instead, adding a
/// second dangling mode the by-value form cannot exhibit: any use is UB
/// the moment the bound GradHPsi dies (`const auto& s =
/// axisSpan(temporary, 0)` leaves even s.size() UB).  What remains under
/// both forms is the universal span rule, which no return style touches:
/// the buffer's OWNER must outlive every use of the handle.
///
/// What by value gives up is reseating the member span — the non-const
/// overload's exclusive role (computeGradHPsi wires storage.view through
/// it).  Reads and writes THROUGH the returned handle are unaffected: a
/// span's const is shallow (`const std::span<T>` still yields `T&`), so
/// the copy aliases exactly the same elements.
auto axisSpan(const GradHPsi& grad, int axis) -> std::span<std::complex<double>> {
    switch (axis) {
        case 0: return grad.x;
        case 1: return grad.y;
        case 2: return grad.z;
        default:
            throw std::out_of_range(std::format(
                "axisSpan: axis {} out of range [0, 3)", axis));
    }
}

/// The CgResults slot for an axis index (0/1/2).
auto axisResult(CgResults& r, int axis) -> std::optional<CGResult>& {
    switch (axis) {
        case 0: return r.x;
        case 1: return r.y;
        case 2: return r.z;
        default:
            throw std::out_of_range(std::format(
                "axisResult: axis {} out of range [0, 3)", axis));
    }
}

/// cdot(a, b) = Σ_ig conj(a[ig])·b[ig] — the coefficient-vector conjugated
/// dot product.  NOT the wavefunction inner product: plane waves obey
/// ⟨G|G'⟩ = Ω·δ_GG', so the physical ⟨a|b⟩ = Ω·cdot(a, b) — call sites
/// multiply by Hamiltonian::cellVolume() explicitly.  Normalized file
/// wavefunctions satisfy ⟨ψ|ψ⟩ = 1; the raw cdot alone is the discrete
/// norm² ν = 1/Ω.
auto cdot(std::span<const std::complex<double>> a,
          std::span<const std::complex<double>> b) -> std::complex<double>
{
    std::complex<double> s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
        s += std::conj(a[i]) * b[i];
    return s;
}

// ---------------------------------------------------------------------------
//  Request / span-size checks of the two granularities
// ---------------------------------------------------------------------------

/// Has any requested direction in a GradPsi — a direction is requested if
/// its span is non-empty.  The self-contained multi-direction entry points
/// use it to detect an all-empty request.
auto hasAnyDirectionRequested(const GradPsi& sel) -> bool
{
    for (int c = 0; c < 3; ++c)
        if (!axisSpan(sel, c).empty()) return true;
    return false;
}

/// Log a warning for an all-empty multi-direction request before the caller
/// returns.  Kept separate from `hasAnyDirectionRequested` so the predicate
/// stays side-effect free.
auto warnIfEmptyRequest(const char* fn) -> void
{
    Logger::instance().log(
        LogLevel::Warn,
        "{}: warning: no direction requested (all GradPsi spans empty); "
        "returning without computation",
        fn);
}

/// Both spans of a per-direction kernel must hold ≥ ng coefficients.
auto checkSpanSizes(std::span<const std::complex<double>> gradHPsiAlpha,
                    std::span<std::complex<double>> out,
                    std::size_t ng, const char* fn) -> void
{
    if (gradHPsiAlpha.size() < ng)
        throw std::runtime_error(std::format(
            "{}: gradHPsiAlpha.size()={} < ng={}",
            fn, gradHPsiAlpha.size(), ng));
    if (out.size() < ng)
        throw std::runtime_error(std::format(
            "{}: out.size()={} < ng={}", fn, out.size(), ng));
}

// ---------------------------------------------------------------------------
//  Band set behind the CG premise: E(n) = {b : ε_b ≤ ε_n + tol}
// ---------------------------------------------------------------------------

/// The band set E(n) the CG premise demands: every band with
/// ε_b ≤ ε_n + energyDegeneracyTol — the target band itself, its degenerate
/// partners, and every lower band.  
///
/// Selected by ENERGY, never by band index: the EIGEN file
///
/// Two consumers keep the criterion in one place: computePsiDerivative
/// builds its excluded set E from it, and solveRemainderCg's
/// positive-definiteness guard reports (or auto-includes) the bands it
/// demands.  Returns indices in ascending order.
auto requiredExcludedBands(const Hamiltonian& h, int ikpt, int iband,
                           double energyDegeneracyTol) -> std::vector<int>
{
    const auto& eigen = h.eigen();
    const int nband = h.eigen().meta.nband;
    const double e_n = eigen[iband, ikpt];

    std::vector<int> bands;
    for (int ib = 0; ib < nband; ++ib)
        if (eigen[ib, ikpt] - e_n <= energyDegeneracyTol)
            bands.push_back(ib);
    return bands;
}

// ---------------------------------------------------------------------------
//  Batched gradient source behind every self-contained entry point
// ---------------------------------------------------------------------------

/// Owning storage for a batched H^α|ψ_n⟩ = (∂H/∂k_α)|ψ_n⟩ evaluation.
/// GradHPsi itself is a non-owning view protocol — the currency of the
/// H_psi operator interfaces — so a by-value result needs an owner beside
/// the view: `view` holds views into `vec`.  Self-referential: moving is
/// safe (a moved vector keeps its heap buffer, so the views stay valid),
/// but a COPY would leave the copy's `view` aliasing the original's
/// buffers — copy is deleted, the type is move-only.
struct GradHPsiStorage {
    GradHPsiStorage() = default;
    GradHPsiStorage(const GradHPsiStorage&) = delete;
    auto operator=(const GradHPsiStorage&) -> GradHPsiStorage& = delete;
    GradHPsiStorage(GradHPsiStorage&&) = default;
    auto operator=(GradHPsiStorage&&) -> GradHPsiStorage& = default;

    std::array<std::vector<std::complex<double>>, 3> vec;
    GradHPsi view{};
};

/// Compute H^α|ψ_n⟩ = (∂H/∂k_α)|ψ_n⟩ for every direction requested in
/// `request` (the caller's GradPsi output layout doubles as the direction
/// mask — a direction is requested if its span in `request` is non-empty)
/// — ONE batched H.gradient() call for all of them.  The nonlocal
/// pseudopotential shares its spherical-gradient work across x/y/z;
/// per-direction calls would repeat it.
///
/// The gradient operator ACCUMULATES into its output spans — vectors are
/// zero-initialized here.  The returned view's spans are exactly ng wide.
auto computeGradHPsi(const Hamiltonian& h, int ikpt, int iband,
                     const GradPsi& request)
    -> GradHPsiStorage
{
    auto psi_n_wg = h.wg().loadBand(ikpt, iband);
    auto psi_n = psi_n_wg.up;
    const auto ngs = psi_n.size();

    GradHPsiStorage storage;
    for (int c = 0; c < 3; ++c) {
        storage.vec[c].assign(ngs, std::complex<double>{0.0, 0.0});
        if (!axisSpan(request, c).empty())
            axisSpan(storage.view, c) = storage.vec[c];
    }
    h.gradient().at_k(ikpt)(psi_n, storage.view);
    return storage;
}

} // namespace


// =============================================================================
//  Primitive 1: single-state contribution
// =============================================================================

auto addSingleStateContribution(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    int ibandContributor,
    GradPsi out,
    double energyDegeneracyTol) -> void
{
    if (!hasAnyDirectionRequested(out)) {
        warnIfEmptyRequest("addSingleStateContribution");
        return;
    }
    // ONE batched gradient for every requested direction, then the
    // per-direction kernel on each — the overload split boundary is
    // gradient ownership, and the gradient operator is batch-evaluated.
    auto gradHPsi = computeGradHPsi(h, ikpt, iband, out);
    for (int c = 0; c < 3; ++c) {
        if (axisSpan(out, c).empty()) continue;
        addSingleStateContribution(h, ikpt, iband, ibandContributor,
                                   axisSpan(gradHPsi.view, c), axisSpan(out, c),
                                   energyDegeneracyTol);
    }
}

auto addSingleStateContribution(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    int ibandContributor,
    std::span<const std::complex<double>> gradHPsiAlpha,
    std::span<std::complex<double>> out,
    double energyDegeneracyTol) -> void
{
    const int nkpt  = h.wg().meta.nkpt;
    const int nband = h.wg().meta.nband;

    // --- Pair guards (independent of the direction request; all before any
    //     wavefunction load) ---
    if (ikpt < 0 || ikpt >= nkpt)
        throw std::runtime_error(std::format(
            "addSingleStateContribution: ikpt {} out of range [0, {})", ikpt, nkpt));
    if (iband < 0 || iband >= nband)
        throw std::runtime_error(std::format(
            "addSingleStateContribution: iband {} out of range [0, {})", iband, nband));
    if (ibandContributor < 0 || ibandContributor >= nband)
        throw std::runtime_error(std::format(
            "addSingleStateContribution: ibandContributor {} out of range [0, {})",
            ibandContributor, nband));

    const auto& eigen = h.eigen();
    double e_n = eigen[iband, ikpt];
    double e_c = eigen[ibandContributor, ikpt];
    if (std::abs(e_n - e_c) <= energyDegeneracyTol)
        throw std::runtime_error(std::format(
            "addSingleStateContribution: bands n'={} and n={} are degenerate "
            "at kpt={}: ε_{}({:.8f}) − ε_{}({:.8f}) = {:.2e}, within tolerance "
            "{:.1e} (the diagonal n' = n, gap 0, is rejected by this same "
            "condition)",
            ibandContributor, iband, ikpt, ibandContributor, e_c, iband, e_n,
            e_n - e_c, energyDegeneracyTol));

    // Load |ψ_n'⟩ and use the view immediately (no intervening loadBand).
    auto psi_np_wg = h.wg().loadBand(ikpt, ibandContributor);
    auto psi_np = psi_np_wg.up;
    auto ngs = psi_np.size();

    // --- Span-size checks (need ng, hence after the load) ---
    checkSpanSizes(gradHPsiAlpha, out, ngs, "addSingleStateContribution");

    // out[ig] += ⟨ψ_n'|H^α|ψ_n⟩ / (ε_n − ε_n') · ψ_n'[ig]
    // (⟨·|·⟩ is the physical inner product — cdot × Ω)
    double denom = e_n - e_c;   // positive for n' < n, negative for n' > n
    const double omega = h.cellVolume();
    auto o_a = out.first(ngs);
    std::complex<double> factor =
        cdot(psi_np, gradHPsiAlpha.first(ngs)) * omega / denom;
    for (std::size_t ig = 0; ig < ngs; ++ig)
        o_a[ig] += factor * psi_np[ig];
}


// =============================================================================
//  Primitive 2: CG remainder on the complement of an excluded band set
// =============================================================================

auto solveRemainderCg(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    std::span<const int> excluded,
    GradPsi out,
    bool autoIncludeLower,
    double energyDegeneracyTol) -> CgResults
{
    if (!hasAnyDirectionRequested(out)) {
        warnIfEmptyRequest("solveRemainderCg");
        return {};
    }
    // ONE batched gradient for every requested direction, then the
    // per-direction kernel on each (see the addSingleStateContribution
    // self-contained overload).
    auto gradHPsi = computeGradHPsi(h, ikpt, iband, out);
    CgResults results;
    for (int c = 0; c < 3; ++c) {
        if (axisSpan(out, c).empty()) continue;
        axisResult(results, c) = solveRemainderCg(
            h, ikpt, iband, excluded, axisSpan(gradHPsi.view, c),
            axisSpan(out, c), autoIncludeLower, energyDegeneracyTol);
    }
    return results;
}

auto solveRemainderCg(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    std::span<const int> excluded,
    std::span<const std::complex<double>> gradHPsiAlpha,
    std::span<std::complex<double>> out,
    bool autoIncludeLower,
    double energyDegeneracyTol) -> CGResult
{
    const int nkpt  = h.wg().meta.nkpt;
    const int nband = h.wg().meta.nband;

    // --- Index guards ---
    if (ikpt < 0 || ikpt >= nkpt)
        throw std::runtime_error(std::format(
            "solveRemainderCg: ikpt {} out of range [0, {})", ikpt, nkpt));
    if (iband < 0 || iband >= nband)
        throw std::runtime_error(std::format(
            "solveRemainderCg: iband {} out of range [0, {})", iband, nband));

    // The excluded set must belong to the data file's provided bands.
    for (int b : excluded)
        if (b < 0 || b >= nband)
            throw std::runtime_error(std::format(
                "solveRemainderCg: excluded band index {} out of range [0, {})",
                b, nband));

    // Deduplicate (duplicates would double-project in P̂_E).
    std::vector<int> excl(excluded.begin(), excluded.end());
    std::ranges::sort(excl);
    excl.erase(std::ranges::unique(excl).begin(), excl.end());

    // --- Positive-definiteness guard ---
    // E must cover all ib, which ε_ib ≤ ε_n 
    const auto& eigen = h.eigen();
    double e_n = eigen[iband, ikpt];
    std::vector<char> is_excluded(static_cast<std::size_t>(nband), 0);
    for (int b : excl)
        is_excluded[static_cast<std::size_t>(b)] = 1;

    std::vector<int> missing;
    for (int ib : requiredExcludedBands(h, ikpt, iband, energyDegeneracyTol))
        if (!is_excluded[static_cast<std::size_t>(ib)])
            missing.push_back(ib);

    if (!missing.empty()) {
        std::string missing_str;
        for (std::size_t i = 0; i < missing.size(); ++i) {
            if (i) missing_str += ", ";
            missing_str += std::to_string(missing[i]);
        }
        if (!autoIncludeLower) {
            throw std::runtime_error(std::format(
                "solveRemainderCg: excluded set does not cover band(s) [{}] with "
                "ε ≤ ε_{}(kpt={}) = {:.8f}; (H - ε_n) is not positive-definite on the complement. "
                "Add these bands to `excluded` or pass autoIncludeLower=true.",
                missing_str, iband, ikpt, e_n));
        }
        std::println("solveRemainderCg: kpt={}, band={}: auto-including {} missing "
                     "lower band(s): {}", ikpt, iband, missing.size(), missing_str);
        excl.insert(excl.end(), missing.begin(), missing.end());
        std::ranges::sort(excl);
        excl.erase(std::ranges::unique(excl).begin(), excl.end());
    }

    // --- Load |ψ_n⟩ and cache the excluded bands ---
    auto psi_n_wg = h.wg().loadBand(ikpt, iband);
    auto psi_n = psi_n_wg.up;
    const auto ng = psi_n.size();   // std::size_t

    // --- Span-size checks (need ng, hence after the load) ---
    checkSpanSizes(gradHPsiAlpha, out, ng, "solveRemainderCg");

    // Cache excluded bands' coefficients as copies: loadBand returns a view
    // into a FIFO cache that the next loadBand may evict, and the CG matvec
    // runs many times.  No per-band norm² is cached: under the ⟨ψ|ψ⟩ = 1
    // normalization the projector weights each band by Ω
    // (⟨ψ_b|v⟩ = Ω·cdot(ψ_b, v)), not by 1/cdot(ψ_b, ψ_b).
    std::vector<std::vector<std::complex<double>>> excluded_coeffs;
    excluded_coeffs.reserve(excl.size());
    for (int b : excl) {
        auto v = h.wg().loadBand(ikpt, b);
        excluded_coeffs.emplace_back(v.up.begin(), v.up.end());
    }

    auto h_callable = h.at_k(ikpt);   // H|·⟩ at this k-point (accumulates)

    const double omega = h.cellVolume();

    // P̂_E v = Σ_{b∈E} ⟨ψ_b|v⟩ · ψ_b — each ⟨ψ_b|v⟩ is the physical inner
    // product (cdot × Ω).  
    std::vector<std::complex<double>> proj_scratch(ng, 0.0);
    auto projectOntoExcluded = [&](std::span<const std::complex<double>> v,
                                   std::span<std::complex<double>> out_p)
    {
        std::fill(out_p.begin(), out_p.end(), std::complex<double>{0.0, 0.0});
        for (const auto& eb : excluded_coeffs) {
            std::complex<double> ov = cdot(eb, v) * omega;
            for (std::size_t ig = 0; ig < ng; ++ig)
                out_p[ig] += ov * eb[ig];
        }
    };

    // --- CG solve for this direction α ---
    // b = −H^α|ψ_n⟩ + P̂_E H^α|ψ_n⟩ = −Q̂_E H^α|ψ_n⟩ (b ∈ ran(Q̂_E)).  
    std::vector<std::complex<double>> rhs(ng);
    for (std::size_t ig = 0; ig < ng; ++ig)
        rhs[ig] = -gradHPsiAlpha[ig];
    projectOntoExcluded(gradHPsiAlpha.first(ng), proj_scratch);
    for (std::size_t ig = 0; ig < ng; ++ig)
        rhs[ig] += proj_scratch[ig];

    // matvec:  A·v = Q̂_E (H − ε_n)·v = (H − ε_n)·v − P̂_E ((H − ε_n)·v)
    // IMPORTANT: h_callable ACCUMULATES into its output span — zero first.
    auto matvec = [&](std::span<const std::complex<double>> v,
                      std::span<std::complex<double>> Av)
    {
        std::fill(Av.begin(), Av.end(), std::complex<double>{0.0, 0.0});
        h_callable(v, Av);
        for (std::size_t ig = 0; ig < ng; ++ig)
            Av[ig] -= e_n * v[ig];
        projectOntoExcluded(Av, proj_scratch);
        for (std::size_t ig = 0; ig < ng; ++ig)
            Av[ig] -= proj_scratch[ig];
    };

    std::vector<std::complex<double>> solution(ng, 0.0);
    auto info = solve_conjugate_gradient(matvec, rhs, solution, 1e-6, 1000);

    // solution x = Q̂_E x
    // (the operator restricted to ran(Q̂_E) is PD, so the in-range solution is
    // unique).
    projectOntoExcluded(solution, proj_scratch);
    for (std::size_t ig = 0; ig < ng; ++ig)
        solution[ig] -= proj_scratch[ig];

    auto o_a = out.first(ng);
    for (std::size_t ig = 0; ig < ng; ++ig)
        o_a[ig] += solution[ig];

    return info;
}


// =============================================================================
//  Orchestrator
// =============================================================================

auto computePsiDerivative(
    const Hamiltonian& h,
    int ikpt,
    int iband,
    GradPsi out,
    double energyDegeneracyTol) -> CgResults
{
    // `out` selects the requested directions; an all-empty request is a no-op.
    if (!hasAnyDirectionRequested(out)) {
        warnIfEmptyRequest("computePsiDerivative");
        return {};
    }

    // 1. ONE batched gradient for all requested directions — the nonlocal
    //    term's spherical-gradient work is shared across x/y/z.
    auto gradHPsi = computeGradHPsi(h, ikpt, iband, out);
    int ng = static_cast<int>(gradHPsi.vec[0].size());
    auto ngs = static_cast<std::size_t>(ng);

    // Span-size guards (need ng, hence after the gradient).
    for (int c = 0; c < 3; ++c) {
        auto o_a = axisSpan(out, c);
        if (!o_a.empty() && o_a.size() < ngs)
            throw std::runtime_error(std::format(
                "computePsiDerivative: out.size()={} < ng={}", o_a.size(), ng));
    }

    // 2. Zero the output regions (both primitives ACCUMULATE).
    for (int c = 0; c < 3; ++c) {
        if (axisSpan(out, c).empty()) continue;
        std::ranges::fill(axisSpan(out, c).first(ngs),
                          std::complex<double>{0.0, 0.0});
    }

    // 3. Band sets of the split — both read off EIGEN, never off band index
    //    order (the sorted-energy layout is a convenience for callers, not a
    //    premise here; only the CG primitive's guard used to enforce it):
    //      E = requiredExcludedBands — every band with ε_b ≤ ε_n + tol
    //      L ⊆ E — the bands with a strictly finite gap below, ε_b < ε_n − tol.

    std::vector<int> excluded =
        requiredExcludedBands(h, ikpt, iband, energyDegeneracyTol);
    const auto& eigen = h.eigen();
    const double e_n = eigen[iband, ikpt];
    std::vector<int> explicitSumBands;
    explicitSumBands.reserve(excluded.size());
    for (int ib : excluded)
        if (eigen[ib, ikpt] - e_n < -energyDegeneracyTol)
            explicitSumBands.push_back(ib);

    // 4. Explicit sum: Σ_{b ∈ L} via the single-state primitive — one call per
    //    (direction, band), all served by the batched gradient above.  (The
    //    per-direction split re-loads each |ψ_b⟩ once per direction; the
    //    WG cache absorbs it, and the CG stage below dominates anyway.)
    for (int c = 0; c < 3; ++c) {
        if (axisSpan(out, c).empty()) continue;
        for (int ib : explicitSumBands)
            addSingleStateContribution(h, ikpt, iband, ib,
                                       axisSpan(gradHPsi.view, c), axisSpan(out, c),
                                       energyDegeneracyTol);
    }

    // 5. CG remainder on Q̂_E = 1 − P̂_E with the energy-built E above.  E
    //    contains |ψ_n⟩ (ε_n − ε_n = 0 ≤ tol).
    CgResults results;
    for (int c = 0; c < 3; ++c) {
        if (axisSpan(out, c).empty()) continue;
        axisResult(results, c) = solveRemainderCg(
            h, ikpt, iband, excluded, axisSpan(gradHPsi.view, c),
            axisSpan(out, c),
            /*autoIncludeLower=*/false, energyDegeneracyTol);
    }

    // 6. *Parallel-transport gauge*: purge the spurious ψ_n-component.  The
    //    n' ≠ n expansion is orthogonal to ψ_n by construction for exactly
    //    orthogonal stored bands; data-level non-orthogonality
    //    (⟨ψ_n|ψ_{n'}⟩ ~ 1e-7·⟨ψ|ψ⟩) amplified through the spectral
    //    coefficients otherwise leaves |⟨ψ_n|∂ψ_n⟩|/⟨ψ_n|ψ_n⟩ at that level.
    {
        auto psi_n_wg = h.wg().loadBand(ikpt, iband);
        auto psi_n = psi_n_wg.up;
        const double omega = h.cellVolume();
        for (int c = 0; c < 3; ++c) {
            if (axisSpan(out, c).empty()) continue;
            auto o_a = axisSpan(out, c).first(ngs);
            std::complex<double> ov = cdot(psi_n, o_a) * omega;
            for (std::size_t ig = 0; ig < ngs; ++ig)
                o_a[ig] -= ov * psi_n[ig];
        }
    }

    return results;
}
