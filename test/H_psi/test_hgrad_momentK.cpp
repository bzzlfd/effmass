// Test: ⟨ψ_i|∂H/∂k_α|ψ_j⟩  vs  OUT.momentK.{ikpt}.{ispin} file data
//
// PWmat's JOB=MOMENT writes OUT.momentK.{ikpt}.{ispin} per k-point, between the
// wavefunctions of the NONSCF run whose OUT.WG was copied to IN.WG.  Define the
// file matrices (this is what mk.mat[dir] below holds):
//
//      F_α[i][j] := cdot(i,j) in the file, α = x/y/z,  0-based i,j over bands
//
// What the file contains (established empirically against this test's data):
//
//      F_α[i][j]  =  i · ⟨ψ_i| ∂H/∂k_α |ψ_j⟩     (Cartesian k, Ha·bohr,
//                                                 Ω-normalized states)
//      M_α[i][j]  =  Ω Σ_G ψ_i*(G) (∂H/∂k_α|ψ_j)(G)   — computed below
//
// i.e. the file stores the k-GRADIENT of the full Hamiltonian, nonlocal
// pseudopotential INCLUDED.  This matters because the operator identity
//
//      ∂H/∂k_α  =  p̂_α + ∂V_NL/∂k_α      (p̂ = −i∇; kinetic part (k+G)_α)
//
// is exact, so ⟨p̂_α⟩ = ⟨∂H/∂k_α⟩ holds for ALL matrix elements only in the
// absence of V_NL; with a nonlocal pseudopotential they differ by the
// ⟨∂V_NL/∂k_α⟩ matrix elements.  The data rules out the "pure ⟨∇⟩, V_NL
// ignored" reading: least-squares fitting F against pure momentum
// i·P,  P[i][j] = Ω Σ_G ψ_i*(G) K_α(G) ψ_j(G),  gives residual ~3.3e-2 with
// |c| = 0.93, whereas the fit against i·M (incl. V_NL) gives ~2.4e-3 with
// |c| = 1.0004.  So the earlier "(V_NL ignored)" note was wrong; the file
// demonstrably contains the nonlocal contribution.  The remaining ~2.4e-3
// Frobenius residual is cross-implementation agreement of ∂V_NL/∂k (PWmat's
// β(q)/β′(q) interpolation etc. vs ours); garbage data (wrong wavefunctions)
// sits at ~1.0 instead.
//
// File format (Fortran sequential unformatted, all little-endian):
//   record 1: int32 mst, int32 ikpt(1-based), float64 akx, aky, akz
//   record 2..4: complex*16 cdot(mst, mst) for α = x/y/z
// Each record = 4-byte length + payload + repeated 4-byte length.  Fortran
// arrays are column-major, so the linear stream of record 2 is
//      cdot(1,1), cdot(2,1), …, cdot(mst,1), cdot(1,2), …, cdot(mst,mst)
// i.e. linear position L (0-based) holds element [i][j] with  i = L mod mst,
// j = L / mst  — read as "[i + j*mst]".  Our M is row-major [i*nband + j],
// hence the two different index expressions in the comparison.  Note the
// anti-Hermiticity check alone cannot detect a transposed reading (Fᵀ is
// anti-Hermitian whenever F is); the least-squares fit can, and it confirms
// cdot(i,j) = ⟨ψ_i|…|ψ_j⟩ (first/row index = bra band).
//
// Uses test/data_nonscf/ (OUT1.*, Si diamond 8-atom cubic cell, 7 k-pts).
// All 7 k-points yield the same residual to ~1e-4, so only a subset (Γ plus
// one generic k — enough signal even at Γ, where the fit runs over the
// non-vanishing off-diagonal elements) is checked by default; list all of
// KPTS_UNDER_TEST = {0,1,2,3,4,5,6} to cover the full mesh.
//
// WORKING_DIRECTORY: ${CMAKE_SOURCE_DIR} (project root)

import std;
import io;
import H_psi;

// ---------------------------------------------------------------------------
//  Minimal Fortran-unformatted reader for OUT.momentK.{ikpt}.{ispin}
// ---------------------------------------------------------------------------
struct MomentKData {
    int mst{};                                          // = nband
    int ikpt1{};                                        // 1-based, from file
    std::array<double, 3> ak{};                         // Cartesian k (Bohr⁻¹)
    std::array<std::vector<std::complex<double>>, 3> mat; // [dir][i + j*mst], column-major
};

namespace {

auto readRecord(std::FILE* fp, void* dst, std::size_t nbytes, const char* ctx) -> void {
    int len = 0;
    if (std::fread(&len, sizeof(int), 1, fp) != 1)
        throw std::runtime_error(std::string(ctx) + ": cannot read record marker");
    if (static_cast<std::size_t>(len) != nbytes)
        throw std::runtime_error(std::string(ctx) + ": record size mismatch: expected " +
                                 std::to_string(nbytes) + ", got " + std::to_string(len));
    if (std::fread(dst, 1, nbytes, fp) != nbytes)
        throw std::runtime_error(std::string(ctx) + ": read failed");
    int len2 = 0;
    if (std::fread(&len2, sizeof(int), 1, fp) != 1 || len2 != len)
        throw std::runtime_error(std::string(ctx) + ": trailing record marker mismatch");
}

auto readMomentK(const std::string& path) -> MomentKData {
    auto* fp = std::fopen(path.c_str(), "rb");
    if (!fp) throw std::runtime_error("cannot open " + path);

    MomentKData d;
    try {
        struct { int mst, ikpt1; double ak[3]; } hdr{};
        readRecord(fp, &hdr, sizeof(hdr), "momentK header");
        d.mst = hdr.mst;
        d.ikpt1 = hdr.ikpt1;
        d.ak = {hdr.ak[0], hdr.ak[1], hdr.ak[2]};

        std::size_t n = static_cast<std::size_t>(d.mst) * static_cast<std::size_t>(d.mst);
        for (int dir = 0; dir < 3; ++dir) {
            std::vector<std::complex<double>> raw(n);
            readRecord(fp, raw.data(), n * sizeof(std::complex<double>), "momentK matrix");
            d.mat[dir] = std::move(raw);
        }
    } catch (...) {
        std::fclose(fp);
        throw;
    }
    std::fclose(fp);
    return d;
}

} // namespace

auto main() -> int {
    // =========================================================================
    // 1. Load data
    // =========================================================================
    Hamiltonian h("test/data_nonscf");
    h.loadGKK("OUT1.GKK");
    h.loadWG("OUT1.WG");
    h.loadVR("IN.VR");
    h.loadATOM("atom.config");
    h.loadNCPP("Si.SG15.PBE.UPF");
    h.loadEIGEN("OUT1.EIGEN");
    h.finalize({ExtendedCheck::NCPPAtomCoverage},
               static_cast<std::uint64_t>(PSPFeature::Nonlocal)
             | static_cast<std::uint64_t>(PSPFeature::DBetaq));

    const auto& eigen = h.eigen();
    auto& gkk  = h.gkk();
    auto& wg   = h.wg();
    int nkpt   = eigen.meta.nkpt;    // 7
    int nband  = eigen.meta.nband;   // 26
    double volume = gkk.meta.lattice.volume();
    auto A = gkk.meta.lattice.A();  // simple-cubic cell (Bohr)
    double alat = std::sqrt(A[0][0] * A[0][0] + A[0][1] * A[0][1] + A[0][2] * A[0][2]);

    // =========================================================================
    // 2. Tolerances
    // =========================================================================
    double constexpr TOL_HEADER  = 1.0e-9;  // |ak − EIGEN kpt_vec|  (Bohr⁻¹)
    double constexpr TOL_ANTIHERM = 1.0e-9; // max|F+F†| / max|F|
    // Cross-implementation agreement: residual ~2.4e-3 (their nonlocal-momentum
    // discretization vs ours); garbage data (wrong wavefunctions) sits at ~1.0.
    double constexpr TOL_RESID    = 1.0e-2; // ||F − c·(i·M)||_F / ||F||_F  per direction
    double constexpr TOL_ARG_REAL = 1.0e-3; // min(|arg c|, |arg c ∓ π|)
    double constexpr TOL_C        = 0.01;   // ||c|−1|: Cartesian k, Ha·bohr, Ω-normalized

    // =========================================================================
    // 3. Per-k-point comparison
    // =========================================================================
    struct KptResult {
        int ikpt;
        bool header_ok, antiherm_ok, resid_ok;
        double resid[3];
        double c_abs, c_arg;
        double m_herm;  // our M Hermiticity residual (internal sanity)
    };
    std::vector<KptResult> results;
    bool all_ok = true;

    std::println("momentK consistency test (OUT1.momentK.*.1 vs Hamiltonian.gradient)");
    std::println("  data : test/data_nonscf/ (Si, 8-atom cubic cell, {} k-pts, {} bands)", nkpt, nband);
    std::println("  relation under test:  F_α = c·(i·M_α),  M_α = ⟨ψ_i|∂H/∂k_α|ψ_j⟩ (Ω-normalized)");
    std::println("  tolerances: header {:.0e}, anti-Herm {:.0e}, residual {:.0e}, arg(c) real {:.0e}, ||c|−1| < {:.0e}\n",
                 TOL_HEADER, TOL_ANTIHERM, TOL_RESID, TOL_ARG_REAL, TOL_C);

    // ~3 s per k-point, all k-points statistically identical → Γ + one generic k
    std::vector<int> const KPTS_UNDER_TEST = {0, 3};
    for (int ikpt : KPTS_UNDER_TEST) {
        auto mk = readMomentK(std::format("test/data_nonscf/OUT1.momentK.{:03d}.1", ikpt + 1));

        // --- a. header checks --------------------------------------------------
        double dak = std::hypot(mk.ak[0] - eigen.kpt_vec[ikpt].x,
                                mk.ak[1] - eigen.kpt_vec[ikpt].y,
                                mk.ak[2] - eigen.kpt_vec[ikpt].z);
        bool header_ok = (mk.mst == nband) && (mk.ikpt1 == ikpt + 1) && (dak < TOL_HEADER);

        // --- b. anti-Hermiticity of F (∇ without −i is anti-Hermitian) ---------
        double maxF = 0.0, maxAntiHerm = 0.0;
        for (int dir = 0; dir < 3; ++dir)
            for (int i = 0; i < nband; ++i)
                for (int j = 0; j < nband; ++j) {
                    auto fij = mk.mat[dir][static_cast<std::size_t>(i + j * nband)];
                    auto fji = mk.mat[dir][static_cast<std::size_t>(j + i * nband)];
                    maxF = std::max(maxF, std::abs(fij));
                    maxAntiHerm = std::max(maxAntiHerm, std::abs(fij + std::conj(fji)));
                }
        bool antiherm_ok = (maxAntiHerm <= TOL_ANTIHERM * maxF);

        // --- c. our matrices M[dir][i*nband + j] --------------------------------
        auto grad_op = h.gradient().at_k(ikpt);
        int ng = grad_op.dim();

        std::vector<std::vector<std::complex<double>>> psis(static_cast<std::size_t>(nband));
        for (int n = 0; n < nband; ++n) {
            auto view = wg.loadBand(ikpt, n);
            psis[static_cast<std::size_t>(n)].assign(view.up.begin(), view.up.end());
        }

        std::array<std::vector<std::complex<double>>, 3> M;
        for (auto& m : M) m.assign(static_cast<std::size_t>(nband) * nband, {0.0, 0.0});

        for (int j = 0; j < nband; ++j) {
            std::vector<std::complex<double>> dx(static_cast<std::size_t>(ng), {0.0, 0.0});
            std::vector<std::complex<double>> dy(static_cast<std::size_t>(ng), {0.0, 0.0});
            std::vector<std::complex<double>> dz(static_cast<std::size_t>(ng), {0.0, 0.0});
            grad_op(psis[static_cast<std::size_t>(j)], GradHPsi{dx, dy, dz});

            std::array<std::span<std::complex<double>>, 3> dd = {dx, dy, dz};
            for (int dir = 0; dir < 3; ++dir)
                for (int i = 0; i < nband; ++i) {
                    std::complex<double> s = 0.0;
                    for (int ig = 0; ig < ng; ++ig)
                        s += std::conj(psis[static_cast<std::size_t>(i)][static_cast<std::size_t>(ig)])
                           * dd[dir][static_cast<std::size_t>(ig)];
                    M[dir][static_cast<std::size_t>(i * nband + j)] = s * volume;
                }
        }

        // internal sanity: M must be Hermitian
        double m_herm = 0.0, maxM = 0.0;
        for (int dir = 0; dir < 3; ++dir)
            for (int i = 0; i < nband; ++i)
                for (int j = 0; j < nband; ++j) {
                    auto mij = M[dir][static_cast<std::size_t>(i * nband + j)];
                    auto mji = M[dir][static_cast<std::size_t>(j * nband + i)];
                    m_herm = std::max(m_herm, std::abs(mij - std::conj(mji)));
                    maxM = std::max(maxM, std::abs(mij));
                }

        // --- d. fit F_α ≈ c·(i·M_α): single complex c per direction -------------
        // least squares c = ⟨iM, F⟩ / ⟨iM, iM⟩ ; residual = ||F − c·iM||/||F||
        bool resid_ok = true;
        double resid[3] = {0, 0, 0};
        std::complex<double> c_fit[3] = {{0, 0}, {0, 0}, {0, 0}};
        for (int dir = 0; dir < 3; ++dir) {
            std::complex<double> num = 0.0;
            double den = 0.0, f2 = 0.0;
            for (int i = 0; i < nband; ++i)
                for (int j = 0; j < nband; ++j) {
                    auto imij = std::complex<double>(0.0, 1.0)
                              * M[dir][static_cast<std::size_t>(i * nband + j)];
                    auto fij = mk.mat[dir][static_cast<std::size_t>(i + j * nband)];
                    num += std::conj(imij) * fij;
                    den += std::norm(imij);
                    f2 += std::norm(fij);
                }
            c_fit[dir] = num / den;
            double res2 = 0.0;
            for (int i = 0; i < nband; ++i)
                for (int j = 0; j < nband; ++j) {
                    auto imij = std::complex<double>(0.0, 1.0)
                              * M[dir][static_cast<std::size_t>(i * nband + j)];
                    auto fij = mk.mat[dir][static_cast<std::size_t>(i + j * nband)];
                    res2 += std::norm(fij - c_fit[dir] * imij);
                }
            resid[dir] = std::sqrt(res2 / f2);
            double a = std::arg(c_fit[dir]);
            double arg_err = std::min({std::abs(a),
                                       std::abs(a - std::numbers::pi),
                                       std::abs(a + std::numbers::pi)});
            resid_ok = resid_ok && (resid[dir] < TOL_RESID) && (arg_err < TOL_ARG_REAL)
                    && (std::abs(std::abs(c_fit[dir]) - 1.0) < TOL_C);
        }

        results.push_back({ikpt, header_ok, antiherm_ok, resid_ok,
                           {resid[0], resid[1], resid[2]},
                           std::abs(c_fit[0]), std::arg(c_fit[0]), m_herm / (maxM + 1e-300)});
        all_ok = all_ok && header_ok && antiherm_ok && resid_ok;

        // --- e. per-kpt report --------------------------------------------------
        std::println("kpt {}: header {} (|Δak|={:.1e})  anti-Herm {} ({:.1e})  M-Herm ({:.1e})  residual x/y/z = {:.2e}/{:.2e}/{:.2e}  {}",
                     ikpt,
                     header_ok ? "✓" : "✗", dak,
                     antiherm_ok ? "✓" : "✗", maxAntiHerm / (maxF + 1e-300),
                     m_herm / (maxM + 1e-300),
                     resid[0], resid[1], resid[2],
                     resid_ok ? "✓" : "✗");
        if (!resid_ok) {
            std::println("        fitted c (dir x): |c|={:.4e}  arg(c)={:+.4f} rad", std::abs(c_fit[0]), std::arg(c_fit[0]));
            std::println("        max|F|={:.3e}  max|M|={:.3e}  (consistent data: F ≈ i·c·M with one c; |c|≈{:.3e}·2π/a, |c|·Ω≈{:.3e})",
                         maxF, maxM,
                         std::abs(c_fit[0]) / (2.0 * std::numbers::pi / alat),
                         std::abs(c_fit[0]) * volume);
            // sample entries: diagonal (HF derivative) and one off-diagonal
            for (auto [i, j] : std::initializer_list<std::pair<int, int>>{{0, 0}, {1, 1}, {0, 1}}) {
                auto fij = mk.mat[0][static_cast<std::size_t>(i + j * nband)];
                auto mij = M[0][static_cast<std::size_t>(i * nband + j)];
                std::println("        [{:2d},{:2d}]x  F=({:+10.3e},{:+10.3e}i)  M=({:+10.3e},{:+10.3e}i)",
                             i, j, fij.real(), fij.imag(), mij.real(), mij.imag());
            }
        }
    }

    // =========================================================================
    // 4. Summary
    // =========================================================================
    std::println("{}", std::string(110, '-'));
    double c_min = 1e300, c_max = 0.0, res_max = 0.0;
    for (const auto& r : results) {
        c_min = std::min(c_min, r.c_abs);
        c_max = std::max(c_max, r.c_abs);
        res_max = std::max({res_max, r.resid[0], r.resid[1], r.resid[2]});
    }
    if (all_ok) {
        std::println("ALL {} tested k-points PASSED ✓   max residual = {:.1e}, fitted c ∈ [{:.4f}, {:.4f}]",
                     results.size(), res_max, c_min, c_max);
        std::println("Convention: OUT.momentK stores i·⟨ψ_i|∂H/∂k_α|ψ_j⟩ — Cartesian k, Ha·bohr, Ω-normalized states.");
        return 0;
    }

    std::println("FAILED ✗ — momentK matrices deviate from c·(i·⟨ψ_i|∂H/∂k_α|ψ_j⟩).");
    std::println(R"(Diagnosis guide:
  * residual ≈ 1 with dense ~uniformly-large matrices, or arg(c) far from 0/π:
    the file was likely generated with wavefunctions that are NOT this OUT1.WG
    run's eigenstates (check the MOMENT run: IN.WG must be byte-identical to the
    NONSCF OUT.WG, same node count; compare MOMENT's own OUT.WG against it).
  * residual small but |c| ≠ 1 (e.g. |c| ≈ 2π/a → fractional k, |c| ≈ 1/Ω →
    unit-normalized states): normalization/coordinate convention changed —
    update TOL_C and the convention note above.
  * residual ~1e-3..1e-2 with correct structure: acceptable cross-implementation
    agreement of the nonlocal-momentum treatment.)");
    return 1;
}
