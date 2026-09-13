export module math.linalg;

import std;
export import utils.array2d;

export {
    struct DiagonalizeResult {
        std::vector<double> eigenvalues;
        array2d<double> eigenvectors;   // row i ↔ eigenvector i
        bool converged = false;
    };

    auto diagonalize_jacobi(std::span<const double> matrix, int n) -> DiagonalizeResult;

    struct CGResult {
        bool converged = false;
        int iterations = 0;
        double residual_norm = 0.0;
    };

    // Solve A·x = b by conjugate gradient for a Hermitian positive-definite A.
    //
    //   matvec — callable object computing the matrix-vector product A·v:
    //            matvec(v, Av) writes A·v into the output span Av.
    //            v and Av are spans of complex<double> of length n.
    //   b      — right-hand side vector.
    //   x      — initial guess on entry; overwritten with the solution.
    template<typename MatVecCallable>
    auto solve_conjugate_gradient(
        MatVecCallable&& matvec,
        std::span<const std::complex<double>> b,
        std::span<std::complex<double>> x,
        double tol = 1e-10,
        int max_iter = 1000
    ) -> CGResult;
}


namespace {

constexpr double eps = 1e-15;
constexpr int max_sweeps = 50;

auto jacobi_rotate(std::span<double> a, std::span<double> v, int n) -> bool {
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_off = 0.0;
        for (int i = 0; i < n - 1; ++i)
            for (int j = i + 1; j < n; ++j)
                max_off = std::max(max_off, std::abs(a[static_cast<std::size_t>(i) * n + j]));

        if (max_off < eps) return true;

        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                auto& apq = a[static_cast<std::size_t>(p) * n + q];
                if (std::abs(apq) < eps) continue;

                auto theta = (a[static_cast<std::size_t>(q) * n + q]
                            - a[static_cast<std::size_t>(p) * n + p])
                            / (2.0 * apq);
                auto t = std::copysign(1.0, theta)
                       / (std::abs(theta) + std::sqrt(1.0 + theta * theta));
                auto c = 1.0 / std::sqrt(1.0 + t * t);
                auto s = t * c;

                auto app = a[static_cast<std::size_t>(p) * n + p];
                auto aqq = a[static_cast<std::size_t>(q) * n + q];
                a[static_cast<std::size_t>(p) * n + p] = app - t * apq;
                a[static_cast<std::size_t>(q) * n + q] = aqq + t * apq;
                apq = 0.0;
                a[static_cast<std::size_t>(q) * n + p] = 0.0;

                auto n_sz = static_cast<std::size_t>(n);
                auto pp = static_cast<std::size_t>(p);
                auto qq = static_cast<std::size_t>(q);
                for (std::size_t i = 0; i < n_sz; ++i) {
                    if (i == pp || i == qq) continue;
                    auto api = a[i * n_sz + pp];
                    auto aqi = a[i * n_sz + qq];
                    auto n_api = c * api - s * aqi;
                    auto n_aqi = s * api + c * aqi;
                    a[i * n_sz + pp] = n_api;
                    a[i * n_sz + qq] = n_aqi;
                    a[pp * n_sz + i] = n_api;
                    a[qq * n_sz + i] = n_aqi;
                }

                for (std::size_t i = 0; i < n_sz; ++i) {
                    auto vip = v[i * n_sz + pp];
                    auto viq = v[i * n_sz + qq];
                    v[i * n_sz + pp] = c * vip - s * viq;
                    v[i * n_sz + qq] = s * vip + c * viq;
                }
            }
        }
    }
    return false;
}

} // anonymous namespace


auto diagonalize_jacobi(std::span<const double> matrix, int n) -> DiagonalizeResult {
    auto n_sz = static_cast<std::size_t>(n);
    std::vector<double> a(matrix.begin(), matrix.end());
    std::vector<double> v(n_sz * n_sz, 0.0);
    for (std::size_t i = 0; i < n_sz; ++i) v[i * n_sz + i] = 1.0;

    bool conv = jacobi_rotate(a, v, n);

    // Sort eigenvalues ascending and permute eigenvectors
    std::vector<std::size_t> idx(n_sz);
    std::iota(idx.begin(), idx.end(), std::size_t{0});
    std::ranges::sort(idx, [&](auto i, auto j) {
        return a[i * n_sz + i] < a[j * n_sz + j];
    });

    std::vector<double> eigenvalues(n_sz);
    array2d<double> eigvecs(n_sz, n_sz);
    for (std::size_t j = 0; j < n_sz; ++j) {
        eigenvalues[j] = a[idx[j] * n_sz + idx[j]];
        for (std::size_t i = 0; i < n_sz; ++i) {
            eigvecs[j, i] = v[i * n_sz + idx[j]];
        }
    }

    return {std::move(eigenvalues), std::move(eigvecs), conv};
}


// =============================================================================
//  Conjugate Gradient  —  solve A·x = b for Hermitian positive-definite A
// =============================================================================

template<typename MatVecCallable>
auto solve_conjugate_gradient(
    MatVecCallable&& matvec,
    std::span<const std::complex<double>> b,
    std::span<std::complex<double>> x,
    double tol,
    int max_iter
) -> CGResult
{
    int n = static_cast<int>(b.size());
    if (n == 0) return {true, 0, 0.0};

    double b_norm2 = 0.0;
    for (int i = 0; i < n; ++i)
        b_norm2 += std::norm(b[i]);

    // If RHS is zero, solution is zero
    if (b_norm2 == 0.0) {
        std::fill(x.begin(), x.end(), std::complex<double>{0.0, 0.0});
        return {true, 0, 0.0};
    }

    // Allocate working vectors
    std::vector<std::complex<double>> r(static_cast<std::size_t>(n));
    std::vector<std::complex<double>> p(static_cast<std::size_t>(n));
    std::vector<std::complex<double>> Ap(static_cast<std::size_t>(n));

    // r₀ = b - A·x₀
    matvec(x, Ap);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - Ap[i];

    // p₀ = r₀
    std::copy(r.begin(), r.end(), p.begin());

    double r_norm2 = 0.0;
    for (int i = 0; i < n; ++i)
        r_norm2 += std::norm(r[i]);

    int iter = 0;
    for (; iter < max_iter; ++iter) {
        double residual = std::sqrt(r_norm2 / b_norm2);
        if (residual < tol) {
            return {true, iter, residual};
        }

        // α = ⟨r, r⟩ / Re⟨p, A·p⟩
        matvec(p, Ap);

        std::complex<double> pAp = 0.0;
        for (int i = 0; i < n; ++i)
            pAp += std::conj(p[i]) * Ap[i];

        double alpha = r_norm2 / std::real(pAp);

        // x = x + α·p
        // r = r - α·A·p
        double new_r_norm2 = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            new_r_norm2 += std::norm(r[i]);
        }

        double beta = new_r_norm2 / r_norm2;
        r_norm2 = new_r_norm2;

        // p = r + β·p
        for (int i = 0; i < n; ++i)
            p[i] = r[i] + beta * p[i];
    }

    double residual = std::sqrt(r_norm2 / b_norm2);
    return {false, iter, residual};
}
