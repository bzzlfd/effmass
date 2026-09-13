// Test: Conjugate gradient solver  (solve_conjugate_gradient in math.linalg)
//
// Validates the CG implementation against small Hermitian positive-definite
// systems with known solutions.
//
// WORKING_DIRECTORY: ${CMAKE_SOURCE_DIR} (project root)

import std;
import math;


// -----------------------------------------------------------------------------
//  Helper:  check / near
// -----------------------------------------------------------------------------

auto check(bool cond, std::string_view msg) -> void {
    if (!cond) throw std::runtime_error(std::string("FAILED: ") + std::string(msg));
    std::println("  PASSED: {}", msg);
}

auto near(double a, double b, double eps = 1e-12) -> bool {
    return std::abs(a - b) < eps;
}


// -----------------------------------------------------------------------------
//  1.  Trivial 1×1 system:  A = [5], b = [10]  →  x = [2]
// -----------------------------------------------------------------------------

auto test_1x1() -> void {
    std::println("\n=== 1×1 CG ===");

    std::vector<std::complex<double>> A_data{5.0};
    auto matvec = [&](auto&& v, auto&& Av) {
        Av[0] = A_data[0] * v[0];
    };

    std::vector<std::complex<double>> b{10.0};
    std::vector<std::complex<double>> x{0.0};

    auto res = solve_conjugate_gradient(matvec, b, x, 1e-12, 100);

    check(res.converged, "converged");
    check(near(std::real(x[0]), 2.0, 1e-12), "x = 2");
    check(near(std::imag(x[0]), 0.0, 1e-12), "Im(x) = 0");
}


// -----------------------------------------------------------------------------
//  2.  2×2 real SPD system:
//       A = [[3, 1], [1, 3]]   b = [5, 7]
//       x = A⁻¹ b = [1, 2]
// -----------------------------------------------------------------------------

auto test_2x2() -> void {
    std::println("\n=== 2×2 CG ===");

    // A = [[3, 1], [1, 3]]  (SPD: eigenvalues 2, 4)
    std::vector<std::complex<double>> A{3.0, 1.0, 1.0, 3.0};
    int n = 2;
    auto matvec = [&](auto&& v, auto&& Av) {
        Av[0] = A[0] * v[0] + A[1] * v[1];
        Av[1] = A[2] * v[0] + A[3] * v[1];
    };

    std::vector<std::complex<double>> b{5.0, 7.0};
    std::vector<std::complex<double>> x{0.0, 0.0};

    auto res = solve_conjugate_gradient(matvec, b, x, 1e-12, 100);

    check(res.converged, "converged");
    check(near(std::real(x[0]), 1.0, 1e-10), "x₀ = 1");
    check(near(std::real(x[1]), 2.0, 1e-10), "x₁ = 2");
    check(near(std::imag(x[0]), 0.0, 1e-12), "Im(x₀) = 0");
    check(near(std::imag(x[1]), 0.0, 1e-12), "Im(x₁) = 0");
}


// -----------------------------------------------------------------------------
//  3.  3×3 real SPD system:
//       A = [[4, 1, 0], [1, 3, -1], [0, -1, 5]]   known solution x = [1, 2, 3]
//       b = A·x
// -----------------------------------------------------------------------------

auto test_3x3() -> void {
    std::println("\n=== 3×3 CG ===");

    std::vector<std::complex<double>> A{
        4.0,  1.0,  0.0,
        1.0,  3.0, -1.0,
        0.0, -1.0,  5.0
    };
    int n = 3;
    auto matvec = [&](auto&& v, auto&& Av) {
        for (int i = 0; i < n; ++i) {
            Av[i] = 0.0;
            for (int j = 0; j < n; ++j)
                Av[i] += A[i * n + j] * v[j];
        }
    };

    // x = [1, 2, 3]  →  b = [6, 4, 13]
    std::vector<std::complex<double>> b{6.0, 4.0, 13.0};
    std::vector<std::complex<double>> x{0.0, 0.0, 0.0};

    auto res = solve_conjugate_gradient(matvec, b, x, 1e-12, 200);

    check(res.converged, "converged");
    check(near(std::real(x[0]), 1.0, 1e-10), "x₀ = 1");
    check(near(std::real(x[1]), 2.0, 1e-10), "x₁ = 2");
    check(near(std::real(x[2]), 3.0, 1e-10), "x₂ = 3");
    check(near(std::imag(x[0]), 0.0, 1e-12), "Im(x₀) = 0");
}


// -----------------------------------------------------------------------------
//  4.  Complex 2×2 system:  A = [[3, 1+i], [1-i, 3]]  (Hermitian, SPD)
//       eigenvalues: 1, 5  → SPD
// -----------------------------------------------------------------------------

auto test_complex_2x2() -> void {
    std::println("\n=== Complex 2×2 CG ===");

    // A = [[3, 1+i], [1-i, 3]]
    std::complex<double> A00{3.0, 0.0}, A01{1.0, 1.0};
    std::complex<double> A10{1.0, -1.0}, A11{3.0, 0.0};
    int n = 2;

    auto matvec = [&](auto&& v, auto&& Av) {
        Av[0] = A00 * v[0] + A01 * v[1];
        Av[1] = A10 * v[0] + A11 * v[1];
    };

    // b = [2+1i, 3-2i]
    std::vector<std::complex<double>> b{{2.0, 1.0}, {3.0, -2.0}};
    std::vector<std::complex<double>> x{0.0, 0.0};

    auto res = solve_conjugate_gradient(matvec, b, x, 1e-12, 200);

    check(res.converged, "converged");

    // Verify A·x ≈ b
    std::vector<std::complex<double>> Ax(2, 0.0);
    matvec(x, Ax);
    check(near(std::real(Ax[0] - b[0]), 0.0, 1e-10) && near(std::imag(Ax[0] - b[0]), 0.0, 1e-10),
          "A·x ≈ b (row 0)");
    check(near(std::real(Ax[1] - b[1]), 0.0, 1e-10) && near(std::imag(Ax[1] - b[1]), 0.0, 1e-10),
          "A·x ≈ b (row 1)");
}


// -----------------------------------------------------------------------------
//  5.  Non-zero initial guess
// -----------------------------------------------------------------------------

auto test_initial_guess() -> void {
    std::println("\n=== Non-zero initial guess ===");

    std::vector<std::complex<double>> A{3.0, 1.0, 1.0, 3.0};
    int n = 2;
    auto matvec = [&](auto&& v, auto&& Av) {
        Av[0] = A[0] * v[0] + A[1] * v[1];
        Av[1] = A[2] * v[0] + A[3] * v[1];
    };

    std::vector<std::complex<double>> b{5.0, 7.0};
    std::vector<std::complex<double>> x{10.0, -5.0};  // far from solution [1, 2]

    auto res = solve_conjugate_gradient(matvec, b, x, 1e-12, 200);

    check(res.converged, "converged");
    check(near(std::real(x[0]), 1.0, 1e-10), "x₀ = 1");
    check(near(std::real(x[1]), 2.0, 1e-10), "x₁ = 2");
}


// -----------------------------------------------------------------------------
//  6.  Zero RHS → solution is zero
// -----------------------------------------------------------------------------

auto test_zero_rhs() -> void {
    std::println("\n=== Zero RHS ===");

    auto matvec = [&](auto&& v, auto&& Av) {
        Av[0] = 5.0 * v[0];
    };

    std::vector<std::complex<double>> b{0.0, 0.0};
    std::vector<std::complex<double>> x{42.0, 0.0};  // will be overwritten

    auto res = solve_conjugate_gradient(matvec, b, x, 1e-12, 100);

    check(res.converged, "converged");
    check(res.iterations == 0, "zero iterations");
    check(std::norm(x[0]) == 0.0, "x = 0");
}


// -----------------------------------------------------------------------------
//  main
// -----------------------------------------------------------------------------

auto main() -> int {
    try {
        test_1x1();
        test_2x2();
        test_3x3();
        test_complex_2x2();
        test_initial_guess();
        test_zero_rhs();
        std::println("\nAll CG tests passed!");
        return 0;
    } catch (const std::exception& e) {
        std::println("Error: {}", e.what());
        return 1;
    }
}
