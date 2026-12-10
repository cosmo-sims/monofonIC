// This file is part of monofonIC (MUSIC2)
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2020 by Oliver Hahn
//
// monofonIC is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// monofonIC is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

// Unit test for the dealiased convolutions in convolution.hh.
//
// Every BaseConvolver entry point is compared against a brute-force truncated
// convolution sum, evaluated directly in Fourier space without FFTs:
//
//     H(k) = N^{-3/2} sum_{k1} A(k1) B(k-k1),
//     H(k) = N^{-3} sum_{k1,k2} A(k1) B(k2) C(k-k1-k2)   (three fields),
//
// where k and the wave numbers of the input fields run over the retained
// modes |k_i| < N/2 (Nyquist planes excluded on input and zero on output). The random input fields
// contain power at all wave numbers, so any aliasing shows up as an error.
//
// Usage: test_convolver [N] [tolerance]      (N even)

#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

#include <general.hh>
#include <grid_fft.hh>
#include <convolution.hh>
#include <operators.hh>

namespace CONFIG
{
    int MPI_thread_support = -1;
    int MPI_task_rank = 0;
    int MPI_task_size = 1;
    bool MPI_ok = false;
    bool MPI_threads_ok = false;
    bool FFTW_threads_ok = false;
    int num_threads = 1;
}

size_t global_mem_high_mark = 0, local_mem_high_mark = 0;

using cplx = std::complex<double>;

namespace
{
    int N = 8;

    // signed wave number of FFT index i (Nyquist stays +N/2)
    int swn(size_t i) { return (int(i) > N / 2) ? int(i) - N : int(i); }
    bool retained(int k) { return std::abs(k) < N / 2; }

    // full spectrum, indexed by signed wave numbers in (-N/2, N/2)
    struct spectrum
    {
        std::vector<cplx> d;
        spectrum() : d(size_t(N) * N * N, 0.0) {}
        cplx &operator()(int kx, int ky, int kz) { return d[((size_t((kx + N) % N) * N) + size_t((ky + N) % N)) * N + size_t((kz + N) % N)]; }
        cplx operator()(int kx, int ky, int kz) const { return d[((size_t((kx + N) % N) * N) + size_t((ky + N) % N)) * N + size_t((kz + N) % N)]; }
    };

    template <typename F>
    void for_retained(F f)
    {
        for (int kx = -N / 2 + 1; kx < N / 2; ++kx)
            for (int ky = -N / 2 + 1; ky < N / 2; ++ky)
                for (int kz = -N / 2 + 1; kz < N / 2; ++kz)
                    f(kx, ky, kz);
    }

    // spectrum of a deterministic random real field with symmetric 1/sqrt(N^3) normalisation,
    // identical on all MPI tasks (separable DFT)
    spectrum random_spectrum(unsigned seed)
    {
        std::mt19937_64 rng(seed);
        std::normal_distribution<double> gauss(0.0, 1.0);
        std::vector<cplx> f(size_t(N) * N * N);
        for (auto &v : f)
            v = gauss(rng);

        auto dft_axis = [&](int axis) {
            std::vector<cplx> g(f.size(), 0.0);
            const size_t stride[3] = {size_t(N) * N, size_t(N), 1};
            for (size_t idx = 0; idx < f.size(); ++idx)
            {
                const size_t i = (idx / stride[axis]) % N;
                const size_t base = idx - i * stride[axis];
                for (int k = 0; k < N; ++k)
                    g[base + k * stride[axis]] += f[idx] * std::polar(1.0, -2.0 * M_PI * double(k) * double(i) / N);
            }
            f.swap(g);
        };
        dft_axis(0);
        dft_axis(1);
        dft_axis(2);

        spectrum s;
        const double norm = 1.0 / std::sqrt(double(N) * N * N);
        for (size_t idx = 0; idx < f.size(); ++idx)
            s.d[idx] = f[idx] * norm;
        return s;
    }

    // apply a k-space operator to all retained modes, zero all others (incl. Nyquist)
    spectrum apply(const spectrum &a, std::function<cplx(int, int, int)> op)
    {
        spectrum r;
        for_retained([&](int kx, int ky, int kz) { r(kx, ky, kz) = op(kx, ky, kz) * a(kx, ky, kz); });
        return r;
    }

    // brute force truncated convolution
    spectrum convolve(const spectrum &a, const spectrum &b)
    {
        spectrum r;
        const double norm = 1.0 / std::sqrt(double(N) * N * N);
        for_retained([&](int kx, int ky, int kz) {
            cplx sum = 0.0;
            for_retained([&](int qx, int qy, int qz) {
                const int px = kx - qx, py = ky - qy, pz = kz - qz;
                if (retained(px) && retained(py) && retained(pz))
                    sum += a(qx, qy, qz) * b(px, py, pz);
            });
            r(kx, ky, kz) = sum * norm;
        });
        return r;
    }

    // brute force truncated convolution of three fields, H(k) = N^{-3} sum_{k1,k2} A(k1) B(k2) C(k-k1-k2).
    // The partial sum A*B is kept for all wave numbers |q_i| <= 2K that it can contain (K = N/2-1),
    // truncating it to the retained modes before multiplying with C would lose contributions.
    spectrum convolve3(const spectrum &a, const spectrum &b, const spectrum &c)
    {
        const int E = 2 * (N / 2 - 1), W = 2 * E + 1;
        std::vector<cplx> ab(size_t(W) * W * W, 0.0);
        auto idx = [&](int qx, int qy, int qz) { return (size_t(qx + E) * W + size_t(qy + E)) * W + size_t(qz + E); };
        for (int qx = -E; qx <= E; ++qx)
            for (int qy = -E; qy <= E; ++qy)
                for (int qz = -E; qz <= E; ++qz)
                {
                    cplx sum = 0.0;
                    for_retained([&](int px, int py, int pz) {
                        if (retained(qx - px) && retained(qy - py) && retained(qz - pz))
                            sum += a(px, py, pz) * b(qx - px, qy - py, qz - pz);
                    });
                    ab[idx(qx, qy, qz)] = sum;
                }

        spectrum r;
        const double norm = 1.0 / (double(N) * N * N);
        for_retained([&](int kx, int ky, int kz) {
            cplx sum = 0.0;
            for_retained([&](int px, int py, int pz) { sum += ab[idx(kx - px, ky - py, kz - pz)] * c(px, py, pz); });
            r(kx, ky, kz) = sum * norm;
        });
        return r;
    }

    // load a spectrum into the local part of a k-space grid (L = 2 pi, so k = integer wave number)
    void load(Grid_FFT<real_t> &g, const spectrum &s)
    {
        g.FourierTransformForward(false);
        for (size_t i = 0; i < g.size(0); ++i)
            for (size_t j = 0; j < g.size(1); ++j)
                for (size_t k = 0; k < g.size(2); ++k)
                {
                    auto k3 = g.get_k3(i, j, k);
                    g.kelem(i, j, k) = ccomplex_t(s(swn(k3[0]), swn(k3[1]), swn(k3[2])));
                }
    }

    // |x - ref|, or the largest double if that is not finite. std::max ignores NaN, and isnan
    // cannot be relied on since the code is built with -ffast-math, hence the test of the bits
    double absdiff(cplx x, cplx ref)
    {
        const double d = std::abs(x - ref);
        std::uint64_t u;
        std::memcpy(&u, &d, sizeof(u));
        return (((u >> 52) & 0x7ff) == 0x7ff) ? std::numeric_limits<double>::max() : d;
    }

    // max |g - s| / max |s| over all tasks
    double rel_error(Grid_FFT<real_t> &g, const spectrum &s)
    {
        double maxdiff = 0.0, maxval = 0.0;
        for (size_t i = 0; i < g.size(0); ++i)
            for (size_t j = 0; j < g.size(1); ++j)
                for (size_t k = 0; k < g.size(2); ++k)
                {
                    auto k3 = g.get_k3(i, j, k);
                    const int kx = swn(k3[0]), ky = swn(k3[1]), kz = swn(k3[2]);
                    const cplx ref = (retained(kx) && retained(ky) && retained(kz)) ? s(kx, ky, kz) : cplx(0.0);
                    maxdiff = std::max(maxdiff, absdiff(cplx(g.kelem(i, j, k)), ref));
                    maxval = std::max(maxval, std::abs(ref));
                }
#if defined(USE_MPI)
        MPI_Allreduce(MPI_IN_PLACE, &maxdiff, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &maxval, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
        return (maxval > 0.0) ? maxdiff / maxval : maxdiff; // absolute error if the reference vanishes (e.g. N=2)
    }
} // namespace

static bool run_tests(double tol)
{
    const size_t n = size_t(N);
    const real_t L = real_t(2.0 * M_PI);
    Grid_FFT<real_t> a({n, n, n}, {L, L, L}), b({n, n, n}, {L, L, L}), c({n, n, n}, {L, L, L});
    Grid_FFT<real_t> out({n, n, n}, {L, L, L});

    OrszagConvolver<real_t> Conv({n, n, n}, {L, L, L});

    const spectrum A = random_spectrum(1), B = random_spectrum(2), C = random_spectrum(3), G = random_spectrum(4);
    load(a, A);
    load(b, B);
    load(c, C);

    auto d = [](int dim) { return [dim](int kx, int ky, int kz) { const int kk[3] = {kx, ky, kz}; return cplx(0.0, kk[dim]); }; };
    auto dd = [](int d1, int d2) { return [d1, d2](int kx, int ky, int kz) { const int kk[3] = {kx, ky, kz}; return cplx(-double(kk[d1]) * kk[d2]); }; };
    auto one = [](int, int, int) { return cplx(1.0); };

    bool ok = true;
    auto check = [&](const std::string &name, const spectrum &expected) {
        const double err = rel_error(out, expected);
        const bool pass = (err < tol);
        ok = ok && pass;
        if (CONFIG::MPI_task_rank == 0)
            std::cout << (pass ? "  PASS  " : "  FAIL  ") << name << " : max rel. error = " << err << std::endl;
    };

    if (CONFIG::MPI_task_rank == 0)
        std::cout << "test_convolver: N = " << N << ", tasks = " << CONFIG::MPI_task_size << ", tolerance = " << tol << std::endl;

    // --- all entry points, assign_to ---
    out.FourierTransformForward(false);
    Conv.convolve_Gradients(a, {0}, b, {1}, op::assign_to(out));
    check("convolve_Gradients", convolve(apply(A, d(0)), apply(B, d(1))));

    Conv.convolve_Gradient_and_Hessian(a, {2}, b, {0, 1}, op::assign_to(out));
    check("convolve_Gradient_and_Hessian", convolve(apply(A, [&](int x, int y, int z) { return -d(2)(x, y, z); }), apply(B, dd(0, 1))));

    Conv.convolve_Hessians(a, {0, 0}, b, {1, 2}, op::assign_to(out));
    check("convolve_Hessians (2 fields)", convolve(apply(A, dd(0, 0)), apply(B, dd(1, 2))));

    Conv.convolve_Hessians(a, {0, 1}, b, {0, 2}, c, {1, 2}, op::assign_to(out));
    const spectrum ABC = convolve3(apply(A, dd(0, 1)), apply(B, dd(0, 2)), apply(C, dd(1, 2)));
    check("convolve_Hessians (3 fields)", ABC);

    Conv.multiply_field(a, b, c, op::assign_to(out));
    check("multiply_field (3 fields)", convolve3(apply(A, one), apply(B, one), apply(C, one)));

    // legacy mode: two successive truncated products of two fields
    Conv.set_legacy_triple(true);
    Conv.convolve_Hessians(a, {0, 1}, b, {0, 2}, c, {1, 2}, op::assign_to(out));
    check("convolve_Hessians (3 fields, legacy)", convolve(convolve(apply(A, dd(0, 1)), apply(B, dd(0, 2))), apply(C, dd(1, 2))));
    Conv.set_legacy_triple(false);

    // pair products still work after the buffers of the triple products are released, and vice versa
    Conv.release_triple();

    Conv.convolve_SumOfHessians(a, {0, 0}, b, {1, 1}, {2, 2}, op::assign_to(out));
    check("convolve_SumOfHessians", convolve(apply(A, dd(0, 0)), apply(B, [&](int x, int y, int z) { return dd(1, 1)(x, y, z) + dd(2, 2)(x, y, z); })));

    Conv.convolve_DifferenceOfHessians(a, {0, 1}, b, {0, 0}, {2, 2}, op::assign_to(out));
    check("convolve_DifferenceOfHessians", convolve(apply(A, dd(0, 1)), apply(B, [&](int x, int y, int z) { return dd(0, 0)(x, y, z) - dd(2, 2)(x, y, z); })));

    // squares (one field buffer): same field and Hessian component on both sides, in either order
    Conv.convolve_Hessians(a, {0, 1}, a, {0, 1}, op::assign_to(out));
    check("convolve_Hessians (square)", convolve(apply(A, dd(0, 1)), apply(A, dd(0, 1))));
    Conv.convolve_Hessians(a, {1, 2}, a, {2, 1}, op::assign_to(out));
    check("convolve_Hessians (square, swapped indices)", convolve(apply(A, dd(1, 2)), apply(A, dd(1, 2))));

    auto trace = [&](int x, int y, int z) { return dd(0, 0)(x, y, z) + dd(1, 1)(x, y, z) + dd(2, 2)(x, y, z); };
    Conv.convolve_SumOfHessiansSquare(a, {0, 0}, {1, 1}, {2, 2}, op::assign_to(out));
    check("convolve_SumOfHessiansSquare", convolve(apply(A, trace), apply(A, trace)));

    // a square first allocates only one field buffer; a following product of two fields allocates the second
    {
        OrszagConvolver<real_t> Conv2({n, n, n}, {L, L, L});
        Conv2.convolve_SumOfHessiansSquare(a, {0, 0}, {1, 1}, {2, 2}, op::assign_to(out));
        check("convolve_SumOfHessiansSquare (new convolver)", convolve(apply(A, trace), apply(A, trace)));
        Conv2.convolve_Hessians(a, {0, 0}, b, {1, 2}, op::assign_to(out));
        check("convolve_Hessians (2 fields, after a square)", convolve(apply(A, dd(0, 0)), apply(B, dd(1, 2))));
    }

    Conv.multiply_field(a, b, op::assign_to(out));
    const spectrum AB = convolve(apply(A, one), apply(B, one));
    check("multiply_field", AB);

    // --- remaining output operators, on top of a random spectrum G ---
    const spectrum Gr = apply(G, one);
    auto combine = [&](double x) { spectrum r = Gr; for (size_t i = 0; i < r.d.size(); ++i) r.d[i] += x * AB.d[i]; return r; };
    load(out, Gr);
    Conv.multiply_field(a, b, op::add_to(out));
    check("op::add_to", combine(1.0));
    load(out, Gr);
    Conv.multiply_field(a, b, op::subtract_from(out));
    check("op::subtract_from", combine(-1.0));
    load(out, Gr);
    Conv.multiply_field(a, b, op::multiply_add_to(out, 0.5));
    check("op::multiply_add_to", combine(0.5));

    {
        spectrum r = Gr;
        for (size_t i = 0; i < r.d.size(); ++i)
            r.d[i] -= ABC.d[i];
        load(out, Gr);
        Conv.convolve_Hessians(a, {0, 1}, b, {0, 2}, c, {1, 2}, op::subtract_from(out));
        check("op::subtract_from (3 fields)", r);
    }

    // --- inputs must not be modified ---
    {
        auto stored = [](const spectrum &s, int kx, int ky, int kz) { return cplx(ccomplex_t(s(kx, ky, kz))); };
        double maxdiff = 0.0;
        for (size_t i = 0; i < a.size(0); ++i)
            for (size_t j = 0; j < a.size(1); ++j)
                for (size_t k = 0; k < a.size(2); ++k)
                {
                    auto k3 = a.get_k3(i, j, k);
                    const int kx = swn(k3[0]), ky = swn(k3[1]), kz = swn(k3[2]);
                    maxdiff = std::max(maxdiff, absdiff(cplx(a.kelem(i, j, k)), stored(A, kx, ky, kz)));
                    maxdiff = std::max(maxdiff, absdiff(cplx(b.kelem(i, j, k)), stored(B, kx, ky, kz)));
                    maxdiff = std::max(maxdiff, absdiff(cplx(c.kelem(i, j, k)), stored(C, kx, ky, kz)));
                }
#if defined(USE_MPI)
        MPI_Allreduce(MPI_IN_PLACE, &maxdiff, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
        const bool pass = (maxdiff == 0.0);
        ok = ok && pass;
        if (CONFIG::MPI_task_rank == 0)
            std::cout << (pass ? "  PASS  " : "  FAIL  ") << "inputs unchanged : max abs. change = " << maxdiff << std::endl;
    }

    return ok;
}

int main(int argc, char *argv[])
{
#if defined(USE_MPI)
    // the threads only run between MPI calls
    int thread_support;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &thread_support);
    if (thread_support < MPI_THREAD_FUNNELED)
        omp_set_num_threads(1);
    MPI_Comm_rank(MPI_COMM_WORLD, &CONFIG::MPI_task_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &CONFIG::MPI_task_size);
    CONFIG::MPI_ok = true;
#endif
#if defined(USE_FFTW_THREADS)
    // threaded FFTs as in main.cc, the thread count is taken from OMP_NUM_THREADS
    CONFIG::FFTW_threads_ok = FFTW_API(init_threads)();
    CONFIG::num_threads = omp_get_max_threads();
    if (CONFIG::FFTW_threads_ok)
        FFTW_API(plan_with_nthreads)(CONFIG::num_threads);
#endif
#if defined(USE_MPI)
    FFTW_API(mpi_init)();
#endif
    music::logger::set_level(music::log_level::warning);

    if (argc > 1)
        N = std::atoi(argv[1]);
    const double tol = (argc > 2) ? std::atof(argv[2]) : (sizeof(real_t) == sizeof(float) ? 1e-5 : 1e-12);

    const bool ok = run_tests(tol);

    if (CONFIG::MPI_task_rank == 0)
        std::cout << (ok ? "ALL TESTS PASSED" : "SOME TESTS FAILED") << std::endl;

#if defined(USE_MPI)
    MPI_Finalize();
#endif
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
