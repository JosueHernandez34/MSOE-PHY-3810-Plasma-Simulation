// poisson3d.hpp -- the sparse linear solve (no libraries) and the Poisson equation in 3D.
//
// One equation per cell linking it to its six neighbors (a "7-point stencil"). As in
// 2D, the Poisson equation and the implicit transport step have the same shape, so
// one BiCGStab solver serves both. BiCGStab is the algorithm of the frozen
// src/poisson2d.hpp; the preconditioner is stronger here (ILU(0) instead of Jacobi),
// which electrodes need. The reasons are next to the code.
//
//     -div( kappa grad phi ) = f        (kappa = eps0 gives the plain Poisson equation)
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "grid3d.hpp"

namespace p3 {

// Row c reads:  aC x_c + sum over faces f of a[f] x_(neighbor across f) = b_c
// The coefficient index IS the face number of grid3d.hpp. Coefficients that point off
// the grid stay zero and are never read.
struct Stencil {
    Field aC, a[6], b;
    void reset(int n) { aC.assign(n, 0.0); b.assign(n, 0.0); for (Field& v : a) v.assign(n, 0.0); }
};

// y = A x. The neighbor offsets (-1, +1, -nx, +nx, -nx*ny, +nx*ny) are written out
// here for speed; check 7 proves they are the offsets faceOf() uses.
inline void applyStencil(const Grid& g, const Stencil& A, const Field& x, Field& y) {
    y.resize(x.size());
    const int nx = g.nx, ny = g.ny, nz = g.nz, sy = nx, sz = nx * ny;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const int c = (k * ny + j) * nx + i;
                double s = A.aC[c] * x[c];
                if (i > 0)      s += A.a[0][c] * x[c - 1];
                if (i + 1 < nx) s += A.a[1][c] * x[c + 1];
                if (j > 0)      s += A.a[2][c] * x[c - sy];
                if (j + 1 < ny) s += A.a[3][c] * x[c + sy];
                if (k > 0)      s += A.a[4][c] * x[c - sz];
                if (k + 1 < nz) s += A.a[5][c] * x[c + sz];
                y[c] = s;
            }
}

namespace lin {
inline double dot(const Field& a, const Field& b) { double s = 0; for (size_t k = 0; k < a.size(); ++k) s += a[k] * b[k]; return s; }
inline double norm(const Field& a) { return std::sqrt(dot(a, a)); }
}

// Incomplete LU preconditioner with no fill, ILU(0), for the 7-point stencil.
//
// The 2D code divides by the diagonal (Jacobi). That is enough for grounded walls, but
// with an electrode at a few hundred volts the electron equation becomes almost pure
// drift, a nearly triangular matrix on which Jacobi-BiCGStab stalls. ILU(0) keeps the
// couplings to the -x, -y, -z neighbors in L and to the +x, +y, +z neighbors in U, so a
// sweep carries information across the whole box instead of one cell per iteration.
// On a 1D problem it is the exact LU factorization.
struct Ilu0 {
    Field inv;   // 1 / pivot.  M = (L + D) D^-1 (D + U), with L and U the off-diagonals of A itself
    void factor(const Grid& g, const Stencil& A) {
        const int nx = g.nx, ny = g.ny, nz = g.nz, sy = nx, sz = nx * ny;
        inv.assign(A.aC.size(), 0.0);
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const int c = (k * ny + j) * nx + i;
                    double v = A.aC[c];
                    if (i > 0) v -= A.a[0][c] * A.a[1][c - 1] * inv[c - 1];
                    if (j > 0) v -= A.a[2][c] * A.a[3][c - sy] * inv[c - sy];
                    if (k > 0) v -= A.a[4][c] * A.a[5][c - sz] * inv[c - sz];
                    // A pivot that is not safely positive means the matrix is not diagonally
                    // dominant there; fall back to the plain diagonal for that cell.
                    inv[c] = 1.0 / (v > 1e-3 * std::fabs(A.aC[c]) ? v : A.aC[c]);
                }
    }
    // z = M^-1 r : forward sweep, then backward sweep.
    void apply(const Grid& g, const Stencil& A, const Field& r, Field& z) const {
        const int nx = g.nx, ny = g.ny, nz = g.nz, sy = nx, sz = nx * ny;
        z.resize(r.size());
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const int c = (k * ny + j) * nx + i;
                    double v = r[c];
                    if (i > 0) v -= A.a[0][c] * z[c - 1];
                    if (j > 0) v -= A.a[2][c] * z[c - sy];
                    if (k > 0) v -= A.a[4][c] * z[c - sz];
                    z[c] = v * inv[c];
                }
        for (int k = nz - 1; k >= 0; --k)
            for (int j = ny - 1; j >= 0; --j)
                for (int i = nx - 1; i >= 0; --i) {
                    const int c = (k * ny + j) * nx + i;
                    double v = 0;
                    if (i + 1 < nx) v += A.a[1][c] * z[c + 1];
                    if (j + 1 < ny) v += A.a[3][c] * z[c + sy];
                    if (k + 1 < nz) v += A.a[5][c] * z[c + sz];
                    z[c] -= v * inv[c];
                }
    }
};

// ILU(0)-preconditioned BiCGStab. x holds the starting guess on entry and the solution
// on exit. Returns the iteration count; throws if it does not converge, because a
// silently wrong field would look like physics.
//
// Done when the residual is below relTol * |b|, or below the rounding error of
// evaluating A x itself (16 machine epsilons of |diag(A) x|). The second rule matters at
// a steady state, where b is a small difference of large terms and relTol * |b| lies
// below what floating point can represent; without it the solve would "fail" on a
// solution that is already exact to the last digit.
// BiCGStab can stall on strongly non-symmetric matrices; when the residual has not
// improved for 40 iterations it restarts from the current x (a standard remedy).
inline int solveStencil(const Grid& g, const Stencil& A, Field& x, double relTol = 1e-14, int maxIter = 5000) {
    using namespace lin;
    const size_t n = A.b.size();
    if (x.size() != n) x.assign(n, 0.0);
    Ilu0 M; M.factor(g, A);
    Field r(n), rhat, p(n, 0.0), v(n, 0.0), s(n), t(n), ph, sh, Ax;
    double scale = 0; for (size_t k = 0; k < n; ++k) scale += A.aC[k] * x[k] * A.aC[k] * x[k];
    const double target = std::max(relTol * std::max(norm(A.b), 1e-300), 3.6e-15 * std::sqrt(scale));
    double rho = 1, alpha = 1, omega = 1, best = 0;
    int sinceBest = 0;
    auto restart = [&]() {
        applyStencil(g, A, x, Ax);
        for (size_t k = 0; k < n; ++k) r[k] = A.b[k] - Ax[k];
        rhat = r; std::fill(p.begin(), p.end(), 0.0); std::fill(v.begin(), v.end(), 0.0);
        rho = alpha = omega = 1; best = norm(r); sinceBest = 0;
    };
    restart();
    if (best <= target) return 0;
    for (int it = 1; it <= maxIter; ++it) {
        const double rhoNew = dot(rhat, r);
        if (!(std::fabs(rhoNew) > 1e-300) || !std::isfinite(rhoNew)) { restart(); if (best <= target) return it; continue; }
        const double beta = (rhoNew / rho) * (alpha / omega);
        for (size_t k = 0; k < n; ++k) p[k] = r[k] + beta * (p[k] - omega * v[k]);
        M.apply(g, A, p, ph);
        applyStencil(g, A, ph, v);
        alpha = rhoNew / dot(rhat, v);
        for (size_t k = 0; k < n; ++k) s[k] = r[k] - alpha * v[k];
        if (norm(s) <= target) {
            for (size_t k = 0; k < n; ++k) x[k] += alpha * ph[k];
            return it;
        }
        M.apply(g, A, s, sh);
        applyStencil(g, A, sh, t);
        omega = dot(t, s) / dot(t, t);
        for (size_t k = 0; k < n; ++k) { x[k] += alpha * ph[k] + omega * sh[k]; r[k] = s[k] - omega * t[k]; }
        const double rn = norm(r);
        if (rn <= target) return it;
        if (!std::isfinite(rn)) throw std::runtime_error("linear solve diverged");
        if (rn < 0.9 * best) { best = rn; sinceBest = 0; }
        else if (++sinceBest > 40 || omega == 0) { restart(); if (best <= target) return it; continue; }
        rho = rhoNew;
    }
    throw std::runtime_error("linear solve did not converge");
}

// Assemble  -div(kappa grad phi) = f  on the box.
// Interior face: flux = kappa_face (phi_C - phi_N) / h, kappa_face = mean of the two cells.
// WALL face: phi is fixed on the face, which sits h/2 away, hence the factor 2.
// SYM face: no flux, nothing to add.
inline void assemblePoisson(const Grid& g, const Field& kappa, const Field& f, Stencil& A) {
    A.reset(g.size());
    for (int k = 0; k < g.nz; ++k)
        for (int j = 0; j < g.ny; ++j)
            for (int i = 0; i < g.nx; ++i) {
                const int c = g.idx(i, j, k);
                A.b[c] = f[c];
                for (int fc = 0; fc < 6; ++fc) {
                    const Face F = faceOf(g, i, j, k, fc);
                    if (F.nb >= 0) {
                        const double w = 0.5 * (kappa[c] + kappa[F.nb]) / (F.h * F.h);
                        A.aC[c] += w;
                        A.a[fc][c] -= w;
                    } else if (g.bc[F.side] == WALL) {
                        const double w = 2.0 * kappa[c] / (F.h * F.h);
                        A.aC[c] += w;
                        A.b[c]  += w * g.phiWall[F.side];
                    }
                }
            }
}

// Net outward flux of -kappa*grad(phi) through all WALL faces (a real total, not per
// depth). By the divergence theorem it equals the sum of f * cell volume: that
// identity is the "charge is conserved in the Poisson solve" test (Gauss's law).
inline double wallFlux(const Grid& g, const Field& kappa, const Field& phi) {
    double tot = 0;
    for (int k = 0; k < g.nz; ++k)
        for (int j = 0; j < g.ny; ++j)
            for (int i = 0; i < g.nx; ++i)
                for (int fc = 0; fc < 6; ++fc) {
                    const Face F = faceOf(g, i, j, k, fc);
                    if (F.nb < 0 && g.bc[F.side] == WALL) {
                        const int c = g.idx(i, j, k);
                        tot += kappa[c] * (phi[c] - g.phiWall[F.side]) / (0.5 * F.h) * F.area;
                    }
                }
    return tot;
}

// |E| at every cell center, E = -grad(phi). The potential on each face is the mean of
// the two cells (interior), the wall potential (WALL) or the cell's own value (SYM).
inline void fieldMagnitude(const Grid& g, const Field& phi, Field& Emag) {
    Emag.assign(g.size(), 0.0);
    for (int k = 0; k < g.nz; ++k)
        for (int j = 0; j < g.ny; ++j)
            for (int i = 0; i < g.nx; ++i) {
                const int c = g.idx(i, j, k);
                double e2 = 0;
                for (int axis = 0; axis < 3; ++axis) {
                    double pf[2];
                    for (int d = 0; d < 2; ++d) {
                        const Face F = faceOf(g, i, j, k, 2 * axis + d);
                        pf[d] = F.nb >= 0 ? 0.5 * (phi[c] + phi[F.nb]) : g.bc[F.side] == WALL ? g.phiWall[F.side] : phi[c];
                    }
                    const double E = -(pf[1] - pf[0]) / g.h(axis);
                    e2 += E * E;
                }
                Emag[c] = std::sqrt(e2);
            }
}

} // namespace p3
