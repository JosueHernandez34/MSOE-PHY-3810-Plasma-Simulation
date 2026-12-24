// Check 12 -- manufactured solution with grid refinement, in 3D.
//
// Choose smooth n and phi, compute by calculus the source S that makes them an exact
// steady solution of   div( s mu n E - D grad n ) = S,  E = -grad phi,  mu = D / VT,
// feed S to the code and see whether it hands back n. Drift, diffusion, the wall
// treatment and the sparse solve are exercised together. The box is NOT a cube and the
// wave numbers differ on every axis, so a spacing or axis mix-up shows as a lost order.
//
//   n   = sin(a1 x) sin(a2 y) sin(a3 z)          a = pi   (1/Lx, 2/Ly, 1/Lz)
//   phi = Phi0 sin(b1 x) sin(b2 y) sin(b3 z)     b = pi   (2/Lx, 1/Ly, 1/Lz)   (both zero on the walls)
//   div Gamma = -s (D/VT) (grad n . grad phi + n lap phi) - D lap n
//
// Tolerance (PROPOSED): observed order at least 1.8 on 12 -> 24 and 24 -> 48, for a
// positive and a negative species.
#include <cstdio>
#include "../src/fluid3d.hpp"
#include "../../tests/checkutil.hpp"

static const double kPi = 3.14159265358979323846;

static double run(int N, double s) {
    p3::Grid g; g.init(N, N, N, 1.0, 0.8, 1.3);
    const double a[3] = {kPi / g.Lx, 2 * kPi / g.Ly, kPi / g.Lz}, b[3] = {2 * kPi / g.Lx, kPi / g.Ly, kPi / g.Lz};
    const double D = 1.0, VT = 1.0, Phi0 = 2.0;
    Transport T{s, D, VT};
    Field phi(g.size()), src(g.size()), dens(g.size(), 0.0), zero(g.size(), 0.0), exact(g.size());
    for (int k = 0; k < N; ++k) for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) {
        const double r[3] = {g.x(i), g.y(j), g.z(k)}; const int c = g.idx(i, j, k);
        double sn[3], cn[3], sp[3], cp[3];
        for (int d = 0; d < 3; ++d) { sn[d] = std::sin(a[d] * r[d]); cn[d] = std::cos(a[d] * r[d]); sp[d] = std::sin(b[d] * r[d]); cp[d] = std::cos(b[d] * r[d]); }
        const double n = sn[0] * sn[1] * sn[2], p = Phi0 * sp[0] * sp[1] * sp[2];
        double gradDot = 0, lapN = 0, lapP = 0;
        for (int d = 0; d < 3; ++d) {
            const int e = (d + 1) % 3, f = (d + 2) % 3;
            gradDot += (a[d] * cn[d] * sn[e] * sn[f]) * (Phi0 * b[d] * cp[d] * sp[e] * sp[f]);
            lapN -= a[d] * a[d] * n; lapP -= b[d] * b[d] * p;
        }
        exact[c] = n; phi[c] = p;
        src[c] = -s * (D / VT) * (gradDot + n * lapP) - D * lapN;
    }
    p3::Stencil A;
    p3::assembleTransport(g, T, phi, 1e12, zero, src, zero, A);   // steady: 1/dt ~ 0
    p3::solveStencil(g, A, dens, 1e-13);
    double err = 0; for (int c = 0; c < g.size(); ++c) err = std::max(err, std::fabs(dens[c] - exact[c]));
    return err;
}

int main() {
    Checker ck;
    std::printf("check 12: manufactured drift-diffusion solution in 3D, max-norm error\n");
    for (double s : {1.0, -1.0}) {
        const int N[3] = {12, 24, 48}; double err[3];
        for (int k = 0; k < 3; ++k) { err[k] = run(N[k], s); std::printf("  charge %+.0f  %2d^3  max err %.3e\n", s, N[k], err[k]); }
        const double o1 = observedOrder(err[0], err[1]), o2 = observedOrder(err[1], err[2]);
        std::printf("  charge %+.0f  observed order: %.2f, %.2f\n", s, o1, o2);
        ck.expect(o1 >= 1.8 && o2 >= 1.8, s > 0 ? "positive species: observed order at least 1.8" : "negative species: observed order at least 1.8");
    }
    return ck.finish("check12_mms3d");
}
