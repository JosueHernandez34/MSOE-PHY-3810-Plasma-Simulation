// Check 8 -- 3D Poisson against a known field, Gauss's law, and an electrode pair.
//
// (a) Manufactured field with a variable coefficient and a different wave number on each
//     axis: second order expected on 12^3, 24^3, 48^3.
// (b) Gauss's law: the sum of (right-hand side * cell volume) equals the flux through the
//     walls, on a box with unequal spacings, random data, four walls at different
//     potentials and two mirrors.
// (c) Walls all at one potential and no charge: the field is that constant.
// (d) Two plates at 0 and V0 with mirrors elsewhere and no charge: the potential is a
//     straight line and |E| = V0 / gap everywhere (this is the electrode path).
//
// Tolerances (PROPOSED): order at least 1.8; Gauss gap below 1e-9; (c) 1e-12; (d) 1e-10.
#include <cstdio>
#include "../src/poisson3d.hpp"
#include "../../tests/checkutil.hpp"

static const double kPi = 3.14159265358979323846;
static unsigned long long rngState = 88172645463325252ULL;
static double rnd() { rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17; return (rngState % 1000003) / 1000003.0; }

static double manufactured(int n, int& iters) {
    p3::Grid g; g.init(n, n, n, 1.0, 0.8, 1.3);
    const double kx = kPi / g.Lx, ky = 2 * kPi / g.Ly, kz = kPi / g.Lz;
    Field kappa(g.size()), f(g.size()), phi, exact(g.size());
    for (int k = 0; k < n; ++k) for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const double x = g.x(i), y = g.y(j), z = g.z(k); const int c = g.idx(i, j, k);
        const double sx = std::sin(kx * x), cx = std::cos(kx * x), sy = std::sin(ky * y), cy = std::cos(ky * y), sz = std::sin(kz * z), cz = std::cos(kz * z);
        kappa[c] = 1.0 + 0.5 * x + 0.3 * y * y + 0.2 * z;
        exact[c] = sx * sy * sz;
        // f = -div(kappa grad phi) = -(grad kappa . grad phi) - kappa lap phi
        const double gk = 0.5 * kx * cx * sy * sz + 0.6 * y * ky * sx * cy * sz + 0.2 * kz * sx * sy * cz;
        f[c] = -gk + kappa[c] * (kx * kx + ky * ky + kz * kz) * exact[c];
    }
    p3::Stencil A; p3::assemblePoisson(g, kappa, f, A);
    iters = p3::solveStencil(g, A, phi, 1e-13);
    double err = 0; for (int c = 0; c < g.size(); ++c) err = std::max(err, std::fabs(phi[c] - exact[c]));
    return err;
}

int main() {
    Checker ck;
    std::printf("check 8: 3D Poisson\n");
    const int N[3] = {12, 24, 48}; double err[3]; int it[3];
    for (int k = 0; k < 3; ++k) { err[k] = manufactured(N[k], it[k]); std::printf("  (a) %2d^3  max err %.3e  (%d iterations)\n", N[k], err[k], it[k]); }
    const double o1 = observedOrder(err[0], err[1]), o2 = observedOrder(err[1], err[2]);
    std::printf("      observed order: %.2f, %.2f\n", o1, o2);
    ck.expect(o1 >= 1.8 && o2 >= 1.8, "(a) manufactured field: observed order at least 1.8");

    {   // (b) Gauss's law
        p3::Grid g; g.init(7, 5, 6, 0.7, 0.4, 0.9);
        g.bc[p3::YMAX] = SYM; g.bc[p3::ZMIN] = SYM;
        g.phiWall[p3::XMIN] = 1.5; g.phiWall[p3::XMAX] = -2.0; g.phiWall[p3::YMIN] = 0.7; g.phiWall[p3::ZMAX] = 3.1;
        Field kappa(g.size()), f(g.size()), phi;
        for (int c = 0; c < g.size(); ++c) { kappa[c] = 0.5 + rnd(); f[c] = 2 * rnd() - 1; }
        p3::Stencil A; p3::assemblePoisson(g, kappa, f, A);
        p3::solveStencil(g, A, phi, 1e-14);
        double sum = 0, gross = 0; for (double v : f) { sum += v * g.cellVolume(); gross += std::fabs(v) * g.cellVolume(); }
        const double gap = std::fabs(sum - p3::wallFlux(g, kappa, phi)) / gross;
        std::printf("  (b) Gauss gap %.3e of the gross charge\n", gap);
        ck.expect(gap < 1e-9, "(b) charge in the box equals the flux through the walls");
    }
    {   // (c) constant
        p3::Grid g; g.init(6, 5, 4, 1.0, 0.7, 0.4);
        for (int s = 0; s < 6; ++s) g.phiWall[s] = 3.7;
        Field kappa(g.size(), 2.0), f(g.size(), 0.0), phi;
        p3::Stencil A; p3::assemblePoisson(g, kappa, f, A); p3::solveStencil(g, A, phi, 1e-15);
        double dev = 0; for (double v : phi) dev = std::max(dev, std::fabs(v - 3.7));
        std::printf("  (c) constant-field deviation %.3e\n", dev);
        ck.expect(dev < 1e-12, "(c) walls at one potential and no charge give that potential everywhere");
    }
    for (int axis = 0; axis < 3; ++axis) {   // (d) plates along each axis in turn
        p3::Grid g; g.init(6, 7, 5, 0.03, 0.02, 0.05);
        for (int s = 0; s < 6; ++s) g.bc[s] = SYM;
        const double V0 = 250.0, gap = axis == 0 ? g.Lx : axis == 1 ? g.Ly : g.Lz;
        g.bc[2 * axis] = WALL; g.bc[2 * axis + 1] = WALL; g.phiWall[2 * axis + 1] = V0;
        Field kappa(g.size(), 8.854e-12), f(g.size(), 0.0), phi, E;
        p3::Stencil A; p3::assemblePoisson(g, kappa, f, A); p3::solveStencil(g, A, phi, 1e-15);
        p3::fieldMagnitude(g, phi, E);
        double dPhi = 0, dE = 0;
        for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
            const int c = g.idx(i, j, k);
            const double s = axis == 0 ? g.x(i) : axis == 1 ? g.y(j) : g.z(k);
            dPhi = std::max(dPhi, std::fabs(phi[c] - V0 * s / gap) / V0);
            dE = std::max(dE, std::fabs(E[c] - V0 / gap) / (V0 / gap));
        }
        std::printf("  (d) plates across %c: potential off the straight line by %.2e, |E| off V0/gap by %.2e\n", "xyz"[axis], dPhi, dE);
        ck.expect(dPhi < 1e-10 && dE < 1e-10, "(d) plate pair: straight-line potential and uniform |E| = V0 / gap");
    }
    return ck.finish("check8_poisson3d");
}
