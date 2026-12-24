// Check 9 -- 3D transport on an imposed potential: diffusion, drift, Scharfetter-Gummel,
// conservation, and the wall-current bookkeeping.
//
// (a) Pure diffusion: the lowest mode on a 1.0 x 0.8 x 1.3 box decays at the exact rate.
//     The mode is an exact eigenvector of the discrete operator, so ONE backward-Euler
//     step gives amplitude 1 / (1 + rate_h dt); the rate is read off with the exact time
//     factor removed, which leaves only the space error (no 40,000 steps as in 2D).
// (b) A Gaussian drifting with v = (0.15, -0.10, 0.05) and widening matches the product
//     of three 1D Gaussians (mirror sides far from the bump, so no wall enters).
// (c) Scharfetter-Gummel reproduces the exact constant-flux steady state at drift 20
//     times diffusion, along x, y and z, with the field in both directions.
// (d) Closed box (mirrors), random density and potential: every species total is conserved.
// (e) Box with walls at different potentials: what leaves the box in one step equals
//     dt times wallParticleRate(), side by side summed (the electrode-current bookkeeping).
//
// Tolerances (PROPOSED): (a) rate error below 0.1 % at 32^3, order at least 1.8;
// (b) relative L2 error below 3 % at 36^3, falling at every refinement, order at least 1.5;
// (c) within 1e-8 of the exact profile (denominator floored at 1e-6, solver at 1e-15);
// (d) 1e-12; (e) 1e-10.
#include <cstdio>
#include "../src/fluid3d.hpp"
#include "../../tests/checkutil.hpp"

static const double kPi = 3.14159265358979323846;
static unsigned long long rngState = 1234567891234567ULL;
static double rnd() { rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17; return (rngState % 1000003) / 1000003.0; }

static double diffusionRateError(int n) {
    p3::Grid g; g.init(n, n, n, 1.0, 0.8, 1.3);
    const double D = 1.0, dt = 0.01;
    Transport T{0.0, D, 1.0};
    Field phi(g.size(), 0.0), zero(g.size(), 0.0), mode(g.size()), c;
    for (int k = 0; k < n; ++k) for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i)
        mode[g.idx(i, j, k)] = std::sin(kPi * g.x(i) / g.Lx) * std::sin(kPi * g.y(j) / g.Ly) * std::sin(kPi * g.z(k) / g.Lz);
    c = mode;
    p3::Stencil A; p3::assembleTransport(g, T, phi, dt, mode, zero, zero, A);
    p3::solveStencil(g, A, c, 1e-14);
    double a = 0, b = 0; for (int q = 0; q < g.size(); ++q) { a += c[q] * mode[q]; b += mode[q] * mode[q]; }
    const double rate = (b / a - 1.0) / dt;   // amplitude after one step = 1 / (1 + rate dt)
    const double exact = D * kPi * kPi * (1 / (g.Lx * g.Lx) + 1 / (g.Ly * g.Ly) + 1 / (g.Lz * g.Lz));
    return std::fabs(rate - exact) / exact;
}

static double driftError(int n) {
    const double L = 2.0, D = 0.006, VT = 1.0, tEnd = 1.0, s0 = 0.20;
    const double v[3] = {0.15, -0.10, 0.05}, x0[3] = {0.93, 1.05, 0.98};
    p3::Grid g; g.init(n, n, n, L, L, L);
    for (int s = 0; s < 6; ++s) g.bc[s] = SYM;
    Transport T{1.0, D, VT};
    Field phi(g.size()), dens(g.size()), zero(g.size(), 0.0);
    for (int k = 0; k < n; ++k) for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const double r[3] = {g.x(i), g.y(j), g.z(k)}; const int c = g.idx(i, j, k);
        double p = 0, e = 0;
        for (int a = 0; a < 3; ++a) { p -= v[a] * VT / D * r[a]; e += (r[a] - x0[a]) * (r[a] - x0[a]); }   // E = v VT / D
        phi[c] = p; dens[c] = std::exp(-e / (2 * s0 * s0));
    }
    const int steps = 400; const double dt = tEnd / steps;
    for (int s = 0; s < steps; ++s) {
        Field old = dens; p3::Stencil A;
        p3::assembleTransport(g, T, phi, dt, old, zero, zero, A);
        p3::solveStencil(g, A, dens, 1e-11);
    }
    const double s2 = s0 * s0 + 2 * D * tEnd, amp = std::pow(s0 * s0 / s2, 1.5);
    double num = 0, den = 0;
    for (int k = 0; k < n; ++k) for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const double r[3] = {g.x(i), g.y(j), g.z(k)};
        double e = 0; for (int a = 0; a < 3; ++a) { const double d = r[a] - x0[a] - v[a] * tEnd; e += d * d; }
        const double ex = amp * std::exp(-e / (2 * s2)), d = dens[g.idx(i, j, k)] - ex;
        num += d * d; den += ex * ex;
    }
    return std::sqrt(num / den);
}

// Constant-flux steady state along one axis; sign = +1 puts the boundary layer at the far wall.
static double sgSteadyError(int axis, int sign) {
    int cnt[3] = {3, 3, 3}; cnt[axis] = 40;
    double len[3] = {0.7, 0.9, 1.1}; len[axis] = 1.0;
    p3::Grid g; g.init(cnt[0], cnt[1], cnt[2], len[0], len[1], len[2]);
    for (int s = 0; s < 6; ++s) g.bc[s] = SYM;
    const double Pe = 20.0 * sign;   // s E0 L / VT
    g.bc[2 * axis] = WALL; g.bc[2 * axis + 1] = WALL;
    g.nWall[2 * axis] = 1.0; g.nWall[2 * axis + 1] = 0.0;
    g.phiWall[2 * axis] = 0.0; g.phiWall[2 * axis + 1] = -Pe;
    Transport T{1.0, 1.0, 1.0};
    Field phi(g.size()), dens(g.size(), 0.0), zero(g.size(), 0.0);
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i)
        phi[g.idx(i, j, k)] = -Pe * (axis == 0 ? g.x(i) : axis == 1 ? g.y(j) : g.z(k));
    p3::Stencil A; p3::assembleTransport(g, T, phi, 1e12, dens, zero, zero, A);   // dt huge: the steady equation
    p3::solveStencil(g, A, dens, 1e-15);
    double worst = 0;
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
        const double xi = axis == 0 ? g.x(i) : axis == 1 ? g.y(j) : g.z(k);
        // n = (e^{Pe} - e^{Pe xi}) / (e^{Pe} - 1), written so no digits are lost in the thin tail.
        const double ex = Pe > 0 ? -std::expm1(-Pe * (1 - xi)) / -std::expm1(-Pe) : std::exp(Pe * xi) * std::expm1(Pe * (1 - xi)) / std::expm1(Pe);
        worst = std::max(worst, std::fabs(dens[g.idx(i, j, k)] - ex) / std::max(std::fabs(ex), 1e-6));
    }
    return worst;
}

int main() {
    Checker ck;
    std::printf("check 9: 3D transport on an imposed potential\n");
    {   // (a)
        const int N[3] = {8, 16, 32}; double e[3];
        for (int k = 0; k < 3; ++k) { e[k] = diffusionRateError(N[k]); std::printf("  (a) %2d^3  decay-rate error %.3e\n", N[k], e[k]); }
        const double o1 = observedOrder(e[0], e[1]), o2 = observedOrder(e[1], e[2]);
        std::printf("      observed order: %.2f, %.2f\n", o1, o2);
        ck.expect(e[2] < 1e-3, "(a) diffusion: decay-rate error below 0.1 % at 32^3");
        ck.expect(o1 >= 1.8 && o2 >= 1.8, "(a) diffusion: observed order at least 1.8");
    }
    {   // (b)
        const int N[3] = {16, 24, 36}; double e[3];
        for (int k = 0; k < 3; ++k) { e[k] = driftError(N[k]); std::printf("  (b) %2d^3  relative L2 error %.3e\n", N[k], e[k]); }
        const double o1 = std::log(e[0] / e[1]) / std::log(24.0 / 16.0), o2 = std::log(e[1] / e[2]) / std::log(36.0 / 24.0);
        std::printf("      observed order: %.2f, %.2f\n", o1, o2);
        ck.expect(e[2] < 3e-2, "(b) drifting Gaussian: relative L2 error below 3 % at 36^3");
        ck.expect(e[0] > e[1] && e[1] > e[2] && o1 >= 1.5 && o2 >= 1.5, "(b) drifting Gaussian: error falls at every refinement, order at least 1.5");
    }
    {   // (c)
        double worst = 0;
        for (int axis = 0; axis < 3; ++axis) for (int sign = -1; sign <= 1; sign += 2) {
            const double e = sgSteadyError(axis, sign);
            std::printf("  (c) along %c, field %s: worst relative error %.3e\n", "xyz"[axis], sign > 0 ? "forward " : "reversed", e);
            worst = std::max(worst, e);
        }
        ck.expect(worst < 1e-8, "(c) Scharfetter-Gummel steady state exact along x, y and z, both directions");
    }
    {   // (d)
        p3::Grid g; g.init(6, 5, 7, 0.6, 0.5, 0.9);
        for (int s = 0; s < 6; ++s) g.bc[s] = SYM;
        Field phi(g.size()), zero(g.size(), 0.0);
        for (double& v : phi) v = 3 * rnd();
        double worst = 0;
        for (double charge : {1.0, -1.0, 0.0}) {
            Transport T{charge, 0.3, 0.8};
            Field dens(g.size()); for (double& v : dens) v = 0.5 + rnd();
            double before = 0; for (double v : dens) before += v;
            for (int s = 0; s < 5; ++s) { Field old = dens; p3::Stencil A; p3::assembleTransport(g, T, phi, 0.05, old, zero, zero, A); p3::solveStencil(g, A, dens, 1e-15); }
            double after = 0; for (double v : dens) after += v;
            worst = std::max(worst, std::fabs(after - before) / before);
        }
        std::printf("  (d) closed box: worst change of a species total %.3e\n", worst);
        ck.expect(worst < 1e-12, "(d) closed box conserves every species total");
    }
    {   // (e)
        p3::Grid g; g.init(6, 5, 7, 0.6, 0.5, 0.9);
        g.bc[p3::YMIN] = SYM;
        const double pw[6] = {0.0, 4.0, 0.0, -1.5, 2.0, 0.5}, nw[6] = {0.0, 0.2, 0.0, 0.0, 0.7, 0.0};
        for (int s = 0; s < 6; ++s) { g.phiWall[s] = pw[s]; g.nWall[s] = nw[s]; }
        Field phi(g.size()), zero(g.size(), 0.0);
        for (double& v : phi) v = 3 * rnd();
        double worst = 0;
        for (double charge : {1.0, -1.0}) {
            Transport T{charge, 0.3, 0.8};
            Field dens(g.size()); for (double& v : dens) v = 0.5 + rnd();
            const double dt = 0.05;
            Field old = dens; p3::Stencil A; p3::assembleTransport(g, T, phi, dt, old, zero, zero, A); p3::solveStencil(g, A, dens, 1e-15);
            double dN = 0; for (int c = 0; c < g.size(); ++c) dN += (dens[c] - old[c]) * g.cellVolume();
            double out = 0, gross = 0;
            for (int s = 0; s < 6; ++s) { const double r = p3::wallParticleRate(g, T, phi, dens, s); out += r; gross += std::fabs(r); }
            worst = std::max(worst, std::fabs(dN + dt * out) / (dt * gross));
        }
        std::printf("  (e) particles lost in a step vs dt * wall rates: gap %.3e\n", worst);
        ck.expect(worst < 1e-10, "(e) wallParticleRate is exactly what the step removed through the walls");
    }
    return ck.finish("check9_transport3d");
}
