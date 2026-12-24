// Check 13 -- electrodes and field ionization (the parts the rework adds).
//
// (a) Avalanche between two plates. A uniform source S of electron-ion pairs in a uniform
//     field; every electron drifting to the anode makes alpha more pairs per metre. With
//     no space charge the electron density obeys
//         -D n'' + v n' - alpha v n = S,   n = 0 on both plates,   v = mu E,
//     which has a closed-form solution; the electron current reaching the anode is
//     compared with it on 32, 64 and 128 cells across the gap. Runs the real
//     Fluid3D::step with the Poisson solve off and the straight-line potential imposed.
// (b) Charge bookkeeping with everything on (space charge, electrodes, field ionization):
//     the change of the box charge in one step equals -dt times the sum of the six wall
//     currents. This holds only if electrons and ions receive the identical number of
//     pairs and wallCurrent() is what the step removed.
// (c) The avalanche limit: an absurdly large alpha is capped in every cell, is reported,
//     and the densities stay finite and non-negative.
//
// Tolerances (PROPOSED): (a) anode current within 2 % at 128 cells and the error falls at
// every refinement; (b) 1e-9 of the gross wall current; (c) all cells limited, values finite.
#include <cstdio>
#include "../src/fluid3d.hpp"
#include "../../tests/checkutil.hpp"

static Config baseConfig(int nx) {
    Config c;
    c.pressure = 100; c.Tgas = 300; c.Te0 = 1.0;
    Species gas; gas.name = "Ar"; gas.mass_amu = 39.948; gas.fixed = true;
    Species ion; ion.name = "Ar+"; ion.charge = 1; ion.mass_amu = 39.948; ion.n0 = 1e6;
    c.species = {gas, ion};
    auto& g = c.extra["grid"];
    g["nx"] = nx; g["ny"] = 2; g["nz"] = 2; g["Lx_m"] = 0.02; g["Ly_m"] = 0.005; g["Lz_m"] = 0.005;
    g["bc_ymin"] = 1; g["bc_ymax"] = 1; g["bc_zmin"] = 1; g["bc_zmax"] = 1;
    g["phi_xmax_V"] = 200;                      // anode at x = Lx, cathode grounded at x = 0
    c.extra["transport"]["mu_e_m2Vs"] = 40; c.extra["transport"]["mu_i_m2Vs"] = 0.16;
    // E / p = 1e4 / 100 = 100 V/(m Pa); with B = 100 the exponential is e^-1, so alpha = 100 per metre.
    c.extra["transport"]["townsend_A_per_m_Pa"] = 2.718281828459045;
    c.extra["transport"]["townsend_B_V_per_m_Pa"] = 100;
    return c;
}

static double anodeCurrentError(int nx) {
    const double S = 1e13, V0 = 200, L = 0.02, mu = 40, Te = 1.0, alpha = 100;
    p3::Fluid3D sim(baseConfig(nx));
    sim.poissonOn = false; sim.reactionsOn = false;
    std::fill(sim.beam.begin(), sim.beam.end(), S);
    for (int k = 0; k < sim.g.nz; ++k) for (int j = 0; j < sim.g.ny; ++j) for (int i = 0; i < sim.g.nx; ++i) sim.phi[sim.g.idx(i, j, k)] = V0 * sim.g.x(i) / L;
    for (int k = 0; k < 40; ++k) sim.step(1e-6);   // electron transit time is 5e-8 s: long settled
    // Electrons per m^2 s leaving the box through the anode.
    const double got = p3::wallParticleRate(sim.g, sim.tr[0], sim.phi, sim.n[0], p3::XMAX) / (sim.g.Ly * sim.g.Lz);

    // Closed form. n = C1 e^{r1 x} + C2 e^{r2 x} - K, K = S / (alpha v); flux at the anode = -D n'(L).
    const double v = mu * V0 / L, D = mu * Te, K = S / (alpha * v);
    const double disc = std::sqrt(v * v - 4 * D * alpha * v), r1 = (v + disc) / (2 * D), r2 = (v - disc) / (2 * D);
    const double C1e = K * (1 - std::exp(r2 * L)) / (1 - std::exp((r2 - r1) * L));           // C1 e^{r1 L}
    const double C2e = (K - C1e * std::exp(-r1 * L)) * std::exp(r2 * L);                      // C2 e^{r2 L}
    const double exact = -D * (C1e * r1 + C2e * r2);                                          // -D n'(L), into the anode
    return std::fabs(got - exact) / exact;
}

int main() {
    Checker ck;
    std::printf("check 13: electrodes and field ionization\n");
    {   // (a)
        const int N[3] = {32, 64, 128}; double e[3];
        for (int k = 0; k < 3; ++k) { e[k] = anodeCurrentError(N[k]); std::printf("  (a) %3d cells across the gap: anode electron current off the closed form by %.3e\n", N[k], e[k]); }
        std::printf("      observed order: %.2f, %.2f  (multiplication e^(alpha L) = %.2f)\n", observedOrder(e[0], e[1]), observedOrder(e[1], e[2]), std::exp(2.0));
        ck.expect(e[2] < 2e-2, "(a) avalanche: anode current within 2 % of the closed form at 128 cells");
        ck.expect(e[0] > e[1] && e[1] > e[2], "(a) avalanche: error falls at every refinement");
    }
    {   // (b)
        Config c = baseConfig(12);
        auto& g = c.extra["grid"];
        g["ny"] = 6; g["nz"] = 5; g["bc_ymin"] = 0; g["bc_ymax"] = 0; g["bc_zmin"] = 0; g["phi_ymax_V"] = -40; g["phi_zmin_V"] = 15;
        c.species[1].n0 = 2e14;
        c.extra["beam"]["S0_m3s"] = 5e20; c.extra["beam"]["sigma_x_m"] = 0.004; c.extra["beam"]["sigma_z_m"] = 0.002;
        p3::Fluid3D sim(c);
        const double dt = 1e-6;
        double worst = 0;
        for (int k = 0; k < 6; ++k) {
            const double before = sim.totalCharge();
            sim.step(dt);
            double out = 0, gross = 0;
            for (int s = 0; s < 6; ++s) { const double I = sim.wallCurrent(s); out += I; gross += std::fabs(I); }
            if (k >= 1) worst = std::max(worst, std::fabs(sim.totalCharge() - before + dt * out) / (dt * gross));
        }
        std::printf("  (b) change of the box charge vs -dt * (sum of wall currents): gap %.3e\n", worst);
        ck.expect(worst < 1e-9, "(b) charge leaves only through the walls; pairs are created in equal numbers");
    }
    {   // (c)
        Config c = baseConfig(16);
        c.extra["transport"]["townsend_A_per_m_Pa"] = 1e6;
        c.extra["beam"]["S0_m3s"] = 1e18;
        p3::Fluid3D sim(c);
        bool finite = true;
        for (int k = 0; k < 5; ++k) sim.step(1e-6);
        for (const Field& f : sim.n) for (double v : f) finite = finite && std::isfinite(v) && v >= 0;
        std::printf("  (c) alpha far beyond the grid: limit acted in %d of %d cells; densities finite: %s\n", sim.limitedCells, sim.g.size(), finite ? "yes" : "NO");
        ck.expect(sim.limitedCells == sim.g.size() && finite, "(c) the avalanche limit acts, is counted, and keeps the densities finite");
    }
    return ck.finish("check13_townsend");
}
