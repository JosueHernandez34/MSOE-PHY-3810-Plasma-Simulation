// Check 14 -- negative ions and reactions that use up charge (added for the Xe/Cl2 mix).
//
// (a) Attachment alone in a closed, uniform box (all six sides mirrors, so nothing moves):
//         e + M => M-      dn_e/dt = -nu n_e,  nu = k n_gas
//     The step is backward Euler, so after N steps n_e = n0 / (1 + nu dt)^N exactly, the
//     electrons lost are the negative ions gained, and the result approaches exp(-nu t)
//     at first order as dt shrinks.
// (b) Ion-ion recombination alone in the same box: A+ + B- => nothing evolved,
//         dn/dt = -k n^2 with n+ = n- = n,   exact: n = n0 / (1 + k n0 t).
//     The step's rule gives n_new = n / (1 + k n dt), which lands ON the exact curve.
// (c) Charge bookkeeping with everything on (walls at voltages, space charge, a source,
//     attachment, both recombination routes, negative ions drifting): the change of the box
//     charge in one step equals -dt times the sum of the six wall currents, and no density
//     goes negative.
// (d) Negative ions stay in the plasma: with grounded walls the plasma sits above them, so
//     the walls collect far fewer negative ions than positive ones.
//
// (e) A config file cannot say charge=-1 (the frozen reader refuses it), so it says charge=0 and
//     [transport] charge3d_Cl- = -1. That spelling must give the same model.
//
// Tolerances (PROPOSED): (a) 1e-10 against the backward-Euler formula and for the balance,
// first order within 15 %; (b) 1e-10; (c) 1e-9 of the gross wall current; (d) a factor 100.
#include <cstdio>
#include "../src/fluid3d.hpp"
#include "../../tests/checkutil.hpp"

// Species: 0 = Xe (fixed), 1 = Xe+, 2 = Cl-.  The electron is -1.
static Config closedBox(double nIon, double nNeg) {
    Config c;
    c.pressure = 100; c.Tgas = 300; c.Te0 = 1.0;
    Species gas; gas.name = "Xe"; gas.mass_amu = 131.293; gas.fixed = true;
    Species ion; ion.name = "Xe+"; ion.charge = 1; ion.mass_amu = 131.293; ion.n0 = nIon;
    Species neg; neg.name = "Cl-"; neg.charge = -1; neg.mass_amu = 35.45; neg.n0 = nNeg;
    c.species = {gas, ion, neg};
    auto& g = c.extra["grid"];
    g["nx"] = 4; g["ny"] = 3; g["nz"] = 2; g["Lx_m"] = 0.02; g["Ly_m"] = 0.02; g["Lz_m"] = 0.02;
    for (const char* k : {"bc_xmin", "bc_xmax", "bc_ymin", "bc_ymax", "bc_zmin", "bc_zmax"}) g[k] = 1;
    c.extra["transport"]["mu_e_m2Vs"] = 30; c.extra["transport"]["mu_i_m2Vs"] = 0.056;
    return c;
}
static Reaction attach(double k)  { Reaction r; r.name = "attach";  r.reactants = {{-1, 1}, {0, 1}}; r.products = {{2, 1}, {0, 1}}; r.A = k; return r; }
static Reaction ionIon(double k)  { Reaction r; r.name = "ion_ion"; r.reactants = {{1, 1}, {2, 1}};  r.products = {{0, 2}};          r.A = k; return r; }
static Reaction ionIon3(double k) { Reaction r; r.name = "ion_ion3"; r.reactants = {{1, 1}, {2, 1}, {0, 1}}; r.products = {{0, 3}};   r.A = k; return r; }

int main() {
    Checker ck;
    std::printf("check 14: negative ions and reactions that use up charge\n");
    const double n0 = 1e14;
    {   // (a)
        const double k = 2e-18, T = 4e-5;
        double errExp[2];
        for (int pass = 0; pass < 2; ++pass) {
            const double dt = pass ? 5e-7 : 1e-6; const int N = (int)std::lround(T / dt);
            Config c = closedBox(n0, 0); c.reactions = {attach(k)};
            p3::Fluid3D sim(c);
            const double nu = k * sim.gasDensity();
            for (int i = 0; i < N; ++i) sim.step(dt);
            const double be = n0 / std::pow(1 + nu * dt, N), got = sim.mean(0), neg = sim.mean(2);
            errExp[pass] = std::fabs(got - n0 * std::exp(-nu * T)) / (n0 * std::exp(-nu * T));
            std::printf("  (a) dt %.1e: n_e %.9e, backward-Euler formula %.9e (off by %.2e); n_e + n_- - n0 off by %.2e; off exp(-nu t) by %.3e\n",
                        dt, got, be, std::fabs(got - be) / be, std::fabs(got + neg - n0) / n0, errExp[pass]);
            if (pass == 0) {
                ck.expect(std::fabs(got - be) / be < 1e-10, "(a) attachment follows n0 / (1 + nu dt)^N");
                ck.expect(std::fabs(got + neg - n0) / n0 < 1e-10, "(a) every electron lost is a negative ion gained");
            }
        }
        const double order = observedOrder(errExp[0], errExp[1]);
        std::printf("      observed order toward exp(-nu t): %.2f\n", order);
        ck.expect(order > 0.85 && order < 1.15, "(a) first order in the time step");
    }
    {   // (b)
        const double k = 1e-13, dt = 1e-5; const int N = 50;
        Config c = closedBox(n0, n0); c.reactions = {ionIon(k)};
        p3::Fluid3D sim(c);
        for (int i = 0; i < N; ++i) sim.step(dt);
        const double exact = n0 / (1 + k * n0 * N * dt);
        std::printf("  (b) n+ %.9e, n- %.9e, exact %.9e (off by %.2e and %.2e)\n", sim.mean(1), sim.mean(2), exact,
                    std::fabs(sim.mean(1) - exact) / exact, std::fabs(sim.mean(2) - exact) / exact);
        ck.expect(std::fabs(sim.mean(1) - exact) / exact < 1e-10 && std::fabs(sim.mean(2) - exact) / exact < 1e-10, "(b) recombination lands on n0 / (1 + k n0 t)");
    }
    double negRate = 0, posRate = 0;
    {   // (c) and (d)
        Config c = closedBox(2e14, 0);
        auto& g = c.extra["grid"];
        g["nx"] = 12; g["ny"] = 10; g["nz"] = 8;
        for (const char* k : {"bc_xmin", "bc_xmax", "bc_ymin", "bc_ymax", "bc_zmin", "bc_zmax"}) g[k] = 0;
        c.extra["beam"]["S0_m3s"] = 1e21; c.extra["beam"]["sigma_x_m"] = 0.004; c.extra["beam"]["sigma_z_m"] = 0.004;
        c.reactions = {attach(2e-18), ionIon(1e-13), ionIon3(8e-38)};
        {
            Config cv = c; cv.extra["grid"]["phi_xmax_V"] = 60; cv.extra["grid"]["phi_ymax_V"] = -25;
            p3::Fluid3D sim(cv);
            const double dt = 1e-5; double worst = 0, lowest = 1e300;
            for (int k = 0; k < 40; ++k) {
                const double before = sim.totalCharge();
                sim.step(dt);
                double out = 0, gross = 0;
                for (int s = 0; s < 6; ++s) { const double I = sim.wallCurrent(s); out += I; gross += std::fabs(I); }
                if (k >= 1) worst = std::max(worst, std::fabs(sim.totalCharge() - before + dt * out) / (dt * gross));
                for (const auto& f : sim.n) for (double v : f) lowest = std::min(lowest, v);
            }
            std::printf("  (c) change of the box charge vs -dt * (sum of wall currents): gap %.3e; lowest density %.3e; mean Cl- %.3e\n", worst, lowest, sim.mean(2));
            ck.expect(worst < 1e-9, "(c) charge leaves only through the walls, with attachment and recombination on");
            ck.expect(lowest > -1e-3 && sim.mean(2) > 0, "(c) no density goes negative and negative ions are made");
        }
        p3::Fluid3D sim(c);                           // grounded walls
        for (int k = 0; k < 100; ++k) sim.step(1e-5);
        for (int s = 0; s < 6; ++s) { negRate += p3::wallParticleRate(sim.g, sim.tr[2], sim.phi, sim.n[2], s); posRate += p3::wallParticleRate(sim.g, sim.tr[1], sim.phi, sim.n[1], s); }
        double top = 0; for (double v : sim.phi) top = std::max(top, v);
        std::printf("  (d) grounded walls: plasma potential %.3f V; walls collect %.3e Cl- and %.3e Xe+ per second (mean Cl- %.3e, Xe+ %.3e)\n", top, negRate, posRate, sim.mean(2), sim.mean(1));
        ck.expect(top > 0 && std::fabs(negRate) * 100 < posRate, "(d) negative ions are held in the plasma");
    }
    {   // (e) the way a config file declares a negative ion: charge=0 for the shared reader, charge3d_<name> for the 3D model
        const double k = 2e-18, dt = 1e-6; const int N = 40;
        Config c = closedBox(n0, 0); c.reactions = {attach(k)};
        c.species[2].charge = 0; c.extra["transport"]["charge3d_Cl-"] = -1;
        p3::Fluid3D sim(c);
        for (int i = 0; i < N; ++i) sim.step(dt);
        const double be = n0 / std::pow(1 + k * sim.gasDensity() * dt, N);
        std::printf("  (e) charge given as [transport] charge3d_Cl- = -1: species charge %.0f, n_e off the formula by %.2e\n", sim.tr[2].s, std::fabs(sim.mean(0) - be) / be);
        ck.expect(sim.tr[2].s == -1 && std::fabs(sim.mean(0) - be) / be < 1e-10, "(e) the config-file spelling of a negative ion gives the same result");
    }
    return ck.finish("check 14");
}
