// fluid3d.hpp -- the 3D drift-diffusion + Poisson model on a box.
//
// The equations are those of the frozen 2D model (src/fluid2d.hpp), with a z direction:
//   d n_k/dt + div(Gamma_k) = S_k
//   Gamma_k = s_k mu_k n_k E - D_k grad n_k     (s_k = charge number, 0 for neutrals)
//   -div(eps0 grad phi) = rho,  E = -grad phi,  D_k = mu_k * T_k  (Einstein, T_k in volts)
// Numerics are unchanged: Scharfetter-Gummel fluxes, backward Euler in the densities,
// a semi-implicit Poisson solve first. Read the header of fluid2d.hpp for the reasons.
//
// What the rework adds (all OFF by default, so the stand-in case is the 2D physics):
//  * Electrodes: any WALL side can sit at a voltage ([grid] phi_xmax_V = ... etc.).
//    wallCurrent(side) reports the current each side collects.
//  * Field ionization (Townsend): alpha = A p exp(-B p / |E|) electron-ion pairs per
//    metre of electron drift. Off when townsend_A = 0. See step() for how it is kept
//    stable and conservative, and for the limit of what the grid can resolve.
//  * A spot source: the 2D beam (Gaussian in x, decaying in y) times a Gaussian in z.
//    With sigma_z_m absent or <= 0 the source is uniform along z: the 2D beam exactly.
//  * Negative ions (for example Cl- from electron attachment to chlorine): a species with
//    charge < 0 drifts and diffuses like an ion at the gas temperature ([transport]
//    mu_n_m2Vs, default mu_i). No config of the stand-in case has one. The frozen config
//    reader refuses "charge=-1" (the 0D model gets n_e from neutrality), so a config file
//    declares the species with charge=0 and gives its real charge to the 3D model alone:
//        [transport]
//        charge3d_Cl- = -1
//  * Reactions that use up charge (attachment e + M => M-, recombination A+ + B- => ...)
//    follow a second rule, described at reactions(): every species in the reaction gains or
//    loses the identical number of events, so the box charge changes only through the walls.
//    The stand-in reactions use up no charge, so they keep the 2D rule unchanged.
//
// Shared with 2D by including the frozen header, not copied: Transport, bernoulli(),
// the phys2 constants, and the Config reader. Electron temperature is still a constant.
#pragma once
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "../../src/config.hpp"
#include "../../src/fluid2d.hpp"   // shared, frozen: phys2, bernoulli, Transport
#include "grid3d.hpp"
#include "poisson3d.hpp"

namespace p3 {

// Assemble the implicit transport equation for ONE species on a given potential:
//   (n_new - n_old)/dt + div(Gamma_SG(n_new)) + loss * n_new = src
// src is normally >= 0 (m^-3 s^-1); a reaction that uses up charge makes it negative, by
// less than nOld / dt (see Fluid3D::reactions), so the right-hand side stays positive.
// loss (1/s) is normally >= 0, which keeps the matrix an
// M-matrix so densities cannot go negative. A negative loss is a GAIN proportional
// to n_new (field ionization); step() bounds it so the diagonal stays dominant.
inline void assembleTransport(const Grid& g, const Transport& T, const Field& phi, double dt,
                              const Field& nOld, const Field& src, const Field& loss, Stencil& A) {
    A.reset(g.size());
    for (int k = 0; k < g.nz; ++k)
        for (int j = 0; j < g.ny; ++j)
            for (int i = 0; i < g.nx; ++i) {
                const int c = g.idx(i, j, k);
                A.aC[c] = 1.0 / dt + loss[c];
                A.b[c]  = nOld[c] / dt + src[c];
                for (int fc = 0; fc < 6; ++fc) {
                    const Face F = faceOf(g, i, j, k, fc);
                    if (F.nb >= 0) {
                        // a = s (phi_C - phi_N) / VT : voltage drop across the face in thermal units.
                        const double a = T.s * (phi[c] - phi[F.nb]) / T.VT;
                        const double w = T.D / (F.h * F.h);
                        A.aC[c] += w * bernoulli(-a);
                        A.a[fc][c] -= w * bernoulli(a);
                    } else if (g.bc[F.side] == WALL) {
                        // Wall sits h/2 away with a fixed density: same flux law over half a cell.
                        const double a = T.s * (phi[c] - g.phiWall[F.side]) / T.VT;
                        const double w = 2.0 * T.D / (F.h * F.h);
                        A.aC[c] += w * bernoulli(-a);
                        A.b[c]  += w * bernoulli(a) * g.nWall[F.side];
                    }
                }
            }
}

// div( D grad n ) at each cell, same face rules as above (used by the Poisson right-hand side).
inline void diffusionDivergence(const Grid& g, double D, const Field& n, Field& out) {
    out.assign(g.size(), 0.0);
    for (int k = 0; k < g.nz; ++k)
        for (int j = 0; j < g.ny; ++j)
            for (int i = 0; i < g.nx; ++i) {
                const int c = g.idx(i, j, k);
                double s = 0;
                for (int fc = 0; fc < 6; ++fc) {
                    const Face F = faceOf(g, i, j, k, fc);
                    if (F.nb >= 0) s += D * (n[F.nb] - n[c]) / (F.h * F.h);
                    else if (g.bc[F.side] == WALL) s += 2.0 * D * (g.nWall[F.side] - n[c]) / (F.h * F.h);
                }
                out[c] = s;
            }
}

// Particles per second of one species leaving the box through one WALL side, from the
// same Scharfetter-Gummel wall flux the transport matrix uses (so it is exactly what
// the step removed). Zero for a SYM side.
inline double wallParticleRate(const Grid& g, const Transport& T, const Field& phi, const Field& n, int side) {
    if (g.bc[side] != WALL) return 0.0;
    const int axis = side >> 1, a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
    const double h = g.h(axis), area = g.faceArea(axis);
    int ijk[3];
    ijk[axis] = (side & 1) ? g.count(axis) - 1 : 0;
    double tot = 0;
    for (int p = 0; p < g.count(a1); ++p)
        for (int q = 0; q < g.count(a2); ++q) {
            ijk[a1] = p; ijk[a2] = q;
            const int c = g.idx(ijk[0], ijk[1], ijk[2]);
            const double a = T.s * (phi[c] - g.phiWall[side]) / T.VT;
            tot += 2.0 * T.D / h * (bernoulli(-a) * n[c] - bernoulli(a) * g.nWall[side]) * area;
        }
    return tot;
}

class Fluid3D {
public:
    Grid g;
    Field phi;
    std::vector<Field> n;            // n[0] = electrons, n[1+k] = k-th evolved species of the config
    std::vector<int>   speciesIdx;   // config species index of n[1+k]
    std::vector<Transport> tr;       // same ordering as n
    double Te = 2.0;                 // eV, held constant
    double time = 0;
    bool reactionsOn = true, beamOn = true, poissonOn = true;
    Field beam;                      // prescribed pair-production profile, m^-3 s^-1
    double beamExciteRatio = 0;
    int ionIdx = -1, metaIdx = -1;   // positions in n[] that the beam feeds
    // Field ionization, SI: alpha = A p exp(-B p / |E|).  A in 1/(m Pa), B in V/(m Pa). A = 0: off.
    double townsendA = 0, townsendB = 0;
    Field Emag, nuIon;               // |E| (V/m) and the field-ionization frequency (1/s) of the last step
    double linTol = 1e-14;           // BiCGStab relative tolerance
    // Run report: linear-solver iterations and how many cells hit the avalanche limit last step.
    long steps = 0, itPoisson = 0, itTransport = 0;
    int limitedCells = 0;

    explicit Fluid3D(const Config& c) : c_(c) {
        auto has = [&](const char* sec, const char* key) {
            auto s = c_.extra.find(sec);
            return s != c_.extra.end() && s->second.count(key) > 0;
        };
        auto ex = [&](const char* sec, const char* key, double d) { return has(sec, key) ? c_.extra.at(sec).at(key) : d; };

        g.init((int)ex("grid", "nx", 32), (int)ex("grid", "ny", 32), (int)ex("grid", "nz", 32),
               ex("grid", "Lx_m", 0.02), ex("grid", "Ly_m", 0.02), ex("grid", "Lz_m", 0.02));
        // Side types (0 = wall: absorbing; 1 = mirror) and wall potentials, in face-number order.
        const char* bcKey[6]  = {"bc_xmin", "bc_xmax", "bc_ymin", "bc_ymax", "bc_zmin", "bc_zmax"};
        const char* phiKey[6] = {"phi_xmin_V", "phi_xmax_V", "phi_ymin_V", "phi_ymax_V", "phi_zmin_V", "phi_zmax_V"};
        for (int s = 0; s < 6; ++s) {
            g.bc[s] = ex("grid", bcKey[s], 0) != 0 ? SYM : WALL;
            g.phiWall[s] = ex("grid", phiKey[s], 0.0);
        }

        Te = c_.Te0;
        const double mu_e = ex("transport", "mu_e_m2Vs", 40), mu_i = ex("transport", "mu_i_m2Vs", 0.16);
        townsendA = ex("transport", "townsend_A_per_m_Pa", 0.0);
        townsendB = ex("transport", "townsend_B_V_per_m_Pa", 0.0);
        linTol    = ex("solver2d", "lin_tol", 1e-14);
        const double Tgas_V = phys2::kB * c_.Tgas / phys2::e;
        ngas_ = c_.pressure / (phys2::kB * c_.Tgas);

        int nfixed = 0;
        for (const Species& s : c_.species) if (s.fixed) ++nfixed;
        if (nfixed == 0) throw std::runtime_error("need at least one fixed (background gas) species");
        nfix_ = ngas_ / nfixed;

        // Electrons first, then every evolved species of the config, as in 2D.
        tr.push_back({-1.0, mu_e * Te, Te});
        double ne0 = 0;
        for (size_t i = 0; i < c_.species.size(); ++i) {
            const Species& s = c_.species[i];
            if (s.fixed) continue;
            Transport t;
            const std::string qKey = "charge3d_" + s.name;      // 3D-only charge, see the header
            const double charge = has("transport", qKey.c_str()) ? ex("transport", qKey.c_str(), 0) : s.charge;
            t.s = charge;
            if (charge > 0) { t.D = mu_i * Tgas_V; t.VT = Tgas_V; if (ionIdx < 0) ionIdx = (int)tr.size(); }
            else if (charge < 0) { t.D = ex("transport", "mu_n_m2Vs", mu_i) * Tgas_V; t.VT = Tgas_V; }   // negative ion
            else {
                t.D = 0;
                for (const Wall& w : c_.walls) if (w.species == (int)i && !w.bohm) t.D = w.Dp / c_.pressure;
                if (metaIdx < 0) metaIdx = (int)tr.size();
            }
            speciesIdx.push_back((int)i);
            tr.push_back(t);
            ne0 += charge * s.n0;     // electrons start neutralizing the initial ions
        }
        const int N = g.size();
        n.assign(tr.size(), Field(N, 0.0));
        std::fill(n[0].begin(), n[0].end(), std::max(ne0, 1.0));
        for (size_t k = 0; k < speciesIdx.size(); ++k)
            std::fill(n[k + 1].begin(), n[k + 1].end(), c_.species[speciesIdx[k]].n0);
        phi.assign(N, 0.0);
        Emag.assign(N, 0.0);
        nuIon.assign(N, 0.0);

        // Stand-in source: Gaussian in x, decaying in y from the y = 0 side, and either
        // uniform along z (the 2D beam) or a Gaussian in z (a spot). EVERY number is a placeholder.
        beam.assign(N, 0.0);
        const double S0 = ex("beam", "S0_m3s", 0), xc = ex("beam", "x_center_m", 0.5 * g.Lx);
        const double sx = ex("beam", "sigma_x_m", 0.001), dep = ex("beam", "depth_y_m", 0.005);
        const double zc = ex("beam", "z_center_m", 0.5 * g.Lz), sz = ex("beam", "sigma_z_m", 0.0);
        beamExciteRatio = ex("beam", "excite_ratio", 0);
        for (int k = 0; k < g.nz; ++k)
            for (int j = 0; j < g.ny; ++j)
                for (int i = 0; i < g.nx; ++i) {
                    const double X = g.x(i) - xc, Z = g.z(k) - zc;
                    const double fz = sz > 0 ? std::exp(-Z * Z / (2 * sz * sz)) : 1.0;
                    beam[g.idx(i, j, k)] = S0 * std::exp(-X * X / (2 * sx * sx)) * std::exp(-g.y(j) / dep) * fz;
                }
    }

    const Config& config() const { return c_; }
    double gasDensity() const { return ngas_; }
    int nSpecies() const { return (int)n.size(); }
    double density(int cfgSpecies, int cell) const {
        if (c_.species[cfgSpecies].fixed) return nfix_;
        for (size_t k = 0; k < speciesIdx.size(); ++k) if (speciesIdx[k] == cfgSpecies) return std::max(n[k + 1][cell], 0.0);
        return 0.0;
    }

    // Production and loss-frequency of every species from the config's reaction list
    // (same rule as Fluid2D::reactions; loss is a frequency so the step treats it implicitly).
    //
    // Second rule, for a reaction that USES UP charge (the electron or a charged evolved
    // species ends with fewer than it started with: attachment, recombination). With the
    // first rule its reactants would each lose a different amount in a step (each loss
    // follows that species' own new density) and its products a third amount, so charge
    // would appear or vanish while the plasma changes. Instead the number of events in
    // the step is fixed once per cell,
    //     a = R dt / (1 + R dt / m),   m = the scarcest reactant (density / number used),
    // and every species gets its net count times a / dt as a plain source (negative for
    // what is used up). a < m, so nothing is used up that is not there; for one reactant
    // this is exactly the backward-Euler loss. Reactions sharing a reactant in a cell draw
    // on what the earlier ones left.
    void reactions(std::vector<Field>& P, std::vector<Field>& L, double dt) const {
        const int N = g.size();
        P.assign(n.size(), Field(N, 0.0));
        L.assign(n.size(), Field(N, 0.0));
        auto slot = [&](int cfgSp) {   // position in n[] of a config species; -1 = electron -> 0; fixed -> -1
            if (cfgSp == -1) return 0;
            for (size_t k = 0; k < speciesIdx.size(); ++k) if (speciesIdx[k] == cfgSp) return (int)k + 1;
            return -1;
        };
        // Rate coefficients k = A Te^B exp(-E/Te) depend only on the (constant) Te: once per call.
        std::vector<double> kRate;
        for (const Reaction& r : c_.reactions) kRate.push_back(r.A * std::pow(Te, r.B) * std::exp(-r.E / Te));
        // Net count of every evolved species in each reaction, and whether it uses up charge.
        std::vector<std::vector<int>> net(c_.reactions.size(), std::vector<int>(n.size(), 0));
        std::vector<char> usesCharge(c_.reactions.size(), 0);
        for (size_t ri = 0; ri < c_.reactions.size(); ++ri) {
            for (const Term& t : c_.reactions[ri].reactants) { const int s = slot(t.species); if (s >= 0) net[ri][s] -= t.count; }
            for (const Term& t : c_.reactions[ri].products)  { const int s = slot(t.species); if (s >= 0) net[ri][s] += t.count; }
            for (size_t s = 0; s < n.size(); ++s) if (tr[s].s != 0 && net[ri][s] < 0) usesCharge[ri] = 1;
        }
        auto power = [](double x, int count) { return count == 1 ? x : std::pow(x, count); };
        std::vector<double> left(n.size());
        for (int cell = 0; cell < N; ++cell) {
            const double ne = std::max(n[0][cell], 0.0);
            for (size_t s = 0; s < n.size(); ++s) left[s] = std::max(n[s][cell], 0.0);
            for (size_t ri = 0; ri < c_.reactions.size(); ++ri) {
                const Reaction& r = c_.reactions[ri];
                double rate = kRate[ri];
                for (const Term& t : r.reactants) rate *= power(t.species < 0 ? ne : density(t.species, cell), t.count);
                if (rate <= 0) continue;
                if (usesCharge[ri]) {
                    double m = 1e300;
                    for (size_t s = 0; s < n.size(); ++s) if (net[ri][s] < 0) m = std::min(m, left[s] / -net[ri][s]);
                    if (!(m > 0)) continue;
                    const double a = rate * dt / (1.0 + rate * dt / m);
                    for (size_t s = 0; s < n.size(); ++s) {
                        if (net[ri][s] == 0) continue;
                        P[s][cell] += net[ri][s] * a / dt;
                        if (net[ri][s] < 0) left[s] += net[ri][s] * a;
                    }
                    continue;
                }
                for (const Term& t : r.reactants) {
                    const int s = slot(t.species);
                    if (s < 0) continue;
                    L[s][cell] += t.count * rate / std::max(n[s][cell], 1.0);
                }
                for (const Term& t : r.products) {
                    const int s = slot(t.species);
                    if (s >= 0) P[s][cell] += t.count * rate;
                }
            }
        }
    }

    // One time step of length dt.
    void step(double dt) {
        const int N = g.size();
        const double q = phys2::e;

        // 1. Field from a Poisson equation that already knows how the charges will move.
        if (poissonOn && g.hasWall()) {
            Field kappa(N, phys2::eps0), f(N, 0.0), lap;
            for (size_t s = 0; s < n.size(); ++s) {
                if (tr[s].s == 0) continue;
                const double mu = tr[s].D / tr[s].VT;
                for (int c = 0; c < N; ++c) {
                    kappa[c] += dt * q * std::fabs(tr[s].s) * mu * std::max(n[s][c], 0.0);
                    f[c]     += q * tr[s].s * n[s][c];
                }
                diffusionDivergence(g, tr[s].D, n[s], lap);
                for (int c = 0; c < N; ++c) f[c] += dt * q * tr[s].s * lap[c];
            }
            Stencil A;
            assemblePoisson(g, kappa, f, A);
            itPoisson += solveStencil(g, A, phi, linTol);
        }
        fieldMagnitude(g, phi, Emag);

        // 2. Sources and sinks from the reactions and the beam.
        std::vector<Field> P(n.size(), Field(N, 0.0)), L(n.size(), Field(N, 0.0));
        if (reactionsOn) reactions(P, L, dt);
        if (beamOn) for (int c = 0; c < N; ++c) {
            P[0][c] += beam[c];
            if (ionIdx >= 0)  P[ionIdx][c]  += beam[c];
            if (metaIdx >= 0) P[metaIdx][c] += beamExciteRatio * beam[c];
        }

        // 2b. Field ionization. An electron drifting a distance dl makes alpha*dl pairs, so
        // the pair rate is nu * n_e with nu = alpha * mu_e * |E|. It goes into the ELECTRON
        // equation as an implicit gain (a negative loss), which stays stable as long as the
        // avalanche grows by less than a factor ~2 per cell; alpha is capped at 0.5 / (largest
        // cell width) to guarantee that. limitedCells counts the cells where the cap acted:
        // there the grid cannot resolve the avalanche and the result is a lower bound.
        // The ions get the identical number of pairs after the electron solve (step 3).
        limitedCells = 0;
        std::fill(nuIon.begin(), nuIon.end(), 0.0);
        if (townsendA > 0 && ionIdx >= 0) {
            const double p = c_.pressure, mu_e = tr[0].D / tr[0].VT;
            const double alphaMax = 0.5 / std::max(g.dx, std::max(g.dy, g.dz));
            for (int c = 0; c < N; ++c) {
                const double E = Emag[c];
                if (E <= 0) continue;
                double alpha = townsendA * p * std::exp(-townsendB * p / E);
                if (alpha > alphaMax) { alpha = alphaMax; ++limitedCells; }
                nuIon[c] = alpha * mu_e * E;
                L[0][c] -= nuIon[c];
            }
        }

        // 3. Implicit transport of every species on the new field (electrons first).
        for (size_t s = 0; s < n.size(); ++s) {
            Stencil A;
            assembleTransport(g, tr[s], phi, dt, n[s], P[s], L[s], A);
            itTransport += solveStencil(g, A, n[s], linTol);
            if (s == 0 && townsendA > 0 && ionIdx >= 0)
                for (int c = 0; c < N; ++c) P[ionIdx][c] += nuIon[c] * std::max(n[0][c], 0.0);
        }
        time += dt;
        ++steps;
    }

    double mean(int s) const { double t = 0; for (double v : n[s]) t += v; return t / g.size(); }
    double maxOf(int s) const { double m = 0; for (double v : n[s]) m = std::max(m, v); return m; }
    // Net charge in the box, coulombs (a real total; the 2D model reports C per metre).
    double totalCharge() const {
        double t = 0;
        for (size_t s = 0; s < n.size(); ++s) { double sum = 0; for (double v : n[s]) sum += v; t += tr[s].s * sum; }
        return t * phys2::e * g.cellVolume();
    }
    // Current collected by one side, amperes: positive when net positive charge leaves the
    // plasma through it (ions arriving count +, electrons arriving count -).
    double wallCurrent(int side) const {
        double I = 0;
        for (size_t s = 0; s < n.size(); ++s)
            if (tr[s].s != 0) I += tr[s].s * wallParticleRate(g, tr[s], phi, n[s], side);
        return I * phys2::e;
    }

private:
    Config c_;                       // a copy, so the model does not depend on the caller's object
    double ngas_ = 0, nfix_ = 0;
};

} // namespace p3
