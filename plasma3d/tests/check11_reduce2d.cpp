// Check 11 -- reactions, the spot source, and the z-uniform reduction to the 2D result.
//
// (a) The frozen 2D stand-in config, given a z direction with mirror z sides and no
//     sigma_z (source uniform along z), must reproduce the frozen 2D model in every z
//     layer: densities, potential and means, and the 3D total charge must equal the 2D
//     total per metre times Lz. Both real classes run in this one program.
//       quick (ctest): 200 steps against a live 2D run.
//       --full: the whole 5,000-step stand-in case against the saved fields2d.csv.
// (b) A centered spot gives a solution mirror symmetric in x and in z and unchanged by
//     swapping x and z.
// (c) The spot source integrates to its analytic value.
//
// Tolerances (PROPOSED): (a) 1e-9 of the field maximum (1e-8 against the CSV, which keeps
// 9 digits), totals 1e-9 of the gross charge; (b) 1e-9; (c) 2e-3 (midpoint rule on 32^3).
// Run from the repository root (ctest does), since it reads config/ and fields2d.csv.
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include "../src/fluid3d.hpp"
#include "../../tests/checkutil.hpp"

static double fieldMax(const Field& f) { double m = 0; for (double v : f) m = std::max(m, std::fabs(v)); return m; }

int main(int argc, char** argv) {
    Checker ck;
    const bool full = argc > 1 && std::strcmp(argv[1], "--full") == 0;
    std::printf("check 11: reduction to 2D, spot symmetry, source integral%s\n", full ? " (FULL run against fields2d.csv)" : "");
    try {
        // ---- (a) ----
        Config c2 = load_config("config/argon2d_standin.cfg");
        Config c3 = c2;
        const double Lz = 0.005; const int nz = 4;
        c3.extra["grid"]["nz"] = nz; c3.extra["grid"]["Lz_m"] = Lz;
        c3.extra["grid"]["bc_zmin"] = 1; c3.extra["grid"]["bc_zmax"] = 1;
        Fluid2D s2(c2);
        p3::Fluid3D s3(c3);
        const double dt = c2.extra["solver2d"]["dt_s"];
        const long steps = full ? std::llround(c2.t_end / dt) : 200;
        for (long k = 0; k < steps; ++k) { if (!full) s2.step(dt); s3.step(dt); }

        std::vector<Field> ref(s2.n.size()); Field refPhi;
        if (full) {
            std::ifstream in("fields2d.csv");
            if (!in) throw std::runtime_error("cannot open fields2d.csv (run from the repository root)");
            std::string line; std::getline(in, line);
            refPhi.clear();
            while (std::getline(in, line)) {
                std::istringstream ss(line); std::string tok; std::vector<double> v;
                while (std::getline(ss, tok, ',')) v.push_back(std::stod(tok));
                if (v.size() != 2 + ref.size() + 1) throw std::runtime_error("unexpected column count in fields2d.csv");
                for (size_t s = 0; s < ref.size(); ++s) ref[s].push_back(v[2 + s]);
                refPhi.push_back(v.back());
            }
            if ((int)refPhi.size() != s2.g.size()) throw std::runtime_error("fields2d.csv does not hold nx * ny rows");
        } else { ref = s2.n; refPhi = s2.phi; }

        const int layer = s3.g.nx * s3.g.ny;
        double worstN = 0, worstPhi = 0;
        for (size_t s = 0; s < ref.size(); ++s) {
            const double m = fieldMax(ref[s]);
            for (int k = 0; k < nz; ++k) for (int q = 0; q < layer; ++q) worstN = std::max(worstN, std::fabs(s3.n[s][k * layer + q] - ref[s][q]) / m);
        }
        const double mPhi = fieldMax(refPhi);
        for (int k = 0; k < nz; ++k) for (int q = 0; q < layer; ++q) worstPhi = std::max(worstPhi, std::fabs(s3.phi[k * layer + q] - refPhi[q]) / mPhi);
        std::printf("  (a) %ld steps, every z layer vs 2D: densities %.2e, potential %.2e of the field maximum\n", steps, worstN, worstPhi);
        const double tol = full ? 1e-8 : 1e-9;
        ck.expect(worstN < tol && worstPhi < tol, "(a) z-uniform 3D equals the 2D model in every z layer");
        if (!full) {
            double worstMean = 0, gross = 0;
            for (size_t s = 0; s < s2.n.size(); ++s) {
                worstMean = std::max(worstMean, std::fabs(s3.mean((int)s) - s2.mean((int)s)) / s2.mean((int)s));
                double sum = 0; for (double v : s2.n[s]) sum += v;
                gross += std::fabs(s2.tr[s].s) * sum * phys2::e * s2.g.cellArea() * Lz;
            }
            const double gapQ = std::fabs(s3.totalCharge() - s2.totalCharge() * Lz) / gross;
            std::printf("      volume means %.2e; 3D charge vs 2D charge per metre times Lz: %.2e of the gross charge\n", worstMean, gapQ);
            ck.expect(worstMean < 1e-9 && gapQ < 1e-9, "(a) means match and the total charge scales by Lz");
        }

        // ---- (b) ----
        if (!full) {
            Config cs = load_config("plasma3d/config/argon3d_standin.cfg");
            cs.extra["grid"]["nx"] = 16; cs.extra["grid"]["ny"] = 16; cs.extra["grid"]["nz"] = 16;
            p3::Fluid3D sp(cs);
            for (int k = 0; k < 50; ++k) sp.step(1e-6);
            const p3::Grid& g = sp.g;
            double worst = 0, lo = 1e300, hi = 0;
            for (size_t s = 0; s <= sp.n.size(); ++s) {
                const Field& f = s < sp.n.size() ? sp.n[s] : sp.phi;
                const double m = fieldMax(f);
                for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
                    const double v = f[g.idx(i, j, k)];
                    worst = std::max(worst, std::fabs(v - f[g.idx(g.nx - 1 - i, j, k)]) / m);
                    worst = std::max(worst, std::fabs(v - f[g.idx(i, j, g.nz - 1 - k)]) / m);
                    worst = std::max(worst, std::fabs(v - f[g.idx(k, j, i)]) / m);
                    if (s == 0) { lo = std::min(lo, v); hi = std::max(hi, v); }
                }
            }
            std::printf("  (b) centered spot on 16^3, 50 steps: n_e spans %.1e to %.1e; symmetry gap %.2e\n", lo, hi, worst);
            ck.expect(worst < 1e-9 && hi > 100 * lo, "(b) spot solution is mirror symmetric in x and z and unchanged by swapping x and z");

            // ---- (c) ----
            Config cf = load_config("plasma3d/config/argon3d_standin.cfg");
            p3::Fluid3D sf(cf);
            double sum = 0; for (double v : sf.beam) sum += v * sf.g.cellVolume();
            auto& b = cf.extra["beam"];
            const double gx = b["sigma_x_m"] * std::sqrt(2 * 3.14159265358979323846) * std::erf(sf.g.Lx / (2 * std::sqrt(2.0) * b["sigma_x_m"]));
            const double gz = b["sigma_z_m"] * std::sqrt(2 * 3.14159265358979323846) * std::erf(sf.g.Lz / (2 * std::sqrt(2.0) * b["sigma_z_m"]));
            const double gy = b["depth_y_m"] * (1 - std::exp(-sf.g.Ly / b["depth_y_m"]));
            const double exact = b["S0_m3s"] * gx * gy * gz;
            std::printf("  (c) source integral %.4e per second, analytic %.4e, difference %.2e\n", sum, exact, std::fabs(sum - exact) / exact);
            ck.expect(std::fabs(sum - exact) / exact < 2e-3, "(c) the spot source integrates to its analytic value");
        }
    } catch (const std::exception& e) {
        std::printf("  error: %s\n", e.what());
        ck.expect(false, "check ran without an error");
    }
    return ck.finish("check11_reduce2d");
}
