// main3d.cpp -- plasma3d driver: read config, step the 3D fluid model, write CSVs and a VTK file.
//   usage: plasma3d <config.cfg> [history.csv] [fields.csv] [fields.vtk]
// The VTK file (legacy ASCII, no library) opens in ParaView; the CSVs feed python/plot3d.py.
#include <chrono>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include "fluid3d.hpp"

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: plasma3d <config.cfg> [history.csv] [fields.csv] [fields.vtk]\n"; return 2; }
    const std::string histPath  = argc > 2 ? argv[2] : "history3d.csv";
    const std::string fieldPath = argc > 3 ? argv[3] : "fields3d.csv";
    const std::string vtkPath   = argc > 4 ? argv[4] : "fields3d.vtk";
    try {
        Config cfg = load_config(argv[1]);
        p3::Fluid3D sim(cfg);
        const p3::Grid& g = sim.g;
        double dt = 1e-6;
        auto sv = cfg.extra.find("solver2d");   // the 3D time step reuses this section name (config.hpp is frozen)
        if (sv != cfg.extra.end() && sv->second.count("dt_s")) dt = sv->second["dt_s"];

        std::ofstream hist(histPath);
        if (!hist) throw std::runtime_error("cannot write " + histPath);
        hist.precision(9);
        hist << "time_s,n_e_mean_m3";
        for (int idx : sim.speciesIdx) hist << ',' << cfg.species[idx].name << "_mean_m3";
        hist << ",charge_C,I_xmin_A,I_xmax_A,I_ymin_A,I_ymax_A,I_zmin_A,I_zmax_A\n";
        auto row = [&]() {
            hist << sim.time << ',' << sim.mean(0);
            for (size_t s = 1; s < sim.n.size(); ++s) hist << ',' << sim.mean((int)s);
            hist << ',' << sim.totalCharge();
            for (int s = 0; s < 6; ++s) hist << ',' << sim.wallCurrent(s);
            hist << '\n';
        };

        const int nOut = std::max(cfg.n_outputs, 2);
        const long nSteps = (long)std::llround(cfg.t_end / dt);
        const long every = std::max(1L, nSteps / nOut), tick = std::max(1L, nSteps / 10);
        const auto t0 = std::chrono::steady_clock::now();
        row();
        for (long k = 1; k <= nSteps; ++k) {
            sim.step(dt);
            if (k % every == 0 || k == nSteps) row();
            if (k % tick == 0) std::cout << "  step " << k << " of " << nSteps << ", n_e mean " << sim.mean(0) << " m^-3\n" << std::flush;
        }
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        std::ofstream fl(fieldPath);
        if (!fl) throw std::runtime_error("cannot write " + fieldPath);
        fl.precision(9);
        fl << "x_m,y_m,z_m,n_e_m3";
        for (int idx : sim.speciesIdx) fl << ',' << cfg.species[idx].name << "_m3";
        fl << ",phi_V,E_V_per_m\n";
        for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
            const int c = g.idx(i, j, k);
            fl << g.x(i) << ',' << g.y(j) << ',' << g.z(k);
            for (size_t s = 0; s < sim.n.size(); ++s) fl << ',' << sim.n[s][c];
            fl << ',' << sim.phi[c] << ',' << sim.Emag[c] << '\n';
        }

        // Legacy VTK: a block of nx x ny x nz cells = (nx+1)(ny+1)(nz+1) points, cell data in
        // the code's own cell order (x fastest), which is the order VTK expects.
        std::ofstream vtk(vtkPath);
        if (!vtk) throw std::runtime_error("cannot write " + vtkPath);
        vtk.precision(7);
        vtk << "# vtk DataFile Version 3.0\nplasma3d stand-in fields (placeholders, not the lab's plasma)\nASCII\n"
            << "DATASET STRUCTURED_POINTS\nDIMENSIONS " << g.nx + 1 << ' ' << g.ny + 1 << ' ' << g.nz + 1
            << "\nORIGIN 0 0 0\nSPACING " << g.dx << ' ' << g.dy << ' ' << g.dz << "\nCELL_DATA " << g.size() << '\n';
        auto scalar = [&](const std::string& name, const Field& v) {
            vtk << "SCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
            for (double x : v) vtk << x << '\n';
        };
        auto clean = [](std::string s) { for (char& ch : s) { if (ch == '+') ch = 'p'; else if (ch == '*') ch = 's'; } return s; };
        scalar("n_e_m3", sim.n[0]);
        for (size_t s = 1; s < sim.n.size(); ++s) scalar(clean(cfg.species[sim.speciesIdx[s - 1]].name) + "_m3", sim.n[s]);
        scalar("phi_V", sim.phi);
        scalar("E_V_per_m", sim.Emag);

        std::cout << "plasma3d: " << nSteps << " steps of " << dt << " s on " << g.nx << "x" << g.ny << "x" << g.nz
                  << " cells in " << secs << " s; linear-solver iterations per step: Poisson "
                  << (nSteps ? (double)sim.itPoisson / nSteps : 0) << ", transport " << (nSteps ? (double)sim.itTransport / nSteps : 0)
                  << "\nwrote " << histPath << ", " << fieldPath << ", " << vtkPath << "\nfinal means: n_e = " << sim.mean(0) << " m^-3";
        for (size_t s = 1; s < sim.n.size(); ++s) std::cout << ", " << cfg.species[sim.speciesIdx[s - 1]].name << " = " << sim.mean((int)s);
        std::cout << "\n";
        if (sim.limitedCells) std::cout << "note: the avalanche limit acted in " << sim.limitedCells << " cells on the last step (see fluid3d.hpp)\n";
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
