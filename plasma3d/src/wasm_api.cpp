// wasm_api.cpp -- a small C interface around p3::Fluid3D for the browser viewer.
//
// The viewer (plasma3d/viewer/) runs THIS solver, compiled to WebAssembly by
// build_viewer.sh, so what is on screen is the same code the checks verify. The viewer
// writes an ordinary config file into the module's in-memory file system and calls
// p3_load on it: the config a view is running can be copied out and given to the
// native plasma3d program unchanged.
//
// Nothing here is physics. Every function returns plain numbers or pointers into the
// model's own arrays (doubles, cell order x fastest).
#include <cmath>
#include <memory>
#include <string>
#include "fluid3d.hpp"

namespace {
std::unique_ptr<p3::Fluid3D> sim;
std::string lastError;
long itMark = 0, stepMark = 0;
}

extern "C" {

const char* p3_error() { return lastError.c_str(); }

// Build the model from a config file. keepState != 0 carries the current densities,
// potential and time over when the grid and the species count are unchanged, so a
// changed voltage or pressure acts on the plasma that is already there.
int p3_load(const char* path, int keepState) {
    try {
        Config cfg = load_config(path);
        std::unique_ptr<p3::Fluid3D> next(new p3::Fluid3D(cfg));
        if (keepState && sim && sim->g.size() == next->g.size() && sim->g.nx == next->g.nx && sim->g.ny == next->g.ny &&
            sim->n.size() == next->n.size()) {
            next->n = sim->n; next->phi = sim->phi; next->time = sim->time;
        }
        sim = std::move(next);
        itMark = 0; stepMark = 0;
        lastError.clear();
        return 0;
    } catch (const std::exception& e) { lastError = e.what(); return -1; }
}

// Advance n steps of dt seconds. Returns 0, or -1 with p3_error() set. After an error
// the model may be part-way through a step: load a config again before going on.
int p3_step(int n, double dt) {
    if (!sim) { lastError = "no model loaded"; return -1; }
    try {
        for (int k = 0; k < n; ++k) sim->step(dt);
        for (const Field& f : sim->n) for (double v : f) if (!std::isfinite(v)) throw std::runtime_error("a density became infinite");
        return 0;
    } catch (const std::exception& e) { lastError = e.what(); return -1; }
}

int    p3_dim(int axis)       { return sim ? sim->g.count(axis) : 0; }
double p3_length(int axis)    { return sim ? (axis == 0 ? sim->g.Lx : axis == 1 ? sim->g.Ly : sim->g.Lz) : 0; }
int    p3_species()           { return sim ? (int)sim->n.size() : 0; }
double p3_time()              { return sim ? sim->time : 0; }
double p3_steps()             { return sim ? (double)sim->steps : 0; }
double p3_gas_density()       { return sim ? sim->gasDensity() : 0; }
double* p3_density(int s)     { return sim && s >= 0 && s < (int)sim->n.size() ? sim->n[s].data() : nullptr; }
double* p3_phi()              { return sim ? sim->phi.data() : nullptr; }
double* p3_emag()             { return sim ? sim->Emag.data() : nullptr; }
double* p3_nu_ion()           { return sim ? sim->nuIon.data() : nullptr; }
double* p3_beam()             { return sim ? sim->beam.data() : nullptr; }
double p3_mean(int s)         { return sim ? sim->mean(s) : 0; }
double p3_max(int s)          { return sim ? sim->maxOf(s) : 0; }
double p3_total_charge()      { return sim ? sim->totalCharge() : 0; }
double p3_wall_current(int s) { return sim ? sim->wallCurrent(s) : 0; }
// Particles of species s reaching wall `side` per second (0 for a mirror side).
double p3_wall_rate(int s, int side) {
    return sim && s >= 0 && s < (int)sim->n.size() ? p3::wallParticleRate(sim->g, sim->tr[s], sim->phi, sim->n[s], side) : 0;
}
int    p3_limited_cells()     { return sim ? sim->limitedCells : 0; }
// Linear-solver iterations per step since the last call.
double p3_iterations() {
    if (!sim) return 0;
    const long it = sim->itPoisson + sim->itTransport, st = sim->steps;
    const double r = st > stepMark ? double(it - itMark) / double(st - stepMark) : 0;
    itMark = it; stepMark = st;
    return r;
}

} // extern "C"
