// grid3d.hpp -- the 3D Cartesian box grid (x-y-z) of the reworked 3D model.
//
// Same idea as the frozen src/grid2d.hpp (cell-centered finite volumes: unknowns at
// cell centers, fluxes on cell faces), with a third direction. Everything 3D lives in
// namespace p3, so one program can include the frozen 2D headers next to these.
//
// ONE NUMBERING FOR EVERYTHING (the rework's main change from the 2D layout):
//     f = 0: -x   1: +x   2: -y   3: +y   4: -z   5: +z
// The same number f names a face of a cell, the box side that face lies on when it
// is a boundary face, and the stencil coefficient that couples across it. So there
// is no "which coefficient does face f go to" selector that could silently send a
// z face to the wrong slot. The opposite face is f ^ 1, the axis is f >> 1.
//
// Totals here are real totals (m^3, m^2), not "per metre of depth" as in 2D.
#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>
#include "../../src/grid2d.hpp"   // shared, frozen: Field, BCType (WALL, SYM)

namespace p3 {

enum Side { XMIN = 0, XMAX = 1, YMIN = 2, YMAX = 3, ZMIN = 4, ZMAX = 5 };

struct Grid {
    int nx = 0, ny = 0, nz = 0;
    double Lx = 0, Ly = 0, Lz = 0, dx = 0, dy = 0, dz = 0;
    BCType bc[6]      = {WALL, WALL, WALL, WALL, WALL, WALL};
    double phiWall[6] = {0, 0, 0, 0, 0, 0};   // potential on a WALL side, V (an electrode when not 0)
    double nWall[6]   = {0, 0, 0, 0, 0, 0};   // density on a WALL side, m^-3 (0 = perfectly absorbing)

    void init(int nx_, int ny_, int nz_, double Lx_, double Ly_, double Lz_) {
        if (nx_ < 2 || ny_ < 2 || nz_ < 2) throw std::runtime_error("grid needs at least 2 x 2 x 2 cells");
        if (!(Lx_ > 0 && Ly_ > 0 && Lz_ > 0)) throw std::runtime_error("box lengths must be positive");
        nx = nx_; ny = ny_; nz = nz_; Lx = Lx_; Ly = Ly_; Lz = Lz_;
        dx = Lx / nx; dy = Ly / ny; dz = Lz / nz;
    }
    int size() const { return nx * ny * nz; }
    // x runs fastest, z slowest. Strides: 1, nx, nx*ny.
    int idx(int i, int j, int k) const { return (k * ny + j) * nx + i; }
    int stride(int axis) const { return axis == 0 ? 1 : axis == 1 ? nx : nx * ny; }
    int count(int axis) const { return axis == 0 ? nx : axis == 1 ? ny : nz; }
    double h(int axis) const { return axis == 0 ? dx : axis == 1 ? dy : dz; }
    double x(int i) const { return (i + 0.5) * dx; }
    double y(int j) const { return (j + 0.5) * dy; }
    double z(int k) const { return (k + 0.5) * dz; }
    double cellVolume() const { return dx * dy * dz; }
    // Area of a face whose normal is along `axis` (the product of the other two spacings).
    double faceArea(int axis) const { return axis == 0 ? dy * dz : axis == 1 ? dx * dz : dx * dy; }
    bool hasWall() const { for (int s = 0; s < 6; ++s) if (bc[s] == WALL) return true; return false; }
};

// One face of one cell. nb >= 0: interior face, nb is the neighbor cell.
// nb < 0: boundary face; it lies on box side `side` (always equal to the face number).
// h: center-to-center distance across an interior face, or the full cell width normal
// to a boundary face (the wall sits h/2 from the cell center). area: the face area.
struct Face { int nb; int side; double h; double area; };

inline Face faceOf(const Grid& g, int i, int j, int k, int f) {
    if (f < 0 || f > 5) throw std::runtime_error("face index must be 0..5");
    const int axis = f >> 1, dir = (f & 1) ? +1 : -1;
    const int pos = axis == 0 ? i : axis == 1 ? j : k;
    const bool inside = dir > 0 ? pos + 1 < g.count(axis) : pos > 0;
    return Face{inside ? g.idx(i, j, k) + dir * g.stride(axis) : -1, f, g.h(axis), g.faceArea(axis)};
}

} // namespace p3
