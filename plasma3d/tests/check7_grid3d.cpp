// Check 7 -- the 3D grid: every interior face is seen identically from both of its cells.
//
// A deliberately non-cubic 5 x 4 x 3 box with a different spacing on every axis, so a
// mixed-up axis cannot hide. Also proves that the raw neighbor offsets inside
// applyStencil() are the ones faceOf() uses, and that faces 0..3 of every z layer are
// the frozen 2D grid's faces (both headers in ONE program: the namespace works).
//
// Tolerances: counts and indices exact; lengths, areas and volumes within 1e-12 relative.
#include <cstdio>
#include <vector>
#include "../src/poisson3d.hpp"
#include "../../tests/checkutil.hpp"

static bool close(double a, double b) { return std::fabs(a - b) <= 1e-12 * std::max(std::fabs(a), std::fabs(b)); }

int main() {
    Checker ck;
    p3::Grid g; g.init(5, 4, 3, 1.0, 0.6, 0.9);   // dx 0.2, dy 0.15, dz 0.3
    const int N = g.size();
    std::printf("check 7: 3D grid faces on a 5 x 4 x 3 box (dx %.2f, dy %.2f, dz %.2f)\n", g.dx, g.dy, g.dz);

    // Index order: x fastest, z slowest, every cell number used exactly once.
    std::vector<int> seen(N, 0);
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) ++seen[g.idx(i, j, k)];
    bool once = true; for (int v : seen) once = once && v == 1;
    ck.expect(once && g.idx(1, 0, 0) == 1 && g.idx(0, 1, 0) == g.nx && g.idx(0, 0, 1) == g.nx * g.ny, "index runs x fastest, z slowest, each cell once");

    bool mutual = true, offsets = true, dist = true, sideOk = true, areaOk = true;
    int nBoundary[6] = {0, 0, 0, 0, 0, 0}, nInterior = 0;
    double boundaryArea = 0;
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
        const int c = g.idx(i, j, k);
        for (int f = 0; f < 6; ++f) {
            const p3::Face F = p3::faceOf(g, i, j, k, f);
            const int axis = f >> 1, dir = (f & 1) ? 1 : -1;
            dist = dist && close(F.h, axis == 0 ? g.dx : axis == 1 ? g.dy : g.dz);
            areaOk = areaOk && close(F.area, axis == 0 ? g.dy * g.dz : axis == 1 ? g.dx * g.dz : g.dx * g.dy);
            if (F.nb >= 0) {
                ++nInterior;
                const int stride = axis == 0 ? 1 : axis == 1 ? g.nx : g.nx * g.ny;
                offsets = offsets && F.nb - c == dir * stride;
                // The neighbor's opposite face (f ^ 1) must be this same face, pointing back here.
                const int ni = F.nb % g.nx, nj = (F.nb / g.nx) % g.ny, nk = F.nb / (g.nx * g.ny);
                const p3::Face B = p3::faceOf(g, ni, nj, nk, f ^ 1);
                mutual = mutual && B.nb == c && close(B.h, F.h) && close(B.area, F.area);
            } else {
                ++nBoundary[F.side];
                boundaryArea += F.area;
                const int pos = axis == 0 ? i : axis == 1 ? j : k;
                sideOk = sideOk && F.side == f && pos == (dir > 0 ? g.count(axis) - 1 : 0);
            }
        }
    }
    ck.expect(mutual, "every interior face is the same face from both of its cells (f and f^1)");
    ck.expect(offsets, "neighbor index differs by exactly -1, +1, -nx, +nx, -nx*ny, +nx*ny");
    ck.expect(dist, "face distance is dx, dy, dz on the x, y, z faces");
    ck.expect(areaOk, "face area is the product of the other two spacings");
    ck.expect(sideOk, "a boundary face lies on the side with its own number, at the end of its axis");
    ck.expect(nInterior == 2 * ((g.nx - 1) * g.ny * g.nz + g.nx * (g.ny - 1) * g.nz + g.nx * g.ny * (g.nz - 1)), "interior face count");
    ck.expect(nBoundary[0] == g.ny * g.nz && nBoundary[1] == g.ny * g.nz && nBoundary[2] == g.nx * g.nz &&
              nBoundary[3] == g.nx * g.nz && nBoundary[4] == g.nx * g.ny && nBoundary[5] == g.nx * g.ny, "boundary face count on each of the six sides");
    ck.expect(close(boundaryArea, 2 * (g.Lx * g.Ly + g.Ly * g.Lz + g.Lx * g.Lz)), "boundary faces add up to the surface of the box");
    ck.expect(close(g.cellVolume() * N, g.Lx * g.Ly * g.Lz) && close(g.x(4), 0.9) && close(g.y(3), 0.525) && close(g.z(2), 0.75), "cell volumes fill the box; cell centers");

    // applyStencil's own offsets against faceOf: with a[f] = 1 on interior faces and x = cell
    // number, row c must return the sum of the neighbor numbers faceOf reports.
    p3::Stencil A; A.reset(N);
    Field x(N), y, want(N, 0.0);
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
        const int c = g.idx(i, j, k);
        x[c] = c * c + 1.0;   // not linear in c, so a swapped pair of offsets cannot cancel
        for (int f = 0; f < 6; ++f) { const p3::Face F = p3::faceOf(g, i, j, k, f); if (F.nb >= 0) { A.a[f][c] = f + 1.0; want[c] += (f + 1.0) * (F.nb * (double)F.nb + 1.0); } }
    }
    p3::applyStencil(g, A, x, y);
    bool same = true; for (int c = 0; c < N; ++c) same = same && y[c] == want[c];
    ck.expect(same, "applyStencil reads the neighbors faceOf names, coefficient by coefficient");

    // Faces 0..3 of every z layer are the frozen 2D grid's faces (2D numbers them E, W, N, S).
    Grid g2; g2.init(g.nx, g.ny, g.Lx, g.Ly);
    const int to2d[4] = {1, 0, 3, 2};   // 3D face -x,+x,-y,+y  ->  2D face W,E,S,N
    bool like2d = true;
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i)
        for (int f = 0; f < 4; ++f) {
            const p3::Face F = p3::faceOf(g, i, j, k, f);
            const ::Face T = ::faceOf(g2, i, j, to2d[f]);
            const int layer = k * g.nx * g.ny;
            like2d = like2d && close(F.h, T.h) && (F.nb >= 0 ? (T.nb >= 0 && F.nb - layer == T.nb) : (T.nb < 0 && F.side == T.side));
        }
    ck.expect(like2d, "faces 0..3 of every z layer equal the frozen 2D grid's faces");

    int thrown = 0;
    try { p3::Grid b; b.init(1, 4, 4, 1, 1, 1); } catch (const std::exception&) { ++thrown; }
    try { p3::Grid b; b.init(4, 4, 4, 1, 0, 1); } catch (const std::exception&) { ++thrown; }
    try { p3::faceOf(g, 0, 0, 0, 6); } catch (const std::exception&) { ++thrown; }
    ck.expect(thrown == 3, "bad input throws (1 cell wide, zero length, face number 6)");
    return ck.finish("check7_grid3d");
}
