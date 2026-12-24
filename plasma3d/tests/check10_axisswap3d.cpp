// Check 10 -- axis swap: the same physical problem with x, y and z trading roles gives
// the same answer.
//
// One problem on a 0.7 x 0.4 x 0.9 box: four absorbing walls at different potentials and
// densities, two mirrors, a coefficient, charge, source and loss that depend differently
// on each coordinate, a Poisson solve, then 5 transport steps of an ion and an electron
// species on that potential. It is rebuilt with the axes permuted all 6 ways (sizes,
// lengths, the six side descriptions, every field sampled at the same physical point) and
// mapped back cell by cell. A missed or wrongly signed term on one axis breaks the match.
// Limit: an error that is identical on every axis is invisible here (checks 7-9, 12 cover it).
//
// Tolerance (PROPOSED): 1e-9 relative to the field maximum.
#include <cstdio>
#include "../src/fluid3d.hpp"
#include "../../tests/checkutil.hpp"

struct Problem { Field phi, ion, ele; };

// perm[a] = which PHYSICAL axis the grid's axis a runs along.
static Problem solve(const int perm[3]) {
    const int cnt[3] = {7, 5, 6}; const double len[3] = {0.7, 0.4, 0.9};
    const BCType bc[6] = {WALL, WALL, SYM, WALL, WALL, SYM};
    const double pw[6] = {1.5, -2.0, 0.0, 0.7, 3.1, 0.0}, nw[6] = {0.3, 0.0, 0.0, 0.9, 0.1, 0.0};
    p3::Grid g; g.init(cnt[perm[0]], cnt[perm[1]], cnt[perm[2]], len[perm[0]], len[perm[1]], len[perm[2]]);
    for (int a = 0; a < 3; ++a) for (int d = 0; d < 2; ++d) {
        g.bc[2 * a + d] = bc[2 * perm[a] + d]; g.phiWall[2 * a + d] = pw[2 * perm[a] + d]; g.nWall[2 * a + d] = nw[2 * perm[a] + d];
    }
    const int N = g.size();
    Field kappa(N), f(N), src(N), loss(N), ion(N), ele(N);
    Problem P;
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
        const double gridPos[3] = {g.x(i), g.y(j), g.z(k)};
        double r[3]; for (int a = 0; a < 3; ++a) r[perm[a]] = gridPos[a];   // physical coordinates of this cell
        const int c = g.idx(i, j, k);
        kappa[c] = 1.0 + 0.8 * r[0] + 1.7 * r[1] * r[1] + 0.3 * std::sin(3 * r[2]);
        f[c]     = 2.0 * std::cos(4 * r[0]) - 3.0 * r[1] + r[2] * r[2];
        src[c]   = 0.4 + r[0] * r[1] + 0.5 * r[2];
        loss[c]  = 0.2 + 0.6 * r[0] + 0.1 * r[1] * r[2];
        ion[c]   = 1.0 + 0.5 * std::sin(5 * r[0]) + 0.3 * r[1] - 0.2 * r[2];
        ele[c]   = 0.8 + 0.4 * std::cos(3 * r[1]) + 0.3 * r[2] * r[0];
    }
    p3::Stencil A; p3::assemblePoisson(g, kappa, f, A); p3::solveStencil(g, A, P.phi, 1e-15);
    Transport Ti{1.0, 0.05, 0.6}, Te{-1.0, 0.4, 1.3};
    for (int s = 0; s < 5; ++s) {
        Field old = ion; p3::assembleTransport(g, Ti, P.phi, 0.02, old, src, loss, A); p3::solveStencil(g, A, ion, 1e-15);
        old = ele;       p3::assembleTransport(g, Te, P.phi, 0.02, old, src, loss, A); p3::solveStencil(g, A, ele, 1e-15);
    }
    // Map back to physical cell order (x fastest in PHYSICAL axes).
    P.ion.assign(N, 0.0); P.ele.assign(N, 0.0); Field phiBack(N, 0.0);
    for (int k = 0; k < g.nz; ++k) for (int j = 0; j < g.ny; ++j) for (int i = 0; i < g.nx; ++i) {
        const int gi[3] = {i, j, k}; int pi[3]; for (int a = 0; a < 3; ++a) pi[perm[a]] = gi[a];
        const int phys = (pi[2] * cnt[1] + pi[1]) * cnt[0] + pi[0], c = g.idx(i, j, k);
        phiBack[phys] = P.phi[c]; P.ion[phys] = ion[c]; P.ele[phys] = ele[c];
    }
    P.phi = phiBack;
    return P;
}

static double gap(const Field& a, const Field& b) {
    double d = 0, m = 0; for (size_t k = 0; k < a.size(); ++k) { d = std::max(d, std::fabs(a[k] - b[k])); m = std::max(m, std::fabs(a[k])); }
    return d / m;
}

int main() {
    Checker ck;
    const int perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    const Problem ref = solve(perms[0]);
    std::printf("check 10: axis swap, five turned copies of one problem against the original\n");
    double worst = 0;
    for (int p = 1; p < 6; ++p) {
        const Problem t = solve(perms[p]);
        const double a = gap(ref.phi, t.phi), b = gap(ref.ion, t.ion), c = gap(ref.ele, t.ele);
        std::printf("  grid axes = physical (%c, %c, %c): potential %.2e, ions %.2e, electrons %.2e\n",
                    "xyz"[perms[p][0]], "xyz"[perms[p][1]], "xyz"[perms[p][2]], a, b, c);
        worst = std::max(worst, std::max(a, std::max(b, c)));
    }
    ck.expect(worst < 1e-9, "all five turned problems agree with the original within 1e-9");
    return ck.finish("check10_axisswap3d");
}
