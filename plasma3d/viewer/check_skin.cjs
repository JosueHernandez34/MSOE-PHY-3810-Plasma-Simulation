// check_skin.cjs -- checks on the skin-dose arithmetic (skinmodel.js). Run: node plasma3d/viewer/check_skin.cjs
// Verification against closed forms only. It says nothing about whether the stand-in numbers are right.
'use strict';
const S = require('./skinmodel.js');
let bad = 0;
const check = (name, ok, detail) => { console.log(`  ${ok ? 'PASS' : 'FAIL'}  ${name}  (${detail})`); if (!ok) bad++; };
const o = {power: 0.01, kind: 'point', dist: 0.01, tilt: 0, trans: 1};

// (a) a point source: dose falls as 1/distance^2
const e1 = S.skinIrradiance(o), e2 = S.skinIrradiance(Object.assign({}, o, {dist: 0.02})), e3 = S.skinIrradiance(Object.assign({}, o, {dist: 0.05}));
check('(a) point source falls as 1/distance²', Math.abs(e1 / e2 - 4) < 1e-12 && Math.abs(e1 / e3 - 25) < 1e-12, `ratios ${(e1 / e2).toFixed(6)}, ${(e1 / e3).toFixed(6)}; expected 4, 25`);

// (b) depth decay matches the closed-form exponential, layer by layer
let worst = 0;
for (const band of Object.keys(S.SKIN_BANDS)) {
  let top = 0, f = 1;
  for (const l of S.SKIN_LAYERS) {
    for (const u of [0.25, 0.5, 1]) { const z = top + u * l.t, want = f * Math.exp(-u * l.t / l.depth[band]); worst = Math.max(worst, Math.abs(S.skinDepthFactor(band, z) - want) / want); }
    f *= Math.exp(-l.t / l.depth[band]); top += l.t;
  }
}
check('(b) depth decay matches the closed-form exponential in every layer and band', worst < 1e-12, `largest relative difference ${worst.toExponential(2)}`);

// (c) total power is conserved across the surface map: summed over a disc of radius R it is (P/2)(1 - d/sqrt(d²+R²))
const R = 0.2, n = 1600, h = 2 * R / n; let sum = 0;
for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) { const x = -R + (i + .5) * h, y = -R + (j + .5) * h; if (x * x + y * y <= R * R) sum += S.skinIrradiance(o, x, y) * h * h; }
const want = o.power / 2 * (1 - o.dist / Math.hypot(o.dist, R));
check('(c) power summed over the surface map matches the closed form', Math.abs(sum - want) / want < 2e-3, `summed ${sum.toExponential(5)} W, closed form ${want.toExponential(5)} W; the whole plane would catch half of ${o.power} W`);
const wide = {power: 0.01, kind: 'wide', area: 4e-4, dist: 0.01, tilt: 0, trans: 0.8}; let sw = 0;
for (let j = 0; j < 400; j++) for (let i = 0; i < 400; i++) sw += S.skinIrradiance(wide, -0.02 + (i + .5) * 1e-4, -0.02 + (j + .5) * 1e-4) * 1e-8;
check('(c) wide source: power on the skin = power × window transmission', Math.abs(sw - 0.008) / 0.008 < 1e-9, `summed ${sw.toExponential(5)} W, expected 8.00000e-3 W`);

// (d) zero power gives zero dose, everywhere and at every depth
const z = Object.assign({}, o, {power: 0});
check('(d) zero power gives zero dose', S.skinDose(S.skinIrradiance(z), 100) === 0 && S.skinDose(S.skinIrradiance(z, 0.003, 0.001), 100) * S.skinDepthFactor('UVB', 5e-5) === 0 && S.skinSED(0, 300) === 0, 'surface, off-centre, at depth and in SED');

console.log(bad ? `check_skin: ${bad} FAILED` : 'check_skin: all passed');
process.exit(bad ? 1 : 0);
