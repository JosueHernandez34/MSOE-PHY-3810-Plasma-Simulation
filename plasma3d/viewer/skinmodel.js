// skinmodel.js -- the arithmetic behind the "skin dose" teaching visual: irradiance at the skin from an
// optical power, dose from the exposure time, exponential decay through a layered slab, and the erythema
// (sunburn) action curve. Plain functions, shared by the page and by check_skin.cjs.
//
// NOT A TREATMENT OR SAFETY CALCULATOR. Every number below is a stand-in typed from memory and unverified:
// the layer thicknesses, the 1/e depths, the band edges and the action curve all wait for a checked source.
'use strict';

const SKIN_BANDS = {
  UVC: {label: 'UVC, 200 to 280 nm', lo: 200, hi: 280},
  UVB: {label: 'UVB, 280 to 315 nm', lo: 280, hi: 315},
  NB:  {label: 'Narrowband, 308 to 311 nm', lo: 308, hi: 311},
  UVA: {label: 'UVA, 315 to 400 nm', lo: 315, hi: 400},
};
const SKIN_REF = {lo: 308, hi: 311};      // the band used in vitiligo phototherapy, shown as a reference
// Layers from the surface down (thickness in metres) and, per band, the depth over which light falls to 37 %
// in that layer (metres; absorption and scattering lumped into one number). Stand-ins, unverified.
const SKIN_LAYERS = [
  {name: 'stratum corneum', t: 20e-6,  depth: {UVC: 25e-6, UVB: 50e-6, NB: 55e-6,  UVA: 110e-6}},
  {name: 'epidermis',       t: 80e-6,  depth: {UVC: 40e-6, UVB: 90e-6, NB: 100e-6, UVA: 220e-6}},
  {name: 'dermis',          t: 2000e-6, depth: {UVC: 60e-6, UVB: 150e-6, NB: 170e-6, UVA: 400e-6}},
];
const SKIN_BASAL = 100e-6;                // depth of the basal layer, where melanocytes sit (bottom of the epidermis)
const SKIN_TOTAL = SKIN_LAYERS.reduce((s, l) => s + l.t, 0);

// Irradiance on the skin, W/m2, at a point (x, y) metres from the spot under the source.
// o = {power (W, optical, in the band), kind 'point' | 'wide', area (m2, emitting area for 'wide'),
//      dist (m), tilt (rad, skin tilted away from the source), trans (0..1, window in front of the source)}
// point: a small source that radiates evenly in all directions, E = P cos(angle) / (4 pi R^2).
// wide:  a flat emitter as wide as its own footprint held close, E = P / area inside the footprint.
function skinIrradiance(o, x, y) {
  const P = Math.max(0, o.power) * Math.min(1, Math.max(0, o.trans === undefined ? 1 : o.trans)) * Math.max(0, Math.cos(o.tilt || 0));
  x = x || 0; y = y || 0;
  if (o.kind === 'wide') { const h = Math.sqrt(Math.max(o.area, 1e-12)) / 2; return Math.abs(x) <= h && Math.abs(y) <= h ? P / Math.max(o.area, 1e-12) : 0; }
  const d = Math.max(o.dist, 1e-6), R2 = d * d + x * x + y * y;
  return P * d / (4 * Math.PI * Math.pow(R2, 1.5));
}
// Dose, J/m2, for an exposure time in seconds. (1 J/m2 = 0.1 mJ/cm2.)
const skinDose = (E, seconds) => E * Math.max(0, seconds);
// Share of the surface dose left at depth z (metres) for a band: exp(-sum of thickness / depth over the layers crossed).
function skinDepthFactor(band, z) {
  let s = 0, top = 0;
  for (const l of SKIN_LAYERS) { const dz = Math.min(Math.max(z - top, 0), l.t); s += dz / l.depth[band]; top += l.t; if (z <= top) break; }
  return Math.exp(-s);
}
// Erythema action curve (CIE form, typed from memory, unverified): weight of a wavelength for reddening skin, 1 at 298 nm and below.
function erythemaWeight(nm) {
  if (nm <= 298) return 1;
  if (nm <= 328) return Math.pow(10, 0.094 * (298 - nm));
  if (nm <= 400) return Math.pow(10, 0.015 * (140 - nm));
  return 0;
}
// Standard erythema doses for a dose (J/m2) at one wavelength: 1 SED = 100 J/m2 of erythema-weighted dose.
const skinSED = (doseJm2, nm) => doseJm2 * erythemaWeight(nm) / 100;

if (typeof module !== 'undefined') module.exports = {SKIN_BANDS, SKIN_REF, SKIN_LAYERS, SKIN_BASAL, SKIN_TOTAL, skinIrradiance, skinDose, skinDepthFactor, erythemaWeight, skinSED};
