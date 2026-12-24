// model.js -- what the page and the solver worker share: the control list, the schedule
// shapes, and the function that writes a config file from the control values.
//
// The viewer never talks to the solver in any other way than by writing an ordinary
// config file (the same format config/argon3d_standin.cfg uses) and loading it. So the
// config shown under "Config for the native program" is exactly what is running.
// Needs gases.js loaded first. Plain script: works in a page, in a worker and in node.
'use strict';

// The stand-in case the viewer opens on. EVERY NUMBER IS A PLACEHOLDER.
// reach  = how far the source plume reaches into the gas (the e-folding depth), m.
// window = fraction of the source that gets through the window in front of it (1 = no window).
//          A SiNx membrane in front of the source is modelled by these two numbers only.
// membrane = what the source passes through on its way into the box: 'custom' (set reach and window by
//          hand, the stand-in case), 'none' (open aperture) or a key of MEMBRANES. For anything but
//          'custom', reach and window are worked out by membraneOf() from thick (film thickness, m),
//          energy (beam energy, keV) and the gas. spot = width of the opening the source comes through, m.
// ptube  = pressure in the tube the source sits in, on the vacuum side of the membrane, in mbar (1 mbar = 100 Pa).
//          The lab reports getting it down to 1e-6 mbar. tubeLen = path of the beam in that tube, m (stand-in).
const DEFAULTS = {gas: 'Ar', V: 0, p: 100, Te: 1.0, S0: 1e20, reach: 0.005, window: 1, membrane: 'custom', thick: 100e-9, energy: 10, spot: 0.008, ptube: 1e-6, tubeLen: 0.10, cl2: 0,
                  townsend: false, geometry: 'box', grid: 24, dt: 1e-5};

// Films the source can pass through. EVERY NUMBER IS A STAND-IN typed from memory (density in g/cm3,
// A and Z averaged over the atoms of the compound); check each against a handbook before use.
const MEMBRANES = {
  SiN:    {name: 'Silicon nitride (SiNx)', rho: 3.1,  A: 20.0,  Z: 10},
  Si:     {name: 'Silicon',                rho: 2.33, A: 28.09, Z: 14},
  SiO2:   {name: 'Silicon dioxide',        rho: 2.2,  A: 20.0,  Z: 10},
  Al:     {name: 'Aluminium',              rho: 2.70, A: 26.98, Z: 13},
  Ti:     {name: 'Titanium',               rho: 4.51, A: 47.87, Z: 22},
  Be:     {name: 'Beryllium',              rho: 1.85, A: 9.01,  Z: 4},
  Kapton: {name: 'Polyimide (Kapton)',     rho: 1.42, A: 9.8,   Z: 5.0},
};
const GAS_Z = {He: 2, Ne: 10, Ar: 18, Kr: 36, Xe: 54};
// Kanaya-Okayama electron range, metres: R = 0.0276 A E^(5/3) / (Z^(8/9) rho) micrometres, E in keV, rho in g/cm3.
const koRange = (A, Z, rho, EkeV) => 0.0276e-6 * A * Math.pow(Math.max(EkeV, 0), 5 / 3) / (Math.pow(Z, 8 / 9) * rho);
// What the membrane does to an electron beam of P.energy keV, by the Kanaya-Okayama closed forms
// (typed from memory, a stand-in, NOT a scattering calculation and NOT a statement of what the lab's plume is):
//   y = thickness / range in the film;  share transmitted = exp(-g y/(1-y)), g = 0.187 Z^(2/3);
//   energy left = E (1-y)^(3/5);  range in the gas from the same formula with the gas density;
//   reach (the depth where the source has faded to 37 %) = half that range.
function membraneOf(P) {
  const g = GASES[P.gas], m = MEMBRANES[P.membrane], E0 = P.energy;
  const rhoGas = P.p * g.mass * 1.66053907e-27 / (1.380649e-23 * 300) * 1e-3;       // g/cm3 at 300 K
  const out = {film: m || null, E0, rhoGas, R: Infinity, y: 0, gamma: 0, eta: 1, Eexit: E0};
  if (m) {
    out.R = koRange(m.A, m.Z, m.rho, E0); out.y = Math.min(1, P.thick / out.R); out.gamma = 0.187 * Math.pow(m.Z, 2 / 3);
    out.eta = out.y >= 1 ? 0 : Math.exp(-out.gamma * out.y / (1 - out.y)); out.Eexit = E0 * Math.pow(1 - out.y, 3 / 5);
  }
  out.Rgas = koRange(g.mass, GAS_Z[P.gas], rhoGas, out.Eexit);
  out.reach = Math.max(1e-4, out.Rgas / 2);
  return out;
}
// The control values with reach and window filled in from the membrane (unchanged for 'custom').
// The tube on the source side of the membrane: how much of the beam is scattered out by the gas left in it
// before it reaches the membrane, and the pressure difference the membrane has to hold.
//   n = p / (kB T),  mean free path = 1 / (n sigma),  share arriving = exp(-L / mean free path).
// sigma is a STAND-IN typed from memory: 1e-20 m2 for argon at 1 keV, scaled as Z / E. Replace it.
// A loss under 1 part in 100 000 is taken as none, so a good vacuum leaves the stand-in case untouched.
const TUBE = {sigma1: 1e-20, T: 300};
function tubeOf(P) {
  const mbar = P.ptube === undefined ? 1e-6 : P.ptube, pPa = mbar * 100, L = P.tubeLen === undefined ? 0.10 : P.tubeLen, E = P.energy || 10;
  const n = pPa / (1.380649e-23 * TUBE.T), sigma = TUBE.sigma1 * GAS_Z[P.gas] / 18 / E, mfp = 1 / Math.max(n * sigma, 1e-300);
  const raw = Math.exp(-L / mfp), share = 1 - raw < 1e-5 ? 1 : Math.max(raw, 1e-6);
  return {mbar, pPa, L, E, n, sigma, mfp, raw, share, dp: P.p - pPa};
}
// Share of the source strength that ends up in the box: lost in the tube, then at the membrane.
const sourceShare = P => (P.window === undefined ? 1 : P.window) * tubeOf(P).share;
function withMembrane(P) {
  if (!P.membrane || P.membrane === 'custom') return P;
  const m = membraneOf(P);
  return Object.assign({}, P, {reach: m.reach, window: Math.max(m.eta, 1e-6)});
}

// Controls that can follow a schedule. (Gas and grid cannot: changing them restarts the plasma.)
// step = how far a scheduled value must move before the solver is reloaded with it.
const CONTROLS = {
  V:  {label: 'Plate voltage',        unit: 'V',        min: -500, max: 500,  step: v => 1},
  p:  {label: 'Pressure',             unit: 'Pa',       min: 10,   max: 2000, step: v => 0.01 * Math.abs(v)},
  Te: {label: 'Electron temperature', unit: 'eV',       min: 0.5,  max: 3,    step: v => 0.01},
  S0: {label: 'Source strength',      unit: '1/(m³ s)', min: 1e18, max: 1e22, step: v => 0.02 * Math.abs(v)},
};
const SCHEDULABLE = Object.keys(CONTROLS);
const SHAPES = {
  ramp:  'Ramp: straight line from the start value to the end value over the duration.',
  step:  'Step: jumps to the end value at the start time.',
  pulse: 'Pulse: end value for one duration, then back to the start value.',
  sine:  'Sine: one smooth swing to the end value and back per duration.',
};
const emptySchedule = () => ({
  V:  {on: false, shape: 'ramp', a: 0,    b: -200, t0: 0, T: 2e-3, repeat: false},
  p:  {on: false, shape: 'ramp', a: 100,  b: 300,  t0: 0, T: 2e-3, repeat: false},
  Te: {on: false, shape: 'sine', a: 1.0,  b: 1.5,  t0: 0, T: 1e-3, repeat: true},
  S0: {on: false, shape: 'pulse', a: 1e20, b: 5e20, t0: 5e-4, T: 5e-4, repeat: true},
});

// Value of one schedule row at simulation time t (seconds).
function schedValue(r, t) {
  const u = (t - r.t0) / Math.max(r.T, 1e-12) + 1e-9;      // the small shift keeps t = t0 on the "started" side
  if (u < 0) return r.a;
  const cycle = Math.floor(u), ph = u - cycle;
  switch (r.shape) {
    case 'ramp':  return r.a + (r.b - r.a) * (r.repeat ? ph : Math.min(u, 1));
    case 'step':  return r.repeat ? (cycle % 2 === 0 ? r.b : r.a) : r.b;
    case 'pulse': return r.repeat ? (cycle % 2 === 0 ? r.b : r.a) : (u < 1 ? r.b : r.a);
    case 'sine':  return r.repeat || u < 1 ? r.a + (r.b - r.a) * (1 - Math.cos(2 * Math.PI * u)) / 2 : r.a;
  }
  return r.a;
}
// The control values the schedule asks for at time t: the sliders, with every scheduled control replaced.
function effective(params, schedule, t) {
  const out = Object.assign({}, params);
  for (const k of SCHEDULABLE) {
    const r = schedule && schedule[k];
    if (r && r.on) out[k] = Math.min(CONTROLS[k].max, Math.max(CONTROLS[k].min, schedValue(r, t)));
  }
  return withMembrane(out);
}
const hasSchedule = s => !!s && SCHEDULABLE.some(k => s[k] && s[k].on);
// True when a scheduled value has moved far enough from the applied one to reload the solver.
const movedEnough = (want, applied) => SCHEDULABLE.some(k => Math.abs(want[k] - applied[k]) > CONTROLS[k].step(applied[k]));

// Rate fits k = A Te^B exp(-E/Te). Argon: the stand-in fits. Other gases: the same fits
// with the activation energy rescaled by that gas's threshold. PLACEHOLDERS, all of them.
// ---- Xenon with chlorine: light at 308 nm from XeCl*
// cl2 = share of the gas that is Cl2 (0 = none). Only used with xenon. The lab used a Xe/Cl2 mix for 308 nm.
// With chlorine the config gains a Cl- species and four reactions (the solver treats them; see
// plasma3d/src/fluid3d.hpp and tests/check14_attachment.cpp):
//   harpoon   Xe* + Cl2 => XeCl* + Cl          a xenon metastable meets Cl2            (makes 308 nm light)
//   attach    e + Cl2   => Cl- + Cl            chlorine catches an electron
//   ion_ion   Xe+ + Cl- => Xe* + Cl            two-body: the pair cancels into an excited xenon atom
//   ion_ion3  Xe+ + Cl- + Xe => XeCl* + Xe     three-body: the pair makes XeCl*         (makes 308 nm light)
// XeCl* either gives off a 308 nm photon or is knocked down first by xenon or chlorine. The config has only
// xenon as the fixed gas, so reactions with Cl2 are written with Xe and their rate scaled by the share.
// NOT modelled: chlorine being used up or split by the discharge, electrons knocked off Cl- again,
// electron cooling by chlorine (the electron temperature is one fixed number), Xe2* and Xe2Cl*.
// EVERY NUMBER IS A STAND-IN typed from memory (m3/s, 1/s, m6/s). Check them before use.
const EXCIMER = {name: 'XeCl*', nm: 308, kh: 7e-16, Arad: 9.1e7, kqXe: 3e-17, kqCl2: 4e-16, k3: 1.5e-42,
                 katt: 2e-16, kii: 5e-14, K3: 8e-38, massCl: 35.45};
const cl2Of = P => P.gas === 'Xe' ? Math.min(0.2, Math.max(0, P.cl2 || 0)) : 0;
function excimerOf(P) {
  const x = cl2Of(P), ngas = P.p / (1.380649e-23 * 300), nXe = (1 - x) * ngas, nCl = x * ngas, X = EXCIMER;
  const quench = X.kqXe * nXe + X.kqCl2 * nCl + X.k3 * nXe * nXe, yieldR = X.Arad / (X.Arad + quench);
  return {x, ngas, nXe, nCl, nuH: X.kh * nCl, nuA: X.katt * nCl, quench, yieldR, perMeta: X.kh * nCl * yieldR, perPair: x ? X.K3 * ngas * yieldR : 0,
          hv: 6.62607015e-34 * 299792458 / (X.nm * 1e-9)};
}
// 308 nm light from the whole box, W, from the solver's densities (n cells along each side):
// metastables meeting Cl2, plus Xe+ and Cl- pairs joining in a three-body collision.
function excimerPower(P, nm, n, ni, ncl) {
  const ex = excimerOf(P); if (!ex.x) return 0;
  let s = 0; for (let i = 0; i < nm.length; i++) s += ex.perMeta * nm[i] + (ncl ? ex.perPair * ni[i] * ncl[i] : 0);
  return s * Math.pow(BOX_M / n, 3) * ex.hv;
}

function rateSet(key, x) {
  const g = GASES[key], ar = GASES.Ar;
  const same = key === 'Ar', r4 = x => +x.toPrecision(4);
  const Eiz = same ? 17.44 : r4(17.44 * g.Eiz / ar.Eiz), Eex = same ? 12.78 : r4(12.78 * g.Eex / 11.56);
  const dStep = same ? 4.20 : r4(g.Eiz - g.Eex), Est = same ? 4.78 : r4(4.78 * dStep / 4.20);
  const dEx = same ? 11.56 : g.Eex;
  x = x || 0;
  return [
    {name: 'ionization', eq: `e + ${key}   => ${key}+ + 2 e`, A: 2.34e-14, B: 0.59, E: Eiz, dE: g.Eiz},
    {name: 'excitation', eq: `e + ${key}   => ${key}* + e  `, A: 2.48e-14, B: 0.33, E: Eex, dE: dEx},
    {name: 'step_ioniz', eq: `e + ${key}*  => ${key}+ + 2 e`, A: 6.8e-15,  B: 0.67, E: Est, dE: dStep},
    {name: 'quench',     eq: `e + ${key}*  => ${key} + e   `, A: 2.0e-16,  B: 0.0,  E: 0.0, dE: -dEx},
  ].concat(!x ? [] : [
    {name: 'harpoon',  eq: `${key}* + ${key} => 2 ${key}`,       A: +(x * EXCIMER.kh).toPrecision(6),   B: 0.0, E: 0.0, dE: 0.0},
    {name: 'attach',   eq: `e + ${key} => Cl- + ${key}`,         A: +(x * EXCIMER.katt).toPrecision(6), B: 0.0, E: 0.0, dE: 0.0},
    {name: 'ion_ion',  eq: `${key}+ + Cl- => ${key}*`,           A: EXCIMER.kii,                        B: 0.0, E: 0.0, dE: 0.0},
    {name: 'ion_ion3', eq: `${key}+ + Cl- + ${key} => 2 ${key}`, A: EXCIMER.K3,                         B: 0.0, E: 0.0, dE: 0.0}])
   .map((r, i) => x && i < 2 ? Object.assign(r, {A: +(r.A * (1 - x)).toPrecision(6)}) : r);     // less xenon to hit when part of the gas is chlorine
}
const rateAt = (r, Te) => r.A * Math.pow(Te, r.B) * Math.exp(-r.E / Te);

const BOX_M = 0.02;                                  // box edge, m (stand-in)
const BEAM = {excite: 0.5};
const sigmaOf = P => (P.spot === undefined ? 0.008 : P.spot) / 4;      // the opening is 4 sigma wide

// The config file for one set of control values.
function makeConfig(P0) {
  const P = withMembrane(P0);
  const g = GASES[P.gas], k = P.gas, plates = P.geometry === 'plates', side = plates ? 1 : 0;
  const num = x => String(+(+x).toPrecision(10));
  const rx = rateSet(k, cl2Of(P)).map(r => `${r.name.padEnd(13)} : ${r.eq} ; A=${r.A} B=${r.B} E=${r.E} dE=${r.dE}`).join('\n');
  return `# plasma3d config written by the viewer (plasma3d/viewer).
# EVERY NUMBER IN THIS FILE IS A PLACEHOLDER: stand-in ${g.name.toLowerCase()}, not the lab's plasma,
# not a model of the CNT beam plume, not to be quoted.
# Run it with the native program:  plasma3d this_file.cfg

[global]
pressure_Pa    = ${num(P.p)}
gas_temp_K     = 300
Te0_eV         = ${num(P.Te)}
t_end_s        = 5.0e-3
n_outputs      = 100

[species]
${k}   : charge=0  mass=${g.mass} fixed=1
${k}+  : charge=1  mass=${g.mass} n0=1.0e12
${k}*  : charge=0  mass=${g.mass} n0=1.0e10${cl2Of(P) ? `\nCl-  : charge=0  mass=${EXCIMER.massCl} n0=0` : ''}

[reactions]
${rx}

[walls]
${k}*  : diffusion Dp=${g.Dm_p}

[grid]
nx = ${P.grid}
ny = ${P.grid}
nz = ${P.grid}
Lx_m = ${BOX_M}
Ly_m = ${BOX_M}
Lz_m = ${BOX_M}
# 0 = wall (absorbing), 1 = mirror (no flux)
bc_xmin = 0
bc_xmax = 0
bc_ymin = ${side}
bc_ymax = ${side}
bc_zmin = ${side}
bc_zmax = ${side}
phi_xmin_V = 0
phi_xmax_V = ${num(P.V)}
phi_ymin_V = 0
phi_ymax_V = 0
phi_zmin_V = 0
phi_zmax_V = 0

[transport]
mu_e_m2Vs = ${num(g.mue_p / P.p)}
mu_i_m2Vs = ${num(g.mui_p / P.p)}
townsend_A_per_m_Pa   = ${P.townsend ? g.tA : 0}
townsend_B_V_per_m_Pa = ${P.townsend ? g.tB : 0}
${cl2Of(P) ? '# Cl- is a negative ion. The shared config reader only takes charge >= 0, so its charge is given here for the 3D model.\ncharge3d_Cl- = -1\n' : ''}
[beam]
S0_m3s       = ${num(P.S0 * sourceShare(P))}
x_center_m   = ${BOX_M / 2}
sigma_x_m    = ${sigmaOf(P)}
z_center_m   = ${BOX_M / 2}
sigma_z_m    = ${sigmaOf(P)}
depth_y_m    = ${num(P.reach === undefined ? 0.005 : P.reach)}
excite_ratio = ${BEAM.excite}

[solver2d]
dt_s = ${num(P.dt)}
lin_tol = 1e-9
`;
}

if (typeof module !== 'undefined') module.exports = {DEFAULTS, CONTROLS, SCHEDULABLE, SHAPES, emptySchedule, schedValue, effective, hasSchedule, movedEnough, rateSet, rateAt, makeConfig, BOX_M, BEAM, MEMBRANES, membraneOf, withMembrane, koRange, sigmaOf, tubeOf, sourceShare, EXCIMER, cl2Of, excimerOf, excimerPower};
