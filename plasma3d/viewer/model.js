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
const DEFAULTS = {gas: 'Ar', V: 0, p: 100, Te: 1.0, S0: 1e20, reach: 0.005, window: 1, townsend: false, geometry: 'box', grid: 24, dt: 1e-5};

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
  return out;
}
const hasSchedule = s => !!s && SCHEDULABLE.some(k => s[k] && s[k].on);
// True when a scheduled value has moved far enough from the applied one to reload the solver.
const movedEnough = (want, applied) => SCHEDULABLE.some(k => Math.abs(want[k] - applied[k]) > CONTROLS[k].step(applied[k]));

// Rate fits k = A Te^B exp(-E/Te). Argon: the stand-in fits. Other gases: the same fits
// with the activation energy rescaled by that gas's threshold. PLACEHOLDERS, all of them.
function rateSet(key) {
  const g = GASES[key], ar = GASES.Ar;
  const same = key === 'Ar', r4 = x => +x.toPrecision(4);
  const Eiz = same ? 17.44 : r4(17.44 * g.Eiz / ar.Eiz), Eex = same ? 12.78 : r4(12.78 * g.Eex / 11.56);
  const dStep = same ? 4.20 : r4(g.Eiz - g.Eex), Est = same ? 4.78 : r4(4.78 * dStep / 4.20);
  const dEx = same ? 11.56 : g.Eex;
  return [
    {name: 'ionization', eq: `e + ${key}   => ${key}+ + 2 e`, A: 2.34e-14, B: 0.59, E: Eiz, dE: g.Eiz},
    {name: 'excitation', eq: `e + ${key}   => ${key}* + e  `, A: 2.48e-14, B: 0.33, E: Eex, dE: dEx},
    {name: 'step_ioniz', eq: `e + ${key}*  => ${key}+ + 2 e`, A: 6.8e-15,  B: 0.67, E: Est, dE: dStep},
    {name: 'quench',     eq: `e + ${key}*  => ${key} + e   `, A: 2.0e-16,  B: 0.0,  E: 0.0, dE: -dEx},
  ];
}
const rateAt = (r, Te) => r.A * Math.pow(Te, r.B) * Math.exp(-r.E / Te);

const BOX_M = 0.02;                                  // box edge, m (stand-in)
const BEAM = {sigma: 0.002, excite: 0.5};

// The config file for one set of control values.
function makeConfig(P) {
  const g = GASES[P.gas], k = P.gas, plates = P.geometry === 'plates', side = plates ? 1 : 0;
  const num = x => String(+(+x).toPrecision(10));
  const rx = rateSet(k).map(r => `${r.name.padEnd(13)} : ${r.eq} ; A=${r.A} B=${r.B} E=${r.E} dE=${r.dE}`).join('\n');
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
${k}*  : charge=0  mass=${g.mass} n0=1.0e10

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

[beam]
S0_m3s       = ${num(P.S0 * (P.window === undefined ? 1 : P.window))}
x_center_m   = ${BOX_M / 2}
sigma_x_m    = ${BEAM.sigma}
z_center_m   = ${BOX_M / 2}
sigma_z_m    = ${BEAM.sigma}
depth_y_m    = ${num(P.reach === undefined ? 0.005 : P.reach)}
excite_ratio = ${BEAM.excite}

[solver2d]
dt_s = ${num(P.dt)}
lin_tol = 1e-9
`;
}

if (typeof module !== 'undefined') module.exports = {DEFAULTS, CONTROLS, SCHEDULABLE, SHAPES, emptySchedule, schedValue, effective, hasSchedule, movedEnough, rateSet, rateAt, makeConfig, BOX_M, BEAM};
