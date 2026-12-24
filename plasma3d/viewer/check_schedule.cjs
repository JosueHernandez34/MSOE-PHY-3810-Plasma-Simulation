// check_schedule.cjs -- checks for the viewer's schedule driver. Run:  node plasma3d/viewer/check_schedule.cjs
// Uses the same files the page uses (the WebAssembly solver, model.js, sim-worker.js).
//  (a) the viewer's argon config at the stand-in settings gives the same numbers as config/argon3d_standin.cfg
//  (b) reloading the same config mid-run (plasma kept) changes nothing
//  (c) a zero-amplitude schedule reproduces the unscheduled run exactly, with no reload
//  (d) the schedule is read at the simulation time: the applied value tracks schedValue(time) within one step size
//  (e) the config written for an instant, loaded fresh, has that instant's applied values
//  (f) a run window stops on t1 and posts evenly spaced snapshots from t0
const fs = require('fs'), path = require('path'), vm = require('vm');
const here = __dirname;
global.createPlasma3D = require(path.join(here, 'plasma3d-wasm.js'));
Object.assign(global, require(path.join(here, 'gases.js')));
Object.assign(global, require(path.join(here, 'model.js')));
vm.runInThisContext(fs.readFileSync(path.join(here, 'sim-worker.js'), 'utf8') + '\nglobalThis.makeSim = makeSim;');

let fails = 0;
const ok = (name, pass, note) => { console.log(`  ${pass ? 'PASS' : 'FAIL'}  ${name}${note ? '  (' + note + ')' : ''}`); if (!pass) fails++; };
const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
const maxRel = (a, b) => a.reduce((m, v, i) => Math.max(m, Math.abs(v - b[i]) / Math.max(Math.abs(v), Math.abs(b[i]), 1e-300)), 0);

// A simulation driven through the same message interface the page uses.
async function drive(msgs, wait) {
  const out = [];
  const sim = makeSim(m => out.push(m), 5);
  for (const m of msgs) await sim.handle(m);
  if (wait) await new Promise(res => { const t = setInterval(() => { if (wait(out)) { clearInterval(t); res(); } }, 5); });
  return out;
}
const last = out => out.filter(m => m.type === 'state').pop();
const stepN = n => Array.from({length: n}, () => ({type: 'step'}));

(async () => {
  const small = Object.assign({}, DEFAULTS, {grid: 12});
  console.log('check_schedule: viewer schedule driver');

  // (a) raw module: viewer config vs the stand-in file
  const M = await createPlasma3D();
  const run = (text, n, dt) => {
    M.FS.writeFile('/a.cfg', text);
    if (M.ccall('p3_load', 'number', ['string', 'number'], ['/a.cfg', 0])) throw new Error(M.ccall('p3_error', 'string', [], []));
    if (M._p3_step(n, dt)) throw new Error(M.ccall('p3_error', 'string', [], []));
    const N = M._p3_dim(0) * M._p3_dim(1) * M._p3_dim(2);
    return [0, 1, 2].map(s => Array.from(M.HEAPF64.subarray(M._p3_density(s) >> 3, (M._p3_density(s) >> 3) + N))).flat();
  };
  const standin = fs.readFileSync(path.join(here, '..', 'config', 'argon3d_standin.cfg'), 'utf8').replace(/^(n[xyz]\s*=\s*)32/gm, '$116');
  const mine = makeConfig(Object.assign({}, DEFAULTS, {grid: 16, dt: 1e-6}));
  const r1 = run(standin, 10, 1e-6), r2 = run(mine, 10, 1e-6);
  ok('(a) viewer argon config matches the stand-in file', maxRel(r1, r2) < 1e-6, `largest relative difference ${maxRel(r1, r2).toExponential(1)}; the viewer sets lin_tol 1e-9`);

  // (b) reload with the plasma kept is neutral
  const straight = last(await drive([{type: 'setup', params: small, schedule: null, seq: 1}, ...stepN(12)]));
  const reloaded = last(await drive([{type: 'setup', params: small, schedule: null, seq: 1}, ...stepN(6),
                                     {type: 'setup', params: small, schedule: null, keep: true, seq: 2}, ...stepN(6)]));
  ok('(b) reloading the same config mid-run changes nothing', same(straight.n[0], reloaded.n[0]) && same(straight.phi, reloaded.phi) && straight.time === reloaded.time);

  // (c) zero-amplitude schedule
  const flat = emptySchedule();
  for (const k of SCHEDULABLE) Object.assign(flat[k], {on: true, a: small[k], b: small[k], shape: k === 'V' ? 'sine' : 'ramp', repeat: true});
  const zero = last(await drive([{type: 'setup', params: small, schedule: flat, seq: 1}, ...stepN(12)]));
  ok('(c) zero-amplitude schedule reproduces the unscheduled run exactly', same(straight.n[0], zero.n[0]) && same(straight.n[1], zero.n[1]) && same(straight.phi, zero.phi) && zero.reloads === 0, `reloads ${zero.reloads}`);

  // (d) schedule read at simulation time
  const sch = emptySchedule();
  Object.assign(sch.V, {on: true, shape: 'ramp', a: 0, b: -120, t0: 5e-5, T: 2e-4, repeat: false});
  Object.assign(sch.Te, {on: true, shape: 'sine', a: 1.0, b: 1.3, t0: 0, T: 2e-4, repeat: true});
  const track = (await drive([{type: 'setup', params: small, schedule: sch, seq: 1}, ...stepN(40)])).filter(m => m.type === 'state');
  let worst = 0, timeOk = true;
  track.forEach((m, i) => {
    if (Math.abs(m.time - i * small.dt) > 1e-12) timeOk = false;
    const tBefore = m.time - (i ? small.dt : 0);                 // the schedule is read before the step is taken
    for (const k of ['V', 'Te']) worst = Math.max(worst, Math.abs(m.applied[k] - schedValue(sch[k], tBefore)) / CONTROLS[k].step(m.applied[k]));
  });
  const end = track[track.length - 1];
  ok('(d) applied values track the schedule at the simulation time', timeOk && worst <= 1 + 1e-9 && Math.abs(end.applied.V + 120) <= 1 && end.reloads > 0,
     `largest lag ${worst.toFixed(2)} step sizes, ${end.reloads} reloads in 40 steps, V ends at ${end.applied.V.toFixed(1)} V`);

  // (e) config at an instant
  const mid = track[20], text = makeConfig(mid.applied);
  const get = key => +new RegExp('^' + key + '\\s*=\\s*(\\S+)', 'm').exec(text)[1];
  ok('(e) config for an instant carries that instant\'s applied values',
     Math.abs(get('phi_xmax_V') - mid.applied.V) < 1e-9 && Math.abs(get('Te0_eV') - mid.applied.Te) < 1e-9 && Math.abs(get('pressure_Pa') - mid.applied.p) < 1e-9 && (run(text, 1, small.dt), true),
     `t = ${mid.time.toExponential(2)} s: V ${get('phi_xmax_V')} V, Te ${get('Te0_eV')} eV; loads and steps in the solver`);

  // (f) run window
  const wout = await drive([{type: 'setup', params: small, schedule: sch, seq: 1}, {type: 'window', t0: 1e-4, t1: 3e-4, every: 4}],
                           out => out.some(m => m.type === 'windowDone'));
  await new Promise(res => setTimeout(res, 150));                 // anything posted after "done" would be a step taken after the pause
  const recs = wout.filter(m => m.type === 'state' && m.rec).map(m => m.time);
  const gaps = recs.slice(1).map((t, i) => Math.round((t - recs[i]) / small.dt));
  ok('(f) run window records from t0 to t1 in even steps, then pauses',
     Math.abs(recs[0] - 1e-4) < 1e-12 && Math.abs(recs[recs.length - 1] - 3e-4) < 1e-12 && gaps.every(g => g === 4) && wout[wout.length - 1].type === 'windowDone',
     `${recs.length} snapshots, first ${recs[0].toExponential(2)} s, last ${recs[recs.length - 1].toExponential(2)} s`);

  console.log(fails ? `check_schedule: ${fails} FAILED` : 'check_schedule: all passed');
  process.exit(fails ? 1 : 0);
})().catch(e => { console.error(e); process.exit(1); });
