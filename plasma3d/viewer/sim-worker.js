// sim-worker.js -- runs the WebAssembly solver off the page's main thread, and drives
// the schedule: before every step it works out what the schedule asks for at the
// simulation time, and reloads the config (plasma kept) when a value has moved by
// more than its step size (CONTROLS[..].step in model.js).
//
// Messages in:
//   {type:'setup', params, schedule, keep, seq}   load the controls (keep = carry the plasma over)
//   {type:'run', on}                              start or pause stepping
//   {type:'step'}                                 one step while paused
//   {type:'window', t0, t1, every}                run from t0 to t1, a snapshot every `every` steps, then pause
// Messages out: {type:'ready'}, {type:'state', ...}, {type:'error', message}, {type:'windowDone'}
// The same code runs on the page's own thread (makeSim) if a worker cannot be started.
'use strict';
function makeSim(post, budgetMs) {
  let M = null, running = false, failed = '', seq = 0, loaded = false, timer = 0;
  let base = null, sched = null, applied = null, steps = 0, reloads = 0, win = null;
  const ready = createPlasma3D().then(m => { M = m; post({type: 'ready'}); });
  const err = () => M.ccall('p3_error', 'string', [], []);
  const grab = (ptr, n) => new Float32Array(M.HEAPF64.subarray(ptr >> 3, (ptr >> 3) + n));
  const now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());

  // Write the config for `P` and load it. keep = carry densities, potential and time over.
  function load(P, keep) {
    M.FS.writeFile('/run.cfg', makeConfig(P));
    if (M.ccall('p3_load', 'number', ['string', 'number'], ['/run.cfg', keep ? 1 : 0])) {
      loaded = false; post({type: 'error', seq, message: err()}); return false;
    }
    applied = P; loaded = true; failed = '';
    if (!keep) { steps = 0; reloads = 0; }
    return true;
  }
  // Follow the schedule: reload when what it asks for has moved far enough from what is applied.
  function follow() {
    if (!hasSchedule(sched)) return true;
    const want = effective(base, sched, M._p3_time());
    if (!movedEnough(want, applied)) return true;
    reloads++;
    return load(want, true);
  }

  function snapshot(extra) {
    const dims = [0, 1, 2].map(a => M._p3_dim(a)), n = dims[0] * dims[1] * dims[2], ns = M._p3_species();
    const dens = [];
    for (let s = 0; s < ns; s++) dens.push(grab(M._p3_density(s), n));
    const msg = Object.assign({
      type: 'state', seq, dims, len: [0, 1, 2].map(a => M._p3_length(a)), n: dens,
      phi: grab(M._p3_phi(), n), E: grab(M._p3_emag(), n), nu: grab(M._p3_nu_ion(), n), beam: grab(M._p3_beam(), n),
      time: M._p3_time(), steps, reloads, ngas: M._p3_gas_density(), applied, running,
      mean: dens.map((_, s) => M._p3_mean(s)), max: dens.map((_, s) => M._p3_max(s)),
      current: [0, 1, 2, 3, 4, 5].map(s => M._p3_wall_current(s)), ionRate: [0, 1, 2, 3, 4, 5].map(s => M._p3_wall_rate(1, s)), charge: M._p3_total_charge(),
      limited: M._p3_limited_cells(), iters: M._p3_iterations(), failed, rec: false, did: 0,
    }, extra || {});
    post(msg, dens.map(a => a.buffer).concat([msg.phi.buffer, msg.E.buffer, msg.nu.buffer, msg.beam.buffer]));
  }

  // Step until maxMs or maxSteps is used up or the clock reaches tStop, then post a snapshot.
  function advance(maxMs, maxSteps, tStop, rec) {
    const t0 = now(), dt = base.dt; let k = 0;
    do {
      if (!follow()) return;
      if (M._p3_step(1, dt)) { failed = err(); break; }
      k++; steps++;
    } while (M._p3_time() < tStop - dt / 2 && k < maxSteps && now() - t0 < maxMs);
    // Constant electron temperature has no brake on ionization: stop before the numbers overflow.
    if (!failed && !(M._p3_max(0) < 1e23)) failed = 'runaway';
    if (failed) running = false;
    snapshot({stepMs: (now() - t0) / Math.max(k, 1), did: k, rec});
  }
  function tick() {
    timer = 0;
    if (!(running && loaded && !failed)) return;
    if (win) {
      const dt = base.dt;
      if (M._p3_time() < win.t0 - dt / 2) advance(budgetMs, 400, win.t0, false);          // getting to t0: not recorded
      else {
        if (!win.started) { win.started = true; snapshot({rec: true}); }
        advance(1e12, win.every, win.t1, true);
      }
      if (!failed && M._p3_time() >= win.t1 - dt / 2) { running = false; win = null; post({type: 'windowDone'}); }
    } else advance(budgetMs, 400, Infinity, true);
    if (running) timer = setTimeout(tick, 0);
  }
  const kick = () => { if (!timer && running && loaded && !failed) timer = setTimeout(tick, 0); };

  async function handle(m) {
    await ready;
    if (m.type === 'setup') {
      seq = m.seq; base = m.params; sched = m.schedule;
      const keep = !!m.keep && loaded && !failed;
      if (!keep) win = null;
      if (load(effective(base, sched, keep ? M._p3_time() : 0), keep)) { snapshot(); kick(); }
    } else if (m.type === 'run') { running = m.on; if (!m.on) win = null; kick(); }
    else if (m.type === 'step') { if (loaded && !failed) advance(0, 1, Infinity, true); }
    else if (m.type === 'window') {
      if (!loaded || failed || M._p3_time() > m.t0 + base.dt / 2) { if (!load(effective(base, sched, 0), false)) return; }
      win = {t0: m.t0, t1: m.t1, every: Math.max(1, m.every | 0), started: false};
      running = true; kick();
    }
  }
  return {handle};
}
if (typeof importScripts === 'function') {
  if (typeof createPlasma3D === 'undefined') importScripts('plasma3d-wasm.js', 'gases.js', 'model.js');
  const sim = makeSim((m, t) => postMessage(m, t || []), 50);
  onmessage = e => sim.handle(e.data);
}
