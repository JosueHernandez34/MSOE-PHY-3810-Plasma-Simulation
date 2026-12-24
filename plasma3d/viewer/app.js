// app.js -- the page's controller: owns the control values, talks to the solver worker,
// records snapshots, and fills the two displays. Every graph is one entry in GRAPHS; a
// display shows exactly one of them, picked from its menu. Everything that changes the
// experiment is in the settings panel. Needs gases.js, model.js, charts.js, view3d.js.
// Other files add graphs and settings sections through window.App (addGraph, addSection).
'use strict';
const $ = id => document.getElementById(id);
const PHYS = {e: 1.602176634e-19, me: 9.1093837e-31, eps0: 8.8541878128e-12, kB: 1.380649e-23, amu: 1.66053907e-27};
const FIELD_KEYS = ['ne', 'ni', 'nm', 'phi', 'E', 'nu', 'beam', 'ncl'];
const FIELDS = {
  ne:  {label: 'Electron density',   unit: 'm⁻³',     kind: 'log', lut: 'blue'},
  ni:  {label: 'Ion density',        unit: 'm⁻³',     kind: 'log', lut: 'orange'},
  nm:  {label: 'Metastable density', unit: 'm⁻³',     kind: 'log', lut: 'aqua'},
  phi: {label: 'Potential',          unit: 'V',       kind: 'div', lut: 'diverging'},
  E:   {label: 'Electric field',     unit: 'V/m',     kind: 'log', lut: 'violet'},
  rho: {label: 'Net charge, ions minus electrons', unit: 'm⁻³', kind: 'div', lut: 'diverging'},
  src: {label: 'Ionization rate',    unit: 'm⁻³ s⁻¹', kind: 'log', lut: 'amber'},
  ncl: {label: 'Cl⁻ ion density (needs Xe with Cl₂)', unit: 'm⁻³', kind: 'log', lut: 'amber'},
  uv:  {label: 'Light at 308 nm (needs Xe with Cl₂)', unit: 'photons m⁻³ s⁻¹', kind: 'log', lut: 'violet'},
};
const AXN = ['x', 'y', 'z'], SLICE_AXES = [[1, 2], [0, 2], [0, 1]];     // slice normal -> (across, up) axes
const CAP = 400;                       // snapshots kept in the recording
const SETTLE = 5e-3;                   // plasma time after which a plain run pauses by itself, s
const PLATE = 1;                       // side number of the powered plate (x max)
const PLATE_CM2 = (BOX_M * 100) ** 2;

const state = {
  params: Object.assign({}, DEFAULTS), schedule: emptySchedule(),
  view: '3d', field: 'ne', look: 'volume', opacity: 0.6, level: 0.5,
  panes: ['view3d', 'line-dens'], drawer: true,
  probe: null, normal: 2, axis: 1, closed: false, dims: true, win: {t0: 0, t1: 2e-3}, sel: [],
};
let sim = null, seq = 0, S = null, cur = null, running = false, failed = '', winActive = false, pauseAt = Infinity;
let frames = [], replay = null, dose = 0, lastT = null, stepMs = 0;
const listeners = {};
const emit = (name, arg) => (listeners[name] || []).forEach(f => f(arg));

// ---------------------------------------------------------------- physics for the read-outs
const ctxOf = P => ({gas: P.gas, Te: P.Te, ngas: P.p / (PHYS.kB * 300), ex: excimerOf(P)});
// A field as an array, from a set of the solver's arrays (whole box, a slice or a line).
function fieldArray(set, key, ctx) {
  if (key === 'rho') { const o = new Float32Array(set.ne.length), c = set.ncl; for (let i = 0; i < o.length; i++) o[i] = set.ni[i] - set.ne[i] - (c ? c[i] : 0); return o; }
  if (key === 'ncl' && !set.ncl) return new Float32Array(set.ne.length);
  if (key === 'src') {             // pairs made per m³ per second: source + field ionization + the two electron-impact routes
    const R = rateSet(ctx.gas, ctx.ex ? ctx.ex.x : 0), kiz = rateAt(R[0], ctx.Te), kst = rateAt(R[2], ctx.Te), o = new Float32Array(set.ne.length);
    for (let i = 0; i < o.length; i++) o[i] = set.beam[i] + set.ne[i] * (set.nu[i] + kiz * ctx.ngas + kst * set.nm[i]);
    return o;
  }
  if (key === 'uv') { const o = new Float32Array(set.nm.length), k = ctx.ex ? ctx.ex.perMeta : 0, k2 = ctx.ex && set.ncl ? ctx.ex.perPair : 0; for (let i = 0; i < o.length; i++) o[i] = k * set.nm[i] + (k2 ? k2 * set.ni[i] * set.ncl[i] : 0); return o; }   // 308 nm photons per m³ per second
  return set[key];
}
// Relative brightness of each line at the probe: electrons x gas x exp(-upper level / Te). No transition strengths.
const lineIntensities = (gas, Te, ne, ngas) => GASES[gas].lines.map(l => ne * ngas * 1e-14 * Math.exp(-l[1] / Te));
const maxwell = (E, Te) => 2 / Math.sqrt(Math.PI) * Math.pow(Te, -1.5) * Math.sqrt(E) * Math.exp(-E / Te);
// Druyvesteyn shape with the same mean energy (3/2 Te): sqrt(E) exp(-(E/a)^2).
const druyA = Te => 1.5 * Te / 0.73970;
const druy = (E, Te) => { const a = druyA(Te); return Math.sqrt(E) * Math.exp(-(E / a) * (E / a)) / (Math.pow(a, 1.5) * 0.61271); };
function tail(f, E0, span) { let s = 0; const n = 2000, h = span / n; for (let i = 0; i <= n; i++) s += f(E0 + i * h) * (i === 0 || i === n ? 0.5 : 1); return s * h; }

function probeNumbers(src) {
  const P = src.applied, g = GASES[P.gas], a = src.at, ngas = src.ngas, M = g.mass * PHYS.amu;
  const mue = g.mue_p / P.p, mui = g.mui_p / P.p, nu_m = PHYS.e / (PHYS.me * mue);
  const ve = Math.sqrt(8 * PHYS.e * P.Te / (Math.PI * PHYS.me)), mfp = ve / nu_m;
  const debye = Math.sqrt(PHYS.eps0 * P.Te / (PHYS.e * Math.max(a.ne, 1)));
  return {mue, mui, nu_m, ve, mfp, debye, M,
    fpe: Math.sqrt(Math.max(a.ne, 0) * PHYS.e * PHYS.e / (PHYS.eps0 * PHYS.me)) / (2 * Math.PI),
    EN: a.E / ngas / 1e-21, gain: a.E * mfp, bohm: Math.sqrt(PHYS.e * P.Te / M), vth: Math.sqrt(8 * PHYS.kB * 300 / (Math.PI * M)),
    atomMfp: 1 / (Math.SQRT2 * Math.PI * g.d * g.d * ngas), cell: BOX_M / src.n};
}

// ---------------------------------------------------------------- solver link
// Open a solver: a worker when the browser allows one, otherwise the same code on the page's own thread.
// Returns {send(message), close()}. Messages sent before it is up are kept and delivered in order.
let inlineScripts = null;
function openSim(onMsg, onFatal, budgetMs) {
  const h = {queue: [], post: null, send(m) { if (h.post) h.post(m); else h.queue.push(m); }, close() {}};
  const up = post => { h.post = post; h.queue.splice(0).forEach(post); };
  const inline = why => {
    console.warn('solver worker unavailable, running on the page thread:', why);
    const load = src => new Promise((res, rej) => { const el = document.createElement('script'); el.src = src; el.onload = res; el.onerror = () => rej(new Error('could not load ' + src)); document.head.appendChild(el); });
    inlineScripts = inlineScripts || load('plasma3d-wasm.js').then(() => load('sim-worker.js'));
    inlineScripts.then(() => { const local = makeSim(m => setTimeout(() => onMsg(m), 0), budgetMs || 14); up(m => local.handle(m).catch(e => onFatal(e.message))); }).catch(e => onFatal(e.message));
  };
  let w, alive = false, gaveUp = false; const sent = [];
  try { w = new Worker('sim-worker.js'); } catch (e) { inline(e.message); return h; }
  const fallback = why => { if (alive || gaveUp) return; gaveUp = true; try { w.terminate(); } catch (e) {} h.post = null; h.queue = sent.concat(h.queue); inline(why); };
  w.onmessage = e => { alive = true; if (!gaveUp) onMsg(e.data); };
  w.onerror = e => { if (!alive) fallback(e.message || 'worker error'); else onFatal(e.message || 'the solver worker stopped'); };
  setTimeout(() => fallback('no answer from the worker'), 10000);
  h.post = m => { if (!alive) sent.push(m); w.postMessage(m); };
  h.close = () => { gaveUp = true; try { w.terminate(); } catch (e) {} };
  return h;
}
function startSim() { sim = openSim(onMessage, fatal); }
function fatal(msg) { failed = 'could not start in this browser (' + msg + ')'; showBanner(); }
function pushSetup(keep) { seq++; if (sim) sim.send({type: 'setup', params: state.params, schedule: state.schedule, keep, seq}); }
function setRunning(on) {
  running = on; winActive = winActive && on;
  if (on) { replay = null; pauseAt = (S ? S.time : 0) + SETTLE; }
  if (sim) sim.send({type: 'run', on});
  syncButtons();
}
function onMessage(m) {
  if (m.type === 'error') { failed = m.message; running = false; syncButtons(); showBanner(); return; }
  if (m.type === 'windowDone') { running = false; winActive = false; syncButtons(); return; }
  if (m.type !== 'state' || m.seq !== seq) return;
  if (lastT !== null && m.time > lastT) dose += m.ionRate[PLATE] / PLATE_CM2 * (m.time - lastT);
  if (lastT !== null && m.time < lastT) dose = 0;
  lastT = m.time;
  S = m; failed = m.failed; if (m.stepMs) stepMs = m.stepMs;
  if (!state.probe || state.probe.some(v => v >= m.dims[0])) state.probe = [m.dims[0] >> 1, m.dims[0] >> 2, m.dims[0] >> 1];
  cur = extract(m);
  if (m.rec) { frames.push(cur); if (frames.length > CAP) frames.shift(); if (replay !== null) replay = Math.max(0, replay - (frames.length === CAP ? 1 : 0)); }
  if (failed) { running = false; syncButtons(); }
  else if (running && !winActive && m.time >= pauseAt - 1e-12) setRunning(false);
  showBanner(); invalidate();
  emit('state', m);
}

// Everything the 2D view, the 1D view, the probe panel and the recording need from one snapshot.
function extract(m) {
  const n = m.dims[0], [pi, pj, pk] = state.probe, nrm = state.normal, P = m.applied;
  const set = {ne: m.n[0], ni: m.n[1], nm: m.n[2], phi: m.phi, E: m.E, nu: m.nu, beam: m.beam, ncl: m.n[3] || new Float32Array(m.n[0].length)};
  const idx = (i, j, k) => (k * n + j) * n + i, c = [pi, pj, pk];
  const fr = {t: m.time, applied: P, n, probe: c.slice(), normal: nrm, ngas: m.ngas, current: m.current[PLATE], ionRate: m.ionRate[PLATE],
              peak: m.max[0], limited: m.limited, dose, at: {}, line: [{}, {}, {}], slice: {}};
  const [ah, av] = SLICE_AXES[nrm];
  for (const key of FIELD_KEYS) {
    const a = set[key];
    fr.at[key] = a[idx(pi, pj, pk)];
    for (let ax = 0; ax < 3; ax++) { const L = new Float32Array(n), q = c.slice(); for (let i = 0; i < n; i++) { q[ax] = i; L[i] = a[idx(q[0], q[1], q[2])]; } fr.line[ax][key] = L; }
    const sl = new Float32Array(n * n), q = c.slice();
    for (let v = 0; v < n; v++) for (let h = 0; h < n; h++) { q[ah] = h; q[av] = v; sl[v * n + h] = a[idx(q[0], q[1], q[2])]; }
    fr.slice[key] = sl;
  }
  fr.lines = lineIntensities(P.gas, P.Te, fr.at.ne, m.ngas);
  fr.uv = excimerPower(P, m.n[2], n, m.n[1], m.n[3]);       // W of 308 nm light from the whole box (0 without chlorine)
  return fr;
}
const shown = () => (replay !== null && frames[replay]) ? frames[replay] : cur;
function clearRecording() { frames = []; replay = null; }
function setProbe(p) {
  if (!S) return;
  const n = S.dims[0];
  state.probe = p.map(v => Math.min(n - 1, Math.max(0, Math.round(v))));
  cur = extract(S); invalidate(true);
}

// ---------------------------------------------------------------- the two displays
const GRAPHS = {}, GROUPS = [];
const panes = [null, null];              // the mounted graph in each display: {id, inst}
function addGraph(id, def) { GRAPHS[id] = def; if (!GROUPS.includes(def.group)) GROUPS.push(def.group); }
function fillPickers() {
  for (const p of [0, 1]) {
    $('pick' + p).innerHTML = GROUPS.map(g => `<optgroup label="${g}">${Object.keys(GRAPHS).filter(id => GRAPHS[id].group === g).map(id => `<option value="${id}">${GRAPHS[id].label}</option>`).join('')}</optgroup>`).join('');
    $('pick' + p).value = state.panes[p];
  }
}
function mount(p) {
  if (panes[p] && panes[p].inst.destroy) panes[p].inst.destroy();
  const id = GRAPHS[state.panes[p]] ? state.panes[p] : (state.panes[p] = p ? 'line-dens' : 'view3d');
  const ctx = {stage: $('stage' + p), opts: $('opts' + p), cap: $('cap' + p), pane: p};
  ctx.stage.innerHTML = ''; ctx.opts.innerHTML = ''; ctx.cap.textContent = '';
  panes[p] = {id, inst: GRAPHS[id].mount(ctx)};
  $('pick' + p).value = id;
}
function choose(p, id) {                 // a graph lives in one display at a time: picking the other display's graph swaps them
  const other = 1 - p;
  if (state.panes[other] === id) { state.panes[other] = state.panes[p]; state.panes[p] = id; mount(other); }
  else state.panes[p] = id;
  mount(p); invalidate(true);
}
let lastDraw = 0, raf = 0;
function invalidate(now) { if (now) lastDraw = 0; if (!raf) raf = requestAnimationFrame(frame); }
function frame(ts) {
  raf = 0;
  if (ts - lastDraw < 90) { raf = requestAnimationFrame(frame); return; }
  lastDraw = ts;
  if (cur) for (const pn of panes) if (pn) pn.inst.draw();
  drawStatus(); emit('draw');
}
// small pieces of display menus
const sel = (cls, label, options, value) => `<label>${label} <select data-o="${cls}">${options.map(([v, t]) => `<option value="${v}"${String(v) === String(value) ? ' selected' : ''}>${t}</option>`).join('')}</select></label>`;
const FIELD_OPTS = Object.keys(FIELDS).map(k => [k, FIELDS[k].label]), AX_OPTS = [[0, 'x'], [1, 'y'], [2, 'z']];
const on = (ctx, cls, ev, f) => { const el = ctx.opts.querySelector(`[data-o="${cls}"]`); if (el) el.addEventListener(ev, e => f(e.target)); return el; };
const mmOf = (i, n) => (i + .5) / n * BOX_M * 1e3;

// ---- 3D view
addGraph('view3d', {label: '3D view', group: 'Plasma', mount(ctx) {
  ctx.stage.innerHTML = `<canvas class="c3" tabindex="0" aria-label="3D view of the plasma. Drag to turn, pinch or use the plus and minus buttons to zoom, click to move the probe."></canvas>
    <div class="labels"></div><div class="cbar"><span data-c="name"></span><div class="grad"></div><div class="ends"><span data-c="lo"></span><span data-c="hi"></span></div></div>
    <div class="zoom"><button type="button" aria-label="Zoom in">+</button><button type="button" aria-label="Zoom out">−</button></div>`;
  const q = s => ctx.stage.querySelector(s), view = createView3D(q('canvas'));
  if (!view) { ctx.stage.innerHTML = '<div class="notice"><b>The 3D view needs WebGL2, which this browser does not offer.</b><span>The 2D slice and 1D line graphs show the same plasma.</span></div>'; return {draw() {}}; }
  ctx.opts.innerHTML = sel('field', 'Show', FIELD_OPTS, state.field) + sel('look', 'Look', [['volume', 'Glow'], ['surface', 'Surface']], state.look) +
    `<label><span data-o="amtLabel"></span> <input type="range" data-o="amt" min="2" max="100" style="width:90px"></label>` +
    `<label><input type="checkbox" data-o="dims"${state.dims ? ' checked' : ''}> Dimensions</label>`;
  on(ctx, 'dims', 'change', el => { state.dims = el.checked; invalidate(true); });
  const amt = ctx.opts.querySelector('[data-o="amt"]'), amtLabel = ctx.opts.querySelector('[data-o="amtLabel"]');
  const syncAmt = () => { amt.value = 100 * (state.look === 'surface' ? state.level : state.opacity); amtLabel.textContent = state.look === 'surface' ? 'Level' : 'Density'; };
  syncAmt();
  on(ctx, 'field', 'change', el => { state.field = el.value; invalidate(true); });
  on(ctx, 'look', 'change', el => { state.look = el.value; syncAmt(); invalidate(true); });
  amt.addEventListener('input', () => { state[state.look === 'surface' ? 'level' : 'opacity'] = amt.value / 100; invalidate(true); });
  const [zin, zout] = ctx.stage.querySelectorAll('.zoom button');
  zin.addEventListener('click', () => view.zoom(1 / 1.15)); zout.addEventListener('click', () => view.zoom(1.15));
  let f3 = null;
  const labels = () => {
    if (!S || !q('.labels')) return;
    const P = S.applied, n = S.dims[0], c = state.probe.map(v => (v + .5) / n);
    const mm = v => `${fmt(v * 1e3)} mm`, reach = Math.min(1, P.reach / BOX_M), film = MEMBRANES[P.membrane];
    const items = [['x', [1.07, 0, 0]], ['y', [0, 1.07, 0]], ['z', [0, 0, 1.07]], [`plate ${P.V > 0 ? '+' : ''}${fmt(P.V)} V`, [1, 1.06, .5], Math.abs(P.V) > 0 ? 'hot' : ''], ['probe', [c[0], c[1] + 0.07, c[2]], 'pr'],
      [`source tube ${SLIDERS.ptube.show(P.ptube).replace(/ \(.*/, '')}`, [.5, UNDER.src - 0.09, .5]],
      [P.membrane === 'none' ? 'open aperture' : film ? `${film.name.replace(/ \(.*/, '')} ${SLIDERS.thick.show(P.thick)} (drawn thicker)` : 'membrane (by hand)', [1.02, UNDER.top - 0.015, 1.02]]];
    if (state.dims) items.push([mm(BOX_M), [.5, 0, 1.16], 'dim'], [mm(BOX_M), [1.16, 0, .5], 'dim'], [mm(BOX_M), [-0.16, .5, 1], 'dim'],
      [`reach ${P.reach > BOX_M ? 'beyond the box' : mm(P.reach)}`, [.5 + P.spot / BOX_M / 2 + 0.14, reach, .5], 'dim'], [`opening ${mm(P.spot)}`, [.5, UNDER.bot - 0.03, .5 + P.spot / BOX_M / 2 + 0.2], 'dim']);
    if (P.geometry === 'plates') items.push(['plate 0 V', [0, 1.06, .5]]);
    q('.labels').innerHTML = items.map(([t, p, cls]) => { const w = view.project(p); return w ? `<span class="${cls || ''}" style="left:${w[0].toFixed(1)}px;top:${w[1].toFixed(1)}px">${t}</span>` : ''; }).join('');
  };
  view.onChange(labels);
  view.onPick(ray => {                   // move the probe to the brightest point under the pointer
    if (!f3) return;
    const {arr, sc, n, div} = f3; let best = 0.03, hit = null;
    for (let i = 0; i < 400; i++) {
      const t = 0.5 + i * 0.012, p = [ray.ro[0] + ray.rd[0] * t, ray.ro[1] + ray.rd[1] * t, ray.ro[2] + ray.rd[2] * t];
      if (p.some(v => v < 0 || v >= 1)) continue;
      const c = p.map(v => Math.floor(v * n)), v = sc.norm(arr[(c[2] * n + c[1]) * n + c[0]]), w = div ? Math.abs(v - .5) * 2 : v;
      if (w > best) { best = w; hit = c; }
    }
    if (hit) setProbe(hit);
  });
  return {
    draw() {
      const F = FIELDS[state.field], P = S.applied, n = S.dims[0];
      const arr = fieldArray({ne: S.n[0], ni: S.n[1], nm: S.n[2], phi: S.phi, E: S.E, nu: S.nu, beam: S.beam, ncl: S.n[3]}, state.field, ctxOf(P)), sc = makeScale(arr, F.kind), u8 = new Uint8Array(arr.length);
      for (let i = 0; i < arr.length; i++) u8[i] = Math.round(255 * Math.min(1, Math.max(0, sc.norm(arr[i]))));
      f3 = {arr, sc, n, div: F.kind === 'div'};
      view.setField(u8, n); view.setLUT(LUTS[F.lut]);
      view.setLook({mode: state.look === 'surface' ? 1 : 0, div: F.kind === 'div' ? 1 : 0, opacity: state.opacity * 1.6, level: state.level});
      view.setLines(lineGroups()); view.request();
      const lut = LUTS[F.lut], stops = []; for (let i = 0; i <= 8; i++) stops.push(lutCSS(lut, i / 8));
      q('.grad').style.background = `linear-gradient(to right, ${stops.join(',')})`;
      q('[data-c="name"]').textContent = `${F.label} (${F.unit})${F.kind === 'log' ? ', log scale' : ''}`;
      q('[data-c="lo"]').textContent = fmt(sc.lo, 2); q('[data-c="hi"]').textContent = fmt(sc.hi, 2);
      ctx.cap.textContent = `Drag to turn, click the plasma to move the probe${replay !== null ? ' (live: this display does not replay recordings)' : ''}. Orange outline: the powered plate. Under the box: the membrane with its opening and the source below it, with the rays that get through carried on into the gas.`;
    },
    destroy() { view.destroy(); },
  };
}});
const UNDER = {top: -0.10, bot: -0.14, src: -0.36};      // heights (in box edges) of the membrane faces and the source under the box
function lineGroups() {
  const P = S.applied, n = S.dims[0], g = [], box = [];
  for (const a of [0, 1]) for (const b of [0, 1]) box.push(0, a, b, 1, a, b, a, 0, b, a, 1, b, a, b, 0, a, b, 1);
  g.push({pts: box, color: [1, 1, 1, 0.28]});
  const rect = (x, d) => [x, d, d, x, 1 - d, d, x, 1 - d, d, x, 1 - d, 1 - d, x, 1 - d, 1 - d, x, d, 1 - d, x, d, 1 - d, x, d, d];
  g.push({pts: rect(1, 0.03).concat(rect(1, 0.07)), color: Math.abs(P.V) > 0 ? [1, 0.31, 0, 0.95] : [1, 1, 1, 0.5]});
  if (P.geometry === 'plates') g.push({pts: rect(0, 0.03), color: [1, 1, 1, 0.5]});
  const ring = [], r = 2 * sigmaOf(P) / BOX_M;
  for (let i = 0; i < 40; i++) { const a0 = i / 40 * 2 * Math.PI, a1 = (i + 1) / 40 * 2 * Math.PI; ring.push(.5 + r * Math.cos(a0), 0, .5 + r * Math.sin(a0), .5 + r * Math.cos(a1), 0, .5 + r * Math.sin(a1)); }
  const rr = Math.min(1, P.reach / BOX_M); ring.push(.5, 0, .5, .5, rr, .5, .5, rr, .5, .5 + r + 0.08, rr, .5);       // reach line, with a leader to its label
  g.push({pts: ring, color: [1, 1, 1, 0.55]});
  // Under the box: the membrane (a slab with the opening in it, drawn far thicker than it is) and the source below it.
  const sq = (y, lo, hi) => [lo, y, lo, hi, y, lo, hi, y, lo, hi, y, hi, hi, y, hi, lo, y, hi, lo, y, hi, lo, y, lo];
  const posts = (y0, y1, lo, hi) => [lo, y0, lo, lo, y1, lo, hi, y0, lo, hi, y1, lo, hi, y0, hi, hi, y1, hi, lo, y0, hi, lo, y1, hi];
  const w0 = .5 - r, w1 = .5 + r, film = !!MEMBRANES[P.membrane], slab = [];
  if (P.membrane !== 'none') slab.push(...sq(UNDER.top, 0, 1), ...sq(UNDER.bot, 0, 1), ...posts(UNDER.top, UNDER.bot, 0, 1));
  slab.push(...sq(UNDER.top, w0, w1), ...sq(UNDER.bot, w0, w1));
  if (film) for (let i = 1; i < 6; i++) { const t = w0 + (w1 - w0) * i / 6; slab.push(t, UNDER.top, w0, t, UNDER.top, w1); }      // hatch: the film spans the opening
  g.push({pts: slab, color: film ? [0.55, 0.8, 1, 0.8] : [1, 1, 1, 0.4]});
  const beam = [], e0 = .5 - r * .45, e1 = .5 + r * .45, share = sourceShare(P);
  beam.push(...sq(UNDER.src, e0, e1));
  for (let i = 0; i < 9; i++) {                       // nine rays up to the membrane; the share that gets through carries on into the box
    const x = .5 + r * .55 * ((i % 3) - 1), z = .5 + r * .55 * (Math.floor(i / 3) - 1);
    beam.push(x, UNDER.src, z, x, UNDER.bot, z);
    if (i < Math.max(1, Math.round(9 * share))) beam.push(x, UNDER.bot, z, x, 0, z);
  }
  g.push({pts: beam, color: [1, 0.31, 0, 0.85]});
  if (state.dims) {                                   // dimension lines with end ticks, just outside the box
    const dl = [0, 0, 1.1, 1, 0, 1.1, 0, 0, 1.06, 0, 0, 1.14, 1, 0, 1.06, 1, 0, 1.14,
                1.1, 0, 0, 1.1, 0, 1, 1.06, 0, 0, 1.14, 0, 0, 1.06, 0, 1, 1.14, 0, 1,
                -0.1, 0, 1, -0.1, 1, 1, -0.14, 0, 1, -0.06, 0, 1, -0.14, 1, 1, -0.06, 1, 1,
                w0, UNDER.bot - 0.03, w1 + 0.06, w1, UNDER.bot - 0.03, w1 + 0.06];
    g.push({pts: dl, color: [1, 1, 1, 0.5]});
  }
  const c = state.probe.map(v => (v + .5) / n), d = 0.035;
  g.push({pts: [0, c[1], c[2], 1, c[1], c[2], c[0], 0, c[2], c[0], 1, c[2], c[0], c[1], 0, c[0], c[1], 1], color: [1, 1, 1, 0.16]});
  g.push({pts: [c[0] - d, c[1], c[2], c[0] + d, c[1], c[2], c[0], c[1] - d, c[2], c[0], c[1] + d, c[2], c[0], c[1], c[2] - d, c[0], c[1], c[2] + d], color: [1, 1, 1, 1]});
  return g;
}

// ---- 2D slice
addGraph('slice2d', {label: '2D slice', group: 'Plasma', mount(ctx) {
  ctx.stage.innerHTML = '<canvas class="c2" aria-label="2D slice through the probe. Click to move the probe."></canvas><div class="tip2" hidden></div>';
  ctx.opts.innerHTML = sel('field', 'Show', FIELD_OPTS, state.field) + sel('normal', 'Cut across', AX_OPTS, state.normal) + `<label>at <input type="range" data-o="idx" min="0" style="width:90px"></label>`;
  const cv = ctx.stage.querySelector('canvas'), tip = ctx.stage.querySelector('.tip2'), idx = ctx.opts.querySelector('[data-o="idx"]'); let geo = null;
  on(ctx, 'field', 'change', el => { state.field = el.value; invalidate(true); });
  on(ctx, 'normal', 'change', el => { state.normal = +el.value; if (S) cur = extract(S); invalidate(true); });
  idx.addEventListener('input', () => { const p = state.probe.slice(); p[state.normal] = +idx.value; replay = null; setProbe(p); });
  const cell = e => {
    if (!geo) return null;
    const r = cv.getBoundingClientRect(), x = e.clientX - r.left - geo.x0, y = e.clientY - r.top - geo.y0, n = geo.src.n;
    return x < 0 || y < 0 || x >= geo.side || y >= geo.side ? null : [Math.floor(x / geo.side * n), n - 1 - Math.floor(y / geo.side * n), e.clientX - r.left, e.clientY - r.top];
  };
  cv.addEventListener('pointermove', e => {
    const h = cell(e); if (!h) { tip.hidden = true; return; }
    const n = geo.src.n, [ah, av] = SLICE_AXES[geo.src.normal];
    tip.hidden = false; tip.innerHTML = `${AXN[ah]} ${fmt(mmOf(h[0], n))} mm, ${AXN[av]} ${fmt(mmOf(h[1], n))} mm<br><b>${fmt(geo.data[h[1] * n + h[0]])} ${FIELDS[state.field].unit}</b>`;
    tip.style.left = Math.min(h[2] + 14, cv.clientWidth - 150) + 'px'; tip.style.top = Math.max(4, h[3] - 44) + 'px';
  });
  cv.addEventListener('pointerleave', () => { tip.hidden = true; });
  cv.addEventListener('click', e => { const h = cell(e); if (!h || replay !== null) return; const [ah, av] = SLICE_AXES[state.normal], p = state.probe.slice(); p[ah] = h[0]; p[av] = h[1]; setProbe(p); });
  return {draw() {
    const src = shown(), F = FIELDS[state.field], n = src.n, [ah, av] = SLICE_AXES[src.normal];
    const data = fieldArray(src.slice, state.field, ctxOf(src.applied)), sc = makeScale(data, F.kind);
    geo = drawSlice(cv, {data, nh: n, nv: n, hName: AXN[ah], vName: AXN[av], L: BOX_M}, {scale: sc, lut: LUTS[F.lut], cross: [src.probe[ah], src.probe[av]]});
    geo.data = data; geo.src = src; idx.max = n - 1; idx.value = state.probe[state.normal];
    ctx.cap.textContent = `${F.label} (${F.unit}${F.kind === 'log' ? ', log scale' : ''}) on the plane ${AXN[src.normal]} = ${fmt(mmOf(src.probe[src.normal], n))} mm through the probe. Each square is one grid cell. Click to move the probe.`;
  }};
}});

// ---- 1D lines through the probe
function lineGraph(id, label, opt, build, caption) {
  addGraph(id, {label, group: 'Plasma', mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div></div><div class="scroll" hidden><table class="data"></table></div></div>';
    const host = ctx.stage.querySelector('.fill > div'), tableWrap = ctx.stage.querySelector('.scroll');
    ctx.opts.innerHTML = sel('axis', 'Along', AX_OPTS, state.axis) + (id === 'line-dens' ? `<label><input type="checkbox" data-o="closed"${state.closed ? ' checked' : ''}> Closed form</label>` : '') + `<label><input type="checkbox" data-o="table"> Table</label>`;
    on(ctx, 'axis', 'change', el => { state.axis = +el.value; invalidate(true); });
    on(ctx, 'closed', 'change', el => { state.closed = el.checked; invalidate(true); });
    const tab = on(ctx, 'table', 'change', el => { host.hidden = el.checked; tableWrap.hidden = !el.checked; invalidate(true); });
    const chart = makeChart(host, Object.assign({xLabel: 'position (mm)', height: 380, onClick: mm => { if (replay !== null || !S) return; const p = state.probe.slice(); p[state.axis] = Math.floor(mm / (BOX_M * 1e3) * S.dims[0]); setProbe(p); }}, opt));
    return {draw() {
      const src = shown(), ax = state.axis, n = src.n, L = src.line[ax], x = Array.from({length: n}, (_, i) => mmOf(i, n));
      if (tab.checked) tableWrap.querySelector('table').innerHTML = `<tr><th>${AXN[ax]} (mm)</th><th>electrons (m⁻³)</th><th>ions (m⁻³)</th><th>metastables (m⁻³)</th><th>potential (V)</th><th>field (V/m)</th></tr>` +
        x.map((v, i) => `<tr><td>${fmt(v)}</td><td>${fmt(L.ne[i])}</td><td>${fmt(L.ni[i])}</td><td>${fmt(L.nm[i])}</td><td>${fmt(L.phi[i])}</td><td>${fmt(L.E[i])}</td></tr>`).join('');
      else chart.update({xDomain: [0, BOX_M * 1e3], cursor: mmOf(src.probe[ax], n), series: build(src, L, x, ax)});
      ctx.cap.textContent = caption(src, ax);
    }};
  }});
}
lineGraph('line-dens', '1D line: densities', {yLog: true, yLabel: 'Density (m⁻³)', endLabels: true}, (src, L, x, ax) => {
  const g = src.applied.gas, out = [];
  if (state.closed && (src.applied.geometry === 'box' || ax === 0)) {       // lowest diffusion mode between two absorbing walls
    const top = Math.max(...L.ne);
    out.push({name: 'lowest diffusion mode, sin(πx/L), scaled to the peak', short: 'diffusion mode', color: 'var(--ink-2)', dash: '5 4', width: 1.5, x, y: x.map(v => top * Math.sin(Math.PI * v / (BOX_M * 1e3)))});
  }
  return out.concat([{name: 'electrons', color: 'var(--s1)', x, y: L.ne}, {name: `${g}⁺ ions`, short: 'ions', color: 'var(--s2)', x, y: L.ni}, {name: `${g}* metastables`, short: 'metastables', color: 'var(--s3)', x, y: L.nm}]).concat(cl2Of(src.applied) ? [{name: 'Cl⁻ ions', short: 'Cl⁻', color: 'var(--t3)', x, y: L.ncl}] : []);
}, (src, ax) => `Along ${AXN[ax]} through the probe (orange rule). Click the graph to move the probe.${state.closed ? ' Dashed: what plain diffusion to two absorbing walls would give; the source and the field pull the simulation away from it.' : ''}`);
lineGraph('line-phi', '1D line: potential', {yLabel: 'Potential (V)'}, (src, L, x) => [{name: 'potential', color: 'var(--ink)', x, y: L.phi}], (src, ax) => `Potential along ${AXN[ax]} through the probe. The walls are held at their set voltages; the plasma sits a few electron temperatures above them.`);
lineGraph('line-E', '1D line: electric field', {yLabel: 'Electric field (V/m)'}, (src, L, x) => [{name: 'field', color: 'var(--ink)', x, y: L.E}], (src, ax) => `Field strength along ${AXN[ax]} through the probe. It is largest next to the walls, where the sheath would be (one cell wide here, not resolved).`);

// ---- at the probe
const chartGraph = (id, label, group, opt, build) => addGraph(id, {label, group, mount(ctx) {
  ctx.stage.innerHTML = '<div class="fill"><div></div></div>';
  const chart = makeChart(ctx.stage.querySelector('.fill > div'), Object.assign({height: 380}, opt));
  return {draw() { const r = build(shown(), ctx); if (r) chart.update(r); }};
}});
addGraph('facts', {label: 'Probe: numbers', group: 'At the probe', mount(ctx) {
  ctx.stage.innerHTML = '<div class="fill"><dl class="facts"></dl></div>';
  return {draw() {
    const src = shown(), P = src.applied, a = src.at, k = probeNumbers(src);
    const facts = [
      ['Electron density', `${fmt(a.ne)} m⁻³`], ['Ion density', `${fmt(a.ni)} m⁻³`], ['Metastable density', `${fmt(a.nm)} m⁻³`],
      ['Potential', `${fmt(a.phi)} V`], ['Electric field', `${fmt(a.E)} V/m`], ['Reduced field E/N', `${fmt(k.EN)} Td`],
      ['Gas density', `${fmt(src.ngas)} m⁻³`], ['Ionized share of the gas', fmt(a.ni / src.ngas)],
      ['Debye length', `${fmt(k.debye * 1e6)} µm`, `one cell is ${fmt(k.cell / k.debye, 2)} of them`], ['Plasma frequency', `${fmt(k.fpe)} Hz`],
      ['Electron free path', `${fmt(k.mfp * 1e3)} mm`, 'from the mobility'], ['Atom free path', `${fmt(k.atomMfp * 1e6)} µm`],
      ['Energy gained per free path', `${fmt(k.gain)} eV`, `electron temperature is ${fmt(P.Te)} eV`], ['Bohm speed', `${fmt(k.bohm)} m/s`]];
    ctx.stage.querySelector('dl').innerHTML = facts.map(([t, v, s]) => `<div><dt>${t}</dt><dd>${v}${s ? `<small>${s}</small>` : ''}</dd></div>`).join('');
    ctx.cap.textContent = `At the probe: x ${fmt(mmOf(src.probe[0], src.n))}, y ${fmt(mmOf(src.probe[1], src.n))}, z ${fmt(mmOf(src.probe[2], src.n))} mm, t = ${fmt(src.t * 1e3)} ms.`;
  }};
}});
chartGraph('eedf', 'Probe: electron energies', 'At the probe', {yLog: true, decades: 10, yLabel: 'Share of electrons per eV', xLabel: 'electron energy (eV)'}, (src, ctx) => {
  const P = src.applied, g = GASES[P.gas], k = probeNumbers(src), Emax = g.Eiz * 1.25, xs = Array.from({length: 240}, (_, i) => 0.02 + i / 239 * (Emax - 0.02));
  const marks = [{x: g.Eex, label: `excite ${g.Eex} eV`}, {x: g.Eiz, label: `ionize ${g.Eiz} eV`, row: 1}];
  if (k.gain > 0.05 && k.gain < Emax) marks.push({x: k.gain, label: 'gain per free path at probe', color: 'var(--accent)', row: 2});
  const fm = E => tail(x => maxwell(x, P.Te), E, 60 * P.Te), fd = E => tail(x => druy(x, P.Te), E, 8 * druyA(P.Te));
  ctx.cap.textContent = `The model assumes the Maxwellian at the electron temperature, the same everywhere in the box. Able to excite: ${fmt(fm(g.Eex), 2)} of electrons (Druyvesteyn shape: ${fmt(fd(g.Eex), 2)}). Able to ionize: ${fmt(fm(g.Eiz), 2)} (${fmt(fd(g.Eiz), 2)}). The tail decides everything, and the two shapes disagree there by orders of magnitude.`;
  return {xDomain: [0, Emax], marks, series: [
    {name: 'Maxwellian (what the model assumes)', short: 'Maxwellian', color: 'var(--s1)', x: xs, y: xs.map(E => maxwell(E, P.Te))},
    {name: 'Druyvesteyn, same mean energy (comparison)', short: 'Druyvesteyn', color: 'var(--ink-2)', dash: '5 4', x: xs, y: xs.map(E => druy(E, P.Te))}]};
});
chartGraph('speed', 'Probe: particle speeds', 'At the probe', {xLog: true, yLabel: 'Share per step in log speed (peak = 1)', xLabel: 'speed (m/s)'}, (src, ctx) => {
  const P = src.applied, g = GASES[P.gas], a = src.at, k = probeNumbers(src), vs = Array.from({length: 260}, (_, i) => 10 * Math.pow(1e6, i / 259));
  const shape = (v, vp) => Math.pow(v / vp, 3) * Math.exp(-(v / vp) * (v / vp)) / (Math.pow(1.5, 1.5) * Math.exp(-1.5));
  const vpH = Math.sqrt(2 * PHYS.kB * 300 / k.M), vpE = Math.sqrt(2 * PHYS.e * P.Te / PHYS.me), de = k.mue * a.E, di = k.mui * a.E;
  ctx.cap.textContent = `Thermal speeds at 300 K (heavy particles) and at the electron temperature. At the probe the field adds a drift of ${fmt(di)} m/s to the ions (thermal ${fmt(k.vth)} m/s) and ${fmt(de)} m/s to the electrons (thermal ${fmt(k.ve)} m/s). Ions leave through a sheath at the Bohm speed, ${fmt(k.bohm)} m/s.`;
  return {xDomain: [10, 1e7], yDomain: [0, 1.08], marks: [{x: di, label: 'ion drift', color: 'var(--s2)'}, {x: de, label: 'electron drift', color: 'var(--s1)', row: 1}, {x: k.bohm, label: 'Bohm speed', row: 2}],
    series: [{name: `${g.name.toLowerCase()} atoms and ions, 300 K`, short: 'atoms, ions', color: 'var(--s2)', x: vs, y: vs.map(v => shape(v, vpH))},
             {name: `electrons, ${fmt(P.Te)} eV`, short: 'electrons', color: 'var(--s1)', x: vs, y: vs.map(v => shape(v, vpE))}]};
});
addGraph('levels', {label: 'Probe: energy levels', group: 'At the probe', mount(ctx) {
  ctx.stage.innerHTML = '<div class="fill sticks"></div>';
  return {draw() {
    const src = shown(), P = src.applied, g = GASES[P.gas], W = 360, H = 300, top = g.Eiz * 1.1, Y = E => H - 16 - E / top * (H - 34);
    const ups = g.lines.map(l => l[1]), u0 = Math.min(...ups), u1 = Math.max(...ups);
    const lev = (E, label, w) => `<line x1="96" x2="170" y1="${Y(E)}" y2="${Y(E)}" stroke="var(--ink)" stroke-width="${w || 1.5}"/><text x="178" y="${Y(E) + 4}">${label}</text>`;
    let h = lev(0, 'ground state', 2) + lev(g.Eex, `metastable, ${g.Eex} eV`) + lev(g.Eiz, `ion, ${g.Eiz} eV`, 2);
    h += `<rect x="96" y="${Y(u1)}" width="74" height="${Math.max(2, Y(u0) - Y(u1))}" fill="var(--ink-2)" opacity=".35"/><text x="178" y="${(Y(u0) + Y(u1)) / 2 + 4}">emitting levels, ${u0} to ${u1} eV</text>`;
    h += `<line x1="62" x2="62" y1="${Y(0)}" y2="${Y(P.Te)}" style="stroke:var(--s1)" stroke-width="5"/><text x="56" y="${Y(P.Te / 2) + 4}" text-anchor="end">Te ${fmt(P.Te)} eV</text>`;
    h += `<line x1="84" x2="84" y1="${Y(0)}" y2="${Y(top)}" stroke="var(--ink-2)"/><text x="80" y="${Y(top) + 8}" text-anchor="end">energy</text>`;
    ctx.stage.firstChild.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Energy levels of the atom">${h}</svg>`;
    ctx.cap.textContent = `Levels of ${g.name.toLowerCase()} against the electron temperature (blue bar). Metastable share of the gas at the probe: ${fmt(src.at.nm / src.ngas, 2)} in the model, against ${fmt(g.gm * Math.exp(-g.Eex / P.Te), 2)} if the level were in Boltzmann balance with the electrons.`;
  }};
}});
function sticksSVG(src, H) {
  const g = GASES[src.applied.gas], I = src.lines, top = Math.max(...I, 1e-300), W = 360, m = {l: 12, r: 12, t: 16, b: 38};
  const lo = Math.min(350, Math.floor((Math.min(...g.lines.map(l => l[0])) - 20) / 50) * 50), hi = 1000, X = nm => m.l + (nm - lo) / (hi - lo) * (W - m.l - m.r);
  const order = I.map((v, i) => i).sort((a, b) => I[b] - I[a]), named = [];
  for (const i of state.sel.concat(order)) if (i < g.lines.length && named.length < 4 && named.every(j => Math.abs(g.lines[j][0] - g.lines[i][0]) > 34)) named.push(i);   // labels kept apart
  let h = `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}" stroke="var(--ink-2)"/>`;
  for (let nm = Math.ceil(lo / 100) * 100; nm <= hi; nm += 100) h += `<line x1="${X(nm)}" x2="${X(nm)}" y1="${H - m.b}" y2="${H - m.b + 4}" stroke="var(--ink-2)"/><text x="${X(nm)}" y="${H - m.b + 15}" text-anchor="middle">${nm}</text>`;
  h += `<text x="${W / 2}" y="${H - 4}" text-anchor="middle">wavelength (nm)</text>`;
  g.lines.forEach((l, i) => {
    const rel = I[i] / top, y = H - m.b - Math.max(2, rel * (H - m.t - m.b)), si = state.sel.indexOf(i);
    h += `<g class="stick" data-i="${i}"><line x1="${X(l[0])}" x2="${X(l[0])}" y1="${H - m.b}" y2="${y}" stroke="${wavelengthColor(l[0])}" stroke-width="3"/><rect x="${X(l[0]) - 6}" y="${m.t}" width="12" height="${H - m.t - m.b}" fill="transparent"/>` +
      (si >= 0 ? `<circle cx="${X(l[0])}" cy="${y - 5}" r="4" style="fill:var(--t${si + 1})"/>` : '') + `<title>${l[0]} nm, upper level ${l[1]} eV, relative brightness ${fmt(rel, 2)}</title></g>`;
    if (named.includes(i)) h += `<text x="${X(l[0])}" y="${Math.max(9, y - (si >= 0 ? 12 : 4))}" text-anchor="middle">${l[0].toFixed(0)}</text>`;
  });
  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Emission lines at the probe">${h}</svg>`;
}
function toggleLine(i) {
  const at = state.sel.indexOf(i);
  if (at >= 0) state.sel.splice(at, 1); else { state.sel.push(i); if (state.sel.length > 3) state.sel.shift(); }
  invalidate(true);
}
addGraph('sticks', {label: 'Probe: emission lines', group: 'At the probe', mount(ctx) {
  ctx.stage.innerHTML = '<div class="fill sticks"></div>';
  ctx.stage.firstChild.addEventListener('click', e => { const g = e.target.closest('.stick'); if (g) toggleLine(+g.dataset.i); });
  return {draw() {
    ctx.stage.firstChild.innerHTML = sticksSVG(shown(), 300);
    ctx.cap.textContent = 'Relative brightness of each line at the probe if it scaled as exp(−upper level ÷ electron temperature). Transition strengths are not in the model. Click a line to pick it for the "picked lines" graph (up to three).';
  }};
}});

// ---- over time (the recording)
const tOf = () => frames.map(f => f.t * 1e3), tDom = t => t.length > 1 ? [t[0], t[t.length - 1]] : [0, 1];
const tCursor = () => replay !== null && frames[replay] ? frames[replay].t * 1e3 : null;
const none = ctx => { ctx.cap.textContent = 'Nothing recorded yet. Press Run.'; };
addGraph('ctl-t', {label: 'Over time: controls', group: 'Over time', mount(ctx) {
  ctx.stage.innerHTML = '<div class="fill"></div>';
  const made = {};
  for (const k of SCHEDULABLE) { const host = document.createElement('div'); ctx.stage.firstChild.appendChild(host); made[k] = {host, chart: makeChart(host, {xLabel: 'time (ms)', height: 150, yLabel: `${CONTROLS[k].label} (${CONTROLS[k].unit})`})}; }
  return {draw() {
    const t = tOf(), dom = tDom(t), any = SCHEDULABLE.some(k => state.schedule[k].on);
    for (const k of SCHEDULABLE) {
      const show = state.schedule[k].on || (!any && k === 'V');
      made[k].host.hidden = !show; if (!show) continue;
      const dense = Array.from({length: 300}, (_, i) => dom[0] + i / 299 * (dom[1] - dom[0])), series = [{name: 'loaded in the solver', color: 'var(--ink)', x: t, y: frames.map(f => f.applied[k])}];
      if (state.schedule[k].on) series.unshift({name: 'schedule asks', color: 'var(--ink-2)', dash: '4 3', width: 1.5, x: dense, y: dense.map(v => Math.min(CONTROLS[k].max, Math.max(CONTROLS[k].min, schedValue(state.schedule[k], v / 1e3))))});
      made[k].chart.update({xDomain: dom, cursor: tCursor(), series});
    }
    ctx.cap.textContent = any ? 'Dashed: what the schedule asks for. Solid: the value loaded in the solver, which moves in small steps, not continuously.' : 'No control is scheduled, so each stays where its slider is. Tick a row under Schedule and run window in the settings.';
  }};
}});
chartGraph('dens-t', 'Over time: probe densities', 'Over time', {yLog: true, yLabel: 'Density at the probe (m⁻³)', xLabel: 'time (ms)', endLabels: true}, (src, ctx) => {
  const t = tOf(), g = state.params.gas; if (!t.length) none(ctx); else ctx.cap.textContent = 'Densities at the probe point for every recorded snapshot. Drag the recording bar to replay an instant in the 2D and 1D graphs.';
  return {xDomain: tDom(t), cursor: tCursor(), series: [{name: 'electrons', color: 'var(--s1)', x: t, y: frames.map(f => f.at.ne)}, {name: `${g}⁺ ions`, short: 'ions', color: 'var(--s2)', x: t, y: frames.map(f => f.at.ni)}, {name: `${g}* metastables`, short: 'metastables', color: 'var(--s3)', x: t, y: frames.map(f => f.at.nm)}]};
});
chartGraph('uv-t', 'Over time: light at 308 nm', 'Over time', {yLabel: 'Light at 308 nm from the whole box (mW)', xLabel: 'time (ms)'}, (src, ctx) => {
  const t = tOf(); if (!t.length) none(ctx); else ctx.cap.textContent = cl2Of(src.applied) ? 'Power given off at 308 nm by XeCl* in the whole box, in every direction. Stand-in rate numbers.' : 'No 308 nm light: pick Xe and add chlorine under Gas and plate.';
  return {xDomain: tDom(t), cursor: tCursor(), series: [{name: '308 nm light', color: 'var(--t1)', x: t, y: frames.map(f => (f.uv || 0) * 1e3)}]};
});
chartGraph('cur-t', 'Over time: plate current', 'Over time', {yLabel: 'Plate current (A)', xLabel: 'time (ms)'}, (src, ctx) => {
  const t = tOf(); if (!t.length) none(ctx); else ctx.cap.textContent = 'Net current into the right-hand plate. Positive when it collects more ions than electrons.';
  return {xDomain: tDom(t), cursor: tCursor(), series: [{name: 'plate current', color: 'var(--ink)', x: t, y: frames.map(f => f.current)}]};
});
chartGraph('dose-t', 'Over time: ion dose on the plate', 'Over time', {yLabel: 'Ions collected (per cm²)', xLabel: 'time (ms)'}, (src, ctx) => {
  const t = tOf(); if (!t.length) none(ctx); else ctx.cap.textContent = 'Ions the plate has collected per cm² since the clock started: the number that matters for doping a surface placed there. Stand-in plasma, so only the trend means anything.';
  return {xDomain: tDom(t), cursor: tCursor(), series: [{name: 'ion dose', color: 'var(--s2)', x: t, y: frames.map(f => f.dose)}]};
});
const pickedLines = () => { if (!state.sel.length && cur) state.sel = cur.lines.map((v, i) => i).sort((a, b) => cur.lines[b] - cur.lines[a]).slice(0, 2); return state.sel.filter(i => i < GASES[state.params.gas].lines.length); };
chartGraph('trace', 'Over time: picked lines', 'Over time', {yLog: true, yLabel: 'Relative brightness at the probe', xLabel: 'time (ms)', endLabels: true}, (src, ctx) => {
  const t = tOf(), L = GASES[state.params.gas].lines;
  ctx.cap.textContent = 'Brightness of the picked emission lines. Their ratio moves only when electron temperature is scheduled, because it is a single number; the other controls raise and lower all lines together. Not a calibrated spectrometer prediction.';
  return {xDomain: tDom(t), cursor: tCursor(), series: pickedLines().map((i, s) => ({name: `${L[i][0]} nm`, color: `var(--t${s + 1})`, x: t, y: frames.map(f => f.lines[i])}))};
});
addGraph('specmap', {label: 'Over time: spectrum', group: 'Over time', mount(ctx) {
  ctx.stage.innerHTML = '<canvas class="map" aria-label="Spectrum against time"></canvas><div class="tip2" hidden></div>';
  const cv = ctx.stage.querySelector('canvas'), tip = ctx.stage.querySelector('.tip2'); let geo = null;
  const lineAt = e => { if (!geo) return -1; const x = e.clientX - cv.getBoundingClientRect().left; let best = -1, bd = 7; geo.L.forEach((l, i) => { const d = Math.abs(geo.X(l[0]) - x); if (d < bd) { bd = d; best = i; } }); return best; };
  cv.addEventListener('pointermove', e => {
    const i = lineAt(e); if (i < 0 || !frames.length) { tip.hidden = true; return; }
    const r = cv.getBoundingClientRect(), f = frames[Math.min(frames.length - 1, Math.max(0, Math.floor((e.clientY - r.top - geo.m.t) / geo.rowH)))];
    tip.hidden = false; tip.innerHTML = `${geo.L[i][0]} nm at ${fmt(f.t * 1e3)} ms<br>relative brightness <b>${fmt(f.lines[i])}</b>`;
    tip.style.left = Math.min(e.clientX - r.left + 12, cv.clientWidth - 190) + 'px'; tip.style.top = Math.max(0, e.clientY - r.top - 44) + 'px';
  });
  cv.addEventListener('pointerleave', () => { tip.hidden = true; });
  cv.addEventListener('click', e => { const i = lineAt(e); if (i >= 0) toggleLine(i); });
  return {draw() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2), W = cv.clientWidth, H = cv.clientHeight; if (!W) return;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
    const c = cv.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, W, H);
    const L = GASES[state.params.gas].lines, m = {l: 60, r: 26, t: 14, b: 26}, lo = Math.min(350, Math.floor((Math.min(...L.map(l => l[0])) - 20) / 50) * 50), hi = 1000;
    const X = nm => m.l + (nm - lo) / (hi - lo) * (W - m.l - m.r), n = frames.length, rowH = (H - m.t - m.b) / Math.max(n, 1);
    geo = {X, m, rowH, L};
    c.font = '11px Geist, system-ui, sans-serif'; c.fillStyle = '#a9adb6'; c.textBaseline = 'middle'; c.textAlign = 'center';
    for (let nm = Math.ceil(lo / 100) * 100; nm <= hi; nm += 100) c.fillText(String(nm), X(nm), H - m.b + 11);
    c.textAlign = 'left'; c.fillText('nm', 8, H - m.b + 11);
    ctx.cap.textContent = 'Wavelength across, time running down, brighter where a line is stronger at the probe (log scale). Click a line to pick it. Stand-in numbers, not a calibrated spectrometer prediction.';
    if (!n) { c.textAlign = 'center'; c.fillText('Nothing recorded yet. Press Run.', W / 2, H / 2); return; }
    c.textAlign = 'right'; c.fillText(`${fmt(frames[0].t * 1e3, 2)} ms`, m.l - 8, m.t + 6); c.fillText(`${fmt(frames[n - 1].t * 1e3, 2)} ms`, m.l - 8, H - m.b - 6);
    let top = 0; for (const f of frames) for (const v of f.lines) if (v > top) top = v;
    const sc = makeScale([top], 'log'), lut = LUTS.amber;
    frames.forEach((f, r) => { if (f.lines.length === L.length) L.forEach((l, i) => { c.fillStyle = lutCSS(lut, sc.norm(f.lines[i])); c.fillRect(X(l[0]) - 2, m.t + r * rowH, 4, Math.ceil(rowH)); }); });
    pickedLines().forEach((i, s) => { c.fillStyle = getComputedStyle(cv).getPropertyValue(`--t${s + 1}`); c.fillRect(X(L[i][0]) - 3, m.t - 7, 6, 4); });
    if (replay !== null) { c.strokeStyle = '#ff4f00'; c.beginPath(); const y = m.t + (replay + .5) * rowH; c.moveTo(m.l, y); c.lineTo(W - m.r, y); c.stroke(); }
  }};
}});

// ---------------------------------------------------------------- status strip, banner, recording bar
let extraChips = () => '';
function drawStatus() {
  if (!S) { $('readouts').innerHTML = '<span class="readout">Starting the solver…<b>compiled to WebAssembly, runs in your browser</b></span>'; return; }
  const src = shown(), items = [
    ['Plasma time', `${fmt(src.t * 1e3)} ms`], ['Steps', String(S.steps)], ['Speed', stepMs ? `${fmt(stepMs, 2)} ms/step` : '–'],
    ['Plate current', `${fmt(src.current)} A`], ['Ion dose on plate', `${fmt(src.dose)} /cm²`], ['Peak electron density', `${fmt(src.peak)} m⁻³`]];
  if (cl2Of(src.applied)) items.push(['Light at 308 nm', `${fmt((src.uv || 0) * 1e3)} mW`]);
  let h = items.map(([k, v]) => `<span class="readout">${k}<b>${v}</b></span>`).join('');
  if (replay !== null) h += `<span class="chip replay">Replaying a recorded snapshot</span>`;
  if (src.limited) h += `<span class="chip">Field ionization capped in ${src.limited} cells (grid too coarse there)</span>`;
  $('readouts').innerHTML = h + extraChips();
  for (const k of SCHEDULABLE.concat(COMPUTED)) syncControl(k);
  const n = frames.length;
  $('scrub').max = Math.max(0, n - 1); $('scrub').disabled = n < 2; if (replay === null) $('scrub').value = Math.max(0, n - 1);
  $('scrubOut').textContent = n ? (replay !== null ? `snapshot ${replay + 1} of ${n}, t = ${fmt(frames[replay].t * 1e3)} ms` : `${n} snapshots, live`) : 'nothing recorded yet';
  $('live').disabled = replay === null;
  if ($('secCfg').open) $('cfg').textContent = makeConfig(src.applied);
}
function showBanner() {
  const b = $('banner');
  if (!failed) { b.hidden = true; return; }
  b.hidden = false;
  b.textContent = failed === 'runaway'
    ? 'Ionization ran away. This model holds the electron temperature fixed, so nothing slows ionization once it outruns the losses. Lower the electron temperature or the pressure, then press Reset plasma.'
    : `The solver stopped: ${failed}. Try a smaller time step or a lower voltage, then press Reset plasma.`;
}
function syncButtons() {
  $('run').textContent = running ? 'Pause' : 'Run';
  $('step').disabled = running || !!failed; $('run').disabled = !!failed; $('runWin').disabled = !!failed;
}

// ---------------------------------------------------------------- settings
const pFrom = x => 10 * Math.pow(200, x / 100), pTo = p => 100 * Math.log(p / 10) / Math.log(200);
const sFrom = x => 1e18 * Math.pow(1e4, x / 100), sTo = s => 100 * Math.log(s / 1e18) / Math.log(1e4);
const SLIDERS = {
  V:      {from: x => +x, to: v => v, show: v => `${v > 0 ? '+' : ''}${fmt(v)} V`},
  p:      {from: pFrom, to: pTo, show: p => `${fmt(p)} Pa (${fmt(p / 133.322)} Torr)`},
  Te:     {from: x => +x, to: v => v, show: v => `${fmt(v)} eV`},
  S0:     {from: sFrom, to: sTo, show: v => `${fmt(v, 2)} /(m³ s)`},
  reach:  {from: x => x / 1e3, to: v => v * 1e3, show: v => `${fmt(v * 1e3)} mm`},
  window: {from: x => x / 100, to: v => v * 100, show: v => `${fmt(v * 100, 3)} %`},
  thick:  {from: x => 10e-9 * Math.pow(500, x / 100), to: v => 100 * Math.log(v / 10e-9) / Math.log(500), show: v => v < 1e-6 ? `${fmt(v * 1e9)} nm` : `${fmt(v * 1e6)} µm`},
  energy: {from: x => +x, to: v => v, show: v => `${fmt(v)} keV`},
  spot:   {from: x => x / 1e3, to: v => v * 1e3, show: v => `${fmt(v * 1e3)} mm`},
  cl2:    {from: x => 0.1 * (x / 100) * (x / 100), to: v => 100 * Math.sqrt(v / 0.1), show: v => v > 0 ? `${fmt(v * 100, 2)} % (Xe : Cl₂ = ${fmt((1 - v) / v, 2)} : 1)` : 'none'},
  ptube:  {from: x => 1e-8 * Math.pow(10, x / 10), to: v => 10 * Math.log10(v / 1e-8), show: v => `${fmt(v, 2)} mbar (${fmt(v * 100, 2)} Pa)`},
};
const COMPUTED = ['reach', 'window'];   // worked out from the membrane unless it is 'custom'
const NOTES = {};
function syncControl(k) {
  const worked = COMPUTED.includes(k) && state.params.membrane !== 'custom';
  const el = $(k), sched = CONTROLS[k] && state.schedule[k].on, v = worked ? withMembrane(S ? S.applied : state.params)[k] : sched && S ? S.applied[k] : state.params[k];
  el.disabled = !!sched || worked; if (document.activeElement !== el) el.value = SLIDERS[k].to(v); $(k + 'Out').textContent = SLIDERS[k].show(v);
  const note = $(k + 'Note');
  if (note) { if (!(k in NOTES)) NOTES[k] = note.textContent; note.textContent = sched ? 'Following the schedule (see Schedule and run window).' : worked ? 'Worked out from the membrane, the beam energy and the gas.' : NOTES[k]; note.classList.toggle('sched', !!sched || worked); }
}
const fmtPlain = v => { const x = +(+v).toPrecision(6); return Math.abs(x) >= 1e6 ? x.toExponential().replace('e+', 'e') : String(x); };
function syncMix() {
  const P = state.params, xe = P.gas === 'Xe', ex = excimerOf(P), el = $('cl2');
  el.disabled = !xe; if (!xe) { $('cl2Out').textContent = 'xenon only'; }
  $('gasOut').textContent = `${GASES[P.gas].name}${ex.x ? ' with Cl₂' : ''}, ionizes at ${GASES[P.gas].Eiz} eV`;
  $('cl2Info').textContent = !xe ? 'Pick Xe to add chlorine. With chlorine, xenon metastables make XeCl*, which gives off light at 308 nm.'
    : !ex.x ? 'No chlorine: no 308 nm light. Slide up for a Xe/Cl₂ mix.'
    : `A xenon metastable now lasts about ${fmt(1e6 / ex.nuH, 2)} µs before it meets Cl₂ and makes XeCl*; ${fmt(100 * ex.yieldR, 3)} % of those give off a 308 nm photon. Chlorine also catches electrons (one lasts about ${fmt(1e6 / ex.nuA, 2)} µs), which thins the plasma and makes Cl⁻ ions. Adding or removing chlorine restarts the plasma.`;
}
function syncTube() {
  const P = state.params, tb = tubeOf(P), far = tb.mfp > 1e4 ? 'far longer than the tube' : tb.mfp >= 1 ? `${fmt(tb.mfp, 2)} m` : `${fmt(tb.mfp * 1e3, 2)} mm`;
  $('ptubeInfo').textContent = `${tb.share === 1 ? 'No measurable loss' : fmt(100 * tb.share, 3) + ' % of the beam arrives'} over the ${fmt(tb.L * 1e3)} mm to the membrane (mean free path ${far}). The membrane holds ${fmt(Math.abs(tb.dp), 3)} Pa ${tb.dp >= 0 ? 'pushing into the tube' : 'pushing into the box'}.${tb.mbar > 1e-4 ? ' Electron sources generally need a better vacuum than this: check the limit of yours.' : ''}`;
  $('ptubeInfo').classList.toggle('sched', tb.share < 1);
}
function syncAll() {
  for (const k of Object.keys(SLIDERS)) syncControl(k);
  const P = state.params, g = GASES[P.gas];
  document.querySelectorAll('input[name="gas"]').forEach(r => { r.checked = r.value === P.gas; });
  $('gasOut').textContent = `${g.name}${cl2Of(P) ? ' with Cl₂' : ''}, ionizes at ${g.Eiz} eV`;
  const mem = P.membrane, film = MEMBRANES[mem];
  $('membrane').value = mem; $('thickCtl').hidden = !film; syncTube(); syncMix();
  $('membraneNote').textContent = mem === 'custom' ? 'By hand: set the reach and the transmission yourself with the two sliders below.'
    : mem === 'none' ? 'Open aperture: everything gets through, and the reach is the range of the beam in the gas.'
    : `${film.name}: transmission and reach follow from its thickness and the beam energy (closed-form estimate, stand-in numbers).`;
  $('townsend').checked = P.townsend; $('geometry').value = P.geometry; $('grid').value = String(P.grid); for (const o of $('dt').options) o.selected = +o.value === P.dt;
  $('w0').value = fmtPlain(state.win.t0 * 1e3); $('w1').value = fmtPlain(state.win.t1 * 1e3);
  syncSchedule(); syncDrawer();
}
function syncDrawer() {
  $('work').classList.toggle('closed', !state.drawer);
  $('drawerBtn').textContent = state.drawer ? 'Hide settings' : 'Settings'; $('drawerBtn').setAttribute('aria-expanded', String(!!state.drawer));
  invalidate(true);
}
let debounce = 0;
function changed(restart) {
  if (restart) { clearRecording(); dose = 0; lastT = null; failed = ''; }
  clearTimeout(debounce);
  debounce = setTimeout(() => { pushSetup(!restart); if (!running && !winActive) setRunning(true); else pauseAt = (S ? S.time : 0) + SETTLE; }, restart ? 0 : 140);
}
function buildSchedule() {
  $('schedRows').innerHTML = SCHEDULABLE.map(k => `<div class="srow" data-k="${k}">
    <label class="check name"><input type="checkbox" id="s${k}_on"><span>${CONTROLS[k].label} <span class="small">(${CONTROLS[k].unit})</span></span></label>
    <label class="f">Shape<select id="s${k}_shape">${Object.keys(SHAPES).map(s => `<option value="${s}">${s[0].toUpperCase() + s.slice(1)}</option>`).join('')}</select></label>
    <label class="check"><input type="checkbox" id="s${k}_rep"><span>Repeat</span></label>
    <label class="f">Start value<input type="text" inputmode="decimal" id="s${k}_a"></label>
    <label class="f">End value<input type="text" inputmode="decimal" id="s${k}_b"></label>
    <label class="f">Start time (ms)<input type="text" inputmode="decimal" id="s${k}_t0"></label>
    <label class="f">Duration (ms)<input type="text" inputmode="decimal" id="s${k}_T"></label></div>`).join('');
  $('schedRows').addEventListener('change', readSchedule);
}
function syncSchedule() {
  for (const k of SCHEDULABLE) {
    const r = state.schedule[k];
    $(`s${k}_on`).checked = r.on; $(`s${k}_shape`).value = r.shape; $(`s${k}_a`).value = fmtPlain(r.a); $(`s${k}_b`).value = fmtPlain(r.b);
    $(`s${k}_t0`).value = fmtPlain(r.t0 * 1e3); $(`s${k}_T`).value = fmtPlain(r.T * 1e3); $(`s${k}_rep`).checked = r.repeat;
    $(`s${k}_shape`).title = SHAPES[r.shape];
    document.querySelector(`.srow[data-k="${k}"]`).classList.toggle('on', r.on);
  }
}
function readSchedule() {
  let ok = true;
  const num = (id, lo, hi) => { const el = $(id), v = Number(el.value.replace('−', '-')), good = el.value.trim() !== '' && isFinite(v) && v >= lo && v <= hi; el.setAttribute('aria-invalid', String(!good)); if (!good) ok = false; return v; };
  const next = {};
  for (const k of SCHEDULABLE) {
    const C = CONTROLS[k];
    next[k] = {on: $(`s${k}_on`).checked, shape: $(`s${k}_shape`).value, a: num(`s${k}_a`, C.min, C.max), b: num(`s${k}_b`, C.min, C.max),
               t0: num(`s${k}_t0`, 0, 1e6) / 1e3, T: num(`s${k}_T`, 1e-6, 1e6) / 1e3, repeat: $(`s${k}_rep`).checked};
  }
  if (!ok) return;                       // a field is out of range (outlined red): keep the last good schedule
  state.schedule = next; syncSchedule(); pushSetup(true); invalidate(true);
}
// Start a recorded run from t0 to t1 (seconds of plasma time). Used by the run window and by other files.
function runWindow(t0, t1) {
  state.win = {t0, t1}; clearRecording(); if (!(S && S.time <= t0 + state.params.dt / 2)) dose = 0;
  running = true; winActive = true; pauseAt = Infinity; failed = ''; syncButtons(); showBanner();
  sim.send({type: 'window', t0, t1, every: Math.max(1, Math.ceil((t1 - t0) / state.params.dt / 300))});
}
// Add a folding section to the settings panel. Returns its body element.
function addSection(id, title, html) {
  const d = document.createElement('details'); d.id = id; d.innerHTML = `<summary>${title}</summary><div class="body">${html}</div>`;
  $('drawer').insertBefore(d, $('secCfg'));
  return d.querySelector('.body');
}

function wire() {
  for (const k of Object.keys(SLIDERS)) $(k).addEventListener('input', e => { state.params[k] = SLIDERS[k].from(+e.target.value); syncControl(k); COMPUTED.forEach(syncControl); syncTube(); syncMix(); changed(false); });
  $('membrane').innerHTML = `<option value="custom">By hand (reach and transmission sliders)</option><option value="none">None (open aperture)</option>` + Object.keys(MEMBRANES).map(k => `<option value="${k}">${MEMBRANES[k].name}</option>`).join('');
  $('membrane').addEventListener('change', e => { state.params.membrane = e.target.value; syncAll(); changed(false); });
  document.querySelectorAll('input[name="gas"]').forEach(r => r.addEventListener('change', () => { state.params.gas = r.value; state.sel = []; syncAll(); changed(true); }));
  $('townsend').addEventListener('change', e => { state.params.townsend = e.target.checked; changed(false); });
  $('geometry').addEventListener('change', e => { state.params.geometry = e.target.value; changed(false); });
  $('dt').addEventListener('change', e => { state.params.dt = +e.target.value; changed(false); });
  $('grid').addEventListener('change', e => {
    const n = +e.target.value, old = state.params.grid;
    if (state.probe) state.probe = state.probe.map(v => Math.min(n - 1, Math.max(0, Math.round((v + .5) / old * n - .5))));
    state.params.grid = n; changed(true);
  });
  $('standin').addEventListener('click', () => { state.params = Object.assign({}, DEFAULTS); state.schedule = emptySchedule(); state.probe = null; syncAll(); changed(true); });
  $('run').addEventListener('click', () => setRunning(!running));
  $('step').addEventListener('click', () => { replay = null; sim.send({type: 'step'}); });
  $('reset').addEventListener('click', () => { clearRecording(); dose = 0; lastT = null; failed = ''; winActive = false; pushSetup(false); showBanner(); syncButtons(); });
  $('drawerBtn').addEventListener('click', () => { state.drawer = !state.drawer; syncDrawer(); });
  for (const p of [0, 1]) $('pick' + p).addEventListener('change', e => choose(p, e.target.value));
  $('scrub').addEventListener('input', e => { if (frames.length < 2) return; if (running) setRunning(false); replay = +e.target.value; invalidate(true); });
  $('live').addEventListener('click', () => { replay = null; invalidate(true); });
  $('clearRec').addEventListener('click', () => { clearRecording(); invalidate(true); });
  $('runWin').addEventListener('click', () => {
    const t0 = Number($('w0').value) / 1e3, t1 = Number($('w1').value) / 1e3, good = isFinite(t0) && isFinite(t1) && t0 >= 0 && t1 > t0;
    $('w0').setAttribute('aria-invalid', String(!good)); $('w1').setAttribute('aria-invalid', String(!good));
    if (!good) { $('winNote').textContent = 'Give two times in milliseconds, with t₁ after t₀.'; return; }
    runWindow(t0, t1);
  });
  $('secCfg').addEventListener('toggle', () => invalidate(true));
  $('copyCfg').addEventListener('click', () => {
    const text = makeConfig(shown().applied);
    (navigator.clipboard ? navigator.clipboard.writeText(text) : Promise.reject()).then(() => { $('copyNote').textContent = 'Copied.'; }, () => { $('copyNote').textContent = 'Copying is blocked here. Select the text below and copy it by hand.'; });
  });
  window.addEventListener('resize', () => invalidate(true));
}

// ---------------------------------------------------------------- start
const hot = window.claude && window.claude.hot;
const bootHooks = [];
function boot(saved) {
  if (saved && saved.params) {
    for (const k of Object.keys(saved)) if (k !== 'params' && k !== 'schedule') state[k] = saved[k];
    Object.assign(state.params, saved.params);
    if (saved.schedule) for (const k of SCHEDULABLE) Object.assign(state.schedule[k], saved.schedule[k]);
    if (!GASES[state.params.gas]) state.params.gas = 'Ar';
  }
  buildSchedule(); wire(); bootHooks.forEach(f => f());
  fillPickers(); mount(0); mount(1); syncAll(); syncButtons(); drawStatus();
  if (hot && hot.snapshot) hot.snapshot(() => JSON.parse(JSON.stringify(state)));
  startSim(); pushSetup(false); setRunning(true);
}
window.App = {
  state, FIELDS, PHYS, GRAPHS, addGraph, chartGraph, addSection, runWindow, on(name, f) { (listeners[name] = listeners[name] || []).push(f); }, onBoot(f) { bootHooks.push(f); },
  get S() { return S; }, get cur() { return cur; }, get frames() { return frames; }, get running() { return running; }, get replay() { return replay; }, get dose() { return dose; },
  set chips(f) { extraChips = f; },
  shown, probeNumbers, lineIntensities, invalidate, choose, setRunning, pushSetup, changed, syncAll, openSim, ctxOf, none, tOf, tDom, tCursor,
};
// Other files register their graphs before this runs (they are loaded after app.js, so wait for the page).
window.addEventListener('DOMContentLoaded', () => { if (hot && hot.ready) hot.ready(boot); else boot((hot && hot.data) || {}); });
