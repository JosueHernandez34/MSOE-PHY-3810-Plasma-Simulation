// app.js -- the page's controller: owns the control values, talks to the solver worker,
// records snapshots, and draws the 3D / 2D / 1D views, the probe panel and the recording.
// Needs gases.js, model.js, charts.js, view3d.js. Other tabs hook in through window.App.
'use strict';
const $ = id => document.getElementById(id);
const PHYS = {e: 1.602176634e-19, me: 9.1093837e-31, eps0: 8.8541878128e-12, kB: 1.380649e-23, amu: 1.66053907e-27};
const FIELD_KEYS = ['ne', 'ni', 'nm', 'phi', 'E', 'nu', 'beam'];
const FIELDS = {
  ne:  {label: 'Electron density',   unit: 'm⁻³',     kind: 'log', lut: 'blue'},
  ni:  {label: 'Ion density',        unit: 'm⁻³',     kind: 'log', lut: 'orange'},
  nm:  {label: 'Metastable density', unit: 'm⁻³',     kind: 'log', lut: 'aqua'},
  phi: {label: 'Potential',          unit: 'V',       kind: 'div', lut: 'diverging'},
  E:   {label: 'Electric field',     unit: 'V/m',     kind: 'log', lut: 'violet'},
  rho: {label: 'Net charge, ions minus electrons', unit: 'm⁻³', kind: 'div', lut: 'diverging'},
  src: {label: 'Ionization rate',    unit: 'm⁻³ s⁻¹', kind: 'log', lut: 'amber'},
};
const AXN = ['x', 'y', 'z'], SLICE_AXES = [[1, 2], [0, 2], [0, 1]];     // slice normal -> (across, up) axes
const CAP = 400;                       // snapshots kept in the recording
const SETTLE = 5e-3;                   // plasma time after which a plain run pauses by itself, s
const PLATE = 1;                       // side number of the powered plate (x max)
const PLATE_CM2 = (BOX_M * 100) ** 2;

const state = {
  params: Object.assign({}, DEFAULTS), schedule: emptySchedule(),
  view: '3d', field: 'ne', look: 'volume', opacity: 0.6, level: 0.5,
  probe: null, normal: 2, axis: 1, tab: 'probe', win: {t0: 0, t1: 2e-3}, sel: [],
};
let sim = null, seq = 0, S = null, cur = null, running = false, failed = '', winActive = false, pauseAt = Infinity;
let frames = [], replay = null, dose = 0, lastT = null, stepMs = 0;
let view3 = null, geo2 = null;
const listeners = {};
const emit = (name, arg) => (listeners[name] || []).forEach(f => f(arg));

// ---------------------------------------------------------------- physics for the read-outs
const ctxOf = P => ({gas: P.gas, Te: P.Te, ngas: P.p / (PHYS.kB * 300)});
// A field as an array, from a set of the solver's arrays (whole box, a slice or a line).
function fieldArray(set, key, ctx) {
  if (key === 'rho') { const o = new Float32Array(set.ne.length); for (let i = 0; i < o.length; i++) o[i] = set.ni[i] - set.ne[i]; return o; }
  if (key === 'src') {             // pairs made per m³ per second: source + field ionization + the two electron-impact routes
    const R = rateSet(ctx.gas), kiz = rateAt(R[0], ctx.Te), kst = rateAt(R[2], ctx.Te), o = new Float32Array(set.ne.length);
    for (let i = 0; i < o.length; i++) o[i] = set.beam[i] + set.ne[i] * (set.nu[i] + kiz * ctx.ngas + kst * set.nm[i]);
    return o;
  }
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
function startSim() {
  const inline = why => {                       // no worker: run the solver on the page's own thread
    console.warn('solver worker unavailable, running on the page thread:', why);
    const load = src => new Promise((res, rej) => { const s = document.createElement('script'); s.src = src; s.onload = res; s.onerror = () => rej(new Error('could not load ' + src)); document.head.appendChild(s); });
    load('plasma3d-wasm.js').then(() => load('sim-worker.js')).then(() => {
      const local = makeSim(m => setTimeout(() => onMessage(m), 0), 14);
      sim = {send: m => local.handle(m).catch(e => fatal(e.message))};
      pushSetup(false); if (running) sim.send({type: 'run', on: true});
    }).catch(e => fatal(e.message));
  };
  let w, alive = false, gaveUp = false;
  try { w = new Worker('sim-worker.js'); } catch (e) { inline(e.message); return; }
  const fallback = why => { if (alive || gaveUp) return; gaveUp = true; try { w.terminate(); } catch (e) {} inline(why); };
  w.onmessage = e => { alive = true; if (!gaveUp) onMessage(e.data); };
  w.onerror = e => { if (!alive) fallback(e.message || 'worker error'); else fatal(e.message || 'the solver worker stopped'); };
  setTimeout(() => fallback('no answer from the worker'), 10000);
  sim = {send: m => w.postMessage(m)};
}
function fatal(msg) { $('notice').hidden = false; $('notice').innerHTML = `<b>The solver could not start in this browser.</b><span>${msg}</span>`; }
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
  $('notice').hidden = true;
  showBanner(); invalidate();
  emit('state', m);
}

// Everything the 2D view, the 1D view, the probe panel and the recording need from one snapshot.
function extract(m) {
  const n = m.dims[0], [pi, pj, pk] = state.probe, nrm = state.normal, P = m.applied;
  const set = {ne: m.n[0], ni: m.n[1], nm: m.n[2], phi: m.phi, E: m.E, nu: m.nu, beam: m.beam};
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
  return fr;
}
const shown = () => (replay !== null && frames[replay]) ? frames[replay] : cur;
function clearRecording() { frames = []; replay = null; }
function setProbe(p) {
  if (!S) return;
  const n = S.dims[0];
  state.probe = p.map(v => Math.min(n - 1, Math.max(0, Math.round(v))));
  cur = extract(S); invalidate(); save();
}

// ---------------------------------------------------------------- drawing: scheduling
let needView = false, needPanels = false, lastPanels = 0, raf = 0;
function invalidate(viewToo, panelsToo) {
  needView = needView || viewToo !== false; needPanels = needPanels || panelsToo !== false;
  if (!raf) raf = requestAnimationFrame(frame);
}
function frame(ts) {
  raf = 0;
  if (needView) { needView = false; drawView(); drawStatus(); }
  if (needPanels) {
    if (ts - lastPanels > 220) { needPanels = false; lastPanels = ts; drawPanels(); }
    else raf = requestAnimationFrame(frame);
  }
}
function drawView() {
  if (!S || !cur) return;
  if (state.view === '3d') draw3D(); else if (state.view === '2d') draw2D(); else draw1D();
}

// ---------------------------------------------------------------- 3D
function lineGroups() {
  const P = S.applied, n = S.dims[0], g = [];
  const box = [];
  for (const a of [0, 1]) for (const b of [0, 1]) { box.push(0, a, b, 1, a, b, a, 0, b, a, 1, b, a, b, 0, a, b, 1); }
  g.push({pts: box, color: [1, 1, 1, 0.28]});
  const rect = (x, d) => [x, d, d, x, 1 - d, d, x, 1 - d, d, x, 1 - d, 1 - d, x, 1 - d, 1 - d, x, d, 1 - d, x, d, 1 - d, x, d, d];
  g.push({pts: rect(1, 0.03).concat(rect(1, 0.07)), color: Math.abs(P.V) > 0 ? [1, 0.31, 0, 0.95] : [1, 1, 1, 0.5]});
  if (P.geometry === 'plates') g.push({pts: rect(0, 0.03), color: [1, 1, 1, 0.5]});
  const ring = [], r = 2 * BEAM.sigma / BOX_M;
  for (let i = 0; i < 40; i++) { const a0 = i / 40 * 2 * Math.PI, a1 = (i + 1) / 40 * 2 * Math.PI; ring.push(.5 + r * Math.cos(a0), 0, .5 + r * Math.sin(a0), .5 + r * Math.cos(a1), 0, .5 + r * Math.sin(a1)); }
  ring.push(.5, 0, .5, .5, Math.min(1, P.reach / BOX_M), .5);
  g.push({pts: ring, color: [1, 1, 1, 0.55]});
  const c = state.probe.map(v => (v + .5) / n), d = 0.035;
  g.push({pts: [0, c[1], c[2], 1, c[1], c[2], c[0], 0, c[2], c[0], 1, c[2], c[0], c[1], 0, c[0], c[1], 1], color: [1, 1, 1, 0.16]});
  g.push({pts: [c[0] - d, c[1], c[2], c[0] + d, c[1], c[2], c[0], c[1] - d, c[2], c[0], c[1] + d, c[2], c[0], c[1], c[2] - d, c[0], c[1], c[2] + d], color: [1, 1, 1, 1]});
  return g;
}
let field3 = null;                         // the array on screen in 3D, kept for picking
function draw3D() {
  if (!view3) return;
  const F = FIELDS[state.field], P = S.applied, n = S.dims[0];
  const set = {ne: S.n[0], ni: S.n[1], nm: S.n[2], phi: S.phi, E: S.E, nu: S.nu, beam: S.beam};
  const arr = fieldArray(set, state.field, ctxOf(P)), sc = makeScale(arr, F.kind), u8 = new Uint8Array(arr.length);
  for (let i = 0; i < arr.length; i++) u8[i] = Math.round(255 * Math.min(1, Math.max(0, sc.norm(arr[i]))));
  field3 = {arr, sc, n, div: F.kind === 'div'};
  view3.setField(u8, n); view3.setLUT(LUTS[F.lut]);
  view3.setLook({mode: state.look === 'surface' ? 1 : 0, div: F.kind === 'div' ? 1 : 0, opacity: state.opacity * 1.6, level: state.level});
  view3.setLines(lineGroups());
  view3.request();
  colourbar(F, sc);
}
function colourbar(F, sc) {
  const lut = LUTS[F.lut], stops = []; for (let i = 0; i <= 8; i++) stops.push(lutCSS(lut, i / 8));
  $('cbarGrad').style.background = `linear-gradient(to right, ${stops.join(',')})`;
  $('cbarName').textContent = `${F.label} (${F.unit})${F.kind === 'log' ? ', log scale' : ''}`;
  $('cbarLo').textContent = fmt(sc.lo, 2); $('cbarHi').textContent = fmt(sc.hi, 2);
}
function placeLabels() {
  if (!view3 || !S || state.view !== '3d') return;
  const P = S.applied, n = S.dims[0], c = state.probe.map(v => (v + .5) / n);
  const items = [['x', [1.07, 0, 0]], ['y', [0, 1.07, 0]], ['z', [0, 0, 1.07]],
                 [`plate ${P.V > 0 ? '+' : ''}${fmt(P.V)} V`, [1, 1.06, .5], Math.abs(P.V) > 0 ? 'hot' : ''], ['source', [.5, -0.07, .5]], ['probe', [c[0], c[1] + 0.07, c[2]], 'pr']];
  if (P.geometry === 'plates') items.push(['plate 0 V', [0, 1.06, .5]]);
  $('labels').innerHTML = items.map(([t, p, cls]) => { const q = view3.project(p); return q ? `<span class="${cls || ''}" style="left:${q[0].toFixed(1)}px;top:${q[1].toFixed(1)}px">${t}</span>` : ''; }).join('');
}
function pick(ray) {                        // move the probe to the brightest point under the pointer
  if (!field3) return;
  const {arr, sc, n, div} = field3; let best = 0.03, hit = null;
  for (let i = 0; i < 400; i++) {
    const t = 0.5 + i * 0.012, p = [ray.ro[0] + ray.rd[0] * t, ray.ro[1] + ray.rd[1] * t, ray.ro[2] + ray.rd[2] * t];
    if (p.some(v => v < 0 || v >= 1)) continue;
    const q = p.map(v => Math.floor(v * n)), v = sc.norm(arr[(q[2] * n + q[1]) * n + q[0]]), w = div ? Math.abs(v - .5) * 2 : v;
    if (w > best) { best = w; hit = q; }
  }
  if (hit) setProbe(hit);
}

// ---------------------------------------------------------------- 2D
function draw2D() {
  const src = shown(), F = FIELDS[state.field], n = src.n, [ah, av] = SLICE_AXES[src.normal];
  const data = fieldArray(src.slice, state.field, ctxOf(src.applied)), sc = makeScale(data, F.kind);
  geo2 = drawSlice($('c2'), {data, nh: n, nv: n, hName: AXN[ah], vName: AXN[av], L: BOX_M}, {scale: sc, lut: LUTS[F.lut], cross: [src.probe[ah], src.probe[av]]});
  geo2.data = data; geo2.src = src;
  $('sliceIdx').max = n - 1; $('sliceIdx').value = state.probe[state.normal];
  $('sliceOut').textContent = `${AXN[state.normal]} = ${fmt((state.probe[state.normal] + .5) / n * BOX_M * 1e3)} mm`;
}
function cell2(e) {
  if (!geo2) return null;
  const r = $('c2').getBoundingClientRect(), x = e.clientX - r.left - geo2.x0, y = e.clientY - r.top - geo2.y0, n = geo2.src.n;
  if (x < 0 || y < 0 || x >= geo2.side || y >= geo2.side) return null;
  return [Math.floor(x / geo2.side * n), n - 1 - Math.floor(y / geo2.side * n), e.clientX - r.left, e.clientY - r.top];
}

// ---------------------------------------------------------------- 1D
const charts = {};
function draw1D() {
  const src = shown(), ax = state.axis, n = src.n, L = src.line[ax];
  const x = Array.from({length: n}, (_, i) => (i + .5) / n * BOX_M * 1e3), cursor = (src.probe[ax] + .5) / n * BOX_M * 1e3;
  const dom = [0, BOX_M * 1e3], g = src.applied.gas;
  charts.a.update({xDomain: dom, cursor, series: [
    {name: 'electrons', color: 'var(--s1)', x, y: L.ne}, {name: `${g}⁺ ions`, short: 'ions', color: 'var(--s2)', x, y: L.ni}, {name: `${g}* metastables`, short: 'metastables', color: 'var(--s3)', x, y: L.nm}]});
  charts.b.update({xDomain: dom, cursor, series: [{name: 'potential', color: 'var(--ink)', x, y: L.phi}]});
  charts.c.update({xDomain: dom, cursor, series: [{name: 'field', color: 'var(--ink)', x, y: L.E}]});
  $('tab1').innerHTML = `<tr><th>${AXN[ax]} (mm)</th><th>electrons (m⁻³)</th><th>ions (m⁻³)</th><th>metastables (m⁻³)</th><th>potential (V)</th><th>field (V/m)</th></tr>` +
    x.map((v, i) => `<tr><td>${fmt(v)}</td><td>${fmt(L.ne[i])}</td><td>${fmt(L.ni[i])}</td><td>${fmt(L.nm[i])}</td><td>${fmt(L.phi[i])}</td><td>${fmt(L.E[i])}</td></tr>`).join('');
}

// ---------------------------------------------------------------- status strip
function drawStatus() {
  if (!S) return;
  const src = shown(), items = [
    ['Plasma time', `${fmt(src.t * 1e3)} ms`], ['Steps', String(S.steps)], ['Speed', stepMs ? `${fmt(stepMs, 2)} ms/step` : '–'],
    ['Plate current', `${fmt(src.current)} A`], ['Ion dose on plate', `${fmt(src.dose)} /cm²`], ['Peak electron density', `${fmt(src.peak)} m⁻³`]];
  let h = items.map(([k, v]) => `<span class="readout">${k}<b>${v}</b></span>`).join('');
  if (replay !== null) h += `<span class="chip replay">Replay of a recorded snapshot. The 3D view stays live.</span>`;
  if (src.limited) h += `<span class="chip">Field ionization capped in ${src.limited} cells: the grid is too coarse for the avalanche there</span>`;
  $('readouts').innerHTML = h;
  for (const k of SCHEDULABLE) syncControl(k);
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

// ---------------------------------------------------------------- probe panel
function sticksSVG(src) {
  const g = GASES[src.applied.gas], I = src.lines, top = Math.max(...I, 1e-300), W = 360, H = 164, m = {l: 12, r: 12, t: 16, b: 38};
  const lo = Math.min(350, Math.floor((Math.min(...g.lines.map(l => l[0])) - 20) / 50) * 50), hi = 1000, X = nm => m.l + (nm - lo) / (hi - lo) * (W - m.l - m.r);
  const order = I.map((v, i) => i).sort((a, b) => I[b] - I[a]), named = [];
  for (const i of state.sel.concat(order)) if (i < g.lines.length && named.length < 4 && named.every(j => Math.abs(g.lines[j][0] - g.lines[i][0]) > 34)) named.push(i);   // labels kept apart
  let h = `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}" stroke="var(--ink-2)"/>`;
  for (let nm = Math.ceil(lo / 100) * 100; nm <= hi; nm += 100) h += `<line x1="${X(nm)}" x2="${X(nm)}" y1="${H - m.b}" y2="${H - m.b + 4}" stroke="var(--ink-2)"/><text x="${X(nm)}" y="${H - m.b + 15}" text-anchor="middle">${nm}</text>`;
  h += `<text x="${W / 2}" y="${H - 4}" text-anchor="middle">wavelength (nm)</text>`;
  g.lines.forEach((l, i) => {
    const rel = I[i] / top, y = H - m.b - Math.max(2, rel * (H - m.t - m.b)), si = state.sel.indexOf(i);
    h += `<g class="stick" data-i="${i}"><line x1="${X(l[0])}" x2="${X(l[0])}" y1="${H - m.b}" y2="${y}" stroke="${wavelengthColor(l[0])}" stroke-width="3"/><rect x="${X(l[0]) - 6}" y="${m.t}" width="12" height="${H - m.t - m.b}" fill="transparent"/>` +
      (si >= 0 ? `<circle cx="${X(l[0])}" cy="${y - 5}" r="4" style="fill:var(--t${si + 1})"/>` : '') +
      `<title>${l[0]} nm, upper level ${l[1]} eV, relative brightness ${fmt(rel, 2)}</title></g>`;
    if (named.includes(i)) h += `<text x="${X(l[0])}" y="${Math.max(9, y - (si >= 0 ? 12 : 4))}" text-anchor="middle">${l[0].toFixed(0)}</text>`;
  });
  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Emission lines at the probe">${h}</svg>`;
}
function levelsSVG(P) {
  const g = GASES[P.gas], W = 360, H = 150, top = g.Eiz * 1.1, Y = E => H - 14 - E / top * (H - 28);
  const ups = g.lines.map(l => l[1]), u0 = Math.min(...ups), u1 = Math.max(...ups);
  const lev = (E, label, w) => `<line x1="96" x2="170" y1="${Y(E)}" y2="${Y(E)}" stroke="var(--ink)" stroke-width="${w || 1.5}"/><text x="178" y="${Y(E) + 4}">${label}</text>`;
  let h = lev(0, 'ground state', 2) + lev(g.Eex, `metastable, ${g.Eex} eV`) + lev(g.Eiz, `ion, ${g.Eiz} eV`, 2);
  h += `<rect x="96" y="${Y(u1)}" width="74" height="${Math.max(2, Y(u0) - Y(u1))}" fill="var(--ink-2)" opacity=".35"/><text x="178" y="${(Y(u0) + Y(u1)) / 2 + 4}">emitting levels, ${u0} to ${u1} eV</text>`;
  h += `<line x1="62" x2="62" y1="${Y(0)}" y2="${Y(P.Te)}" style="stroke:var(--s1)" stroke-width="5"/><text x="56" y="${Y(P.Te / 2) + 4}" text-anchor="end">Te ${fmt(P.Te)} eV</text>`;
  h += `<line x1="84" x2="84" y1="${Y(0)}" y2="${Y(top)}" stroke="var(--ink-2)"/><text x="80" y="${Y(top) + 8}" text-anchor="end">energy</text>`;
  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Energy levels of the atom">${h}</svg>`;
}
function drawProbe() {
  const src = shown(); if (!src) return;
  const P = src.applied, g = GASES[P.gas], a = src.at, k = probeNumbers(src), mm = v => fmt((v + .5) / src.n * BOX_M * 1e3);
  $('probeWhere').textContent = `Probe at x ${mm(src.probe[0])}, y ${mm(src.probe[1])}, z ${mm(src.probe[2])} mm, t = ${fmt(src.t * 1e3)} ms.`;
  const facts = [
    ['Electron density', `${fmt(a.ne)} m⁻³`], ['Ion density', `${fmt(a.ni)} m⁻³`], ['Metastable density', `${fmt(a.nm)} m⁻³`],
    ['Potential', `${fmt(a.phi)} V`], ['Electric field', `${fmt(a.E)} V/m`], ['Reduced field E/N', `${fmt(k.EN)} Td`],
    ['Gas density', `${fmt(src.ngas)} m⁻³`], ['Ionized share of the gas', fmt(a.ni / src.ngas)],
    ['Debye length', `${fmt(k.debye * 1e6)} µm`, `one cell is ${fmt(k.cell / k.debye, 2)} of them`], ['Plasma frequency', `${fmt(k.fpe)} Hz`],
    ['Electron free path', `${fmt(k.mfp * 1e3)} mm`, 'from the mobility'], ['Atom free path', `${fmt(k.atomMfp * 1e6)} µm`],
    ['Energy gained per free path', `${fmt(k.gain)} eV`, `electron temperature is ${fmt(P.Te)} eV`], ['Bohm speed', `${fmt(k.bohm)} m/s`]];
  $('facts').innerHTML = facts.map(([t, v, s]) => `<div><dt>${t}</dt><dd>${v}${s ? `<small>${s}</small>` : ''}</dd></div>`).join('');

  const Emax = g.Eiz * 1.25, xs = Array.from({length: 240}, (_, i) => 0.02 + i / 239 * (Emax - 0.02));
  const marks = [{x: g.Eex, label: `excite ${g.Eex} eV`}, {x: g.Eiz, label: `ionize ${g.Eiz} eV`, row: 1}];
  if (k.gain > 0.05 && k.gain < Emax) marks.push({x: k.gain, label: 'gain per free path at probe', color: 'var(--accent)', row: 2});
  charts.eedf.update({xDomain: [0, Emax], marks, series: [
    {name: 'Maxwellian (what the model assumes)', short: 'Maxwellian', color: 'var(--s1)', x: xs, y: xs.map(E => maxwell(E, P.Te))},
    {name: 'Druyvesteyn, same mean energy (comparison)', short: 'Druyvesteyn', color: 'var(--ink-2)', dash: '5 4', x: xs, y: xs.map(E => druy(E, P.Te))}]});
  const fm = E => tail(x => maxwell(x, P.Te), E, 60 * P.Te), fd = E => tail(x => druy(x, P.Te), E, 8 * druyA(P.Te));
  $('eedfNote').textContent = `Share of electrons able to excite: ${fmt(fm(g.Eex), 2)} (Maxwellian), ${fmt(fd(g.Eex), 2)} (Druyvesteyn). Able to ionize: ${fmt(fm(g.Eiz), 2)} and ${fmt(fd(g.Eiz), 2)}. The two shapes disagree by orders of magnitude in the tail, which is why the fixed Maxwellian is a limit of this model.`;

  const vs = Array.from({length: 260}, (_, i) => 10 * Math.pow(1e6, i / 259));
  const shape = (v, vp) => Math.pow(v / vp, 3) * Math.exp(-(v / vp) * (v / vp)) / (Math.pow(1.5, 1.5) * Math.exp(-1.5));
  const vpH = Math.sqrt(2 * PHYS.kB * 300 / k.M), vpE = Math.sqrt(2 * PHYS.e * P.Te / PHYS.me), de = k.mue * a.E, di = k.mui * a.E;
  charts.speed.update({xDomain: [10, 1e7], yDomain: [0, 1.08], marks: [
      {x: di, label: 'ion drift', color: 'var(--s2)'}, {x: de, label: 'electron drift', color: 'var(--s1)', row: 1}, {x: k.bohm, label: 'Bohm speed', row: 2}],
    series: [{name: `${g.name.toLowerCase()} atoms and ions, 300 K`, short: 'atoms, ions', color: 'var(--s2)', x: vs, y: vs.map(v => shape(v, vpH))},
             {name: `electrons, ${fmt(P.Te)} eV`, short: 'electrons', color: 'var(--s1)', x: vs, y: vs.map(v => shape(v, vpE))}]});
  $('speedNote').textContent = `At the probe the field adds a drift of ${fmt(di)} m/s to the ions (thermal ${fmt(k.vth)} m/s) and ${fmt(de)} m/s to the electrons (thermal ${fmt(k.ve)} m/s). Ions leave through a sheath at the Bohm speed, ${fmt(k.bohm)} m/s.`;

  $('levels').innerHTML = levelsSVG(P); $('sticks').innerHTML = sticksSVG(src);
  $('levelNote').textContent = `Metastable share of the gas at the probe: ${fmt(a.nm / src.ngas, 2)} in the model, against ${fmt(g.gm * Math.exp(-g.Eex / P.Te), 2)} if the level were in Boltzmann balance with the electrons.`;
}

// ---------------------------------------------------------------- recording panel
const ctlCharts = {};
function drawRecording() {
  const n = frames.length, t = frames.map(f => f.t * 1e3), cursor = replay !== null && frames[replay] ? frames[replay].t * 1e3 : null;
  $('scrub').max = Math.max(0, n - 1); $('scrub').disabled = n < 2;
  if (replay === null) $('scrub').value = Math.max(0, n - 1);
  $('scrubOut').textContent = n ? (replay !== null ? `frame ${replay + 1} of ${n}, t = ${fmt(frames[replay].t * 1e3)} ms` : `${n} snapshots, live`) : 'nothing recorded yet';
  $('live').disabled = replay === null;
  const on = SCHEDULABLE.filter(k => state.schedule[k].on);
  $('ctlNote').textContent = on.length ? 'Dashed: what the schedule asks for. Solid: the value loaded in the solver, which moves in small steps.' : 'No control is scheduled, so every control stays where its slider is. Tick a row in the schedule above.';
  const dom = n > 1 ? [t[0], t[n - 1]] : [0, 1];
  for (const k of SCHEDULABLE) {
    ctlCharts[k].host.hidden = !state.schedule[k].on;
    if (!state.schedule[k].on) continue;
    const dense = Array.from({length: 300}, (_, i) => dom[0] + i / 299 * (dom[1] - dom[0]));
    ctlCharts[k].chart.update({xDomain: dom, cursor, series: [
      {name: 'schedule asks', color: 'var(--ink-2)', dash: '4 3', width: 1.5, x: dense, y: dense.map(v => Math.min(CONTROLS[k].max, Math.max(CONTROLS[k].min, schedValue(state.schedule[k], v / 1e3))))},
      {name: 'loaded in the solver', color: 'var(--ink)', x: t, y: frames.map(f => f.applied[k])}]});
  }
  const g = state.params.gas;
  charts.dens.update({xDomain: dom, cursor, series: [
    {name: 'electrons', color: 'var(--s1)', x: t, y: frames.map(f => f.at.ne)}, {name: `${g}⁺ ions`, short: 'ions', color: 'var(--s2)', x: t, y: frames.map(f => f.at.ni)},
    {name: `${g}* metastables`, short: 'metastables', color: 'var(--s3)', x: t, y: frames.map(f => f.at.nm)}]});
  charts.cur.update({xDomain: dom, cursor, series: [{name: 'plate current', color: 'var(--ink)', x: t, y: frames.map(f => f.current)}]});
  charts.dose.update({xDomain: dom, cursor, series: [{name: 'ion dose', color: 'var(--s2)', x: t, y: frames.map(f => f.dose)}]});
  const L = GASES[g].lines;
  if (!state.sel.length && cur) state.sel = cur.lines.map((v, i) => i).sort((a, b) => cur.lines[b] - cur.lines[a]).slice(0, 2);     // start with the two brightest lines
  charts.trace.update({xDomain: dom, cursor, series: state.sel.filter(i => i < L.length).map((i, s) => ({name: `${L[i][0]} nm`, color: `var(--t${s + 1})`, x: t, y: frames.map(f => f.lines[i])}))});
  drawMap();
}
let mapGeo = null;
function drawMap() {
  const cv = $('specmap'), dpr = Math.min(window.devicePixelRatio || 1, 2), W = cv.clientWidth, H = cv.clientHeight;
  if (!W) return;
  if (cv.width !== Math.round(W * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
  const c = cv.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, W, H);
  const L = GASES[state.params.gas].lines, m = {l: 60, r: 26, t: 8, b: 24}, lo = Math.min(350, Math.floor((Math.min(...L.map(l => l[0])) - 20) / 50) * 50), hi = 1000;
  const X = nm => m.l + (nm - lo) / (hi - lo) * (W - m.l - m.r), n = frames.length, rowH = (H - m.t - m.b) / Math.max(n, 1);
  mapGeo = {X, m, W, H, n, rowH, L};
  c.font = '11px Geist, system-ui, sans-serif'; c.fillStyle = '#a9adb6'; c.textBaseline = 'middle';
  for (let nm = Math.ceil(lo / 100) * 100; nm <= hi; nm += 100) { c.textAlign = 'center'; c.fillText(String(nm), X(nm), H - m.b + 10); }
  c.textAlign = 'left'; c.fillText('nm', 8, H - m.b + 10);
  if (!n) { c.textAlign = 'center'; c.fillText('Run the plasma to record a spectrum.', W / 2, H / 2); return; }
  c.fillText(`${fmt(frames[0].t * 1e3, 2)} ms`, m.l - 6, m.t + 6); c.fillText(`${fmt(frames[n - 1].t * 1e3, 2)} ms`, m.l - 6, H - m.b - 6);
  let top = 0; for (const f of frames) for (const v of f.lines) if (v > top) top = v;
  const sc = makeScale([top], 'log'), lut = LUTS.amber;
  frames.forEach((f, r) => { if (f.lines.length !== L.length) return; L.forEach((l, i) => { c.fillStyle = lutCSS(lut, sc.norm(f.lines[i])); c.fillRect(X(l[0]) - 2, m.t + r * rowH, 4, Math.ceil(rowH)); }); });
  state.sel.forEach((i, s) => { if (i < L.length) { c.fillStyle = getComputedStyle(document.documentElement).getPropertyValue(`--t${s + 1}`); c.fillRect(X(L[i][0]) - 3, m.t - 6, 6, 4); } });
  if (replay !== null) { c.strokeStyle = '#ff4f00'; c.beginPath(); const y = m.t + (replay + .5) * rowH; c.moveTo(m.l, y); c.lineTo(W - m.r, y); c.stroke(); }
}
function toggleLine(i) {
  const at = state.sel.indexOf(i);
  if (at >= 0) state.sel.splice(at, 1); else { state.sel.push(i); if (state.sel.length > 3) state.sel.shift(); }
  save(); invalidate(false, true);
}

function drawPanels() {
  if (!cur) return;
  if (state.tab === 'probe') drawProbe();
  else if (state.tab === 'record') drawRecording();
  else if (state.tab === 'notes') $('cfg').textContent = makeConfig(shown().applied);
  emit('panels', state.tab);
}

// ---------------------------------------------------------------- controls
const pFrom = x => 10 * Math.pow(200, x / 100), pTo = p => 100 * Math.log(p / 10) / Math.log(200);
const sFrom = x => 1e18 * Math.pow(1e4, x / 100), sTo = s => 100 * Math.log(s / 1e18) / Math.log(1e4);
const SLIDERS = {
  V:      {from: x => +x, to: v => v, show: v => `${v > 0 ? '+' : ''}${fmt(v)} V`},
  p:      {from: pFrom, to: pTo, show: p => `${fmt(p)} Pa (${fmt(p / 133.322)} Torr)`},
  Te:     {from: x => +x, to: v => v, show: v => `${fmt(v)} eV`},
  S0:     {from: sFrom, to: sTo, show: v => `${fmt(v, 2)} /(m³ s)`},
  reach:  {from: x => x / 1e3, to: v => v * 1e3, show: v => `${fmt(v * 1e3)} mm`},
  window: {from: x => x / 100, to: v => v * 100, show: v => `${fmt(v * 100)} %`},
};
const NOTES = {};
function syncControl(k) {
  const el = $(k), sched = CONTROLS[k] && state.schedule[k].on, v = sched && S ? S.applied[k] : state.params[k];
  el.disabled = !!sched; el.value = SLIDERS[k].to(v); $(k + 'Out').textContent = SLIDERS[k].show(v);
  const note = $(k + 'Note');
  if (note) { if (!(k in NOTES)) NOTES[k] = note.textContent; note.textContent = sched ? 'Following the schedule (see Schedule and recording).' : NOTES[k]; note.classList.toggle('sched', !!sched); }
}
function syncAll() {
  for (const k of Object.keys(SLIDERS)) syncControl(k);
  const P = state.params, g = GASES[P.gas];
  document.querySelectorAll('input[name="gas"]').forEach(r => { r.checked = r.value === P.gas; });
  $('gasOut').textContent = `${g.name}, ionizes at ${g.Eiz} eV`;
  $('townsend').checked = P.townsend; $('geometry').value = P.geometry; $('grid').value = String(P.grid); for (const o of $('dt').options) o.selected = +o.value === P.dt;
  document.querySelectorAll('input[name="view"]').forEach(r => { r.checked = r.value === state.view; });
  $('field').value = state.field; $('look').value = state.look; $('normal').value = state.normal; $('axis').value = state.axis;
  $('lookAmt').value = 100 * (state.look === 'surface' ? state.level : state.opacity); $('lookLabel').textContent = state.look === 'surface' ? 'Level' : 'Density';
  $('w0').value = fmtPlain(state.win.t0 * 1e3); $('w1').value = fmtPlain(state.win.t1 * 1e3);
  syncView(); syncTabs(); syncSchedule();
}
const fmtPlain = v => { const x = +(+v).toPrecision(6); return Math.abs(x) >= 1e6 ? x.toExponential().replace('e+', 'e') : String(x); };
let debounce = 0;
function changed(restart) {
  save();
  if (restart) { clearRecording(); dose = 0; lastT = null; failed = ''; }
  clearTimeout(debounce);
  debounce = setTimeout(() => { pushSetup(!restart); if (!running && !winActive) setRunning(true); else pauseAt = (S ? S.time : 0) + SETTLE; }, restart ? 0 : 140);
}
function syncView() {
  const v = state.view;
  $('c3').hidden = $('labels').hidden = $('cbar').hidden = $('zoom').hidden = $('hint3').hidden = v !== '3d';
  $('c2').hidden = v !== '2d'; $('oned').hidden = v !== '1d';
  $('opt3').hidden = v !== '3d'; $('opt2').hidden = v !== '2d'; $('opt1').hidden = v !== '1d'; $('fieldWrap').hidden = v === '1d';
  $('tip2').hidden = true;
  if (v === '3d' && !view3) { $('notice').hidden = false; $('notice').innerHTML = '<b>The 3D view needs WebGL2, which this browser does not offer.</b><span>The 2D slice and 1D line views show the same plasma.</span>'; }
  else if (S) $('notice').hidden = true;
}
function syncTabs() {
  document.querySelectorAll('#tabs button').forEach(b => b.setAttribute('aria-selected', String(b.dataset.tab === state.tab)));
  document.querySelectorAll('.panel').forEach(p => { p.hidden = p.id !== 'tab-' + state.tab; });
}

// schedule editor
function buildSchedule() {
  $('schedRows').innerHTML = SCHEDULABLE.map(k => `<div class="srow" data-k="${k}">
    <label class="check name"><input type="checkbox" id="s${k}_on"><span>${CONTROLS[k].label} <span class="small">(${CONTROLS[k].unit})</span></span></label>
    <label class="f">Shape<select id="s${k}_shape">${Object.keys(SHAPES).map(s => `<option value="${s}">${s[0].toUpperCase() + s.slice(1)}</option>`).join('')}</select></label>
    <label class="f">Start value<input type="text" inputmode="decimal" id="s${k}_a"></label>
    <label class="f">End value<input type="text" inputmode="decimal" id="s${k}_b"></label>
    <label class="f">Start time (ms)<input type="text" inputmode="decimal" id="s${k}_t0"></label>
    <label class="f">Duration (ms)<input type="text" inputmode="decimal" id="s${k}_T"></label>
    <label class="check"><input type="checkbox" id="s${k}_rep"><span>Repeat</span></label></div>`).join('');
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
  if (!ok) return;                       // a field is out of range (marked red): keep the last good schedule
  state.schedule = next; syncSchedule(); save(); pushSetup(true); invalidate();
}

function wire() {
  for (const k of Object.keys(SLIDERS)) $(k).addEventListener('input', e => { state.params[k] = SLIDERS[k].from(+e.target.value); syncControl(k); changed(false); });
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
  document.querySelectorAll('input[name="view"]').forEach(r => r.addEventListener('change', () => { state.view = r.value; syncView(); save(); invalidate(); }));
  $('field').addEventListener('change', e => { state.field = e.target.value; save(); invalidate(); });
  $('look').addEventListener('change', e => { state.look = e.target.value; syncAll(); save(); invalidate(); });
  $('lookAmt').addEventListener('input', e => { state[state.look === 'surface' ? 'level' : 'opacity'] = Math.max(0.02, e.target.value / 100); save(); invalidate(true, false); });
  $('normal').addEventListener('change', e => { state.normal = +e.target.value; if (S) cur = extract(S); save(); invalidate(); });
  $('axis').addEventListener('change', e => { state.axis = +e.target.value; save(); invalidate(); });
  $('sliceIdx').addEventListener('input', e => { const p = state.probe.slice(); p[state.normal] = +e.target.value; replay = null; setProbe(p); });
  $('zin').addEventListener('click', () => view3 && view3.zoom(1 / 1.15)); $('zout').addEventListener('click', () => view3 && view3.zoom(1.15));
  const c2 = $('c2'), tip = $('tip2');
  c2.addEventListener('pointermove', e => {
    const h = cell2(e); if (!h) { tip.hidden = true; return; }
    const src = geo2.src, n = src.n, [ah, av] = SLICE_AXES[src.normal], F = FIELDS[state.field], mm = v => fmt((v + .5) / n * BOX_M * 1e3);
    tip.hidden = false; tip.innerHTML = `${AXN[ah]} ${mm(h[0])} mm, ${AXN[av]} ${mm(h[1])} mm<br><b>${fmt(geo2.data[h[1] * n + h[0]])} ${F.unit}</b>`;
    tip.style.left = Math.min(h[2] + 14, c2.clientWidth - 150) + 'px'; tip.style.top = Math.max(4, h[3] - 44) + 'px';
  });
  c2.addEventListener('pointerleave', () => { tip.hidden = true; });
  c2.addEventListener('click', e => { const h = cell2(e); if (!h || replay !== null) return; const [ah, av] = SLICE_AXES[state.normal], p = state.probe.slice(); p[ah] = h[0]; p[av] = h[1]; setProbe(p); });
  $('tabs').addEventListener('click', e => { const b = e.target.closest('button[data-tab]'); if (!b) return; state.tab = b.dataset.tab; syncTabs(); save(); lastPanels = 0; invalidate(false, true); });
  $('sticks').addEventListener('click', e => { const g = e.target.closest('.stick'); if (g) toggleLine(+g.dataset.i); });
  $('scrub').addEventListener('input', e => { if (frames.length < 2) return; if (running) setRunning(false); replay = +e.target.value; lastPanels = 0; invalidate(); });
  $('live').addEventListener('click', () => { replay = null; lastPanels = 0; invalidate(); });
  $('clearRec').addEventListener('click', () => { clearRecording(); lastPanels = 0; invalidate(); });
  $('runWin').addEventListener('click', () => {
    const t0 = Number($('w0').value) / 1e3, t1 = Number($('w1').value) / 1e3, good = isFinite(t0) && isFinite(t1) && t0 >= 0 && t1 > t0;
    $('w0').setAttribute('aria-invalid', String(!good)); $('w1').setAttribute('aria-invalid', String(!good));
    if (!good) { $('winNote').textContent = 'Give two times in milliseconds with t₁ after t₀.'; return; }
    state.win = {t0, t1}; save(); clearRecording(); dose = S && S.time <= t0 + state.params.dt / 2 ? dose : 0;
    running = true; winActive = true; pauseAt = Infinity; syncButtons();
    sim.send({type: 'window', t0, t1, every: Math.max(1, Math.ceil((t1 - t0) / state.params.dt / 300))});
  });
  const map = $('specmap'), tm = $('tipmap');
  const lineAt = e => { if (!mapGeo) return -1; const r = map.getBoundingClientRect(), x = e.clientX - r.left; let best = -1, bd = 7; mapGeo.L.forEach((l, i) => { const d = Math.abs(mapGeo.X(l[0]) - x); if (d < bd) { bd = d; best = i; } }); return best; };
  map.addEventListener('pointermove', e => {
    const i = lineAt(e); if (i < 0 || !frames.length) { tm.hidden = true; return; }
    const r = map.getBoundingClientRect(), row = Math.min(frames.length - 1, Math.max(0, Math.floor((e.clientY - r.top - mapGeo.m.t) / mapGeo.rowH))), f = frames[row];
    tm.hidden = false; tm.innerHTML = `${mapGeo.L[i][0]} nm at ${fmt(f.t * 1e3)} ms<br>relative brightness <b>${fmt(f.lines[i])}</b>`;
    tm.style.left = Math.min(e.clientX - r.left + 12, map.clientWidth - 190) + 'px'; tm.style.top = Math.max(0, e.clientY - r.top - 44) + 'px';
  });
  map.addEventListener('pointerleave', () => { tm.hidden = true; });
  map.addEventListener('click', e => { const i = lineAt(e); if (i >= 0) toggleLine(i); });
  $('copyCfg').addEventListener('click', () => {
    const text = $('cfg').textContent || makeConfig(shown().applied);
    (navigator.clipboard ? navigator.clipboard.writeText(text) : Promise.reject()).then(() => { $('copyNote').textContent = 'Copied.'; }, () => { $('copyNote').textContent = 'Copying is blocked here. Select the text below and copy it by hand.'; });
  });
  window.addEventListener('resize', () => { lastPanels = 0; invalidate(); });
}

// ---------------------------------------------------------------- start
const hot = window.claude && window.claude.hot;
function save() { /* state is read by the snapshot below whenever the host asks */ }
function boot(saved) {
  if (saved && saved.params) {
    for (const k of Object.keys(state)) if (k in saved && k !== 'params' && k !== 'schedule') state[k] = saved[k];
    Object.assign(state.params, saved.params);
    if (saved.schedule) for (const k of SCHEDULABLE) Object.assign(state.schedule[k], saved.schedule[k]);
    if (!GASES[state.params.gas]) state.params.gas = 'Ar';
  }
  view3 = createView3D($('c3'));
  if (view3) { view3.onChange(placeLabels); view3.onPick(pick); }
  else if (state.view === '3d') state.view = '2d';
  const time = {xLabel: 'time (ms)', height: 150};
  charts.a = makeChart($('ch1a'), {yLog: true, yLabel: 'Density (m⁻³)', height: 170, endLabels: true, xLabel: 'position (mm)', onClick: x => setProbeAlong(x)});
  charts.b = makeChart($('ch1b'), {yLabel: 'Potential (V)', height: 130, xLabel: 'position (mm)', onClick: x => setProbeAlong(x)});
  charts.c = makeChart($('ch1c'), {yLabel: 'Electric field (V/m)', height: 130, xLabel: 'position (mm)', onClick: x => setProbeAlong(x)});
  charts.eedf = makeChart($('chEedf'), {yLog: true, decades: 10, yLabel: 'Share per eV', xLabel: 'electron energy (eV)', height: 210});
  charts.speed = makeChart($('chSpeed'), {xLog: true, yLabel: 'Share per step in log speed (peak = 1)', xLabel: 'speed (m/s)', height: 210});
  charts.dens = makeChart($('chDens'), Object.assign({yLog: true, yLabel: 'Density at the probe (m⁻³)', endLabels: true}, time, {height: 190}));
  charts.cur = makeChart($('chCur'), Object.assign({yLabel: 'Plate current (A)'}, time));
  charts.dose = makeChart($('chDose'), Object.assign({yLabel: 'Ions collected (per cm²)'}, time));
  charts.trace = makeChart($('chTrace'), Object.assign({yLog: true, yLabel: 'Picked lines, relative brightness', endLabels: true}, time));
  for (const k of SCHEDULABLE) { const host = document.createElement('div'); $('chCtl').appendChild(host); ctlCharts[k] = {host, chart: makeChart(host, Object.assign({yLabel: `${CONTROLS[k].label} (${CONTROLS[k].unit})`}, time, {height: 130}))}; }
  buildSchedule(); wire(); syncAll(); syncButtons();
  if (hot && hot.snapshot) hot.snapshot(() => JSON.parse(JSON.stringify(state)));
  startSim(); pushSetup(false); setRunning(true);
}
function setProbeAlong(mm) { if (replay !== null || !S) return; const p = state.probe.slice(); p[state.axis] = Math.floor(mm / (BOX_M * 1e3) * S.dims[0]); setProbe(p); }

window.App = {
  state, FIELDS, PHYS, charts, on(name, f) { (listeners[name] = listeners[name] || []).push(f); },
  get S() { return S; }, get frames() { return frames; }, get running() { return running; }, shown, probeNumbers, lineIntensities, invalidate, setRunning, pushSetup, changed, syncAll,
};
if (hot && hot.ready) hot.ready(boot); else boot((hot && hot.data) || {});
