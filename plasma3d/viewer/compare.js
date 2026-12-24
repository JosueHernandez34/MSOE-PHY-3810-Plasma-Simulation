// compare.js -- "theory and data": graphs that put a closed-form curve or a model sweep next to
// measured points the user pastes in. Adds one settings section and seven graphs to the page.
// Every curve here inherits the stand-in numbers; agreement with data is limited until those are
// replaced and the electron temperature stops being a single constant.
// Needs app.js (window.App), model.js, gases.js, charts.js.
'use strict';
(function () {
  const A = window.App, G = 'Theory and data', $ = id => document.getElementById(id);
  const st = A.state.cmp = A.state.cmp || {};
  const D = {fwhm: 1.5, spec: '', boltz: '', iv: '', gamma: 0.1, pasch: '', area: 1, swKey: 'V', swA: -200, swB: 200, swN: 21, swKey2: 'none', swA2: 30, swB2: 600, swN2: 5,
             settle: 2, swQ: 'ionflux', target: '', tol: 5, swData: '', swRow: -1};
  for (const k of Object.keys(D)) if (!(k in st)) st[k] = D[k];
  const MODEL = 'var(--accent)', DATA = 'var(--ink)';        // on every graph here: orange line = model or theory, white dots = your data

  // Rows of numbers from pasted text: commas, tabs, semicolons or spaces between columns; lines without numbers are skipped.
  function parseTable(text, cols) {
    const rows = [];
    for (const line of String(text || '').split(/\r?\n/)) {
      const v = line.split(/[\s,;]+/).filter(Boolean).map(Number);
      if (v.length >= cols && v.slice(0, cols).every(isFinite)) rows.push(v.slice(0, cols));
    }
    return rows;
  }
  const interp = (xs, ys, x) => {         // straight-line interpolation; null outside the range
    if (xs.length < 2 || x < Math.min(xs[0], xs[xs.length - 1]) || x > Math.max(xs[0], xs[xs.length - 1])) return null;
    for (let i = 1; i < xs.length; i++) if ((x - xs[i - 1]) * (x - xs[i]) <= 0) return ys[i - 1] + (ys[i] - ys[i - 1]) * (x - xs[i - 1]) / ((xs[i] - xs[i - 1]) || 1);
    return null;
  };
  // Best single scale factor s for data ≈ s × model, and the scatter left over (relative to the data's size).
  function scaleFit(model, data) {
    let mm = 0, md = 0, dd = 0; for (let i = 0; i < model.length; i++) { mm += model[i] * model[i]; md += model[i] * data[i]; dd += data[i] * data[i]; }
    if (!(mm > 0)) return null;
    const s = md / mm; let r = 0; for (let i = 0; i < model.length; i++) r += (data[i] - s * model[i]) ** 2;
    return {s, rms: Math.sqrt(r / Math.max(dd, 1e-300))};
  }

  // ---------------------------------------------------------------- settings section
  let body;
  A.onBoot(() => {
    body = A.addSection('secCmp', 'Measured data', `
      <p class="small">Paste your numbers here; they are drawn as dots on the matching graph in the "Theory and data" group of either display. Orange lines are the model or a closed form. Nothing is uploaded: the data stays in this page.</p>
      <h3>Spectrum</h3>
      <label class="f small">Spectrometer file, text or Excel (two columns: wavelength in nm, intensity)<input type="file" id="cSpecFile" accept=".csv,.txt,.tsv,.dat,.xlsx,.xlsm,.ods,.docx,text/plain"></label>
      <textarea id="cSpec" placeholder="or paste: 696.5, 1200" aria-label="Measured spectrum: wavelength, intensity"></textarea>
      <div class="inline"><label class="f">Instrument resolution, FWHM (nm)<input type="text" id="cFwhm" inputmode="decimal"></label></div>
      <h3>Boltzmann plot</h3>
      <textarea id="cBoltz" placeholder="one line per measured line: wavelength nm, intensity, g·A (1/s)" aria-label="Lines for the Boltzmann plot: wavelength, intensity, g times A"></textarea>
      <p class="small">g·A is the upper level's statistical weight times the transition probability, from the NIST Atomic Spectra Database. They are not typed in here because they could not be checked from this session.</p>
      <h3>Current against voltage</h3>
      <textarea id="cIV" placeholder="measured: plate voltage V, current A" aria-label="Measured current against voltage"></textarea>
      <div class="inline"><button type="button" id="cIVRun">Record a voltage sweep</button><label class="f">Probe area (mm²)<input type="text" id="cArea" inputmode="decimal"></label></div>
      <p class="small">The sweep button schedules a ramp from −150 V to +150 V over 6 ms and records it. A slower ramp follows the steady curve more closely.</p>
      <h3>Breakdown voltage</h3>
      <div class="inline"><label class="f">Secondary emission γ<input type="text" id="cGamma" inputmode="decimal"></label></div>
      <textarea id="cPasch" placeholder="measured: pressure × gap in Pa·m, breakdown voltage V" aria-label="Measured breakdown voltage against pressure times gap"></textarea>`);
    A.addSection('secSweep', 'Sweep and optimize', `
      <p class="small">Steps one control, or two, smoothly through a range on a second copy of the solver (16³ grid) and records the result at every step, carrying the plasma on from one step to the next. The largest and smallest results and the places where your desired value is met are marked on the "Sweep" graphs, and one press moves the settings there.</p>
      <div class="two">
        <label class="f small">Sweep<select id="cSwKey">${Object.keys(SW).map(k => `<option value="${k}">${SW[k].label} (${SW[k].unit})</option>`).join('')}</select></label>
        <label class="f small">Points (2 to 41)<input type="text" id="cSwN" inputmode="numeric"></label>
        <label class="f small">From<input type="text" id="cSwA" inputmode="decimal"></label>
        <label class="f small">To<input type="text" id="cSwB" inputmode="decimal"></label>
      </div>
      <div class="two">
        <label class="f small">And also (optional)<select id="cSwKey2"><option value="none">Nothing: one control only</option>${Object.keys(SW).map(k => `<option value="${k}">${SW[k].label} (${SW[k].unit})</option>`).join('')}</select></label>
        <label class="f small">Points (2 to 9)<input type="text" id="cSwN2" inputmode="numeric"></label>
        <label class="f small">From<input type="text" id="cSwA2" inputmode="decimal"></label>
        <label class="f small">To<input type="text" id="cSwB2" inputmode="decimal"></label>
      </div>
      <div class="two">
        <label class="f small">Result to look at<select id="cSwQ">${Object.keys(QN).map(k => `<option value="${k}">${QN[k][0]} (${QN[k][1]})</option>`).join('')}</select></label>
        <label class="f small">Settling time per step (ms)<input type="text" id="cSettle" inputmode="decimal"></label>
        <label class="f small">Desired value of the result<input type="text" id="cTarget" inputmode="decimal" placeholder="none"></label>
        <label class="f small">Counts as met within (%)<input type="text" id="cTol" inputmode="decimal"></label>
      </div>
      <div class="inline"><button type="button" class="primary" id="cSwRun">Run the sweep</button><button type="button" id="cStop" disabled>Stop</button></div>
      <div class="inline"><button type="button" id="cUseMax" disabled>Use the maximum</button><button type="button" id="cUseMin" disabled>Use the minimum</button><button type="button" id="cUseT" disabled>Use the closest to desired</button></div>
      <p class="small" id="cProg">Nothing swept yet. A step takes about a second on a typical laptop.</p>
      <h3>Measured points to fit (one control only)</h3>
      <textarea id="cSwData" placeholder="measured: swept value, result" aria-label="Measured points for the sweep"></textarea>
      <h3>Grid check</h3>
      <div class="inline"><button type="button" id="cGridRun">Run the grid check</button></div>
      <p class="small">Runs the current settings on 16, 24 and 32 cells per side, to tell grid error from physics.</p>`);
    const bind = (id, key, num) => { const el = $(id); el.value = st[key]; el.addEventListener('input', () => { const v = num ? Number(el.value) : el.value; if (num && !isFinite(v)) { el.setAttribute('aria-invalid', 'true'); return; } el.setAttribute('aria-invalid', 'false'); st[key] = v; A.invalidate(true); }); };
    bind('cSpec', 'spec'); bind('cFwhm', 'fwhm', true); bind('cBoltz', 'boltz'); bind('cIV', 'iv'); bind('cArea', 'area', true); bind('cGamma', 'gamma', true); bind('cPasch', 'pasch');
    bind('cSwKey', 'swKey'); bind('cSwQ', 'swQ'); bind('cSwA', 'swA', true); bind('cSwB', 'swB', true); bind('cSwN', 'swN', true); bind('cSwData', 'swData');
    bind('cSwKey2', 'swKey2'); bind('cSwA2', 'swA2', true); bind('cSwB2', 'swB2', true); bind('cSwN2', 'swN2', true); bind('cSettle', 'settle', true); bind('cTol', 'tol', true);
    $('cTarget').value = st.target; $('cTarget').addEventListener('input', e => { const ok = e.target.value.trim() === '' || isFinite(Number(e.target.value)); e.target.setAttribute('aria-invalid', String(!ok)); if (ok) { st.target = e.target.value.trim(); syncUse(); A.invalidate(true); } });
    const range = (sel, a, b) => $(sel).addEventListener('change', e => { const w = SW[e.target.value]; if (!w) return; st[a === 'cSwA' ? 'swA' : 'swA2'] = w.a; st[b === 'cSwB' ? 'swB' : 'swB2'] = w.b; $(a).value = w.a; $(b).value = w.b; });
    range('cSwKey', 'cSwA', 'cSwB'); range('cSwKey2', 'cSwA2', 'cSwB2');
    $('cSwQ').addEventListener('change', () => syncUse());
    $('cStop').addEventListener('click', () => { stopFlag = true; });
    $('cUseMax').addEventListener('click', () => { const c = captured(); if (c) useSpot(c.max); });
    $('cUseMin').addEventListener('click', () => { const c = captured(); if (c) useSpot(c.min); });
    $('cUseT').addEventListener('click', () => { const c = captured(); if (c) useSpot(c.hits[0] || c.near); });
    // The spectrometer file: plain text as it is; a spreadsheet or document through sheets.js (first table with two number columns).
    $('cSpecFile').addEventListener('change', async e => {
      const f = e.target.files[0]; if (!f) return;
      let t;
      try {
        if (/\.(xlsx|xlsm|ods|docx)$/i.test(f.name) && typeof readTables === 'function') {
          const tabs = (await readTables(f.name, new Uint8Array(await f.arrayBuffer()))).map(q => shapeTable(q.rows)).filter(q => q.data.length > 4 && q.headers.length >= 2);
          if (!tabs.length) throw new Error('no table with two number columns in that file');
          t = tabs[0].data.map(r => r[0] + ', ' + r[1]).join('\n');
        } else t = await f.text();
      } catch (err) { $('cProg').textContent = 'Could not read the spectrum: ' + err.message; return; }
      st.spec = t.slice(0, 400000); $('cSpec').value = st.spec.slice(0, 4000); A.invalidate(true);
    });
    $('cIVRun').addEventListener('click', () => {
      Object.assign(A.state.schedule.V, {on: true, shape: 'ramp', a: -150, b: 150, t0: 0, T: 6e-3, repeat: false});
      A.syncAll(); A.pushSetup(false); A.runWindow(0, 6e-3);
    });
    $('cSwRun').addEventListener('click', () => { const bad = [st.swKey, st.swKey2].filter(k => SW[k] && !usable(k)); if (bad.length) { $('cProg').textContent = `${SW[bad[0]].label} has no effect with the membrane set as it is (${SW[bad[0]].needs === 'xe' ? 'chlorine is only modelled with xenon: pick Xe' : SW[bad[0]].needs === 'custom' ? 'it is worked out from the membrane: choose "By hand"' : SW[bad[0]].needs === 'film' ? 'pick a membrane material first' : 'pick a membrane material or the open aperture first'}).`; return; } runSweep(); syncUse(); });
    $('cGridRun').addEventListener('click', runGrid);
  });

  // ---------------------------------------------------------------- sweep and optimize
  // Values the user types are in the units shown; k turns them into the model's units.
  const SW = {
    V:      {label: 'Plate voltage',        unit: 'V',        min: -500, max: 500,  a: -200, b: 200},
    p:      {label: 'Pressure',             unit: 'Pa',       min: 10,   max: 2000, a: 30,   b: 600},
    Te:     {label: 'Electron temperature', unit: 'eV',       min: 0.5,  max: 3,    a: 0.7,  b: 1.4},
    S0:     {label: 'Source strength',      unit: '1/(m³ s)', min: 1e18, max: 1e22, a: 1e19, b: 1e21, log: true},
    reach:  {label: 'Plume reach',          unit: 'mm',       min: 1,    max: 15,   a: 2,    b: 12,   k: 1e-3, needs: 'custom'},
    window: {label: 'Transmission',         unit: '%',        min: 5,    max: 100,  a: 10,   b: 100,  k: 0.01, needs: 'custom'},
    thick:  {label: 'Membrane thickness',   unit: 'nm',       min: 10,   max: 5000, a: 20,   b: 1000, k: 1e-9, log: true, needs: 'film'},
    energy: {label: 'Beam energy',          unit: 'keV',      min: 0.5,  max: 30,   a: 2,    b: 20,   needs: 'beam'},
    spot:   {label: 'Opening width',        unit: 'mm',       min: 1,    max: 14,   a: 2,    b: 12,   k: 1e-3},
    cl2:    {label: 'Chlorine share',       unit: '%',        min: 1e-5, max: 10,   a: 1e-4, b: 5,    k: 0.01, log: true, needs: 'xe'},
    ptube:  {label: 'Tube pressure',        unit: 'mbar',     min: 1e-8, max: 1000, a: 1e-6, b: 1,    log: true},
  };
  const QN = {uv: ['Light at 308 nm', 'mW'], current: ['Plate current', 'A'], ionflux: ['Ions reaching the plate', 'per cm² per second'], peak: ['Peak electron density', 'm⁻³'], centre: ['Electron density at the box centre', 'm⁻³'], meta: ['Metastable density at the box centre', 'm⁻³']};
  const kOf = key => SW[key].k || 1, clampN = (v, lo, hi) => Math.min(hi, Math.max(lo, Math.round(v) || lo));
  const isLog = (key, a, b) => !!SW[key].log || (a > 0 && b > 0 && Math.max(a, b) / Math.min(a, b) >= 20);
  function axisOf(key, a, b, n) {
    const lo = SW[key].min, hi = SW[key].max, c = v => Math.min(hi, Math.max(lo, v)); a = c(a); b = c(b);
    return Array.from({length: n}, (_, i) => isLog(key, a, b) ? a * Math.pow(b / a, i / (n - 1)) : a + (b - a) * i / (n - 1));
  }
  const usable = key => { const need = SW[key].needs, mem = A.state.params.membrane; return !need || (need === 'xe' ? A.state.params.gas === 'Xe' : need === 'custom' ? mem === 'custom' : need === 'film' ? !!MEMBRANES[mem] : mem !== 'custom'); };

  let side = null, sideSeq = 1000, waiting = null, busy = false, stopFlag = false;
  // Run one case on the side solver: from a fresh start (t = null) or carrying the plasma on from time t, for `dur` seconds.
  function runCase(P, t, dur) {
    if (!side) side = A.openSim(m => {
      if (!waiting) return;
      if (m.type === 'state' && m.seq === waiting.seq) { waiting.last = m; if (m.failed) { const w = waiting; waiting = null; w.done(w.last); } }
      else if (m.type === 'windowDone') { const w = waiting; waiting = null; w.done(w.last); }
      else if (m.type === 'error') { const w = waiting; waiting = null; w.done(null); }
    }, () => { if (waiting) { const w = waiting; waiting = null; w.done(null); } }, 30);
    return new Promise(done => {
      waiting = {seq: ++sideSeq, done, last: null};
      side.send({type: 'setup', params: P, schedule: null, keep: t !== null, seq: sideSeq});
      side.send({type: 'window', t0: t || 0, t1: (t || 0) + dur, every: 50});
    });
  }
  const tidy = v => Math.abs(v) < 1e-60 ? 0 : v;       // a flow that has underflowed to nothing reads as 0
  const pull = m => { const n = m.dims[0], c = n >> 1, i = (c * n + c) * n + c; return {uv: excimerPower(m.applied, m.n[2], n, m.n[1], m.n[3]) * 1e3, current: tidy(m.current[1]), ionflux: tidy(m.ionRate[1] / (BOX_M * BOX_M * 1e4)), peak: m.max[0], centre: m.n[0][i], meta: m.n[2][i]}; };
  let sweep = null, gridRes = null;
  async function runSweep() {
    if (busy) return; busy = true; stopFlag = false;
    const kx = st.swKey, ky = st.swKey2 !== 'none' && st.swKey2 !== kx ? st.swKey2 : null;
    const xs = axisOf(kx, st.swA, st.swB, clampN(st.swN, 2, 41)), ys = ky ? axisOf(ky, st.swA2, st.swB2, clampN(st.swN2, 2, 9)) : [null];
    const settle = Math.min(20, Math.max(0.2, st.settle || 2)) * 1e-3, base = Object.assign({}, A.state.params, {grid: 16});
    sweep = {kx, ky, xs, ys, cells: ys.map(() => xs.map(() => null)), done: 0, total: xs.length * ys.length, settle, pick: null, xLog: isLog(kx, st.swA, st.swB)};
    let t = null;
    for (let j = 0; j < ys.length && !stopFlag; j++) for (let ii = 0; ii < xs.length && !stopFlag; ii++) {
      const i = j % 2 ? xs.length - 1 - ii : ii;                        // back and forth, so neighbouring cases stay neighbours
      const P = Object.assign({}, base, {[kx]: xs[i] * kOf(kx)}); if (ky) P[ky] = ys[j] * kOf(ky);
      $('cProg').textContent = `Sweep: case ${sweep.done + 1} of ${sweep.total}…`;
      const m = await runCase(P, t, t === null ? Math.max(settle, 3e-3) : settle);
      if (m && !m.failed) { sweep.cells[j][i] = pull(m); t = m.time; } else { sweep.cells[j][i] = {failed: true}; t = null; }
      sweep.done++; A.invalidate(true);
    }
    $('cProg').textContent = `${stopFlag ? 'Sweep stopped' : 'Sweep done'}: ${sweep.done} of ${sweep.total} cases on a 16³ grid. Pick a "Sweep" graph in a display to see it.`;
    busy = false; syncUse();
  }
  async function runGrid() {
    if (busy) return; busy = true; gridRes = [];
    for (const g of [16, 24, 32]) {
      $('cProg').textContent = `Grid check: ${g}³ (the 32³ case takes the longest)…`;
      const m = await runCase(Object.assign({}, A.state.params, {grid: g}), null, 2e-3);
      gridRes.push(Object.assign({grid: g}, m && !m.failed ? pull(m) : {failed: true})); A.invalidate(true);
    }
    $('cProg').textContent = 'Grid check done. Pick "Grid check" in a display.';
    busy = false;
  }
  // The sweep's finished cases for the chosen result, with the captured points: largest, smallest, and where the desired value is met.
  function captured() {
    if (!sweep) return null;
    const q = st.swQ, pts = [], T = st.target === '' || st.target === null || !isFinite(Number(st.target)) ? null : Number(st.target), tol = Math.max(0, st.tol || 0) / 100;
    sweep.cells.forEach((rowc, j) => rowc.forEach((c, i) => { if (c && !c.failed) pts.push({i, j, x: sweep.xs[i], y: sweep.ys[j], v: c[q], c}); }));
    if (!pts.length) return {pts, T, hits: [], max: null, min: null, near: null, failed: sweep.done};
    const max = pts.reduce((a, b) => b.v > a.v ? b : a), min = pts.reduce((a, b) => b.v < a.v ? b : a), hits = [];
    if (T !== null) {
      if (!sweep.ky) {                    // one control: where the curve crosses the desired value, between cases
        const s = pts.slice().sort((a, b) => a.i - b.i);
        for (let n = 1; n < s.length; n++) if (s[n].i === s[n - 1].i + 1 && (s[n - 1].v - T) * (s[n].v - T) <= 0 && s[n].v !== s[n - 1].v) {
          const f = (T - s[n - 1].v) / (s[n].v - s[n - 1].v), x = sweep.xLog ? s[n - 1].x * Math.pow(s[n].x / s[n - 1].x, f) : s[n - 1].x + f * (s[n].x - s[n - 1].x);
          hits.push({x, y: null, v: T, between: true});
        }
      } else for (const p of pts) if (Math.abs(p.v - T) <= tol * Math.abs(T)) hits.push(p);
    }
    const near = T === null ? null : pts.reduce((a, b) => Math.abs(b.v - T) < Math.abs(a.v - T) ? b : a);
    return {pts, max, min, hits, T, near, failed: sweep.done - pts.length};
  }
  const where = p => `${SW[sweep.kx].label.toLowerCase()} ${fmt(p.x)} ${SW[sweep.kx].unit}` + (sweep.ky && p.y !== null ? `, ${SW[sweep.ky].label.toLowerCase()} ${fmt(p.y)} ${SW[sweep.ky].unit}` : '');
  function useSpot(p) {                   // put a captured point's settings on the main controls
    if (!p || !sweep) return;
    const set = (key, v) => { A.state.params[key] = v * kOf(key); if (A.state.schedule[key]) A.state.schedule[key].on = false; };
    set(sweep.kx, p.x); if (sweep.ky && p.y !== null) set(sweep.ky, p.y);
    A.syncAll(); A.changed(false);
    $('cProg').textContent = `Settings moved to ${where(p)}. The plasma on screen is settling to it now.`;
  }
  function syncUse() {
    const c = captured(), ok = !!(c && c.pts.length);
    $('cUseMax').disabled = $('cUseMin').disabled = !ok; $('cUseT').disabled = !(ok && c.T !== null); $('cStop').disabled = !busy;
  }

  // ---------------------------------------------------------------- graphs
  // 1. measured spectrum over the model's lines, residual underneath
  A.addGraph('c-spec', {label: 'Spectrum against measurement', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div></div><div></div></div>';
    const [h1, h2] = ctx.stage.querySelectorAll('.fill > div');
    const top = makeChart(h1, {height: 250, yLabel: 'Intensity (measured units)', xLabel: 'wavelength (nm)'}), res = makeChart(h2, {height: 120, yLabel: 'Measured minus model', xLabel: 'wavelength (nm)'});
    return {draw() {
      const src = A.shown(), L = GASES[src.applied.gas].lines, I = src.lines, w = Math.max(0.05, st.fwhm), k = 4 * Math.LN2 / (w * w);
      const model = x => { let s = 0; for (let i = 0; i < L.length; i++) { const d = x - L[i][0]; if (Math.abs(d) < 6 * w) s += I[i] * Math.exp(-k * d * d); } return s; };
      const rows = parseTable(st.spec, 2).sort((a, b) => a[0] - b[0]), lo = rows.length ? rows[0][0] : 350, hi = rows.length ? rows[rows.length - 1][0] : 1000;
      const xs = rows.length ? rows.map(r => r[0]) : Array.from({length: 1400}, (_, i) => lo + i / 1399 * (hi - lo)), m = xs.map(model);
      if (!rows.length) {
        const peak = Math.max(...m, 1e-300); h2.hidden = true;
        top.update({xDomain: [lo, hi], series: [{name: 'model lines at this resolution (peak = 1)', color: MODEL, x: xs, y: m.map(v => v / peak)}]});
        ctx.cap.textContent = `No measured spectrum yet: this is the model alone, its lines broadened to ${fmt(w)} nm. Load a spectrometer file under Measured data in the settings.`;
        return;
      }
      h2.hidden = false;
      const d = rows.map(r => r[1]), fit = scaleFit(m, d) || {s: 0, rms: 1}, ms = m.map(v => v * fit.s);
      top.update({xDomain: [lo, hi], series: [{name: 'model, scaled to fit', color: MODEL, x: xs, y: ms}, {name: 'measured', color: DATA, width: 1.5, x: xs, y: d}]});
      res.update({xDomain: [lo, hi], series: [{name: 'residual', color: DATA, width: 1.5, x: xs, y: d.map((v, i) => v - ms[i])}]});
      ctx.cap.textContent = `${rows.length} measured points. The model's lines are broadened to ${fmt(w)} nm and scaled by one factor to fit; what is left is ${fmt(100 * fit.rms, 2)} % of the measured signal. The model has no transition strengths, no continuum and no molecular bands, so expect the line positions to match better than the heights.`;
    }};
  }});

  // 2. Boltzmann plot
  A.chartGraph('c-boltz', 'Boltzmann plot', G, {yLabel: 'ln( intensity × wavelength ÷ gA )', xLabel: 'upper level energy (eV)'}, (src, ctx) => {
    const L = GASES[src.applied.gas].lines, pts = [], missed = [];
    for (const [nm, I, gA] of parseTable(st.boltz, 3)) {
      const l = L.find(q => Math.abs(q[0] - nm) < 0.6);
      if (l && I > 0 && gA > 0) pts.push([l[1], Math.log(I * nm / gA)]); else missed.push(nm);
    }
    const Te = src.applied.Te;
    if (pts.length < 2) { ctx.cap.textContent = 'Needs at least two measured lines with their g·A values (settings: Measured data). The slope of the straight line through them is −1 ÷ temperature. Lines are matched to this gas by wavelength, within 0.6 nm.' + (missed.length ? ` Not matched: ${missed.map(v => fmt(v, 5)).join(', ')} nm.` : ''); return {series: []}; }
    const n = pts.length, mx = pts.reduce((s, p) => s + p[0], 0) / n, my = pts.reduce((s, p) => s + p[1], 0) / n;
    const sxx = pts.reduce((s, p) => s + (p[0] - mx) ** 2, 0), sxy = pts.reduce((s, p) => s + (p[0] - mx) * (p[1] - my), 0), slope = sxy / (sxx || 1);
    const x0 = Math.min(...pts.map(p => p[0])) - 0.1, x1 = Math.max(...pts.map(p => p[0])) + 0.1, line = m => [my + m * (x0 - mx), my + m * (x1 - mx)];
    ctx.cap.textContent = sxx > 0 ? `Straight-line fit through ${n} lines gives ${slope < 0 ? fmt(-1 / slope) + ' eV' : 'no temperature (the slope is not negative)'}. The model is set to ${fmt(Te)} eV (dashed). This is an excitation temperature and only equals the electron temperature if the levels are in balance with the electrons.` : 'All the lines share one upper level energy, so there is no slope to fit.';
    return {series: [{name: 'fit to your lines', color: MODEL, x: [x0, x1], y: line(slope)}, {name: `slope for the model's ${fmt(Te)} eV`, color: 'var(--ink-2)', dash: '5 4', x: [x0, x1], y: line(-1 / Te)},
                     {name: 'your lines', color: DATA, points: true, x: pts.map(p => p[0]), y: pts.map(p => p[1])}]};
  });

  // 3. plate current against voltage, from the recording
  A.chartGraph('c-iv', 'Plate current against voltage', G, {yLabel: 'Plate current (A)', xLabel: 'plate voltage (V)'}, (src, ctx) => {
    const f = A.frames, data = parseTable(st.iv, 2), series = [];
    const swept = f.length > 2 && Math.abs(f[f.length - 1].applied.V - f[0].applied.V) > 1;
    if (swept) series.push({name: 'model, from the recording', color: MODEL, x: f.map(q => q.applied.V), y: f.map(q => q.current)});
    if (data.length) series.push({name: 'measured', color: DATA, points: true, x: data.map(r => r[0]), y: data.map(r => r[1])});
    ctx.cap.textContent = swept ? `Current into the plate while the schedule swept the voltage (${fmt(f[0].applied.V)} to ${fmt(f[f.length - 1].applied.V)} V in ${fmt((f[f.length - 1].t - f[0].t) * 1e3)} ms). The plasma lags a fast ramp, so this is not yet the steady curve.${data.length ? '' : ' Paste measured points in the settings to compare.'}`
                               : 'No voltage sweep in the recording. Press "Record a voltage sweep" under Measured data in the settings.';
    return {series};
  });

  // 4. Langmuir probe characteristic at the probe point (closed form)
  A.chartGraph('c-lang', 'Langmuir probe curve at the probe', G, {yLabel: 'Probe current (A), electrons positive', xLabel: 'probe voltage (V)'}, (src, ctx) => {
    const P = src.applied, a = src.at, k = A.probeNumbers(src), e = A.PHYS.e, area = Math.max(1e-4, st.area) * 1e-6;
    const Ies = e * a.ne * k.ve / 4 * area, Iis = 0.61 * e * a.ne * k.bohm * area, Vp = a.phi, Vf = Vp - P.Te * Math.log(Ies / Iis);
    const xs = Array.from({length: 200}, (_, i) => Vp - 12 * P.Te + i / 199 * 16 * P.Te);
    ctx.cap.textContent = `What an ideal flat probe of ${fmt(st.area)} mm² would draw at the probe point, from the local density and the model's electron temperature: electron saturation ${fmt(Ies)} A, ion saturation ${fmt(Iis)} A, floating at ${fmt(Vf)} V. On a measured curve, the slope of ln(electron current) below the plasma potential gives the electron temperature.`;
    return {marks: [{x: Vp, label: `plasma potential ${fmt(Vp)} V`}, {x: Vf, label: `floating ${fmt(Vf)} V`, row: 1}],
            series: [{name: 'ideal flat probe (closed form)', color: MODEL, x: xs, y: xs.map(V => (V < Vp ? Ies * Math.exp((V - Vp) / P.Te) : Ies) - (V < Vp ? Iis : 0))}]};
  });

  // 5. Paschen curve from the Townsend coefficients
  A.chartGraph('c-pasch', 'Breakdown voltage (Paschen curve)', G, {xLog: true, yLog: true, decades: 3, yLabel: 'Breakdown voltage (V)', xLabel: 'pressure × gap (Pa·m)'}, (src, ctx) => {
    const P = src.applied, g = GASES[P.gas], gam = Math.min(1, Math.max(1e-4, st.gamma)), K = Math.log(1 + 1 / gam), data = parseTable(st.pasch, 2);
    const Vb = pd => { const d = Math.log(g.tA * pd / K); return d > 0 ? g.tB * pd / d : NaN; };
    const xs = Array.from({length: 300}, (_, i) => 0.05 * Math.pow(4000, i / 299)), ys = xs.map(Vb), pd = P.p * BOX_M, here = Vb(pd);
    const series = [{name: `${g.name.toLowerCase()}, closed form with γ = ${fmt(gam)}`, color: MODEL, x: xs, y: ys}];
    if (data.length) series.push({name: 'measured', color: DATA, points: true, x: data.map(r => r[0]), y: data.map(r => r[1])});
    ctx.cap.textContent = `Breakdown voltage between flat plates from this gas's Townsend coefficients and a secondary-emission coefficient γ, which you set because the simulation has none. At the current pressure and the 2 cm gap (${fmt(pd)} Pa·m) the curve gives ${isFinite(here) ? fmt(here) + ' V' : 'no breakdown'}; the plate is at ${fmt(P.V)} V. The simulation itself cannot break down.`;
    return {yDomain: [50, 50000], marks: [{x: pd, label: 'now'}], series};
  });

  // 6. the sweep: one line, the map for two controls, and the captured points
  const noSweep = ctx => { ctx.cap.textContent = 'No sweep yet. Set one up under Sweep and optimize in the settings and press "Run the sweep".'; };
  A.addGraph('c-sweep', {label: 'Sweep: result against the control', group: 'Sweep and optimize', mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div></div></div>';
    const host = ctx.stage.querySelector('.fill > div'); let chart = null, log = null, rows = '';
    return {draw() {
      if (!sweep) { host.innerHTML = ''; chart = null; noSweep(ctx); return; }
      const c = captured(), q = st.swQ, X = SW[sweep.kx];
      if (!chart || log !== sweep.xLog) { host.innerHTML = ''; log = sweep.xLog; chart = makeChart(host, {height: 380, xLog: log, yLabel: `${QN[q][0]} (${QN[q][1]})`, xLabel: `${X.label.toLowerCase()} (${X.unit})`}); }
      // with two controls, this graph shows one row of the map: the one holding the maximum, unless another is chosen
      let j = 0;
      if (sweep.ky) {
        const want = sweep.ys.map((y, n) => `<option value="${n}">${fmt(y)} ${SW[sweep.ky].unit}</option>`).join('');
        if (want !== rows) { rows = want; ctx.opts.innerHTML = `<label>${SW[sweep.ky].label} <select data-o="row"><option value="-1">row with the maximum</option>${want}</select></label>`; const el = ctx.opts.querySelector('select'); el.value = String(st.swRow < sweep.ys.length ? st.swRow : -1); el.addEventListener('change', e => { st.swRow = +e.target.value; A.invalidate(true); }); }
        j = st.swRow >= 0 && st.swRow < sweep.ys.length ? st.swRow : (c.max ? c.max.j : 0);
      } else if (rows) { rows = ''; ctx.opts.innerHTML = ''; }
      const line = c.pts.filter(p => p.j === j).sort((a, b) => a.i - b.i), xs = line.map(p => p.x), ys = line.map(p => p.v), dom = [Math.min(...sweep.xs), Math.max(...sweep.xs)];
      const series = [{name: 'model', color: MODEL, x: xs, y: ys}, {name: 'each step', color: MODEL, points: true, x: xs, y: ys}], marks = [];
      if (line.length) {
        const hi = line.reduce((a, b) => b.v > a.v ? b : a), lo = line.reduce((a, b) => b.v < a.v ? b : a);
        marks.push({x: hi.x, label: `max ${fmt(hi.v)}`}, {x: lo.x, label: `min ${fmt(lo.v)}`, row: 1});
      }
      if (c.T !== null) {
        series.push({name: `desired ${fmt(c.T)}`, color: 'var(--ink-2)', dash: '5 4', width: 1.5, x: dom, y: [c.T, c.T]});
        (sweep.ky ? c.hits.filter(p => p.j === j) : c.hits).slice(0, 4).forEach(p => marks.push({x: p.x, label: `desired at ${fmt(p.x)}`, color: 'var(--accent)', row: 2}));
      }
      const data = sweep.ky ? [] : parseTable(st.swData, 2).map(r => [r[0], r[1], interp(xs, ys, r[0])]).filter(r => r[2] !== null);
      let note = `${QN[q][0]} against ${X.label.toLowerCase()}${sweep.ky ? ` at ${SW[sweep.ky].label.toLowerCase()} ${fmt(sweep.ys[j])} ${SW[sweep.ky].unit}` : ''}: ${sweep.done} of ${sweep.total} steps done, ${fmt(sweep.settle * 1e3)} ms of settling each.`;
      if (c.failed) note += ` ${c.failed} step${c.failed > 1 ? 's' : ''} failed (ionization ran away) and ${c.failed > 1 ? 'are' : 'is'} left out.`;
      if (c.max) note += ` Largest ${fmt(c.max.v)} at ${where(c.max)}; smallest ${fmt(c.min.v)} at ${where(c.min)}.`;
      if (c.max && line.length > 2 && (c.max.i === 0 || c.max.i === sweep.xs.length - 1)) note += ' The largest sits at the end of the range, so no peak was found inside it.';
      if (sweep.kx === 'p' || sweep.ky === 'p') note += ' With one fixed electron temperature, ionization keeps growing with pressure, so a rise toward high pressure is not to be trusted.';
      if (c.T !== null && c.near) note += c.hits.length ? ` Desired value met at ${c.hits.slice(0, 4).map(where).join('; ')}.` : ` The desired value ${fmt(c.T)} is not reached in this range; closest is ${fmt(c.near.v)} at ${where(c.near)}.`;
      if (data.length) {
        const fit = scaleFit(data.map(r => r[2]), data.map(r => r[1]));
        series.push({name: 'measured', color: DATA, points: true, x: data.map(r => r[0]), y: data.map(r => r[1])});
        if (fit) { series.splice(1, 0, {name: `model × ${fmt(fit.s)} (best single factor)`, color: 'var(--ink-2)', dash: '2 3', x: xs, y: ys.map(v => v * fit.s)}); note += ` One factor of ${fmt(fit.s)} on the model fits your ${data.length} measured points to within ${fmt(100 * fit.rms, 2)} % (rms).`; }
      }
      chart.update({xDomain: dom, marks, series}); ctx.cap.textContent = note;
    }};
  }});

  A.addGraph('c-map', {label: 'Sweep: map of two controls', group: 'Sweep and optimize', mount(ctx) {
    ctx.stage.innerHTML = '<canvas class="map" aria-label="Map of the result against two controls"></canvas><div class="tip2" hidden></div>';
    ctx.opts.innerHTML = '<button type="button" data-o="use" disabled>Use the picked point</button>';
    const cv = ctx.stage.querySelector('canvas'), tip = ctx.stage.querySelector('.tip2'), use = ctx.opts.querySelector('button'); let geo = null;
    const cellAt = e => { if (!geo) return null; const r = cv.getBoundingClientRect(), i = Math.floor((e.clientX - r.left - geo.x0) / geo.cw), j = geo.ny - 1 - Math.floor((e.clientY - r.top - geo.y0) / geo.ch); return i < 0 || j < 0 || i >= geo.nx || j >= geo.ny ? null : [i, j, e.clientX - r.left, e.clientY - r.top]; };
    cv.addEventListener('pointermove', e => {
      const h = cellAt(e), c = h && sweep.cells[h[1]][h[0]]; if (!h) { tip.hidden = true; return; }
      tip.hidden = false; tip.innerHTML = `${SW[sweep.kx].label} ${fmt(sweep.xs[h[0]])} ${SW[sweep.kx].unit}<br>${SW[sweep.ky].label} ${fmt(sweep.ys[h[1]])} ${SW[sweep.ky].unit}<br><b>${!c ? 'not run yet' : c.failed ? 'ionization ran away' : fmt(c[st.swQ]) + ' ' + QN[st.swQ][1]}</b>`;
      tip.style.left = Math.min(h[2] + 14, cv.clientWidth - 200) + 'px'; tip.style.top = Math.max(4, h[3] - 58) + 'px';
    });
    cv.addEventListener('pointerleave', () => { tip.hidden = true; });
    cv.addEventListener('click', e => { const h = cellAt(e); if (!h) return; const c = sweep.cells[h[1]][h[0]]; sweep.pick = c && !c.failed ? {i: h[0], j: h[1], x: sweep.xs[h[0]], y: sweep.ys[h[1]], v: c[st.swQ]} : null; A.invalidate(true); });
    use.addEventListener('click', () => { if (sweep && sweep.pick) useSpot(sweep.pick); });
    return {draw() {
      const dpr = Math.min(window.devicePixelRatio || 1, 2), W = cv.clientWidth, H = cv.clientHeight; if (!W) return;
      if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
      const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H); geo = null; use.disabled = !(sweep && sweep.pick);
      g.font = '11px Geist, system-ui, sans-serif'; g.fillStyle = '#a9adb6'; g.textBaseline = 'middle'; g.textAlign = 'center';
      if (!sweep || !sweep.ky) { g.fillText(sweep ? 'This sweep has one control. Choose a second one to get a map.' : 'No sweep yet.', W / 2, H / 2); if (sweep) ctx.cap.textContent = 'Under Sweep and optimize, pick a second control ("And also") and run the sweep again to see the result over both at once.'; else noSweep(ctx); return; }
      const c = captured(), q = st.swQ, nx = sweep.xs.length, ny = sweep.ys.length, m = {l: 64, r: 74, t: 14, b: 44}, cw = (W - m.l - m.r) / nx, ch = (H - m.t - m.b) / ny;
      geo = {x0: m.l, y0: m.t, cw, ch, nx, ny};
      const vals = c.pts.map(p => p.v), div = vals.length && Math.min(...vals) < 0 && Math.max(...vals) > 0, sc = makeScale(vals.length ? vals : [0, 1], div ? 'div' : 'lin'), lut = div ? LUTS.diverging : LUTS.blue;
      const X = i => m.l + i * cw, Y = j => m.t + (ny - 1 - j) * ch;
      sweep.cells.forEach((rowc, j) => rowc.forEach((cell, i) => {
        if (!cell) { g.fillStyle = '#15171a'; g.fillRect(X(i) + 1, Y(j) + 1, cw - 2, ch - 2); return; }
        g.fillStyle = cell.failed ? '#2a2c30' : lutCSS(lut, div ? sc.norm(cell[q]) : 0.14 + 0.86 * sc.norm(cell[q])); g.fillRect(X(i) + 1, Y(j) + 1, cw - 2, ch - 2);       // 2 px of the screen between cells
        if (cell.failed) { g.strokeStyle = '#6b6f78'; g.beginPath(); g.moveTo(X(i) + 4, Y(j) + 4); g.lineTo(X(i) + cw - 4, Y(j) + ch - 4); g.stroke(); }
      }));
      const ring = (p, col, w) => { g.strokeStyle = col; g.lineWidth = w; g.strokeRect(X(p.i) + 2, Y(p.j) + 2, cw - 4, ch - 4); g.lineWidth = 1; };
      const tag = (p, t) => { g.fillStyle = '#0b0c0e'; g.fillRect(X(p.i) + cw / 2 - 13, Y(p.j) + ch / 2 - 7, 26, 14); g.fillStyle = '#eceded'; g.fillText(t, X(p.i) + cw / 2, Y(p.j) + ch / 2); };
      if (c.T !== null) c.hits.forEach(p => ring(p, '#ff4f00', 2));
      if (c.max) { tag(c.max, 'max'); tag(c.min, 'min'); }
      if (sweep.pick) ring(sweep.pick, '#ffffff', 2);
      g.fillStyle = '#a9adb6';
      const stepX = Math.max(1, Math.ceil(nx / Math.max(2, Math.floor((W - m.l - m.r) / 54))));
      for (let i = 0; i < nx; i += stepX) g.fillText(fmtTick(+sweep.xs[i].toPrecision(3)), X(i) + cw / 2, H - m.b + 11);
      g.fillText(`${SW[sweep.kx].label.toLowerCase()} (${SW[sweep.kx].unit})`, m.l + (W - m.l - m.r) / 2, H - 12);
      g.textAlign = 'right'; for (let j = 0; j < ny; j++) g.fillText(fmtTick(+sweep.ys[j].toPrecision(3)), m.l - 6, Y(j) + ch / 2);
      g.save(); g.translate(12, m.t + (H - m.t - m.b) / 2); g.rotate(-Math.PI / 2); g.textAlign = 'center'; g.fillText(`${SW[sweep.ky].label.toLowerCase()} (${SW[sweep.ky].unit})`, 0, 0); g.restore();
      const bx = W - m.r + 16, bh = H - m.t - m.b;                        // colour key
      for (let k = 0; k < bh; k++) { g.fillStyle = lutCSS(lut, div ? 1 - k / (bh - 1) : 0.14 + 0.86 * (1 - k / (bh - 1))); g.fillRect(bx, m.t + k, 10, 1.5); }
      g.fillStyle = '#a9adb6'; g.textAlign = 'left'; g.fillText(fmt(sc.hi, 2), bx + 14, m.t + 5); g.fillText(fmt(sc.lo, 2), bx + 14, m.t + bh - 5);
      let note = `${QN[q][0]} (${QN[q][1]}) over ${SW[sweep.kx].label.toLowerCase()} and ${SW[sweep.ky].label.toLowerCase()}: ${sweep.done} of ${sweep.total} steps done. Brighter is larger${div ? ' (blue negative, red positive)' : ''}; crossed-out cells ran away.`;
      if (c.max) note += ` Largest ${fmt(c.max.v)} at ${where(c.max)}; smallest ${fmt(c.min.v)} at ${where(c.min)}.`;
      if (c.T !== null) note += ` Orange outline: within ${fmt(st.tol)} % of the desired ${fmt(c.T)} (${c.hits.length} cell${c.hits.length === 1 ? '' : 's'}).`;
      note += sweep.pick ? ` Picked (white outline): ${fmt(sweep.pick.v)} at ${where(sweep.pick)}.` : ' Click a cell to pick it.';
      ctx.cap.textContent = note;
    }};
  }});

  A.addGraph('c-capt', {label: 'Sweep: captured points', group: 'Sweep and optimize', mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div class="scroll"><table class="data"></table></div></div>';
    const t = ctx.stage.querySelector('table'); let list = [];
    t.addEventListener('click', e => { const b = e.target.closest('button'); if (b && list[+b.dataset.n]) useSpot(list[+b.dataset.n]); });
    return {draw() {
      if (!sweep) { t.innerHTML = ''; noSweep(ctx); return; }
      const c = captured(), q = st.swQ, keys = Object.keys(QN);
      list = []; const rowsOut = [];
      const add = (what, p) => { if (!p) return; list.push(p); rowsOut.push(`<tr><td>${what}</td><td>${fmt(p.x)}</td>${sweep.ky ? `<td>${p.y === null ? '–' : fmt(p.y)}</td>` : ''}${keys.map(k => `<td>${p.c ? fmt(p.c[k]) : k === q ? fmt(p.v) : '–'}</td>`).join('')}<td><button type="button" data-n="${list.length - 1}">Use</button></td></tr>`); };
      add('Largest', c.max); add('Smallest', c.min);
      c.hits.slice(0, 12).forEach((p, n) => add(p.between ? `Desired, crossing ${n + 1}` : `Desired, within ${fmt(st.tol)} %`, p));
      if (c.T !== null && !c.hits.length) add('Closest to desired', c.near);
      t.innerHTML = `<tr><th>Captured</th><th>${SW[sweep.kx].label} (${SW[sweep.kx].unit})</th>${sweep.ky ? `<th>${SW[sweep.ky].label} (${SW[sweep.ky].unit})</th>` : ''}${keys.map(k => `<th>${QN[k][0]} (${QN[k][1]})</th>`).join('')}<th></th></tr>` + rowsOut.join('');
      ctx.cap.textContent = `Largest and smallest ${QN[q][0].toLowerCase()} in the sweep${c.T !== null ? `, and where it meets the desired ${fmt(c.T)}` : '. Type a desired value under Sweep and optimize to capture where it is met'}. "Use" moves the settings to that point. A crossing lies between two steps, so only the swept result is known there. Stand-in numbers: the place of an optimum is a trend to test, not a setting to trust.`;
    }};
  }});

  // 7. grid check
  A.addGraph('c-grid', {label: 'Grid check (16, 24, 32 cells)', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div class="scroll"><table class="data"></table></div></div>';
    return {draw() {
      const t = ctx.stage.querySelector('table');
      if (!gridRes || !gridRes.length) { t.innerHTML = ''; ctx.cap.textContent = 'Runs the current settings on 16, 24 and 32 cells per side to 2 ms and compares them, so a mismatch with data can be told apart from grid error. Press "Run the grid check" under Sweep and optimize in the settings (about a minute).'; return; }
      const cols = Object.keys(QN).map(k => [k, `${QN[k][0]} (${QN[k][1]})`]);
      const spread = k => { const v = gridRes.filter(r => !r.failed).map(r => r[k]); return v.length > 1 ? (Math.max(...v) - Math.min(...v)) / Math.abs(v[v.length - 1] || 1) : NaN; };
      t.innerHTML = `<tr><th>Grid</th>${cols.map(c => `<th>${c[1]}</th>`).join('')}</tr>` + gridRes.map(r => `<tr><td>${r.grid}³</td>${cols.map(c => `<td>${r.failed ? 'failed' : fmt(r[c[0]])}</td>`).join('')}</tr>`).join('') +
        (gridRes.length > 1 ? `<tr><th>Spread</th>${cols.map(c => `<th>${fmt(100 * spread(c[0]), 2)} %</th>`).join('')}</tr>` : '');
      ctx.cap.textContent = `Same settings, three grids, each run to 2 ms from a fresh start${gridRes.length < 3 ? ' (still running)' : ''}. The spread is the largest difference between grids relative to the finest one: treat a disagreement with data smaller than this as grid error, not physics.`;
    }};
  }});
  // What validate.js needs from here: the control and result tables and the second copy of the solver.
  A.cmp = {SW, QN, kOf, isLog, usable, runCase, pull, interp, scaleFit, parseTable,
           lock() { if (busy) return false; busy = true; syncUse(); return true; }, unlock() { busy = false; syncUse(); }};
})();
