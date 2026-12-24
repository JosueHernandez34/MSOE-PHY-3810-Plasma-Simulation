// skin.js -- "skin dose": a teaching and design visual of a plasma device held over skin.
// NOT A TREATMENT OR SAFETY CALCULATOR. The plasma model only gives relative brightness, so the optical
// power is an input (a labelled placeholder until a calibrated measurement exists), and every skin number
// is a stand-in (see skinmodel.js). Adds one settings section and three graphs.
// Needs app.js (window.App), skinmodel.js, uv_lines.js, charts.js.
'use strict';
(function () {
  const A = window.App, G = 'Skin dose (teaching visual)', $ = id => document.getElementById(id);
  const st = A.state.skin = A.state.skin || {};
  const D = {band: 'NB', power: 1, kind: 'point', area: 100, dist: 10, time: 10, tilt: 0, trans: 100, follow: false, ref: 0, limit: '', hold: false, px: 0, py: 0};
  for (const k of Object.keys(D)) if (!(k in st)) st[k] = D[k];
  const mid = b => (SKIN_BANDS[b].lo + SKIN_BANDS[b].hi) / 2, bright = () => { const c = A.cur; return c ? c.lines.reduce((s, v) => s + v, 0) : 0; };

  // Everything the graphs need, from the settings. Lengths in metres, power in watts, dose in mJ/cm².
  function now() {
    const b = bright(), follow = st.follow && st.ref > 0 && b > 0 ? b / st.ref : 1;
    const o = {power: Math.max(0, st.power) * 1e-3 * follow, kind: st.kind, area: Math.max(1, st.area) * 1e-6, dist: Math.max(0.5, st.dist) * 1e-3, tilt: Math.min(85, Math.max(0, st.tilt)) * Math.PI / 180, trans: Math.min(100, Math.max(0, st.trans)) / 100};
    const E0 = skinIrradiance(o), lim = st.limit === '' || !isFinite(Number(st.limit)) ? null : Math.max(0, Number(st.limit));
    const asked = Math.max(0, st.time), full = skinDose(E0, asked) * 0.1, over = lim !== null && full > lim, time = over && st.hold ? lim / (E0 * 0.1) : asked;
    return {o, E0, follow, lim, over, held: over && st.hold, asked, time, dose: skinDose(E0, time) * 0.1, at: (x, y) => skinDose(skinIrradiance(o, x, y), time) * 0.1};
  }

  A.onBoot(() => {
    A.addSection('secSkin', 'Skin dose (not a treatment or safety calculator)', `
      <p class="small"><b>A teaching and design visual only.</b> It shows how light from a device would spread over and into skin if the numbers below were true. Every number is a stand-in until measured; nothing here says what is safe or effective for a person.</p>
      <label class="f small">Wavelength band<select id="kBand">${Object.keys(SKIN_BANDS).map(k => `<option value="${k}">${SKIN_BANDS[k].label}</option>`).join('')}</select></label>
      <div class="two">
        <label class="f small">Optical power in the band (mW)<input type="text" id="kPower" inputmode="decimal"></label>
        <label class="f small">Source<select id="kKind"><option value="point">Small (falls as 1/distance²)</option><option value="wide">Wide and flat (even over its area)</option></select></label>
        <label class="f small">Emitting area (mm²)<input type="text" id="kArea" inputmode="decimal"></label>
        <label class="f small">Distance to the skin (mm)<input type="text" id="kDist" inputmode="decimal"></label>
        <label class="f small">Exposure time (s)<input type="text" id="kTime" inputmode="decimal"></label>
        <label class="f small">Tilt of the skin (degrees)<input type="text" id="kTilt" inputmode="decimal"></label>
        <label class="f small">Window transmission (%)<input type="text" id="kTrans" inputmode="decimal"></label>
        <label class="f small">Dose limit for this band (mJ/cm²)<input type="text" id="kLimit" inputmode="decimal" placeholder="none"></label>
      </div>
      <button type="button" id="kUse308">Take the 308 nm power from the plasma model</button>
      <p class="small">The power is a placeholder: the plasma model gives relative brightness only, so the device's measured optical power per band has to be typed in.</p>
      <label class="check"><input type="checkbox" id="kFollow"><span>Let the power follow the plasma's brightness. <span class="small">Scales the power by the model's total line brightness at the probe, relative to the moment this box was ticked.</span></span></label>
      <label class="check"><input type="checkbox" id="kHold"><span>Hold the exposure at the limit. <span class="small">Cuts the exposure time in this model so the band stays at its limit. It limits the model only, not real hardware.</span></span></label>
      <p class="small" id="kNote"></p>
      <p class="small"><b>Open questions for Dr. Masoud:</b> the device's measured spectrum and optical power; the real working distance and exposure time; which skin optics source to use for the layer numbers.</p>`);
    const bind = (id, key, num) => { const el = $(id); el.value = st[key]; el.addEventListener(el.tagName === 'SELECT' ? 'change' : 'input', () => { const v = num ? Number(el.value) : el.value; if (num && (!isFinite(v) || el.value.trim() === '')) { el.setAttribute('aria-invalid', 'true'); return; } el.setAttribute('aria-invalid', 'false'); st[key] = v; A.invalidate(true); }); };
    bind('kBand', 'band'); bind('kPower', 'power', true); bind('kKind', 'kind'); bind('kArea', 'area', true); bind('kDist', 'dist', true); bind('kTime', 'time', true); bind('kTilt', 'tilt', true); bind('kTrans', 'trans', true);
    $('kLimit').value = st.limit; $('kLimit').addEventListener('input', e => { const ok = e.target.value.trim() === '' || isFinite(Number(e.target.value)); e.target.setAttribute('aria-invalid', String(!ok)); if (ok) { st.limit = e.target.value.trim(); A.invalidate(true); } });
    $('kFollow').checked = st.follow; $('kFollow').addEventListener('change', e => { st.follow = e.target.checked; st.ref = bright(); A.invalidate(true); });
    $('kUse308').addEventListener('click', () => { const c = A.cur, w = c ? c.uv || 0 : 0; if (!(w > 0)) { $('kNote').textContent = 'The model gives no 308 nm light right now: pick Xe and add chlorine under Gas and plate, then run.'; return; }
      st.band = 'NB'; st.kind = 'point'; st.power = +(w * 1e3).toPrecision(3); $('kBand').value = 'NB'; $('kKind').value = 'point'; $('kPower').value = st.power; A.invalidate(true); });
    $('kHold').checked = st.hold; $('kHold').addEventListener('change', e => { st.hold = e.target.checked; A.invalidate(true); });
    A.chips = () => { const n = now(); return n.over ? `<span class="chip">${n.held ? 'Skin model: exposure held at the band limit' : 'Skin model: band dose is over its limit'}</span>` : ''; };
    A.on('draw', () => { const n = now(), el = $('kNote'); if (!el || !$('secSkin').open) return;
      el.textContent = n.lim === null ? 'No dose limit set for this band.' : n.held ? `Limit reached: the exposure is cut from ${fmt(n.asked)} s to ${fmt(n.time)} s in this model.` : n.over ? `Over the limit: ${fmt(skinDose(n.E0, n.asked) * 0.1)} mJ/cm² against ${fmt(n.lim)} mJ/cm². Tick the box above to hold it.` : `Within the limit: ${fmt(n.dose)} of ${fmt(n.lim)} mJ/cm².`;
      el.classList.toggle('flag', n.over && !n.held); });
  });

  // 1. the scene: device, gap and layered skin, with the dose map on the surface and a depth cut on the front face
  A.addGraph('skin-scene', {label: 'Skin: device over skin', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<canvas class="map" aria-label="Device over a block of skin, with the dose on the surface. Click the surface to move the readout point."></canvas>';
    const cv = ctx.stage.querySelector('canvas'), HALF = 0.015; let geo = null;      // the block of skin shown is 30 mm square
    cv.addEventListener('click', e => {
      if (!geo) return; const r = cv.getBoundingClientRect(), sx = e.clientX - r.left - geo.ox, sy = e.clientY - r.top - geo.oy;
      const v = -sy / geo.ey[1], u = (sx - v * geo.ey[0]) / geo.ex[0];           // undo the oblique projection of the top face
      if (Math.abs(u) <= 1 && Math.abs(v) <= 1) { st.px = u * HALF; st.py = v * HALF; A.invalidate(true); }
    });
    return {draw() {
      const dpr = Math.min(window.devicePixelRatio || 1, 2), W = cv.clientWidth, H = cv.clientHeight; if (!W) return;
      if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
      const g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
      const n = now(), s = Math.min(W / 3.3, 150), ex = [s, 0], ey = [s * 0.5, -s * 0.42], ox = W / 2 - 8, oy = H * 0.56, slab = 78;
      geo = {ex, ey, ox, oy};
      const P = (u, v, z) => [ox + u * ex[0] + v * ey[0], oy + u * ex[1] + v * ey[1] + (z || 0)];       // u, v in -1..1 across the block; z in pixels down
      const N = 22, peak = Math.max(n.at(0, 0), 1e-300), lut = LUTS.amber;
      for (let j = N - 1; j >= 0; j--) for (let i = 0; i < N; i++) {                                    // dose map on the surface
        const u0 = -1 + 2 * i / N, v0 = -1 + 2 * j / N, du = 2 / N, d = n.at((u0 + du / 2) * HALF, (v0 + du / 2) * HALF);
        g.fillStyle = lutCSS(lut, 0.1 + 0.9 * Math.pow(d / peak, 0.5)); g.beginPath();
        [[u0, v0], [u0 + du, v0], [u0 + du, v0 + du], [u0, v0 + du]].forEach((q, k) => { const p = P(q[0], q[1]); k ? g.lineTo(p[0], p[1]) : g.moveTo(p[0], p[1]); }); g.fill();
      }
      // front and side faces: the three layers (not to scale), shaded by how much of the surface dose is left
      const cuts = [0, 0.16, 0.42, 1], face = (a, b) => {
        for (let l = 0; l < 3; l++) for (let k = 0; k < 6; k++) {
          const f0 = cuts[l] + (cuts[l + 1] - cuts[l]) * k / 6, f1 = cuts[l] + (cuts[l + 1] - cuts[l]) * (k + 1) / 6, top = SKIN_LAYERS.slice(0, l).reduce((t, q) => t + q.t, 0);
          const left = skinDepthFactor(st.band, top + SKIN_LAYERS[l].t * (k + 0.5) / 6);
          g.fillStyle = lutCSS(lut, 0.06 + 0.5 * left); g.beginPath();
          [[a, f0], [b, f0], [b, f1], [a, f1]].forEach((q, m) => { const p = P(q[0][0], q[0][1], q[1] * slab); m ? g.lineTo(p[0], p[1]) : g.moveTo(p[0], p[1]); }); g.fill();
        }
        g.strokeStyle = 'rgba(255,255,255,.35)'; for (const c of cuts) { const p0 = P(a[0], a[1], c * slab), p1 = P(b[0], b[1], c * slab); g.beginPath(); g.moveTo(p0[0], p0[1]); g.lineTo(p1[0], p1[1]); g.stroke(); }
      };
      face([-1, -1], [1, -1]); face([1, -1], [1, 1]);
      g.font = '11px Geist, system-ui, sans-serif'; g.textBaseline = 'middle'; g.textAlign = 'left';
      SKIN_LAYERS.forEach((l, k) => { const p = P(-1, -1, (cuts[k] + cuts[k + 1]) / 2 * slab), t = `${l.name}, ${fmt(l.t * 1e6)} µm`; g.fillStyle = 'rgba(11,12,14,.72)'; g.fillRect(p[0] + 4, p[1] - 6, g.measureText(t).width + 8, 12); g.fillStyle = '#eceded'; g.fillText(t, p[0] + 8, p[1] + 0.5); });
      g.fillStyle = '#a9adb6';
      // the device above the spot, at a height that follows the distance, and its light
      const c0 = P(0, 0), hgt = Math.min(oy - 44, 26 + n.o.dist * 1e3 * 5.5), dw = n.o.kind === 'wide' ? Math.min(1, Math.sqrt(n.o.area) / 2 / HALF) : 0.1;
      const a = P(-dw, 0), b = P(dw, 0), spread = n.o.kind === 'wide' ? dw : Math.min(1, n.o.dist / HALF);
      const grad = g.createLinearGradient(0, c0[1] - hgt, 0, c0[1]); grad.addColorStop(0, 'rgba(255,214,120,.5)'); grad.addColorStop(1, 'rgba(255,214,120,.05)');
      g.fillStyle = grad; g.beginPath(); g.moveTo(a[0], c0[1] - hgt); g.lineTo(b[0], c0[1] - hgt); const r1 = P(spread, 0), l1 = P(-spread, 0); g.lineTo(r1[0], r1[1]); g.lineTo(l1[0], l1[1]); g.fill();
      g.fillStyle = '#c9ccd2'; g.fillRect(a[0] - 4, c0[1] - hgt - 26, b[0] - a[0] + 8, 26); g.fillStyle = '#0b0c0e'; g.textAlign = 'center'; if (b[0] - a[0] > 40) g.fillText('device', c0[0], c0[1] - hgt - 13);
      g.strokeStyle = '#a9adb6'; g.fillStyle = '#a9adb6'; const dx = Math.max(b[0], r1[0]) + 16; g.beginPath(); g.moveTo(dx, c0[1] - hgt); g.lineTo(dx, c0[1]); g.moveTo(dx - 4, c0[1] - hgt); g.lineTo(dx + 4, c0[1] - hgt); g.moveTo(dx - 4, c0[1]); g.lineTo(dx + 4, c0[1]); g.stroke();
      g.textAlign = 'left'; g.fillText(`${fmt(n.o.dist * 1e3)} mm`, dx + 7, c0[1] - hgt / 2);
      const pr = P(st.px / HALF, st.py / HALF); g.strokeStyle = '#fff'; g.lineWidth = 1.5; g.beginPath(); g.arc(pr[0], pr[1], 5, 0, 2 * Math.PI); g.moveTo(pr[0] - 9, pr[1]); g.lineTo(pr[0] + 9, pr[1]); g.moveTo(pr[0], pr[1] - 9); g.lineTo(pr[0], pr[1] + 9); g.stroke(); g.lineWidth = 1;
      const bx = 14, by = 14; for (let k = 0; k < 90; k++) { g.fillStyle = lutCSS(lut, 0.1 + 0.9 * Math.sqrt(k / 89)); g.fillRect(bx + k, by + 14, 1.5, 7); }
      g.fillStyle = '#a9adb6'; g.fillText('dose on the surface (mJ/cm²)', bx, by + 4); g.fillText('0', bx, by + 32); g.textAlign = 'right'; g.fillText(fmt(n.at(0, 0), 2), bx + 90, by + 32);
      const d = n.at(st.px, st.py), basal = d * skinDepthFactor(st.band, SKIN_BASAL);
      ctx.cap.textContent = `Teaching visual, not a treatment or safety calculator. ${SKIN_BANDS[st.band].label}, ${fmt(n.o.power * 1e3)} mW${n.follow !== 1 ? ' (following the plasma)' : ''}, ${fmt(n.time)} s${n.held ? ' (held at the limit)' : ''}. At the marked point, ${fmt(Math.hypot(st.px, st.py) * 1e3)} mm from the centre: ${fmt(d)} mJ/cm² on the surface, ${fmt(basal)} mJ/cm² at the basal layer where melanocytes sit. A 30 mm block is shown; layers are not to scale. Click the surface to move the point.`;
    }};
  }});

  // 2. dose against depth, one line per band
  const BAND_COLOR = {UVC: 'var(--t3)', UVB: 'var(--s1)', NB: 'var(--s2)', UVA: 'var(--s3)'};
  A.chartGraph('skin-depth', 'Skin: dose against depth', G, {xLog: true, yLog: true, decades: 6, yLabel: 'Dose (mJ/cm²)', xLabel: 'depth below the surface (µm)', endLabels: true}, (src, ctx) => {
    const n = now(), d0 = n.at(st.px, st.py), xs = Array.from({length: 200}, (_, i) => 1 * Math.pow(2000, i / 199));
    ctx.cap.textContent = `How the dose at the marked point dies away with depth: exponential decay in each layer, with one stand-in depth per layer and band. The thick line is the chosen band; the others show the same surface dose in another band. At the basal layer (${fmt(SKIN_BASAL * 1e6)} µm) ${fmt(100 * skinDepthFactor(st.band, SKIN_BASAL), 2)} % is left. Layer numbers are placeholders until a skin optics source is chosen.`;
    return {xDomain: [1, 2000], marks: [{x: SKIN_LAYERS[0].t * 1e6, label: 'stratum corneum ends'}, {x: SKIN_BASAL * 1e6, label: 'basal layer (melanocytes)', row: 2}],
      series: Object.keys(SKIN_BANDS).map(b => ({name: SKIN_BANDS[b].label, short: b === 'NB' ? '308–311' : b, color: BAND_COLOR[b], width: b === st.band ? 3 : 1.5, x: xs, y: xs.map(z => d0 * skinDepthFactor(b, z * 1e-6))}))};
  });

  // 3. the erythema action curve and what the dose amounts to
  A.chartGraph('skin-action', 'Skin: sunburn weighting by wavelength', G, {yLog: true, decades: 5, yLabel: 'Weight for reddening skin (1 at 298 nm)', xLabel: 'wavelength (nm)'}, (src, ctx) => {
    const n = now(), B = SKIN_BANDS[st.band], xs = Array.from({length: 301}, (_, i) => 250 + i * 0.5), lam = mid(st.band), d = n.at(st.px, st.py) * 10;      // J/m²
    const lines = (UV_LINES[src.applied.gas] || []).concat(UV_LINES.impurities).filter(l => l.nm >= 250 && l.nm <= 400);
    ctx.cap.textContent = `The erythema (sunburn) action curve: how strongly each wavelength reddens skin, as an illustration and not a patient prediction. The chosen band (${B.lo} to ${B.hi} nm) weighs ${fmt(erythemaWeight(lam), 2)} at its middle, so the dose at the marked point counts as ${fmt(skinSED(d, lam), 2)} standard erythema doses (1 SED = 100 J/m² weighted). Shaded reference: ${SKIN_REF.lo} to ${SKIN_REF.hi} nm, the band used in vitiligo phototherapy. Ultraviolet features listed for this gas and for air or water impurities: ${lines.length ? lines.map(l => `${l.nm} nm ${l.what}`).join(', ') : 'none entered'} (all unverified).`;
    return {xDomain: [250, 400], marks: [{x: B.lo, label: `${st.band === 'NB' ? '308–311' : st.band} band`, color: 'var(--accent)'}, {x: B.hi, label: '', color: 'var(--accent)'}, {x: SKIN_REF.lo, label: 'vitiligo reference 308–311 nm', row: 1}, {x: SKIN_REF.hi, label: '', row: 1}],
      series: [{name: 'erythema action curve (CIE form, unverified)', color: 'var(--ink)', x: xs, y: xs.map(erythemaWeight)}]};
  });
})();
