// species.js -- "Output species": is there carbon or nitrogen in the light coming out of the source?
//
// The solver follows electrons, the working gas's ion and metastable, and Cl- for the Xe/Cl2 mix. It has no
// carbon or nitrogen chemistry, so it cannot PREDICT these species. What this file does instead is the
// experimental half: it holds the wavelengths where carbon and nitrogen carriers are usually looked for,
// and searches the measured spectrum (settings: Measured data) for a peak at each one.
//
// EVERY WAVELENGTH BELOW WAS TYPED FROM MEMORY AND IS MARKED verified: false. The checked source (NIST
// Atomic Spectra Database for atoms and ions, Pearse and Gaydon for molecular band heads) could not be
// reached when this file was written. Check each entry and set verified: true only then.
'use strict';

// el: which element the carrier shows. 'N' nitrogen, 'C' carbon, 'CN' both at once, 'other' neither
// (kept because these sit close to a carbon or nitrogen feature, or say where the species came from).
const OUT_FEATURES = [
  {nm: 315.9, who: 'N₂', what: 'second positive band (1–0)', el: 'N'},
  {nm: 337.1, who: 'N₂', what: 'second positive band (0–0), usually the strongest', el: 'N'},
  {nm: 357.7, who: 'N₂', what: 'second positive band (0–1)', el: 'N'},
  {nm: 380.5, who: 'N₂', what: 'second positive band (0–2)', el: 'N'},
  {nm: 405.9, who: 'N₂', what: 'second positive band (0–3)', el: 'N'},
  {nm: 391.4, who: 'N₂⁺', what: 'first negative band (0–0)', el: 'N'},
  {nm: 427.8, who: 'N₂⁺', what: 'first negative band (0–1)', el: 'N'},
  {nm: 470.9, who: 'N₂⁺', what: 'first negative band (0–2)', el: 'N'},
  {nm: 742.4, who: 'N', what: 'atomic nitrogen line', el: 'N'},
  {nm: 744.2, who: 'N', what: 'atomic nitrogen line', el: 'N'},
  {nm: 746.8, who: 'N', what: 'atomic nitrogen line', el: 'N'},
  {nm: 868.0, who: 'N', what: 'atomic nitrogen line', el: 'N'},
  {nm: 399.5, who: 'N⁺', what: 'nitrogen ion line', el: 'N'},
  {nm: 500.5, who: 'N⁺', what: 'nitrogen ion line', el: 'N'},
  {nm: 567.9, who: 'N⁺', what: 'nitrogen ion line', el: 'N'},
  {nm: 336.0, who: 'NH', what: 'band (nitrogen with hydrogen)', el: 'N'},
  {nm: 237.0, who: 'NO', what: 'gamma band (nitrogen with oxygen)', el: 'N'},
  {nm: 247.9, who: 'NO', what: 'gamma band (nitrogen with oxygen)', el: 'N'},
  {nm: 259.6, who: 'NO', what: 'gamma band (nitrogen with oxygen)', el: 'N'},
  {nm: 247.9, who: 'C', what: 'atomic carbon line', el: 'C'},
  {nm: 833.5, who: 'C', what: 'atomic carbon line', el: 'C'},
  {nm: 909.5, who: 'C', what: 'atomic carbon line', el: 'C'},
  {nm: 940.6, who: 'C', what: 'atomic carbon line', el: 'C'},
  {nm: 283.7, who: 'C⁺', what: 'carbon ion line', el: 'C'},
  {nm: 426.7, who: 'C⁺', what: 'carbon ion line', el: 'C'},
  {nm: 657.8, who: 'C⁺', what: 'carbon ion line', el: 'C'},
  {nm: 723.6, who: 'C⁺', what: 'carbon ion line', el: 'C'},
  {nm: 438.3, who: 'C₂', what: 'Swan band (2–0)', el: 'C'},
  {nm: 473.7, who: 'C₂', what: 'Swan band (1–0)', el: 'C'},
  {nm: 516.5, who: 'C₂', what: 'Swan band (0–0), usually the strongest', el: 'C'},
  {nm: 563.6, who: 'C₂', what: 'Swan band (0–1)', el: 'C'},
  {nm: 431.4, who: 'CH', what: 'band (carbon with hydrogen)', el: 'C'},
  {nm: 483.5, who: 'CO', what: 'Ångström band (carbon with oxygen)', el: 'C'},
  {nm: 519.8, who: 'CO', what: 'Ångström band (carbon with oxygen)', el: 'C'},
  {nm: 561.0, who: 'CO', what: 'Ångström band (carbon with oxygen)', el: 'C'},
  {nm: 359.0, who: 'CN', what: 'violet band (1–0)', el: 'CN'},
  {nm: 387.1, who: 'CN', what: 'violet band (1–1)', el: 'CN'},
  {nm: 388.3, who: 'CN', what: 'violet band (0–0), usually the strongest', el: 'CN'},
  {nm: 421.6, who: 'CN', what: 'violet band (0–1)', el: 'CN'},
  {nm: 308.9, who: 'OH', what: 'band (water vapour)', el: 'other'},
  {nm: 486.1, who: 'H', what: 'hydrogen line (H-beta)', el: 'other'},
  {nm: 656.3, who: 'H', what: 'hydrogen line (H-alpha)', el: 'other'},
  {nm: 777.4, who: 'O', what: 'atomic oxygen line', el: 'other'},
  {nm: 844.6, who: 'O', what: 'atomic oxygen line', el: 'other'},
  {nm: 251.6, who: 'Si', what: 'atomic silicon line (the membrane)', el: 'other'},
  {nm: 288.2, who: 'Si', what: 'atomic silicon line (the membrane)', el: 'other'},
].map(f => Object.assign({verified: false}, f));

const OUT_EL = {N: {name: 'nitrogen', color: 'var(--s1)'}, C: {name: 'carbon', color: 'var(--s3)'}, CN: {name: 'carbon and nitrogen together (CN)', color: 'var(--t3)'}, other: {name: 'other species (water, oxygen, hydrogen, silicon)', color: 'var(--ink-2)'}};
// A peak counts as clear above CLEAR times the noise and weak above WEAK times; a proposal, like every threshold here.
const OUT_RULE = {clear: 5, weak: 3, minWin: 0.8};

const median = a => { if (!a.length) return NaN; const s = Array.from(a).sort((p, q) => p - q), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };
// Noise of a spectrum from its point-to-point differences (robust: lines and bands are a small share of the steps).
function spectrumNoise(y) {
  const d = []; for (let i = 1; i < y.length; i++) d.push(y[i] - y[i - 1]);
  const m = median(d), mad = median(d.map(v => Math.abs(v - m)));
  return mad / 0.6745 / Math.SQRT2;
}
// Search a measured spectrum (xs rising, ys) for a peak at each feature. fwhm: the instrument's resolution in nm.
// "Same place as" reaches half a nanometre past the search window, because bands are wide and these wavelengths are unchecked.
// extra: other lines that could be mistaken for a feature [{nm, who}] (the working gas's own lines, XeCl at 308 nm).
function findOutputSpecies(xs, ys, fwhm, extra) {
  const n = xs.length, win = Math.max(OUT_RULE.minWin, fwhm || 0), wide = Math.max(8, 8 * (fwhm || 0)), noise = n > 4 ? spectrumNoise(ys) : NaN;
  const lower = x => { let a = 0, b = n; while (a < b) { const m = (a + b) >> 1; if (xs[m] < x) a = m + 1; else b = m; } return a; };
  const others = OUT_FEATURES.map(f => ({nm: f.nm, who: f.who})).concat(extra || []);
  const rows = OUT_FEATURES.map(f => {
    const r = Object.assign({}, f, {also: others.filter(o => o.who !== f.who && Math.abs(o.nm - f.nm) <= win + 0.5).map(o => `${o.who} ${o.nm}`).filter((s, i, a) => a.indexOf(s) === i)});
    if (!n || f.nm < xs[0] || f.nm > xs[n - 1]) return Object.assign(r, {state: 'outside'});
    const i0 = lower(f.nm - win), i1 = Math.min(n, lower(f.nm + win + 1e-9));
    if (i1 <= i0) return Object.assign(r, {state: 'gap'});
    let ip = i0; for (let i = i0; i < i1; i++) if (ys[i] > ys[ip]) ip = i;
    const base = median(ys.slice(lower(f.nm - wide), lower(f.nm + wide))), height = ys[ip] - base, snr = noise > 0 ? height / noise : height > 0 ? Infinity : 0;
    // On the slope of a stronger neighbour: the highest point is at the edge of the window and the spectrum keeps rising past it.
    const slope = (ip === i0 && i0 > 0 && ys[i0 - 1] > ys[ip]) || (ip === i1 - 1 && i1 < n && ys[i1] > ys[ip]);
    return Object.assign(r, {at: xs[ip], peak: ys[ip], base, height, snr, slope, state: slope ? 'slope' : snr >= OUT_RULE.clear ? 'clear' : snr >= OUT_RULE.weak ? 'weak' : 'none'});
  });
  // Per carrier: how many of its features in range show a clear peak. One feature alone is not an identification,
  // because another carrier may sit at the same wavelength; two at the right places are much harder to fake.
  const carriers = {};
  for (const r of rows) {
    const c = carriers[r.who] = carriers[r.who] || {who: r.who, el: r.el, inRange: 0, clear: 0, weak: 0, shared: 0};
    if (r.state === 'outside' || r.state === 'gap') continue;
    c.inRange++; if (r.state === 'clear') { c.clear++; if (r.also.length) c.shared++; } else if (r.state === 'weak') c.weak++;
  }
  for (const c of Object.values(carriers)) c.verdict = !c.inRange ? 'outside' : c.clear >= 2 ? 'likely' : c.clear >= 1 ? 'one' : c.weak ? 'weak' : 'none';
  return {rows, carriers, noise, win};
}
// A made-up spectrum for trying the graph: argon-like lines, a nitrogen band system, CN and one carbon line, on noise.
function exampleOutputSpectrum() {
  const peaks = [[337.1, 900], [357.7, 600], [315.9, 300], [380.5, 260], [391.4, 420], [427.8, 150], [388.3, 500], [387.1, 240], [421.6, 120], [516.5, 90], [247.9, 70], [308.9, 350],
                 [696.5, 1000], [706.7, 500], [738.4, 800], [750.4, 1500], [763.5, 1800], [772.4, 900], [794.8, 700], [811.5, 2000], [777.4, 300]];
  let seed = 12345; const rnd = () => { seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; };
  const out = ['# MADE-UP example spectrum, not a measurement', 'wavelength_nm, counts'], w = 1.2, k = 4 * Math.LN2 / (w * w);
  for (let x = 200; x <= 900.001; x += 0.4) {
    let y = 40 + 12 * (rnd() + rnd() + rnd() - 1.5);
    for (const [nm, h] of peaks) { const d = x - nm; if (Math.abs(d) < 6) y += h * Math.exp(-k * d * d); }
    out.push(`${x.toFixed(1)}, ${y.toFixed(1)}`);
  }
  return out.join('\n');
}

if (typeof module !== 'undefined') module.exports = {OUT_FEATURES, OUT_RULE, findOutputSpecies, spectrumNoise, exampleOutputSpectrum};

if (typeof window !== 'undefined' && window.App) (function () {
  const A = window.App, C = A.cmp, st = A.state.cmp, G = 'Theory and data';
  const STATE = {clear: 'clear peak', weak: 'weak peak', none: 'not seen', slope: 'on the side of a stronger line', outside: 'outside your range', gap: 'no points here'};
  const VERDICT = {likely: 'likely present', one: 'one feature only: not enough to say', weak: 'weak hints only', none: 'not seen', outside: 'outside your range'};
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');
  function measured() {
    const rows = C.parseTable(st.spec, 2).sort((a, b) => a[0] - b[0]);
    return {xs: rows.map(r => r[0]), ys: rows.map(r => r[1])};
  }
  function search(src) {
    const m = measured(), g = GASES[src.applied.gas], extra = g.lines.map(l => ({nm: +l[0].toFixed(1), who: g.name.toLowerCase()}));
    if (src.applied.gas === 'Xe') extra.push({nm: 308.0, who: 'XeCl (the 308 nm light)'});
    return Object.assign(findOutputSpecies(m.xs, m.ys, Math.max(0.05, st.fwhm), extra), m);
  }
  const NOTE = 'The simulation has no carbon or nitrogen chemistry, so it does not predict these. Wavelengths are typed from memory and unchecked.';

  A.addGraph('o-spec', {label: 'Output species: carbon and nitrogen', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div></div><div class="calc"><button type="button">Load a made-up example spectrum</button></div></div>';
    const chart = makeChart(ctx.stage.querySelector('.fill > div'), {height: 300, yLabel: 'Intensity (measured units)', xLabel: 'wavelength (nm)'});
    ctx.stage.querySelector('button').addEventListener('click', () => { st.spec = exampleOutputSpectrum(); const t = document.getElementById('cSpec'); if (t) t.value = st.spec.slice(0, 4000); A.invalidate(true); });
    return {draw() {
      const r = search(A.shown()), has = r.xs.length > 4, top = has ? Math.max(...r.ys) : 1;
      // One stick per feature: from the local background up to the peak where one was found, full height where there is no data yet.
      const sticks = el => { const x = [], y = []; for (const f of r.rows) if (f.el === el && (has ? f.state === 'clear' || f.state === 'weak' : f.nm >= 200 && f.nm <= 1000)) { x.push(f.nm, f.nm, f.nm); y.push(has ? f.base : 0, has ? f.peak : 1, NaN); } return {x, y}; };
      const series = has ? [{name: 'measured', color: 'var(--ink)', width: 1.2, x: r.xs, y: r.ys}] : [];
      for (const el of ['N', 'C', 'CN', 'other']) { const s = sticks(el); if (s.x.length) series.push({name: OUT_EL[el].name + (has ? ': peak found' : ''), color: OUT_EL[el].color, width: 2.5, x: s.x, y: s.y}); }
      chart.update({xDomain: has ? [r.xs[0], r.xs[r.xs.length - 1]] : [200, 1000], yDomain: has ? undefined : [0, 1.1], series});
      if (!has) { ctx.cap.textContent = 'No measured spectrum yet: the sticks show where carbon and nitrogen carriers are usually looked for. Load the spectrometer file of the output under Measured data in the settings, then this graph marks the ones your spectrum has. ' + NOTE; return; }
      const c = Object.values(r.carriers), say = el => { const l = c.filter(q => q.el === el && q.verdict === 'likely').map(q => q.who); return l.length ? l.join(', ') : 'none'; };
      ctx.cap.textContent = `${r.xs.length} measured points, peaks searched within ±${fmt(r.win)} nm of each feature and counted from ${OUT_RULE.weak} times the noise. Carriers with two or more clear features: nitrogen ${say('N')}; carbon ${say('C')}; carbon bonded to nitrogen (CN) ${say('CN') === 'none' ? 'none' : 'yes'}. The "Output species: table" graph lists every feature and what else sits at the same wavelength. ${NOTE}`;
    }};
  }});

  A.addGraph('o-table', {label: 'Output species: table', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"></div>';
    const host = ctx.stage.firstChild;
    return {draw() {
      const r = search(A.shown()), has = r.xs.length > 4, c = Object.values(r.carriers);
      const result = f => f.at === undefined ? STATE[f.state] : `${STATE[f.state]}${f.state === 'clear' || f.state === 'weak' ? ` at ${fmt(f.at, 4)} nm, ${fmt(f.height)} above background (${isFinite(f.snr) ? fmt(f.snr, 2) : 'many'} × noise)` : ''}`;
      const group = el => {
        const cs = c.filter(q => q.el === el);
        return `<div class="calc"><h4 style="color:${OUT_EL[el].color}">${esc(OUT_EL[el].name[0].toUpperCase() + OUT_EL[el].name.slice(1))}</h4><table class="data wrap species"><tr><th>Carrier</th><th>Looked for at</th>${has ? '<th>In your spectrum</th>' : ''}<th>Same place as</th></tr>` +
          cs.map(q => r.rows.filter(f => f.who === q.who).map((f, i, all) => `<tr>${i ? '' : `<td rowspan="${all.length}"><b>${esc(q.who)}</b>${has ? `<br><span class="small v-${q.verdict}">${VERDICT[q.verdict]}</span>` : ''}</td>`}<td><b>${f.nm} nm</b><br><span class="small">${esc(f.what)}</span></td>` +
            (has ? `<td class="v-${f.state}">${result(f)}</td>` : '') + `<td>${f.also.length ? esc(f.also.join(', ')) : ''}</td></tr>`).join('')).join('') + '</table></div>';
      };
      host.innerHTML = ['N', 'C', 'CN', 'other'].map(group).join('');
      ctx.cap.textContent = (has ? `Each feature searched in your spectrum (noise ${fmt(r.noise)} in your units). A carrier is called likely only with two or more clear features, because one feature alone may belong to whatever shares its wavelength. ` : 'Where each carrier is looked for. Load the output\'s spectrum under Measured data in the settings to fill in the results. ')
        + 'Nitrogen at the output usually means air reaching the plume, or the nitride membrane; carbon can come from the nanotube source, pump oil or plastics; CN forms where the two meet. ' + NOTE;
    }};
  }});
})();
