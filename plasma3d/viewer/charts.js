// charts.js -- drawing helpers for the viewer: number formatting, colour ramps, one
// SVG line chart used by every curve on the page, and the 2D slice drawn on a canvas.
// No physics here.
'use strict';

const SUPER = {'-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹'};
const sup = n => String(n).split('').map(c => SUPER[c] || c).join('');
// 3 significant figures; powers of ten written out for very large and very small numbers.
function fmt(v, digits) {
  digits = digits || 3;
  if (v === null || v === undefined || !isFinite(v)) return '–';
  if (v === 0) return '0';
  const a = Math.abs(v), sign = v < 0 ? '−' : '';
  if (a >= 1e4 || a < 1e-2) {
    let e = Math.floor(Math.log10(a)), m = a / Math.pow(10, e);
    if (+m.toFixed(digits - 1) >= 10) { m /= 10; e += 1; }
    return `${sign}${m.toFixed(digits - 1)}×10${sup(e)}`;
  }
  return sign + String(+a.toPrecision(digits));
}
// Axis tick label: as short as the value allows.
function fmtTick(v) {
  if (v === 0) return '0';
  const a = Math.abs(v), sign = v < 0 ? '−' : '';
  if (a >= 1e4 || a < 1e-2) { let e = Math.floor(Math.log10(a) + 1e-9), m = +(a / Math.pow(10, e)).toPrecision(3); if (m >= 10) { m /= 10; e += 1; } return `${sign}${m === 1 ? '' : m + '×'}10${sup(e)}`; }
  return sign + String(+a.toPrecision(4));
}
function linTicks(lo, hi, n) {
  if (!(hi > lo)) return [lo];
  const raw = (hi - lo) / Math.max(n, 1), p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p;
  const step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p, out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}
function logTicks(lo, hi) {
  const a = Math.ceil(Math.log10(lo) - 1e-9), b = Math.floor(Math.log10(hi) + 1e-9), every = Math.max(1, Math.ceil((b - a + 1) / 6)), out = [];
  for (let e = a; e <= b; e += every) out.push(Math.pow(10, e));
  return out;
}

// ---- colour ramps (256 entries, RGBA) -------------------------------------------------
function makeLUT(stops) {
  const lut = new Uint8Array(1024);
  for (let i = 0; i < 256; i++) {
    const t = i / 255; let k = 0;
    while (k < stops.length - 2 && t > stops[k + 1][0]) k++;
    const [t0, c0] = stops[k], [t1, c1] = stops[k + 1], f = Math.min(1, Math.max(0, (t - t0) / (t1 - t0)));
    for (let c = 0; c < 3; c++) lut[4 * i + c] = Math.round(c0[c] + (c1[c] - c0[c]) * f);
    lut[4 * i + 3] = 255;
  }
  return lut;
}
const INK = [10, 12, 16];
// One hue per ramp, dark to bright (they are only ever drawn on the dark screen).
const LUTS = {
  blue:   makeLUT([[0, INK], [0.3, [16, 48, 110]],  [0.65, [51, 140, 237]],  [1, [222, 240, 255]]]),
  orange: makeLUT([[0, INK], [0.3, [105, 38, 8]],   [0.65, [231, 102, 36]],  [1, [255, 236, 212]]]),
  aqua:   makeLUT([[0, INK], [0.3, [0, 70, 60]],    [0.65, [0, 168, 136]],   [1, [210, 255, 242]]]),
  violet: makeLUT([[0, INK], [0.3, [52, 36, 120]],  [0.65, [152, 135, 239]], [1, [238, 232, 255]]]),
  amber:  makeLUT([[0, INK], [0.3, [96, 62, 0]],    [0.65, [210, 142, 5]],   [1, [255, 246, 205]]]),
  // two hues around a neutral grey middle: blue = negative, red = positive
  diverging: makeLUT([[0, [150, 205, 255]], [0.22, [51, 140, 237]], [0.5, [46, 49, 56]], [0.78, [235, 98, 99]], [1, [255, 200, 190]]]),
};
const lutCSS = (lut, t) => { const i = 4 * Math.round(255 * Math.min(1, Math.max(0, t))); return `rgb(${lut[i]},${lut[i + 1]},${lut[i + 2]})`; };

// Map a field to 0..1 for colouring. kind 'log': three decades below the largest value;
// 'div': symmetric about zero; 'lin': zero to the largest value.
function makeScale(arr, kind) {
  let hi = 0;
  for (let i = 0; i < arr.length; i++) { const a = Math.abs(arr[i]); if (a > hi && isFinite(a)) hi = a; }
  if (kind === 'div') { if (!(hi > 0)) hi = 1; return {kind, lo: -hi, hi, norm: v => 0.5 + 0.5 * v / hi, ticks: [-hi, 0, hi]}; }
  if (kind === 'lin') { if (!(hi > 0)) hi = 1; return {kind, lo: 0, hi, norm: v => v / hi, ticks: [0, hi / 2, hi]}; }
  if (!(hi > 0)) hi = 1;
  const lo = hi / 1e3, L = Math.log(hi / lo);
  return {kind, lo, hi, norm: v => v > lo ? Math.log(v / lo) / L : 0, ticks: [lo, Math.sqrt(lo * hi), hi]};
}

// ---- SVG line chart --------------------------------------------------------------------
// makeChart(host, opt) -> {update(data)}.
//   opt:  height, xLog, yLog, xLabel, yLabel, endLabels, fx, fy (formatters), onClick(x), decades (log-y span shown)
//   data: series [{name, color, dash, x[], y[], width}] (points: true draws dots, with err[] as error bars), xDomain, yDomain,
//         marks [{x, label, color, dash}] (vertical rules), cursor (x of a marker rule), note
// Identity is never colour alone: a legend above (2+ series), and names at the line ends when endLabels is set.
function makeChart(host, opt) {
  opt = Object.assign({height: 170, fx: fmt, fy: fmt, tx: fmtTick, ty: fmtTick, decades: 6}, opt);
  host.classList.add('chart');
  host.innerHTML = '<div class="legend"></div><div class="plot"><svg role="img"></svg><div class="tip" hidden></div></div>';
  const legend = host.querySelector('.legend'), svg = host.querySelector('svg'), tip = host.querySelector('.tip'), plot = host.querySelector('.plot');
  let data = null, geo = null, hoverPx = null;
  const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');

  function layout() {
    const W = Math.max(240, plot.clientWidth || 320), H = opt.height;
    const m = {l: 56, r: opt.endLabels ? 78 : 16, t: 8, b: 34};
    let xs = data.xDomain, ys = data.yDomain;
    if (!xs) { let a = Infinity, b = -Infinity; for (const s of data.series) for (const v of s.x) { if (opt.xLog && !(v > 0)) continue; if (v < a) a = v; if (v > b) b = v; } xs = a < b ? [a, b] : [0, 1]; }
    if (!ys) {
      let a = Infinity, b = -Infinity;
      for (const s of data.series) for (const v of s.y) { if (!isFinite(v) || (opt.yLog && !(v > 0))) continue; if (v < a) a = v; if (v > b) b = v; }
      if (!(a <= b)) { a = opt.yLog ? 1 : 0; b = opt.yLog ? 10 : 1; }
      if (opt.yLog) { b = Math.pow(10, Math.ceil(Math.log10(b) - 1e-9)); a = Math.max(Math.pow(10, Math.floor(Math.log10(a) + 1e-9)), b / Math.pow(10, opt.decades)); if (a >= b) a = b / 10; }
      else { if (a === b) { a -= Math.abs(a) * 0.1 + 1e-12; b += Math.abs(b) * 0.1 + 1e-12; } const pad = (b - a) * 0.06; if (a >= 0 && a - pad < 0) a = 0; else a -= pad; b += pad; }
      ys = [a, b];
    }
    const tx = v => opt.xLog ? Math.log(v / xs[0]) / Math.log(xs[1] / xs[0]) : (v - xs[0]) / (xs[1] - xs[0]);
    const ty = v => opt.yLog ? Math.log(v / ys[0]) / Math.log(ys[1] / ys[0]) : (v - ys[0]) / (ys[1] - ys[0]);
    return {W, H, m, xs, ys, px: v => m.l + tx(v) * (W - m.l - m.r), py: v => H - m.b - ty(v) * (H - m.t - m.b),
            inv: p => { const f = (p - m.l) / (W - m.l - m.r); return opt.xLog ? xs[0] * Math.pow(xs[1] / xs[0], f) : xs[0] + f * (xs[1] - xs[0]); }};
  }
  function path(s, g) {
    let d = '', pen = false;
    for (let i = 0; i < s.x.length; i++) {
      const x = s.x[i], y = s.y[i];
      if (!isFinite(y) || (opt.yLog && !(y >= g.ys[0])) || (opt.xLog && !(x > 0)) || x < g.xs[0] || x > g.xs[1]) { pen = false; continue; }
      const Y = Math.min(g.H - g.m.b, Math.max(g.m.t, g.py(Math.max(y, opt.yLog ? g.ys[0] : -Infinity))));
      d += (pen ? 'L' : 'M') + g.px(x).toFixed(1) + ' ' + Y.toFixed(1);
      pen = true;
    }
    return d;
  }
  function draw() {
    if (!data) return;
    const g = geo = layout(), {W, H, m} = g;
    let h = '';
    const xt = opt.xLog ? logTicks(g.xs[0], g.xs[1]) : linTicks(g.xs[0], g.xs[1], W < 380 ? 4 : 6);
    const yt = opt.yLog ? logTicks(g.ys[0], g.ys[1]) : linTicks(g.ys[0], g.ys[1], 4);
    const p10 = v => { const e = Math.round(Math.log10(v)); return e === 0 ? '1' : e === 1 ? '10' : '10' + sup(e); };      // log axes: ticks are whole powers of ten
    for (const v of yt) { const y = g.py(v).toFixed(1); h += `<line class="grid" x1="${m.l}" x2="${W - m.r}" y1="${y}" y2="${y}"/><text class="tick" x="${m.l - 6}" y="${y}" text-anchor="end" dominant-baseline="middle">${esc(opt.yLog ? p10(v) : opt.ty(v))}</text>`; }
    for (const v of xt) { const x = g.px(v).toFixed(1); h += `<line class="tickmark" x1="${x}" x2="${x}" y1="${H - m.b}" y2="${H - m.b + 4}"/><text class="tick" x="${x}" y="${H - m.b + 15}" text-anchor="middle">${esc(opt.xLog ? p10(v) : opt.tx(v))}</text>`; }
    h += `<line class="axis" x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}"/>`;
    if (opt.xLabel) h += `<text class="label" x="${(m.l + W - m.r) / 2}" y="${H - 3}" text-anchor="middle">${esc(opt.xLabel)}</text>`;
    for (const k of data.marks || []) {
      if (!(k.x >= g.xs[0] && k.x <= g.xs[1])) continue;
      const x = g.px(k.x).toFixed(1), right = g.px(k.x) > (m.l + W - m.r) / 2;
      h += `<line class="mark" x1="${x}" x2="${x}" y1="${m.t}" y2="${H - m.b}" style="stroke:${k.color || 'var(--ink-2)'}" stroke-dasharray="${k.dash || '3 3'}"/>`;
      if (k.label) h += `<text class="marklabel" x="${+x + (right ? -4 : 4)}" y="${m.t + 9 + 11 * (k.row || 0)}" text-anchor="${right ? 'end' : 'start'}">${esc(k.label)}</text>`;
    }
    const ends = [];
    for (const s of data.series) {
      if (s.points) {                    // measured points: dots, no line
        for (let i = 0; i < s.x.length; i++) { const X = s.x[i], Y = s.y[i]; if (isFinite(Y) && X >= g.xs[0] && X <= g.xs[1] && (!opt.yLog || Y >= g.ys[0]) && (!opt.xLog || X > 0)) h += (s.err && s.err[i] > 0 ? `<line x1="${g.px(X).toFixed(1)}" x2="${g.px(X).toFixed(1)}" y1="${g.py(Math.max(Y - s.err[i], g.ys[0])).toFixed(1)}" y2="${g.py(Math.min(Y + s.err[i], g.ys[1])).toFixed(1)}" style="stroke:${s.color}" stroke-width="1.5"/>` : '') + `<circle cx="${g.px(X).toFixed(1)}" cy="${g.py(Y).toFixed(1)}" r="3.5" style="fill:${s.color};stroke:var(--surface)" stroke-width="1.5"/>`; }
      } else h += `<path d="${path(s, g)}" fill="none" style="stroke:${s.color}" stroke-width="${s.width || 2}" stroke-linejoin="round" stroke-linecap="round" ${s.dash ? `stroke-dasharray="${s.dash}"` : ''}/>`;
      if (opt.endLabels) for (let i = s.x.length - 1; i >= 0; i--) if (isFinite(s.y[i]) && (!opt.yLog || s.y[i] > 0) && s.x[i] <= g.xs[1]) { ends.push({name: s.short || s.name, x: g.px(s.x[i]), y: Math.min(H - m.b, Math.max(m.t, g.py(Math.max(s.y[i], opt.yLog ? g.ys[0] : -Infinity)))), color: s.color}); break; }
    }
    ends.sort((a, b) => a.y - b.y);
    for (let i = 1; i < ends.length; i++) if (ends[i].y - ends[i - 1].y < 12) ends[i].y = ends[i - 1].y + 12;      // keep end labels apart
    for (const e of ends) h += `<circle cx="${e.x.toFixed(1)}" cy="${e.y.toFixed(1)}" r="3" style="fill:${e.color}"/><text class="endlabel" x="${(e.x + 7).toFixed(1)}" y="${e.y.toFixed(1)}" dominant-baseline="middle">${esc(e.name)}</text>`;
    if (data.cursor !== undefined && data.cursor !== null && data.cursor >= g.xs[0] && data.cursor <= g.xs[1]) { const x = g.px(data.cursor).toFixed(1); h += `<line class="cursor" x1="${x}" x2="${x}" y1="${m.t}" y2="${H - m.b}"/>`; }
    h += '<g class="hov"></g>';
    svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.setAttribute('width', W); svg.setAttribute('height', H);
    svg.setAttribute('aria-label', opt.title || opt.yLabel || 'chart');
    svg.innerHTML = h;
    legend.innerHTML = (opt.yLabel ? `<span class="ylabel">${esc(opt.yLabel)}</span>` : '') +
      (data.series.length > 1 ? data.series.map(s => `<span class="key"><svg width="18" height="8">${s.points ? `<circle cx="9" cy="4" r="3.5" style="fill:${s.color}"/>` : `<line x1="1" x2="17" y1="4" y2="4" style="stroke:${s.color}" stroke-width="2.5" ${s.dash ? `stroke-dasharray="${s.dash}"` : ''}/>`}</svg>${esc(s.name)}</span>`).join('') : '');
    hover();
  }
  function hover() {
    const layer = svg.querySelector('.hov');
    if (!layer || !geo) return;
    if (hoverPx === null || !data.series.length) { layer.innerHTML = ''; tip.hidden = true; return; }
    const g = geo, xv = g.inv(Math.min(g.W - g.m.r, Math.max(g.m.l, hoverPx)));
    let rows = '', xs = null, dots = '';
    for (const s of data.series) {
      let best = -1, bd = Infinity;
      for (let i = 0; i < s.x.length; i++) { const d = Math.abs((opt.xLog ? Math.log(s.x[i] / xv) : s.x[i] - xv)); if (d < bd && isFinite(s.y[i])) { bd = d; best = i; } }
      if (best < 0) continue;
      if (xs === null) xs = s.x[best];
      rows += `<div><i style="background:${s.color}"></i>${esc(s.short || s.name)} <b>${esc(opt.fy(s.y[best]))}</b></div>`;
      if (!opt.yLog || s.y[best] >= g.ys[0]) dots += `<circle cx="${g.px(s.x[best]).toFixed(1)}" cy="${g.py(s.y[best]).toFixed(1)}" r="4" style="fill:${s.color};stroke:var(--surface)" stroke-width="2"/>`;
    }
    if (xs === null) { layer.innerHTML = ''; tip.hidden = true; return; }
    const X = g.px(xs);
    layer.innerHTML = `<line class="cross" x1="${X.toFixed(1)}" x2="${X.toFixed(1)}" y1="${g.m.t}" y2="${g.H - g.m.b}"/>` + dots;
    tip.innerHTML = `<div class="tx">${esc(opt.xTip ? opt.xTip(xs) : (opt.xLabel ? opt.xLabel + ': ' : '') + opt.fx(xs))}</div>` + rows;
    tip.hidden = false;
    const left = X > g.W / 2;
    tip.style.left = left ? '' : (X + 12) + 'px'; tip.style.right = left ? (g.W - X + 12) + 'px' : '';
    tip.style.top = g.m.t + 'px';
  }
  const local = e => e.clientX - svg.getBoundingClientRect().left;
  svg.addEventListener('pointermove', e => { hoverPx = local(e); hover(); });
  svg.addEventListener('pointerleave', () => { hoverPx = null; hover(); });
  svg.addEventListener('click', e => { if (opt.onClick && geo) opt.onClick(geo.inv(local(e))); });
  if (opt.onClick) svg.style.cursor = 'crosshair';
  return {update(d) { data = d; draw(); }, redraw: draw};
}

// ---- 2D slice on a canvas --------------------------------------------------------------
// sl: {data (nh*nv, row v, column h), nh, nv, hName, vName, L (box edge, m)}. Cells are drawn as
// they are (no smoothing). Returns the plot rectangle in CSS pixels, for hit testing.
function drawSlice(canvas, sl, o) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2), W = canvas.clientWidth, H = canvas.clientHeight;
  if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) { canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr); }
  const c = canvas.getContext('2d');
  c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, W, H);
  const barW = 12, m = {l: 46, r: 16 + barW + 62, t: 14, b: 38};
  const side = Math.max(60, Math.min(W - m.l - m.r, H - m.t - m.b)), x0 = m.l + (W - m.l - m.r - side) / 2, y0 = m.t;
  const off = drawSlice.off || (drawSlice.off = document.createElement('canvas'));
  off.width = sl.nh; off.height = sl.nv;
  const img = off.getContext('2d').createImageData(sl.nh, sl.nv);
  for (let v = 0; v < sl.nv; v++) for (let h = 0; h < sl.nh; h++) {
    const t = Math.round(255 * Math.min(1, Math.max(0, o.scale.norm(sl.data[v * sl.nh + h])))), q = 4 * ((sl.nv - 1 - v) * sl.nh + h);
    img.data[q] = o.lut[4 * t]; img.data[q + 1] = o.lut[4 * t + 1]; img.data[q + 2] = o.lut[4 * t + 2]; img.data[q + 3] = 255;
  }
  off.getContext('2d').putImageData(img, 0, 0);
  c.imageSmoothingEnabled = false;
  c.drawImage(off, x0, y0, side, side);
  c.strokeStyle = 'rgba(255,255,255,.35)'; c.lineWidth = 1; c.strokeRect(x0 + .5, y0 + .5, side - 1, side - 1);
  c.fillStyle = '#a9adb6'; c.font = '11px Geist, system-ui, sans-serif'; c.textBaseline = 'middle';
  const mm = sl.L * 1e3;
  for (const v of linTicks(0, mm, 4)) {
    const f = v / mm;
    c.textAlign = 'center'; c.fillText(String(v), x0 + f * side, y0 + side + 12);
    c.textAlign = 'right'; c.fillText(String(v), x0 - 7, y0 + side - f * side);
  }
  c.textAlign = 'center'; c.fillText(`${sl.hName} (mm)`, x0 + side / 2, y0 + side + 28);
  c.save(); c.translate(x0 - 32, y0 + side / 2); c.rotate(-Math.PI / 2); c.fillText(`${sl.vName} (mm)`, 0, 0); c.restore();
  if (o.cross) {                                             // probe crosshair, with a gap around the probe cell
    const px = x0 + (o.cross[0] + .5) / sl.nh * side, py = y0 + side - (o.cross[1] + .5) / sl.nv * side;
    c.strokeStyle = 'rgba(255,255,255,.7)'; c.beginPath();
    c.moveTo(x0, py); c.lineTo(px - 7, py); c.moveTo(px + 7, py); c.lineTo(x0 + side, py);
    c.moveTo(px, y0); c.lineTo(px, py - 7); c.moveTo(px, py + 7); c.lineTo(px, y0 + side); c.stroke();
    c.strokeStyle = '#fff'; c.strokeRect(px - 4.5, py - 4.5, 9, 9);
  }
  const bx = x0 + side + 16, grad = c.createLinearGradient(0, y0 + side, 0, y0);
  for (let i = 0; i <= 16; i++) grad.addColorStop(i / 16, lutCSS(o.lut, i / 16));
  c.fillStyle = grad; c.fillRect(bx, y0, barW, side);
  c.strokeStyle = 'rgba(255,255,255,.35)'; c.strokeRect(bx + .5, y0 + .5, barW - 1, side - 1);
  c.fillStyle = '#a9adb6'; c.textAlign = 'left';
  o.scale.ticks.forEach((v, i) => c.fillText(fmt(v, 2), bx + barW + 5, y0 + side - (i / 2) * side + (i === 0 ? -5 : i === 2 ? 6 : 0)));
  return {x0, y0, side};
}

// Colour of light of a given wavelength (nm), for the emission sticks: the colour IS the wavelength.
// Outside the visible range the stick is drawn grey (ultraviolet) or dull red (infrared).
function wavelengthColor(nm) {
  if (nm < 380) return '#8f93a0';
  if (nm > 750) return '#8a3b34';
  let r = 0, g = 0, b = 0;
  if (nm < 440) { r = (440 - nm) / 60; b = 1; } else if (nm < 490) { g = (nm - 440) / 50; b = 1; }
  else if (nm < 510) { g = 1; b = (510 - nm) / 20; } else if (nm < 580) { r = (nm - 510) / 70; g = 1; }
  else if (nm < 645) { r = 1; g = (645 - nm) / 65; } else r = 1;
  const f = nm < 420 ? 0.45 + 0.55 * (nm - 380) / 40 : nm > 700 ? 0.45 + 0.55 * (750 - nm) / 50 : 1;
  const c = v => Math.round(255 * Math.pow(v * f, 0.8));
  return `rgb(${c(r)},${c(g)},${c(b)})`;
}
