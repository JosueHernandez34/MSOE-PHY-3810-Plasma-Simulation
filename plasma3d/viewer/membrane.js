// membrane.js -- two graphs about the membrane the source passes through on its way into the box:
// a cross-section (what it would look like from the side, not to scale) and transmission against
// thickness. Both use membraneOf() in model.js: closed-form estimates with stand-in material numbers.
// Needs app.js (window.App), model.js, gases.js, charts.js.
'use strict';
(function () {
  const A = window.App, G = 'Source and membrane';
  const nm = t => t < 1e-6 ? `${fmt(t * 1e9)} nm` : `${fmt(t * 1e6)} µm`;

  A.addGraph('memb', {label: 'Membrane: cross-section', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill sticks"></div>';
    return {draw() {
      const src = A.shown(), P = src.applied, m = membraneOf(P), f = m.film, custom = P.membrane === 'custom';
      const W = 360, H = 320, yTop = 196, yBot = 214, xL = 26, xR = 250, share = P.window === undefined ? 1 : P.window, tb = tubeOf(P), pt = `${fmt(tb.mbar, 2)} mbar`;
      const wHalf = Math.min(100, Math.max(14, P.spot / BOX_M * 112)), cx = (xL + xR) / 2, boxTop = 30, pxPerM = (yTop - boxTop) / BOX_M;
      const reachPx = Math.min(yTop - boxTop, P.reach * pxPerM), N = 11, through = Math.max(share > 0 ? 1 : 0, Math.round(N * share));
      let h = `<rect x="${xL}" y="${boxTop}" width="${xR - xL}" height="${yTop - boxTop}" fill="none" stroke="var(--ink-2)"/><text x="${xL}" y="${boxTop - 7}">gas in the box, ${fmt(P.p)} Pa ${GASES[P.gas].name.toLowerCase()}</text>`;
      // the membrane: a frame either side of the opening, and the film across it
      if (P.membrane !== 'none') h += `<rect x="${xL}" y="${yTop}" width="${cx - wHalf - xL}" height="${yBot - yTop}" fill="var(--ink-2)" opacity=".55"/><rect x="${cx + wHalf}" y="${yTop}" width="${xR - cx - wHalf}" height="${yBot - yTop}" fill="var(--ink-2)" opacity=".55"/>`;
      if (f || custom) h += `<rect x="${cx - wHalf}" y="${yTop + 5}" width="${2 * wHalf}" height="${f ? Math.max(2, Math.min(8, 2 + 3 * Math.log10(P.thick / 10e-9))) : 3}" style="fill:var(--s1)" opacity=".85"/>`;
      // the plume in the gas: a wedge that fades over the reach
      h += `<defs><linearGradient id="plume" x1="0" y1="1" x2="0" y2="0"><stop offset="0" stop-color="#ff4f00" stop-opacity="${0.15 + 0.5 * share}"/><stop offset="1" stop-color="#ff4f00" stop-opacity="0"/></linearGradient></defs>`;
      h += `<path d="M${cx - wHalf} ${yTop} L${cx + wHalf} ${yTop} L${cx + wHalf * 1.25} ${yTop - Math.min(yTop - boxTop, 2.3 * reachPx)} L${cx - wHalf * 1.25} ${yTop - Math.min(yTop - boxTop, 2.3 * reachPx)} Z" fill="url(#plume)"/>`;
      // electrons: all of them arrive from below; the share that gets through carries on, the rest stop in the film
      for (let i = 0; i < N; i++) {
        const x = cx - wHalf * 0.85 + 2 * wHalf * 0.85 * i / (N - 1), goes = Math.floor((i + 1) * through / N) > Math.floor(i * through / N);
        h += `<line x1="${x}" x2="${x}" y1="${H - 34}" y2="${yBot}" stroke="#ff4f00" stroke-width="1.4"/>`;
        if (goes) { const lean = (i - (N - 1) / 2) / N * 14; h += `<line x1="${x}" x2="${x + lean}" y1="${yTop}" y2="${yTop - Math.max(10, reachPx)}" stroke="#ff4f00" stroke-width="1.4" opacity=".8"/><path d="M${x + lean - 3} ${yTop - Math.max(10, reachPx) + 5} L${x + lean} ${yTop - Math.max(10, reachPx)} L${x + lean + 3} ${yTop - Math.max(10, reachPx) + 5}" fill="none" stroke="#ff4f00"/>`; }
        else h += `<circle cx="${x}" cy="${yTop + 9}" r="2" fill="#ff4f00"/>`;
      }
      h += `<rect x="${cx - wHalf * 0.6}" y="${H - 34}" width="${wHalf * 1.2}" height="8" fill="var(--ink)"/><text x="${cx}" y="${H - 12}" text-anchor="middle">source tube at ${pt}, ${fmt(m.E0)} keV electrons</text>`;
      // dimensions on the right
      const dim = (y0, y1, label, sub) => `<line x1="${xR + 12}" x2="${xR + 12}" y1="${y0}" y2="${y1}" stroke="var(--ink-2)"/><line x1="${xR + 8}" x2="${xR + 16}" y1="${y0}" y2="${y0}" stroke="var(--ink-2)"/><line x1="${xR + 8}" x2="${xR + 16}" y1="${y1}" y2="${y1}" stroke="var(--ink-2)"/><text x="${xR + 20}" y="${(y0 + y1) / 2 + 1}">${label}</text>${sub ? `<text x="${xR + 20}" y="${(y0 + y1) / 2 + 14}">${sub}</text>` : ''}`;
      h += dim(boxTop, yTop, 'box 20 mm');
      h += `<text x="${xR + 20}" y="${yTop - reachPx / 2 - 14 < boxTop + 30 ? yTop - 30 : yTop - reachPx / 2 + 16}">reach ${P.reach > BOX_M ? '> box' : fmt(P.reach * 1e3) + ' mm'}</text>`;
      h += `<text x="${xR + 20}" y="${yTop + 13}">${P.membrane === 'none' ? 'open aperture' : f ? `${f.name.replace(/ \(.*/, '')}` : 'membrane'}</text>` + (f ? `<text x="${xR + 20}" y="${yTop + 26}">${nm(P.thick)} thick</text>` : '');
      h += `<line x1="${cx - wHalf}" x2="${cx + wHalf}" y1="${yBot + 16}" y2="${yBot + 16}" stroke="var(--ink-2)"/><line x1="${cx - wHalf}" x2="${cx - wHalf}" y1="${yBot + 12}" y2="${yBot + 20}" stroke="var(--ink-2)"/><line x1="${cx + wHalf}" x2="${cx + wHalf}" y1="${yBot + 12}" y2="${yBot + 20}" stroke="var(--ink-2)"/><text x="${cx - wHalf - 8}" y="${yBot + 20}" text-anchor="end">opening ${fmt(P.spot * 1e3)} mm</text>`;
      ctx.stage.firstChild.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Side view of the source, the membrane and the plume in the box">${h}</svg>`;
      ctx.cap.textContent = custom ? `Side view through the middle of the box. Membrane set by hand: ${fmt(100 * share)} % gets through and the plume fades over ${fmt(P.reach * 1e3)} mm. Pick a material under Source and membrane to have both worked out. The film is drawn far thicker than it is.`
        : `Side view through the middle of the box, film drawn far thicker than it is. ${f ? `${fmt(100 * m.eta)} % of the beam gets through ${nm(P.thick)} of ${f.name.replace(/ \(.*/, '').toLowerCase()} and leaves with ${fmt(m.Eexit)} of its ${fmt(m.E0)} keV.` : 'Nothing in the way of the beam.'} Its range in the gas is ${fmt(m.Rgas * 1e3)} mm${m.reach > BOX_M ? ', longer than the box, so it crosses the box almost unweakened' : ''}. Closed-form estimate with stand-in numbers, not a scattering calculation.`;
      ctx.cap.textContent += ` Tube below the membrane: ${pt}, ${tb.share === 1 ? 'no measurable loss of beam on the way up' : fmt(100 * tb.share, 3) + ' % of the beam reaches the membrane'}; the membrane holds ${fmt(Math.abs(tb.dp), 3)} Pa.`;
    }};
  }});

  A.chartGraph('memb-t', 'Membrane: transmission against thickness', G, {xLog: true, yLabel: 'Share that gets through', xLabel: 'membrane thickness (nm)', endLabels: true}, (src, ctx) => {
    const P = src.applied, key = MEMBRANES[P.membrane] ? P.membrane : 'SiN', f = MEMBRANES[key], E0 = P.energy, R = koRange(f.A, f.Z, f.rho, E0), g = 0.187 * Math.pow(f.Z, 2 / 3);
    const xs = Array.from({length: 240}, (_, i) => 5 * Math.pow(1000, i / 239)), y = t => Math.min(1, t * 1e-9 / R);
    const marks = [{x: R * 1e9, label: `range ${nm(R)}: nothing gets through`, row: 1}];
    if (MEMBRANES[P.membrane]) marks.push({x: P.thick * 1e9, label: `now ${nm(P.thick)}`, color: 'var(--accent)', row: 2});
    ctx.cap.textContent = `${f.name} at ${fmt(E0)} keV${MEMBRANES[P.membrane] ? '' : ' (shown as an example: no material is picked)'}. A thinner film or a faster beam lets more through and leaves it more energy, so the plume reaches further into the gas. Kanaya-Okayama closed forms with stand-in numbers; measured transmission should replace this curve.`;
    return {xDomain: [5, 5000], yDomain: [0, 1.05], marks, series: [
      {name: 'electrons that get through', short: 'electrons', color: 'var(--s1)', x: xs, y: xs.map(t => y(t) >= 1 ? 0 : Math.exp(-g * y(t) / (1 - y(t))))},
      {name: 'energy each one keeps', short: 'energy kept', color: 'var(--s2)', x: xs, y: xs.map(t => Math.pow(1 - y(t), 3 / 5))}]};
  });
})();
