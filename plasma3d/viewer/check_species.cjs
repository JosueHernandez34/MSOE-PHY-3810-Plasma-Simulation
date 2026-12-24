// check_species.cjs -- checks species.js: the search for carbon and nitrogen features in a measured spectrum.
// Run: node plasma3d/viewer/check_species.cjs
// Known answers on spectra built here. Verification of the peak search only: the wavelengths in the table
// are unchecked, and this does not test them.
'use strict';
const S = require('./species.js');
let bad = 0;
const ok = (c, what) => { console.log(`  [${c ? 'pass' : 'FAIL'}] ${what}`); if (!c) bad++; };
let seed = 7; const rnd = () => { seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; };
function spectrum(peaks, sigma, w) {
  const xs = [], ys = [], k = 4 * Math.LN2 / (w * w);
  for (let x = 200; x <= 900.001; x += 0.25) {
    let y = 100 + sigma * Math.sqrt(12) * (rnd() - 0.5);
    for (const [nm, h] of peaks) y += h * Math.exp(-k * (x - nm) * (x - nm));
    xs.push(+x.toFixed(2)); ys.push(y);
  }
  return {xs, ys};
}
const row = (r, who, nm) => r.rows.find(f => f.who === who && f.nm === nm);

console.log('check_species');
ok(S.OUT_FEATURES.every(f => f.verified === false && f.nm > 190 && f.nm < 1000 && ['N', 'C', 'CN', 'other'].includes(f.el)), 'every feature is marked unverified and has an element group');
let s = spectrum([], 5, 1), r = S.findOutputSpecies(s.xs, s.ys, 1);
ok(Math.abs(r.noise - 5) < 0.6, `noise estimate on flat noise of 5 is ${r.noise.toFixed(2)}`);
ok(r.rows.every(f => f.state !== 'clear') && Object.values(r.carriers).every(c => c.verdict !== 'likely'), 'noise alone: no clear peak, no carrier called likely');

s = spectrum([[337.1, 400], [357.7, 300], [388.3, 200], [516.5, 30]], 5, 1); r = S.findOutputSpecies(s.xs, s.ys, 1);
ok(row(r, 'N₂', 337.1).state === 'clear' && row(r, 'N₂', 357.7).state === 'clear' && Math.abs(row(r, 'N₂', 337.1).at - 337.1) <= 0.25, 'two nitrogen bands put in are found, at the right wavelength');
ok(Math.abs(row(r, 'N₂', 337.1).height - 400) < 30, 'height above background is the height put in');
ok(r.carriers['N₂'].verdict === 'likely', 'N₂ with two clear features is called likely');
ok(row(r, 'CN', 388.3).state === 'clear' && r.carriers['CN'].verdict === 'one', 'CN with one clear feature is "one feature only", not likely');
ok(row(r, 'C₂', 516.5).state === 'clear' && row(r, 'C₂', 473.7).state === 'none', 'a peak six times the noise is clear; a feature with no peak is not seen');
ok(r.carriers['N₂⁺'].verdict === 'none' && r.carriers['C'].verdict === 'none', 'carriers with nothing put in are not seen');

s = spectrum([[516.5, 20]], 5, 1); r = S.findOutputSpecies(s.xs, s.ys, 1);
ok(row(r, 'C₂', 516.5).state === 'weak', 'a peak four times the noise is weak');
s = spectrum([[340.5, 5000]], 5, 3); r = S.findOutputSpecies(s.xs, s.ys, 1);
ok(row(r, 'N₂', 337.1).state === 'slope', 'the side of a strong neighbouring line is not counted as a peak');
r = S.findOutputSpecies(s.xs, s.ys, 1, [{nm: 337.0, who: 'argon'}]);
ok(row(r, 'N₂', 337.1).also.includes('argon 337') && row(r, 'N₂', 337.1).also.includes('NH 336'), 'lines within the search window are listed as "same place as"');
ok(row(r, 'C', 247.9).also.includes('NO 247.9') && row(r, 'OH', 308.9).also.length === 0, 'carbon at 247.9 nm is flagged as shared with NO; OH has nothing beside it at this resolution');
s = spectrum([[247.9, 300], [259.6, 10]], 5, 1); r = S.findOutputSpecies(s.xs, s.ys, 1);
ok(r.carriers['C'].verdict === 'one' && r.carriers['NO'].verdict === 'one', 'one peak at a shared wavelength identifies neither carrier');
s = spectrum([[337.1, 400]], 5, 1); r = S.findOutputSpecies(s.xs.slice(800), s.ys.slice(800), 1);
ok(row(r, 'N₂', 337.1).state === 'outside' && r.carriers['N₂'].inRange === 1, 'features below the first measured wavelength are "outside your range"');
r = S.findOutputSpecies([], [], 1);
ok(r.rows.every(f => f.state === 'outside'), 'no spectrum: nothing is claimed');
const ex = S.exampleOutputSpectrum().split('\n');
ok(ex[0].includes('MADE-UP') && ex.length > 1000, 'the example spectrum says it is made up');
console.log(bad ? `check_species: ${bad} FAILED` : 'check_species: all passed');
process.exit(bad ? 1 : 0);
