// validate.js -- "measure, optimize, validate": the simulation taken apart control by control.
//
//   Plan          what to measure, with what, which equation it checks, which controls to sweep, and how
//                 well your data agrees so far.
//   One control   the equations one slider enters, written out with the live numbers, and each of those
//                 equations drawn alone as a curve against the slider, with your data on it.
//   Validation    a data set from a file (Excel, Word, OpenDocument, CSV, text, JSON; see sheets.js) or pasted,
//                 mapped to one control and one result, against the model run at the measured settings,
//                 scored (see score() in sheets.js) and listed point by point.
//
// Nothing here changes the solver. "Agrees" only means the numbers match within the tolerance you set:
// every rate, mobility and cross-section is still a stand-in, and the electron temperature is one constant.
// Needs app.js (window.App), model.js, gases.js, charts.js, compare.js (App.cmp), sheets.js.
'use strict';
(function () {
  const A = window.App, K = A.PHYS, C = A.cmp, G = 'Measure and validate', $ = id => document.getElementById(id);
  const st = A.state.val = A.state.val || {ctl: 'p', curve: '', sets: [], active: -1, tol: 20};
  const n = (v, d) => fmt(v, d || 3), esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/"/g, '&quot;');
  const TI = 300 * K.kB / K.e, MODEL = 'var(--accent)', DATA = 'var(--ink)';
  const row = (name, f, sub, val, note) => `<div class="crow"><div class="cn">${name}</div><div class="cf">${f}</div>${sub ? `<div class="cs">= ${sub}</div>` : ''}<div class="cv">= ${val}${note ? ` <small>${note}</small>` : ''}</div></div>`;
  const para = (name, text) => `<div class="crow"><div class="cn">${name}</div><div class="cp">${text}</div></div>`;
  const head = t => `<h3>${t}</h3>`;

  // Energy an electron beam spends per ion pair it makes, eV. STAND-INS typed from memory of the usual W-value tables: check them.
  const W_PAIR = {He: 41.3, Ne: 35.4, Ar: 26.4, Kr: 24.4, Xe: 22.1};
  const erf = x => { const t = 1 / (1 + 0.3275911 * Math.abs(x)), y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x); return x < 0 ? -y : y; };

  // Everything the closed forms need, for one set of control values.
  function derive(P0) {
    const P = withMembrane(P0), g = GASES[P.gas], ngas = P.p / (K.kB * 300), M = g.mass * K.amu, mue = g.mue_p / P.p, mui = g.mui_p / P.p;
    const R = rateSet(P.gas, cl2Of(P)), kiz = rateAt(R[0], P.Te), box = P.geometry === 'box', Lam = box ? BOX_M / (Math.PI * Math.sqrt(3)) : BOX_M / Math.PI;
    const Da = mui * (P.Te + TI), tau = Lam * Lam / Da, m = membraneOf(P), tb = tubeOf(P), ex = excimerOf(P), sig = sigmaOf(P), share = sourceShare(P);
    const spotA = 2 * Math.PI * sig * sig * Math.pow(erf(BOX_M / (2 * Math.SQRT2 * sig)), 2), fdep = 1 - Math.exp(-BOX_M / P.reach), pairs = P.S0 * share * spotA * P.reach * fdep;
    const W = W_PAIR[P.gas], igun = K.e * P.S0 * spotA * P.reach * W / (m.Eexit * 1e3);
    const ve = Math.sqrt(8 * K.e * P.Te / (Math.PI * K.me)), bohm = Math.sqrt(K.e * P.Te / M);
    return {P, g, ngas, M, mue, mui, kiz, Lam, Da, tau, m, tb, ex, sig, share, spotA, fdep, pairs, W, igun, iafter: igun * share, ve, bohm, box};
  }

  // ---------------------------------------------------------------- the equations, one entry each
  // f(d, src) is the value in `unit`; formula and sub are what "One control: its equations" prints.
  // units = what a measured column of this quantity may be in, as factors to `unit`. live: uses the plasma on screen.
  const pct = {'%': 1, fraction: 100}, amps = {A: 1, mA: 1e-3, µA: 1e-6, nA: 1e-9}, lens = {mm: 1, cm: 10, µm: 1e-3};
  const CURVES = {
    ngas:   {label: 'Gas density', unit: 'm⁻³', units: {'m⁻³': 1, 'cm⁻³': 1e6}, f: d => d.ngas, formula: 'n<sub>gas</sub> = p ÷ (k<sub>B</sub> T)', sub: d => `${n(d.P.p)} Pa ÷ (${n(K.kB, 4)} J/K × 300 K)`},
    mue:    {label: 'Electron mobility', unit: 'm²/(V s)', f: d => d.mue, formula: 'μ<sub>e</sub> = (μ<sub>e</sub>·p) ÷ p', sub: d => `${n(d.g.mue_p)} ÷ ${n(d.P.p)} Pa`, note: 'μ·p is a stand-in for this gas'},
    mui:    {label: 'Ion mobility', unit: 'm²/(V s)', f: d => d.mui, formula: 'μ<sub>i</sub> = (μ<sub>i</sub>·p) ÷ p', sub: d => `${n(d.g.mui_p)} ÷ ${n(d.P.p)} Pa`, note: 'μ·p is a stand-in for this gas'},
    nuiz:   {label: 'Ionization rate per electron', unit: 'per second', f: d => d.kiz * d.ngas, formula: 'ν<sub>iz</sub> = k<sub>iz</sub>(T<sub>e</sub>) × n<sub>gas</sub>', sub: d => `${n(d.kiz)} m³/s × ${n(d.ngas)} m⁻³`},
    tau:    {label: 'Time for diffusion to empty the box', unit: 'ms', f: d => d.tau * 1e3, formula: 'τ = Λ² ÷ D<sub>a</sub>,  D<sub>a</sub> = μ<sub>i</sub> (T<sub>e</sub> + T<sub>i</sub>)', sub: d => `(${n(d.Lam * 1e3)} mm)² ÷ (${n(d.mui)} × ${n(d.P.Te + TI)} V)`, note: 'Λ = L ÷ (π√3) for the grounded box'},
    gain:   {label: 'Gain against loss', unit: '', f: d => d.kiz * d.ngas * d.tau, formula: 'ν<sub>iz</sub> × τ', sub: d => `${n(d.kiz * d.ngas)} × ${n(d.tau)}`, note: 'above 1 the density runs away, because T<sub>e</sub> is held fixed'},
    kiz:    {label: 'Ionization rate coefficient', unit: 'm³/s', f: d => d.kiz, formula: 'k<sub>iz</sub> = A T<sub>e</sub><sup>B</sup> exp(−E ÷ T<sub>e</sub>)', sub: d => { const r = rateSet(d.P.gas, 0)[0]; return `${n(r.A)} × ${n(d.P.Te)}<sup>${r.B}</sup> × exp(−${r.E} ÷ ${n(d.P.Te)})`; }, note: 'a stand-in fit'},
    bohm:   {label: 'Bohm speed (ions entering a sheath)', unit: 'm/s', f: d => d.bohm, formula: 'u<sub>B</sub> = √( e T<sub>e</sub> ÷ M )', sub: d => `√( ${n(K.e, 4)} × ${n(d.P.Te)} ÷ ${n(d.M)} kg )`},
    vfloat: {label: 'How far a floating surface sits below the plasma', unit: 'V', f: d => d.P.Te * Math.log(d.ve / 4 / (0.61 * d.bohm)), formula: 'V<sub>p</sub> − V<sub>f</sub> = T<sub>e</sub> ln( ¼ v̄ ÷ 0.61 u<sub>B</sub> )', sub: d => `${n(d.P.Te)} × ln( ${n(d.ve / 4)} ÷ ${n(0.61 * d.bohm)} )`},
    De:     {label: 'Electron diffusion', unit: 'm²/s', f: d => d.mue * d.P.Te, formula: 'D<sub>e</sub> = μ<sub>e</sub> T<sub>e</sub>', sub: d => `${n(d.mue)} × ${n(d.P.Te)} V`},
    ilang:  {label: 'Plate current from the density at the probe (flat-probe estimate)', unit: 'A', units: amps, live: true,
             f: (d, s) => { const ne = s.at.ne, area = BOX_M * BOX_M, V = d.P.V, Vp = s.at.phi; return K.e * area * ((V < Vp ? 0.61 * ne * d.bohm : 0) - ne * d.ve / 4 * (V < Vp ? Math.exp((V - Vp) / d.P.Te) : 1)); },
             formula: 'I = e A [ 0.61 n<sub>e</sub> u<sub>B</sub> − ¼ n<sub>e</sub> v̄ exp( (V − V<sub>p</sub>) ÷ T<sub>e</sub> ) ]', sub: (d, s) => `A = ${n(BOX_M * BOX_M * 1e4)} cm², n<sub>e</sub> = ${n(s.at.ne)} m⁻³ and V<sub>p</sub> = ${n(s.at.phi)} V at the probe point`,
             note: 'ions count positive; an estimate. The solver\'s own answer is the "Plate current" result'},
    pairs:  {label: 'Ion pairs the source makes in the box', unit: 'per second', f: d => d.pairs, formula: 'N = S₀ × share × (2π σ²) × reach × (1 − exp(−L ÷ reach))', sub: d => `${n(d.P.S0)} × ${n(d.share)} × ${n(d.spotA * 1e6)} mm² × ${n(d.P.reach * 1e3)} mm × ${n(d.fdep)}`, note: 'the source term summed over the box'},
    iafter: {label: 'Beam current after the membrane that this source stands for', unit: 'A', units: amps, f: d => d.iafter, formula: 'I = e S₀ × share × (2π σ²) × reach × W ÷ E',
             sub: d => `${n(K.e, 4)} C × ${n(d.P.S0)} × ${n(d.share)} × ${n(d.spotA)} m² × ${n(d.P.reach)} m × ${d.W} eV ÷ ${n(d.m.Eexit * 1e3)} eV`, note: 'W = energy per ion pair, a stand-in; measure this current with a Faraday cup to set S₀'},
    igun:   {label: 'Beam current leaving the gun', unit: 'A', units: amps, f: d => d.igun, formula: 'I<sub>gun</sub> = I ÷ share', sub: d => `${n(d.iafter)} A ÷ ${n(d.share)}`},
    srcC:   {label: 'Source strength on the axis at the box centre', unit: 'per m³ per second', f: d => d.P.S0 * d.share * Math.exp(-BOX_M / 2 / d.P.reach), formula: 'S = S₀ × share × exp(−y ÷ reach)', sub: d => `${n(d.P.S0)} × ${n(d.share)} × exp(−${n(BOX_M * 500)} mm ÷ ${n(d.P.reach * 1e3)} mm)`},
    share:  {label: 'Share of the source that ends up in the box', unit: '%', units: pct, f: d => 100 * d.share, formula: 'share = (through the tube) × (through the membrane)', sub: d => `${n(100 * d.tb.share)} % × ${n(100 * d.P.window)} %`},
    rfilm:  {label: 'Range of the beam in the membrane', unit: 'µm', units: {µm: 1, nm: 1e-3}, when: P => !!MEMBRANES[P.membrane], f: d => d.m.R * 1e6, formula: 'R = 0.0276 A E<sup>5/3</sup> ÷ (Z<sup>8/9</sup> ρ) µm', sub: d => `0.0276 × ${n(d.m.film.A)} × ${n(d.m.E0)}<sup>5/3</sup> ÷ (${n(d.m.film.Z)}<sup>8/9</sup> × ${n(d.m.film.rho)})`, note: 'Kanaya-Okayama'},
    eta:    {label: 'Share of the beam through the membrane', unit: '%', units: pct, when: P => !!MEMBRANES[P.membrane], f: d => 100 * d.m.eta, formula: 'η = exp( −γ y ÷ (1 − y) ),  y = t ÷ R,  γ = 0.187 Z<sup>2/3</sup>', sub: d => `exp( −${n(d.m.gamma)} × ${n(d.m.y)} ÷ ${n(1 - d.m.y)} )`, note: 'measure with a Faraday cup, membrane in and out'},
    Eexit:  {label: 'Energy left after the membrane', unit: 'keV', units: {keV: 1, eV: 1e-3}, when: P => !!MEMBRANES[P.membrane], f: d => d.m.Eexit, formula: 'E<sub>out</sub> = E (1 − y)<sup>3/5</sup>', sub: d => `${n(d.m.E0)} keV × ${n(1 - d.m.y)}<sup>3/5</sup>`},
    rgas:   {label: 'Range of the beam in the box gas', unit: 'mm', units: lens, f: d => d.m.Rgas * 1e3, formula: 'R = 0.0276 A E<sup>5/3</sup> ÷ (Z<sup>8/9</sup> ρ) µm,  ρ = p M ÷ (k<sub>B</sub> T)', sub: d => `0.0276 × ${n(d.g.mass)} × ${n(d.m.Eexit)}<sup>5/3</sup> ÷ (${GAS_Z[d.P.gas]}<sup>8/9</sup> × ${n(d.m.rhoGas)} g/cm³)`},
    reachM: {label: 'Plume reach the model uses', unit: 'mm', units: lens, f: d => d.P.reach * 1e3, formula: 'reach = R ÷ 2 (or the reach slider when the membrane is set by hand)', sub: d => d.P.membrane === 'custom' ? 'the slider' : `${n(d.m.Rgas * 1e3)} mm ÷ 2`, note: 'the depth where the glow has faded to 37 %: measure it from a side-on image of the plume'},
    spotA:  {label: 'Area the source comes through', unit: 'mm²', f: d => d.spotA * 1e6, formula: 'A = 2π σ²,  σ = opening ÷ 4', sub: d => `2π × (${n(d.sig * 1e3)} mm)²`},
    mfp:    {label: 'Free path of a beam electron in the tube', unit: 'm', units: {m: 1, cm: 0.01, mm: 1e-3}, f: d => d.tb.mfp, formula: 'λ = 1 ÷ (n σ),  n = p<sub>tube</sub> ÷ (k<sub>B</sub> T)', sub: d => `1 ÷ (${n(d.tb.n)} m⁻³ × ${n(d.tb.sigma)} m²)`, note: 'σ is a stand-in'},
    tshare: {label: 'Share of the beam that crosses the tube', unit: '%', units: pct, f: d => 100 * d.tb.raw, formula: 'exp( −L ÷ λ )', sub: d => `exp( −${n(d.tb.L * 1e3)} mm ÷ ${n(d.tb.mfp * 1e3)} mm )`, note: 'measure the beam current against tube pressure'},
    dp:     {label: 'Pressure the membrane holds', unit: 'Pa', f: d => d.tb.dp, formula: 'Δp = p<sub>box</sub> − p<sub>tube</sub>', sub: d => `${n(d.P.p)} Pa − ${n(d.tb.pPa)} Pa`, note: 'whether the film survives it is not worked out here'},
    nuH:    {label: 'How often a metastable meets Cl₂ and makes XeCl*', unit: 'per second', when: P => cl2Of(P) > 0, f: d => d.ex.nuH, formula: 'ν = k<sub>h</sub> x n<sub>gas</sub>', sub: d => `${n(EXCIMER.kh)} m³/s × ${n(d.ex.x)} × ${n(d.ngas)}`},
    nuA:    {label: 'How often an electron is caught by Cl₂', unit: 'per second', when: P => cl2Of(P) > 0, f: d => d.ex.nuA, formula: 'ν<sub>a</sub> = k<sub>a</sub> x n<sub>gas</sub>', sub: d => `${n(EXCIMER.katt)} m³/s × ${n(d.ex.x)} × ${n(d.ngas)}`},
    yield:  {label: 'Share of XeCl* that gives off a 308 nm photon', unit: '%', when: P => cl2Of(P) > 0, f: d => 100 * d.ex.yieldR, formula: 'A ÷ (A + Q),  Q = k<sub>Xe</sub> n<sub>Xe</sub> + k<sub>Cl₂</sub> n<sub>Cl₂</sub> + k<sub>3</sub> n<sub>Xe</sub>²', sub: d => `${n(EXCIMER.Arad)} ÷ (${n(EXCIMER.Arad)} + ${n(d.ex.quench)})`},
    dx:     {label: 'Size of one grid cell', unit: 'mm', f: d => BOX_M / d.P.grid * 1e3, formula: 'Δx = L ÷ N', sub: d => `${n(BOX_M * 1e3)} mm ÷ ${d.P.grid}`},
    tdiel:  {label: 'Time the plasma takes to cancel a field', unit: 's', live: true, f: (d, s) => K.eps0 / (K.e * d.mue * Math.max(s.peak, 1)), formula: 'τ = ε₀ ÷ (e μ<sub>e</sub> n<sub>e</sub>)', sub: (d, s) => `${n(K.eps0, 4)} ÷ (${n(K.e, 4)} × ${n(d.mue)} × ${n(s.peak)})`, note: 'the time step is far longer, which is why Poisson is solved together with the electrons'},
    alpha:  {label: 'Townsend coefficient at the probe', unit: 'pairs per metre', live: true, f: (d, s) => d.g.tA * d.P.p * Math.exp(-d.g.tB * d.P.p / Math.max(s.at.E, 1e-9)), formula: 'α = A p exp( −B p ÷ E )', sub: (d, s) => `${n(d.g.tA)} × ${n(d.P.p)} × exp( −${n(d.g.tB)} × ${n(d.P.p)} ÷ ${n(s.at.E)} V/m )`},
  };

  // ---------------------------------------------------------------- the controls
  // sw: the key in App.cmp.SW when the control can be swept (then it has a range and a curve graph).
  // sets: what the slider sets. cfg: where it lands in the config file. curves: equations it enters.
  // results: full-model results worth sweeping it against. measure: how to pin it down or check it on the bench.
  const CTL = {
    gas:    {label: 'Gas', sets: 'which atom fills the box: its mass, its ionization and excitation thresholds, its mobilities and its emission lines', cfg: '[species], [reactions], [transport]',
             curves: ['mue', 'mui', 'kiz', 'bohm', 'rgas'], results: ['current', 'peak'], measure: 'The gas is a choice, not a measurement. What needs checking is the table behind it: compare a measured spectrum with the lines (graph "Spectrum against measurement"), and a measured current-voltage curve for each gas with the model.',
             standin: 'Every mobility, rate fit and energy-per-pair value. The thresholds and line wavelengths are atomic data typed from memory.'},
    cl2:    {label: 'Chlorine share', sw: 'cl2', sets: 'the fraction x of the gas that is Cl₂ (only with xenon)', cfg: 'a Cl- species and the harpoon, attach, ion_ion and ion_ion3 reactions, each scaled by x',
             curves: ['nuH', 'nuA', 'yield'], results: ['uv', 'peak', 'current'], measure: 'Set by the gas mix you buy or by two flow controllers. Check it by sweeping the share and reading the 308 nm power on a calibrated photodiode behind a 308 nm filter: the place of the maximum tests the balance between making XeCl* and losing electrons to chlorine.',
             standin: 'All chlorine rate numbers (k<sub>h</sub>, k<sub>a</sub>, the ion-ion rates, the quenching rates) are typed from memory.'},
    V:      {label: 'Plate voltage', sw: 'V', sets: 'the potential of the right-hand wall; the other walls stay at 0 V', cfg: '[walls] / boundary value of φ in Poisson\'s equation',
             curves: ['ilang', 'vfloat'], results: ['current', 'ionflux'], measure: 'A power supply and a voltmeter on the plate, with a picoammeter in series. Sweep the voltage and record the current: the flat part at negative voltage is the ion saturation current, the rise toward positive voltage gives the electron temperature.',
             standin: 'The sheath is one grid cell wide in the model, not resolved, so the curve near the plasma potential is the least trustworthy part.'},
    p:      {label: 'Pressure', sw: 'p', sets: 'the pressure of the gas in the box, and through it the gas density', cfg: '[global] pressure_Pa; mobilities and diffusion scale as 1 ÷ p',
             curves: ['ngas', 'mue', 'mui', 'nuiz', 'tau', 'gain', 'rgas', 'dp', 'yield'], results: ['current', 'peak', 'uv', 'ionflux'], measure: 'A capacitance manometer on the box (it reads the same for every gas; a Pirani or ion gauge needs a gas correction). Sweep the pressure at fixed voltage and record plate current, density or 308 nm power.',
             standin: 'With one fixed electron temperature the model\'s ionization keeps rising with pressure. A real discharge cools its electrons as pressure rises, so do not trust the high-pressure end until T<sub>e</sub> is measured at each pressure.'},
    Te:     {label: 'Electron temperature', sw: 'Te', sets: 'one electron temperature for the whole box (there is no energy equation yet)', cfg: '[global] Te0_eV; enters every rate coefficient and the electron diffusion',
             curves: ['kiz', 'nuiz', 'bohm', 'vfloat', 'De', 'tau', 'gain'], results: ['current', 'peak', 'ionflux'], measure: 'This is an input you must measure: the slope of ln(electron current) against voltage on a Langmuir probe below the plasma potential is 1 ÷ T<sub>e</sub>, or use a Boltzmann plot of line intensities (graph "Boltzmann plot"). Then set the slider to it.',
             standin: 'The rate fits. Because the rates depend on exp(−E ÷ T<sub>e</sub>), an error of 0.1 eV here changes the ionization several-fold.'},
    S0:     {label: 'Source strength', sw: 'S0', sets: 'how many ion pairs the source makes per m³ per second at the entry spot, before the tube and membrane losses', cfg: '[beam] S0_m3s',
             curves: ['pairs', 'iafter', 'igun', 'srcC'], results: ['peak', 'current', 'ionflux', 'uv'], measure: 'Measure the beam current with a Faraday cup just inside the membrane; the row "Beam current after the membrane" turns the slider into that current, so move the slider until the two match.',
             standin: 'The energy per ion pair W and the plume shape (a Gaussian spot that fades exponentially with depth).'},
    reach:  {label: 'Plume reach', sw: 'reach', sets: 'the depth into the gas at which the source has faded to 37 %', cfg: '[beam] reach_m',
             curves: ['reachM', 'srcC', 'pairs', 'iafter'], results: ['peak', 'current'], measure: 'Photograph the glow from the side and fit an exponential to its brightness along the beam, or move a small probe along the beam and fit the ion current. The 1D line graph along y shows the model\'s profile to compare with.',
             standin: 'The exponential shape itself. A real electron plume first spreads and then stops.'},
    window: {label: 'Transmission', sw: 'window', sets: 'the share of the source that gets through the membrane, when set by hand', cfg: '[beam] S0_m3s is multiplied by it',
             curves: ['share', 'pairs', 'iafter'], results: ['peak', 'current'], measure: 'Faraday cup current with the membrane in place divided by the current without it.', standin: 'None: this is a direct multiplier. Its value is what you measure.'},
    thick:  {label: 'Membrane and its thickness', sw: 'thick', sets: 'the film the beam passes through and how thick it is', cfg: 'worked out before the config is written: reach_m and the source share',
             curves: ['rfilm', 'eta', 'Eexit', 'rgas', 'reachM'], results: ['peak', 'current', 'uv'], measure: 'Thickness from the supplier or an ellipsometer. Check the transmission with a Faraday cup behind membranes of two or more thicknesses at the same beam energy.',
             standin: 'The Kanaya-Okayama formulas are closed-form estimates, and the film\'s density and average A and Z are typed from memory. SiN<sub>x</sub> varies with how it was grown.'},
    energy: {label: 'Beam energy', sw: 'energy', sets: 'the energy of the electrons arriving at the membrane', cfg: 'worked out before the config is written: reach_m and the source share',
             curves: ['rfilm', 'eta', 'Eexit', 'rgas', 'reachM', 'iafter', 'tshare'], results: ['peak', 'current', 'uv'], measure: 'The accelerating voltage on the gun, read from its supply. Check by measuring transmission through one membrane at several energies: it should switch on near the energy where the range equals the thickness.',
             standin: 'Range formula and material numbers, as for the membrane.'},
    spot:   {label: 'Opening width', sw: 'spot', sets: 'the width of the opening the source comes through (four standard deviations of the spot)', cfg: '[beam] sigma_m = width ÷ 4',
             curves: ['spotA', 'pairs', 'iafter'], results: ['peak', 'current'], measure: 'The membrane window size from its drawing, or the size of the glow where it enters the gas.', standin: 'The Gaussian shape of the spot.'},
    ptube:  {label: 'Tube pressure', sw: 'ptube', sets: 'the pressure on the vacuum side of the membrane, where the source sits', cfg: 'worked out before the config is written: the source share',
             curves: ['mfp', 'tshare', 'dp', 'share'], results: ['peak', 'current'], measure: 'An ion gauge on the tube (yours reads 10⁻⁶ mbar). Check the loss by letting the tube pressure rise and recording the beam current after the membrane.',
             standin: 'The scattering cross-section σ (10⁻²⁰ m² for argon at 1 keV, scaled as Z ÷ E) and the 10 cm path length.'},
    townsend: {label: 'Field ionization (Townsend)', sets: 'whether electrons also make pairs when the field is strong', cfg: '[transport] townsend_A_per_m_Pa, townsend_B_V_per_m_Pa',
             curves: ['alpha'], results: ['current', 'peak'], measure: 'Raise the plate voltage until the current jumps and record that voltage against pressure × gap: the graph "Breakdown voltage (Paschen curve)" takes those points.',
             standin: 'The A and B coefficients are textbook values typed from memory, and the model has no secondary emission, so it cannot hold a discharge by itself.'},
    grid:   {label: 'Grid and time step', sets: 'how finely space and time are cut up; not physics', cfg: '[grid] nx, ny, nz; [solver2d] dt_s',
             curves: ['dx', 'tdiel'], results: [], measure: 'Nothing to measure. Run "Grid check" under Sweep and optimize: a result that changes between 16, 24 and 32 cells is grid error, and no measurement should be fitted closer than that.',
             standin: 'None.'},
  };
  if (!CTL[st.ctl]) st.ctl = 'p';
  const kx2ctl = kx => Object.keys(CTL).find(k => CTL[k].sw === kx);
  const curvesFor = (key, P) => CTL[key].curves.filter(c => !CURVES[c].when || CURVES[c].when(P));
  const valueNow = (key, P) => key === 'gas' ? GASES[P.gas].name : key === 'townsend' ? (P.townsend ? 'on' : 'off') : key === 'grid' ? `${P.grid}³ cells, ${n(P.dt * 1e6)} µs` :
    key === 'thick' ? `${MEMBRANES[P.membrane] ? MEMBRANES[P.membrane].name : P.membrane === 'none' ? 'no membrane' : 'set by hand'}, ${n(P.thick * 1e9)} nm` : `${n(P[key] / C.kOf(key))} ${C.SW[key].unit}`;

  // ---------------------------------------------------------------- data sets
  // Units a measured column may be in, as factors to the unit the model uses.
  const dens = {'m⁻³': 1, 'cm⁻³': 1e6};
  const UNITS = {V: {V: 1, kV: 1e3}, p: {Pa: 1, mbar: 100, Torr: 133.322, mTorr: 0.133322, kPa: 1000}, Te: {eV: 1, K: 1 / 11604.5}, S0: {'1/(m³ s)': 1, '1/(cm³ s)': 1e6}, reach: lens, spot: lens, window: pct,
                 thick: {nm: 1, µm: 1000}, energy: {keV: 1, eV: 1e-3}, cl2: {'%': 1, fraction: 100, ppm: 1e-4}, ptube: {mbar: 1, Pa: 0.01, Torr: 1.33322, mTorr: 1.33322e-3},
                 uv: {mW: 1, W: 1e3, µW: 1e-3}, current: amps, ionflux: {'1/(cm² s)': 1, '1/(m² s)': 1e-4}, peak: dens, centre: dens, meta: dens};
  const unitsOf = key => UNITS[key] || (CURVES[key] && (CURVES[key].units || {[CURVES[key].unit || 'number']: 1})) || {number: 1};
  const qLabel = q => C.QN[q] ? C.QN[q][0] : CURVES[q] ? CURVES[q].label : q, qUnit = q => C.QN[q] ? C.QN[q][1] : CURVES[q] ? CURVES[q].unit : '';
  const qOptions = kx => Object.keys(C.QN).concat(CTL[kx2ctl(kx)].curves);
  let nextId = 1, rev = 1;
  const cur = () => st.sets[st.active] || null;
  function addSet(name, table) {
    const sh = shapeTable(table.rows);
    if (sh.data.length < 1 || sh.headers.length < 2) return false;
    const g = sh.headers.map(guessColumn), sweepable = Object.keys(C.SW);
    let xc = g.findIndex(k => sweepable.includes(k.kind)); if (xc < 0) xc = 0;
    const kx = sweepable.includes(g[xc].kind) ? g[xc].kind : 'p', opts = qOptions(kx);
    let yc = g.findIndex((k, i) => i !== xc && opts.includes(k.kind)); if (yc < 0) yc = xc === 0 ? 1 : 0;
    const q = opts.includes(g[yc].kind) ? g[yc].kind : 'current', ec = g.findIndex((k, i) => i !== xc && i !== yc && k.kind === 'err');
    const unit = (key, u) => (u && unitsOf(key)[u] ? u : Object.keys(unitsOf(key))[0]);
    st.sets.push({id: nextId++, name, headers: sh.headers, data: sh.data, skipped: sh.skipped, flip: false, xc, yc, ec, kx, xu: unit(kx, g[xc].unit), q, yu: unit(q, g[yc].unit), rev: rev++, model: null});
    return true;
  }
  async function loadFiles(files) {
    let added = 0; const notes = [];
    for (const f of files) {
      try {
        const tables = await readTables(f.name, new Uint8Array(await f.arrayBuffer())); let got = 0;
        for (const t of tables) if (addSet(tables.length > 1 ? `${f.name} · ${t.name}` : f.name, t)) got++;
        added += got; if (!got) notes.push(`${f.name}: no table with at least two columns of numbers was found in it`);
      } catch (e) { notes.push(`${f.name}: ${e.message}`); }
    }
    if (added) st.active = st.sets.length - added;
    say((added ? `${added} table${added > 1 ? 's' : ''} loaded. Check the two column choices below, then compare. ` : '') + notes.join('. '), !added || notes.length > 0);
    syncSets(); A.invalidate(true);
  }
  const say = (t, bad) => { const el = $('vMsg'); el.textContent = t; el.classList.toggle('warn', !!bad); };

  // The measured points of a data set in the model's units, and the model at the same settings.
  // Returns {x, d, e, m, line, ok, why}: m[i] is null where the model has no value.
  let cache = {sig: '', out: null};
  function predict(ds, src) {
    const solver = !!C.QN[ds.q], cv = CURVES[ds.q];
    const sig = [ds.id, ds.rev, ds.kx, ds.xu, ds.q, ds.yu, ds.xc, ds.yc, ds.ec, ds.flip, st.tol, solver ? (ds.model ? ds.model.rev : 0) : JSON.stringify(A.state.params) + (cv && cv.live ? src.t : '')].join('|');
    if (cache.sig === sig) return cache.out;
    const fx = unitsOf(ds.kx)[ds.xu] || 1, fy = (unitsOf(ds.q)[ds.yu] || 1) * (ds.flip ? -1 : 1), pts = [];
    for (const r of ds.data) if (isFinite(r[ds.xc]) && isFinite(r[ds.yc])) pts.push([r[ds.xc] * fx, r[ds.yc] * fy, ds.ec >= 0 && isFinite(r[ds.ec]) ? Math.abs(r[ds.ec] * fy) : NaN]);
    const step = Math.max(1, Math.ceil(pts.length / 2000)), use = pts.filter((_, i) => i % step === 0).sort((a, b) => a[0] - b[0]);
    const out = {x: use.map(r => r[0]), d: use.map(r => r[1]), e: use.every(r => r[2] > 0) ? use.map(r => r[2]) : null, m: use.map(() => null), line: null, why: '', thinned: step > 1 ? pts.length : 0};
    if (!use.length) out.why = 'The two chosen columns have no row where both are numbers.';
    else if (solver) {
      if (!ds.model) out.why = 'Press "Run the model at these points" under Your data to get the model\'s values.';
      else {
        // the runs were made at the measured values rounded to 6 figures, so a point a hair outside the first or last run still counts
        const M = ds.model, tx = v => M.log ? Math.log(v) : v, mx = M.xs.map(tx), a = M.xs[0], b = M.xs[M.xs.length - 1], near = (x, v) => Math.abs(x - v) <= 1e-5 * Math.max(Math.abs(x), Math.abs(v));
        out.m = M.xs.length ? out.x.map(x => near(x, a) ? M.ys[0] : near(x, b) ? M.ys[M.ys.length - 1] : M.xs.length === 1 || (M.log && !(x > 0)) ? null : C.interp(mx, M.ys, tx(x))) : out.m;
        if (!M.xs.length) out.why = 'Every model run failed at these settings (ionization ran away). Lower the pressure or the electron temperature and run again.';
        out.line = {x: M.xs, y: M.ys};
      }
    } else if (cv) {
      const P0 = A.state.params, k = C.kOf(ds.kx), f = x => { try { const v = cv.f(derive(Object.assign({}, P0, {[ds.kx]: x * k})), src); return isFinite(v) ? v : null; } catch (e) { return null; } };
      if (cv.when && !cv.when(P0)) out.why = `"${cv.label}" has no value with the settings as they are (${ds.q === 'eta' || ds.q === 'Eexit' || ds.q === 'rfilm' ? 'pick a membrane material under Source and membrane' : 'pick Xe and add chlorine'}).`;
      else {
        out.m = out.x.map(f);
        const lo = Math.min(...out.x), hi = Math.max(...out.x), log = lo > 0 && hi / lo >= 20, xs = Array.from({length: 120}, (_, i) => hi > lo ? (log ? lo * Math.pow(hi / lo, i / 119) : lo + (hi - lo) * i / 119) : lo);
        out.line = {x: xs, y: xs.map(f)};
      }
    }
    const ok = out.m.map((v, i) => v !== null && isFinite(v) ? i : -1).filter(i => i >= 0);
    out.used = ok; out.outside = out.m.length - ok.length;
    out.opposite = ok.length > 0 && ok.filter(i => out.d[i] * out.m[i] < 0).length > ok.length / 2;
    out.score = ok.length ? score(ok.map(i => out.d[i]), ok.map(i => out.m[i]), out.e ? ok.map(i => out.e[i]) : null, Math.max(1, st.tol) / 100) : null;
    cache = {sig, out};
    return out;
  }
  const VERDICT = {agrees: 'Agrees', shape: 'Right shape, wrong size', trend: 'Same trend only', no: 'Does not agree', few: 'Too few points to judge'};
  function verdictText(s, q) {
    if (!s) return '';
    const within = `${n(100 * s.rms, 2)} % scatter (rms, relative to the size of your data)`, tol = `${n(100 * s.tol, 2)} %`;
    const lever = q === 'uv' ? 'the chlorine rate numbers, or how much of the light your detector collects' : q === 'current' || q === 'ionflux' || q === 'peak' || q === 'centre' || q === 'meta' ? 'the source strength (set it from a measured beam current) or the mobilities' : 'the stand-in constants in that equation';
    return s.verdict === 'few' ? `Only ${s.N} point${s.N > 1 ? 's' : ''}: at least 3 are needed to judge. The model is off by ${within}.`
      : s.verdict === 'agrees' ? `Agrees: ${within}${isFinite(s.chi2) ? `, χ² per point ${n(s.chi2, 2)}` : ''}, inside the ${tol} you set as agreement.`
      : s.verdict === 'shape' ? `Right shape, wrong size: the model is off by ${within}, but one factor of ${n(s.scale)} on the model brings it to ${n(100 * s.rmsScaled, 2)} %. A single factor points at ${lever}.`
      : s.verdict === 'trend' ? `Same trend only: model and data rise and fall together (rank correlation ${n(s.rank, 2)}), but the model is off by ${within} and no single factor fixes it (${n(100 * s.rmsScaled, 2)} % left).`
      : `Does not agree: ${within}, and the trends differ (rank correlation ${n(s.rank, 2)}). Either a setting does not match the experiment or an effect is missing from the model.`;
  }
  // The settings a comparison was made at, leaving out the one that came from the data column.
  const conditions = (P, skip) => [['gas', GASES[P.gas].name.toLowerCase() + (cl2Of(P) && skip !== 'cl2' ? ` with ${n(100 * cl2Of(P), 2)} % Cl₂` : '')], ['p', `${n(P.p)} Pa`], ['V', `plate ${n(P.V)} V`], ['Te', `T<sub>e</sub> ${n(P.Te)} eV`], ['S0', `source ${n(P.S0, 2)} /(m³ s)`],
    ['membrane', MEMBRANES[P.membrane] ? `${MEMBRANES[P.membrane].name} membrane${skip === 'thick' ? '' : ` ${n(P.thick * 1e9)} nm`}${skip === 'energy' ? '' : `, ${n(P.energy)} keV beam`}` : P.membrane === 'none' ? 'no membrane' : 'membrane set by hand']].filter(r => r[0] !== skip).map(r => r[1]).join(', ');

  let running = false;
  async function runModel() {
    const ds = cur(); if (!ds || running) return;
    if (!C.QN[ds.q]) { say('This comparison uses an equation alone, so there is nothing to run: it is already on the "Validation" graphs.'); return; }
    if (!C.usable(ds.kx)) { say(`${C.SW[ds.kx].label} has no effect with the settings as they are (${C.SW[ds.kx].needs === 'xe' ? 'pick Xe' : C.SW[ds.kx].needs === 'custom' ? 'set the membrane to "By hand"' : 'pick a membrane material'}).`, true); return; }
    if (!C.lock()) { say('The second solver is busy with a sweep or grid check. Wait for it to finish, then press again.', true); return; }
    running = true; $('vRun').disabled = true;
    try {
      const S = C.SW[ds.kx], fx = unitsOf(ds.kx)[ds.xu] || 1, all = [...new Set(ds.data.filter(r => isFinite(r[ds.xc]) && isFinite(r[ds.yc])).map(r => +(r[ds.xc] * fx).toPrecision(6)))].sort((a, b) => a - b);
      const xs = all.filter(x => x >= S.min && x <= S.max), lo = xs[0], hi = xs[xs.length - 1], log = xs.length > 1 && (!!S.log || (lo > 0 && hi / lo >= 20));
      if (!xs.length) { say(`None of the measured ${S.label.toLowerCase()} values lie inside the model's range (${n(S.min)} to ${n(S.max)} ${S.unit}). Check the unit chosen for that column.`, true); return; }
      const grid = xs.length <= 21 ? xs : Array.from({length: 21}, (_, i) => log ? lo * Math.pow(hi / lo, i / 20) : lo + (hi - lo) * i / 20);
      const base = Object.assign({}, A.state.params, {grid: 16}), settle = Math.min(20, Math.max(0.2, A.state.cmp.settle || 2)) * 1e-3, M = {xs: [], ys: [], log, failed: 0, base, dropped: all.length - xs.length};
      let t = null;
      for (let i = 0; i < grid.length; i++) {
        say(`Running the model at point ${i + 1} of ${grid.length}…`);
        const m = await C.runCase(Object.assign({}, base, {[ds.kx]: grid[i] * C.kOf(ds.kx)}), t, t === null ? Math.max(settle, 3e-3) : settle);
        if (m && !m.failed) { M.xs.push(grid[i]); M.ys.push(C.pull(m)[ds.q]); t = m.time; } else { M.failed++; t = null; }
        M.rev = rev++; ds.model = M; A.invalidate(true);
      }
      say(`Model run at ${M.xs.length} of ${grid.length} settings on a 16³ grid${M.failed ? ` (${M.failed} failed: ionization ran away)` : ''}${M.dropped ? `; ${M.dropped} measured values lie outside the model's range and are left out` : ''}. See the "Validation" graphs.`, M.failed > 0);
    } finally { running = false; C.unlock(); syncSets(); }
  }

  // ---------------------------------------------------------------- settings section
  function syncSets() {
    const ds = cur(), has = !!ds;
    $('vSet').innerHTML = st.sets.length ? st.sets.map((s, i) => `<option value="${i}"${i === st.active ? ' selected' : ''}>${esc(s.name)} (${s.data.length} rows)</option>`).join('') : '<option value="-1">No data loaded yet</option>';
    for (const id of ['vSet', 'vDrop', 'vXc', 'vKx', 'vXu', 'vYc', 'vQ', 'vYu', 'vEc', 'vRun', 'vFlip']) $(id).disabled = !has;
    $('vFlip').checked = has && ds.flip;
    if (!has) { $('vPrev').innerHTML = ''; for (const id of ['vXc', 'vKx', 'vXu', 'vYc', 'vQ', 'vYu', 'vEc']) $(id).innerHTML = ''; $('vRun').textContent = 'Run the model at these points'; return; }
    const cols = ds.headers.map((h, i) => `<option value="${i}">${esc(h)}</option>`).join(''), unitOpts = key => Object.keys(unitsOf(key)).map(u => `<option value="${esc(u)}">${esc(u)}</option>`).join('');
    $('vXc').innerHTML = cols; $('vXc').value = ds.xc; $('vYc').innerHTML = cols; $('vYc').value = ds.yc;
    $('vEc').innerHTML = '<option value="-1">None</option>' + cols; $('vEc').value = ds.ec;
    $('vKx').innerHTML = Object.keys(C.SW).map(k => `<option value="${k}">${C.SW[k].label}</option>`).join(''); $('vKx').value = ds.kx;
    const full = Object.keys(C.QN), eqs = CTL[kx2ctl(ds.kx)].curves;
    $('vQ').innerHTML = `<optgroup label="Full model (runs the solver)">${full.map(k => `<option value="${k}">${C.QN[k][0]}</option>`).join('')}</optgroup><optgroup label="One equation alone (instant)">${eqs.map(k => `<option value="${k}">${CURVES[k].label}</option>`).join('')}</optgroup>`;
    if (!full.includes(ds.q) && !eqs.includes(ds.q)) { ds.q = 'current'; ds.yu = 'A'; ds.model = null; ds.rev = rev++; }
    $('vQ').value = ds.q; $('vXu').innerHTML = unitOpts(ds.kx); $('vXu').value = ds.xu; $('vYu').innerHTML = unitOpts(ds.q); $('vYu').value = ds.yu;
    $('vRun').disabled = running || !C.QN[ds.q]; $('vRun').textContent = C.QN[ds.q] ? (ds.model ? 'Run the model again' : 'Run the model at these points') : 'No run needed: one equation alone';
    const show = [ds.xc, ds.yc].concat(ds.ec >= 0 ? [ds.ec] : []);
    $('vPrev').innerHTML = `<tr>${show.map(c => `<th>${esc(ds.headers[c])}</th>`).join('')}</tr>` + ds.data.slice(0, 4).map(r => `<tr>${show.map(c => `<td>${n(r[c], 4)}</td>`).join('')}</tr>`).join('') + (ds.data.length > 4 ? `<tr><td colspan="${show.length}">… ${ds.data.length - 4} more rows${ds.skipped ? `, ${ds.skipped} rows without numbers skipped` : ''}</td></tr>` : '');
  }
  A.onBoot(() => {
    A.addSection('secVal', 'Your data: Excel, Word, CSV', `
      <p class="small">Load a measurement file or paste a table. Say which column is the control you changed and which is the result you read, and the page runs the model at your settings and scores the match. Reads .xlsx, .docx (tables), .ods, .csv, .tsv, .txt and .json. Old .xls files and PDFs are not read: save as .xlsx or .csv, or copy the table and paste it. Nothing is uploaded: the file is read in this page and forgotten when you close it.</p>
      <label class="f small">Measurement files<input type="file" id="vFile" multiple accept=".xlsx,.xlsm,.docx,.ods,.csv,.tsv,.txt,.dat,.json,text/plain,text/csv"></label>
      <textarea id="vPaste" placeholder="or paste a table here, header row first:&#10;Pressure (Torr), Current (µA)&#10;0.5, 0.12&#10;1.0, 0.25" aria-label="Pasted table of measurements"></textarea>
      <div class="inline"><button type="button" id="vAdd">Add the pasted table</button><button type="button" id="vDemo">Load an example</button></div>
      <p class="small" id="vMsg" role="status">No data loaded yet.</p>
      <label class="f small">Data set<select id="vSet"></select></label>
      <div class="two">
        <label class="f small">Column you changed<select id="vXc"></select></label>
        <label class="f small">It is the control<select id="vKx"></select></label>
        <label class="f small">Its unit<select id="vXu"></select></label>
        <label class="f small">Column you read<select id="vYc"></select></label>
        <label class="f small">It is the result<select id="vQ"></select></label>
        <label class="f small">Its unit<select id="vYu"></select></label>
        <label class="f small">Uncertainty column (same unit, optional)<select id="vEc"></select></label>
        <label class="f small">Counts as agreement within (%)<input type="text" id="vTol" inputmode="decimal"></label>
      </div>
      <label class="check"><input type="checkbox" id="vFlip"><span>Flip the sign of the result column. <span class="small">The model counts plate current positive when the plate collects more ions than electrons; a meter wired the other way reads the opposite sign.</span></span></label>
      <table class="data" id="vPrev"></table>
      <div class="inline"><button type="button" class="primary" id="vRun">Run the model at these points</button><button type="button" id="vDrop">Remove this data set</button></div>
      <p class="small">The model is run with every other setting as it is on the sliders, so set the gas, pressure, voltage and source to what the experiment used before you run it. Up to 21 settings are run and the model is read between them.</p>`);
    $('vFile').addEventListener('change', e => { const f = [...e.target.files]; if (f.length) loadFiles(f); e.target.value = ''; });
    $('vAdd').addEventListener('click', () => {
      const t = textTables($('vPaste').value);
      if (t.length && addSet(`Pasted table ${nextId}`, t[0])) { st.active = st.sets.length - 1; say('Pasted table added. Check the two column choices below, then compare.'); } else say('No table with at least two columns of numbers was found in the pasted text.', true);
      syncSets(); A.invalidate(true);
    });
    $('vDemo').addEventListener('click', () => {      // made-up numbers, only to show the steps
      addSet('Example (made-up numbers): transmission against thickness', {rows: [['Thickness (nm)', 'Transmission (%)', 'Uncertainty (%)'], ['20', '97', '2'], ['50', '90', '2'], ['100', '78', '3'], ['200', '52', '4'], ['400', '18', '4']]});
      st.active = st.sets.length - 1; if (!MEMBRANES[A.state.params.membrane]) { A.state.params.membrane = 'SiN'; A.syncAll(); A.changed(false); }
      say('Example loaded with made-up numbers, and the membrane set to silicon nitride so the equation has a value. Open the "Validation" graphs.'); syncSets(); A.invalidate(true);
    });
    $('vSet').addEventListener('change', e => { st.active = +e.target.value; syncSets(); A.invalidate(true); });
    $('vDrop').addEventListener('click', () => { if (cur()) { st.sets.splice(st.active, 1); st.active = Math.min(st.active, st.sets.length - 1); say(st.sets.length ? 'Data set removed.' : 'No data loaded yet.'); syncSets(); A.invalidate(true); } });
    const map = (id, f) => $(id).addEventListener('change', e => { const ds = cur(); if (!ds) return; f(ds, e.target.value); ds.rev = rev++; syncSets(); A.invalidate(true); });
    map('vXc', (ds, v) => { ds.xc = +v; ds.model = null; }); map('vYc', (ds, v) => { ds.yc = +v; }); map('vEc', (ds, v) => { ds.ec = +v; });
    map('vKx', (ds, v) => { ds.kx = v; ds.xu = Object.keys(unitsOf(v))[0]; ds.model = null; });
    map('vXu', (ds, v) => { ds.xu = v; ds.model = null; }); map('vYu', (ds, v) => { ds.yu = v; });
    map('vQ', (ds, v) => { ds.q = v; ds.yu = Object.keys(unitsOf(v))[0]; ds.model = null; });
    $('vTol').value = st.tol; $('vTol').addEventListener('input', e => { const v = Number(e.target.value), ok = isFinite(v) && v > 0; e.target.setAttribute('aria-invalid', String(!ok)); if (ok) { st.tol = v; A.invalidate(true); } });
    $('vFlip').addEventListener('change', e => { const ds = cur(); if (ds) { ds.flip = e.target.checked; ds.rev = rev++; A.invalidate(true); } });
    $('vRun').addEventListener('click', runModel);
    syncSets();
  });
  const openSection = id => { const d = $(id); if (d) { d.open = true; if (!A.state.drawer) { const b = $('drawerBtn'); if (b) b.click(); } d.scrollIntoView({block: 'nearest'}); } };

  // ---------------------------------------------------------------- graphs
  const ctlPicker = (ctx, extra) => {
    ctx.opts.innerHTML = `<label>Control <select data-o="ctl">${Object.keys(CTL).map(k => `<option value="${k}"${k === st.ctl ? ' selected' : ''}>${CTL[k].label}</option>`).join('')}</select></label>` + (extra || '');
    ctx.opts.querySelector('[data-o="ctl"]').addEventListener('change', e => { st.ctl = e.target.value; st.curve = ''; A.invalidate(true); });
  };

  // 1. the plan: measure, optimize, validate
  const PLAN = [
    {what: 'Light at 308 nm', tool: 'Calibrated photodiode or power meter behind a 308 nm filter, corrected for the share of the light it sees', q: 'uv', eq: 'P = (h c ÷ λ) Σ ( ν n<sub>Xe*</sub> + K<sub>3</sub> n<sub>gas</sub> n<sub>+</sub> n<sub>−</sub> ) × A ÷ (A + Q) × ΔV', sweep: ['cl2', 'p', 'S0', 'V']},
    {what: 'Plate current', tool: 'Picoammeter in series with the plate', q: 'current', eq: 'I = e ( Γ<sub>i</sub> − Γ<sub>e</sub> ) × plate area', sweep: ['V', 'p', 'S0']},
    {what: 'Ions reaching the plate (dose rate)', tool: 'Plate current at a strongly negative voltage ÷ (e × area), or a Faraday cup', q: 'ionflux', eq: 'Γ<sub>i</sub> ≈ 0.61 n<sub>e</sub> u<sub>B</sub> at a sheath edge', sweep: ['V', 'p', 'S0']},
    {what: 'Electron density', tool: 'Langmuir probe: n<sub>e</sub> = I<sub>sat</sub> ÷ (0.61 e u<sub>B</sub> A)', q: 'centre', eq: '∂n/∂t + ∇·Γ = S, with Γ = ± μ n E − D ∇n', sweep: ['p', 'S0', 'cl2']},
    {what: 'Membrane transmission', tool: 'Faraday cup current with the membrane in ÷ current with it out', q: 'eta', eq: 'η = exp( −γ y ÷ (1 − y) ), y = t ÷ R', sweep: ['thick', 'energy']},
    {what: 'Beam loss in the tube', tool: 'Beam current after the membrane while the tube pressure is let up', q: 'tshare', eq: 'exp( −L n σ ), n = p<sub>tube</sub> ÷ (k<sub>B</sub> T)', sweep: ['ptube']},
    {what: 'Beam current after the membrane', tool: 'Faraday cup in place of the box', q: 'iafter', sets: 'S0', eq: 'I = e S₀ × share × (2π σ²) × reach × W ÷ E', sweep: []},
    {what: 'Plume reach', tool: 'Side-on photograph of the glow, or a probe moved along the beam', q: 'reachM', sets: 'reach', eq: 'S ∝ exp( −y ÷ reach ), reach = R ÷ 2', sweep: ['energy', 'p']},
    {what: 'Electron temperature', tool: 'Langmuir probe slope, or a Boltzmann plot of line intensities', sets: 'Te', eq: 'd ln I<sub>e</sub> ÷ dV = 1 ÷ T<sub>e</sub>', graph: 'Boltzmann plot', sweep: []},
    {what: 'Box pressure', tool: 'Capacitance manometer', sets: 'p', eq: 'n<sub>gas</sub> = p ÷ (k<sub>B</sub> T)', sweep: []},
    {what: 'Tube pressure', tool: 'Ion gauge on the tube', sets: 'ptube', eq: 'λ = 1 ÷ (n σ)', sweep: []},
    {what: 'Emission lines', tool: 'Spectrometer', eq: 'I ∝ g A exp( −E<sub>upper</sub> ÷ T<sub>e</sub> )', graph: 'Spectrum against measurement', sweep: []},
    {what: 'Breakdown voltage', tool: 'Raise the plate voltage until the current jumps', eq: 'V<sub>b</sub> = B p d ÷ ln( A p d ÷ ln(1 + 1/γ) )', graph: 'Breakdown voltage (Paschen curve)', sweep: []},
  ];
  A.addGraph('v-plan', {label: 'Plan: measure, optimize, validate', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div class="calc plan"></div></div>';
    const host = ctx.stage.querySelector('.calc');
    host.addEventListener('click', e => {
      const b = e.target.closest('button'); if (!b) return;
      if (b.dataset.k && C.QN[b.dataset.q]) {            // a solver result: set up the sweep for this row
        const set = (id, v) => { const el = $(id); el.value = v; el.dispatchEvent(new Event('input', {bubbles: true})); el.dispatchEvent(new Event('change', {bubbles: true})); };
        set('cSwKey', b.dataset.k); set('cSwQ', b.dataset.q); openSection('secSweep');
      } else if (b.dataset.k) { st.ctl = b.dataset.k; st.curve = b.dataset.q; A.choose(ctx.pane, 'v-curve'); }       // one equation: its curve is the sweep
      else if (b.dataset.ctl) { st.ctl = b.dataset.ctl; A.choose(ctx.pane, 'v-eq'); }
      else if (b.dataset.data) openSection('secVal');
    });
    let last = '';
    return {draw() {
      const src = A.shown(); if (!src) return;
      const card = r => {
        const sets = st.sets.filter(s => r.q && s.q === r.q), best = sets.map(s => ({s, p: predict(s, src)})).find(o => o.p.score) || null;
        const model = r.sets ? `sets the <button type="button" data-ctl="${r.sets}">${CTL[r.sets].label}</button> slider${r.q ? `, through "${qLabel(r.q).toLowerCase()}"` : ''}` : r.graph ? `the graph "${r.graph}" under Theory and data` : `the result "${qLabel(r.q).toLowerCase()}"`;
        const sweep = r.sweep.length ? r.sweep.map(k => `<button type="button" data-k="${k}" data-q="${r.q}">${C.SW[k].label}</button>`).join(' ') : '';
        const valid = best ? `<b class="v-${best.p.score.verdict}">${VERDICT[best.p.score.verdict]}</b>, ${n(100 * best.p.score.rms, 2)} % rms over ${best.p.score.N} points (${esc(best.s.name)})`
          : sets.length ? `${sets.map(s => esc(s.name)).join(', ')} loaded, not compared yet: open "Validation: data against the model"` : r.graph ? 'paste your numbers under Measured data' : r.q ? 'no data yet <button type="button" data-data="1">Add data</button>' : 'read it off the instrument and set the slider';
        return `<div class="crow"><div class="cf">${r.what}</div><div class="cp"><span>Measure with</span> ${r.tool}</div><div class="cp"><span>In the model</span> ${model}</div><div class="cp"><span>Equation</span> ${r.eq}</div>` +
          (sweep ? `<div class="cp"><span>Optimize by sweeping</span> ${sweep}</div>` : '') + `<div class="cp"><span>Validate</span> ${valid}</div></div>`;
      };
      const html = head('1. Measure first: the inputs that set a slider') + PLAN.filter(r => r.sets).map(card).join('') +
        head('2. Then predict, optimize and validate: the results') + PLAN.filter(r => !r.sets && r.q).map(card).join('') +
        head('3. Other checks on the theory') + PLAN.filter(r => !r.sets && !r.q).map(card).join('');
      if (html !== last) { last = html; host.innerHTML = html; }
      ctx.cap.textContent = 'What to measure, with what, and which equation it tests. Inputs come first because every result depends on them. A button under "Optimize by sweeping" sets up that sweep (or opens the equation\'s curve); "Add data" opens the place to load a file; "Validate" fills in once a data set is compared.';
    }};
  }});

  // 2. one control: its equations, with the live numbers
  A.addGraph('v-eq', {label: 'One control: its equations', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div class="calc"></div></div>'; ctlPicker(ctx);
    const host = ctx.stage.querySelector('.calc'); let shown = '';
    return {draw() {
      const src = A.shown(); if (!src) return;
      const sel = ctx.opts.querySelector('select'); if (sel.value !== st.ctl) sel.value = st.ctl;
      if (shown !== st.ctl) { shown = st.ctl; ctx.stage.firstChild.scrollTop = 0; }
      const c = CTL[st.ctl], P = src.applied, d = derive(P), list = curvesFor(st.ctl, d.P), off = c.curves.length - list.length;
      const data = st.sets.filter(s => kx2ctl(s.kx) === st.ctl);
      host.innerHTML = head('What it sets') + row(c.label, c.sets, '', valueNow(st.ctl, d.P), `in the config: ${c.cfg}`) +
        head('Equations it enters') + list.map(id => { const q = CURVES[id], v = q.f(d, src); return row(q.label, q.formula, q.sub(d, src), `${n(v)}${q.unit ? ' ' + q.unit : ''}`, q.note); }).join('') +
        (off ? para('Not shown', `${off} more equation${off > 1 ? 's' : ''} appl${off > 1 ? 'y' : 'ies'} once ${st.ctl === 'cl2' || st.ctl === 'p' ? 'xenon with chlorine is chosen' : 'a membrane material is chosen'}.`) : '') +
        head('What it moves in the full model') + para(c.results.length ? c.results.map(k => C.QN[k][0]).join(', ') : 'Nothing physical', c.results.length ? `These come from the solver, not from one formula. ${c.sw ? `Sweep ${c.label.toLowerCase()} under Sweep and optimize to see them, or load data and compare.` : ''}` : 'Only the numerical error changes.') +
        head('How to pin it down on the bench') + para('Measure', c.measure) +
        head('Stand-ins in these equations') + para('Not yet checked', c.standin) +
        (data.length ? head('Your data on this control') + para(data.map(s => esc(s.name)).join(', '), 'Open "Validation: data against the model" to see the comparison.') : '');
      ctx.cap.textContent = `Every equation the ${c.label.toLowerCase()} control enters, with the numbers from the settings in force at t = ${n(src.t * 1e3)} ms. ${c.sw ? 'Each one is drawn alone in "One control: equation curve and your data".' : ''}`;
    }};
  }});

  // 3. one equation alone, as a curve against its control, with any data mapped to it
  A.addGraph('v-curve', {label: 'One control: equation curve and your data', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div></div></div>';
    const host = ctx.stage.querySelector('.fill > div'); let chart = null, sigOpts = '', sigChart = '';
    return {draw() {
      const src = A.shown(); if (!src) return;
      if (!CTL[st.ctl].sw) st.ctl = 'p';
      const c = CTL[st.ctl], S = C.SW[c.sw], P = src.applied, d0 = derive(P), list = curvesFor(st.ctl, d0.P);
      if (!list.length) { host.innerHTML = ''; chart = null; sigChart = ''; }
      else if (!list.includes(st.curve)) st.curve = list[0];
      const so = st.ctl + '|' + list.join(',');
      if (so !== sigOpts) {
        sigOpts = so;
        ctx.opts.innerHTML = `<label>Control <select data-o="ctl">${Object.keys(CTL).filter(k => CTL[k].sw).map(k => `<option value="${k}">${CTL[k].label}</option>`).join('')}</select></label><label>Equation <select data-o="curve">${list.map(k => `<option value="${k}">${CURVES[k].label}</option>`).join('')}</select></label>`;
        ctx.opts.querySelector('[data-o="ctl"]').addEventListener('change', e => { st.ctl = e.target.value; st.curve = ''; A.invalidate(true); });
        ctx.opts.querySelector('[data-o="curve"]').addEventListener('change', e => { st.curve = e.target.value; A.invalidate(true); });
      }
      ctx.opts.querySelector('[data-o="ctl"]').value = st.ctl;
      if (!list.length) { ctx.cap.textContent = `The equations behind ${c.label.toLowerCase()} have no value with the settings as they are: ${st.ctl === 'cl2' ? 'pick Xe under Gas and plate, then add chlorine' : 'pick a membrane material under Source and membrane'}.`; return; }
      ctx.opts.querySelector('[data-o="curve"]').value = st.curve;
      const q = CURVES[st.curve], k = C.kOf(c.sw), xLog = !!S.log || (S.min > 0 && S.max / S.min >= 50);
      const xs = Array.from({length: 160}, (_, i) => xLog ? S.min * Math.pow(S.max / S.min, i / 159) : S.min + (S.max - S.min) * i / 159);
      const ys = xs.map(x => { const v = q.f(derive(Object.assign({}, P, {[c.sw]: x * k})), src); return isFinite(v) ? v : NaN; }), pos = ys.filter(v => v > 0);
      const yLog = pos.length === ys.filter(isFinite).length && pos.length > 1 && Math.max(...pos) / Math.min(...pos) > 300;
      const sc = [st.ctl, st.curve, xLog, yLog].join('|');
      if (sc !== sigChart) { sigChart = sc; host.innerHTML = ''; chart = makeChart(host, {height: 380, xLog, yLog, decades: 8, yLabel: `${q.label}${q.unit ? ` (${q.unit})` : ''}`, xLabel: `${S.label.toLowerCase()} (${S.unit})`}); }
      const now = P[c.sw] / k, series = [{name: 'the equation alone', color: MODEL, x: xs, y: ys}];
      let note = `${q.label} against ${S.label.toLowerCase()}, from the one formula ${q.formula}, with every other setting as it is now. The rule marks the current setting (${n(now)} ${S.unit}): ${n(q.f(d0, src))}${q.unit ? ' ' + q.unit : ''}.`;
      if (q.live) note += ' This one uses the plasma on screen, so it moves as the plasma settles.';
      const mine = st.sets.filter(s => s.kx === c.sw && s.q === st.curve);
      for (const s of mine.slice(0, 3)) { const p = predict(s, src); series.push({name: `measured: ${s.name}`, short: 'measured', color: DATA, points: true, x: p.x, y: p.d, err: p.e}); if (p.score) note += ` ${esc(s.name)}: ${verdictText(p.score, s.q)}`; }
      if (!mine.length) note += ' Load measurements of this quantity under "Your data" and they are drawn here as dots.';
      chart.update({xDomain: [S.min, S.max], marks: [{x: now, label: 'now'}], series}); ctx.cap.innerHTML = note;
    }};
  }});

  // 4. validation: the data set against the model
  const noData = ctx => { ctx.cap.textContent = 'No data yet. Open "Your data: Excel, Word, CSV" in the settings, load a file or paste a table, and choose the two columns.'; };
  A.addGraph('v-fit', {label: 'Validation: data against the model', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div></div></div>';
    const host = ctx.stage.querySelector('.fill > div'); let chart = null, sig = '';
    return {draw() {
      const src = A.shown(), ds = cur(); if (!src) return;
      if (!ds) { host.innerHTML = ''; chart = null; sig = ''; noData(ctx); return; }
      const p = predict(ds, src), S = C.SW[ds.kx], lo = Math.min(...p.x), hi = Math.max(...p.x), xLog = p.x.length > 1 && lo > 0 && hi / lo >= 30;
      const all = p.d.concat(p.line ? p.line.y.filter(v => v !== null && isFinite(v)) : []), pos = all.filter(v => v > 0), yLog = pos.length === all.length && pos.length > 1 && Math.max(...pos) / Math.min(...pos) > 300;
      const sc = [ds.id, ds.kx, ds.q, xLog, yLog].join('|');
      if (sc !== sig) { sig = sc; host.innerHTML = ''; chart = makeChart(host, {height: 380, xLog, yLog, decades: 8, yLabel: `${qLabel(ds.q)}${qUnit(ds.q) ? ` (${qUnit(ds.q)})` : ''}`, xLabel: `${S.label.toLowerCase()} (${S.unit})`}); }
      const series = [];
      if (p.line) {
        series.push({name: C.QN[ds.q] ? 'model (solver, 16³ grid)' : 'model (the equation alone)', short: 'model', color: MODEL, x: p.line.x, y: p.line.y.map(v => v === null ? NaN : v)});
        if (C.QN[ds.q]) series.push({name: 'model runs', short: 'run', color: MODEL, points: true, x: p.line.x, y: p.line.y});
        if (p.score && p.score.verdict === 'shape') series.push({name: `model × ${n(p.score.scale)} (best single factor)`, short: 'scaled', color: 'var(--ink-2)', dash: '2 3', x: p.line.x, y: p.line.y.map(v => v === null ? NaN : v * p.score.scale)});
      }
      series.push({name: `measured (${p.x.length} points${p.e ? ', bars: your uncertainty' : ''})`, short: 'measured', color: DATA, points: true, x: p.x, y: p.d, err: p.e});
      const pad = xLog ? [lo / 1.15, hi * 1.15] : [lo - (hi - lo || Math.abs(lo) || 1) * 0.04, hi + (hi - lo || Math.abs(hi) || 1) * 0.04];
      chart.update({xDomain: pad, series});
      const base = ds.model && C.QN[ds.q] ? ds.model.base : A.state.params;
      ctx.cap.innerHTML = `${esc(ds.name)}: ${qLabel(ds.q).toLowerCase()} against ${S.label.toLowerCase()}. ` + (p.why ? esc(p.why) : `${verdictText(p.score, ds.q)}${p.outside ? ` ${p.outside} point${p.outside > 1 ? 's' : ''} outside the model's range left out.` : ''}${p.thinned ? ` Every ${Math.ceil(p.thinned / 2000)}th of your ${p.thinned} rows is used.` : ''}${p.opposite ? ' Your numbers and the model have opposite signs at most points: if your meter is wired the other way round, tick "Flip the sign" under Your data.' : ''} Every other setting as the model was run: ${conditions(base, ds.kx)}. A match here means the numbers agree at these settings, not that the stand-ins are right elsewhere.`);
    }};
  }});

  // 5. the score and the points, one by one
  A.addGraph('v-score', {label: 'Validation: score and points', group: G, mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div class="scroll"><table class="data" data-t="s"></table><table class="data wrap" data-t="p"></table></div></div>';
    const ts = ctx.stage.querySelector('[data-t="s"]'), tp = ctx.stage.querySelector('[data-t="p"]'); let last = '';
    return {draw() {
      const src = A.shown(), ds = cur(); if (!src) return;
      if (!ds) { ts.innerHTML = tp.innerHTML = ''; last = ''; noData(ctx); return; }
      const p = predict(ds, src), s = p.score, S = C.SW[ds.kx], u = qUnit(ds.q);
      const stat = (name, v, means) => `<tr><td>${name}</td><td>${v}</td><td class="why">${means}</td></tr>`;
      const top = !s ? `<tr><td colspan="3" class="why">${esc(p.why || 'The model has no value at any of your points.')}</td></tr>` :
        stat('Verdict', `<b class="v-${s.verdict}">${VERDICT[s.verdict]}</b>`, `agreement means within ${n(100 * s.tol, 2)} %${p.e ? ', or χ² per point of 2 or less' : ''} (your choice under Your data)`) +
        stat('Points compared', s.N, p.outside ? `${p.outside} left out: no model value there` : 'all of them') +
        stat('Scatter (rms)', `${n(100 * s.rms, 2)} %`, '√( Σ(model − data)² ÷ Σ data² )') +
        stat('Bias', `${s.bias > 0 ? '+' : ''}${n(100 * s.bias, 2)} %`, 'mean of (model − data) ÷ mean size of the data; + means the model reads high') +
        stat('R²', n(s.r2, 3), '1 − Σ(data − model)² ÷ Σ(data − its mean)²; 1 is perfect, below 0 is worse than a flat line') +
        stat('Best single factor', `× ${n(s.scale)}`, `data ≈ factor × model; scatter left with it: ${n(100 * s.rmsScaled, 2)} %`) +
        stat('Rank correlation', n(s.rank, 2), '+1 when model and data rise and fall together, whatever their sizes') +
        (isFinite(s.chi2) ? stat('χ² per point', n(s.chi2, 2), 'Σ((model − data) ÷ uncertainty)² ÷ N; about 1 means the gaps are the size of your error bars') : '');
      const rows = p.x.map((x, i) => { const m = p.m[i], has = m !== null && isFinite(m), diff = has && p.d[i] !== 0 ? 100 * (m - p.d[i]) / Math.abs(p.d[i]) : NaN;
        return `<tr><td>${n(x, 4)}</td><td>${n(p.d[i], 4)}</td>${p.e ? `<td>${n(p.e[i], 2)}</td>` : ''}<td>${has ? n(m, 4) : '–'}</td><td>${isFinite(diff) ? (diff > 0 ? '+' : '') + n(diff, 2) + ' %' : '–'}</td>${p.e ? `<td>${has ? (Math.abs(m - p.d[i]) <= 2 * p.e[i] ? 'yes' : 'no') : '–'}</td>` : ''}</tr>`; }).slice(0, 400).join('');
      const html = top + '§' + rows;
      if (html !== last) {
        last = html; ts.innerHTML = '<tr><th>Score</th><th>Value</th><th>What it means</th></tr>' + top;
        tp.innerHTML = `<tr><th>${S.label} (${S.unit})</th><th>Measured${u ? ` (${u})` : ''}</th>${p.e ? '<th>±</th>' : ''}<th>Model${u ? ` (${u})` : ''}</th><th>Model − measured</th>${p.e ? '<th>Within 2 bars</th>' : ''}</tr>` + rows;
      }
      ctx.cap.textContent = `${ds.name}: how the model compares with each measured point, in the model's units (${ds.headers[ds.xc]} read as ${ds.xu}, ${ds.headers[ds.yc]} read as ${ds.yu}). The thresholds behind the verdict are a proposal, not a standard: change the percentage under Your data.`;
    }};
  }});

  A.val = {CTL, CURVES, derive, predict, addSet, W_PAIR};
})();
