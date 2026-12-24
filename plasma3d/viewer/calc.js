// calc.js -- "the calculations": one display that writes out the physics behind the live numbers.
// Every row is the formula, the same formula with the current numbers in it, and the result,
// and it updates as the plasma runs. Nothing here feeds the solver; it only shows the working.
// The numbers inherit the stand-ins. Needs app.js (window.App), model.js, gases.js, charts.js.
'use strict';
(function () {
  const A = window.App, K = A.PHYS, st = A.state;
  if (!st.calcTopic) st.calcTopic = 'probe';
  const n = (v, d) => fmt(v, d || 3);
  const row = (name, f, sub, val, note) => `<div class="crow"><div class="cn">${name}</div><div class="cf">${f}</div>${sub ? `<div class="cs">= ${sub}</div>` : ''}<div class="cv">= ${val}${note ? ` <small>${note}</small>` : ''}</div></div>`;
  const head = t => `<h3>${t}</h3>`;
  const TI = 300 * K.kB / K.e;           // gas temperature in volts (300 K)

  const TOPICS = {
    probe: {label: 'At the probe', build(src) {
      const P = src.applied, g = GASES[P.gas], a = src.at, k = A.probeNumbers(src);
      return [
        row('Gas density', 'n<sub>gas</sub> = p ÷ (k<sub>B</sub> T)', `${n(P.p)} Pa ÷ (${n(K.kB, 4)} J/K × 300 K)`, `${n(src.ngas)} m⁻³`),
        row('Electron mobility', 'μ<sub>e</sub> = (μ<sub>e</sub>·p) ÷ p', `${n(g.mue_p)} ÷ ${n(P.p)} Pa`, `${n(k.mue)} m²/(V s)`, `μ·p is the stand-in number for ${g.name.toLowerCase()}`),
        row('Collision rate of an electron', 'ν<sub>m</sub> = e ÷ (m<sub>e</sub> μ<sub>e</sub>)', `${n(K.e, 4)} C ÷ (${n(K.me, 4)} kg × ${n(k.mue)})`, `${n(k.nu_m)} per second`),
        row('Mean electron speed', 'v̄ = √( 8 e T<sub>e</sub> ÷ (π m<sub>e</sub>) )', `√( 8 × ${n(K.e, 4)} × ${n(P.Te)} eV ÷ (π × ${n(K.me, 4)}) )`, `${n(k.ve)} m/s`),
        row('Electron free path', 'λ = v̄ ÷ ν<sub>m</sub>', `${n(k.ve)} ÷ ${n(k.nu_m)}`, `${n(k.mfp * 1e3)} mm`),
        row('Debye length', 'λ<sub>D</sub> = √( ε₀ T<sub>e</sub> ÷ (e n<sub>e</sub>) )', `√( ${n(K.eps0, 4)} × ${n(P.Te)} ÷ (${n(K.e, 4)} × ${n(a.ne)}) )`, `${n(k.debye * 1e6)} µm`, `one grid cell is ${n(k.cell * 1e6)} µm, so the sheath is not resolved`),
        row('Plasma frequency', 'f<sub>pe</sub> = √( n<sub>e</sub> e² ÷ (ε₀ m<sub>e</sub>) ) ÷ 2π', `√( ${n(a.ne)} × (${n(K.e, 4)})² ÷ (${n(K.eps0, 4)} × ${n(K.me, 4)}) ) ÷ 2π`, `${n(k.fpe)} Hz`),
        row('Reduced field', 'E/N = E ÷ n<sub>gas</sub>', `${n(a.E)} V/m ÷ ${n(src.ngas)} m⁻³`, `${n(k.EN)} Td`, '1 Td = 10⁻²¹ V m²'),
        row('Energy an electron gains between collisions', 'ΔW = E × λ', `${n(a.E)} V/m × ${n(k.mfp)} m`, `${n(k.gain)} eV`, `against T<sub>e</sub> = ${n(P.Te)} eV`),
        row('Drift speeds in the field', 'v<sub>d</sub> = μ E', `electrons ${n(k.mue)} × ${n(a.E)};  ions ${n(k.mui)} × ${n(a.E)}`, `${n(k.mue * a.E)} m/s and ${n(k.mui * a.E)} m/s`),
        row('Bohm speed (ions entering a sheath)', 'u<sub>B</sub> = √( e T<sub>e</sub> ÷ M )', `√( ${n(K.e, 4)} × ${n(P.Te)} ÷ ${n(k.M)} kg )`, `${n(k.bohm)} m/s`),
      ].join('');
    }, cap: src => `Each row: the formula, the same with the live numbers at the probe, the result. Values at t = ${n(src.t * 1e3)} ms.`},

    rates: {label: 'Rates and balance', build(src) {
      const P = src.applied, g = GASES[P.gas], a = src.at, k = A.probeNumbers(src), R = rateSet(P.gas, cl2Of(P));
      const names = {ionization: 'Ionization from the ground state', excitation: 'Excitation to the metastable', step_ioniz: 'Ionization of a metastable', quench: 'Metastable knocked back down'};
      const kk = R.map(r => rateAt(r, P.Te)), [kiz, kex, kst] = kk;
      const Da = k.mui * (P.Te + TI), L = BOX_M, box = P.geometry === 'box', Lam = box ? L / (Math.PI * Math.sqrt(3)) : L / Math.PI, tau = Lam * Lam / Da;
      const beam = a.beam || 0, direct = kiz * src.ngas * a.ne, step = kst * a.nm * a.ne, field = (a.nu || 0) * a.ne;
      return head('Rate coefficients, k = A T<sub>e</sub><sup>B</sup> exp(−E ÷ T<sub>e</sub>)') +
        R.map((r, i) => row(names[r.name] || r.name, r.eq.trim().replace('=>', '→'), `${n(r.A)} × ${n(P.Te)}<sup>${r.B}</sup> × exp(−${r.E} ÷ ${n(P.Te)})`, `${n(kk[i])} m³/s`)).join('') +
        head('Pairs made per m³ per second at the probe') +
        row('By the source', 'S = S₀ × transmission × spot shape × exp(−y ÷ reach)', '', `${n(beam)}`, 'see "The source and the solver"') +
        row('By electrons hitting gas atoms', 'k<sub>iz</sub> n<sub>gas</sub> n<sub>e</sub>', `${n(kiz)} × ${n(src.ngas)} × ${n(a.ne)}`, `${n(direct)}`) +
        row('By electrons hitting metastables', 'k<sub>step</sub> n<sub>m</sub> n<sub>e</sub>', `${n(kst)} × ${n(a.nm)} × ${n(a.ne)}`, `${n(step)}`) +
        (P.townsend ? row('By the field (Townsend)', 'ν<sub>field</sub> n<sub>e</sub>,  ν = α μ<sub>e</sub> E,  α = A p exp(−B p ÷ E)', `${n(a.nu || 0)} × ${n(a.ne)}`, `${n(field)}`) : '') +
        row('Metastables made by electrons', 'k<sub>ex</sub> n<sub>gas</sub> n<sub>e</sub>', `${n(kex)} × ${n(src.ngas)} × ${n(a.ne)}`, `${n(kex * src.ngas * a.ne)}`, `plus ${BEAM.excite} per source pair`) +
        head('Gain against loss (an estimate, not what the solver uses)') +
        row('Ionization rate per electron', 'ν<sub>iz</sub> = k<sub>iz</sub> n<sub>gas</sub>', `${n(kiz)} × ${n(src.ngas)}`, `${n(kiz * src.ngas)} per second`) +
        row('Ambipolar diffusion', 'D<sub>a</sub> = μ<sub>i</sub> (T<sub>e</sub> + T<sub>i</sub>)', `${n(k.mui)} × (${n(P.Te)} + ${n(TI)}) V`, `${n(Da)} m²/s`) +
        row('Diffusion length of the box', box ? 'Λ = L ÷ (π √3)' : 'Λ = L ÷ π', `${n(L * 1e3)} mm ÷ ${box ? '(π √3)' : 'π'}`, `${n(Lam * 1e3)} mm`) +
        row('Time for diffusion to empty the box', 'τ = Λ² ÷ D<sub>a</sub>', `(${n(Lam)} m)² ÷ ${n(Da)}`, `${n(tau * 1e3)} ms`) +
        row('Gain against loss', 'ν<sub>iz</sub> × τ', `${n(kiz * src.ngas)} × ${n(tau)}`, `${n(kiz * src.ngas * tau)}`, 'above 1, ionization outruns diffusion and the density runs away, because T<sub>e</sub> is held fixed');
    }, cap: () => 'How fast pairs are made at the probe, route by route, and whether ionization can outrun diffusion to the walls. The rate fits are stand-ins.'},

    plate: {label: 'Plate current and ion dose', build(src) {
      const P = src.applied, a = src.at, k = A.probeNumbers(src), area = BOX_M * BOX_M, ions = src.ionRate, els = ions - src.current / K.e, bohm = 0.61 * a.ne * k.bohm;
      return row('Ions reaching the plate', 'Σ over the plate of Γ<sub>i</sub> × cell area', 'from the solver', `${n(ions)} per second`) +
        row('Electrons reaching the plate', 'Σ over the plate of Γ<sub>e</sub> × cell area', 'from the solver', `${n(els)} per second`) +
        row('Plate current', 'I = e × (ions per second − electrons per second)', `${n(K.e, 4)} C × (${n(ions)} − ${n(els)})`, `${n(src.current)} A`, `plate at ${n(P.V)} V`) +
        row('Ion dose rate', 'ions per second ÷ plate area', `${n(ions)} ÷ ${n(area * 1e4)} cm²`, `${n(ions / (area * 1e4))} per cm² per second`) +
        row('Ion dose so far', 'Σ (dose rate × time step) since the clock started', `over ${n(src.t * 1e3)} ms`, `${n(src.dose)} per cm²`) +
        row('Time to collect 10¹² ions per cm² at this rate', 't = 10¹² ÷ dose rate', `10¹² ÷ ${n(ions / (area * 1e4))}`, ions > 0 ? `${n(1e12 / (ions / (area * 1e4)))} s` : '–', 'a typical order for a light doping dose; a stand-in target') +
        row('For comparison: Bohm flux if a wall stood at the probe', 'Γ = 0.61 n<sub>e</sub> u<sub>B</sub>', `0.61 × ${n(a.ne)} × ${n(k.bohm)}`, `${n(bohm * 1e-4)} per cm² per second`);
    }, cap: () => 'How the plate current and the ion dose in the top bar are put together from the particle flows the solver reports at the right-hand wall.'},

    solver: {label: 'The source and the solver', build(src) {
      const P = src.applied, g = GASES[P.gas], a = src.at, k = A.probeNumbers(src), N = src.n, dx = BOX_M / N, sig = sigmaOf(P), share = sourceShare(P);
      const tauD = K.eps0 / (K.e * k.mue * Math.max(src.peak, 1));
      return head('What is stepped, in every cell') +
        row('Particle balance (electrons, ions, metastables)', '∂n/∂t + ∇·Γ = S', `${N}³ = ${N * N * N} cells of ${n(dx * 1e3)} mm, time step ${n(P.dt * 1e6)} µs`, 'one implicit step per species') +
        row('Flux: drift in the field plus diffusion', 'Γ = ± μ n E − D ∇n,  D = μ T', `D<sub>e</sub> = ${n(k.mue)} × ${n(P.Te)} V;  D<sub>i</sub> = ${n(k.mui)} × ${n(TI)} V`, `${n(k.mue * P.Te)} and ${n(k.mui * TI)} m²/s`, '+ for ions, − for electrons') +
        row('Potential from the charge (Poisson)', '∇²φ = −e (n<sub>i</sub> − n<sub>e</sub>) ÷ ε₀', `at the probe: ${n(K.e, 4)} × (${n(a.ni)} − ${n(a.ne)})`, `${n(K.e * (a.ni - a.ne))} C/m³ of net charge`, `φ = ${n(a.phi)} V, |E| = ${n(a.E)} V/m there`) +
        row('Why Poisson is solved together with the electrons', 'τ = ε₀ ÷ (e μ<sub>e</sub> n<sub>e</sub>)', `${n(K.eps0, 4)} ÷ (${n(K.e, 4)} × ${n(k.mue)} × ${n(src.peak)})`, `${n(tauD)} s`, `the time step is ${n(P.dt / tauD, 2)} times longer than the plasma takes to cancel a field`) +
        head('The source') +
        row('Shape', 'S = S₀ × transmission × exp(−(Δx² + Δz²) ÷ 2σ²) × exp(−y ÷ reach)', `σ = opening ÷ 4 = ${n(sig * 1e3)} mm, reach = ${n(P.reach * 1e3)} mm`, `${n(P.S0 * share)} per m³ per second at the entry spot`, `S₀ ${n(P.S0)} × transmission ${n(share)}`) +
        row('At the probe', 'S(x, y, z)', '', `${n(a.beam || 0)} per m³ per second`) +
        (P.townsend ? head('Field ionization') + row('Townsend coefficient at the probe', 'α = A p exp(−B p ÷ E)', `${n(g.tA)} × ${n(P.p)} × exp(−${n(g.tB)} × ${n(P.p)} ÷ ${n(a.E)})`, `${n(g.tA * P.p * Math.exp(-g.tB * P.p / Math.max(a.E, 1e-9)))} pairs per metre of drift`) : '');
    }, cap: () => 'The equations the C++ solver steps (drift-diffusion with Scharfetter-Gummel fluxes, backward Euler, Poisson solved with the electron step) and the source term fed into them.'},

    uv: {label: 'Light at 308 nm (Xe with Cl₂)', build(src) {
      const P = src.applied, a = src.at, ex = excimerOf(P), X = EXCIMER, N = src.n;
      if (!ex.x) return row('No chlorine in the gas', 'XeCl* needs xenon and Cl₂', '', 'no 308 nm light', 'pick Xe and add chlorine under Gas and plate');
      return head('From a xenon metastable to a 308 nm photon') +
        row('Chlorine in the gas', 'n<sub>Cl₂</sub> = x p ÷ (k<sub>B</sub> T)', `${n(100 * ex.x)} % × ${n(P.p)} Pa ÷ (k<sub>B</sub> × 300 K)`, `${n(ex.nCl)} m⁻³`) +
        row('How often a metastable meets Cl₂ and makes XeCl*', 'ν = k<sub>h</sub> n<sub>Cl₂</sub>', `${n(X.kh)} m³/s × ${n(ex.nCl)}`, `${n(ex.nuH)} per second`, `a metastable lasts about ${n(1e6 / ex.nuH)} µs; the solver takes this loss into its metastable balance`) +
        row('XeCl* made at the probe', 'ν n<sub>Xe*</sub>', `${n(ex.nuH)} × ${n(a.nm)}`, `${n(ex.nuH * a.nm)} per m³ per second`) +
        row('XeCl* knocked down before it shines', 'Q = k<sub>Xe</sub> n<sub>Xe</sub> + k<sub>Cl₂</sub> n<sub>Cl₂</sub> + k<sub>3</sub> n<sub>Xe</sub>²', `${n(X.kqXe * ex.nXe)} + ${n(X.kqCl2 * ex.nCl)} + ${n(X.k3 * ex.nXe * ex.nXe)}`, `${n(ex.quench)} per second`, 'the last term grows with pressure squared: it is what makes high pressure dim') +
        row('Share that gives off a photon', 'A ÷ (A + Q)', `${n(X.Arad)} ÷ (${n(X.Arad)} + ${n(ex.quench)})`, `${n(100 * ex.yieldR)} %`, `A = 1 ÷ ${n(1e9 / X.Arad)} ns, the time XeCl* takes to shine`) +
        row('308 nm photons at the probe, this route', 'ν n<sub>Xe*</sub> × share', `${n(ex.nuH * a.nm)} × ${n(ex.yieldR)}`, `${n(ex.perMeta * a.nm)} per m³ per second`) +
        head('Chlorine catching electrons, and the ion route') +
        row('How often an electron is caught by Cl₂', 'ν<sub>a</sub> = k<sub>a</sub> n<sub>Cl₂</sub>', `${n(X.katt)} m³/s × ${n(ex.nCl)}`, `${n(ex.nuA)} per second`, `an electron lasts about ${n(1e6 / ex.nuA)} µs before it becomes a Cl⁻ ion; this is what makes too much chlorine cost plasma`) +
        row('Cl⁻ ions at the probe', 'from the solver', '', `${n(a.ncl || 0)} m⁻³`, `beside ${n(a.ne)} electrons and ${n(a.ni)} Xe⁺: negative ions are held in the middle of the plasma`) +
        row('Xe⁺ and Cl⁻ joining into XeCl* (needs a third atom)', 'K<sub>3</sub> n<sub>gas</sub> n<sub>+</sub> n<sub>−</sub>', `${n(X.K3)} m⁶/s × ${n(ex.ngas)} × ${n(a.ni)} × ${n(a.ncl || 0)}`, `${n(X.K3 * ex.ngas * a.ni * (a.ncl || 0))} per m³ per second`, 'grows with pressure; the two-body meeting instead gives an excited xenon atom back') +
        row('308 nm photons at the probe, both routes', '(ν n<sub>Xe*</sub> + K<sub>3</sub> n<sub>gas</sub> n<sub>+</sub> n<sub>−</sub>) × share', '', `${n(ex.perMeta * a.nm + ex.perPair * a.ni * (a.ncl || 0))} per m³ per second`) +
        row('Light from the whole box', 'P = Σ over cells (photons × cell volume) × h c ÷ λ', `${N}³ cells of ${n(Math.pow(BOX_M / N, 3) * 1e9)} mm³, ${n(ex.hv / K.e)} eV a photon`, `${n((src.uv || 0) * 1e3)} mW`, 'given off in every direction; what leaves a window is less');
    }, cap: () => 'How the 308 nm light is worked out from the solver\'s metastable and ion densities. Rate numbers are stand-ins typed from memory. Left out: chlorine being used up or split, electrons knocked off Cl⁻ again, and cooling of the electrons by chlorine.'},

    membrane: {label: 'The tube and the membrane', build(src) {
      const P = src.applied, g = GASES[P.gas], m = membraneOf(P), f = m.film, tb = tubeOf(P);
      const tube = head('In the tube, before the membrane') +
        row('Gas left in the tube', 'n = p ÷ (k<sub>B</sub> T)', `${n(tb.mbar)} mbar = ${n(tb.pPa)} Pa ÷ (k<sub>B</sub> × 300 K)`, `${n(tb.n)} m⁻³`) +
        row('How far an electron gets between collisions', 'λ = 1 ÷ (n σ)', `1 ÷ (${n(tb.n)} × ${n(tb.sigma)} m²)`, tb.mfp >= 1 ? `${n(tb.mfp)} m` : `${n(tb.mfp * 1e3)} mm`, 'σ is a stand-in: 10⁻²⁰ m² for argon at 1 keV, scaled as Z ÷ E') +
        row('Share of the beam that reaches the membrane', 'exp( −L ÷ λ )', `exp( −${n(tb.L * 1e3)} mm ÷ λ )`, tb.share === 1 ? '100 %' : `${n(100 * tb.share)} %`, tb.share === 1 ? 'a loss under 1 part in 100 000 is taken as none' : 'the source strength is cut by this share') +
        row('Pressure the membrane holds', 'Δp = p<sub>box</sub> − p<sub>tube</sub>', `${n(P.p)} Pa − ${n(tb.pPa)} Pa`, `${n(tb.dp)} Pa`, 'whether a film this thin survives it is not worked out here') +
        head('At the membrane and in the box gas');
      if (P.membrane === 'custom') return tube + row('Membrane set by hand', 'reach and transmission come straight from their sliders', '', `reach ${n(P.reach * 1e3)} mm, transmission ${n(100 * P.window)} %`, 'pick a material under Source and membrane to have them worked out');
      const gasRow = row('Density of the gas', 'ρ = p M ÷ (k<sub>B</sub> T)', `${n(P.p)} Pa × ${n(g.mass)} u ÷ (k<sub>B</sub> × 300 K)`, `${n(m.rhoGas)} g/cm³`) +
        row('Range of the beam in the gas', 'R = 0.0276 A E<sup>5/3</sup> ÷ (Z<sup>8/9</sup> ρ) µm', `0.0276 × ${n(g.mass)} × ${n(m.Eexit)}<sup>5/3</sup> ÷ (${GAS_Z[P.gas]}<sup>8/9</sup> × ${n(m.rhoGas)})`, `${n(m.Rgas * 1e3)} mm`) +
        row('Plume reach used by the model', 'reach = R ÷ 2', `${n(m.Rgas * 1e3)} mm ÷ 2`, `${n(m.reach * 1e3)} mm`, m.reach > BOX_M ? 'longer than the box: the beam crosses it almost unweakened' : 'the depth where the source has faded to 37 %');
      if (!f) return tube + row('Open aperture', 'nothing in the way', '', `transmission 100 %, energy ${n(m.E0)} keV`) + gasRow;
      return tube + row(`Range of a ${n(m.E0)} keV electron in ${f.name.replace(/ \(.*/, '').toLowerCase()}`, 'R = 0.0276 A E<sup>5/3</sup> ÷ (Z<sup>8/9</sup> ρ) µm', `0.0276 × ${n(f.A)} × ${n(m.E0)}<sup>5/3</sup> ÷ (${n(f.Z)}<sup>8/9</sup> × ${n(f.rho)} g/cm³)`, `${n(m.R * 1e6)} µm`, 'Kanaya-Okayama') +
        row('Thickness as a share of the range', 'y = t ÷ R', `${n(P.thick * 1e9)} nm ÷ ${n(m.R * 1e9)} nm`, `${n(m.y)}`) +
        row('Share of the beam that gets through', 'η = exp( −γ y ÷ (1 − y) ),  γ = 0.187 Z<sup>2/3</sup>', `exp( −${n(m.gamma)} × ${n(m.y)} ÷ ${n(1 - m.y)} )`, `${n(100 * m.eta)} %`) +
        row('Energy left on the far side', 'E<sub>out</sub> = E (1 − y)<sup>3/5</sup>', `${n(m.E0)} keV × ${n(1 - m.y)}<sup>3/5</sup>`, `${n(m.Eexit)} keV`) + gasRow;
    }, cap: () => 'How the tube pressure and the membrane choice turn into the numbers the solver sees. Closed-form estimates for an electron beam with stand-in material numbers typed from memory: check them, and treat the result as a trend, not a prediction.'},
  };

  A.addGraph('calc', {label: 'The calculations', group: 'Plasma', mount(ctx) {
    ctx.stage.innerHTML = '<div class="fill"><div class="calc"></div></div>';
    ctx.opts.innerHTML = `<label>Show <select data-o="topic">${Object.keys(TOPICS).map(k => `<option value="${k}"${k === st.calcTopic ? ' selected' : ''}>${TOPICS[k].label}</option>`).join('')}</select></label>`;
    const host = ctx.stage.querySelector('.calc');
    ctx.opts.querySelector('select').addEventListener('change', e => { st.calcTopic = e.target.value; ctx.stage.firstChild.scrollTop = 0; A.invalidate(true); });
    return {draw() {
      const src = A.shown(), T = TOPICS[st.calcTopic] || TOPICS.probe;
      host.innerHTML = T.build(src); ctx.cap.textContent = T.cap(src);
    }};
  }});
})();
