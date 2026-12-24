// gases.js -- the gas table behind the viewer's "Gas" control.
//
// EVERY NUMBER HERE IS A STAND-IN. Argon's transport and rate numbers are the ones in
// config/argon2d_standin.cfg. For the other gases:
//   mass, Eiz, Eex, lines : atomic data typed from memory of standard tables (NIST ASD).
//                           CHECK against the source before quoting any of them.
//   mue_p, mui_p          : electron and ion mobility times pressure, m^2 Pa / (V s).
//                           Argon is the stand-in; the others are scaled from textbook
//                           reduced mobilities (Kr and Xe electron values are rough guesses).
//   tA, tB                : Townsend ionization coefficients, alpha = A p exp(-B p / E), in
//                           1/(m Pa) and V/(m Pa). Textbook values (Raizer, Gas Discharge
//                           Physics, table of A and B) typed from memory and converted from
//                           1/(cm Torr) and V/(cm Torr). CHECK before quoting.
//   Dm_p                  : metastable diffusion times pressure, m^2 Pa / s. Argon stand-in,
//                           others scaled by sqrt(mass ratio).
//   d                     : gas-kinetic diameter, m (for the atom mean free path only).
//   gm                    : statistical weight of the metastable level (ground state is 1).
//   lines                 : [wavelength nm, upper-level energy eV] of well-known emission lines.
// Rate coefficients for gases other than argon are argon's stand-in fits with the
// activation energy rescaled by the threshold (see rateSet in app.js): placeholders.
const GASES = {
  He: {name: 'Helium',  mass: 4.0026,  Eiz: 24.587, Eex: 19.82, gm: 3, mue_p: 10400, mui_p: 105, Dm_p: 0.076, tA: 2.25,  tB: 25.5,  d: 2.6e-10,
       lines: [[388.86, 23.01], [447.15, 23.74], [471.31, 23.59], [492.19, 23.74], [501.57, 23.09], [587.56, 23.07], [667.82, 23.07], [706.52, 22.72], [728.13, 22.92]]},
  Ne: {name: 'Neon',    mass: 20.180,  Eiz: 21.565, Eex: 16.62, gm: 5, mue_p: 18200, mui_p: 41,  Dm_p: 0.034, tA: 3.00,  tB: 75.0,  d: 2.75e-10,
       lines: [[585.25, 18.97], [594.48, 18.70], [609.62, 18.71], [614.31, 18.64], [633.44, 18.58], [640.22, 18.56], [650.65, 18.58], [667.83, 18.70], [692.95, 18.64], [703.24, 18.38], [724.52, 18.38]]},
  Ar: {name: 'Argon',   mass: 39.948,  Eiz: 15.760, Eex: 11.55, gm: 5, mue_p: 4000,  mui_p: 16,  Dm_p: 0.024, tA: 9.00,  tB: 135.0, d: 3.4e-10,
       lines: [[415.86, 14.53], [420.07, 14.50], [427.22, 14.52], [696.54, 13.33], [706.72, 13.30], [738.40, 13.30], [750.39, 13.48], [763.51, 13.17], [772.38, 13.15], [794.82, 13.28], [801.48, 13.09], [811.53, 13.08], [842.46, 13.09]]},
  Kr: {name: 'Krypton', mass: 83.798,  Eiz: 14.000, Eex: 9.915, gm: 5, mue_p: 3700,  mui_p: 9.1, Dm_p: 0.017, tA: 12.75, tB: 180.0, d: 3.6e-10,
       lines: [[427.40, 12.81], [431.96, 12.78], [557.03, 12.14], [587.09, 12.14], [758.74, 11.67], [760.15, 11.55], [769.45, 11.53], [811.29, 11.44], [819.01, 11.55], [829.81, 11.53]]},
  Xe: {name: 'Xenon',   mass: 131.293, Eiz: 12.130, Eex: 8.315, gm: 5, mue_p: 3000,  mui_p: 5.6, Dm_p: 0.013, tA: 19.5,  tB: 262.5, d: 3.96e-10,
       lines: [[450.10, 11.07], [462.43, 11.00], [467.12, 10.97], [823.16, 9.82], [828.01, 9.93], [881.94, 9.72], [904.54, 9.69], [916.27, 9.79], [979.97, 9.58]]},
};
if (typeof module !== 'undefined') module.exports = {GASES};
