// uv_lines.js -- ultraviolet emission features between 200 and 400 nm, for the skin-dose visual.
// The plan calls for lines from a checked source (the NIST Atomic Spectra Database). That source could
// not be reached when this file was written, so the table holds only a few well-known features typed
// from memory, EVERY ONE MARKED verified: false. Replace them, gas by gas, with checked entries and set
// verified: true only for those. An empty list means "nothing entered yet", not "no lines".
'use strict';
const UV_LINES = {
  He: [{nm: 388.9, what: 'He I', verified: false}],
  Ne: [],
  Ar: [],
  Kr: [],
  Xe: [],
  // Features that show up in almost any discharge open to air or water vapour, whatever the working gas.
  impurities: [
    {nm: 308.9, what: 'OH (A-X) band head', verified: false},
    {nm: 315.9, what: 'N2 second positive', verified: false},
    {nm: 337.1, what: 'N2 second positive', verified: false},
    {nm: 357.7, what: 'N2 second positive', verified: false},
    {nm: 380.5, what: 'N2 second positive', verified: false},
  ],
};
if (typeof module !== 'undefined') module.exports = {UV_LINES};
