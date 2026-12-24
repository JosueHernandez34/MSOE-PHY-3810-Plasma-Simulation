// sheets.js -- reads measured data out of the files a lab actually has, and scores it against a model.
// No library: an .xlsx, .docx or .ods file is a zip of XML, opened here with the browser's own inflate.
//
//   readTables(name, bytes)  -> Promise of [{name, rows}]   rows = arrays of cell text
//       .xlsx .xlsm   every sheet (cached values of formulas; dates come out as Excel day numbers)
//       .docx         every table in the document; if there is none, the text itself as one table
//       .ods          every sheet
//       .csv .tsv .txt .dat and anything else that is text: comma, tab, semicolon or spaces
//       .json         an array of rows, an array of objects, or an object of columns
//       .xls (the old binary Excel) and .pdf are NOT read: save as .xlsx or .csv, or paste the table.
//   textTables(text)         -> the same for pasted text
//   shapeTable(rows)         -> {headers, data, skipped}   finds the header row; data = rows of numbers (NaN where a cell is not one)
//   guessColumn(header)      -> {kind, unit} read off a header such as "Pressure (Torr)"
//   score(d, m, e, tol)      -> how well model values m match data d (uncertainties e optional)
// Nothing leaves the page: files are read in the browser and kept in memory only.
// Plain script: works in a page and in node (see check_sheets.cjs).
'use strict';

const SHEET_LIMIT = {bytes: 25e6, rows: 20000, cols: 60, tables: 40};

// ---------------------------------------------------------------- zip
const u16 = (b, o) => b[o] | (b[o + 1] << 8), u32 = (b, o) => (b[o] | (b[o + 1] << 8) | (b[o + 2] << 16) | (b[o + 3] << 24)) >>> 0;
async function inflateRaw(bytes) {
  if (typeof DecompressionStream === 'undefined') throw new Error('this browser cannot unpack the file: save it as .csv and load that');
  const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate-raw'));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}
// The files inside a zip, as {name: () => Promise<text>}.
function zipEntries(b) {
  let end = -1;
  for (let i = b.length - 22; i >= Math.max(0, b.length - 66000); i--) if (u32(b, i) === 0x06054b50) { end = i; break; }
  if (end < 0) throw new Error('not a zip file (an .xlsx, .docx or .ods should be one)');
  const count = u16(b, end + 10), out = {}; let p = u32(b, end + 16);
  for (let n = 0; n < count && p + 46 <= b.length && u32(b, p) === 0x02014b50; n++) {
    const method = u16(b, p + 10), csize = u32(b, p + 20), nameLen = u16(b, p + 28), extra = u16(b, p + 30), comment = u16(b, p + 32), local = u32(b, p + 42);
    const name = new TextDecoder().decode(b.subarray(p + 46, p + 46 + nameLen));
    out[name] = async () => {
      const start = local + 30 + u16(b, local + 26) + u16(b, local + 28), raw = b.subarray(start, start + csize);
      if (method !== 0 && method !== 8) throw new Error('the file is packed in a way this page cannot read');
      return new TextDecoder().decode(method === 8 ? await inflateRaw(raw) : raw);
    };
    p += 46 + nameLen + extra + comment;
  }
  return out;
}

// ---------------------------------------------------------------- xml helpers (regular expressions are enough for these fixed formats)
const unxml = s => s.replace(/&(#x[0-9a-fA-F]+|#\d+|amp|lt|gt|quot|apos);/g, (m, e) =>
  e === 'amp' ? '&' : e === 'lt' ? '<' : e === 'gt' ? '>' : e === 'quot' ? '"' : e === 'apos' ? "'" : String.fromCodePoint(e[1] === 'x' ? parseInt(e.slice(2), 16) : +e.slice(1)));
const attr = (tag, name) => { const m = new RegExp(`(?:^|\\s)${name}="([^"]*)"`).exec(tag); return m ? unxml(m[1]) : null; };
const each = (xml, re, f) => { let m; re.lastIndex = 0; while ((m = re.exec(xml))) f(m); };
const colIndex = ref => { let n = 0; for (const ch of ref) { const c = ch.charCodeAt(0); if (c < 65 || c > 90) break; n = n * 26 + c - 64; } return n - 1; };
const trimRows = rows => { while (rows.length && rows[rows.length - 1].every(c => c === '')) rows.pop(); return rows.map(r => { const o = r.slice(0, SHEET_LIMIT.cols); for (let i = 0; i < o.length; i++) if (o[i] === undefined) o[i] = ''; return o; }); };

async function readXlsx(zip) {
  if (!zip['xl/workbook.xml']) throw new Error('no workbook inside: is this really an Excel .xlsx file?');
  const shared = [];
  if (zip['xl/sharedStrings.xml']) each(await zip['xl/sharedStrings.xml'](), /<si\b[^>]*>([\s\S]*?)<\/si>/g, m => {
    let t = ''; each(m[1].replace(/<rPh\b[\s\S]*?<\/rPh>/g, ''), /<t\b[^>]*>([\s\S]*?)<\/t>/g, k => { t += unxml(k[1]); }); shared.push(t);
  });
  const rels = {};
  if (zip['xl/_rels/workbook.xml.rels']) each(await zip['xl/_rels/workbook.xml.rels'](), /<Relationship\b([^>]*)>/g, m => { rels[attr(m[1], 'Id')] = attr(m[1], 'Target'); });
  const sheets = [];
  each(await zip['xl/workbook.xml'](), /<sheet\b([^>]*)>/g, m => {
    const target = rels[attr(m[1], 'r:id')] || `worksheets/sheet${sheets.length + 1}.xml`;
    sheets.push({name: attr(m[1], 'name') || `Sheet ${sheets.length + 1}`, path: target.startsWith('/') ? target.slice(1) : 'xl/' + target});
  });
  const out = [];
  for (const s of sheets.slice(0, SHEET_LIMIT.tables)) {
    if (!zip[s.path]) continue;
    const rows = [];
    each(await zip[s.path](), /<row\b([^>]*)>([\s\S]*?)<\/row>/g, m => {
      if (rows.length >= SHEET_LIMIT.rows) return;
      const r = +attr(m[1], 'r') || rows.length + 1; while (rows.length < Math.min(r, SHEET_LIMIT.rows) - 1) rows.push([]);
      const row = []; let next = 0;
      each(m[2], /<c\b([^>]*?)(?:\/>|>([\s\S]*?)<\/c>)/g, c => {
        const ref = attr(c[1], 'r'), i = ref ? colIndex(ref) : next, t = attr(c[1], 't'), v = /<v\b[^>]*>([\s\S]*?)<\/v>/.exec(c[2] || '');
        let text = '';
        if (t === 'inlineStr') each(c[2] || '', /<t\b[^>]*>([\s\S]*?)<\/t>/g, k => { text += unxml(k[1]); });
        else if (v) text = t === 's' ? (shared[+v[1]] || '') : t === 'b' ? (v[1] === '1' ? 'TRUE' : 'FALSE') : unxml(v[1]);
        next = i + 1; if (i >= 0 && i < SHEET_LIMIT.cols) row[i] = text.trim();
      });
      rows.push(row);
    });
    out.push({name: s.name, rows: trimRows(rows)});
  }
  return out;
}

async function readDocx(zip) {
  if (!zip['word/document.xml']) throw new Error('no document inside: is this really a Word .docx file?');
  const xml = await zip['word/document.xml'](), out = [];
  const textOf = x => { let t = ''; each(x, /<w:t(?:\s[^>]*)?>([\s\S]*?)<\/w:t>|<w:(?:tab|br|cr)(?:\s[^>]*)?\/?>|<w:p(?:\s[^>]*)?>/g, k => { t += k[1] !== undefined ? unxml(k[1]) : (t ? ' ' : ''); }); return t.replace(/\s+/g, ' ').trim(); };
  each(xml, /<w:tbl(?:\s[^>]*)?>([\s\S]*?)<\/w:tbl>/g, m => {
    const rows = [];
    each(m[1], /<w:tr(?:\s[^>]*)?>([\s\S]*?)<\/w:tr>/g, r => { const row = []; each(r[1], /<w:tc(?:\s[^>]*)?>([\s\S]*?)<\/w:tc>/g, c => row.push(textOf(c[1]))); if (rows.length < SHEET_LIMIT.rows) rows.push(row); });
    if (out.length < SHEET_LIMIT.tables) out.push({name: `Table ${out.length + 1}`, rows: trimRows(rows)});
  });
  if (out.length) return out;
  const lines = []; each(xml, /<w:p(?:\s[^>]*)?>([\s\S]*?)<\/w:p>/g, p => lines.push(textOf('<w:p>' + p[1])));     // no table: the numbers may be typed as lines of text
  return textTables(lines.join('\n')).map(t => Object.assign(t, {name: 'Text'}));
}

async function readOds(zip) {
  if (!zip['content.xml']) throw new Error('no content inside: is this really an .ods spreadsheet?');
  const out = [];
  each(await zip['content.xml'](), /<table:table\b([^>]*)>([\s\S]*?)<\/table:table>/g, m => {
    const rows = [];
    each(m[2], /<table:table-row\b[^>]*?(?:\/>|>([\s\S]*?)<\/table:table-row>)/g, r => {
      const row = [];
      each(r[1] || '', /<table:(?:covered-)?table-cell\b([^>]*?)(?:\/>|>([\s\S]*?)<\/table:(?:covered-)?table-cell>)/g, c => {
        const rep = Math.min(+attr(c[1], 'table:number-columns-repeated') || 1, SHEET_LIMIT.cols), val = attr(c[1], 'office:value');
        let text = val !== null ? val : ''; if (val === null) each(c[2] || '', /<text:p\b[^>]*>([\s\S]*?)<\/text:p>/g, k => { text += (text ? ' ' : '') + unxml(k[1].replace(/<[^>]+>/g, '')); });
        for (let i = 0; i < rep && row.length < SHEET_LIMIT.cols; i++) row.push(text.trim());
      });
      if (rows.length < SHEET_LIMIT.rows) rows.push(row);
    });
    if (out.length < SHEET_LIMIT.tables) out.push({name: attr(m[1], 'table:name') || `Sheet ${out.length + 1}`, rows: trimRows(rows)});
  });
  return out;
}

// ---------------------------------------------------------------- text and json
// One line of delimited text, honouring "quoted, cells".
function splitLine(line, d) {
  const out = []; let cur = '', q = false;
  for (let i = 0; i < line.length; i++) {
    const ch = line[i];
    if (q) { if (ch === '"') { if (line[i + 1] === '"') { cur += '"'; i++; } else q = false; } else cur += ch; }
    else if (ch === '"' && cur.trim() === '') q = true;
    else if (ch === d) { out.push(cur.trim()); cur = ''; }
    else cur += ch;
  }
  out.push(cur.trim()); return out;
}
function textTables(text) {
  const lines = String(text || '').replace(/^\uFEFF/, '').split(/\r?\n/).filter(l => l.trim() !== '').slice(0, SHEET_LIMIT.rows);
  if (!lines.length) return [];
  const count = ch => lines.reduce((s, l) => s + (l.split(ch).length - 1), 0);
  const tabs = count('\t'), semis = count(';'), commas = count(','), d = tabs >= lines.length * 0.5 ? '\t' : semis >= lines.length * 0.5 && semis >= commas * 0.5 ? ';' : commas >= lines.length * 0.5 ? ',' : null;
  // No delimiter: columns are separated by spaces. Lines of numbers split on any space; a line of words (a header)
  // is split the same way only if that gives the same number of columns, otherwise on runs of two or more spaces.
  const toks = l => l.trim().split(/\s+/), numLine = lines.map(toks).find(t => t.length && t.every(c => isFinite(toNumber(c)))), width = numLine ? numLine.length : 0;
  const loose = l => { const t = toks(l); if (t.every(c => isFinite(toNumber(c))) || t.length === width) return t; const w = l.trim().split(/\s{2,}/); return w.length === width ? w : [l.trim()]; };
  let rows = lines.map(l => d ? splitLine(l, d) : loose(l));
  // A file split by semicolons or tabs that has "1,5" and no "1.5" anywhere writes its decimals with a comma.
  if (d !== ',' && rows.some(r => r.some(c => /^[-+]?\d*,\d+(e[-+]?\d+)?$/i.test(c))) && !rows.some(r => r.some(c => /^[-+]?\d*\.\d+(e[-+]?\d+)?$/i.test(c))))
    rows = rows.map(r => r.map(c => /^[-+]?\d*,\d+(e[-+]?\d+)?$/i.test(c) ? c.replace(',', '.') : c));
  return [{name: 'Table', rows: trimRows(rows)}];
}
function jsonTables(text) {
  const j = JSON.parse(text), cell = v => v === null || v === undefined ? '' : String(v), out = [];
  const one = (name, v) => {
    if (Array.isArray(v) && v.length && Array.isArray(v[0])) out.push({name, rows: trimRows(v.map(r => r.map(cell)))});
    else if (Array.isArray(v) && v.length && typeof v[0] === 'object' && v[0]) { const keys = [...new Set(v.flatMap(o => Object.keys(o)))]; out.push({name, rows: trimRows([keys].concat(v.map(o => keys.map(k => cell(o[k])))))}); }
    else if (v && typeof v === 'object' && !Array.isArray(v)) {
      const keys = Object.keys(v), cols = keys.filter(k => Array.isArray(v[k]) && (v[k].length === 0 || typeof v[k][0] !== 'object'));
      if (cols.length >= 2) { const n = Math.max(...cols.map(k => v[k].length)); out.push({name, rows: trimRows([cols].concat(Array.from({length: n}, (_, i) => cols.map(k => cell(v[k][i])))))}); }
      else for (const k of keys) if (out.length < SHEET_LIMIT.tables) one(k, v[k]);
    }
  };
  one('Data', j); return out;
}

async function readTables(name, bytes) {
  const b = bytes instanceof Uint8Array ? bytes : new Uint8Array(bytes), ext = (/\.([a-z0-9]+)$/i.exec(name || '') || [, ''])[1].toLowerCase();
  if (b.length > SHEET_LIMIT.bytes) throw new Error('the file is larger than 25 MB: export the columns you need as .csv');
  const isZip = b.length > 4 && b[0] === 0x50 && b[1] === 0x4b;
  if (ext === 'xls' || (b[0] === 0xD0 && b[1] === 0xCF)) throw new Error('old Excel format (.xls): in Excel choose "Save as" and pick .xlsx or .csv, then load that');
  if (ext === 'pdf' || (b[0] === 0x25 && b[1] === 0x50 && b[2] === 0x44 && b[3] === 0x46)) throw new Error('a PDF cannot be read here: select the table in the PDF, copy it, and paste it into the box below');
  if (isZip) {
    const zip = zipEntries(b);
    if (zip['xl/workbook.xml']) return readXlsx(zip);
    if (zip['word/document.xml']) return readDocx(zip);
    if (zip['content.xml']) return readOds(zip);
    throw new Error('this zip file is not an Excel, Word or OpenDocument file');
  }
  const text = new TextDecoder(b[0] === 0xFF && b[1] === 0xFE ? 'utf-16le' : 'utf-8').decode(b);
  if (ext === 'json' || /^\s*[\[{]/.test(text)) { try { const t = jsonTables(text); if (t.length) return t; } catch (e) { if (ext === 'json') throw new Error('the JSON could not be read: ' + e.message); } }
  return textTables(text);
}

// ---------------------------------------------------------------- from cells to columns of numbers
// "1,5" (decimal comma), "1 234.5", "3.2e-6", "12 %", "5×10^3" and "−4" all count as numbers.
function toNumber(cell) {
  let s = String(cell === undefined || cell === null ? '' : cell).trim().replace(/[\u2212\u2013]/g, '-').replace(/[\u00a0\u202f]/g, '');
  if (s === '') return NaN;
  s = s.replace(/\s*[×x*]\s*10\s*\^?\s*([-+]?\d+)$/i, 'e$1').replace(/\s*%$/, '');
  if (/^[-+]?[1-9]\d{0,2}(,\d{3})+(\.\d+)?$/.test(s)) s = s.replace(/,/g, '');          // 1,234,567.8
  else if (/^[-+]?\d*,\d+(e[-+]?\d+)?$/i.test(s)) s = s.replace(',', '.');         // 1,5
  s = s.replace(/^([-+]?\d+)\s+(\d{3})(?=\D|$)/, '$1$2');
  return /^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(s) ? Number(s) : NaN;
}
// Finds where the numbers start. The row just above them, if it is words, is the header row.
function shapeTable(rows) {
  const numeric = r => r.reduce((s, c) => s + (isFinite(toNumber(c)) ? 1 : 0), 0), width = Math.min(SHEET_LIMIT.cols, rows.reduce((w, r) => Math.max(w, r.length), 0));
  const need = width >= 2 ? 2 : 1; let first = rows.findIndex(r => numeric(r) >= need);
  if (first < 0) return {headers: [], data: [], skipped: rows.length, first: -1};
  let head = null;
  for (let i = first - 1; i >= 0 && i >= first - 3; i--) if (rows[i].some(c => c !== '' && !isFinite(toNumber(c)))) { head = rows[i]; break; }
  const letter = i => { let s = '', n = i + 1; while (n > 0) { s = String.fromCharCode(65 + (n - 1) % 26) + s; n = Math.floor((n - 1) / 26); } return s; };
  const data = [], keep = []; let skipped = 0;
  for (let i = first; i < rows.length; i++) { if (numeric(rows[i]) >= need) data.push(Array.from({length: width}, (_, c) => toNumber(rows[i][c]))); else skipped++; }
  for (let c = 0; c < width; c++) if (data.some(r => isFinite(r[c]))) keep.push(c);             // drop columns with no number in them
  return {headers: keep.map(c => (head && head[c] ? head[c] : `Column ${letter(c)}`)), data: data.map(r => keep.map(c => r[c])), skipped, first};
}

// What a header such as "Chamber pressure [mTorr]" says about its column: the kind of quantity and the unit.
// kind is a key the validation page knows (a control or a result); unit is one of that kind's unit names.
const HEADER_KINDS = [
  ['err',     /uncert|error|sigma|std|\+\/?-|±/i],
  ['ptube',   /tube|source\s*press|vacuum|base\s*press/i],
  ['p',       /press|\bp\s*[\[(]/i],
  ['V',       /volt|bias|\bv\s*[\[(]|potential/i],
  ['uv',      /308|uv|optical|light|photodiode|power|irradi|radiant/i],
  ['current', /current|\bi\s*[\[(]|amp/i],
  ['ionflux', /flux|dose\s*rate/i],
  ['centre',  /density|n_?e\b|ne\s*[\[(]/i],
  ['Te',      /electron\s*temp|\bt_?e\b/i],
  ['thick',   /thick/i],
  ['energy',  /energy|kev|accel/i],
  ['cl2',     /cl_?2|chlor|hcl|halogen|mix/i],
  ['eta',     /transmi/i],
  ['spot',    /aperture|opening|spot/i],
  ['reach',   /reach|range|depth|distance/i],
  ['S0',      /source\s*strength|ioni[sz]ation\s*rate/i],
  ['tshare',  /share|arriv|surviv/i],
];
const UNIT_WORDS = [['mTorr', /m\s*torr/i], ['Torr', /torr/i], ['mbar', /mbar/i], ['kPa', /kpa/i], ['Pa', /\bpa\b/i], ['kV', /\bkv\b/i], ['keV', /kev/i], ['eV', /\bev\b/i],
  ['nA', /\bna\b/i], ['µA', /[µu]a\b|microamp/i], ['mA', /\bma\b|milliamp/i], ['A', /\ba\b|amp/i], ['µW', /[µu]w\b/i], ['mW', /\bmw\b/i], ['W', /\bw\b|watt/i], ['V', /\bv\b|volt/i],
  ['cm⁻³', /cm\s*(\^|\*\*)?\s*-\s*3|cm⁻³|\/\s*cm\s*(\^|\*\*)?\s*3|per\s*cm3/i], ['m⁻³', /m\s*(\^|\*\*)?\s*-\s*3|m⁻³|\/\s*m\s*(\^|\*\*)?\s*3/i],
  ['nm', /\bnm\b/i], ['µm', /[µu]m\b|micron/i], ['mm', /\bmm\b/i], ['cm', /\bcm\b/i], ['ppm', /ppm/i], ['%', /%|percent/i], ['K', /\bk\b|kelvin/i]];
function guessColumn(header) {
  const h = String(header || ''), inside = (/[\[(]([^\])]*)[\])]/.exec(h) || /,\s*([^,]+)$/.exec(h) || /\bin\s+(\S+)$/i.exec(h) || /_([A-Za-zµ%]+)$/.exec(h) || [, ''])[1];
  const kind = (HEADER_KINDS.find(([, re]) => re.test(h)) || [null])[0];
  const unit = (UNIT_WORDS.find(([, re]) => re.test(inside)) || [null])[0];
  return {kind, unit};
}

// ---------------------------------------------------------------- scoring a model against data
// d = measured values, m = model values at the same settings, e = one-sigma uncertainty of each d (optional).
// tol = the relative difference (a fraction) that still counts as agreement. PROPOSED default 0.2: a choice, not a standard.
//   rms     scatter of (model − data), relative to the size of the data: sqrt( Σ(m−d)² ÷ Σd² )
//   bias    mean of (model − data) relative to the mean size of the data: + means the model reads high
//   r2      1 − Σ(d−m)² ÷ Σ(d−d̄)²: 1 is perfect, 0 is no better than a flat line at the data's mean, below 0 is worse
//   scale   the one factor s that best fits data ≈ s × model, and rmsScaled, the scatter left once it is applied
//   rank    Spearman rank correlation: +1 when model and data rise and fall together, whatever their sizes
//   chi2    Σ((m−d) ÷ e)² ÷ N, only when every point has an uncertainty: about 1 means the gaps are the size of the error bars
//   verdict 'agrees' | 'shape' (right shape, wrong size) | 'trend' (rises and falls together only) | 'no' | 'few' (under 3 points)
function score(d, m, e, tol) {
  const N = d.length; tol = tol > 0 ? tol : 0.2;
  if (!N) return null;
  let dd = 0, mm = 0, md = 0, r = 0, sd = 0, sAbs = 0, sDiff = 0;
  for (let i = 0; i < N; i++) { dd += d[i] * d[i]; mm += m[i] * m[i]; md += m[i] * d[i]; r += (m[i] - d[i]) ** 2; sd += d[i]; sAbs += Math.abs(d[i]); sDiff += m[i] - d[i]; }
  const mean = sd / N; let tot = 0; for (let i = 0; i < N; i++) tot += (d[i] - mean) ** 2;
  const scale = mm > 0 ? md / mm : NaN; let rs = 0; for (let i = 0; i < N; i++) rs += (d[i] - scale * m[i]) ** 2;
  const ranks = v => { const idx = v.map((x, i) => i).sort((a, b) => v[a] - v[b]), out = new Array(v.length); for (let i = 0; i < idx.length;) { let j = i; while (j + 1 < idx.length && v[idx[j + 1]] === v[idx[i]]) j++; for (let k = i; k <= j; k++) out[idx[k]] = (i + j) / 2; i = j + 1; } return out; };
  const corr = (a, b) => { const n = a.length, ma = a.reduce((s, x) => s + x, 0) / n, mb = b.reduce((s, x) => s + x, 0) / n; let ab = 0, aa = 0, bb = 0; for (let i = 0; i < n; i++) { ab += (a[i] - ma) * (b[i] - mb); aa += (a[i] - ma) ** 2; bb += (b[i] - mb) ** 2; } return aa > 0 && bb > 0 ? ab / Math.sqrt(aa * bb) : NaN; };
  const hasErr = !!e && e.length === N && e.every(v => v > 0); let chi = 0; if (hasErr) for (let i = 0; i < N; i++) chi += ((m[i] - d[i]) / e[i]) ** 2;
  const out = {N, rms: Math.sqrt(r / Math.max(dd, 1e-300)), bias: sDiff / Math.max(sAbs, 1e-300), r2: tot > 0 ? 1 - r / tot : NaN, scale, rmsScaled: Math.sqrt(rs / Math.max(dd, 1e-300)),
               rank: N >= 3 ? corr(ranks(d), ranks(m)) : NaN, chi2: hasErr ? chi / N : NaN, tol};
  const flat = !(tot > 0) || !isFinite(out.rank);          // data (or model) that does not move has no trend to compare
  out.verdict = N < 3 ? 'few' : (hasErr ? out.chi2 <= 2 : false) || out.rms <= tol ? 'agrees' : out.rmsScaled <= tol && scale > 0 && (flat || out.rank >= 0.5) ? 'shape' : !flat && out.rank >= 0.8 ? 'trend' : 'no';
  return out;
}

if (typeof module !== 'undefined') module.exports = {readTables, textTables, jsonTables, shapeTable, toNumber, guessColumn, score, zipEntries, SHEET_LIMIT};
