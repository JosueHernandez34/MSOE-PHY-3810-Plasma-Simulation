// check_sheets.cjs -- checks sheets.js: the file reader behind "Your data" and the score behind "Validation".
// Run: node plasma3d/viewer/check_sheets.cjs
// The Excel, Word and OpenDocument files are built here in memory (a zip of XML, one entry stored and the
// rest deflated), so the check needs no fixture files. Verification of the reader and the arithmetic only.
'use strict';
const zlib = require('zlib');
const S = require('./sheets.js');
let bad = 0;
const ok = (c, what) => { console.log(`  [${c ? 'pass' : 'FAIL'}] ${what}`); if (!c) bad++; };
const near = (a, b, tol) => Math.abs(a - b) <= (tol || 1e-12) * Math.max(1, Math.abs(b));

function zip(files) {                       // files: {name: text}; first entry stored, the others deflated
  const parts = [], central = []; let off = 0, i = 0;
  for (const [name, text] of Object.entries(files)) {
    const raw = Buffer.from(text, 'utf8'), method = i++ === 0 ? 0 : 8, body = method ? zlib.deflateRawSync(raw) : raw, nm = Buffer.from(name), crc = zlib.crc32(raw);
    const lh = Buffer.alloc(30); lh.writeUInt32LE(0x04034b50, 0); lh.writeUInt16LE(20, 4); lh.writeUInt16LE(method, 8); lh.writeUInt32LE(crc, 14); lh.writeUInt32LE(body.length, 18); lh.writeUInt32LE(raw.length, 22); lh.writeUInt16LE(nm.length, 26);
    const ch = Buffer.alloc(46); ch.writeUInt32LE(0x02014b50, 0); ch.writeUInt16LE(20, 4); ch.writeUInt16LE(20, 6); ch.writeUInt16LE(method, 10); ch.writeUInt32LE(crc, 16); ch.writeUInt32LE(body.length, 20); ch.writeUInt32LE(raw.length, 24); ch.writeUInt16LE(nm.length, 28); ch.writeUInt32LE(off, 42);
    parts.push(lh, nm, body); central.push(ch, nm); off += 30 + nm.length + body.length;
  }
  const cd = Buffer.concat(central), end = Buffer.alloc(22); end.writeUInt32LE(0x06054b50, 0); end.writeUInt16LE(i, 8); end.writeUInt16LE(i, 10); end.writeUInt32LE(cd.length, 12); end.writeUInt32LE(off, 16);
  return new Uint8Array(Buffer.concat([...parts, cd, end]));
}

(async () => {
  console.log('check_sheets: reading files');
  const xlsx = zip({
    '[Content_Types].xml': '<Types/>',
    'xl/workbook.xml': '<workbook xmlns:r="r"><sheets><sheet name="IV &amp; run" sheetId="1" r:id="rId1"/><sheet name="Light" sheetId="2" r:id="rId2"/></sheets></workbook>',
    'xl/_rels/workbook.xml.rels': '<Relationships><Relationship Id="rId1" Type="t" Target="worksheets/sheet1.xml"/><Relationship Id="rId2" Type="t" Target="/xl/worksheets/sheet2.xml"/></Relationships>',
    'xl/sharedStrings.xml': '<sst><si><t>Lab notes &lt;run 3&gt;</t></si><si><t>Pressure (mTorr)</t></si><si><r><t>Plate current </t></r><r><t>[µA]</t></r></si><si><t>ok</t></si></sst>',
    'xl/worksheets/sheet1.xml': '<worksheet><sheetData><row r="1"><c r="A1" t="s"><v>0</v></c></row><row r="3"><c r="A3" t="s"><v>1</v></c><c r="B3" t="s"><v>2</v></c></row>' +
      '<row r="4"><c r="A4"><v>375.5</v></c><c r="B4"><v>0.12</v></c><c r="D4" t="s"><v>3</v></c></row><row r="5"><c r="A5"><v>750</v></c><c r="B5"><f>B4*2</f><v>2.4E-1</v></c></row><row r="6"><c r="A6" t="inlineStr"><is><t>mean</t></is></c><c r="B6"><v>0.18</v></c></row></sheetData></worksheet>',
    'xl/worksheets/sheet2.xml': '<worksheet><sheetData><row><c t="str"><v>Cl2 share (%)</v></c><c t="str"><v>Power at 308 nm (mW)</v></c></row><row><c><v>0.01</v></c><c><v>0.02</v></c></row><row><c><v>1</v></c><c><v>0.008</v></c></row></sheetData></worksheet>',
  });
  let t = await S.readTables('lab.xlsx', xlsx), a = S.shapeTable(t[0].rows), b = S.shapeTable(t[1].rows);
  ok(t.length === 2 && t[0].name === 'IV & run' && t[1].name === 'Light', 'xlsx: both sheets found by name, through the relationships file');
  ok(a.headers.join('|') === 'Pressure (mTorr)|Plate current [µA]' && a.data.length === 2 && a.data[0][0] === 375.5 && a.data[1][1] === 0.24 && a.skipped === 1, 'xlsx: title row and "mean" row skipped, header found, shared and rich-text strings joined, formula value read');
  ok(b.headers[1] === 'Power at 308 nm (mW)' && b.data.length === 2 && b.data[1][1] === 0.008, 'xlsx: cells without a reference are read in order');
  const docx = zip({'[Content_Types].xml': '<Types/>', 'word/document.xml': '<w:document><w:body><w:p><w:r><w:t>Transmission, Faraday cup.</w:t></w:r></w:p><w:tbl><w:tblPr/>' +
    '<w:tr><w:trPr/><w:tc><w:tcPr/><w:p><w:r><w:t>Thickness </w:t></w:r><w:r><w:t xml:space="preserve">(nm)</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>Transmission (%)</w:t></w:r></w:p></w:tc></w:tr>' +
    '<w:tr><w:tc><w:p><w:r><w:t>20</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>96</w:t></w:r></w:p></w:tc></w:tr><w:tr><w:tc><w:p><w:r><w:t>200</w:t></w:r></w:p></w:tc><w:tc><w:p><w:r><w:t>40,5</w:t></w:r></w:p></w:tc></w:tr></w:tbl></w:body></w:document>'});
  t = await S.readTables('m.docx', docx); a = S.shapeTable(t[0].rows);
  ok(t.length === 1 && a.headers.join('|') === 'Thickness (nm)|Transmission (%)' && a.data.length === 2 && a.data[1][1] === 40.5, 'docx: the table is read, runs joined, decimal comma understood');
  const ods = zip({'mimetype': 'application/vnd.oasis.opendocument.spreadsheet', 'content.xml': '<office:document-content><office:body><office:spreadsheet><table:table table:name="Tube"><table:table-row><table:table-cell office:value-type="string"><text:p>Tube pressure (mbar)</text:p></table:table-cell><table:table-cell office:value-type="string"><text:p>Share (%)</text:p></table:table-cell><table:table-cell table:number-columns-repeated="1000"/></table:table-row>' +
    '<table:table-row><table:table-cell office:value-type="float" office:value="1e-06"><text:p>0.000001</text:p></table:table-cell><table:table-cell office:value-type="float" office:value="100"><text:p>100</text:p></table:table-cell></table:table-row><table:table-row><table:table-cell office:value-type="float" office:value="1"><text:p>1</text:p></table:table-cell><table:table-cell office:value-type="float" office:value="9"><text:p>9</text:p></table:table-cell></table:table-row></table:table></office:spreadsheet></office:body></office:document-content>'});
  t = await S.readTables('t.ods', ods); a = S.shapeTable(t[0].rows);
  ok(t[0].name === 'Tube' && a.headers.length === 2 && a.data.length === 2 && a.data[0][0] === 1e-6 && a.data[1][1] === 9, 'ods: the sheet is read from the stored values; a thousand repeated empty cells do not become columns');
  const enc = s => new TextEncoder().encode(s);
  a = S.shapeTable((await S.readTables('iv.csv', enc('# sweep 12\nVoltage (V);Current (mA)\n-100;-0,012\n0;0,002\n50;"1,5"\n')))[0].rows);
  ok(a.headers.join('|') === 'Voltage (V)|Current (mA)' && a.data[0][1] === -0.012 && a.data[2][1] === 1.5, 'csv: semicolons with decimal commas (0,012 is not read as twelve)');
  a = S.shapeTable((await S.readTables('x.csv', enc('p,"I, plate"\n"1,200",3\n2400,6\n')))[0].rows);
  ok(a.headers[1] === 'I, plate' && a.data[0][0] === 1200 && a.data[1][1] === 6, 'csv: commas inside quotes, thousands separator');
  a = S.shapeTable(S.textTables('Pressure (Pa)   Density (cm^-3)\n50 1.2e9\n100 2.4e9\n')[0].rows);
  ok(a.headers.join('|') === 'Pressure (Pa)|Density (cm^-3)' && a.data[1][1] === 2.4e9, 'text: columns separated by spaces');
  a = S.shapeTable(S.textTables('V\tI\n1\t2\n3\t4')[0].rows);
  ok(a.headers.join('|') === 'V|I' && a.data.length === 2, 'text: tabs (a table copied out of Excel or a PDF)');
  a = S.shapeTable((await S.readTables('d.json', enc('[{"p_Pa":50,"n":1e15},{"p_Pa":100,"n":2e15}]')))[0].rows);
  ok(a.headers.join('|') === 'p_Pa|n' && a.data[1][1] === 2e15, 'json: an array of objects');
  a = S.shapeTable((await S.readTables('d.json', enc('{"V":[1,2,3],"I":[4,5,6]}')))[0].rows);
  ok(a.headers.join('|') === 'V|I' && a.data.length === 3 && a.data[2][1] === 6, 'json: an object of columns');
  const fails = async (name, bytes, word) => { try { await S.readTables(name, bytes); return false; } catch (e) { return e.message.includes(word); } };
  ok(await fails('old.xls', new Uint8Array([0xD0, 0xCF, 0x11, 0xE0, 1, 2, 3, 4]), '.xls'), 'old binary .xls is refused with what to do instead');
  ok(await fails('paper.pdf', enc('%PDF-1.7 ...'), 'PDF'), 'a PDF is refused with what to do instead');
  ok(S.shapeTable([['only words'], ['here']]).data.length === 0, 'a table with no numbers gives no data');

  console.log('check_sheets: numbers and headers');
  const num = [['1,234', 1234], ['0,012', 0.012], ['1,5', 1.5], ['1 234.5', 1234.5], ['3.2e-6', 3.2e-6], ['12 %', 12], ['5×10^3', 5000], ['−4', -4], ['1e-6', 1e-6], ['.5', 0.5]];
  ok(num.every(([s, v]) => near(S.toNumber(s), v)), 'toNumber: thousands, decimal comma, exponent forms, percent, minus sign');
  ok(['abc', '1.2.3', '', '12 mA', 'n/a'].every(s => Number.isNaN(S.toNumber(s))), 'toNumber: words and half-numbers are not numbers');
  const g = h => { const o = S.guessColumn(h); return o.kind + ':' + o.unit; };
  ok(g('Pressure (mTorr)') === 'p:mTorr' && g('Chamber pressure [Pa]') === 'p:Pa' && g('Tube pressure (mbar)') === 'ptube:mbar', 'guessColumn: pressures and their units');
  ok(g('Plate current [µA]') === 'current:µA' && g('Bias voltage (kV)') === 'V:kV' && g('Power at 308 nm (mW)') === 'uv:mW', 'guessColumn: current, voltage, light');
  ok(g('Cl2 share (%)') === 'cl2:%' && g('Thickness (nm)') === 'thick:nm' && g('Transmission (%)') === 'eta:%' && g('Uncertainty (µA)') === 'err:µA' && g('n_e (cm^-3)') === 'centre:cm⁻³', 'guessColumn: chlorine, thickness, transmission, uncertainty, density');

  console.log('check_sheets: the score');
  const m = [1, 2, 3, 4, 5];
  let s = S.score(m, m, null, 0.2);
  ok(s.rms === 0 && s.bias === 0 && s.r2 === 1 && near(s.scale, 1) && near(s.rank, 1) && s.verdict === 'agrees', 'model equal to data: no scatter, R² = 1, verdict agrees');
  s = S.score(m.map(v => 2 * v), m, null, 0.2);
  ok(near(s.scale, 2) && s.rmsScaled < 1e-12 && near(s.rms, 0.5) && near(s.bias, -0.5) && s.verdict === 'shape', 'data = 2 × model: factor 2 found, 50 % scatter, verdict "right shape, wrong size"');
  s = S.score([1, 2, 3, 4, 5], [1, 4, 9, 16, 25].map(v => v * 3), null, 0.2);
  ok(near(s.rank, 1) && s.rmsScaled > 0.2 && s.verdict === 'trend', 'data rising with a model that rises faster: verdict "same trend only"');
  s = S.score([1, 2, 3, 4, 5], [5, 4, 3, 2, 1], null, 0.2);
  ok(near(s.rank, -1) && s.verdict === 'no', 'model falling where the data rises: verdict "does not agree"');
  s = S.score([10, 20, 30], [11, 19, 31], [1, 1, 1], 0.01);
  ok(near(s.chi2, 1) && s.verdict === 'agrees', 'each gap equal to its error bar: χ² per point = 1, which agrees even with a 1 % tolerance');
  s = S.score([10, 20, 30], [15, 25, 35], [1, 1, 1], 0.01);
  ok(near(s.chi2, 25) && s.verdict !== 'agrees', 'each gap five error bars wide: χ² per point = 25, not agreement');
  s = S.score([10, 12, 8, 11], [10.5, 11.5, 8.5, 10.5], null, 0.2);
  ok(near(s.rms, Math.sqrt(1 / (100 + 144 + 64 + 121))) && near(s.r2, 1 - 1 / 8.75), 'scatter and R² match the hand calculation');
  ok(S.score([1, 2], [1, 2], null, 0.2).verdict === 'few' && S.score([], [], null, 0.2) === null, 'under three points gives no verdict; no points gives no score');
  console.log(bad ? `check_sheets: ${bad} FAILED` : 'check_sheets: all passed');
  process.exit(bad ? 1 : 0);
})();
