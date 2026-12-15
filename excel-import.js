// Excel import runs entirely in the browser. No workbook data is uploaded.
function excelIonColumns(row) {
  const h = row.map(v => String(v ?? '').trim().normalize('NFKC').toLowerCase());
  const seq = h.findIndex(v => /^(seq\.?|sequence|residue)$/.test(v));
  const n = h.indexOf('#1');
  const y = h.indexOf('#2');
  const ions = [];
  h.forEach((v, col) => {
    const m = v.match(/^([by])([1-6])?\+$/);
    if (m) ions.push({type: m[1], z: Number(m[2] || 1), col});
  });
  return seq >= 0 && n >= 0 && y >= 0 && ions.some(i => i.type === 'b') && ions.some(i => i.type === 'y') ? {seq, n, y, ions} : null;
}

function excelHeader(rows) {
  for (let i = 0; i < Math.min(rows.length, 50); i++) {
    const h = rows[i].map(key);
    if (excelIonColumns(rows[i])) return {row: i, type: 'ions'};
    if (h.some(v => ['sequence','annotatedsequence','peptidesequence','peptide'].includes(v))) return {row: i, type: 'psm'};
  }
  return null;
}

function excelTSV(rows) {
  return rows.map(row => row.map(v => '"' + String(v ?? '').replace(/"/g, '""') + '"').join('\t')).join('\n');
}

function parseExcelIons(rows, headerRow, filename, sheetName) {
  const c = excelIonColumns(rows[headerRow]);
  const data = rows.slice(headerRow + 1).filter(r => /^\d+$/.test(String(r[c.n] ?? '').trim()) && String(r[c.seq] ?? '').trim());
  data.sort((a,b) => Number(a[c.n]) - Number(b[c.n]));
  if (data.length < 2 || data.some((r,i) => Number(r[c.n]) !== i + 1)) throw Error('Ion table requires consecutive #1 positions starting at 1.');
  const residues = data.map(r => String(r[c.seq]).trim().match(/^([ACDEFGHIKLMNPQRSTVWYU])(?:[- ](.+)|\((.+)\))?$/i));
  if (residues.some(r => !r)) throw Error('Unrecognized residue or modification in Seq. column.');
  const seq = residues.map(r => r[1].toUpperCase()).join('');
  const mods = residues.flatMap((r,i) => r[2] || r[3] ? [(r[2] || r[3]) + ' [' + r[1].toUpperCase() + (i+1) + ']'] : []).join('; ');
  const ions = [];
  for (const r of data) for (const ion of c.ions) {
    const n = Number(r[ion.type === 'b' ? c.n : c.y]);
    const raw = String(r[ion.col] ?? '').trim(), mz = Number(raw);
    if (Number.isInteger(n) && n > 0 && n < seq.length && raw && Number.isFinite(mz) && mz > 0) ions.push({type:ion.type, n, z:ion.z, mz});
  }
  const p = parsePSMs(excelTSV([['PSM ID','Sequence','Spectrum File','Modifications'],[1,seq,filename,mods]]))[0];
  p.referenceIons = ions;
  p.fields = {'Source workbook': filename, 'Worksheet': sheetName, 'Data type': 'Theoretical ion table', 'Sequence': seq};
  return [p];
}

function excelPeakHeader(rows) {
  for (let i = 0; i < Math.min(rows.length, 50); i++) {
    const h = rows[i].map(key);
    const mz = h.findIndex(v => ['mz','masstocharge','masscharge'].includes(v));
    const intensity = h.findIndex(v => ['intensity','abundance','relativeintensity'].includes(v));
    if (mz >= 0 && intensity >= 0) return {row:i, type:'peaks', mz, intensity};
  }
  return null;
}

async function chooseExcelSheet(workbook, mode = 'psm') {
  const sheets = workbook.SheetNames.map(name => {
    const rows = XLSX.utils.sheet_to_json(workbook.Sheets[name], {header:1, raw:true, defval:'', blankrows:false});
    return {name, rows, header:mode === 'peaks' ? excelPeakHeader(rows) : excelHeader(rows)};
  });
  const supported = sheets.filter(s => s.header);
  if (!supported.length) throw Error(mode === 'peaks' ? 'No worksheet contains m/z and intensity headers in the first 50 rows.' : 'No worksheet contains a recognized PSM or b/y ion table header in the first 50 rows.');
  if (sheets.length === 1) return supported[0];
  return await new Promise(resolve => {
    const dlg = document.createElement('dialog');
    dlg.innerHTML = '<h2>Select worksheet</h2><p class="small">Choose a worksheet containing a supported table.</p><select aria-label="Worksheet"></select><p><button type="button" data-cancel>Cancel</button> <button type="button" class="primary" data-import>Import</button></p>';
    const select = dlg.querySelector('select');
    sheets.forEach((s,i) => { const o = document.createElement('option'); o.value = i; o.textContent = s.name + (s.header ? ' · ' + s.header.type : ' · unrecognized'); o.disabled = !s.header; select.appendChild(o); });
    select.value = String(sheets.indexOf(supported[0]));
    const finish = value => { dlg.close(); dlg.remove(); resolve(value); };
    dlg.querySelector('[data-cancel]').onclick = () => finish(null);
    dlg.querySelector('[data-import]').onclick = () => finish(sheets[Number(select.value)]);
    dlg.oncancel = e => { e.preventDefault(); finish(null); };
    document.body.appendChild(dlg); dlg.showModal();
  });
}

async function readPSMFile(file) {
  if (!/\.xlsx?$/i.test(file.name)) return parsePSMs(await file.text());
  if (typeof XLSX === 'undefined') throw Error('Excel reader could not be loaded. Reload the page and try again.');
  const wb = XLSX.read(await file.arrayBuffer(), {type:'array'});
  const sheet = await chooseExcelSheet(wb);
  if (!sheet) return null;
  const {rows, header, name} = sheet;
  if (header.type === 'ions') return parseExcelIons(rows, header.row, file.name, name);
  return parsePSMs(excelTSV(rows.slice(header.row)));
}

async function readSpectrumFile(file) {
  if (!/\.xlsx?$/i.test(file.name)) {
    const t = await file.text();
    return /BEGIN IONS/i.test(t) ? parseMGF(t, file.name) : parsePeakList(t, file.name);
  }
  if (typeof XLSX === 'undefined') throw Error('Excel reader could not be loaded. Reload the page and try again.');
  const wb = XLSX.read(await file.arrayBuffer(), {type:'array'});
  const sheet = await chooseExcelSheet(wb, 'peaks');
  if (!sheet) return [];
  const h = sheet.header;
  const lines = sheet.rows.slice(h.row + 1).filter(r => r[h.mz] !== '' && r[h.intensity] !== '').map(r => String(r[h.mz]) + '\t' + String(r[h.intensity]));
  return parsePeakList(lines.join('\n'), file.name);
}
