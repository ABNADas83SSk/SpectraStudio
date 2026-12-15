// Local-only proteomics readers. XML, SQLite and compressed data stay in the browser.
const ssUnimod = {1:42.010564684,2:-0.984015583,4:57.021463735,7:0.984015583,21:79.96633089,35:15.99491462,28:-17.0265491,27:-18.010564684,121:114.04292747,737:229.162932,2016:304.207146};
function ssNodes(el, name) { return Array.from(el?.getElementsByTagNameNS('*',name) || []); }
function ssChild(el, name) { return Array.from(el?.children || el?.childNodes || []).find(n=>n.nodeType===1 && n.localName===name); }
function ssText(el, name) { return ssChild(el,name)?.textContent?.trim() || ''; }
function ssXML(text) {
  const doc = new DOMParser().parseFromString(text,'application/xml');
  if (ssNodes(doc,'parsererror').length || !doc.documentElement) throw Error('Invalid XML file.');
  return doc;
}
function ssCV(el) { return ssNodes(el,'cvParam'); }
function ssHas(cvs, acc) { return cvs.some(c=>c.getAttribute('accession')===acc); }
function ssVal(cvs, acc) { return cvs.find(c=>c.getAttribute('accession')===acc)?.getAttribute('value') || ''; }
function ssScan(id) {
  const s=String(id||'');
  return s.match(/(?:^|\s)scan=(\d+)/i)?.[1] || s.match(/^(\d+)$/)?.[1] || s.match(/(?:^|\s)spectrum=(\d+)/i)?.[1] || '';
}
function ssFile(uri) {
  let s=String(uri||'').replace(/^file:\/*/i,'').replace(/\\/g,'/');
  try { s=decodeURIComponent(s); } catch (_) {}
  return s.split('/').pop();
}
function ssMod(pos, mass, name) {
  return {pos:Number(pos),mass:Number(mass),name:name || 'Mass shift'};
}
function ssPSM({id,seq,scan='',file='',charge=0,mz=0,protein='',mods=[],unknown=[],fields={}}) {
  return {id:String(id),row:Number(id)||1,seq,raw:seq,mod:mods.map(m=>m.name+' @ '+m.pos).join('; '),
    ptm:{mods,unknown},scan:String(scan||''),file,charge:Number(charge)||0,mz:Number(mz)||0,protein,rt:'',fields};
}
function ssMzIdent(doc, filename) {
  const peptides=new Map(), proteins=new Map(), evidence=new Map(), files=new Map();
  for(const e of ssNodes(doc,'DBSequence')) proteins.set(e.getAttribute('id'),e.getAttribute('accession')||'');
  for(const e of ssNodes(doc,'PeptideEvidence')) evidence.set(e.getAttribute('id'),{protein:proteins.get(e.getAttribute('dBSequence_ref'))||'',decoy:e.getAttribute('isDecoy')==='true'});
  for(const e of ssNodes(doc,'SpectraData')) files.set(e.getAttribute('id'),ssFile(e.getAttribute('location')));
  for(const e of ssNodes(doc,'Peptide')) {
    const seq=ssText(e,'PeptideSequence'), mods=[], unknown=[];
    for(const m of ssNodes(e,'Modification')) {
      const cv=ssCV(m)[0], mass=m.getAttribute('monoisotopicMassDelta'), acc=cv?.getAttribute('accession')||'';
      const u=Number(acc.match(/^UNIMOD:(\d+)$/i)?.[1]), value=mass!==''?Number(mass):ssUnimod[u];
      const pos=Number(m.getAttribute('location'));
      if(Number.isFinite(value)&&Number.isInteger(pos)&&pos>=0&&pos<=seq.length+1) mods.push(ssMod(pos,value,cv?.getAttribute('name')||acc));
      else unknown.push(acc||'Unlocalized modification');
    }
    peptides.set(e.getAttribute('id'),{seq,mods,unknown});
  }
  const out=[];
  for(const r of ssNodes(doc,'SpectrumIdentificationResult')) {
    const sid=r.getAttribute('spectrumID')||'', file=files.get(r.getAttribute('spectraData_ref'))||'';
    for(const item of ssNodes(r,'SpectrumIdentificationItem')) {
      const p=peptides.get(item.getAttribute('peptide_ref')); if(!p?.seq) continue;
      const ev=ssNodes(item,'PeptideEvidenceRef').map(x=>evidence.get(x.getAttribute('peptideEvidence_ref'))).filter(Boolean);
      const fields={'Source file':filename,'Spectrum ID':sid,'Rank':item.getAttribute('rank'),'Decoy':ev.length?String(ev.every(x=>x.decoy)):'Unknown'};
      for(const cv of ssCV(item)) fields[cv.getAttribute('name')||cv.getAttribute('accession')]=cv.getAttribute('value');
      const result=ssPSM({id:out.length+1,...p,scan:ssScan(sid),file,charge:item.getAttribute('chargeState'),mz:item.getAttribute('experimentalMassToCharge'),protein:[...new Set(ev.map(x=>x.protein).filter(Boolean))].join('; '),fields});
      result.spectrumID=sid; out.push(result);
    }
  }
  if(!out.length) throw Error('No peptide identifications found in mzIdentML.');
  return out;
}
function ssTabMods(value, seq) {
  const mods=[],unknown=[];
  if(!value||/^(0|null|nan)$/i.test(value)) return {mods,unknown};
  for(const part of value.split(',')) {
    const m=part.trim().match(/^(\d+)(?:\[[^\]]*\])?-(UNIMOD:(\d+)|CHEMMOD:([+-]?[\d.]+))$/i);
    if(!m) {unknown.push(part);continue;}
    const pos=Number(m[1]), mass=m[3]?ssUnimod[Number(m[3])]:Number(m[4]);
    if(Number.isFinite(mass)&&pos<=seq.length+1) mods.push(ssMod(pos,mass,m[2])); else unknown.push(m[2]);
  }
  return {mods,unknown};
}
function ssMzTab(text, filename) {
  let header=null; const runs={}, out=[];
  for(const line of text.replace(/^\uFEFF/,'').split(/\r?\n/)) {
    const cells=line.split('\t'), kind=cells[0];
    if(kind==='MTD') { const m=cells[1]?.match(/^ms_run\[(\d+)\]-location$/); if(m) runs[m[1]]=ssFile(cells[2]); }
    if(kind==='PSH') header=cells.slice(1);
    if(kind!=='PSM'||!header) continue;
    const f=Object.fromEntries(header.map((h,i)=>[h,cells[i+1]||'']));
    const seq=f.sequence||''; if(!/^[A-Z]+$/.test(seq)) continue;
    const ref=(f.spectra_ref||'').match(/ms_run\[(\d+)\]:(.*)/), mod=ssTabMods(f.modifications,seq);
    const p=ssPSM({id:out.length+1,seq,scan:ssScan(ref?.[2]),file:runs[ref?.[1]]||'',charge:f.charge,mz:f.exp_mass_to_charge,protein:f.accession||'',...mod,fields:f});
    p.spectrumID=ref?.[2]||''; out.push(p);
  }
  if(!out.length) throw Error('No proteomics PSM rows found in mzTab (PSH/PSM required).');
  return out;
}
function ssBase64(s) { const b=atob(String(s||'').replace(/\s/g,'')); return Uint8Array.from(b,c=>c.charCodeAt(0)); }
async function ssInflate(bytes, format) {
  if(typeof DecompressionStream==='undefined') throw Error('This browser lacks compressed data support. Use a current browser.');
  const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream(format));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}
async function ssBinaryArray(el) {
  const cv=ssCV(el);
  if(ssHas(cv,'MS:1002312')||ssHas(cv,'MS:1002313')||ssHas(cv,'MS:1002314')||ssHas(cv,'MS:1002746')||ssHas(cv,'MS:1002747')||ssHas(cv,'MS:1002748'))
    throw Error('MS-Numpress encoding is not supported. Export mzML with zlib or no compression.');
  let bytes=ssBase64(ssText(el,'binary'));
  if(ssHas(cv,'MS:1000574')) bytes=await ssInflate(bytes,'deflate');
  const bits=ssHas(cv,'MS:1000523')?64:ssHas(cv,'MS:1000521')?32:0;
  if(!bits) throw Error('Unsupported mzML binary precision.');
  if(bytes.byteLength%(bits/8)) throw Error('Invalid mzML binary array length.');
  const view=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength), a=[];
  for(let i=0;i<bytes.length;i+=bits/8) a.push(bits===64?view.getFloat64(i,true):view.getFloat32(i,true));
  return a;
}
function ssMzML(doc, filename) {
  const out=[];
  for(const s of ssNodes(doc,'spectrum')) {
    const cv=ssCV(s);
    if(Number(ssVal(cv,'MS:1000511'))!==2) continue;
    const id=s.getAttribute('id')||'', scan=ssScan(id);
    const arrays=ssNodes(s,'binaryDataArray');
    const mz=arrays.find(a=>ssHas(ssCV(a),'MS:1000514')), intensity=arrays.find(a=>ssHas(ssCV(a),'MS:1000515'));
    if(!mz||!intensity) continue;
    out.push({name:filename,file:filename,scan,spectrumID:id,title:id,charge:Number(ssVal(cv,'MS:1000041'))||0,precursor:Number(ssVal(cv,'MS:1000744'))||0,peaks:[],meta:{},loadPeaks:async()=>{
      const [x,y]=await Promise.all([ssBinaryArray(mz),ssBinaryArray(intensity)]);
      if(x.length!==y.length) throw Error('m/z and intensity arrays differ in length.');
      return x.map((v,i)=>({mz:v,int:y[i]})).filter(p=>Number.isFinite(p.mz)&&p.mz>0&&Number.isFinite(p.int)&&p.int>=0).sort((a,b)=>a.mz-b.mz);
    }});
  }
  if(!out.length) throw Error('No supported MS2 spectra found in mzML.');
  return out;
}
let ssIDIndex=new Map();
function ssIndexIDs() {
  ssIDIndex=new Map();
  spectra.forEach((s,i)=>{if(s.spectrumID) {if(!ssIDIndex.has(s.spectrumID)) ssIDIndex.set(s.spectrumID,[]); ssIDIndex.get(s.spectrumID).push(i);}});
}
function ssFindID(p) {
  const matches=(ssIDIndex.get(p.spectrumID)||[]).filter(i=>!p.file||basename(spectra[i].file)===basename(p.file));
  return matches.length===1?{index:matches[0],reason:'Spectrum ID + file'}:null;
}
// PD stores some spectra as ZIP archives containing MassSpectrum XML.
async function ssPDZip(bytes) {
  const b=bytes instanceof Uint8Array?bytes:new Uint8Array(bytes), v=new DataView(b.buffer,b.byteOffset,b.byteLength);
  let end=-1;
  for(let i=b.length-22;i>=Math.max(0,b.length-65557);i--) if(v.getUint32(i,true)===0x06054b50){end=i;break;}
  if(end<0) throw Error('Unsupported PD spectrum encoding (expected ZIP/XML).');
  let p=v.getUint32(end+16,true);
  if(p+46>b.length||v.getUint32(p,true)!==0x02014b50) throw Error('Invalid PD spectrum ZIP.');
  const method=v.getUint16(p+10,true), size=v.getUint32(p+20,true), uncompressed=v.getUint32(p+24,true), local=v.getUint32(p+42,true);
  if(uncompressed>64*1024*1024||local+30>b.length) throw Error('PD spectrum exceeds the supported size.');
  const start=local+30+v.getUint16(local+26,true)+v.getUint16(local+28,true);
  if(start+size>b.length) throw Error('Truncated PD spectrum ZIP.');
  const compressed=b.slice(start,start+size), raw=method===0?compressed:method===8?await ssInflate(compressed,'deflate-raw'):null;
  if(!raw) throw Error('Unsupported ZIP compression.');
  const doc=ssXML(new TextDecoder().decode(raw));
  const peaks=ssNodes(doc,'PeakCentroids').flatMap(e=>ssNodes(e,'Peak')).map(p=>({mz:Number(p.getAttribute('X')),int:Number(p.getAttribute('Y'))})).filter(p=>p.mz>0&&p.int>=0);
  if(!peaks.length) throw Error('No centroid peaks in this PD spectrum.');
  return peaks.sort((a,b)=>a.mz-b.mz);
}

let ssNativeDB=null, ssSqlPromise=null;
async function ssSQLite() {
  if(!ssSqlPromise) ssSqlPromise=(async()=>{
    if(typeof initSqlJs==='undefined') {
      const response=await fetch('vendor/sql-asm.gz.b64');
      if(!response.ok) throw Error('SQLite reader could not be loaded.');
      const source=new TextDecoder().decode(await ssInflate(ssBase64(await response.text()),'gzip'));
      const script=document.createElement('script'); script.textContent=source; document.head.appendChild(script);
    }
    return await initSqlJs();
  })();
  return ssSqlPromise;
}
function ssQuery(db,sql,params=[]) {
  const st=db.prepare(sql), rows=[];
  try { st.bind(params); while(st.step()) rows.push(st.getAsObject()); } finally { st.free(); }
  return rows;
}
function ssPDMods(s,seq) {
  const mods=[],unknown=[];
  if(!s) return {mods,unknown};
  for(const part of String(s).split(';')) {
    const m=part.trim().match(/^(N-Term|C-Term|[A-Z]\d+)\((.+)\)$/i);
    if(!m) { const parsed=parsePTM(part,seq); mods.push(...parsed.mods); unknown.push(...parsed.unknown); continue; }
    const site=m[1], name=m[2], pos=/^N-Term$/i.test(site)?0:/^C-Term$/i.test(site)?seq.length+1:Number(site.slice(1));
    const aliases={'tmt6plex':737,'tmt10plex':737,'tmtpro':2016,'carbamidomethyl':4,'oxidation':35,'phospho':21,'acetyl':1,'deamidated':7,'glylygly':121};
    const u=aliases[name.toLowerCase()], mass=ssUnimod[u];
    if(Number.isFinite(mass)&&pos>=0&&pos<=seq.length+1) mods.push(ssMod(pos,mass,name)); else unknown.push(part.trim());
  }
  return {mods,unknown};
}
async function ssNativeFile(file) {
  const SQL=await ssSQLite(), bytes=new Uint8Array(await file.arrayBuffer());
  if(new TextDecoder().decode(bytes.slice(0,16))!=='SQLite format 3\0') throw Error('This PD file is not a supported SQLite database.');
  const db=new SQL.Database(bytes);
  try {
    const tables=new Set(ssQuery(db,"SELECT name FROM sqlite_master WHERE type='table'").map(r=>r.name));
    const out=[];
    if(tables.has('TargetPsms')) {
      const links=new Map();
      if(tables.has('TargetPsmsMSnSpectrumInfo')&&tables.has('MSnSpectrumInfo')) {
        for(const r of ssQuery(db,`SELECT l.TargetPsmsWorkflowID AS pw,l.TargetPsmsPeptideID AS pi,s.WorkflowID AS sw,s.SpectrumID AS si,s.SpectrumFileID AS fi,s.SpectrumFileName AS fn,s.FirstScan AS scan
          FROM TargetPsmsMSnSpectrumInfo l JOIN MSnSpectrumInfo s ON s.WorkflowID=l.MSnSpectrumInfoWorkflowID AND s.SpectrumID=l.MSnSpectrumInfoSpectrumID WHERE s.MSOrder=2`)) {
          const k=r.pw+':'+r.pi; if(!links.has(k)) links.set(k,[]); links.get(k).push(r);
        }
      }
      const massTable=tables.has('MassSpectrumItems');
      for(const r of ssQuery(db,'SELECT * FROM TargetPsms')) {
        const seq=String(r.Sequence||'').toUpperCase(); if(!/^[A-Z]+$/.test(seq)) continue;
        const ls=links.get(r.WorkflowID+':'+r.PeptideID)||[], l=ls.length===1?ls[0]:null;
        const p=ssPSM({id:out.length+1,seq,scan:r.FirstScan||l?.scan,file:ssFile(l?.fn||''),charge:r.Charge,mz:r.MassOverCharge,protein:r.MasterProteinAccessions||r.ParentProteinAccessions||'',...ssPDMods(r.Modifications,seq),
          fields:{'Source file':file.name,'PD peptide ID':r.PeptideID,'Workflow ID':r.WorkflowID,'Modifications':r.Modifications||'','Rank':r.Rank,'Percolator q-value':r.PercolatorqValue,'XCorr':r.XCorr}});
        if(l&&massTable) p.nativeSpectrum=async()=>{
          const a=ssQuery(db,'SELECT Spectrum FROM MassSpectrumItems WHERE WorkflowID=? AND ID=? AND FileID=? LIMIT 1',[l.sw,l.si,l.fi]);
          return a[0]?.Spectrum ? await ssPDZip(a[0].Spectrum) : [];
        };
        out.push(p);
      }
    } else if(tables.has('Peptides')&&tables.has('SpectrumHeaders')&&tables.has('MassPeaks')&&tables.has('FileInfos')) {
      for(const suffix of ['', '_decoy']) {
        const pt='Peptides'+suffix; if(!tables.has(pt)) continue;
        const modMap=new Map(), protMap=new Map();
        const mt='PeptidesAminoAcidModifications'+suffix, tt='PeptidesTerminalModifications'+suffix, ptbl='PeptidesProteins'+suffix;
        if(tables.has('AminoAcidModifications')&&tables.has(mt)) for(const m of ssQuery(db,`SELECT m.ProcessingNodeNumber AS node,m.PeptideID AS id,m.Position AS pos,a.DeltaMass AS mass,a.ModificationName AS name FROM ${mt} m JOIN AminoAcidModifications a ON a.AminoAcidModificationID=m.AminoAcidModificationID`)) {
          const k=m.node+':'+m.id; if(!modMap.has(k)) modMap.set(k,[]); modMap.get(k).push(ssMod(m.pos+1,m.mass,m.name));
        }
        if(tables.has('AminoAcidModifications')&&tables.has(tt)) for(const m of ssQuery(db,`SELECT m.ProcessingNodeNumber AS node,m.PeptideID AS id,a.PositionType AS pos,a.DeltaMass AS mass,a.ModificationName AS name FROM ${tt} m JOIN AminoAcidModifications a ON a.AminoAcidModificationID=m.TerminalModificationID`)) {
          const k=m.node+':'+m.id; if(!modMap.has(k)) modMap.set(k,[]); modMap.get(k).push({terminal:m.pos,mass:m.mass,name:m.name});
        }
        if(tables.has(ptbl)&&tables.has('ProteinAnnotations')) for(const p of ssQuery(db,`SELECT p.ProcessingNodeNumber AS node,p.PeptideID AS id,a.Description AS description FROM ${ptbl} p JOIN ProteinAnnotations a ON a.ProteinID=p.ProteinID`)) {
          const k=p.node+':'+p.id; if(!protMap.has(k)) protMap.set(k,[]); protMap.get(k).push(p.description);
        }
        const rows=ssQuery(db,`SELECT p.*,h.FirstScan AS scan,h.Charge AS charge,h.UniqueSpectrumID AS uid,m.Mass AS mz,f.FileName AS file FROM ${pt} p JOIN SpectrumHeaders h ON h.SpectrumID=p.SpectrumID JOIN MassPeaks m ON m.MassPeakID=h.MassPeakID JOIN FileInfos f ON f.FileID=m.FileID`);
        for(const r of rows) {
          const seq=String(r.Sequence||'').toUpperCase(); if(!/^[A-Z]+$/.test(seq)) continue;
          const k=r.ProcessingNodeNumber+':'+r.PeptideID;
          const mods=(modMap.get(k)||[]).map(m=>m.terminal?ssMod([1,3].includes(m.terminal)?0:seq.length+1,m.mass,m.name):m);
          const p=ssPSM({id:out.length+1,seq,scan:r.scan,file:ssFile(r.file),charge:r.charge,mz:r.mz,protein:(protMap.get(k)||[]).join('; '),mods,fields:{'Source file':file.name,'PD peptide ID':r.PeptideID,'Decoy':String(!!suffix),'Rank':r.SearchEngineRank}});
          if(tables.has('Spectra')&&r.uid) p.nativeSpectrum=async()=>{
            const a=ssQuery(db,'SELECT Spectrum FROM Spectra WHERE UniqueSpectrumID=? LIMIT 1',[r.uid]);
            return a[0]?.Spectrum ? await ssPDZip(a[0].Spectrum) : [];
          };
          out.push(p);
        }
      }
    } else throw Error('Unrecognized PD SQLite schema. Export PSMs from Proteome Discoverer.');
    if(!out.length) throw Error('No PSM sequences found in this PD database.');
    if(ssNativeDB) ssNativeDB.close(); ssNativeDB=db;
    return out;
  } catch(e) { db.close(); throw e; }
}
async function readExtendedPSMFile(file) {
  if(/\.(pdresult|msf)$/i.test(file.name)) return await ssNativeFile(file);
  if(/\.mzid(entml)?$/i.test(file.name)) return ssMzIdent(ssXML(await file.text()),file.name);
  if(/\.mztab$/i.test(file.name)) return ssMzTab(await file.text(),file.name);
  return await readPSMFile(file);
}
async function readExtendedSpectrumFile(file) {
  if(/\.mzml$/i.test(file.name)) return ssMzML(ssXML(await file.text()),file.name);
  return await readSpectrumFile(file);
}
// Decode only the selected spectrum and cache it for subsequent navigation.
async function ssEnsureSpectrum(i) {
  const p=psms[i]; if(!p) return;
  const link=findSpectrum(p,i), s=link.index>=0?spectra[link.index]:null;
  if(!p.nativeSpectrum && !s?.loadPeaks) return;
  if(p.nativeIndex!==undefined) { manualLinks.set(i,p.nativeIndex); return; }
  if(p.loadingSpectrum || s?.loadingSpectrum) return;
  const target=p.nativeSpectrum?p:s; target.loadingSpectrum=true;
  try {
    const peaks=await (p.nativeSpectrum?p.nativeSpectrum():s.loadPeaks());
    if(psms[i]!==p) return;
    if(!peaks.length) { if(current===i) msg('No embedded centroid peaks. Load an MGF or mzML file.'); return; }
    if(p.nativeSpectrum) {
      spectra.push({name:p.file||'PD',file:p.file,scan:p.scan,title:'PD spectrum '+p.scan,charge:p.charge,precursor:p.mz,peaks,meta:{}});
      p.nativeIndex=spectra.length-1; manualLinks.set(i,p.nativeIndex); indexSpectra(); updateSpecSelect();
    } else { s.peaks=peaks; s.loadPeaks=null; }
    if(current===i) {updateList(); render();}
  } catch(e) { if(current===i) msg(e.message); }
  finally { target.loadingSpectrum=false; }
}
