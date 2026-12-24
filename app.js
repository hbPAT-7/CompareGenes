'use strict';
const $ = id => document.getElementById(id);
const sides = ['reference','sample'];
const title = id => id==='reference' ? 'Reference' : 'Sample';
const pct = n => n===null ? '—' : (100*n).toFixed(2)+'%';
const esc = s => String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')
  .replaceAll('"','&quot;').replaceAll("'","&#39;");
const examples = {
  coding:['ATGGCTGAATGGCCAAACGTTTAA','ATGGCCGACTGACCAAACGTTTAA'],
  gap:['ATGGCTGAATGGCCAAACGTTTAA','ATGGCTCGAATGGCCAAACGTTTAA'],
  original:['ATGCGATCGATCGGCTAGCTAG','ATGCGGTCGATCGACTAGCTAG'],
  rna:['AUG GCU UAA','']
};
let changes=[], selectedImpact=0, filterKind='', columnMap=new Map();
let strand='coding';
const strandLabel=()=>strand==='coding'?'Coding DNA · 5′ → 3′':'Template DNA · 3′ → 5′';
const strandRule=()=>strand==='coding'
  ? 'Coding DNA matches the mRNA except that T becomes U.'
  : 'The template pairs with mRNA. A gives U, T gives A, C gives G and G gives C.';
let records=[], whole=null, active=null, frame=1, view='impact', timer;
let undoState=null;
let origins={}, inputLabels={}, pending, customProteins=['',''];
const getRecord = id => records.find(r=>r.id===id);
const standard = 'Standard code · Frame +';
let treeSet=null, treeView='pair', counts=null;

function toast(text) {
  clearTimeout(timer);
  $('toast').textContent=text;
  $('toast').hidden=false;
  timer=setTimeout(()=>{ $('toast').hidden=true; },2800);
}
function download(text,filename,type) {
  const file=new Blob([text],{type});
  const link=document.createElement('a');
  link.href=URL.createObjectURL(file);
  link.download=filename;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(()=>URL.revokeObjectURL(link.href),3000);
}
async function copy(source,button) {
  const value=source.value ?? source.textContent;
  if (!value) return;
  try {
    await navigator.clipboard.writeText(value);
    if (button.isConnected) {
      const original=button.dataset.label || button.textContent;
      button.dataset.label=original;
      button.textContent='Copied!';
      setTimeout(()=>button.textContent=original,2000);
    }
  } catch {
    source.focus();
    if (source.select) source.select();
    else window.getSelection().selectAllChildren(source);
    button.textContent='Selected · use Copy';
    setTimeout(()=>button.textContent=button.dataset.label || 'Copy',2600);
  }
}
// Sequence fields contain only validated letters, never raw headers or error messages.
function output(id,label,value,action='Copy',highlight=false) {
  const text = highlight ? value.replace(/U+/g,'<mark>$&</mark>') : value;
  return `<div class="output"><div class="row"><b>${label}</b>
    <button data-copy="${id}" data-label="${action}" aria-label="${action} · ${label}">${action}</button>
    </div><output tabindex="0" aria-label="${label}" id="${id}">${text}</output></div>`;
}
function table(head,body,cls='') {
  return `<div class="scroll"><table class="${cls}"><thead><tr>${head.map(h=>'<th scope="col">'+h+'</th>').join('')}</tr></thead><tbody>${body}</tbody></table></div>`;
}
const row = (...values) => '<tr>'+values.map(v=>'<td>'+v+'</td>').join('')+'</tr>';
const pair = render => `<div class="${records.length===2?'pair':''}">${records.map(render).join('')}</div>`;
const intro = (heading,desc) => `<h2>${heading}</h2><p>${desc}</p>`;

function readInput(id) {
  const field=$(id), raw=field.value, label=title(id);
  let dna='', name=inputLabels[id] || '', error='';
  const isRNA=/U/i.test(raw.replace(/^[ \t]*>.*$/gm,''));
  try {
    if (isRNA && strand==='template') throw Error('Template DNA uses T. For mRNA with U, choose Coding DNA above.');
    if (raw.trim().startsWith('>')) {
      const [record]=Bio.fasta(raw,1);
      dna=record.dna; name=record.name;
    } else dna=Bio.normalize(raw);
  } catch(e) { error=e.message; }
  field.setAttribute('aria-invalid', String(Boolean(error)));
  $(id+'Error').textContent=error;
  const recordInfo=name ? `<div class="small" style="overflow-wrap:anywhere">${esc(name)}</div>` : '';
  $(id+'Count').textContent=error?'Check input':(dna?(isRNA?'RNA':'DNA')+' · ':'')+dna.length+(dna.length===1?' base':' bases');
  const out=$(id+'Output');
  out.innerHTML=dna ? recordInfo+
    output(id+'RNA','mRNA · 5′ → 3′',Bio.rna(dna,strand),'Copy RNA',true)+
    (strand==='coding' ? output(id+'Reverse','Reverse complement · 5′ → 3′',Bio.reverseComplement(dna),'Copy DNA')
      : output(id+'Reverse','Paired coding DNA · 5′ → 3′',Bio.complement(dna),'Copy DNA')) : '';
  return dna ? {id,label,dna,name,isRNA,...Bio.analyzeSequence(dna,frame,strand)} : null;
}

// A clear can be undone only until the user starts work in any of the restored fields.
function discardUndo() {
  undoState=null;
  $('undoClear').hidden=true;
}

function update({keepPosition=false}={}) {
  clearTimeout(pending);pending=null;
  const previous=keepPosition?changes[selectedImpact]?.columns[0]:undefined;
  if (!keepPosition) Learn.reset();
  $('codingChoice').setAttribute('aria-pressed',String(strand==='coding'));
  $('templateChoice').setAttribute('aria-pressed',String(strand==='template'));
  $('strandRule').textContent=strandRule()+(strand==='coding'?' You can also enter mRNA here.':' Use A, C, G and T in both boxes.');
  if (undoState && sides.some(id=>$(id).value)) discardUndo();
  const exampleName=origins.reference?.example;
  $('examples').value=exampleName && exampleName===origins.sample?.example ?
    Object.keys(examples).find(key=>examples[key].every((seq,i)=>seq===$(sides[i]).value))||'' : '';
  frame=Number($('frame').value);
  records=sides.map(readInput).filter(Boolean);
  const two=records.length===2;
  whole=two ? Bio.align(records[0].dna,records[1].dna) : null;
  counts=whole?Bio.mutationCounts(whole):null;
  changes=whole?Bio.impacts(whole,frame,strand):[];
  selectedImpact=0; filterKind='';
  columnMap=new Map();
  changes.forEach((event,index)=>event.columns.forEach(k=>columnMap.set(k,index)));
  if (previous!==undefined) selectedImpact=columnMap.get(previous)??0;
  const positional=$('mode').querySelector('option[value="position"]');
  positional.disabled=two && records[0].dna.length!==records[1].dna.length;
  if (positional.disabled && $('mode').value==='position') $('mode').value='global';
  $('context').textContent=two?'Start grouping both sequences in threes at this base.':'Start grouping letters in threes at this base.';
  renderDashboard();
  renderStudy();
  if (keepPosition) highlightImpact(true);
}

function chooseStrand(value,fromLesson=false) {
  if (value===strand || !['coding','template'].includes(value)) return;
  strand=value;
  update({keepPosition:true});
  if (fromLesson) {
    const button=$('lesson').querySelector('[data-strand]');
    (button||$('lesson')).focus({preventScroll:true});
    $('lesson').scrollIntoView({block:'nearest'});
  }
}

function loadExample(key) {
  if(!examples[key]) return;
  inputLabels={}; treeView='pair'; strand='coding';
  const example={coding:'Coding changes',original:'Original DNA pair',gap:'Single insertion',rna:'mRNA translation'}[key];
  origins={reference:{example},sample:{example}};
  [$('reference').value,$('sample').value]=examples[key];
  $('frame').value='1'; $('mode').value='global';
  $('examples').value='';
  view=key==='rna'?'protein':'impact';
  update();
}

// Show real positions on each side of gaps. The same viewer works for proteins.
function drawMatrix(el,aln) {
  if (!aln?.length) {el.innerHTML='<p class="small">No positive-scoring local match. Try global alignment to see all positions.</p>';return;}
  const w=el.clientWidth;
  const cols=w>=800?24:w>=490?12:w>=365?9:w>=292?7:6;
  const rows=[];
  for(let start=0;start<aln.length;start+=cols) {
    const chunk=aln.columns.slice(start,start+cols);
    const positions=side=>chunk.map(c=>`<span class="pos ${c.a===c.b?'':'changed'}">${c[side]??'·'}</span>`).join('');
    const cells=key=>chunk.map((c,offset)=>{
      const cls=c.kind==='Match'?'':c.kind==='Substitution'?'diff':'gap';
      const selected=aln===whole?columnMap.get(start+offset):undefined;
      if (selected!==undefined) {
        const change=changes[selected], name=key==='a'?'Reference':'Sample';
        const description=`${name} ${c[key]} · ${change.kind} · Ref ${change.where}`;
        return `<button type="button" class="baseButton ${cls}" aria-label="${description}" title="${description}"
          data-column="${selected}" data-impact="${selected}">${c[key]}</button>`;
      }
      return `<b title="${c.kind} · Ref ${c.i??'–'} / Sample ${c.j??'–'}" class="${cls}">${c[key]}</b>`;
    }).join('');
    const line=(name,content)=>`<div class="block" style="grid-template-columns:${w<480?60:76}px repeat(${cols},minmax(0,1fr))"><span class="axis">${name}</span>${content}</div>`;
    rows.push(`<div class="chunk">${line('Position',positions('i'))}${line('Reference',cells('a'))}${line('Sample',cells('b'))}${aln.gaps || aln.startA!==aln.startB ? line('Position',positions('j')):''}</div>`);
  }
  el.innerHTML=rows.join('');
}
function metric(label,value,note,action) {
  const tag=action?'button':'div';
  return `<${tag} class="stat" ${action||''}><span>${label}${action?' <i aria-hidden="true">↘</i>':''}</span>
    <strong>${value}</strong><small>${note}</small></${tag}>`;
}
function summaryTable() {
  const measures=[
    ['DNA length','strands',r=>r.dna.length+' nt'],
    ['GC content','strands',r=>pct(r.stats.gc)],
    ['Complete ORFs','orf',r=>r.regions.length],
    ['Protein length','protein',r=>r.translated.protein.length+' aa']
  ];
  return `<table class="overviewTable"><thead><tr><th>Sequence</th>${records.map(r=>'<th>'+r.label+'</th>').join('')}</tr></thead>
   <tbody>${measures.map(([name,key,show])=>`<tr><th scope="row"><button data-module="${key}">${name} <span aria-hidden="true">↘</span></button></th>${records.map(r=>'<td>'+show(r)+'</td>').join('')}</tr>`).join('')}</tbody></table>`;
}
function renderOverview() {
  const local=active?.mode==='local';
  const within=local?'Local':active?.mode==='position'?'Ungapped':'Global';
  const run=active?.length;
  const scope=active ? within+' alignment' : 'Add a second sequence';
  const gaps=counts ? counts.insertions+counts.deletions : 0;
  const mutations=counts ? `${counts.substitutions} substitution${counts.substitutions===1?'':'s'} · ${gaps} indel${gaps===1?'':'s'}`:'Full pair required';
  $('metrics').innerHTML=[
    metric('DNA similarity',run?pct(active.identity):'—',run?within+' identity':active?'No local match':scope,'data-jump="dashboard"'),
    metric('Mutation events',counts?.total??'—',(active && active.mode!=='global'?'Global · ':'')+mutations,'data-module="impact"'),
    metric('Differing columns',run?active.differences:'—',run?'Of '+active.length+' aligned columns':scope,'data-jump="dashboard"'),
    metric('Alignment score',active?.score??'—',scope,'data-jump="dashboard"')
  ].join('');
  $('overviewSummary').innerHTML=records.length ? summaryTable()+
    `<p class="small">${strandLabel()}. Protein length uses frame +${frame} and excludes stop. ORFs span all six frames.</p>` :
    '<p>Enter DNA or mRNA to see length, GC content, open reading frames and protein length.</p>';
  renderPreview();
}
function renderPreview() {
  $('reportBtn').disabled=!records.length && !treeSet;
  const custom=treeSet && (treeView==='dataset' || !whole);
  const data=overviewTree()?.tree;
  $('treeSource').hidden=!(whole && treeSet);
  $('treeSource').value=custom?'dataset':'pair';
  $('treePreview').innerHTML=data?
    `<div class="miniTree">${treeGraphic(data,true)}</div><p class="small">${custom
      ? 'Separate FASTA dataset · '+treeSet.data.length+' records · UPGMA'
      : 'Full pair · '+pct(data.distances[0][1])+' distance · UPGMA'}. Exploratory only.</p>` :
    '<p class="small">Add a second sequence or open Phylogeny to import a FASTA set.</p>';
}
function jump(id) {
  const target=$(id);
  target.scrollIntoView({block:'start'});
}
$('treeSource').onchange=e=>{treeView=e.target.value;renderPreview();};

function renderDashboard() {
  const mode=Learn.active?'global':$('mode').value;
  active=whole ? (mode==='global'?whole:Bio.align(records[0].dna,records[1].dna,mode)) : null;
  $('mode').hidden=!active;
  $('csv').hidden=!active?.length;
  $('dashTitle').textContent=active?'DNA alignment':records.length?'Single sequence':'Get started';
  const map=$('alignment');
  renderOverview();
  Learn.render();
  if (!active) {
    map.innerHTML='<p class="small">'+(records.length?
      'Add a second valid sequence to compare. You can explore the current sequence below.':
      'Enter DNA or mRNA, import FASTA, or choose an example to start.')+'</p>';
    return;
  }
  const loc=mode==='local' && active.length ? `Local region · Reference ${Bio.range(active.startA,active.endA)} · Sample ${Bio.range(active.startB,active.endB)}. Outside bases are excluded from identity.` : '';
  map.innerHTML=`<div class="matrix" id="dnaMap" aria-label="DNA alignment by position" tabindex="0"></div>
    <div class="row legend learnOnly"><span><i class="swatch"></i>Different letter${active.gaps?'<i class="swatch gap"></i>Added or missing letter':''}</span>
      <span>${changes.length?'Selected letters are underlined':'No changes'}</span></div>
    <div class="row legend advancedOnly"><span>${active.matches} matches · ${active.gaps} gap columns · Score ${active.score}</span>
    <span><i class="swatch"></i>Substitution <i class="swatch gap"></i>Insertion / deletion</span></div>
    <p class="small advancedOnly">${loc} ${mode==='global' && changes.length?'Select a highlighted base to inspect its effect.':'Similarity includes gaps.'}</p>`;
  drawMatrix($('dnaMap'),active);
  highlightImpact();
}
function exportAlignment() {
  if(!active?.length) return;
  const rows=['Column,Reference position,Reference,Sample position,Sample,Result'];
  active.columns.forEach((c,k)=>rows.push([k+1,c.i??'',c.a,c.j??'',c.b,c.kind].join(',')));
  download(rows.join('\r\n')+'\r\n','genecompare-'+active.mode+'.csv','text/csv');
}
const tieNote='Several alignments share the best score. Gap placement, event counts and predicted consequences may differ.';
const consequenceNote='Predicted coding consequences alone do not establish a change in protein function.';
function tag(kind) {
  const style={Missense:'missense',Nonsense:'nonsense','Stop lost':'lost',Insertion:'indel',Deletion:'indel',Unclassified:'unknown'};
  return `<span class="badge ${style[kind]||''}">${kind}</span>`;
}
function visibleImpacts() {
  return changes.map((e,index)=>({e,index})).filter(({e})=>!filterKind || e.kind===filterKind);
}
function impactDetail(e) {
  if (!e.codons) return `<div class="impactDetail simple">
    <div><span class="small">Reference · ${e.where}</span><strong class="mono">${e.change}</strong><small>${e.detail==='—'?'Codon comparison unavailable':e.detail}</small></div>
    <div>${tag(e.kind)}<p>${e.effect}</p></div></div>`;
  const side=e.codons.map((c,index)=>{
    const letters=value=>Array.from(value,(b,i)=>c.dna[i]===e.codons[1-index].dna[i]?b:'<mark>'+b+'</mark>').join('');
    return `<div class="triplet">
      <small>${index?'Sample':'Reference'} · Codon ${c.number}</small>
      <div><span>${strand==='coding'?'Coding':'Template'}</span><code>${letters(c.dna)}</code></div>
      <div><span>mRNA</span><code>${letters(c.rna)}</code></div>
      <strong>${c.name}</strong>
    </div>`;
  });
  return `<div class="impactDetail">${side[0]}<span class="arrow" aria-hidden="true">→</span>${side[1]}
    <div class="outcome">${tag(e.kind)}<p>${e.effect}</p></div></div>`;
}
function impactsPanel() {
  let html=`<div class="row"><h2>Mutation Impact Explorer</h2>${changes.length?
    `<select id="kindFilter" aria-label="Filter mutation types"><option value="">All changes (${changes.length})</option>
      ${[...new Set(changes.map(e=>e.kind))].map(kind=>`<option ${filterKind===kind?'selected':''} value="${kind}">${kind} (${changes.filter(e=>e.kind===kind).length})</option>`).join('')}</select>`:''}</div>
      <p>${strandLabel()} · mRNA 5′ → 3′ · Full global alignment · Frame +${frame}. Changes in a single codon are interpreted together.</p>`;
  if (!whole) return html+'<p>Add a reference and sample to classify differences. Choose Proteins &amp; codons to translate a single sequence.</p>';
  if (!changes.length) return html+'<div class="box">The normalized sequences match at every position.</div>';
  const filtered=visibleImpacts();
  const current=filtered.findIndex(item=>item.index===selectedImpact);
  const event=changes[selectedImpact];
  if (whole.tied) html+='<div class="tieNote">'+tieNote+'</div>';
  const prev=filtered[current-1], next=filtered[current+1];
  const nav=(item,name)=>`<button class="outline" ${item?'data-impact="'+item.index+'"':'disabled'}>${name}</button>`;
  html+=`<div class="row stepper">
    <b>Reference · ${event.where} ${event.codons?' · '+event.amino:''}</b>
    <div class="tools">${nav(prev,'← Prev')}<span class="small">${current+1} of ${filtered.length}</span>${nav(next,'Next →')}</div>
    </div><div aria-live="polite">${impactDetail(event)}</div>
    <div class="row caution"><span>${consequenceNote}</span>
    <button class="outline" data-impact="${selectedImpact}" data-locate>Show in global alignment ↑</button></div>`;
  const rows=filtered.map(({e,index})=>
    `<tr class="${index===selectedImpact?'picked':''}"><td><button class="posButton" data-impact="${index}" aria-pressed="${index===selectedImpact}">${e.where}</button></td>
      <td><span class="mono">${e.change}</span></td>
      <td><span class="mono">${e.detail}</span><small>${e.amino||''}</small></td>
      <td>${tag(e.kind)}</td><td>${e.effect}</td></tr>`).join('');
  html+=table(['Position','DNA change','Codon & amino acid','Classification','Interpretation'],rows,'impact');
  html+=`<div class="row"><p class="small">Gap placement can be ambiguous. Positions are 1-based.</p>
    <button class="outline" data-module="protein">Compare translated proteins →</button></div>`;
  return html;
}

function highlightImpact(locate=false) {
  const map=$('dnaMap');
  if (!map || active!==whole) return;
  const selected=Learn.active||view==='impact'?selectedImpact:-1;
  let first=null;
  map.querySelectorAll('[data-column]').forEach(cell=>{
    const hit=Number(cell.dataset.column)===selected;
    cell.classList.toggle('selectedBase',hit);
    cell.setAttribute('aria-pressed',String(hit));
    if (hit && !first) first=cell;
  });
  if (first && locate) {
    const rect=first.getBoundingClientRect(), bounds=map.getBoundingClientRect();
    if(rect.top<bounds.top+20||rect.bottom>bounds.bottom-30) {
      map.scrollTop+=rect.top-bounds.top-map.clientHeight/2;
    }
  }
}
function focusChange(index,locate=false,fromMap=false) {
  if (!changes[index]) return;
  selectedImpact=index;
  if (changes[index].kind!==filterKind) filterKind='';
  if (locate && active!==whole) { $('mode').value='global';renderDashboard(); }
  view='impact';
  renderStudy();
  highlightImpact(true);
  if (Learn.active) {
    Learn.render();
    if (fromMap) {
      $('lesson').focus({preventScroll:true});
      $('lesson').scrollIntoView({block:'nearest'});
    }
    return;
  }
  if (locate) jump('dashboard');
  else if (fromMap) {
    const pos=$('dashboard').getBoundingClientRect().bottom;
    window.scrollBy({top:pos-Math.min(330,window.innerHeight*0.36)});
  }
}

function strandsPanel() {
  return intro('DNA & RNA',strandLabel()+'. '+strandRule()+' The counts describe the letters in the input. GC content is the percentage of G and C bases.')+
    pair(r=>`<section><h3>${r.label} · ${pct(r.stats.gc)} GC</h3>
      <div>${Array.from(Bio.bases,b=>{
        const n=r.stats.counts[b],f=n/r.dna.length;
        return `<div class="bar"><b>${b}</b><div class="track"><i style="width:${f*100}%"></i></div><span>${n}</span><span>${pct(f)}</span></div>`;
      }).join('')}</div>
      ${output(r.id+'DNA','Coding DNA · 5′ → 3′',r.coding)}
      ${output(r.id+'Comp','Template DNA · Complement 3′ → 5′',Bio.complement(r.coding))}
      ${output(r.id+'MRNA','mRNA · 5′ → 3′',Bio.rna(r.coding),'Copy RNA',true)}
      ${output(r.id+'RC','Reverse complement of coding DNA · 5′ → 3′',Bio.reverseComplement(r.coding))}</section>`);
}

function proteinPanel() {
  const description=strandLabel()+' · '+standard+frame+'. Each group of three RNA letters (a codon) tells the cell which amino acid to add or when to stop. The single letter below each codon stands for its amino acid. This preview reads from your chosen base even without a start signal. Stop adds no amino acid.';
  let html=intro('Protein translation',description);
  html+=pair(r=>{
    const t=r.translated;
    const products=t.codons.map(c=>Bio.names[c.aa]).join(' – ');
    const extra=t.stop ? 'Stop at base '+t.stop+'. '+t.remaining+' downstream bases excluded.'
      : 'No stop. '+t.remaining+' trailing bases outside complete codons.';
    return `<section><h3>${r.label} · ${t.protein.length} amino acids</h3>
      <div class="chips">${t.codons.map(c=>`<span class="chip ${c.aa==='*'?'stop':''}" title="Base ${c.start} · ${Bio.names[c.aa]}"><b>${Bio.rna(c.triplet)}</b>${c.aa==='*'?'Stop':c.aa}</span>`).join('')}</div>
      <div class="box product">${products||'No complete codon in this frame.'}</div>
      ${t.protein?output(r.id+'Protein','Amino acid sequence',t.protein,'Copy protein'):''}
      <p class="small">${extra}</p></section>`;
  });
  if (records.length===2) html+='<div id="proteins"></div>';
  if (records.length) {
    const used=[...new Set(records.flatMap(r=>Object.keys(r.translated.usage)))].sort();
    const usage=used.map(codon=>row(Bio.rna(codon),Bio.names[Bio.code[codon]],...records.map(r=>{
      const n=r.translated.usage[codon]||0;
      return n+' · '+(r.translated.codons.length?pct(n/r.translated.codons.length):'—');
    }))).join('');
    html+='<details open><summary>Codon usage</summary><p>Counts and percentages include the first stop codon. Only observed codons are listed.</p>'+
      (usage?table(['mRNA','Meaning',...records.map(r=>r.label)],usage):'No complete codons.')+'</details>';
  }
  html+=`<details id="manual"><summary>Compare your own protein sequences</summary>
    <p>Use the 20 standard one-letter amino acid codes, up to 2,000 residues per field. Omit stop symbols and gaps.</p>
    <div class="pair">${['Reference','Sample'].map((s,i)=>`<div><label for="custom${i}">${s} protein</label>
    <textarea id="custom${i}" spellcheck="false" rows="2">${esc(customProteins[i])}</textarea></div>`).join('')}</div>
    <div id="customResult"></div></details>`;
  return html;
}

function showProteins(el,a,b) {
  if(!a || !b) {el.innerHTML='<p>Two nonempty protein sequences are required for a protein alignment.</p>';return;}
  const result=Bio.align(a,b);
  el.innerHTML=`<div class="dark"><h3>Protein alignment · ${pct(result.identity)} identity</h3>
    <div class="matrix" tabindex="0"></div><p class="small">${result.matches} exact matches · ${result.differences} differing columns · Global alignment with the same scoring as DNA.</p></div>`;
  drawMatrix(el.querySelector('.matrix'),result);
}
function customComparison() {
  const values=customProteins.map(s=>s.replace(/\s/g,'').toUpperCase());
  if (values.some(s=>s.length>Bio.MAX || /[^ACDEFGHIKLMNPQRSTVWY]/.test(s))) {
    $('customResult').innerHTML='<p class="error">Check the amino acid alphabet and length.</p>';
    return;
  }
  showProteins($('customResult'),...values);
}
function orfPanel() {
  return intro('Open reading frames',(strand==='template'?'Positive frames use the coding strand paired with your template. ':'')+'An open reading frame (ORF) is a possible place to make a protein. We look for ATG followed by a stop in the same groups of three. We check three starting offsets on both strands. Positions include the stop and count backward on the opposite strand. A match alone cannot prove a cell makes this protein.')+
    records.map(r=>{
      const found=r.regions;
      const rows=found.map((o,i)=>row(o.frame,o.from+' → '+o.to,o.stop,o.length,
        `<button class="outline" data-orf="${r.id}" data-index="${i}">View</button>`)).join('');
      return `<h3>${r.label} · ${found.length} complete ORF${found.length===1?'':'s'}</h3>`+
        (rows?table(['Frame','Start → End','Stop','Amino acids','Inspect'],rows):'<p>No complete ATG-to-stop region found.</p>');
    }).join('');
}
function showORF(button) {
  const r=getRecord(button.dataset.orf), o=r.regions[Number(button.dataset.index)];
  $('orfTitle').textContent=r.label+' · Frame '+o.frame;
  $('orfDetail').innerHTML=`<p>Bases ${o.from} → ${o.to} · ${o.length} amino acids</p>`+
    output('orfDNA','Coding DNA · 5′ → 3′',o.sequence)+
    output('orfProtein','Protein',Bio.translate(o.sequence).protein);
  $('orfDialog').showModal();
}
function renderStudy() {
  if (Learn.active) return;
  document.querySelectorAll('#modules button').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.module===view)));
  highlightImpact();
  $('study').hidden=view==='tree';
  $('phylogeny').hidden=view!=='tree';
  if (view==='tree') return;
  if (!records.length && view!=='protein') {
    const headings={impact:'Mutation Impact Explorer',strands:'DNA & RNA',orf:'Open reading frames'};
    $('study').innerHTML=intro(headings[view],'Add a valid sequence above or choose a built-in example.');
    return;
  }
  const panels={impact:impactsPanel,strands:strandsPanel,protein:proteinPanel,orf:orfPanel};
  $('study').innerHTML=panels[view]();
  if (view==='impact' && changes.length) {
    $('kindFilter').onchange=e=>{
      filterKind=e.target.value;
      focusChange(visibleImpacts()[0].index);
      $('kindFilter').focus({preventScroll:true});
    };
  }
  if (view==='protein') {
    if ($('proteins')) showProteins($('proteins'),...records.map(r=>r.translated.protein));
    $('manual').addEventListener('toggle',()=>{ if ($('manual').open) customComparison(); });
    for(const i of [0,1]) $('custom'+i).oninput=e=>{
      discardUndo();
      customProteins[i]=e.target.value;
      customComparison();
    };
  }
}
function selectPanel(key) {
  view=key;renderStudy();
  jump('modules');
}

function treeGraphic(tree,mini=false) {
  const step=mini?33:34;
  const height=tree.root.members.length*step+(mini?18:32);
  const width=mini?352:750;
  let y=mini?-8:0,lines='',labels='';
  function draw(n,depth) {
    const span=mini?166:365;
    const x=tree.root.height?14+span*(1-n.height/tree.root.height):14+depth*(span/(tree.root.members.length-1));
    if (!n.left) {
      y+=step;
      const max=mini?15:28;
      const name=n.name.length>max?n.name.slice(0,max-1)+'…':n.name;
      labels+=`<circle cx="${x}" cy="${y}" r="4" fill="#06785c"/>
      <text x="${x+12}" y="${y+5}" font-size="14" fill="#133f3d">${n.members[0]+1}. ${esc(name)}</text>`;
      return {x,y};
    }
    const a=draw(n.left,depth+1),b=draw(n.right,depth+1);
    lines+=`<path d="M ${a.x} ${a.y} H ${x} V ${b.y} H ${b.x}"/>`;
    return {x,y:(a.y+b.y)/2};
  }
  draw(tree.root,0);
  return `<svg role="img" aria-label="UPGMA tree of input records" viewBox="0 0 ${width} ${height}"><g stroke="#397f75" stroke-width="2" fill="none">${lines}</g>${labels}</svg>`;
}
// A failed read leaves the previous text available for editing, never for
// automatic reuse. Track the two editors independently so one cannot unlock the other.
const uploadTargets={
  fastaText:{action:'importConfirm',error:'importError'},
  family:{action:'buildTree',error:'treeError'}
};
function setUploadStatus(id,message='') {
  const target=uploadTargets[id];
  target.read=null;
  $(target.action).disabled=Boolean(message);
  $(target.error).textContent=message;
}
function resetTree() {
  treeSet=null; treeView='pair'; renderPreview();
  $('treeResult').replaceChildren();
  setUploadStatus('family');
}
function buildTree() {
  // Examples and imports set the editor programmatically, without an input event.
  if ($('family').value) discardUndo();
  resetTree();
  try {
    const data=Bio.fasta($('family').value,12,1000);
    const t=Bio.tree(data);
    treeSet={data,tree:t}; treeView='dataset';renderPreview();
    const matrix=table(['Record',...data.map((r,i)=>i+1)],data.map((r,i)=>row(
      (i+1)+'. '+esc(r.name), ...t.distances[i].map(p=>pct(p)))).join(''));
    $('treeResult').innerHTML=`<div class="row"><h3>UPGMA tree</h3><button id="saveTree" class="outline">Download Newick</button></div>
      <div class="scroll">${treeGraphic(t)}</div>
      <p>${t.root.height?'Shorter paths indicate smaller distances.':'All sequences are identical. Branch spacing is illustrative.'}
      Clusters use average pairwise differences, including gaps. UPGMA assumes equal evolutionary rates. This exploratory tree cannot establish ancestry.</p>
      <h3>Pairwise distance</h3>${matrix}`;
    $('saveTree').onclick=()=>download(t.newick+'\n','genecompare.nwk','text/plain');
  } catch(e) { $('treeError').textContent=e.message; }
}
$('family').oninput=()=>{discardUndo(); resetTree();};
$('fastaText').oninput=()=>{discardUndo(); setUploadStatus('fastaText');};
$('buildTree').onclick=()=>{if (!$('buildTree').disabled) buildTree();};
$('treeExample').onclick=()=>{
  $('family').value='>Birch\nATGGCTGAACTGTAA\n>Cedar\nATGGCCGAACTGTAA\n>Elm\nATGTTTGCCATGTAA\n>Oak\nATGTTTGCAATGTAA';
  buildTree();
};
$('usePair').onclick=()=>{
  if (records.length!==2){$('treeError').textContent='Enter two sequences above first.';return;}
  $('family').value=records.map(r=>'>'+(r.name||r.label)+'\n'+r.dna).join('\n');
  buildTree();
};

// FASTA files never leave the browser.
async function loadFile(input,id) {
  const file=input.files[0];
  if (!file) return; // Cancelling the picker leaves the editor alone.
  input.value='';
  if (id==='family') resetTree();
  const retry=$(id).value
    ? 'The previous text is still here. Edit it or choose another file.'
    : 'Choose another file or paste FASTA text.';
  if (file.size>1000000) {
    setUploadStatus(id,'File exceeds the 1 MB limit. '+retry);
    return;
  }

  setUploadStatus(id,'Reading file…');
  const target=uploadTargets[id];
  const read=Symbol();
  target.read=read;
  let value;
  try {
    value=await file.text();
  } catch {
    if (target.read===read) setUploadStatus(id,'Could not read this file. '+retry);
    return;
  }
  // An edit, Clear, or a newer file selection supersedes the pending read.
  if (target.read!==read) return;
  discardUndo();
  $(id).value=value;
  setUploadStatus(id);
  if (id==='family') buildTree();
}
$('file').onchange=e=>loadFile(e.target,'fastaText');
$('treeFileButton').onclick=()=>$('treeFile').click();
$('treeFile').onchange=e=>loadFile(e.target,'family');
$('importConfirm').onclick=()=>{
  if ($('importConfirm').disabled) return;
  try {
    const raw=$('fastaText').value;
    const data=Bio.fasta(raw,12,Bio.MAX,true);
    const target=$('importTarget').value;
    if (target==='tree' || data.length>2) {
      if (data.length<2 || data.some(r=>r.dna.length>1000)) throw Error('Phylogeny needs 2–12 records of up to 1,000 bases each.');
      $('family').value=raw;
      $('importer').close();
      selectPanel('tree'); buildTree();
      $('phylogeny').scrollIntoView({block:'start'});
    } else {
      if (strand==='template' && data.some(r=>r.input.includes('U'))) throw Error('Choose Coding DNA to import mRNA containing U.');
      const targets=target==='sample'?['sample','reference']:sides;
      data.forEach((r,i)=>{
        $(targets[i]).value=r.input;
        inputLabels[targets[i]]=r.name; delete origins[targets[i]]; treeView='pair';
      });
      $('importer').close();
      if (view==='tree') view='impact';
      update(); toast('Imported '+data.length+' FASTA record'+(data.length===1?'':'s'));
    }
    $('fastaText').value='';
    $('importError').textContent='';
  } catch(e) { $('importError').textContent=e.message; }
};

let lookup=null;
$('fetcher').onclose=()=>lookup?.abort();
$('ncbiForm').oninput=()=>{
  lookup?.abort();
  $('fetchLink').hidden=true;
  $('fetchStatus').textContent='';
};
$('ncbiForm').onsubmit=async event=>{
  event.preventDefault();
  if (lookup) return;
  const status=$('fetchStatus'), link=$('fetchLink');
  status.className='error';
  link.hidden=true;
  const controller=new AbortController();
  const timeout=setTimeout(()=>controller.abort(),15000);
  try {
    const start=Number($('start').value), end=Number($('end').value);
    const url=Bio.fetchURL($('accession').value,start,end);
    const target=$('fetchTarget').value;
    link.href=url;
    lookup=controller;
    $('fetchBtn').disabled=true;
    status.className=''; status.textContent='Getting the FASTA record…';
    const response=await fetch(url,{signal:controller.signal,credentials:'omit',referrerPolicy:'no-referrer'});
    if (!response.ok) throw Error('NCBI returned HTTP '+response.status+'. Check the accession and range.');
    const raw=await response.text();
    if (!raw.trimStart().startsWith('>')) throw Error('No FASTA returned. Check the accession and range.');
    const [record]=Bio.fasta(raw,1);
    if (record.dna.length>end-start+1) throw Error('The response exceeds the requested range.');
    if (controller.signal.aborted || !$('fetcher').open) return;
    const reversed=strand==='template';
    $(target).value=reversed?Array.from(record.dna).reverse().join(''):record.dna;
    inputLabels[target]=record.name; treeView='pair';
    const accession=record.name.split(/[:\s]/)[0];
    origins[target]={accession,reversed,start,end:start+record.dna.length-1,date:new Date().toISOString().slice(0,10)};
    if(view==='tree') view='impact';
    $('fetcher').close();update();
    toast('Loaded '+record.dna.length+' bases from NCBI');
  } catch(e) {
    status.className='error';
    status.textContent=e.name==='TypeError'||e.name==='AbortError'?
      'The request did not complete. Open the FASTA link and paste the record into Import FASTA.':e.message;
    link.hidden=!lookup;
  } finally {
    clearTimeout(timeout);
    lookup=null;
    $('fetchBtn').disabled=false;
  }
};
function blastPreview() {
  const seq=getRecord($('blastTarget').value)?.coding||'';
  $('query').value=seq;
  $('blastSubmit').disabled=$('backupCopy').disabled=!seq;
}
$('blastTarget').onchange=blastPreview;
$('backupCopy').onclick=()=>copy($('query'),$('backupCopy'));
// Keep citations attached to retrieved records only while their contents are unchanged.
function provenance(r) {
  const ref=origins[r.id];
  if (!ref) return r.name ? 'FASTA · '+esc(r.name) : 'Entered locally';
  if (ref.example) return 'Synthetic example · '+esc(ref.example);
  const href='https://www.ncbi.nlm.nih.gov/nuccore/'+encodeURIComponent(ref.accession);
  return `<a href="${href}" target="_blank" rel="noopener noreferrer">NCBI · ${esc(ref.accession)} ↗</a> · bases ${ref.start}–${ref.end} · retrieved ${ref.date}${ref.reversed?' · displayed in reverse order':''}`;
}
function references() {
  return `<ul class="sources">${records.map(r=>`<li><b>${r.label}</b> · ${provenance(r)}</li>`).join('')}
    <li><a target="_blank" rel="noopener noreferrer" href="https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG1">NCBI · Standard genetic code (table 1)</a></li>
    <li><a target="_blank" rel="noopener noreferrer" href="https://pubmed.ncbi.nlm.nih.gov/5420325/">Needleman &amp; Wunsch (1970)</a> · global alignment</li>
    <li><a target="_blank" rel="noopener noreferrer" href="https://pubmed.ncbi.nlm.nih.gov/7265238/">Smith &amp; Waterman (1981)</a> · local alignment</li></ul>
    <p class="small">Codon labels are calculated locally from the selected reading frame. They are not database annotations.</p>`;
}
function overviewTree() {
  if (treeSet && (treeView==='dataset'||!whole)) return {tree:treeSet.tree, records:treeSet.data, label:'Separate FASTA dataset · '+treeSet.data.length+' records'};
  if (whole) return {tree:Bio.pairTree(whole), label:'Current pair · '+pct(1-whole.identity)+' distance'};
  return null;
}
function reportAlignment(aln) {
  if(!aln.length) return '<p>No positive-scoring region.</p>';
  let html='';
  for(let i=0;i<aln.length;i+=48) {
    const slice=aln.columns.slice(i,i+48);
    const line=key=>slice.map(c=>c.kind==='Match'?c[key]:'<mark>'+c[key]+'</mark>').join('');
    html+=`<pre>Ref  ${line('a')}\nTest ${line('b')}</pre>`;
  }
  return html;
}
function makeReport() {
  const method={global:'Global · Needleman–Wunsch',local:'Local · Smith–Waterman',position:'Position by position'};
  // Learn has no visible tree. Keep the Advanced selection intact for later.
  const dataset=Learn.active ? null : overviewTree();
  const warnings=sides.map(id=>{
    const error=$(id+'Error').textContent;
    return error ? '<p><b>'+title(id)+' excluded.</b> '+esc(error)+'</p>' : '';
  }).join('');
  const rows=records.map(r=>row(r.label,r.dna.length,pct(r.stats.gc),r.regions.length,r.translated.protein.length,r.translated.stop??'None')).join('');
  let body=`<header>GeneCompare · ${new Date().toISOString().slice(0,10)} UTC</header>
    <h1>Sequence analysis report</h1>
    ${warnings}
    <p>${strandLabel()} · Frame +${frame} · Standard code · First stop ends translation.</p>
    <p>${strandRule()} Positive ORF frames use coding DNA from 5′ to 3′.</p>
    ${rows?table(['Sequence','Length (nt)','GC','ORFs','Protein (aa)','Stop base'],rows):''}`;
  if (whole) {
    const window=active.length ? 'Reference '+Bio.range(active.startA,active.endA)+' · Sample '+Bio.range(active.startB,active.endB) : 'No aligned interval';
    body+=`<h2>DNA comparison</h2><p>${method[active.mode]} · ${window}</p>
      <p><b>${pct(active.identity)} similarity</b> · ${active.matches} matches · ${active.length} columns · ${active.differences} differing columns · Score ${active.score}</p>
      <p>Scoring uses +2 for a match, −1 for a mismatch and −2 per gap column. Identity includes gaps. Ties prefer diagonal, then a gap in the sample, then a gap in the reference.</p>
      ${reportAlignment(active)}
      <h2>Mutation Impact Explorer</h2>
      <p><b>${counts.total} inferred events</b> · ${counts.substitutions} substitutions · ${counts.insertions} insertions · ${counts.deletions} deletions</p>
      <p>Counts use the full global alignment, one event per substituted base or contiguous gap run. This table groups substitutions by reference codon and includes all categories.</p>
      ${whole.tied?'<p>'+tieNote+'</p>':''}<p><b>${consequenceNote}</b></p>
      ${active.mode!=='global'?'<h3>Global alignment used for classification</h3>'+reportAlignment(whole):''}
      ${changes.length?table(['Ref. base','DNA','Codon / length','Amino acid','Type','Interpretation'],changes.map(e=>
        row(e.where,e.change,e.detail,e.amino||'—',e.kind,e.effect)).join('')):'<p>No differences.</p>'}`;
  }
  for (const r of records) {
    const t=r.translated;
    body+=`<h2>${r.label} sequence</h2><p>${provenance(r)}</p>
      <p>${Object.entries(r.stats.counts).map(([b,n])=>b+' '+n).join(' · ')}</p>
      <h3>${strandLabel()}</h3><code>${r.dna}</code>
      ${strand==='template'?' <h3>Paired coding DNA · 5′ → 3′</h3><code>'+r.coding+'</code>':''}
      <h3>mRNA · 5′ → 3′</h3><code>${Bio.rna(r.coding)}</code>
      <h3>Protein</h3><code>${t.protein||'No translated residues'}</code>
      <h3>Complete ORFs</h3>${r.regions.length?table(['Frame','First base','Last base','Stop','Length (aa)'],
        r.regions.map(o=>row(o.frame,o.from,o.to,o.stop,o.length)).join('')):'<p>None found.</p>'}`;
  }
  if(dataset) {
    body+=`<h2>Exploratory UPGMA tree</h2><p>${dataset.label}. Distance is one minus full alignment identity. This tree does not establish ancestry.</p>${treeGraphic(dataset.tree)}`;
    if (dataset.records?.some(record=>record.name.length>28)) {
      body+='<h3>Full tree labels</h3><ol>'+dataset.records.map(record=>
        '<li>'+esc(record.name)+'</li>').join('')+'</ol>';
    }
  }
  body+='<h2>Sources &amp; methods</h2>'+references();
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="referrer" content="no-referrer">
    <meta name="viewport" content="width=device-width,initial-scale=1"><title>GeneCompare report</title>
    <style>body{margin:auto;padding:32px 5%;max-width:960px;color:#173435;font:15px/1.5 system-ui,sans-serif;overflow-wrap:anywhere}
    header,h2,a{color:#076450}header{border-bottom:2px solid;padding-bottom:12px}h2{border-top:1px solid #cbded9;padding-top:14px}
    table{width:100%;border-collapse:collapse;font-size:13px;text-align:left}tr,pre,svg{break-inside:avoid}thead{background:#e5f2eb}
    th,td{border-bottom:1px solid #cbded9;padding:7px;vertical-align:top}code,pre{font:14px/1.6 monospace}pre{overflow:auto;padding:9px;background:#f1f6f3}
    svg{max-width:750px;width:100%}mark{background:#ffcca3;font-weight:bold}h1,h2,h3{break-after:avoid}
    @media print{body{padding:0;font-size:11pt}table{font-size:9pt}pre{font-size:10pt}mark{text-decoration:underline}}
    @media screen and (max-width:650px){.scroll{overflow:auto}table{min-width:550px}}</style></head><body>${body}</body></html>`;
}
$('saveReport').onclick=()=>{
  const date=new Date().toISOString().slice(0,10);
  download(makeReport(),'GeneCompare-'+date+'.html','text/html;charset=utf-8');
  $('reportDialog').close();
};


function openDialog(id) {
  if(pending) {clearTimeout(pending);pending=null;update();}
  if(id==='glossary') return Learn.showWords();
  if(id==='importer') $('importStrand').textContent='Current input setting · '+strandLabel()+'. Check the order of the letters in your file.';
  if(id==='fetcher') $('fetchStrand').textContent=strand==='template'
    ? 'Template DNA selected. We will reverse the order of the retrieved letters to show the record from 3′ to 5′.'
    : 'Coding DNA selected. We will keep the record in its original 5′ to 3′ order.';
  if(id==='sources') $('sourceList').innerHTML=references();
  if(id==='blast') {
    update();
    if (!records.length) {toast('Enter a valid sequence before opening BLAST.');return;}
    $('blastTarget').innerHTML=records.map(r=>`<option value="${r.id}">${r.label} · ${r.dna.length} nt</option>`).join('');
    blastPreview();
  }
  if(id==='fetcher') {$('fetchStatus').textContent=''; $('fetchLink').hidden=true;}
  $(id).showModal();
}
document.addEventListener('click',event=>{
  const button=event.target.closest('button');
  if (!button) return;
  const data=button.dataset;
  if (data.strand) return chooseStrand(data.strand,data.lesson!==undefined);
  if (data.impact!==undefined) {
    const name=button.textContent;
    focusChange(Number(data.impact),data.locate!==undefined,data.column!==undefined || data.explain!==undefined);
    if (['Next →','← Prev'].includes(name)) {
      const nav=Array.from(document.querySelectorAll('.stepper button'));
      const target=nav.find(b=>b.textContent===name&&!b.disabled)||nav.find(b=>!b.disabled);
      target?.focus({preventScroll:true});
    }
    return;
  }
  if (data.dialog) openDialog(data.dialog);
  if (data.close!==undefined) button.closest('dialog').close();
  if (data.jump) jump(data.jump);
  if (data.module) selectPanel(data.module);
  if (data.copy) copy($(data.copy),button);
  if (data.orf) showORF(button);
});
for(const id of sides) {
  $(id).oninput=()=>{
    delete inputLabels[id]; delete origins[id]; treeView='pair';
    // For longer entries, coalesce keystrokes before allocating a new alignment.
    clearTimeout(pending);
    if($('reference').value.length*$('sample').value.length>250000){
      $(id+'Output').replaceChildren();
      $('csv').hidden=true; $('reportBtn').disabled=true; $('learnReport').disabled=true;
      pending=setTimeout(update,100);
    } else update();
  };
}
$('examples').onchange=e=>loadExample(e.target.value);
$('clear').onclick=()=>{
  if (sides.some(id=>$(id).value) || $('family').value || $('fastaText').value || customProteins.some(Boolean)) {
    undoState={values:sides.map(id=>$(id).value),origins,inputLabels,treeSet,treeView,view,customProteins,strand,
      blocked:Object.keys(uploadTargets).filter(id=>$(id).value && $(uploadTargets[id].action).disabled),
      family:$('family').value,raw:$('fastaText').value,frame:$('frame').value,mode:$('mode').value};
    $('undoClear').hidden=false;
  }
  inputLabels={}; origins={}; treeView='pair';
  customProteins=['','']; $('family').value=''; $('fastaText').value=''; resetTree();
  if ($('importConfirm').disabled) setUploadStatus('fastaText');
  for (const id of sides) $(id).value='';
  view='impact';update();$('reference').focus();
};
$('undoClear').onclick=()=>{
  if(!undoState) return;
  const saved=undoState;
  discardUndo();
  sides.forEach((id,i)=>$(id).value=saved.values[i]);
  origins=saved.origins;inputLabels=saved.inputLabels;customProteins=saved.customProteins;
  $('family').value=saved.family; $('fastaText').value=saved.raw;
  if(saved.treeSet) buildTree();
  for (const id of saved.blocked) setUploadStatus(id,'Draft restored. Edit the text or choose another file.');
  treeView=saved.treeView;view=saved.view;strand=saved.strand;
  $('frame').value=saved.frame;$('mode').value=saved.mode;
  update();$('reference').focus();
};
$('frame').onchange=update;
$('mode').onchange=renderDashboard;
$('csv').onclick=exportAlignment;
$('analyze').onclick=()=>{
  if (pending) update();
  const invalid=sides.find(id=>$(id+'Error').textContent);
  if (invalid) { $(invalid).focus();return; }
  if (!records.length) { $('reference').focus();return; }
  $('results').focus({preventScroll:true});
  $('results').scrollIntoView({block:'start'});
};
let resizeTimer;
window.addEventListener('resize',()=>{
  clearTimeout(resizeTimer);
  resizeTimer=setTimeout(()=>{
    if(active && $('dnaMap')) {drawMatrix($('dnaMap'),active);highlightImpact();}
    if(!Learn.active && view==='protein'){
      if ($('proteins')) showProteins($('proteins'),...records.map(r=>r.translated.protein));
      if ($('manual')?.open) customComparison();
    }
  },100);
});
function startDashboard() {
  Learn.init();
  loadExample('coding');
}
