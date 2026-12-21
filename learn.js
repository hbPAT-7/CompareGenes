/* Guided view. Both views use the same validated sequences and alignment. */
'use strict';
const Learn = (() => {
  let guided=true, codonIndex=0;
  const dictionary=[
    ['Alignment','Two sequences lined up so you can compare their letters. A dash marks a gap where one sequence has extra letters.'],
    ['Amino acid','One building block of a protein. Alanine and tryptophan are examples. “aa” counts amino acids.'],
    ['Base','One letter in a sequence. DNA uses A (adenine), C (cytosine), G (guanine) and T (thymine). RNA uses U (uracil) in place of T.'],
    ['Coding DNA','Read the coding strand from 5′ to 3′. It matches the mRNA except that DNA uses T where RNA uses U. For example, coding GCT gives GCU.'],
    ['Codon','A group of three mRNA letters that tells a cell to add an amino acid or to stop. For example, GCU means alanine.'],
    ['Complement','The matching letters on the other DNA strand. A pairs with T, and C pairs with G. Reverse the order to read the other strand in its own 5′ to 3′ direction.'],
    ['DNA','The molecule that stores genetic information. A sequence is the order of its letters. Its two strands run in opposite directions. The 5′ and 3′ labels tell you which end is which.'],
    ['FASTA','A text format for sequences. A name beginning with > goes on one line and the letters go underneath.'],
    ['Frameshift','Adding or losing letters can change where the groups of three fall. This happens in coding DNA when the number of letters added or lost is not a multiple of three.'],
    ['GC content','The percentage of letters that are G or C. In ATGC, two out of four letters are G or C, so the GC content is 50%.'],
    ['Gene','A stretch of DNA with instructions for making a functional RNA. For a protein-coding gene, the RNA message gives instructions for building a protein.'],
    ['Insertion and deletion','An insertion adds letters to a sequence. A deletion removes them. Both are sometimes called indels.'],
    ['Missense mutation','A change that gives a different amino acid at that spot in a protein.'],
    ['mRNA','Messenger RNA carries the instructions for making a protein. For example, the coding DNA letters ATG become AUG in mRNA.'],
    ['Mutation','A change in a DNA sequence. Here we can spot differences from a reference, but the comparison alone cannot tell us how they arose.'],
    ['Nonsense mutation','A change that turns an instruction for an amino acid into a stop signal. This can make the protein shorter.'],
    ['Nucleotide','One unit of DNA or RNA. We use its base to name it. The abbreviation “nt” counts these units.'],
    ['Open reading frame (ORF)','Here, a stretch of DNA from ATG to a stop in the same grouping of three. It is a possible protein-coding region. Finding one alone does not prove a cell uses it.'],
    ['Phylogenetic tree','A branching diagram used to explore how sequences might be related. Here, UPGMA groups sequences by their average distance. Similarity alone cannot prove ancestry.'],
    ['Protein','A chain of amino acids that folds into a shape. Proteins do jobs in cells, such as helping chemical reactions happen.'],
    ['Reading frame','Where you start grouping letters in threes. With ATGCCA, frame +1 starts with ATG. Frame +2 starts one letter later, with TGC.'],
    ['Reference and sample','The reference is the sequence you start with. The sample is the sequence you compare against it.'],
    ['Similarity','The percentage of matching columns in an alignment. A gap counts as a difference. A higher alignment score rewards more matches and fewer gaps or mismatches.'],
    ['Start and stop codons','AUG is a common start signal and codes for methionine. UAA, UAG and UGA tell the cell to stop. Stop signals add no amino acid.'],
    ['Substitution','One letter in the DNA is replaced by another, such as T changing to C.'],
    ['Synonymous mutation','A change in a codon that keeps the same amino acid. GCU and GCC both mean alanine.'],
    ['Template DNA','A cell reads this strand from 3′ to 5′ and makes mRNA from 5′ to 3′. A pairs with U, T with A, C with G and G with C. Template GCT gives CGA.'],
    ['Transcription','A cell builds RNA by pairing letters with a DNA template. Coding DNA 5′-GCT-3′ and template DNA 3′-CGA-5′ are the two sides of the same DNA segment. Both describe mRNA 5′-GCU-3′.'],
    ['Translation','A cell reads mRNA in groups of three and joins amino acids into a protein. The app starts at the chosen base and stops at the first stop signal.']
  ];
  function lookup(term='') {
    const query=term.trim().toLowerCase();
    const items=dictionary.filter(pair=>pair.join(' ').toLowerCase().includes(query));
    const exact=items.findIndex(([name])=>name.toLowerCase()===query);
    if (exact>0) items.unshift(...items.splice(exact,1));
    $('termCount').textContent=items.length ? '' : 'No match yet. Try part of the word, like “codon”.';
    $('terms').innerHTML=items.map(([name,meaning])=>`<dt>${esc(name)}</dt><dd>${esc(meaning)}</dd>`).join('');
    $('terms').scrollTop=0;
  }
  function showWords(term='') {
    $('termSearch').value=term;
    lookup(term);
    $('glossary').showModal();
    $('termSearch').focus();
    $('termSearch').select();
  }
  const word=(name,term=name)=>`<button class="term" data-word="${term}">${name}</button>`;
  function setLevel(learn,destination) {
    if (pending) update();
    guided=learn;
    document.body.dataset.level=learn?'learn':'advanced';
    $('learnView').setAttribute('aria-pressed',String(learn));
    $('fullView').setAttribute('aria-pressed',String(!learn));
    if (destination && destination!=='results') view=destination;
    renderDashboard();
    renderStudy();
    if (destination) jump(destination==='results'?'results':'modules');
  }
  const count=(n,noun)=>n+' '+noun+(n===1?'':'s');
  const step=(n,title)=>`<h2><span class="step">${n}</span>${title}</h2>`;
  const action=(key,label)=>`<button data-open-full="${key}">${label} <span aria-hidden="true">→</span></button>`;
  const amount=n=>count(n,'amino acid');
  function letters(seq,other) {
    return Array.from(seq,(b,i)=>`<b class="${other && b!==other[i]?'edited':''}">${b}</b>`).join('');
  }
  function triplets(rows) {
    const template=strand==='template';
    const canSwitch=!records.some(r=>r.isRNA);
    const otherStrand=template?'coding':'template';
    const dnaHeading=template?'Template':'Coding';
    const switcher=canSwitch?`<button class="term" data-lesson data-strand="${otherStrand}">Try ${otherStrand} DNA</button>`:'';
    return `<div class="triplets">
      <div class="tripletLine labels"><span></span><span>${dnaHeading} DNA<small>${template?'3′ → 5′':'5′ → 3′'}</small></span><i>→</i><span>mRNA<small>5′ → 3′</small></span><i>→</i><span>Meaning</span></div>${rows.map(({dna,name,label},i)=>{
      const other=rows[1-i]?.dna;
      return `<div class="tripletLine"><strong>${label}</strong>
        <div>${letters(dna,other)}</div><i>→</i><div>${letters(Bio.rna(dna,strand),other&&Bio.rna(other,strand))}</div><i>→</i>
        <strong class="${name==='Stop'?'halt':''}">${name}</strong></div>`;
    }).join('')}</div>
      <div class="strandTeaching"><span>${template?'mRNA pairs with the template.':'mRNA matches coding DNA with U in place of T.'}</span>${switcher}</div>`;
  }
  const codeHint=()=>`Cells read ${word('mRNA')} in groups of three letters. Each group, called a ${word('codon')}, tells the cell to add one protein building block (an ${word('amino acid')}) or to stop.`;
  function pager(index,n) {
    return `<div class="pager"><button class="outline" data-move="-1" ${index===0?'disabled':''}>← Back</button>
      <span>${index+1} of ${n}</span><button class="outline" data-move="1" ${index===n-1?'disabled':''}>Next →</button></div>`;
  }
  function explanation(event) {
    const [a,b]=event.codons || [];
    switch(event.kind) {
      case 'Synonymous':return ['Same amino acid',`The letters changed, but ${a.rna} and ${b.rna} both tell the cell to add ${a.name.toLowerCase()}.`];
      case 'Missense':return ['Different amino acid',`The new codon calls for ${b.name.toLowerCase()} instead of ${a.name.toLowerCase()}.${a.rna==='AUG' && a.number===1?' If the cell uses this as its start signal, the change could also affect where it starts.':''}`];
      case 'Nonsense':return ['Earlier stop signal',`Instead of adding ${a.name.toLowerCase()}, the cell would read ${b.rna} as “stop.” This could make a shorter protein.`];
      case 'Stop lost':return ['Stop signal removed',`The new codon calls for ${b.name.toLowerCase()}. The cell may keep reading past the original stop.`];
      case 'Stop retained':return ['Same stop signal','The letters changed, but both codons still tell the cell to stop.'];
      case 'Insertion':
      case 'Deletion': {
        const n=event.columns.length, extra=event.kind==='Insertion';
        const title=count(n,'letter')+(extra?' added':' removed');
        const text=event.effect.startsWith('Outside')?'This change falls outside the part we read in this frame.':
          n%3?'This changes how the following letters line up in groups of three. In a coding region, this is called a frameshift.':
          'The number of letters is a multiple of three, so the later groups stay in the same reading frame.';
        return [title,text];
      }
      default:return ['No clear prediction',event.effect];
    }
  }
  const questions={
    Synonymous:['Do different codons always give different amino acids?',['Yes','No'],1,'More than one codon can give the same amino acid.'],
    Missense:['What changed in this codon?',['The amino acid','The number of letters'],0,'The codon still has three letters, but it now calls for a different amino acid.'],
    Nonsense:['How many amino acids does a stop signal add?',['Zero','One','Three'],0,'A stop signal ends the message without adding an amino acid.'],
    gap:['Which addition would keep the later groups of three in frame?',['One letter','Two letters','Three letters'],2,'Adding three letters keeps the later groups lined up in the same frame.'],
    basic:['How many mRNA letters make up one codon?',['One','Three','Four'],1,'A codon is one group of three letters.'],
    template:['Which RNA letter pairs with G on the DNA template?',['U','A','C'],2,'G on the template pairs with C in the new mRNA.'],
    rna:['Which RNA letter takes the place of T in coding DNA?',['A','U','G'],1,'RNA uses U (uracil) where the coding DNA strand uses T (thymine).']
  };
  function quiz(key) {
    const type=Object.hasOwn(questions,key)?key:'basic';
    const [prompt,options]=questions[type];
    return `<section class="quiz" aria-label="Quick check"><div><h3>Quick check</h3><p>${prompt}</p></div>
      <div class="choices">${options.map((opt,i)=>`<button class="outline" data-quiz="${type}" data-answer="${i}" aria-pressed="false">${opt}</button>`).join('')}</div>
      <p id="feedback" role="status" aria-live="polite"></p></section>`;
  }
  function answer(button) {
    const [,,correct,reason]=questions[button.dataset.quiz];
    const right=Number(button.dataset.answer)===correct;
    for(const choice of document.querySelectorAll('[data-quiz]')) {
      choice.setAttribute('aria-pressed',String(choice===button));
      choice.classList.toggle('right',choice===button&&right);
    }
    $('feedback').textContent=(right?'That’s right! ':'Try again. ')+reason;
  }
  function impact(event) {
    const [heading,text]=explanation(event);
    const pos=event.kind==='Insertion'?event.where.toLowerCase().replace(/(after|before) /,'$1 base '):
      (event.columns.length===1?'base ':'bases ')+event.where;
    const intro=event.codons?codeHint():'A dash in the comparison marks a gap. The app lines up the letters on both sides so you can see what changed.';
    const explanationLabel=event.codons ? 'Codon '+event.codons[0].number+' · '+pos : 'Reference · '+pos;
    const proteinLengths=records.map(r=>r.translated.protein.length);
    const summary=`<b>Predicted lengths${changes.length>1?' with all changes':''}</b> · Reference ${amount(proteinLengths[0])} &nbsp; / &nbsp; Sample ${amount(proteinLengths[1])}`;
    const earlierStop=proteinLengths[1]<proteinLengths[0] && !whole.gaps ? changes.findIndex(e=>e.kind==='Nonsense') : -1;
    let link='';
    if (earlierStop!==-1 && earlierStop!==selectedImpact) {
      const stop=changes[earlierStop];
      const where=stop.columns.length===1?'base '+stop.where:'bases '+stop.where;
      link=`<p class="whyShort">A different change makes the sample stop early. <button class="term" data-impact="${earlierStop}" data-explain>See ${where} →</button></p>`;
    }
    return `<div class="row lessonTop">${step(3,'What does it mean?')}${pager(selectedImpact,changes.length)}</div>
      <p class="hintText">${event.kind==='Unclassified'?codeHint():intro}</p>
      <div aria-live="polite"><div class="concept">
        <div><h3>${explanationLabel}</h3>${event.codons?triplets(event.codons.map((c,i)=>({...c,label:records[i].label}))):
        `<div class="gapChange">${event.change}</div>`}</div>
        <div class="finding">${tag(event.kind)}<h3>${heading}</h3><p>${text}</p></div>
      </div></div>
      <div class="row lengths"><span>${summary}</span>${action('protein','See both proteins')}</div>
      ${link}<p class="limit">We read from base ${frame} to the first stop. These predictions alone can’t tell us whether a protein works differently.${whole.tied?' Some letters line up equally well in more than one place, so the predicted changes can vary.':''}</p>
      ${quiz(['Insertion','Deletion'].includes(event.kind)?'gap':event.kind)}`;
  }

  function single(record) {
    const t=record.translated;
    codonIndex=Math.min(codonIndex,Math.max(0,t.codons.length-1));
    const c=t.codons[codonIndex];
    const result=c?triplets([{dna:record.dna.slice(c.start-1,c.start+2),name:Bio.names[c.aa],label:'Group '+(codonIndex+1)}]):
      '<p>There are fewer than three letters to read in this frame. Add more letters to make a complete codon.</p>';
    return `<div class="row lessonTop">${step(2,'Read the message')}${t.codons.length>1?pager(codonIndex,t.codons.length):''}</div>
      <p class="hintText">${strandRule()} ${codeHint()}</p>
      <div class="concept">
        <div><h3>${record.label}${c?' · bases '+c.start+'–'+(c.start+2):''}</h3>${result}</div>
        <div class="finding"><h3>${amount(t.protein.length)}</h3><p>We group letters in threes starting at base ${frame}. ${t.stop?'The stop signal begins at base '+t.stop+' and adds no amino acid.':'There is no complete stop signal in this frame.'}</p></div>
      </div><div class="row lengths">${action('strands','See DNA and RNA')}${action('protein','See the whole translation')}</div>
      <p class="limit">Add a second sequence to compare two messages. This preview assumes your sequence comes from a protein-coding region.</p>${quiz(strand==='template'?'template':'rna')}`;
  }
  function render() {
    const pair=!!whole;
    $('dashboard').hidden=guided && !pair;
    if (!guided) return;
    const invalid=sides.some(id=>$(id+'Error').textContent);
    const hasInput=records.length>0;
    $('learnReport').disabled=invalid || !hasInput;
    $('tip').textContent=invalid?'Check the letters marked in the message above.':
      !hasInput?'Choose an example or type a sequence to get started.':
      !pair?'Add a second sequence to compare, or read one on its own.':
      'Try editing a letter. Your results update as you type.';
    if(invalid || !hasInput) {
      $('lesson').innerHTML=invalid ? '<h2>Check your sequence</h2><p class="hintText">Fix the letters in the box above or clear that box to explore just one sequence.</p>':
      '<div class="row"><h2>Ready to try an example?</h2><button class="outline" data-try-example>Load coding changes</button></div>';
      return;
    }
    if (!pair) {
      $('lesson').innerHTML=single(records[0]);
      return;
    }
    $('dashTitle').textContent='Spot the differences';
    $('matchRate').textContent=Number((100*whole.identity).toFixed(2))+'% match';
    const matches=whole.matches+' of '+whole.length+' positions match.';
    const gap=whole.gaps?' A dash marks a gap.':'';
    const rna=records.some(r=>r.isRNA)?' We show RNA as DNA, with T in place of U.':'';
    $('compareHint').textContent=matches+gap+rna+(changes.length?' Choose a highlighted letter to see what changed.':' Both sequences give the same DNA letters.');
    $('lesson').innerHTML=changes.length?impact(changes[selectedImpact]):
      `${step(3,'The letters match')}<p class="hintText">There are no differences to explain. Try changing a letter in the sample, then look here again.</p>${action('protein','Compare proteins')}${quiz('basic')}`;
  }
  function move(button) {
    const by=Number(button.dataset.move);
    if (whole) focusChange(selectedImpact+by);
    else {
      codonIndex+=by;
      render();
    }
    const buttons=Array.from($('lesson').querySelectorAll('[data-move]'));
    (buttons.find(b=>!b.disabled && b.dataset.move===button.dataset.move)||buttons.find(b=>!b.disabled))?.focus({preventScroll:true});
  }
  function init() {
    $('learnView').onclick=()=>setLevel(true);
    $('fullView').onclick=()=>setLevel(false);
    $('termSearch').oninput=e=>lookup(e.target.value);
    document.addEventListener('click',e=>{
      const b=e.target.closest('button');
      if (!b) return;
      const d=b.dataset;
      if(d.openFull) setLevel(false,d.openFull);
      if(d.word) showWords(d.word);
      if(d.quiz) answer(b);
      if(d.move) move(b);
      if(d.tryExample!==undefined) loadExample('coding');
    });
  }
  return {init,render,showWords,setLevel,reset(){codonIndex=0;},get active(){return guided;}};
})();
