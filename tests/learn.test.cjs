// Exercise the guided view without sending inputs anywhere or requiring a browser package.
const test = require('node:test');
const assert = require('node:assert/strict');
const {readFileSync} = require('node:fs');
const {join} = require('node:path');
const vm = require('node:vm');

require('../dist/python.js');
let Bio;
test.before(async () => { Bio = await require('../engine.js')(); });

function classroom() {
  const read = name => readFileSync(join(__dirname,'..',name),'utf8');
  const nodes = {};
  const clicks = [];
  class Field {
    value=''; textContent=''; dataset={}; hidden=false; clientWidth=940;
    set innerHTML(s){ this.html=s; register(s); }
    get innerHTML(){ return this.html || ''; }
    setAttribute() {}
    addEventListener(type,fn){this['on'+type]=fn;}
    querySelector(){return new Field();}
    querySelectorAll(){return [];}
    replaceChildren(){this.innerHTML='';}
    focus() {}
    select() {}
    scrollIntoView() {}
    showModal(){this.open=true;}
  }
  function register(s) {
    for(const [,id] of s.matchAll(/\bid="([^"]+)"/g)) nodes[id]=new Field();
  }
  register(read('index.html'));
  const document={
    body:new Field(), getElementById:id=>nodes[id], querySelectorAll:()=>[],
    addEventListener:(type,fn)=>{if(type==='click') clicks.push(fn);}
  };
  const context=vm.createContext({Bio,document,window:{addEventListener(){}},setTimeout,clearTimeout});
  for(const name of ['learn.js','app.js']) vm.runInContext(read(name),context,{filename:name});
  context.startDashboard();
  function click(dataset) {
    const target={dataset,closest:()=>target};
    clicks.forEach(fn=>fn({target}));
  }
  return {nodes,click,context,lesson:()=>nodes.lesson.innerHTML};
}

test('three changes teach different consequences, with feedback on each answer',()=>{
  const {nodes,click,lesson}=classroom();
  assert.equal(nodes.matchRate.textContent,'87.5% match');
  assert.match(lesson(),/GCU and GCC/);
  click({quiz:'Synonymous',answer:'0'});
  assert.match(nodes.feedback.textContent,/Try again/);
  click({quiz:'Synonymous',answer:'1'});
  assert.match(nodes.feedback.textContent,/right!/);
  click({move:'1'});
  assert.match(lesson(),/Different amino acid/);
  click({impact:'2',column:'2'});
  assert.match(lesson(),/Earlier stop signal/);
  assert.match(lesson(),/7 amino acids/);
  assert.match(lesson(),/3 amino acids/);
  click({move:'-1'});
  assert.match(lesson(),/Missense/);
});

test('switching views keeps the inputs and restores the advanced alignment method',()=>{
  const {nodes,lesson}=classroom();
  const original=nodes.sample.value;
  nodes.fullView.onclick();
  nodes.mode.value='local'; nodes.mode.onchange();
  nodes.learnView.onclick();
  assert.equal(nodes.sample.value,original);
  assert.match(lesson(),/Same amino acid/);
  nodes.fullView.onclick();
  assert.match(nodes.metrics.innerHTML,/Local identity/);
  assert.match(nodes.study.innerHTML,/Mutation Impact Explorer/);
});

test('invalid input, clear, undo and identical inputs never show stale predictions',()=>{
  const {nodes,lesson}=classroom();
  nodes.clear.onclick();
  assert.match(lesson(),/Load coding changes/);
  nodes.undoClear.onclick();
  assert.match(lesson(),/Synonymous/);
  nodes.sample.value='AATZ';nodes.sample.oninput();
  assert.match(lesson(),/Check your sequence/);
  assert.equal(nodes.learnReport.disabled,true);
  nodes.sample.value=nodes.reference.value; nodes.sample.oninput();
  assert.match(lesson(),/The letters match/);
  assert.equal(nodes.matchRate.textContent,'100% match');
});

test('Learn exports omit a hidden FASTA tree without clearing the Advanced selection',()=>{
  const {nodes,context}=classroom();
  nodes.fullView.onclick();
  nodes.treeExample.onclick();
  assert.match(context.makeReport(),/Birch/);
  nodes.learnView.onclick();
  const learn=context.makeReport();
  assert.doesNotMatch(learn,/Birch|Cedar|Elm|Oak|UPGMA|Separate FASTA/);
  assert.match(learn,/DNA comparison/);
  nodes.fullView.onclick();
  assert.match(context.makeReport(),/Birch/);
  nodes.learnView.onclick();
  nodes.sample.value=''; nodes.sample.oninput();
  assert.doesNotMatch(context.makeReport(),/Birch|UPGMA/);
});

test('new tree data, manual protein edits and staged FASTA retire Undo clear',async()=>{
  const edits = [
    ({nodes})=>{nodes.family.value='>draft';nodes.family.oninput();},
    ({nodes})=>nodes.treeExample.onclick(),
    ({nodes})=>{nodes.fastaText.value='>draft';nodes.fastaText.oninput();},
    ({nodes,context})=>context.loadFile({files:[{size:10,text:async()=>'>new\nAAA'}]},'fastaText','importError'),
    ...[0,1].map(i=>({context,nodes})=>{
      context.selectPanel('protein');
      const input=nodes['custom'+i];
      input.value='AAA';input.oninput({target:input});
    })
  ];
  for (const edit of edits) {
    const page=classroom();
    const {nodes,context}=page;
    nodes.fullView.onclick();
    nodes.clear.onclick();
    assert.equal(nodes.undoClear.hidden,false);
    await edit(page);
    assert.equal(nodes.undoClear.hidden,true);
    nodes.undoClear.onclick();
    assert.equal(nodes.reference.value,'');
    assert.equal(vm.runInContext('undoState',context),null);
  }
});

test('single mRNA steps through codons to stop and handles a partial codon',()=>{
  const {context,click,nodes,lesson}=classroom();
  context.loadExample('rna');
  assert.match(lesson(),/Methionine/);
  click({move:'1'}); assert.match(lesson(),/Alanine/);
  click({move:'1'}); assert.match(lesson(),/>Stop</);
  nodes.reference.value='AT'; nodes.reference.oninput();
  assert.match(lesson(),/fewer than three/);
  context.loadExample('gap');
  assert.match(lesson(),/1 letter added/);
  assert.match(lesson(),/frameshift/);
});

test('glossary supports partial words and empty searches',()=>{
  const {nodes,click}=classroom();
  click({word:'codon'});
  assert.match(nodes.terms.innerHTML,/<dt>Codon/);
  nodes.termSearch.oninput({target:{value:'xyzzy'}});
  assert.match(nodes.termCount.textContent,/No match/);
  nodes.termSearch.oninput({target:{value:''}});
  assert.match(nodes.terms.innerHTML,/Reading frame/);
});

test('link the shorter prediction to its actual stop and remove the link after an edit',()=>{
  const {nodes,click,lesson}=classroom();
  assert.match(lesson(),/See base 12/);
  click({impact:'2',explain:''});
  assert.match(lesson(),/Earlier stop signal/);
  assert.doesNotMatch(lesson(),/See base 12/);
  const s=nodes.sample.value;
  nodes.sample.value=s.slice(0,11)+'G'+s.slice(12);
  nodes.sample.oninput();
  assert.match(lesson(),/Sample 7 amino acids/);
  assert.doesNotMatch(lesson(),/stop early/);
});

test('narrow alignment rows keep all the positions and all three pairs of buttons',()=>{
  const {nodes,context}=classroom();
  for(const width of [240,280,320,375,420,550,1080]) {
    nodes.dnaMap.clientWidth=width;
    context.drawMatrix(nodes.dnaMap,vm.runInContext('whole',context));
    const map=nodes.dnaMap.innerHTML;
    assert.equal((map.match(/class="pos /g)||[]).length,24);
    assert.equal((map.match(/class="baseButton/g)||[]).length,6);
    const cols=Number(/repeat\((\d+),/.exec(map)[1]);
    const baseWidth=(width-(width<480?60:76)-cols*3)/cols;
    assert.ok(baseWidth>=24);
  }
});

test('student can switch the highlighted DNA triplets without retyping or losing the selection',()=>{
  const {nodes,click,lesson,context}=classroom();
  assert.match(lesson(),/GCU and GCC/);
  const sample=nodes.sample.value;
  click({strand:'template',lesson:''});
  assert.match(lesson(),/CGA and CGG/);
  assert.match(lesson(),/Arginine/);
  assert.equal(nodes.sample.value,sample);
  click({move:'1'});
  assert.match(lesson(),/Codon 3 · base 9/);
  click({strand:'coding',lesson:''});
  assert.match(lesson(),/Codon 3 · base 9/);
  assert.match(lesson(),/Missense/);
  click({strand:'template'});
  nodes.fullView.onclick();
  assert.match(nodes.study.innerHTML,/Template DNA · 3′ → 5′/);
  assert.match(nodes.study.innerHTML,/Arginine → Arginine/);
  assert.match(context.makeReport(),/Template DNA · 3′ → 5′/);
  assert.match(context.makeReport(),/UACCGA/);
  assert.match(context.makeReport(),/UACCGG/);
  nodes.clear.onclick();nodes.undoClear.onclick();
  assert.match(nodes.strandRule.textContent,/template pairs/);
});

test('template mode reads each sequence in the entered order and protects mRNA input',()=>{
  const {nodes,click,lesson,context}=classroom();
  nodes.clear.onclick();
  nodes.reference.value='GCT';nodes.reference.oninput();
  click({strand:'template'});
  assert.match(lesson(),/Arginine/);
  assert.match(nodes.referenceOutput.innerHTML,/CGA/);
  nodes.reference.value='>U in the header only\nGCC';nodes.reference.oninput();
  assert.match(nodes.referenceOutput.innerHTML,/CGG/);
  nodes.reference.value='>RNA\nGCU';nodes.reference.oninput();
  assert.match(nodes.referenceError.textContent,/choose Coding DNA/);
  assert.equal(nodes.learnReport.disabled,true);
  click({strand:'coding'});
  assert.match(lesson(),/Alanine/);
  assert.doesNotMatch(lesson(),/Try template DNA/);
  context.loadExample('coding');
  assert.match(lesson(),/GCU and GCC/);
});

test('the linked stylesheet includes the base layout, view switch and strand controls',()=>{
  const root=join(__dirname,'..');
  const html=readFileSync(join(root,'index.html'),'utf8');
  const path=html.match(/<link rel="stylesheet" href="([^"?]+)/)[1];
  const css=readFileSync(join(root,path),'utf8');
  assert.match(css,/^:root\s*\{/);
  assert.match(css,/body\[data-level="learn"\] \.advancedOnly/);
  assert.match(css,/\.strandChoice button\[aria-pressed=true\]/);
  assert.doesNotMatch(css,/document\.getElementById|['"]use strict['"]/);
  assert.equal(css.split('{').length,css.split('}').length);
});

test('clearing the tree editor retires the prior download and report (G03)',()=>{
  const {nodes,context}=classroom();
  nodes.fullView.onclick();
  nodes.clear.onclick();
  nodes.treeExample.onclick();
  nodes.undoClear.onclick();
  assert.match(nodes.family.value,/Birch/);
  assert.match(context.makeReport(),/Birch/);
  nodes.family.value='';
  nodes.family.oninput();
  assert.equal(nodes.treeResult.innerHTML,'');
  assert.equal(nodes.reportBtn.disabled,true);
  assert.doesNotMatch(context.makeReport(),/Birch|UPGMA|Separate FASTA/);
});

test('long FASTA names remain distinct in both source labels (G08)',()=>{
  const {nodes,context}=classroom();
  const prefix='Shared name '.repeat(12);
  for (const [side, suffix] of [['reference','first'],['sample','second']]) {
    nodes[side].value='>'+prefix+suffix+'\nACGT';
    nodes[side].oninput();
  }
  const report=context.makeReport();
  assert.ok(report.includes(prefix+'first'));
  assert.ok(report.includes(prefix+'second'));
});

test('reports explain omitted invalid fields without including their input (G04)',()=>{
  for (const field of ['sample','reference']) {
    const {nodes,context}=classroom();
    nodes.fullView.onclick();
    nodes[field].value='BAD INPUT';
    nodes[field].oninput();
    const report=context.makeReport();
    assert.match(report,field==='sample'?/Sample excluded/:/Reference excluded/);
    assert.match(report,/Invalid base at position/);
    assert.doesNotMatch(report,/BAD INPUT|DNA comparison/);
    nodes[field].value='ATG';
    nodes[field].oninput();
    assert.doesNotMatch(context.makeReport(),/excluded\.<\/b>/);
  }
});

test('reports distinguish shortened tree names with a numbered key (G07)',()=>{
  const {nodes,context}=classroom();
  nodes.fullView.onclick();
  const stem='A shared prefix '.repeat(8);
  nodes.family.value='>'+stem+'<alpha>\nACGT\n>'+stem+'<beta>\nAGTT';
  nodes.buildTree.onclick();
  const report=context.makeReport();
  assert.ok(report.includes('<ol><li>'+stem+'&lt;alpha&gt;</li><li>'+stem+'&lt;beta&gt;</li></ol>'));
  assert.doesNotMatch(report,/<alpha>|<beta>/);
  nodes.treeSource.value='pair';
  nodes.treeSource.onchange({target:nodes.treeSource});
  assert.doesNotMatch(context.makeReport(),/Full tree labels|shared prefix/);
  nodes.learnView.onclick();
  assert.doesNotMatch(context.makeReport(),/Full tree labels|shared prefix/);
});
