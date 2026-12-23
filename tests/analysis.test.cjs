const test = require('node:test');
const assert = require('node:assert/strict');
require('../dist/python.js');
let B;
test.before(async () => { B = await require('../engine.js')(); });

test('the dashboard executes the Python engine', () => assert.equal(B.runtime, 'micropython'));

test('strand orientation, transcription and composition', () => {
  assert.equal(B.complement('ATGC'), 'TACG');
  assert.equal(B.reverseComplement('ATGC'), 'GCAT');
  assert.equal(B.reverseComplement(B.reverseComplement('TGGAA')), 'TGGAA');
  assert.equal(B.rna('ATGCTT'), 'AUGCUU');
  assert.equal(B.composition('ATGCGATCGATCGGCTAGCTAG').gc, 12/22);
  assert.deepEqual(B.composition('CCCC').counts, {A:0,C:4,G:0,T:0});
  assert.throws(() => B.normalize('AUCGT'));
  assert.throws(() => B.normalize('NN'));
  assert.throws(() => B.normalize('C'.repeat(B.MAX+1)));
});

test('all standard codons, stop and partial codons, three frames', () => {
  assert.equal(Object.keys(B.code).length,64);
  assert.equal(Object.values(B.code).filter(a => a==='*').length,3);
  for (const [codon,aa] of Object.entries(B.code)) {
    assert.ok(B.names[aa]);
    assert.equal(B.translate(B.rna(codon)).codons[0].aa, aa);
  }
  const t = B.translate('aug gcu uaa UUU');
  assert.equal(t.protein,'MA');
  assert.equal(t.codons.map(c=>B.names[c.aa]).join(' – '),'Methionine – Alanine – Stop');
  assert.equal(t.remaining,3);
  assert.deepEqual(t.usage,{ATG:1,GCT:1,TAA:1});
  assert.equal(B.translate('GATGTAA',2).protein,'M');
  assert.equal(B.translate('GGATGTAA',3).stop,6);
  assert.equal(B.translate('CCCCC').remaining,2);
  assert.equal(B.translate('GCTGCT').usage.GCT,2);
});

const effects=(top,bottom,frame=1)=>B.impacts({top,bottom},frame).map(e=>e.kind);
test('synonymous, missense, nonsense, multi-base codons and stop behavior',()=>{
  assert.deepEqual(effects('ATGGCTGAATGGCCAAACGTTTAA','ATGGCCGACTGACCAAACGTTTAA'),['Synonymous','Missense','Nonsense']);
  assert.deepEqual(effects('TTAGCT','CTGGCC'),['Synonymous','Synonymous']);
  assert.deepEqual(effects('TAATTA','TAGATA'),['Stop retained','Unclassified']);
  assert.deepEqual(effects('TGAGCT','TGGGCC'),['Stop lost','Unclassified']);
  assert.deepEqual(effects('TGCTA','AGCCC',2),['Unclassified','Synonymous','Unclassified']);
  assert.deepEqual(effects('TT','TA'),['Unclassified']);
});
test('grouped indels, shifts and disrupted codons',()=>{
  assert.deepEqual(effects('ATG-GCT','ATGAGCA'),['Insertion','Unclassified']);
  assert.deepEqual(effects('ATGGCTGAA','ATG---GAC'),['Deletion','Missense']);
  assert.deepEqual(effects('A---TG','ACCCTT'),['Insertion','Unclassified']);
  assert.match(B.impacts({top:'ATG--',bottom:'ATGCC'})[0].effect,/Frameshift/);
});
test('nested, reverse, shifted and incomplete ORFs with coordinates',()=>{
  const plus=B.orfs('ATGATGTAA');
  assert.deepEqual(plus.map(o=>[o.from,o.to,o.length]),[[1,9,2],[4,9,1]]);
  assert.equal(B.orfs('ATGAA')[0],undefined);
  const o=B.orfs('TTAGGCCAT')[0];
  assert.deepEqual([o.frame,o.from,o.to,o.sequence],['-1',9,1,'ATGGCCTAA']);
  assert.equal(B.orfs('GATGTAA')[0].frame,'+2');
});
test('FASTA accepts wrapped records and rejects malformed entries',()=>{
  assert.deepEqual(B.fasta('>one\r\nAt\r\ngc\r\n>two\n AUG'),[{name:'one',dna:'ATGC'},{name:'two',dna:'ATG'}]);
  for(const t of ['>a\n>b\nAC','>x\nAGX','GG','>\nCAT','>a\nAG\n>b\nAG']) assert.throws(()=>B.fasta(t,1));
});
test('global alignment traces leading, internal and trailing indels',()=>{
  const g=B.align('AGCT','ACGTCT');
  assert.equal(g.top.replaceAll('-',''),'AGCT');
  assert.equal(g.bottom.replaceAll('-',''),'ACGTCT');
  assert.equal(g.gaps,2);
  assert.equal(g.score,4);
  assert.equal(B.align('ACGT','AGT').bottom,'A-GT');
  assert.equal(B.align('ACGT','AGT').identity,0.75);
  assert.equal(B.align('AGT','ACGT').columns[1].i,null);
  assert.equal(B.align('AAC','TTTAAC').top,'---AAC');
  assert.equal(B.align('MGA','MA').bottom,'M-A');
  assert.equal(B.align('A','').score,-2);
  assert.throws(()=>B.align('A','AA','position'));
});
test('Smith–Waterman tracks ranges and the empty local case',()=>{
  const a=B.align('TTGCAAA','CCGCATT','local');
  assert.deepEqual([a.top,a.bottom,a.score,a.startA,a.endB],['GCA','GCA',6,3,5]);
  assert.equal(B.align('AAAA','CCC','local').identity,null);
  assert.equal(B.align('TGCA','CGAT','position').score,-1);
});
test('global and local DP match independent full matrices for all short binary pairs',()=>{
  const seq=['','A','C','AA','AC','CA','CC','ACA','CAA','CCA','CAC'];
  for (const a of seq) for (const b of seq) for (const local of [false,true]){
    const d=Array.from({length:a.length+1},()=>Array(b.length+1).fill(0));
    for(let i=0;i<=a.length;i++)for(let j=0;j<=b.length;j++){
      if (!i||!j) d[i][j]=local?0:-2*(i+j);
      else d[i][j]=Math.max(local?0:-Infinity,d[i-1][j]-2,d[i][j-1]-2,d[i-1][j-1]+(a[i-1]===b[j-1]?2:-1));
    }
    const r=B.align(a,b,local?'local':'global');
    assert.ok(r.score===(local?Math.max(...d.flat()):d[a.length][b.length]));
    assert.equal(r.top.replaceAll('-',''),a.slice(r.startA-1,r.endA));
    assert.equal(r.bottom.replaceAll('-',''),b.slice(r.startB-1,r.endB));
  }
});
test('NCBI requests contain only the specific accession and inclusive range',()=>{
  const url=new URL(B.fetchURL('NM_000518.5',1,100));
  assert.equal(url.hostname,'eutils.ncbi.nlm.nih.gov');
  assert.equal(url.searchParams.get('seq_stop'),'100');
  assert.equal(url.searchParams.get('id'),'NM_000518.5');
  assert.throws(()=>B.fetchURL('atgc',0,5));
  assert.throws(()=>B.fetchURL('NM_000518.5',1,2001));
  assert.throws(()=>B.fetchURL('NC_12345&a=b',1,5));
});
test('UPGMA uses leaf-weighted distances and labels duplicate sequences',()=>{
  const t=B.tree(B.fasta('>A\nAAAA\n>B\nAAAA\n>C\nAAAT\n>D\nTTTT'));
  assert.equal(t.distances[0][1],0);
  assert.equal(t.distances[2][0],0.25);
  assert.equal(t.root.left.left.height,0);
  assert.equal(t.root.left.height,0.125);
  assert.equal(t.root.height,(1+1+0.75)/6);
  assert.ok(t.newick.endsWith(';'));
  assert.throws(()=>B.tree([]));
});
test('dashboard counts distinguish mutation events from differing columns and codons',()=>{
  const del=B.align('ATGAAACCC','ATGCCC');
  assert.equal(del.differences,3);
  assert.deepEqual(B.mutationCounts(del),{total:1,substitutions:0,insertions:0,deletions:1});
  assert.equal(B.mutationCounts(B.align('ATGCCC','ATGAAACCC')).insertions,1);
  const a=B.align('TTAGCT','CTGGCC');
  assert.equal(B.mutationCounts(a).total,3);
  assert.equal(B.impacts(a).length,2);
  assert.throws(()=>B.mutationCounts(B.align('TT','AA','local')));
});
test('dashboard sequence summaries and pair tree share the displayed inputs',()=>{
  const r=B.analyzeSequence('ATGGCTTAA',1);
  assert.equal(r.regions.length,1);
  assert.equal(r.translated.protein.length,2);
  assert.equal(r.stats.gc,3/9);
  const pair=B.align('ACGT','AGT');
  const t=B.pairTree(pair);
  assert.equal(t.distances[0][1],0.25);
  assert.equal(t.root.height,0.125);
  assert.equal(B.pairTree(B.align('G','G')).root.height,0);
});
test('click targets follow the right codon and frame after an in-frame deletion',()=>{
  const events=B.impacts(B.align('ATGCCCGAA','ATGGAC'));
  assert.deepEqual(events.map(e=>e.kind),['Deletion','Missense']);
  assert.deepEqual(events[0].columns,[3,4,5]);
  assert.deepEqual(events[1].columns,[8]);
  assert.deepEqual(events[1].codons.map(c=>[c.dna,c.number,c.name]),[['GAA',3,'Glutamic acid'],['GAC',2,'Aspartic acid']]);
  const event=B.impacts(B.align('ATTA','ACTG'),2)[0];
  assert.equal(event.kind,'Synonymous');
  assert.deepEqual(event.columns,[1,3]);
  assert.deepEqual(event.codons.map(c=>c.position),[2,2]);
});
test('every highlighted column belongs to exactly one event group',()=>{
  for(const [a,b] of [['ATG','ATGA'],['TTA','CTG'],['AAATGA','GGCCGT'],['CGTACG','AAT'],['GAAT','GAGC']]){
    const g=B.align(a,b);
    const differences=g.columns.flatMap((c,i)=>c.kind==='Match'?[]:[i]);
    for (const frame of [1,2,3]) {
      const events=B.impacts(g,frame);
      assert.deepEqual(events.flatMap(e=>e.columns).sort((a,b)=>a-b),differences);
    }
  }
});
test('flag competing gap placements without changing the selected alignment or score',()=>{
  const tied=B.align('ATGGCTGAA','ATGGAC');
  assert.equal(tied.tied,true);
  assert.equal(tied.bottom,'AT-G--GAC');
  assert.equal(B.align('ATGCCCGAA','ATGGAC').tied,false);
  assert.equal(B.align('ATG','ATG').tied,false);
  assert.equal(B.align('AC','GT','position').tied,false);
});

test('coding 5′ to 3′ and template 3′ to 5′ give distinct mRNAs for the same letters',()=>{
  assert.equal(B.rna('GCT','coding'),'GCU');
  assert.equal(B.rna('GCC','coding'),'GCC');
  assert.equal(B.rna('GCT','template'),'CGA');
  assert.equal(B.rna('GCC','template'),'CGG');
  assert.equal(B.rna('ATCG','template'),'UAGC');
  assert.throws(()=>B.rna('AUG','template'),/Template DNA/);
  assert.throws(()=>B.rna('ATG','unknown'),/Choose/);
  for(const triplet of Object.keys(B.code)) {
    const template=B.complement(triplet);
    assert.equal(B.rna(template,'template'),B.rna(triplet));
    assert.equal(B.analyzeSequence(template,1,'template').translated.protein,B.translate(triplet).protein);
  }
});

test('template comparisons retain the original letters and classify the paired message',()=>{
  const pair=B.align('GCT','GCC');
  const [event]=B.impacts(pair,1,'template');
  assert.equal(event.change,'T → C');
  assert.equal(event.detail,'GCT → GCC');
  assert.equal(event.kind,'Synonymous');
  assert.deepEqual(event.codons.map(c=>[c.dna,c.rna,c.name]),[['GCT','CGA','Arginine'],['GCC','CGG','Arginine']]);
  const template='TACCGACTTACCGGTTTGCAAATT';
  const output=B.analyzeSequence(template,1,'template');
  assert.equal(output.translated.protein,'MAEWPNV');
  assert.equal(output.regions[0].from,1);
  assert.equal(output.regions[0].frame,'+1');
  const events=B.impacts(B.align(template,'TACCGGCTGACTGGTTTGCAAATT'),1,'template');
  assert.deepEqual(events.map(e=>e.kind),['Synonymous','Missense','Nonsense']);
  assert.equal(events[2].codons[1].rna,'UGA');
  assert.equal(B.impacts(B.align('TACCGA','TACTTTCGG'),1,'template').at(-1).kind,'Synonymous');
});
