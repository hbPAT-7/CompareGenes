/* GeneCompare. All sequence and alignment functions are local and deterministic. */
'use strict';
const Bio = (() => {
  const MAX = 2000;
  const bases = 'ACGT';
  const pairs = {A:'T', C:'G', G:'C', T:'A'};
  const complement = dna => Array.from(dna, b => pairs[b]).join('');
  const reverseComplement = dna => complement(dna).split('').reverse().join('');
  // Both input choices follow the order of transcription on the page.
  // The template already runs 3′ to 5′, so pair bases without reversing.
  function asCoding(dna, strand='coding') {
    if (strand==='coding') return dna;
    if (strand!=='template') throw Error('Choose coding or template DNA.');
    if (dna.includes('U')) throw Error('Template DNA uses T. For mRNA with U, choose Coding DNA.');
    return complement(dna);
  }
  const rna = (dna,strand) => asCoding(dna,strand).replaceAll('T', 'U');

  // Standard genetic code, NCBI table 1. Order within each codon is T, C, A, G.
  const names = {
    A:'Alanine', C:'Cysteine', D:'Aspartic acid', E:'Glutamic acid', F:'Phenylalanine',
    G:'Glycine', H:'Histidine', I:'Isoleucine', K:'Lysine', L:'Leucine', M:'Methionine',
    N:'Asparagine', P:'Proline', Q:'Glutamine', R:'Arginine', S:'Serine', T:'Threonine',
    V:'Valine', W:'Tryptophan', Y:'Tyrosine', '*':'Stop'
  };
  const code = {};
  const letters = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  for (const a of 'TCAG') for (const b of 'TCAG') for (const c of 'TCAG') {
    code[a+b+c] = letters[Object.keys(code).length];
  }

  // Normalize RNA and coding DNA to one alphabet for comparison.
  function normalize(input, limit = MAX) {
    const text = input.replace(/\s/g, '').toUpperCase();
    if (text.length > limit) throw Error('Use up to ' + limit + ' bases per sequence.');
    const bad = text.search(/[^ACGTU]/);
    if (bad >= 0) throw Error('Invalid base at position ' + (bad+1) + '. Use A, C, G and either T or U.');
    if (text.includes('T') && text.includes('U')) throw Error('Use T for DNA or U for RNA in one sequence. Do not mix them.');
    return text.replaceAll('U','T');
  }

  function composition(dna) {
    const counts = {A:0, C:0, G:0, T:0};
    for (const b of dna) counts[b]++;
    return {counts, gc:dna.length ? (counts.G + counts.C) / dna.length : 0};
  }

  // Frame 1 starts at the first base. A stop is displayed but is never an amino acid.
  function translate(input, frame = 1) {
    const dna = normalize(input);
    if (![1,2,3].includes(frame)) throw Error('Choose frame 1, 2 or 3.');
    const codons = [], usage = {};
    let protein = '', stop = null, i = frame - 1;
    for (; i + 2 < dna.length; i += 3) {
      const triplet = dna.slice(i, i+3);
      const aa = code[triplet];
      codons.push({start:i+1, triplet, aa});
      usage[triplet] = (usage[triplet] || 0) + 1;
      if (aa === '*') { stop = i+1; break; }
      protein += aa;
    }
    return {codons, usage, protein, stop, remaining:Math.max(0, dna.length - (stop ? stop+2 : i))};
  }

  // Walk an end-to-end alignment. Group substitutions in one reference codon.
  // Coordinates in this function are zero-based until formatted for the reader.
  function impacts(alignment, frame = 1, strand='coding') {
    const {top, bottom} = alignment;
    const a = top.replaceAll('-', ''), b = bottom.replaceAll('-', '');
    // Keep input letters for coordinates and alignment. Use coding letters for meaning.
    const codingA=asCoding(a,strand), codingB=asCoding(b,strand);
    const left = translate(codingA,frame), right = translate(codingB,frame);
    const offset = frame - 1;
    const endA = left.stop ? left.stop+2 : a.length;
    const endB = right.stop ? right.stop+2 : b.length;
    const positions = [], events = [], groups = new Map();
    let i = 0, j = 0;
    for (let k=0; k<top.length;) {
      if (top[k]==='-' || bottom[k]==='-') {
        const insertion = top[k]==='-';
        const gapped = insertion ? top : bottom;
        const start = k;
        while (gapped[k]==='-') k++;
        const n = k-start;
        const segment = (insertion ? bottom : top).slice(start,k);
        const where = insertion ? (i ? 'After '+i : 'Before 1') : range(i+1,i+n);
        const outside = i<offset || j<offset || (left.stop && i>=endA) || (right.stop && j>=endB);
        const effect = outside ? 'Outside the selected coding interval. Check the frame and sequence boundaries.'
          : n%3 ? 'Frameshift if coding. Downstream codon boundaries shift.'
          : 'In-frame length change. The gap spans '+(n/3)+' whole codon length'+(n===3?'':'s')+'.';
        events.push({where, columns:Array.from({length:n},(_,k)=>start+k), kind:insertion?'Insertion':'Deletion', change:insertion?'– → '+segment:segment+' → –',
          detail:n+' nt', effect});
        if (insertion) j+=n; else i+=n;
        continue;
      }
      positions[i] = j;
      if (top[k]!==bottom[k]) {
        const codonStart = i<offset ? -1 : i-(i-offset)%3;
        if (!groups.has(codonStart)) {
          const group = {start:codonStart, edits:[]};
          groups.set(codonStart,group);
          events.push(group);
        }
        groups.get(codonStart).edits.push({i,j,k,from:top[k],to:bottom[k]});
      }
      i++; j++; k++;
    }
    return events.map(event=>{
      if (!event.edits) return event;
      const {start,edits} = event, other=positions[start];
      const base = {columns:edits.map(e=>e.k), where:edits.map(e=>e.i+1).join(', '),
        change:edits.map(e=>e.from+' → '+e.to).join(', '), detail:'—'};
      function unresolved(effect) { return {...base,kind:'Unclassified',effect}; }
      if (start<offset || edits.some(e=>e.j<offset)) return unresolved('Before the selected frame.');
      if (edits.some(e=>e.i>=endA || e.j>=endB)) return unresolved('Beyond the first stop in one or both sequences.');
      if (start+2>=a.length) return unresolved('Incomplete reference codon.');
      if (other===undefined || other<offset || (other-offset)%3!==0 ||
          positions[start+1]!==other+1 || positions[start+2]!==other+2)
        return unresolved('A gap disrupts this codon or shifts its frame. Check the translated products.');
      const x=a.slice(start,start+3), y=b.slice(other,other+3);
      const oldAA=code[codingA.slice(start,start+3)], newAA=code[codingB.slice(other,other+3)];
      let kind, effect;
      if (oldAA==='*' && newAA==='*') {
        kind='Stop retained'; effect='Both codons signal termination.';
      } else if (oldAA==='*') {
        kind='Stop lost'; effect='Translation may continue past the reference stop.';
      } else if (newAA==='*') {
        kind='Nonsense'; effect='An earlier stop may shorten the protein.';
      } else if (oldAA===newAA) {
        kind='Synonymous'; effect='The codon changes but encodes the same amino acid.';
      } else {
        kind='Missense'; effect='The amino acid changes. The effect on protein function is unknown.';
        if (start===offset && oldAA==='M') effect+=' If this is the start codon, initiation may also change.';
      }
      const codons=[{dna:x,start,aa:oldAA},{dna:y,start:other,aa:newAA}].map(c=>({
        dna:c.dna, rna:rna(c.dna,strand), number:(c.start-offset)/3+1, name:names[c.aa], position:c.start+1
      }));
      return {...base,kind,effect,codons,detail:x+' → '+y,amino:names[oldAA]+' → '+names[newAA]};
    });
  }

  function range(start,end) { return start===end ? String(start) : start+'–'+end; }

  // Each ATG closes at the first in-frame stop. Include nested starts.
  function orfs(dna) {
    const found=[];
    for (const strand of ['+', '-']) {
      const seq = strand==='+' ? dna : reverseComplement(dna);
      for (let f=0; f<3; f++) {
        const starts=[];
        for (let i=f; i+2<seq.length; i+=3) {
          const codon=seq.slice(i,i+3);
          if (codon==='ATG') starts.push(i);
          if (code[codon]!=='*') continue;
          for (const start of starts) {
            const from=strand==='+' ? start+1 : seq.length-start;
            const to=strand==='+' ? i+3 : seq.length-i-2;
            found.push({frame:strand+(f+1),from,to,stop:codon,length:(i-start)/3,
              sequence:seq.slice(start,i+3)});
          }
          starts.length=0;
        }
      }
    }
    return found.sort((a,b)=>b.length-a.length || a.from-b.from);
  }

  // Parse the entire FASTA before replacing any input. Headers stay plain text.
  function fasta(text, maxRecords=12, maxBases=MAX, keepInput=false) {
    const lines = text.trim().split(/\r\n?|\n/);
    const records=[];
    for (const raw of lines) {
      const line=raw.trim();
      if (!line) continue;
      if (line.startsWith('>')) {
        if (records.length>=maxRecords) throw Error('Use at most '+maxRecords+' FASTA records here.');
        const name=line.slice(1).trim();
        if (!name) throw Error('Each FASTA header needs a name after >.');
        records.push({name:name.slice(0,100),sequence:''});
      } else {
        if (!records.length) throw Error('Start each FASTA record with > and a name.');
        records.at(-1).sequence+=line;
      }
    }
    if (!records.length) throw Error('Enter a FASTA record.');
    return records.map(({name,sequence},index)=>{
      try {
        const dna=normalize(sequence,maxBases);
        if (!dna) throw Error('This record is empty.');
        return keepInput ? {name,dna,input:/U/i.test(sequence)?rna(dna):dna} : {name,dna};
      } catch (e) { throw Error('Record '+(index+1)+'. '+e.message); }
    });
  }

  // Needleman–Wunsch and Smith–Waterman with a linear gap penalty.
  // Keep just two score rows and a byte per traceback direction.
  function align(a,b,mode='global') {
    if (!['global','local','position'].includes(mode)) throw Error('Choose an alignment method.');
    if (a.length>MAX || b.length>MAX) throw Error('Sequences are too long to align.');
    if (mode==='position') {
      if (a.length!==b.length) throw Error('Position matching requires equal lengths.');
      return summarize(a,b,0,0,mode);
    }
    const local=mode==='local', m=a.length, n=b.length, w=n+1;
    const path=new Uint8Array((m+1)*w);
    let prev=new Int32Array(w), row=new Int32Array(w);
    let high=0, endI=0, endJ=0;
    if (!local) for(let j=1;j<=n;j++){prev[j]=-2*j; path[j]=3;}
    for (let i=1;i<=m;i++) {
      row[0]=local?0:-2*i;
      if (!local) path[i*w]=2;
      for (let j=1;j<=n;j++) {
        const diag=prev[j-1]+(a[i-1]===b[j-1]?2:-1);
        const up=prev[j]-2, left=row[j-1]-2;
        const value=Math.max(diag,up,left);
        if (local && value<=0) {row[j]=0; continue;}
        row[j]=value;
        const direction=value===diag ? 1 : value===up ? 2 : 3;
        // Store an extra bit for ties on the actual traceback path.
        const tied=(diag===value)+(up===value)+(left===value)>1;
        path[i*w+j]=direction | (tied?4:0);
        if (local && value>high) {high=value; endI=i; endJ=j;}
      }
      [prev,row]=[row,prev];
    }
    let i=local?endI:m, j=local?endJ:n;
    const x=[],y=[];
    let tied=false;
    while(path[i*w+j]) {
      const step=path[i*w+j], dir=step & 3;
      if (step & 4) tied=true;
      x.push(dir===3 ? '-' : a[--i]);
      y.push(dir===2 ? '-' : b[--j]);
    }
    return summarize(x.reverse().join(''), y.reverse().join(''), i, j, mode,tied);
  }

  function summarize(top,bottom,startA,startB,mode,tied=false) {
    const columns=[];
    let i=startA, j=startB, matches=0, gaps=0;
    for (let k=0;k<top.length;k++) {
      const a=top[k], b=bottom[k];
      const kind=a===b?'Match':a==='-'?'Insertion':b==='-'?'Deletion':'Substitution';
      if (kind==='Match') matches++;
      if (a==='-' || b==='-') gaps++;
      columns.push({a,b,i:a==='-'?null:++i,j:b==='-'?null:++j,kind});
    }
    const length=top.length,differences=length-matches;
    return {mode,top,bottom,columns,length,matches,gaps,differences,tied,
      identity:length?matches/length:null,score:2*matches-differences-gaps,
      startA:startA+1,endA:i,startB:startB+1,endB:j};
  }

  function fetchURL(accession,start,stop) {
    const id=accession.trim().toUpperCase();
    if (!/^[A-Z]{1,6}_?[A-Z]{0,5}[0-9]{3,14}(?:\.[0-9]{1,5})?$/.test(id)) {
      throw Error('Enter one nucleotide accession, including its version if available.');
    }
    if (!Number.isSafeInteger(start) || !Number.isSafeInteger(stop) || start<1 || stop<start ||
        stop-start+1>MAX) throw Error('Choose a positive, inclusive range of up to '+MAX+' bases.');
    const query=new URLSearchParams({db:'nuccore',id,rettype:'fasta',retmode:'text',
      seq_start:start,seq_stop:stop,tool:'genecompare'});
    return 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+query;
  }

  // UPGMA. Average over all cross-cluster leaf pairs, not over child nodes.
  function tree(records) {
    if (records.length<2 || records.length>12) throw Error('Use 2 to 12 FASTA records.');
    if (records.some(r=>!r.dna || r.dna.length>1000)) throw Error('Use 1 to 1,000 bases per tree record.');
    const distances=records.map(()=>records.map(()=>0));
    for (let i=0;i<records.length;i++) for (let j=i+1;j<records.length;j++) {
      const a=records[i].dna, b=records[j].dna;
      // Canonical order resolves traceback ties consistently if records are reordered.
      distances[i][j]=distances[j][i]=1-(a<=b?align(a,b):align(b,a)).identity;
    }
    const groups=records.map((record,i)=>({members:[i], height:0, name:record.name}));
    while (groups.length>1) {
      let best=Infinity, x, y;
      for (let i=0;i<groups.length;i++) for (let j=i+1;j<groups.length;j++) {
        const a=groups[i].members, b=groups[j].members;
        let total=0;
        for (const u of a) for (const v of b) total+=distances[u][v];
        const distance=total/(a.length*b.length);
        if(distance<best){best=distance; x=i; y=j;}
      }
      const left=groups[x], right=groups[y];
      groups.splice(y,1);
      groups[x]={members:left.members.concat(right.members),left,right,height:best/2};
    }
    function newick(node,parent) {
      const label=node.left ? '('+newick(node.left,node)+','+newick(node.right,node)+')'
        : "'"+(node.members[0]+1)+'_'+node.name.replaceAll("'","''")+"'";
      return label+(parent?':'+Math.max(0,parent.height-node.height).toFixed(6):';');
    }
    return {root:groups[0], distances, newick:newick(groups[0])};
  }

  // Count whole-sequence events separately from alignment columns and codon groups.
  function mutationCounts(global) {
    if (global.mode!=='global') throw Error('Use an end-to-end alignment for mutation counts.');
    const counts={substitutions:0, insertions:0, deletions:0};
    let previous=null;
    for(const {kind} of global.columns) {
      if (kind==='Substitution') counts.substitutions++;
      if (kind!==previous && kind==='Insertion') counts.insertions++;
      if (kind!==previous && kind==='Deletion') counts.deletions++;
      previous=kind;
    }
    return {...counts, total:counts.substitutions+counts.insertions+counts.deletions};
  }

  function analyzeSequence(dna,frame,strand='coding') {
    const coding=asCoding(dna,strand);
    return {coding,stats:composition(dna),translated:translate(coding,frame),regions:orfs(coding)};
  }

  // A two-leaf UPGMA tree has one join at half the full alignment distance.
  function pairTree(global) {
    if (global.mode!=='global' || global.identity===null) throw Error('A full pair is required.');
    const d=1-global.identity;
    return {root:{members:[0,1],height:d/2,
      left:{members:[0],name:'Reference',height:0},right:{members:[1],name:'Sample',height:0}},
      distances:[[0,d],[d,0]]};
  }


  return {MAX, asCoding, analyzeSequence, mutationCounts, pairTree, fetchURL, tree, align, range, impacts, orfs, fasta, bases, names, code, normalize, complement, reverseComplement, rna, translate, composition};
})();
if (typeof module !== 'undefined') module.exports = Bio;
