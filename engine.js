'use strict';

// Only the packaged runtime and project sources are executable. All user
// input, including FASTA headers, crosses the boundary as plain JSON data.
async function loadAnalysis() {
  const {files, loader, wasm, traceback} = globalThis.geneComparePython;
  let mp;
  if (typeof window === 'undefined') {
    const {loadMicroPython} = await import('@micropython/micropython-webassembly-pyscript');
    mp = await loadMicroPython({heapsize: 16 * 1024 * 1024, pystack: 8192});
  } else {
    // Blob URLs also work when opening the downloaded site over file://.
    const script = URL.createObjectURL(new Blob([loader], {type:'text/javascript'}));
    const bytes = Uint8Array.from(atob(wasm), c => c.charCodeAt(0));
    const url = URL.createObjectURL(new Blob([bytes], {type:'application/wasm'}));
    try {
      const {loadMicroPython} = await import(script);
      mp = await loadMicroPython({url, heapsize: 16 * 1024 * 1024, pystack: 8192});
    } finally {
      URL.revokeObjectURL(script);
      URL.revokeObjectURL(url);
    }
  }

  for (const [name, source] of Object.entries(files)) mp.FS.writeFile('/'+name, source);
  mp.globals.set('compiled_trace', (a, b, local) => {
    const width = b.length + 1;
    return JSON.stringify(traceback(a, b, local, new Uint8Array((a.length+1)*width),
      new Int32Array(width), new Int32Array(width)));
  });
  mp.runPython(files['bridge.py']);
  const call = mp.globals.get('call');
  const {methods, ...api} = JSON.parse(mp.globals.get('describe')());
  for (const method of methods) {
    api[method] = (...args) => {
      const result = JSON.parse(call(method, JSON.stringify(args)));
      if ('error' in result) throw new Error(result.error);
      return result.value;
    };
  }
  api.fetchURL = fetchURL;
  return api;
}

function fetchURL(accession,start,stop) {
  const MAX = this.MAX;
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

if (typeof module !== 'undefined') module.exports = loadAnalysis;
