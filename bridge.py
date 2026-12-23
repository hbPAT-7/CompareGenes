"""Small, explicit JSON interface for the two browser views."""

import json
import sys
import biology as bio


def browser_trace(a, b, local):
    # The host runs a compiled copy of alignment.traceback with typed buffers.
    return json.loads(compiled_trace(a, b, local))


bio._trace = browser_trace
METHODS = {
    "normalize": bio.normalize, "complement": bio.complement,
    "reverseComplement": bio.reverse_complement, "rna": bio.rna,
    "asCoding": bio.as_coding, "composition": bio.composition,
    "translate": bio.translate, "orfs": bio.orfs, "fasta": bio.fasta,
    "analyzeSequence": bio.analyze_sequence, "align": bio.align,
    "mutationCounts": bio.mutation_counts, "impacts": bio.impacts,
    "tree": bio.tree, "pairTree": bio.pair_tree, "range": bio.interval,
}


def describe():
    return json.dumps({"runtime": sys.implementation.name, "names": bio.NAMES,
                       "code": bio.CODE, "MAX": bio.MAX, "bases": bio.BASES,
                       "methods": list(METHODS)})


def call(method, payload):
    try:
        value = METHODS[method](*json.loads(payload))
        return json.dumps({"value": value})
    except ValueError as error:
        return json.dumps({"error": str(error)})
