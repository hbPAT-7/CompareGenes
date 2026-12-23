"""Local sequence comparisons shared by CPython and the browser dashboard.

Input positions and report columns are one-based. Internal offsets are
zero-based. All functions use plain Python values and perform no network I/O.
"""

from alignment import traceback

MAX = 2000
BASES = "ACGT"
PAIRS = {"A": "T", "C": "G", "G": "C", "T": "A"}
NAMES = {
    "A": "Alanine", "C": "Cysteine", "D": "Aspartic acid", "E": "Glutamic acid",
    "F": "Phenylalanine", "G": "Glycine", "H": "Histidine", "I": "Isoleucine",
    "K": "Lysine", "L": "Leucine", "M": "Methionine", "N": "Asparagine",
    "P": "Proline", "Q": "Glutamine", "R": "Arginine", "S": "Serine",
    "T": "Threonine", "V": "Valine", "W": "Tryptophan", "Y": "Tyrosine", "*": "Stop",
}
# NCBI standard code, indexed in T, C, A, G order at each position.
_LETTERS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_TRIPLETS = (a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG")
CODE = dict(zip(_TRIPLETS, _LETTERS))


def normalize(text, limit=MAX):
    text = "".join(text.split()).upper()
    if len(text) > limit:
        raise ValueError("Use up to %d bases per sequence." % limit)
    for i, base in enumerate(text):
        if base not in "ACGTU":
            raise ValueError("Invalid base at position %d. Use A, C, G and either T or U." % (i + 1))
    if "T" in text and "U" in text:
        raise ValueError("Use T for DNA or U for RNA in one sequence. Do not mix them.")
    return text.replace("U", "T")


def complement(dna):
    return "".join(PAIRS[b] for b in dna)


def reverse_complement(dna):
    return "".join(reversed(complement(dna)))


def as_coding(dna, strand="coding"):
    if strand == "coding":
        return dna
    if strand != "template":
        raise ValueError("Choose coding or template DNA.")
    if "U" in dna:
        raise ValueError("Template DNA uses T. For mRNA with U, choose Coding DNA.")
    # Template letters are already displayed from 3' to 5'.
    return complement(dna)


def rna(dna, strand="coding"):
    return as_coding(dna, strand).replace("T", "U")


def composition(dna):
    counts = {b: dna.count(b) for b in BASES}
    return {"counts": counts, "gc": (counts["G"] + counts["C"]) / len(dna) if dna else 0}


def translate(text, frame=1):
    dna = normalize(text)
    if frame not in (1, 2, 3):
        raise ValueError("Choose frame 1, 2 or 3.")
    codons, usage, protein = [], {}, []
    stop = None
    i = frame - 1
    while i + 2 < len(dna):
        triplet = dna[i:i + 3]
        aa = CODE[triplet]
        codons.append({"start": i + 1, "triplet": triplet, "aa": aa})
        usage[triplet] = usage.get(triplet, 0) + 1
        i += 3
        if aa == "*":
            stop = i - 2
            break
        protein.append(aa)
    return {"codons": codons, "usage": usage, "protein": "".join(protein),
            "stop": stop, "remaining": max(0, len(dna) - i)}


def orfs(dna):
    """Each start, including a nested one, closes at its first in-frame stop."""
    found = []
    for strand, seq in (("+", dna), ("-", reverse_complement(dna))):
        for offset in range(3):
            starts = []
            for i in range(offset, len(seq) - 2, 3):
                codon = seq[i:i + 3]
                if codon == "ATG":
                    starts.append(i)
                if CODE[codon] != "*":
                    continue
                for start in starts:
                    found.append({
                        "frame": strand + str(offset + 1), "stop": codon,
                        "from": start + 1 if strand == "+" else len(seq) - start,
                        "to": i + 3 if strand == "+" else len(seq) - i - 2,
                        "length": (i - start) // 3, "sequence": seq[start:i + 3],
                    })
                starts = []
    return sorted(found, key=lambda item: (-item["length"], item["from"]))


def analyze_sequence(dna, frame=1, strand="coding"):
    coding = as_coding(dna, strand)
    return {"coding": coding, "stats": composition(dna), "translated": translate(coding, frame),
            "regions": orfs(coding)}


def fasta(text, max_records=12, max_bases=MAX, keep_input=False):
    """Validate all records before the UI commits an import. Preserve full labels."""
    records = []
    for raw in text.replace("\r", "\n").split("\n"):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if len(records) >= max_records:
                raise ValueError("Use at most %d FASTA records here." % max_records)
            name = line[1:].strip()
            if not name:
                raise ValueError("Each FASTA header needs a name after >.")
            records.append((name, []))
        elif not records:
            raise ValueError("Start each FASTA record with > and a name.")
        else:
            records[-1][1].append(line)
    if not records:
        raise ValueError("Enter a FASTA record.")
    result = []
    for index, (name, parts) in enumerate(records):
        sequence = "".join(parts)
        try:
            dna = normalize(sequence, max_bases)
            if not dna:
                raise ValueError("This record is empty.")
        except ValueError as error:
            raise ValueError("Record %d. %s" % (index + 1, error))
        item = {"name": name, "dna": dna}
        if keep_input:
            item["input"] = rna(dna) if "U" in sequence.upper() else dna
        result.append(item)
    return result


def _trace(a, b, local):
    width = len(b) + 1
    return traceback(a, b, local, bytearray((len(a) + 1) * width), [0] * width, [0] * width)


def align(a, b, mode="global"):
    if mode not in ("global", "local", "position"):
        raise ValueError("Choose an alignment method.")
    if max(len(a), len(b)) > MAX:
        raise ValueError("Sequences are too long to align.")
    if mode == "position":
        if len(a) != len(b):
            raise ValueError("Position matching requires equal lengths.")
        top, bottom, i, j, tied = a, b, 0, 0, False
    else:
        top, bottom, i, j, tied = _trace(a, b, mode == "local")
    start_a, start_b = i + 1, j + 1
    columns = []
    matches = gaps = 0
    for x, y in zip(top, bottom):
        if x == y:
            kind = "Match"
            matches += 1
        elif x == "-":
            kind = "Insertion"
        elif y == "-":
            kind = "Deletion"
        else:
            kind = "Substitution"
        if x == "-" or y == "-":
            gaps += 1
        i += int(x != "-")
        j += int(y != "-")
        columns.append({"a": x, "b": y, "kind": kind, "i": i if x != "-" else None,
                        "j": j if y != "-" else None})
    length = len(top)
    differences = length - matches
    return {
        "mode": mode, "top": top, "bottom": bottom, "columns": columns, "length": length,
        "matches": matches, "gaps": gaps, "differences": differences, "tied": tied,
        "identity": matches / length if length else None, "score": 2 * matches - differences - gaps,
        "startA": start_a, "startB": start_b, "endA": i, "endB": j,
    }


def mutation_counts(alignment):
    if alignment["mode"] != "global":
        raise ValueError("Use an end-to-end alignment for mutation counts.")
    counts = {"substitutions": 0, "insertions": 0, "deletions": 0}
    previous = None
    for column in alignment["columns"]:
        kind = column["kind"]
        if kind == "Substitution":
            counts["substitutions"] += 1
        elif kind != previous and kind in ("Insertion", "Deletion"):
            counts[kind.lower() + "s"] += 1
        previous = kind
    counts["total"] = sum(counts.values())
    return counts


def interval(start, end):
    return str(start) if start == end else "%d–%d" % (start, end)


def _gap(a, b, k, end, i, outside):
    insert = a[k] == "-"
    n = end - k
    if insert:
        where = ("After %d" % i) if i else "Before 1"
        change = "– → " + b[k:end]
    else:
        where = interval(i + 1, i + n)
        change = a[k:end] + " → –"
    if outside:
        effect = "Outside the selected coding interval. Check the frame and sequence boundaries."
    elif n % 3:
        effect = "Frameshift if coding. Downstream codon boundaries shift."
    else:
        unit = "length" if n == 3 else "lengths"
        effect = "In-frame length change. The gap spans %d whole codon %s." % (n // 3, unit)
    return {"where": where, "columns": list(range(k, end)), "change": change,
            "kind": "Insertion" if insert else "Deletion", "detail": "%d nt" % n, "effect": effect}


def _effect(old, new, first):
    if old == "*" and new == "*":
        return "Stop retained", "Both codons signal termination."
    if old == "*":
        return "Stop lost", "Translation may continue past the reference stop."
    if new == "*":
        return "Nonsense", "An earlier stop may shorten the protein."
    if old == new:
        return "Synonymous", "The codon changes but encodes the same amino acid."
    message = "The amino acid changes. The effect on protein function is unknown."
    if first and old == "M":
        message += " If this is the start codon, initiation may also change."
    return "Missense", message


def _substitutions(start, edits, positions, a, b, offset, strand, end_a, end_b):
    # A substitution group may straddle a gap or a coding boundary.
    event = {
        "columns": [k for i, j, k in edits],
        "where": ", ".join(str(i + 1) for i, j, k in edits),
        "change": ", ".join(a[i] + " → " + b[j] for i, j, k in edits),
        "detail": "—", "kind": "Unclassified",
    }
    other = positions.get(start)
    if start < offset or any(j < offset for i, j, k in edits):
        event["effect"] = "Before the selected frame."
    elif any(i >= end_a or j >= end_b for i, j, k in edits):
        event["effect"] = "Beyond the first stop in one or both sequences."
    elif start + 2 >= len(a):
        event["effect"] = "Incomplete reference codon."
    elif (other is None or other < offset or (other - offset) % 3 or
          positions.get(start + 1) != other + 1 or positions.get(start + 2) != other + 2):
        event["effect"] = "A gap disrupts this codon or shifts its frame. Check the translated products."
    else:
        x, y = a[start:start + 3], b[other:other + 3]
        old, new = CODE[as_coding(x, strand)], CODE[as_coding(y, strand)]
        event["kind"], event["effect"] = _effect(old, new, start == offset)
        event["amino"] = NAMES[old] + " → " + NAMES[new]
        event["detail"] = x + " → " + y
        event["codons"] = [
            {"dna": dna, "rna": rna(dna, strand), "number": (pos - offset) // 3 + 1,
             "position": pos + 1, "name": NAMES[aa]}
            for dna, pos, aa in ((x, start, old), (y, other, new))
        ]
    return event


def impacts(alignment, frame=1, strand="coding"):
    """Group substitutions by reference codon and gaps by continuous runs."""
    top, bottom = alignment["top"], alignment["bottom"]
    a, b = top.replace("-", ""), bottom.replace("-", "")
    stop_a = translate(as_coding(a, strand), frame)["stop"]
    stop_b = translate(as_coding(b, strand), frame)["stop"]
    end_a = stop_a + 2 if stop_a else len(a)
    end_b = stop_b + 2 if stop_b else len(b)
    offset = frame - 1
    events, groups, positions = [], {}, {}
    i = j = k = 0
    while k < len(top):
        if top[k] == "-" or bottom[k] == "-":
            insert = top[k] == "-"
            gapped = top if insert else bottom
            end = k + 1
            while end < len(gapped) and gapped[end] == "-":
                end += 1
            outside = i < offset or j < offset or (stop_a and i >= end_a) or (stop_b and j >= end_b)
            events.append(_gap(top, bottom, k, end, i, outside))
            if insert:
                j += end - k
            else:
                i += end - k
            k = end
            continue
        positions[i] = j
        if top[k] != bottom[k]:
            start = i - (i - offset) % 3 if i >= offset else -1
            if start not in groups:
                groups[start] = []
                events.append(start)
            groups[start].append((i, j, k))
        i += 1
        j += 1
        k += 1
    return [
        _substitutions(e, groups[e], positions, a, b, offset, strand, end_a, end_b)
        if isinstance(e, int) else e for e in events
    ]


def _leaf(index, name):
    return {"members": [index], "name": name, "height": 0}


def _join(left, right, distance):
    return {"members": left["members"] + right["members"], "left": left, "right": right,
            "height": distance / 2}


def pair_tree(alignment):
    if alignment["mode"] != "global" or alignment["identity"] is None:
        raise ValueError("A full pair is required.")
    d = 1 - alignment["identity"]
    return {"root": _join(_leaf(0, "Reference"), _leaf(1, "Sample"), d),
            "distances": [[0, d], [d, 0]]}


def _newick(node, parent=None):
    if "left" in node:
        label = "(" + _newick(node["left"], node) + "," + _newick(node["right"], node) + ")"
    else:
        label = "'%d_%s'" % (node["members"][0] + 1, node["name"].replace("'", "''"))
    if parent is None:
        return label + ";"
    return label + ":%.6f" % max(0, parent["height"] - node["height"])


def tree(records):
    """UPGMA with average distance over every pair of leaves in the two groups."""
    n = len(records)
    if not 2 <= n <= 12:
        raise ValueError("Use 2 to 12 FASTA records.")
    if any(not 1 <= len(record["dna"]) <= 1000 for record in records):
        raise ValueError("Use 1 to 1,000 bases per tree record.")
    distances = [[0] * n for _ in records]
    for i in range(n):
        for j in range(i + 1, n):
            # Keep traceback ties consistent when records are reordered.
            a, b = sorted((records[i]["dna"], records[j]["dna"]))
            x, y, _, _, _ = _trace(a, b, False)
            matches = sum(1 for u, v in zip(x, y) if u == v)
            distances[i][j] = distances[j][i] = 1 - matches / len(x)
    groups = [_leaf(i, record["name"]) for i, record in enumerate(records)]
    while len(groups) > 1:
        best = 2
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                a, b = groups[i]["members"], groups[j]["members"]
                total = sum(distances[u][v] for u in a for v in b)
                distance = total / (len(a) * len(b))
                if distance < best:
                    best, first, second = distance, i, j
        groups[first] = _join(groups[first], groups.pop(second), best)
    return {"root": groups[0], "distances": distances, "newick": _newick(groups[0])}
