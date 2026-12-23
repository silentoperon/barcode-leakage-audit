"""Count the four ways a benchmark query can already sit in its reference set.

A nearest-reference benchmark tests generalisation only if no query has a copy
of itself among the references. The usual check is whether a query is
byte-identical to a reference. That finds one of four ways the same molecule
can be on both sides:

  exact               the query string equals a reference string
  reverse_complement  the query equals a reference read from the other strand
  contained           one is a substring of the other: the same read trimmed
                      to a different length
  near                they differ by a few substitutions, measured as the
                      share of the query's canonical k-mers found in one
                      reference

Input is two FASTA files and, optionally, a label per query (1 = known,
0 = novel). Output is a JSON report, a TSV of every flagged query, and a
summary on the terminal. No model, no aligner, no dependency besides numpy.

The tool counts. It does not edit a benchmark and it does not say a flagged
pair is wrong.

    python leakage_audit.py --references refs.fasta --queries queries.fasta \\
        --labels labels.tsv --out report.json --flagged-out flagged.tsv
    python leakage_audit.py --self-test
"""
import argparse
import gzip
import io
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

__version__ = "1.0.1"

K = 32
NEAR = 0.90
LADDER = (0.80, 0.90, 0.95, 0.98, 0.99, 1.00)
CLASSES = ("exact", "reverse_complement", "contained", "near", "clean")
# Every byte that is not one of the four bases maps to 255, so nothing else
# in a file can be counted as a base.
ENCODE = bytearray([255]) * 256
for _base, _code in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    ENCODE[_base] = _code
ENCODE = bytes(ENCODE)
COMPLEMENT = bytes.maketrans(b"ACGTacgtNn", b"TGCAtgcaNn")


def parse_fasta(lines):
    """Names and sequences from the lines of a FASTA file, as bytes. Upper
    case. The name is the header up to the first space; a header with
    nothing on it gives an empty name. Lines before the first header are
    skipped."""
    names, seqs, name, parts = [], [], None, []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line[:1] == b">":
            if name is not None:
                names.append(name)
                seqs.append(b"".join(parts).upper())
            words = line[1:].split()
            name = words[0].decode("utf-8", "replace") if words else ""
            parts = []
        elif name is not None:
            parts.append(line)
    if name is not None:
        names.append(name)
        seqs.append(b"".join(parts).upper())
    return names, seqs


def read_fasta(path):
    """Names and sequences from a FASTA file, gzipped or not."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as fh:
        return parse_fasta(fh)


def reverse_complement(s):
    return s.translate(COMPLEMENT)[::-1]


def canonical_kmers(s, k=K):
    """Unique canonical k-mers as uint64. A k-mer holding anything other
    than A, C, G or T is dropped."""
    a = np.frombuffer(s.translate(ENCODE, b"\r\n\t "), dtype=np.uint8)
    if len(a) < k:
        return np.empty(0, dtype=np.uint64)
    valid = a <= 3
    code = np.where(valid, a, 0).astype(np.uint64)
    windows = np.lib.stride_tricks.sliding_window_view(code, k)
    whole = np.lib.stride_tricks.sliding_window_view(valid, k).all(axis=1)
    power = np.uint64(4) ** np.arange(k - 1, -1, -1, dtype=np.uint64)
    forward = (windows * power).sum(axis=1, dtype=np.uint64)
    back = ((np.uint64(3) - windows[:, ::-1]) * power).sum(
        axis=1, dtype=np.uint64)
    return np.unique(np.minimum(forward, back)[whole])


def build_index(seqs, k=K):
    """Sorted table of (k-mer, reference row) over all references."""
    kmers, owners = [], []
    for i, s in enumerate(seqs):
        km = canonical_kmers(s, k)
        if len(km):
            kmers.append(km)
            owners.append(np.full(len(km), i, dtype=np.int32))
    if not kmers:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.int32)
    table = np.concatenate(kmers)
    owner = np.concatenate(owners)
    order = np.argsort(table, kind="stable")
    return table[order], owner[order]


def shared_counts(query_kmers, table, owner, n_ref):
    """For every reference, how many of the query's k-mers it holds. None
    when nothing is shared with any of them."""
    if len(query_kmers) == 0 or len(table) == 0:
        return None
    left = np.searchsorted(table, query_kmers, side="left")
    right = np.searchsorted(table, query_kmers, side="right")
    hits = [owner[a:b] for a, b in zip(left, right) if b > a]
    if not hits:
        return None
    return np.bincount(np.concatenate(hits), minlength=n_ref)


def best_share(query_kmers, table, owner, n_ref):
    """The reference sharing most k-mers with the query, and the share of
    the query's k-mers found in it. Nothing shared gives (-1, 0.0)."""
    count = shared_counts(query_kmers, table, owner, n_ref)
    if count is None:
        return -1, 0.0
    best = int(np.argmax(count))
    return best, float(count[best]) / len(query_kmers)


def read_tsv(path):
    out = {}
    if path is None:
        return out
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 2 and cols[0]:
                out[cols[0]] = cols[1]
    return out


def audit(ref_names, refs, query_names, queries, labels=None, k=K,
          near=NEAR, progress=None):
    """Classify every query and return the report as a dict, with the
    per-query rows under the key "rows"."""
    exact = {s: i for i, s in enumerate(refs)}
    flipped = {reverse_complement(s): i for i, s in enumerate(refs)}
    joined = b"\x00".join(refs)
    table, owner = build_index(refs, k)

    cls, partner, share = [], [], []
    for i, s in enumerate(queries):
        if s in exact:
            cls.append("exact"); partner.append(exact[s]); share.append(1.0)
        elif s in flipped:
            cls.append("reverse_complement")
            partner.append(flipped[s]); share.append(1.0)
        else:
            kmers = canonical_kmers(s, k)
            count = shared_counts(kmers, table, owner, len(refs))
            best, frac = -1, 0.0
            if count is not None:
                best = int(np.argmax(count))
                frac = float(count[best]) / len(kmers)
            rc = reverse_complement(s)
            if len(kmers) == 0:
                # Nothing to go by: search the whole reference text.
                inside = s in joined or rc in joined
            else:
                # A query that lies inside a reference has every one of its
                # k-mers there, so only references that hold them all can
                # contain it. This gives the same answer as searching the
                # whole text and skips that search for every other query.
                inside = count is not None and any(
                    s in refs[j] or rc in refs[j]
                    for j in np.flatnonzero(count == len(kmers)).tolist())
            around = best >= 0 and (refs[best] in s or refs[best] in rc)
            if inside or around:
                cls.append("contained")
            elif frac >= near:
                cls.append("near")
            else:
                cls.append("clean")
            partner.append(best)
            share.append(round(frac, 4))
        if progress and (i + 1) % 2000 == 0:
            progress(i + 1, len(queries))

    cls = np.asarray(cls)
    share_arr = np.asarray(share, dtype=np.float64)
    count = {c: int((cls == c).sum()) for c in CLASSES}
    flagged = len(queries) - count["clean"]
    missed = (count["reverse_complement"] + count["contained"]
              + count["near"])

    report = {
        "tool": "leakage_audit", "version": __version__,
        "n_references": len(refs), "n_queries": len(queries),
        "n_reference_kmers": int(len(table)), "k": k,
        "near_threshold": near, "per_class": count,
        "n_flagged": int(flagged),
        "share_flagged": round(flagged / len(queries), 6),
        "missed_by_a_byte_comparison": int(missed),
    }

    lab = None
    if labels:
        lab = np.array([int(labels.get(n, -1)) for n in query_names])
        report["per_class_per_side"] = {
            c: {"known": int(((cls == c) & (lab == 1)).sum()),
                "novel": int(((cls == c) & (lab == 0)).sum()),
                "unlabelled": int(((cls == c) & (lab < 0)).sum())}
            for c in CLASSES}
        has, clean = lab >= 0, cls == "clean"
        report["balance"] = {
            "share_known_all": round(float((lab[has] == 1).mean()), 6)
            if has.any() else None,
            "share_known_clean": round(
                float((lab[has & clean] == 1).mean()), 6)
            if (has & clean).any() else None}
        report["why_the_side_matters"] = (
            "A leaked known-side query is a free correct positive and "
            "raises an AUC. A leaked novel-side query is a free wrong "
            "positive and lowers it. The net effect is the balance of the "
            "two, so it has to be counted per side.")

    not_copy = ~np.isin(cls, ("exact", "reverse_complement", "contained"))
    ladder = {}
    for t in LADDER:
        above = not_copy & (share_arr >= t)
        row = {"n": int(above.sum())}
        if lab is not None:
            row["known"] = int((above & (lab == 1)).sum())
            row["novel"] = int((above & (lab == 0)).sum())
        ladder[f"{t:.2f}"] = row
    report["shared_kmer_ladder"] = ladder
    edges = np.arange(0, 1.05, 0.05)
    report["shared_kmer_histogram"] = {
        "edges": [round(x, 2) for x in edges.tolist()],
        "counts": np.histogram(share_arr[not_copy], bins=edges)[0].tolist()}
    report["summary"] = (
        f"{flagged} of {len(queries)} queries "
        f"({flagged / len(queries) * 100:.2f}%) are flagged: "
        f"{count['exact']} exact, {count['reverse_complement']} "
        f"reverse-complement, {count['contained']} contained, "
        f"{count['near']} near at >= {near:.0%} shared canonical "
        f"{k}-mers. A byte comparison finds {count['exact']} of them "
        f"and misses {missed}.")
    report["limits"] = (
        "The k-mer measure is one-sided: a high share is strong evidence "
        "that two sequences are nearly identical, a low share does not "
        "prove they differ. One substitution removes up to k k-mers, so "
        "read the ladder instead of trusting one threshold. A flagged pair "
        "may be intended; removing rows changes the balance of the draw.")
    report["rows"] = [
        {"query": query_names[i], "class": str(cls[i]),
         "shared_kmers": share[i],
         "nearest_reference": ref_names[partner[i]]
         if partner[i] >= 0 else None}
        for i in np.flatnonzero(cls != "clean").tolist()]
    return report


def self_test():
    """Six references and six queries with known answers. Returns 0 when
    every class is counted correctly, 1 otherwise."""
    rng = np.random.default_rng(7)

    def rand(n):
        return bytes(rng.choice(list(b"ACGT"), size=n).tolist())

    refs = [rand(400) for _ in range(6)]
    one_sub = bytearray(refs[3])
    one_sub[200] = ord("A") if one_sub[200] != ord("A") else ord("C")
    queries = {
        "q_exact": refs[0],
        "q_flipped": reverse_complement(refs[1]),
        "q_trimmed": refs[2][20:380],
        "q_one_substitution": bytes(one_sub),
        "q_unrelated_1": rand(400),
        "q_unrelated_2": rand(400),
    }
    want = {"exact": 1, "reverse_complement": 1, "contained": 1, "near": 1,
            "clean": 2}
    names = [f"r{i}" for i in range(6)]
    got = audit(names, refs, list(queries), list(queries.values()))
    ok = got["per_class"] == want
    by_name = {r["query"]: r["class"] for r in got["rows"]}
    ok = ok and by_name == {
        "q_exact": "exact", "q_flipped": "reverse_complement",
        "q_trimmed": "contained", "q_one_substitution": "near"}

    with tempfile.TemporaryDirectory() as d:
        rp, qp = Path(d) / "r.fasta", Path(d) / "q.fasta.gz"
        rp.write_bytes(b"".join(
            b">" + n.encode() + b"\n" + s + b"\n"
            for n, s in zip(names, refs)))
        with gzip.open(qp, "wb") as fh:
            for n, s in queries.items():
                fh.write(b">" + n.encode() + b" comment\n" + s[:200].lower()
                         + b"\n" + s[200:] + b"\n")
        rn, rs = read_fasta(rp)
        qn, qs = read_fasta(qp)
        ok = ok and audit(rn, rs, qn, qs)["per_class"] == want

    print("self-test:", "passed" if ok else "FAILED")
    print("  expected", want)
    print("  got     ", got["per_class"])
    return 0 if ok else 1


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--references", help="FASTA, may be gzipped")
    p.add_argument("--queries", help="FASTA, may be gzipped")
    p.add_argument("--labels",
                   help="TSV: query id <TAB> 1 for known, 0 for novel")
    p.add_argument("--k", type=int, default=K,
                   help="k-mer length, at most 32 (default %(default)s)")
    p.add_argument("--near", type=float, default=NEAR,
                   help="shared k-mer share that counts as near "
                        "(default %(default)s)")
    p.add_argument("--out", help="write the JSON report here")
    p.add_argument("--flagged-out",
                   help="write a TSV of every flagged query here")
    p.add_argument("--self-test", action="store_true",
                   help="run on a built-in case with known answers")
    p.add_argument("--version", action="version", version=__version__)
    a = p.parse_args(argv)

    if a.self_test:
        return self_test()
    if not a.references or not a.queries:
        p.error("--references and --queries are required")
    if not 1 <= a.k <= 32:
        p.error("--k must be between 1 and 32")

    ref_names, refs = read_fasta(a.references)
    query_names, queries = read_fasta(a.queries)
    print(f"{len(refs):,} references, {len(queries):,} queries, k={a.k}",
          flush=True)
    if not refs or not queries:
        raise SystemExit("one of the two files holds no sequence")

    report = audit(
        ref_names, refs, query_names, queries, read_tsv(a.labels), a.k,
        a.near,
        progress=lambda i, n: print(f"  {i:,}/{n:,}", flush=True))
    rows = report.pop("rows")
    report["references"] = str(a.references)
    report["queries"] = str(a.queries)
    report["examples"] = rows[:20]

    if a.flagged_out:
        with io.open(a.flagged_out, "w", encoding="utf-8") as fh:
            fh.write("query\tclass\tshared_kmers\tnearest_reference\n")
            for r in rows:
                fh.write(f"{r['query']}\t{r['class']}\t{r['shared_kmers']}"
                         f"\t{r['nearest_reference'] or ''}\n")
    if a.out:
        Path(a.out).write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8")

    print(report["summary"])
    for c in CLASSES:
        line = f"  {c:20s} {report['per_class'][c]:8,}"
        if "per_class_per_side" in report:
            s = report["per_class_per_side"][c]
            line += f"   known {s['known']:,}  novel {s['novel']:,}"
        print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
