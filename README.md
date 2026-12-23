# barcode-leakage-audit

Counts how many queries of a sequence benchmark already have a copy of
themselves in the reference set, in four classes instead of one.

    python leakage_audit.py --references refs.fasta --queries queries.fasta \
        --labels labels.tsv --out report.json --flagged-out flagged.tsv
    python leakage_audit.py --self-test

One file, Python 3.9 or later, numpy 1.20 or later. No model, no aligner, no GPU.

## Without installing it

The same file answers at `POST https://silentoperon.com/v1/benchmark/leakage`
for a benchmark of up to 5,000 records a side, with the two FASTA files sent
as text. Every answer carries the version and the SHA-256 of the file that
ran, so it can be held against this repository:

    shasum -a 256 leakage_audit.py

The fields are described at https://silentoperon.com/docs#leakage. A key is
free at https://silentoperon.com/key. For anything larger, run the file here.

## What it looks for

A benchmark that asks "which reference is this query nearest to" or "is this
query from a known group or a new one" only measures generalisation when the
query is not itself among the references. The common check compares strings.
That finds the first row of this table and none of the other three.

| class | what it is | how it is found |
|---|---|---|
| `exact` | the query string equals a reference | dictionary lookup |
| `reverse_complement` | the same molecule read from the other strand | lookup of the reverse complement |
| `contained` | one sequence is a substring of the other, on either strand: the same read trimmed to another length | substring search |
| `near` | a few substitutions apart | share of the query's canonical 32-mers found in one reference, 0.90 or more |

Everything else is `clean`. Each query gets one class, the first that applies
in the order above.

## The example

`example/` holds 12 random references of 480 bases and 12 queries built from
them, so every answer is known in advance.

```
$ python leakage_audit.py --references example/references.fasta \
    --queries example/queries.fasta --labels example/labels.tsv \
    --flagged-out example/flagged.tsv
12 references, 12 queries, k=32
5 of 12 queries (41.67%) are flagged: 2 exact, 1 reverse-complement, 1 contained, 1 near at >= 90% shared canonical 32-mers. A byte comparison finds 2 of them and misses 3.
  exact                       2   known 1  novel 1
  reverse_complement          1   known 1  novel 0
  contained                   1   known 1  novel 0
  near                        1   known 1  novel 0
  clean                       7   known 2  novel 5
```

```
$ column -t example/flagged.tsv
query               class               shared_kmers  nearest_reference
known_exact         exact               1.0           ref00
known_other_strand  reverse_complement  1.0           ref01
known_trimmed       contained           1.0           ref02
known_one_sub       near                0.9443        ref03
novel_exact         exact               1.0           ref06
```

Two of the queries that came out `clean` are copies as well, and the example
keeps them in on purpose:

| query | substitutions | shared 32-mers | class at 0.90 |
|---|---|---|---|
| `known_one_sub` | 1 | 0.9443 | near |
| `novel_two_subs` | 2 | 0.8575 | clean |
| `known_three_subs` | 3 | 0.7862 | clean |
| `known_relative` | 40 | 0.0757 | clean |

One substitution removes up to 32 of a read's 32-mers, so at 480 bases the
share drops by about seven points per substitution. A threshold of 0.90
catches one and lets two through.

## Read the ladder, not the threshold

Because of that, the report does not rest on 0.90. It counts the queries at or
above six thresholds, 0.80 to 1.00, and gives a histogram of the share in
steps of 0.05. For the example:

```
"shared_kmer_ladder": {
  "0.80": {"n": 2, "known": 1, "novel": 1},
  "0.90": {"n": 1, "known": 1, "novel": 0},
  "0.95": {"n": 0, "known": 0, "novel": 0},
  ...
```

The ladder leaves out the `exact`, `reverse_complement` and `contained`
queries, which are counted in their own classes. Where to cut is a judgment
about the benchmark: on a marker gene, two specimens of one species can share
most of their 32-mers without being the same read.

## Count per side

With `--labels`, every class is split into known and novel. The two sides
push a score in opposite directions. A known-side query that has its own copy
among the references is a correct positive that cost nothing, and it raises
an AUC. A novel-side query with a copy among the references looks known, is
scored as a wrong positive, and lowers it. A total over both sides does not
tell you which way the benchmark's number is off, or whether the two effects
cancel.

The report also gives the share of known queries before and after the flagged
ones are set aside (`balance`). In the example it goes from 0.50 to 0.29.
Removing flagged rows changes the make-up of the test as well as its size, so
a score on the remaining rows is a score on a different test.

## Input

| argument | format |
|---|---|
| `--references`, `--queries` | FASTA, plain or `.gz`. The id is the header up to the first space. Case is ignored. |
| `--labels` | optional TSV, `query id <TAB> 1` for known or `0` for novel |
| `--k` | k-mer length, 1 to 32, default 32 |
| `--near` | share that counts as `near`, default 0.90 |

A k-mer that contains anything other than A, C, G or T is left out of the
count on both sides.

## Output

`--out` writes a JSON report: counts per class, per class and side, the
ladder, the histogram, the balance, and the first 20 flagged rows.
`--flagged-out` writes every flagged query with its class, its share and the
reference it shares most with.

## The self-test

`--self-test` builds six references and six queries with one case of each
class and two unrelated queries, runs the audit on them in memory and again
through a gzipped FASTA with lower-case and wrapped lines, and exits 1 if any
count is off.

```
$ python leakage_audit.py --self-test
self-test: passed
  expected {'exact': 1, 'reverse_complement': 1, 'contained': 1, 'near': 1, 'clean': 2}
  got      {'exact': 1, 'reverse_complement': 1, 'contained': 1, 'near': 1, 'clean': 2}
```

## Limits

- The 32-mer share is one-sided. A high share means two sequences are nearly
  identical. A low share does not mean they are unrelated: 40 substitutions
  spread over 480 bases leave 0.08.
- Insertions and deletions are not handled apart from their effect on the
  k-mers around them.
- `contained` is exact substring matching. A trimmed read with one
  substitution is reported as `near`, or as `clean` if it is short.
- A query shorter than `k` has no k-mers and can only be `exact`,
  `reverse_complement` or `contained`.
- All reference k-mers are held in memory: about 12 bytes per distinct k-mer
  per reference.
- A query shorter than `k`, or one with no k-mer made of A, C, G and T only,
  is searched for in the whole reference text, which is slow when there are
  many of them. Every other query is only compared with the references that
  hold all of its k-mers.
- The tool counts. A flagged pair can be intended, and whether to remove it
  is for whoever owns the benchmark.

## Licence

Apache-2.0.
