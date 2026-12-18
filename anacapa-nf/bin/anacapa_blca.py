#!/usr/bin/env python3
"""
anacapa_blca.py -- Bowtie2-BLCA taxonomic assignment for Anacapa.

A rewrite of Anacapa_db/scripts/blca_from_bowtie.py (Jesse Gomer, adapted from
BLCA by Gao et al. 2017, https://github.com/qunfengdong/BLCA).

What is different from blca_from_bowtie.py
------------------------------------------
* Every filter is applied to every hit (the 2019 `if` vs `elif` bug made -b a
  no-op).
* Unmerged read pairs are classified on BOTH mates. A reference is a candidate
  only if the two mates align to it as a proper pair; identity, coverage and
  the bootstrap use the columns of both mates. (The old script kept only the
  sequence of whichever mate came first in the SAM file and counted the
  reference twice.)
* Query coverage is real coverage: the fraction of the query's bases inside the
  alignment. The old -l compared the length of the whole reference sequence to
  the query length.
* --region shared (default) scores every candidate on the query positions that
  all candidates cover, so a short reference is not out-voted by a longer one
  merely because it ends early. This matters most for unmerged pairs and for
  forward-only / reverse-only reads.
* --aligner sam (default) builds the alignment columns from bowtie2's own
  alignments (CIGAR + MD tag) instead of running MUSCLE on every query.
  --aligner muscle reproduces the old behaviour for comparison.
* The bootstrap is vectorised and seeded per query, so results are identical
  between runs and do not depend on how the input is split into chunks.
* --lineage consistent (default) picks each rank among the hits that agree with
  the ranks already chosen, so lineages are always internally consistent and
  confidence never increases toward species. --lineage independent is the old
  per-rank majority.
* Scores are named for what they do. The old code (inherited from BLCA) applied
  its "mismatch" value to gaps and its "gap" value to base substitutions; the
  defaults here (--substitution -2.0 --gap -2.5) reproduce that scoring.

Output
------
--out      Anacapa-compatible table: query, taxonomy, confidences, hits
           ("query<TAB>Unclassified" when nothing passes the filters).
--details  One row per query with the filter and scoring diagnostics.
"""

import argparse
import gzip
import os
import re
import subprocess
import sys
import zlib
from collections import defaultdict

import numpy as np

LEVELS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
NA_FORMS = {"", "na", "nan", "not available", "unknown"}

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|\^([A-Za-z]+)|([A-Za-z])")

# per-position alignment states in query coordinates
UNCOVERED, MATCH, SUB, INS = 0, 1, 2, 3

FLAG_PAIRED, FLAG_PROPER, FLAG_UNMAPPED, FLAG_REVERSE = 0x1, 0x2, 0x4, 0x10
FLAG_MATE1, FLAG_MATE2, FLAG_SECONDARY, FLAG_SUPPLEMENTARY = 0x40, 0x80, 0x100, 0x800


# --------------------------------------------------------------------------- #
# input parsing
# --------------------------------------------------------------------------- #
def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def accession_key(name):
    """Taxonomy and fasta ids are matched without the version suffix (as before)."""
    return name.split(".")[0]


def read_taxonomy(path):
    """Accepts 'acc<TAB>a;b;c;...' or 'acc<TAB>superkingdom:a;phylum:b;...'."""
    tax = {}
    with open_text(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            fields = [f.strip() for f in parts[1].strip().strip(";").split(";")]
            if fields and ":" in fields[0] and fields[0].split(":", 1)[0] in LEVELS:
                d = dict(f.split(":", 1) for f in fields if ":" in f)
                labels = [d.get(level, "NA") for level in LEVELS]
            else:
                labels = (fields + ["NA"] * len(LEVELS))[: len(LEVELS)]
            labels = ["NA" if lab.strip().lower() in NA_FORMS else lab.strip() for lab in labels]
            tax[accession_key(parts[0])] = labels
    return tax


def expand_md(md):
    """MD tag -> list of ('M', n) | ('X', 1) | ('D', n) tokens, in reference order."""
    out = []
    for num, deleted, mismatch in MD_RE.findall(md):
        if num:
            if int(num):
                out.append(["M", int(num)])
        elif deleted:
            out.append(["D", len(deleted)])
        else:
            out.append(["X", 1])
    return out


class MateAlignment(object):
    """One read aligned to one reference, expressed in the read's own orientation."""

    __slots__ = ("qlen", "states", "deletions", "n_match", "n_sub", "n_ins", "n_del",
                 "start", "end", "score")

    def __init__(self, seq_len, flag, cigar, md, score):
        self.qlen = seq_len
        states = np.zeros(seq_len, dtype=np.int8)
        deletions = []  # (anchor, length): deleted reference bases sit just before query position `anchor`
        md_tokens = expand_md(md)
        mi = 0
        qi = 0
        n_match = n_sub = n_ins = n_del = 0
        for length, op in CIGAR_RE.findall(cigar):
            length = int(length)
            if op in "M=X":
                remaining = length
                while remaining:
                    if mi >= len(md_tokens):
                        raise ValueError("MD tag shorter than CIGAR")
                    kind, n = md_tokens[mi]
                    if kind == "D":
                        raise ValueError("MD deletion where CIGAR has no D")
                    take = min(n, remaining)
                    if kind == "M":
                        states[qi:qi + take] = MATCH
                        n_match += take
                    else:
                        states[qi:qi + take] = SUB
                        n_sub += take
                    qi += take
                    remaining -= take
                    md_tokens[mi][1] -= take
                    if md_tokens[mi][1] == 0:
                        mi += 1
            elif op == "I":
                states[qi:qi + length] = INS
                n_ins += length
                qi += length
            elif op == "D":
                if mi < len(md_tokens) and md_tokens[mi][0] == "D":
                    mi += 1
                deletions.append((qi, length))
                n_del += length
            elif op == "S":
                qi += length  # soft clipped bases stay UNCOVERED
            # H, N, P consume no query bases
        if flag & FLAG_REVERSE:
            # SAM stores reverse-strand reads reverse complemented: flip back to read orientation
            states = states[::-1].copy()
            deletions = [(seq_len - a, n) for a, n in deletions]
        covered = np.flatnonzero(states != UNCOVERED)
        self.start = int(covered[0]) if covered.size else 0
        self.end = int(covered[-1]) + 1 if covered.size else 0
        self.states = states
        self.deletions = deletions
        self.n_match, self.n_sub, self.n_ins, self.n_del = n_match, n_sub, n_ins, n_del
        self.score = score

    @property
    def coverage(self):
        return (self.n_match + self.n_sub + self.n_ins) / float(self.qlen) if self.qlen else 0.0


class Hit(object):
    __slots__ = ("rname", "mates", "score")

    def __init__(self, rname, mates):
        self.rname = rname
        self.mates = mates
        self.score = sum(m.score for m in mates)

    def counts(self):
        m = sum(x.n_match for x in self.mates)
        aligned = sum(x.n_match + x.n_sub + x.n_ins + x.n_del for x in self.mates)
        qlen = sum(x.qlen for x in self.mates)
        return m, aligned, qlen

    def identity(self, metric):
        m, aligned, qlen = self.counts()
        if metric == "query":
            return m / float(qlen) if qlen else 0.0
        return m / float(aligned) if aligned else 0.0

    def coverage(self):
        return min(x.coverage for x in self.mates)


class Query(object):
    __slots__ = ("name", "paired", "seqs", "hits")

    def __init__(self, name, paired):
        self.name = name
        self.paired = paired
        self.seqs = None
        self.hits = {}

    def add(self, hit, seqs):
        if self.seqs is None:
            self.seqs = seqs
        old = self.hits.get(hit.rname)
        if old is None or hit.score > old.score:  # keep one alignment per reference
            self.hits[hit.rname] = hit


def sam_tags(fields):
    tags = {}
    for f in fields[11:]:
        parts = f.split(":", 2)
        if len(parts) == 3:
            tags[parts[0]] = parts[2]
    return tags


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn"))[::-1]


def read_sam(paths, queries):
    """Parse bowtie2 SAM output (single-end or paired) into Query objects."""
    for path in paths:
        pending = {}
        with open_text(path) as fh:
            for line in fh:
                if line.startswith("@"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 11:
                    continue
                flag = int(f[1])
                if flag & (FLAG_UNMAPPED | FLAG_SUPPLEMENTARY):
                    continue
                qname, rname, pos, cigar, seq = f[0], f[2], f[3], f[5], f[9]
                if cigar == "*" or rname == "*":
                    continue
                tags = sam_tags(f)
                if "MD" not in tags:
                    raise SystemExit("ERROR: %s has no MD tags; run bowtie2 without --no-md" % path)
                score = int(tags.get("AS", 0))
                mate = MateAlignment(len(seq), flag, cigar, tags["MD"], score)
                read_seq = revcomp(seq) if flag & FLAG_REVERSE else seq
                if not flag & FLAG_PAIRED:
                    q = queries.setdefault(qname, Query(qname, False))
                    q.add(Hit(rname, [mate]), [read_seq])
                    continue
                if not flag & FLAG_PROPER:
                    continue
                mate_no = 1 if flag & FLAG_MATE1 else 2
                # both records of one pair alignment share (qname, ref, mate-1 pos, mate-2 pos)
                key = (qname, rname, pos, f[7]) if mate_no == 1 else (qname, rname, f[7], pos)
                partner = pending.pop(key, None)
                if partner is None:
                    pending[key] = (mate_no, mate, read_seq)
                    continue
                pmate_no, pmate, pseq = partner
                if pmate_no == mate_no:  # two records for the same mate: keep the newer one waiting
                    pending[key] = (mate_no, mate, read_seq)
                    continue
                mates = [mate, pmate] if mate_no == 1 else [pmate, mate]
                seqs = [read_seq, pseq] if mate_no == 1 else [pseq, read_seq]
                q = queries.setdefault(qname, Query(qname, True))
                q.add(Hit(rname, mates), seqs)
    return queries


# --------------------------------------------------------------------------- #
# scoring
# --------------------------------------------------------------------------- #
def shared_regions(hits, n_mates, min_cov):
    """Query interval covered by every hit, per mate. Drops the most limiting
    hits until each mate keeps at least min_cov of its length (the best-scoring
    hit always survives)."""
    hits = sorted(hits, key=lambda h: -h.score)
    while True:
        regions = []
        for m in range(n_mates):
            start = max(h.mates[m].start for h in hits)
            end = min(h.mates[m].end for h in hits)
            regions.append((start, end))
        ok = all(end - start >= min_cov * hits[0].mates[m].qlen
                 for m, (start, end) in enumerate(regions))
        if ok or len(hits) == 1:
            return hits, regions

        # remove the lowest-scoring hit among those that set a boundary
        def limits(h):
            return any(h.mates[m].start == regions[m][0] or h.mates[m].end == regions[m][1]
                       for m in range(n_mates))
        limiting = [h for h in hits[1:] if limits(h)]
        victim = limiting[-1] if limiting else hits[-1]
        hits = [h for h in hits if h is not victim]


def sam_score_matrix(hits, regions, mode, args):
    """Columns x hits matrix of per-column alignment scores."""
    value = np.zeros(4, dtype=np.float64)
    value[MATCH], value[SUB], value[INS] = args.match, args.substitution, args.gap
    value[UNCOVERED] = args.gap if mode == "query" else 0.0
    blocks = []
    for m, (start, end) in enumerate(regions):
        states = np.stack([h.mates[m].states[start:end] for h in hits], axis=1)
        blocks.append(value[states])
        # deleted reference bases become extra columns; other hits have a gap there too (score 0)
        del_cols = defaultdict(lambda: np.zeros(len(hits)))
        for j, h in enumerate(hits):
            for anchor, length in h.mates[m].deletions:
                if start < anchor < end:
                    for k in range(length):
                        del_cols[(anchor, k)][j] = args.gap
        if del_cols:
            blocks.append(np.array([del_cols[k] for k in sorted(del_cols)]))
    return np.vstack(blocks) if blocks else np.zeros((0, len(hits)))


NUCLEOTIDES = set("ACGTacgt")


def muscle_columns(query_seq, refs, args):
    """Old behaviour: MUSCLE alignment of the query with the full references,
    trimmed to the query's span."""
    fasta = ">QUERY\n%s\n" % query_seq + "".join(">%s\n%s\n" % (n, s) for n, s in refs)
    cmd = [args.muscle, "-quiet", "-maxiters", str(args.muscle_max_iterations)]
    if args.muscle_use_diags:
        cmd.append("-diags")
    out = subprocess.run(cmd, input=fasta.encode(), stdout=subprocess.PIPE, check=True).stdout.decode()
    aln = read_fasta_string(out)
    q = aln.pop("QUERY")
    idx = [i for i, c in enumerate(q) if c != "-"]
    lo, hi = idx[0], idx[-1] + 1
    q = q[lo:hi]
    cols = np.zeros((len(q), len(refs)))
    for j, (name, _) in enumerate(refs):
        r = aln[name][lo:hi]
        for i, (a, b) in enumerate(zip(q, r)):
            if a in NUCLEOTIDES and b in NUCLEOTIDES:
                cols[i, j] = args.match if a.upper() == b.upper() else args.substitution
            elif a == b:
                cols[i, j] = 0.0
            else:
                cols[i, j] = args.gap
    return cols


def read_fasta_string(text):
    seqs, name, chunks = {}, None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(chunks)
            name, chunks = line[1:].split()[0], []
        elif line:
            chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def bootstrap_votes(cols, nboot, seed):
    """Fraction of bootstrap replicates (in %) won by each hit; ties share a vote."""
    n_cols, n_hits = cols.shape
    if n_hits == 1:
        return np.array([100.0])
    if n_cols == 0:
        return np.full(n_hits, 100.0 / n_hits)
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n_cols, np.full(n_cols, 1.0 / n_cols), size=nboot)
    scores = counts @ cols
    best = scores.max(axis=1, keepdims=True)
    winners = np.isclose(scores, best, rtol=0, atol=1e-9)
    shares = winners / winners.sum(axis=1, keepdims=True)
    return shares.sum(axis=0) / nboot * 100.0


def assign_lineage(hit_names, votes, taxonomy, mode):
    """Returns (labels, confidences) for the seven ranks."""
    lineages = []
    keep_votes = []
    for name, v in zip(hit_names, votes):
        lin = taxonomy.get(accession_key(name))
        if lin is None:
            continue
        lineages.append(lin)
        keep_votes.append(v)
    if not lineages:
        return None, None
    total = sum(keep_votes) or 1.0
    keep_votes = [v / total * 100.0 for v in keep_votes]
    labels, confs = [], []
    if mode == "independent":
        for level in range(len(LEVELS)):
            tally = defaultdict(float)
            for i, (lin, v) in enumerate(zip(lineages, keep_votes)):
                lab = lin[level]
                tally[lab if lab != "NA" else "NA#%d" % i] += v  # NAs never pool (old behaviour)
            lab = max(sorted(tally), key=lambda k: tally[k])
            labels.append("NA" if lab.startswith("NA#") else lab)
            confs.append(tally[lab])
        return labels, confs
    members = list(range(len(lineages)))
    for level in range(len(LEVELS)):
        tally = defaultdict(float)
        for i in members:
            tally[lineages[i][level]] += keep_votes[i]
        lab = max(sorted(tally), key=lambda k: tally[k])
        labels.append(lab)
        confs.append(tally[lab])
        members = [i for i in members if lineages[i][level] == lab]
    return labels, confs


def fmt_conf(x):
    return str(round(float(x), 4))


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    req = p.add_argument_group("required")
    req.add_argument("-i", "--sam", nargs="+", required=True, help="bowtie2 SAM file(s); single-end and/or paired")
    req.add_argument("-r", "--taxonomy", required=True, help="CRUX taxonomy file (accession<TAB>lineage)")
    req.add_argument("-o", "--out", required=True, help="output table (Anacapa blca.out format)")
    p.add_argument("--details", help="optional per-query diagnostics table")
    p.add_argument("--queries", nargs="*", default=[], help="query fasta(s); queries with no bowtie2 hit are written as Unclassified")

    flt = p.add_argument_group("hit filters")
    flt.add_argument("-b", "--min-identity", type=float, default=0.8, help="minimum identity of a hit (default 0.8)")
    flt.add_argument("--identity-metric", choices=["aligned", "query"], default="aligned",
                     help="aligned: matches / aligned columns (Anacapa >=2019, Tourmaline); "
                          "query: matches / query length (Anacapa 2018, effectively identity x coverage). Default aligned")
    flt.add_argument("-c", "--min-coverage", type=float, default=0.8,
                     help="minimum fraction of the query inside the alignment; for pairs, of each mate (default 0.8)")
    flt.add_argument("-l", "--min-ref-length-ratio", type=float, default=0.0,
                     help="old -l: reference length / query length; needs --reference (default 0, off)")
    flt.add_argument("-q", "--reference", help="reference fasta (needed for --aligner muscle or -l)")

    sc = p.add_argument_group("scoring")
    sc.add_argument("--aligner", choices=["sam", "muscle"], default="sam",
                    help="sam: columns from the bowtie2 alignments (fast); muscle: realign with MUSCLE (old method)")
    sc.add_argument("--region", choices=["shared", "query"], default="shared",
                    help="shared: score hits on the query positions they all cover; "
                         "query: whole query, uncovered bases count as gaps (old behaviour). Ignored with --aligner muscle")
    sc.add_argument("-n", "--nboot", type=int, default=100, help="bootstrap replicates (default 100)")
    sc.add_argument("-m", "--match", type=float, default=1.0, help="score for a matching base (default 1)")
    sc.add_argument("--substitution", type=float, default=-2.0,
                    help="score for a base substitution (default -2.0; the old -g value)")
    sc.add_argument("--gap", type=float, default=-2.5, help="score for a gap column (default -2.5; the old -f value)")
    sc.add_argument("--lineage", choices=["consistent", "independent"], default="consistent",
                    help="consistent: each rank chosen within the rank above; independent: old per-rank majority")
    sc.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    sc.add_argument("-p", "--muscle", default="muscle", help="MUSCLE 3.8 executable for --aligner muscle")
    sc.add_argument("--muscle-max-iterations", type=int, default=16)
    sc.add_argument("--muscle-use-diags", action="store_true")
    return p.parse_args(argv)


def classify(query, taxonomy, refs, args):
    """Returns (status, taxonomy labels, confidences, used hit names, diagnostics)."""
    hits = list(query.hits.values())
    diag = {"n_hits": len(hits)}
    if hits:
        diag["best_identity"] = max(h.identity(args.identity_metric) for h in hits)
        diag["best_coverage"] = max(h.coverage() for h in hits)
    passed = [h for h in hits
              if h.identity(args.identity_metric) >= args.min_identity
              and h.coverage() >= args.min_coverage]
    if args.min_ref_length_ratio > 0:
        qlen = sum(len(s) for s in query.seqs)
        passed = [h for h in passed if h.rname in refs and len(refs[h.rname]) / float(qlen) >= args.min_ref_length_ratio]
    passed = [h for h in passed if accession_key(h.rname) in taxonomy]
    diag["n_passed"] = len(passed)
    if not passed:
        return "Unclassified", None, None, [], diag

    n_mates = 2 if query.paired else 1
    passed.sort(key=lambda h: -h.score)
    if args.aligner == "muscle":
        blocks = []
        for m in range(n_mates):
            missing = [h.rname for h in passed if h.rname not in refs]
            if missing:
                raise SystemExit("ERROR: reference sequence missing for %s" % missing[0])
            blocks.append(muscle_columns(query.seqs[m], [(h.rname, refs[h.rname]) for h in passed], args))
        used = passed
        cols = np.vstack(blocks)
    elif args.region == "shared":
        used, regions = shared_regions(passed, n_mates, args.min_coverage)
        cols = sam_score_matrix(used, regions, "shared", args)
    else:
        used = passed
        regions = [(0, used[0].mates[m].qlen) for m in range(n_mates)]
        cols = sam_score_matrix(used, regions, "query", args)
    diag["n_used"] = len(used)
    diag["scored_columns"] = cols.shape[0]
    seed = zlib.crc32(query.name.encode()) ^ (args.seed & 0xFFFFFFFF)
    votes = bootstrap_votes(cols, args.nboot, seed)
    names = [h.rname for h in used]
    labels, confs = assign_lineage(names, votes, taxonomy, args.lineage)
    if labels is None:
        return "Unclassified", None, None, [], diag
    return "Classified", labels, confs, names, diag


def main(argv=None):
    args = parse_args(argv)
    taxonomy = read_taxonomy(args.taxonomy)
    refs = {}
    if args.aligner == "muscle" or args.min_ref_length_ratio > 0:
        if not args.reference:
            raise SystemExit("ERROR: --reference is required with --aligner muscle or -l")
        refs = read_fasta(args.reference)
    queries = read_sam(args.sam, {})
    known = list(queries)
    for path in args.queries:
        for name in read_fasta(path):
            if name not in queries:
                known.append(name)

    out = open(args.out, "w")
    det = open(args.details, "w") if args.details else None
    if det:
        det.write("\t".join(["query", "read_type", "status", "n_hits", "n_passed", "n_used",
                             "best_identity", "best_coverage", "scored_columns", "taxonomy", "confidence"]) + "\n")
    n_class = 0
    for name in known:
        q = queries.get(name)
        if q is None:
            status, labels, confs, used, diag = "Unclassified", None, None, [], {"n_hits": 0}
            read_type = ""
        else:
            status, labels, confs, used, diag = classify(q, taxonomy, refs, args)
            read_type = "pair" if q.paired else "single"
        if status == "Classified":
            n_class += 1
            tax_s = "".join("%s:%s;" % (lv, lab) for lv, lab in zip(LEVELS, labels))
            conf_s = "".join("%s:%s;" % (lv, fmt_conf(c)) for lv, c in zip(LEVELS, confs))
            out.write("%s\t%s\t%s\t%s\n" % (name, tax_s, conf_s, ";".join(used)))
        else:
            tax_s = conf_s = ""
            out.write("%s\tUnclassified\n" % name)
        if det:
            det.write("\t".join([name, read_type, status,
                                 str(diag.get("n_hits", 0)), str(diag.get("n_passed", 0)), str(diag.get("n_used", 0)),
                                 "%.4f" % diag["best_identity"] if "best_identity" in diag else "",
                                 "%.4f" % diag["best_coverage"] if "best_coverage" in diag else "",
                                 str(diag.get("scored_columns", "")), tax_s, conf_s]) + "\n")
    out.close()
    if det:
        det.close()
    sys.stderr.write("anacapa_blca: %d queries, %d classified\n" % (len(known), n_class))


if __name__ == "__main__":
    main()
