#!/usr/bin/env python3
"""
Build the cutadapt adapter files for Anacapa QC from the forward and reverse
primer FASTA files (marker names as headers, one primer per marker), the same
way Anacapa_db/scripts/anacapa_format_primers_cutadapt.py did.

Writes to the output directory:
  fwd_adapter.fa        5' sequencing adapter on R1 (anchored)
  rev_adapter.fa        5' sequencing adapter on R2 (anchored)
  r1_readthrough.fa     3' read-through on R1: reverse-complemented reverse primer + adapter
  r2_readthrough.fa     3' read-through on R2: reverse-complemented forward primer + adapter
  fwd_primers.fa        forward primers for demultiplexing R1 (anchored unless --unanchored)
  rev_primers.fa        reverse primers for demultiplexing R2
  markers.txt           one marker name per line
"""
import argparse
import os
import sys

# (5' forward adapter, 5' reverse adapter, 3' read-through adapter after rc forward primer,
#  3' read-through adapter after rc reverse primer); taken from Anacapa_db
ADAPTERS = {
    "nextera": ("TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGGTGT",
                "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
                "ACACCTGTCTCTTATACACATCTGACGCTGCCGACGA",
                "CTGTCTCTTATACACATCTCCGAGCCCACGAGA"),
    "truseq": ("ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
               "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
               "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
               "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
    "nebnext": ("ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
                "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
                "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
                "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
}

COMP = str.maketrans("ACGTURYSWKMBDHVNIacgturyswkmbdhvni", "TGCAAYRSWMKVHDBNITGCAAYRSWMKVHDBNI")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def read_primers(path):
    primers, name = [], None
    with open(path) as fh:
        text = fh.read().replace(">", "\n>")  # tolerate files without trailing newlines
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].strip()
        elif name is None:
            sys.exit("ERROR: %s: sequence before the first header" % path)
        else:
            primers.append((name, line.upper()))
            name = None
    return primers


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--forward", required=True)
    p.add_argument("--reverse", required=True)
    p.add_argument("--adapter", required=True, help="nextera, truseq or NEBnext")
    p.add_argument("--outdir", default=".")
    p.add_argument("--unanchored", action="store_true", help="allow primers anywhere near the read start")
    a = p.parse_args()

    adapter = a.adapter.lower()
    if adapter not in ADAPTERS:
        sys.exit("ERROR: adapter must be one of nextera, truseq, NEBnext")
    f5, r5, f_rt, r_rt = ADAPTERS[adapter]
    fwd, rev = read_primers(a.forward), read_primers(a.reverse)
    fwd_names, rev_names = [n for n, _ in fwd], [n for n, _ in rev]
    for names, which in ((fwd_names, "forward"), (rev_names, "reverse")):
        dups = sorted(set(n for n in names if names.count(n) > 1))
        if dups:
            sys.exit("ERROR: duplicate marker name(s) in the %s primer file: %s" % (which, ", ".join(dups)))
    if set(fwd_names) != set(rev_names):
        sys.exit("ERROR: forward and reverse primer files name different markers:\n  forward: %s\n  reverse: %s"
                 % (" ".join(fwd_names), " ".join(rev_names)))
    for n in fwd_names:
        if not n.replace("_", "").replace("-", "").isalnum():
            sys.exit("ERROR: marker name %r may only contain letters, digits, '-' and '_'" % n)
    rev_d = dict(rev)
    anchor = "" if a.unanchored else "^"
    os.makedirs(a.outdir, exist_ok=True)

    def write(name, records):
        with open(os.path.join(a.outdir, name), "w") as out:
            for h, s in records:
                out.write(">%s\n%s\n" % (h, s))

    write("fwd_adapter.fa", [("F_adapt", "^" + f5)])
    write("rev_adapter.fa", [("R_adapt", "^" + r5)])
    write("r1_readthrough.fa", [(n + "_rc", revcomp(rev_d[n]) + r_rt) for n in fwd_names])
    write("r2_readthrough.fa", [(n + "_rc", revcomp(s) + f_rt) for n, s in fwd])
    write("fwd_primers.fa", [(n, anchor + s) for n, s in fwd])
    write("rev_primers.fa", [(n, anchor + rev_d[n]) for n in fwd_names])
    with open(os.path.join(a.outdir, "markers.txt"), "w") as out:
        out.write("\n".join(fwd_names) + "\n")


if __name__ == "__main__":
    main()
