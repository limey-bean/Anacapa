#!/usr/bin/env python3
"""
3' quality trimming that reproduces `fastq_quality_trimmer -t Q -l L -Q33`
(fastx-toolkit 0.0.13), which Anacapa used: bases are removed from the 3' end
while their quality is below Q; trimming stops at the first base >= Q. Reads
shorter than L after trimming are dropped.

Reads FASTQ (plain or gzip) from a file or stdin and writes FASTQ to stdout,
so it can sit between two cutadapt calls in a pipe.
"""
import argparse
import gzip
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", nargs="?", default="-")
    p.add_argument("-t", "--quality", type=int, default=35)
    p.add_argument("-l", "--min-length", type=int, default=100)
    p.add_argument("--offset", type=int, default=33)
    p.add_argument("--report", help="write 'reads_in<TAB>reads_out' here")
    a = p.parse_args()

    if a.input == "-":
        fh = sys.stdin
    elif a.input.endswith(".gz"):
        fh = gzip.open(a.input, "rt")
    else:
        fh = open(a.input)
    out = sys.stdout
    # characters that pass the threshold
    good = set(chr(c) for c in range(a.quality + a.offset, 127))
    n_in = n_out = 0
    write = out.write
    while True:
        head = fh.readline()
        if not head:
            break
        seq = fh.readline().rstrip("\n")
        plus = fh.readline()
        qual = fh.readline().rstrip("\n")
        n_in += 1
        end = len(qual)
        while end and qual[end - 1] not in good:
            end -= 1
        if end < a.min_length:
            continue
        n_out += 1
        write("%s%s\n%s%s\n" % (head, seq[:end], plus, qual[:end]))
    out.flush()
    if a.report:
        with open(a.report, "w") as r:
            r.write("%d\t%d\n" % (n_in, n_out))


if __name__ == "__main__":
    main()
