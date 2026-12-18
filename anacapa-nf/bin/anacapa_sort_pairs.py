#!/usr/bin/env python3
"""
Split primer-sorted R1 and R2 reads of one sample into read pairs and
singletons, per marker (replaces Anacapa_db/scripts/check_paired.py).

For each marker M with demux/M_R1.fastq.gz and/or demux/M_R2.fastq.gz writes
  M__<sample>__paired_R1.fastq.gz, M__<sample>__paired_R2.fastq.gz
  M__<sample>__single_F.fastq.gz,  M__<sample>__single_R.fastq.gz
(only files with at least one read are written) and appends read counts to
<sample>_qc_counts.tsv.
"""
import argparse
import glob
import gzip
import os


def read_fastq(path):
    with gzip.open(path, "rt") as fh:
        while True:
            head = fh.readline()
            if not head:
                return
            seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
            yield head.split()[0][1:], head, seq, plus, qual


def read_id(name):
    # strip /1 /2 suffixes from old-style Illumina names
    return name[:-2] if name.endswith(("/1", "/2")) else name


class LazyWriter(object):
    def __init__(self, path):
        self.path, self.fh, self.n = path, None, 0

    def write(self, rec):
        if self.fh is None:
            self.fh = gzip.open(self.path, "wt", compresslevel=3)
        self.fh.write("".join(rec[1:]))
        self.n += 1

    def close(self):
        if self.fh:
            self.fh.close()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--demux-dir", required=True)
    p.add_argument("--markers", required=True, help="file with one marker per line")
    a = p.parse_args()

    markers = [m.strip() for m in open(a.markers) if m.strip()]
    counts = open("%s_qc_counts.tsv" % a.sample, "w")
    counts.write("sample\tmarker\tpaired\tsingle_F\tsingle_R\n")
    for m in markers:
        r1 = os.path.join(a.demux_dir, "%s_R1.fastq.gz" % m)
        r2 = os.path.join(a.demux_dir, "%s_R2.fastq.gz" % m)
        r2_recs = {}
        if os.path.exists(r2):
            for rec in read_fastq(r2):
                r2_recs[read_id(rec[0])] = rec
        prefix = "%s__%s__" % (m, a.sample)
        out = {k: LazyWriter(prefix + k + ".fastq.gz") for k in ("paired_R1", "paired_R2", "single_F", "single_R")}
        if os.path.exists(r1):
            for rec in read_fastq(r1):
                mate = r2_recs.pop(read_id(rec[0]), None)
                if mate is None:
                    out["single_F"].write(rec)
                else:
                    out["paired_R1"].write(rec)
                    out["paired_R2"].write(mate)
        for rec in r2_recs.values():
            out["single_R"].write(rec)
        for w in out.values():
            w.close()
        counts.write("%s\t%s\t%d\t%d\t%d\n" % (a.sample, m, out["paired_R1"].n, out["single_F"].n, out["single_R"].n))
    counts.close()


if __name__ == "__main__":
    main()
