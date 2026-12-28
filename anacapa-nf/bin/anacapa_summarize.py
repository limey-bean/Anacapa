#!/usr/bin/env python3
"""
Combine the DADA2 ASV tables and BLCA results of one marker into the Anacapa
taxonomy tables (replaces merge_asv.py, merge_asv1.py, append_bowtie_to_summary.py,
append_blca_to_summary.py, reformat_summary_for_r.py and sum_blca_for_R_by_taxon.R).

Writes, for marker M:
  M_ASV_taxonomy_detailed.txt   one row per ASV: sequences, counts, taxonomy, confidences,
                                accessions and classifier diagnostics
  M_ASV_taxonomy_brief.txt      ASV id, counts, taxonomy, taxonomy_confidence, accessions
  Summary_by_percent_confidence/<c>/M_ASV_raw_taxonomy_<c>.txt
  Summary_by_percent_confidence/<c>/M_ASV_sum_by_taxonomy_<c>.txt
"""
import argparse
import os
import re
from collections import OrderedDict

LEVELS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
READ_TYPES = ["merged", "unmerged", "forward", "reverse"]


def read_table(path):
    with open(path) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    if not lines:
        return [], []
    return lines[0], lines[1:]


def read_blca(paths):
    res = {}
    for p in paths:
        with open(p) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3 and ":" in f[1]:
                    res[f[0]] = (f[1], f[2], f[3] if len(f) > 3 else "")
                else:
                    res[f[0]] = ("Unclassified", "", "")
    return res


def read_details(paths):
    res = {}
    for p in paths:
        header, rows = read_table(p)
        for r in rows:
            res[r[0]] = dict(zip(header, r))
    return res


def parse_ranks(tax, conf):
    labels = dict(x.split(":", 1) for x in tax.strip(";").split(";") if ":" in x)
    confs = dict((k, float(v)) for k, v in (x.split(":", 1) for x in conf.strip(";").split(";") if ":" in x))
    return [labels.get(l, "") for l in LEVELS], [confs.get(l, 0.0) for l in LEVELS]


def truncate(labels, confs, cutoff, mode):
    out = []
    for lab, c in zip(labels, confs):
        if c >= cutoff:
            out.append(lab)
        elif mode == "lowest_passing":
            break
        else:
            out.append("")
    out += [""] * (len(LEVELS) - len(out))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--marker", required=True)
    p.add_argument("--asv-tables", nargs="+", required=True, help="nochim_<type><M>.txt tables")
    p.add_argument("--blca", nargs="*", default=[])
    p.add_argument("--details", nargs="*", default=[])
    p.add_argument("--cutoffs", default="40,50,60,70,80,90,95,100")
    p.add_argument("--truncate", choices=["keep_passing", "lowest_passing"], default="keep_passing",
                   help="keep_passing: every rank at or above the cutoff is kept, others left blank (Anacapa); "
                        "lowest_passing: stop at the first rank below the cutoff (Tourmaline)")
    p.add_argument("--legacy-format", action="store_true",
                   help="write the summary tables the way Anacapa 1.x did: unclassified ASVs as an empty "
                        "taxonomy (NA when summed) and ';;' replaced once by ';NA;' in summed taxonomies")
    p.add_argument("--outdir", default=".")
    a = p.parse_args()

    m = a.marker
    blca = read_blca(a.blca)
    details = read_details(a.details)
    samples = []
    asvs = []  # (id, read_type, seq, seqF, seqR, {sample: count})
    def type_order(path):  # same row order every run: merged, unmerged, forward, reverse
        name = os.path.basename(path)
        return next((i for i, t in enumerate(READ_TYPES) if name.startswith("nochim_" + t)), len(READ_TYPES))

    for path in sorted(a.asv_tables, key=type_order):
        header, rows = read_table(path)
        if not header:
            continue
        rtype = next((t for t in READ_TYPES if os.path.basename(path).startswith("nochim_" + t)), "unknown")
        seq_cols = [c for c in ("sequence", "sequenceF", "sequenceR") if c in header]
        sample_cols = [c for c in header[1:] if c not in seq_cols]
        for s in sample_cols:
            if s not in samples:
                samples.append(s)
        for r in rows:
            rec = dict(zip(header, r))
            asvs.append((r[0], rtype, rec.get("sequence", ""), rec.get("sequenceF", ""), rec.get("sequenceR", ""),
                         dict((s, int(float(rec[s]))) for s in sample_cols)))

    os.makedirs(a.outdir, exist_ok=True)
    det_cols = ["n_hits", "n_passed", "n_used", "best_identity", "best_coverage", "scored_columns"]
    with open(os.path.join(a.outdir, "%s_ASV_taxonomy_detailed.txt" % m), "w") as det, \
            open(os.path.join(a.outdir, "%s_ASV_taxonomy_brief.txt" % m), "w") as brief:
        det.write("\t".join(["%s_seq_number" % m, "read_type", "sequence", "sequenceF", "sequenceR"] + samples +
                            ["taxonomy", "taxonomy_confidence", "accessions"] + det_cols) + "\n")
        brief.write("\t".join(["%s_seq_number" % m] + samples + ["taxonomy", "taxonomy_confidence", "accessions"]) + "\n")
        for asv_id, rtype, seq, seqF, seqR, counts in asvs:
            tax, conf, acc = blca.get(asv_id, ("Unclassified", "", ""))
            cnt = [str(counts.get(s, 0)) for s in samples]
            d = details.get(asv_id, {})
            det.write("\t".join([asv_id, rtype, seq, seqF, seqR] + cnt + [tax, conf, acc] +
                                [d.get(c, "") for c in det_cols]) + "\n")
            brief.write("\t".join([asv_id] + cnt + [tax, conf, acc]) + "\n")

    for cutoff in [c.strip() for c in a.cutoffs.split(",") if c.strip()]:
        cdir = os.path.join(a.outdir, "Summary_by_percent_confidence", cutoff)
        os.makedirs(cdir, exist_ok=True)
        summed = OrderedDict()
        with open(os.path.join(cdir, "%s_ASV_raw_taxonomy_%s.txt" % (m, cutoff)), "w") as raw:
            raw.write("\t".join(["%s_seq_number" % m] + samples + ["sum.taxonomy"]) + "\n")
            for asv_id, rtype, seq, seqF, seqR, counts in asvs:
                tax, conf, acc = blca.get(asv_id, ("Unclassified", "", ""))
                if tax == "Unclassified":
                    st = "" if a.legacy_format else "Unclassified"
                else:
                    labels, confs = parse_ranks(tax, conf)
                    kept = truncate(labels, confs, float(cutoff), a.truncate)
                    st = ";".join(kept) if (any(kept) or a.legacy_format) else "Unclassified"
                raw.write("\t".join([asv_id] + [str(counts.get(s, 0)) for s in samples] + [st]) + "\n")
                # Anacapa 1.x (sum_blca_for_R_by_taxon.R): empty -> NA, str_replace_all(';;', ';NA;')
                key = (re.sub(";;", ";NA;", st) if st else "NA") if a.legacy_format else st
                acc_counts = summed.setdefault(key, [0] * len(samples))
                for i, s in enumerate(samples):
                    acc_counts[i] += counts.get(s, 0)
        with open(os.path.join(cdir, "%s_ASV_sum_by_taxonomy_%s.txt" % (m, cutoff)), "w") as out:
            out.write("\t".join(["sum.taxonomy"] + samples) + "\n")
            for st in sorted(summed, key=lambda x: (x in ("Unclassified", "NA"), x)):
                out.write("\t".join([st] + [str(x) for x in summed[st]]) + "\n")


if __name__ == "__main__":
    main()
