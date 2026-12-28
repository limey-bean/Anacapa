#!/usr/bin/env python3
"""
Turn a reference FASTA and taxonomy file (for example the output of rCRUX,
https://github.com/CalCOFI/rCRUX) into an Anacapa reference library:

  <db>/<marker>/<marker>_fasta_and_taxonomy/<marker>_.fasta
  <db>/<marker>/<marker>_fasta_and_taxonomy/<marker>_taxonomy.txt
  <db>/<marker>/<marker>_bowtie2_database/<marker>_bowtie2_index.*

Example, with rCRUX's derep_and_clean_db() output:

  anacapa_build_db.py --marker CO1 --db Anacapa_db \\
      --fasta CO1_derep_and_clean.fasta --taxonomy CO1_derep_and_clean_taxonomy.txt

The taxonomy file needs one line per sequence: the sequence ID, a tab, and the
lineage separated by ';' (superkingdom;phylum;class;order;family;genus;species),
with or without rank labels such as 'genus:'. A header line is skipped.
Sequences without taxonomy are left out and counted.
"""
import argparse
import os
import shutil
import subprocess
import sys

RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def read_taxonomy(path):
    tax, skipped = {}, 0
    with open(path) as fh:
        for i, line in enumerate(fh):
            line = line.rstrip("\n\r")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 2 or ";" not in parts[1]:
                if i == 0:
                    continue  # header
                skipped += 1
                continue
            fields = [f.strip() for f in parts[1].strip().strip(";").split(";")]
            if ":" in fields[0] and fields[0].split(":", 1)[0] in RANKS:
                labels = dict(f.split(":", 1) for f in fields if ":" in f)
                fields = [labels.get(r, "NA") for r in RANKS]
            fields = [f if f else "NA" for f in (fields + ["NA"] * len(RANKS))[:len(RANKS)]]
            tax[parts[0].strip()] = ";".join(fields)
    return tax, skipped


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--marker", required=True, help="metabarcode name, exactly as in the primer files (e.g. CO1)")
    p.add_argument("--fasta", required=True)
    p.add_argument("--taxonomy", required=True)
    p.add_argument("--db", required=True, help="reference folder to add the library to (e.g. Anacapa_db)")
    p.add_argument("--threads", type=int, default=1, help="threads for bowtie2-build")
    p.add_argument("--force", action="store_true", help="replace an existing library for this marker")
    a = p.parse_args()

    m = a.marker
    if not m.replace("_", "").replace("-", "").isalnum():
        sys.exit("ERROR: marker name may only contain letters, digits, '-' and '_'")
    if shutil.which("bowtie2-build") is None:
        sys.exit("ERROR: bowtie2-build not found; activate the anacapa conda environment")
    lib = os.path.join(a.db, m)
    if os.path.exists(lib) and not a.force:
        sys.exit("ERROR: %s already exists; use --force to replace it" % lib)
    fdir = os.path.join(lib, "%s_fasta_and_taxonomy" % m)
    bdir = os.path.join(lib, "%s_bowtie2_database" % m)
    for d in (fdir, bdir):
        os.makedirs(d, exist_ok=True)

    tax, bad_lines = read_taxonomy(a.taxonomy)
    fasta_out = os.path.join(fdir, "%s_.fasta" % m)
    tax_out = os.path.join(fdir, "%s_taxonomy.txt" % m)
    n = no_tax = dup = 0
    seen = set()
    with open(fasta_out, "w") as fo, open(tax_out, "w") as to:
        for name, seq in read_fasta(a.fasta):
            if name in seen:
                dup += 1
                continue
            seen.add(name)
            lineage = tax.get(name)
            if lineage is None:
                no_tax += 1
                continue
            fo.write(">%s\n%s\n" % (name, seq.upper().replace("-", "")))
            to.write("%s\t%s\n" % (name, lineage))
            n += 1
    if n == 0:
        sys.exit("ERROR: no sequence in %s has a taxonomy line in %s; check that the IDs match" % (a.fasta, a.taxonomy))
    print("%s: %d sequences with taxonomy" % (m, n))
    if no_tax:
        print("  %d sequences had no taxonomy and were left out" % no_tax)
    if dup:
        print("  %d duplicate sequence IDs were left out" % dup)
    if bad_lines:
        print("  %d taxonomy lines could not be read and were skipped" % bad_lines)

    index = os.path.join(bdir, "%s_bowtie2_index" % m)
    print("building the bowtie2 index ...")
    subprocess.run(["bowtie2-build", "--threads", str(a.threads), "-q", fasta_out, index], check=True)
    print("done: %s" % lib)


if __name__ == "__main__":
    main()
