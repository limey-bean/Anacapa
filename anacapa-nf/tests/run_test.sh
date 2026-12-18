#!/bin/bash
# Run the 12S example end to end. Usage: tests/run_test.sh [nextflow options, e.g. -profile docker]
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
db="$here/tests/data/db"
if [ ! -d "$db/12S/12S_bowtie2_database" ]; then
    mkdir -p "$db"
    unzip -q -o "$here/../Example_data/12S_Oct2019.zip" -x '__MACOSX/*' -d "$db"
    mv "$db/12S_Oct2019" "$db/12S"
fi
cd "$here"
nextflow run main.nf -profile test "$@"
