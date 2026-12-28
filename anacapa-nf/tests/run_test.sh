#!/bin/bash
# Run the 12S example end to end, in the current folder.
#   tests/run_test.sh                       tools already on PATH
#   tests/run_test.sh -profile docker       or apptainer, conda, mamba, legacy ... (combined with 'test')
#   tests/run_test.sh -profile docker -resume
# The 12S reference library is unpacked to $ANACAPA_TEST_DB (default: tests/data/db
# in the repository).
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
db="${ANACAPA_TEST_DB:-$here/tests/data/db}"
if [ ! -d "$db/12S/12S_bowtie2_database" ]; then
    mkdir -p "$db"
    unzip -q -o "$here/../Example_data/12S_Oct2019.zip" -x '__MACOSX/*' -d "$db"
    mv "$db/12S_Oct2019" "$db/12S"
fi

# Nextflow keeps only the last -profile it is given, so fold any profile
# passed here into one list with 'test'
profiles="test"
args=()
while [ $# -gt 0 ]; do
    case "$1" in
        -profile)   profiles="$profiles,$2"; shift 2 ;;
        -profile=*) profiles="$profiles,${1#-profile=}"; shift ;;
        *)          args+=("$1"); shift ;;
    esac
done

nextflow run "$here/main.nf" -profile "$profiles" --db "$db" ${args[@]+"${args[@]}"}
