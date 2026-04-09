#!/usr/bin/env bash
#
# run_family_tblastn.sh
#
# Usage:
#   bash run_family_tblastn.sh queries.faa family_dir results_dir
#
# Arguments:
#   queries.faa  — file containing protein query sequences
#   family_dir   — directory with nucleotide gene family .fasta files
#   results_dir  — output directory (created automatically)
#
# Description:
#   For each gene family FASTA in <family_dir>, this script builds a nucleotide
#   BLAST database and then runs TBLASTN (protein query translated vs nucleotide
#   database) using <queries.faa>. One tab‑delimited result file per family is
#   written to <results_dir>.
#
# Dependencies:
#   BLAST+ ≥ 2.10 (install via `conda install -c bioconda blast` or system package manager)
#
# Example:
#   bash run_family_tblastn.sh proteins.faa families/ blast_results/

set -euo pipefail

# -------------------------- 1. Parse arguments --------------------------
QUERY_FILE="$1"
FAMILY_DIR="$2"
OUT_DIR="$3"

mkdir -p "${OUT_DIR}"

# -------------------------- 2. Build BLAST databases --------------------
echo "==> Building nucleotide BLAST databases for each gene family..."
for fasta in "${FAMILY_DIR}"/*.fasta; do
    base=$(basename "${fasta}" .fasta)          # e.g. familyA.fasta → familyA
    db_path="${FAMILY_DIR}/${base}_db"
    if [[ ! -f "${db_path}.ndb" && ! -f "${db_path}.nhr" ]]; then  # build only if absent
        makeblastdb -in "${fasta}" \
                    -dbtype nucl \
                    -title "${base}" \
                    -out "${db_path}" \
                    1>/dev/null
        echo "  Done: ${base}"
    else
        echo "  Skip: ${base} (already exists)"
    fi
done

# -------------------------- 3. Run TBLASTN searches ---------------------
echo "==> Running TBLASTN comparisons..."
for fasta in "${FAMILY_DIR}"/*.fasta; do
    base=$(basename "${fasta}" .fasta)
    db_path="${FAMILY_DIR}/${base}_db"
    out_file="${OUT_DIR}/${base}_vs_queries.tsv"
    echo "  Comparing protein queries against family ${base} (translated)..."
    tblastn -query "${QUERY_FILE}" \
            -db "${db_path}" \
            -evalue 1e-5 \
            -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
            -seg yes \
            -num_threads 4 \
            -out "${out_file}"
    echo "    Output: ${out_file}"
done

echo "==> All done! Results saved to ${OUT_DIR}/"

