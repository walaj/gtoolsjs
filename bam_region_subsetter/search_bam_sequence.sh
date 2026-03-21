#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  search_bam_sequence.sh INPUT_BAM QUERY_SEQUENCE OUTPUT_BAM

Description:
  Searches read sequences in INPUT_BAM for QUERY_SEQUENCE or its reverse
  complement, writes matching alignments to OUTPUT_BAM, and creates
  OUTPUT_BAM.bai.

Notes:
  - Matching is case-insensitive.
  - The search is performed against the read sequence field (SAM column 10),
    not against the reference genome.
  - OUTPUT_BAM will be indexable only if the retained records remain in a
    coordinate-sort-compatible order, which is usually true for a coordinate-
    sorted input BAM.

Example:
  ./search_bam_sequence.sh input.bam ACTGTTAC motif_hits.bam
EOF
}

if [[ $# -ne 3 ]]; then
  usage >&2
  exit 1
fi

input_bam=$1
query_sequence=$2
output_bam=$3

if ! command -v samtools >/dev/null 2>&1; then
  echo "ERROR: samtools is required but not on PATH." >&2
  exit 1
fi

if [[ ! -f "$input_bam" ]]; then
  echo "ERROR: input BAM not found: $input_bam" >&2
  exit 1
fi

if [[ -e "$output_bam" || -e "${output_bam}.bai" ]]; then
  echo "ERROR: output exists. Remove it first or choose a different path: $output_bam" >&2
  exit 1
fi

query_upper=$(printf '%s' "$query_sequence" | tr '[:lower:]' '[:upper:]')
if [[ ! "$query_upper" =~ ^[ACGTN]+$ ]]; then
  echo "ERROR: query sequence must contain only A/C/G/T/N." >&2
  exit 1
fi

reverse_complement=$(
  printf '%s' "$query_upper" \
    | rev \
    | tr 'ACGTN' 'TGCAN'
)

tmp_output="${output_bam}.tmp.$$"
cleanup() {
  rm -f "$tmp_output" "${tmp_output}.bai"
}
trap cleanup EXIT

samtools view -h "$input_bam" \
  | awk -v motif="$query_upper" -v rc="$reverse_complement" '
      BEGIN {
        IGNORECASE = 1
      }
      /^@/ {
        print
        next
      }
      {
        read_seq = toupper($10)
        if (index(read_seq, motif) || index(read_seq, rc)) {
          print
        }
      }
    ' \
  | samtools view -b -o "$tmp_output" -

mv "$tmp_output" "$output_bam"
samtools index "$output_bam"

trap - EXIT
echo "Wrote $output_bam and ${output_bam}.bai"
