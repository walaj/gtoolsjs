#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  search_bam_pairs_by_sequence.sh [--include-nonprimary] INPUT_BAM QUERY_SEQUENCE OUTPUT_BAM

Description:
  Two-pass paired-read motif search.

  Pass 1 scans read sequences in INPUT_BAM for QUERY_SEQUENCE or its reverse
  complement and records the read names (QNAMEs) of matching templates.

  Pass 2 extracts all alignments for those read names into OUTPUT_BAM, so the
  pairmate is retained even if it does not contain the motif.

Defaults:
  - Only primary alignments are considered and emitted.
  - Matching is case-insensitive.
  - The search is against the read sequence in the BAM, not the reference.

Options:
  --include-nonprimary
      Include secondary and supplementary alignments for matched read names.

Example:
  ./search_bam_pairs_by_sequence.sh input.bam ACTGTTAC motif_pairs.bam
EOF
}

include_nonprimary=0
args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --include-nonprimary)
      include_nonprimary=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    --)
      shift
      while [[ $# -gt 0 ]]; do
        args+=("$1")
        shift
      done
      ;;
    -*)
      echo "ERROR: unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
    *)
      args+=("$1")
      shift
      ;;
  esac
done

if [[ ${#args[@]} -ne 3 ]]; then
  usage >&2
  exit 1
fi

input_bam=${args[0]}
query_sequence=${args[1]}
output_bam=${args[2]}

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

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/bam-pair-search.XXXXXX")
tmp_qnames="$tmpdir/matching_qnames.txt"
tmp_output="$tmpdir/output.bam"

cleanup() {
  rm -rf "$tmpdir"
}
trap cleanup EXIT

scan_flags=()
emit_flags=()
if [[ $include_nonprimary -eq 0 ]]; then
  scan_flags=(-F 2304)
  emit_flags=(-F 2304)
fi

samtools view "${scan_flags[@]}" "$input_bam" \
  | awk -v motif="$query_upper" -v rc="$reverse_complement" '
      {
        read_seq = toupper($10)
        if (index(read_seq, motif) || index(read_seq, rc)) {
          print $1
        }
      }
    ' \
  | LC_ALL=C sort -u > "$tmp_qnames"

if [[ ! -s "$tmp_qnames" ]]; then
  echo "No matching read pairs found for motif $query_upper" >&2
  exit 1
fi

samtools view -h "${emit_flags[@]}" -N "$tmp_qnames" -b -o "$tmp_output" "$input_bam"
mv "$tmp_output" "$output_bam"
samtools index "$output_bam"

match_count=$(wc -l < "$tmp_qnames" | tr -d '[:space:]')
echo "Matched $match_count read names"
echo "Wrote $output_bam and ${output_bam}.bai"
