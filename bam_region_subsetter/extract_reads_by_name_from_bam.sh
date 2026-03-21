#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  extract_reads_by_name_from_bam.sh [--primary-only] SOURCE_BAM TARGET_BAM OUTPUT_BAM

Description:
  Collects all read names (QNAMEs) from SOURCE_BAM, then streams TARGET_BAM in
  its existing order and writes every alignment whose QNAME appears in the
  source set to OUTPUT_BAM.

  This does not require TARGET_BAM to be read-name sorted.

Defaults:
  - All alignments contribute read names from SOURCE_BAM.
  - All alignments from TARGET_BAM are emitted when their QNAME matches.
  - OUTPUT_BAM is indexed after writing if samtools index succeeds.

Options:
  --primary-only
      Restrict both source-name collection and target emission to primary
      alignments only.

Example:
  ./extract_reads_by_name_from_bam.sh source_hits.bam full_reads.bam extracted.bam
EOF
}

primary_only=0
args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --primary-only)
      primary_only=1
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

source_bam=${args[0]}
target_bam=${args[1]}
output_bam=${args[2]}

if ! command -v samtools >/dev/null 2>&1; then
  echo "ERROR: samtools is required but not on PATH." >&2
  exit 1
fi

if [[ ! -f "$source_bam" ]]; then
  echo "ERROR: source BAM not found: $source_bam" >&2
  exit 1
fi

if [[ ! -f "$target_bam" ]]; then
  echo "ERROR: target BAM not found: $target_bam" >&2
  exit 1
fi

if [[ -e "$output_bam" || -e "${output_bam}.bai" ]]; then
  echo "ERROR: output exists. Remove it first or choose a different path: $output_bam" >&2
  exit 1
fi

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/bam-qname-extract.XXXXXX")
tmp_qnames="$tmpdir/read_names.txt"
tmp_output="$tmpdir/output.bam"

cleanup() {
  rm -rf "$tmpdir"
}
trap cleanup EXIT

scan_flags=()
emit_flags=()
if [[ $primary_only -eq 1 ]]; then
  scan_flags=(-F 2304)
  emit_flags=(-F 2304)
fi

samtools view "${scan_flags[@]}" "$source_bam" \
  | awk '{print $1}' \
  | LC_ALL=C sort -u > "$tmp_qnames"

if [[ ! -s "$tmp_qnames" ]]; then
  echo "ERROR: no read names were collected from $source_bam" >&2
  exit 1
fi

samtools view -h "${emit_flags[@]}" "$target_bam" \
  | awk '
      NR == FNR {
        keep[$1] = 1
        next
      }
      /^@/ {
        print
        next
      }
      ($1 in keep) {
        print
      }
    ' "$tmp_qnames" - \
  | samtools view -b -o "$tmp_output" -

mv "$tmp_output" "$output_bam"

match_count=$(samtools view -c "$output_bam" | tr -d '[:space:]')
read_name_count=$(wc -l < "$tmp_qnames" | tr -d '[:space:]')

if samtools index "$output_bam" 2>/dev/null; then
  echo "Collected $read_name_count unique read names from $source_bam"
  echo "Wrote $match_count matching alignments to $output_bam and ${output_bam}.bai"
else
  echo "Collected $read_name_count unique read names from $source_bam"
  echo "Wrote $match_count matching alignments to $output_bam"
  echo "Warning: samtools index failed; the output may not be coordinate sorted." >&2
fi
