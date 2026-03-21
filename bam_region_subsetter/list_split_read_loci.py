#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path
import re
from typing import TextIO


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
REFERENCE_CONSUMING_CIGAR_OPS = {"M", "D", "N", "=", "X"}
DEFAULT_ANNOTATION_BIN_SIZE = 500_000


class SplitReadError(RuntimeError):
    pass


@dataclass(frozen=True)
class AlignmentSegment:
    chrom: str
    start: int
    end: int
    mapq: int

    @property
    def ref_span(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class AnnotationInterval:
    chrom: str
    start: int
    end: int
    label: str


@dataclass
class SupportRecord:
    count: int = 0
    example_reads: list[str] = field(default_factory=list)


@dataclass
class ScanStats:
    primary_alignments: int = 0
    primary_with_sa: int = 0
    reads_passing_filters: int = 0
    reads_with_multiple_loci: int = 0


class AnnotationIndex:
    def __init__(self, intervals: list[AnnotationInterval], bin_size: int = DEFAULT_ANNOTATION_BIN_SIZE):
        self.bin_size = bin_size
        self._bins: dict[str, dict[int, list[AnnotationInterval]]] = defaultdict(lambda: defaultdict(list))
        for interval in intervals:
            start_bin = interval.start // self.bin_size
            end_bin = interval.end // self.bin_size
            for bin_id in range(start_bin, end_bin + 1):
                self._bins[interval.chrom][bin_id].append(interval)

    def best_label(self, chrom: str, start: int, end: int) -> str | None:
        best_overlap = 0
        best_labels: set[str] = set()
        seen: set[tuple[str, int, int, str]] = set()
        for alias in chrom_aliases(chrom):
            chrom_bins = self._bins.get(alias)
            if not chrom_bins:
                continue
            start_bin = start // self.bin_size
            end_bin = end // self.bin_size
            for bin_id in range(start_bin, end_bin + 1):
                for interval in chrom_bins.get(bin_id, []):
                    interval_key = (interval.chrom, interval.start, interval.end, interval.label)
                    if interval_key in seen:
                        continue
                    seen.add(interval_key)
                    overlap = overlap_size(start, end, interval.start, interval.end)
                    if overlap <= 0:
                        continue
                    if overlap > best_overlap:
                        best_overlap = overlap
                        best_labels = {interval.label}
                    elif overlap == best_overlap:
                        best_labels.add(interval.label)
        if not best_labels:
            return None
        return "|".join(sorted(best_labels))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Rank loci supported by split long-read alignments. The script scans "
            "primary alignments with SA tags, collapses each read to distinct loci, "
            "and reports the locus pairs with the most read support."
        )
    )
    parser.add_argument(
        "bam",
        help="Input BAM/CRAM path or samtools-readable URL/object path.",
    )
    parser.add_argument(
        "--annotation",
        type=Path,
        help=(
            "Optional BED/GTF/GFF/GFF3 annotation file used to turn alignment loci "
            "into gene-like labels. If absent or no feature overlaps, the script "
            "falls back to genomic windows."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Optional TSV output path. Defaults to stdout.",
    )
    parser.add_argument(
        "--samtools",
        default="samtools",
        help="Path to samtools. Default: samtools.",
    )
    parser.add_argument(
        "--count-mode",
        choices=("pairwise", "set"),
        default="pairwise",
        help=(
            "pairwise: each read supports every distinct locus pair it touches. "
            "set: count each exact multi-locus set once. Default: pairwise."
        ),
    )
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=20,
        help="Minimum MAPQ for each segment retained from a split read. Default: 20.",
    )
    parser.add_argument(
        "--min-ref-span",
        type=int,
        default=50,
        help="Minimum reference span for each retained segment. Default: 50 bp.",
    )
    parser.add_argument(
        "--window-size",
        type=int,
        default=10_000,
        help=(
            "Fallback genomic window size used when annotation labels are not "
            "available. Default: 10000."
        ),
    )
    parser.add_argument(
        "--min-support",
        type=int,
        default=1,
        help="Only emit rows with at least this many supporting reads. Default: 1.",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=0,
        help="Only emit the top N rows after sorting by support. Default: all rows.",
    )
    parser.add_argument(
        "--show-read-names",
        action="store_true",
        help="Append an example_read_names column with up to --max-read-names read IDs.",
    )
    parser.add_argument(
        "--max-read-names",
        type=int,
        default=10,
        help="Maximum example read names to retain per row. Default: 10.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        if args.window_size <= 0:
            raise SplitReadError("--window-size must be a positive integer.")
        if args.min_mapq < 0:
            raise SplitReadError("--min-mapq must be zero or greater.")
        if args.min_ref_span <= 0:
            raise SplitReadError("--min-ref-span must be a positive integer.")
        if args.min_support <= 0:
            raise SplitReadError("--min-support must be a positive integer.")
        if args.top < 0:
            raise SplitReadError("--top must be zero or greater.")
        if args.max_read_names < 0:
            raise SplitReadError("--max-read-names must be zero or greater.")

        ensure_tool_available(args.samtools)
        bam_source = args.bam
        if not is_remote_alignment_source(bam_source):
            bam_path = Path(bam_source).expanduser()
            if not bam_path.exists():
                raise SplitReadError(f"Input alignment file not found: {bam_path}")
            bam_source = str(bam_path)

        annotation_index = None
        if args.annotation:
            annotation_path = args.annotation.expanduser()
            if not annotation_path.exists():
                raise SplitReadError(f"Annotation file not found: {annotation_path}")
            annotation_index = load_annotation(annotation_path)

        results, stats = summarize_split_loci(
            bam_source=bam_source,
            samtools=args.samtools,
            annotation_index=annotation_index,
            count_mode=args.count_mode,
            min_mapq=args.min_mapq,
            min_ref_span=args.min_ref_span,
            window_size=args.window_size,
            show_read_names=args.show_read_names,
            max_read_names=args.max_read_names,
        )
        write_results(
            results=results,
            output_path=args.output,
            count_mode=args.count_mode,
            min_support=args.min_support,
            top_n=args.top,
            show_read_names=args.show_read_names,
        )
        print_scan_summary(stats, annotation_index is not None)
        return 0
    except SplitReadError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


def summarize_split_loci(
    bam_source: str,
    samtools: str,
    annotation_index: AnnotationIndex | None,
    count_mode: str,
    min_mapq: int,
    min_ref_span: int,
    window_size: int,
    show_read_names: bool,
    max_read_names: int,
) -> tuple[dict[tuple[str, ...], SupportRecord], ScanStats]:
    results: dict[tuple[str, ...], SupportRecord] = {}
    stats = ScanStats()
    for line in iter_primary_alignments(bam_source, samtools):
        stats.primary_alignments += 1
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            continue
        qname = fields[0]
        chrom = fields[2]
        pos = parse_int(fields[3], "POS")
        mapq = parse_int(fields[4], "MAPQ")
        cigar = fields[5]
        if chrom == "*" or cigar == "*":
            continue
        sa_value = find_tag_value(fields[11:], "SA")
        if not sa_value:
            continue
        stats.primary_with_sa += 1

        segments = [build_segment(chrom, pos, mapq, cigar)]
        segments.extend(parse_sa_tag(sa_value))
        retained_labels = distinct_locus_labels(
            segments=segments,
            annotation_index=annotation_index,
            min_mapq=min_mapq,
            min_ref_span=min_ref_span,
            window_size=window_size,
        )
        if len(retained_labels) < 2:
            continue
        stats.reads_passing_filters += 1

        if count_mode == "pairwise":
            event_keys = list(combinations(sorted(retained_labels), 2))
        else:
            event_keys = [tuple(sorted(retained_labels))]
        if not event_keys:
            continue

        stats.reads_with_multiple_loci += 1
        for key in event_keys:
            record = results.setdefault(key, SupportRecord())
            record.count += 1
            if show_read_names and len(record.example_reads) < max_read_names:
                record.example_reads.append(qname)
    return results, stats


def iter_primary_alignments(bam_source: str, samtools: str):
    command = [samtools, "view", "-F", "2308", bam_source]
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise SplitReadError(f"Failed to run {' '.join(command)}: {exc}") from exc

    assert process.stdout is not None
    assert process.stderr is not None
    try:
        for line in process.stdout:
            yield line
    finally:
        process.stdout.close()
    stderr_text = process.stderr.read()
    process.stderr.close()
    return_code = process.wait()
    if return_code != 0:
        raise SplitReadError(
            f"samtools view failed for {bam_source} with exit code {return_code}: "
            f"{stderr_text.strip() or 'no stderr output'}"
        )


def distinct_locus_labels(
    segments: list[AlignmentSegment],
    annotation_index: AnnotationIndex | None,
    min_mapq: int,
    min_ref_span: int,
    window_size: int,
) -> list[str]:
    labels: list[str] = []
    seen: set[str] = set()
    for segment in segments:
        if segment.mapq < min_mapq:
            continue
        if segment.ref_span < min_ref_span:
            continue
        label = None
        if annotation_index is not None:
            label = annotation_index.best_label(segment.chrom, segment.start, segment.end)
        if label is None:
            label = format_window_label(segment.chrom, segment.start, segment.end, window_size)
        if label in seen:
            continue
        seen.add(label)
        labels.append(label)
    return labels


def write_results(
    results: dict[tuple[str, ...], SupportRecord],
    output_path: Path | None,
    count_mode: str,
    min_support: int,
    top_n: int,
    show_read_names: bool,
) -> None:
    rows = [
        (key, record)
        for key, record in results.items()
        if record.count >= min_support
    ]
    rows.sort(key=lambda item: (-item[1].count, item[0]))
    if top_n:
        rows = rows[:top_n]

    if output_path is None:
        handle: TextIO = sys.stdout
        close_handle = False
    else:
        resolved_output = output_path.expanduser()
        resolved_output.parent.mkdir(parents=True, exist_ok=True)
        handle = resolved_output.open("w", encoding="utf-8")
        close_handle = True

    try:
        if count_mode == "pairwise":
            columns = ["locus_1", "locus_2", "supporting_reads"]
        else:
            columns = ["loci", "supporting_reads"]
        if show_read_names:
            columns.append("example_read_names")
        print("\t".join(columns), file=handle)
        for key, record in rows:
            if count_mode == "pairwise":
                fields = [key[0], key[1], str(record.count)]
            else:
                fields = [" | ".join(key), str(record.count)]
            if show_read_names:
                fields.append(",".join(record.example_reads))
            print("\t".join(fields), file=handle)
    finally:
        if close_handle:
            handle.close()


def print_scan_summary(stats: ScanStats, used_annotation: bool) -> None:
    annotation_note = "with annotation labels" if used_annotation else "with coordinate windows"
    print(
        (
            f"Scanned {stats.primary_alignments} primary alignments; "
            f"{stats.primary_with_sa} had SA tags; "
            f"{stats.reads_passing_filters} split reads passed filters; "
            f"{stats.reads_with_multiple_loci} contributed reportable events "
            f"({annotation_note})."
        ),
        file=sys.stderr,
    )


def load_annotation(path: Path) -> AnnotationIndex:
    suffixes = [suffix.lower() for suffix in path.suffixes]
    if suffixes[-2:] == [".bed", ".gz"] or suffixes[-1:] == [".bed"]:
        intervals = load_bed_annotation(path)
    else:
        intervals = load_gtf_like_annotation(path)
    if not intervals:
        raise SplitReadError(f"No usable annotation intervals were parsed from {path}")
    return AnnotationIndex(intervals)


def load_bed_annotation(path: Path) -> list[AnnotationInterval]:
    aggregates: dict[tuple[str, str], tuple[int, int, str]] = {}
    with open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            start0 = parse_int(parts[1], "BED start")
            end = parse_int(parts[2], "BED end")
            if end <= start0:
                continue
            label = parts[3].strip() if len(parts) >= 4 and parts[3].strip() else f"{chrom}:{start0 + 1}-{end}"
            clean = clean_label(label)
            key = (chrom, clean)
            start = start0 + 1
            existing = aggregates.get(key)
            if existing is None:
                aggregates[key] = (start, end, clean)
            else:
                aggregates[key] = (min(existing[0], start), max(existing[1], end), clean)
    return [
        AnnotationInterval(chrom=chrom, start=start, end=end, label=label)
        for (chrom, _), (start, end, label) in sorted(aggregates.items())
    ]


def load_gtf_like_annotation(path: Path) -> list[AnnotationInterval]:
    aggregates: dict[tuple[str, str], tuple[int, int, str]] = {}
    with open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            chrom = parts[0]
            start = parse_int(parts[3], "annotation start")
            end = parse_int(parts[4], "annotation end")
            if end < start:
                continue
            attributes = parse_attributes(parts[8])
            label = choose_annotation_label(attributes)
            if not label:
                continue
            entity_id = choose_annotation_entity_id(attributes, label)
            key = (chrom, entity_id)
            clean = clean_label(label)
            existing = aggregates.get(key)
            if existing is None:
                aggregates[key] = (start, end, clean)
            else:
                aggregates[key] = (min(existing[0], start), max(existing[1], end), existing[2])
    return [
        AnnotationInterval(chrom=chrom, start=start, end=end, label=label)
        for (chrom, _), (start, end, label) in sorted(aggregates.items())
    ]


def open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def parse_attributes(attributes_text: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for raw_field in attributes_text.split(";"):
        field = raw_field.strip()
        if not field:
            continue
        if "=" in field and (" " not in field or field.index("=") < field.index(" ")):
            key, value = field.split("=", 1)
        else:
            parts = field.split(None, 1)
            if len(parts) != 2:
                continue
            key, value = parts
        value = value.strip().strip('"')
        if key and value:
            attributes[key] = value
    return attributes


def choose_annotation_label(attributes: dict[str, str]) -> str | None:
    for key in (
        "gene_name",
        "gene_symbol",
        "gene",
        "gene_id",
        "Name",
        "transcript_name",
        "transcript_id",
        "ID",
    ):
        value = attributes.get(key, "").strip()
        if value and value not in {".", "-"}:
            return value
    return None


def choose_annotation_entity_id(attributes: dict[str, str], fallback_label: str) -> str:
    for key in ("gene_id", "ID", "transcript_id", "Parent", "Name"):
        value = attributes.get(key, "").strip()
        if value and value not in {".", "-"}:
            return value
    return clean_label(fallback_label)


def parse_sa_tag(sa_value: str) -> list[AlignmentSegment]:
    segments: list[AlignmentSegment] = []
    for raw_entry in sa_value.rstrip(";").split(";"):
        if not raw_entry:
            continue
        parts = raw_entry.split(",")
        if len(parts) < 6:
            continue
        chrom = parts[0]
        start = parse_int(parts[1], "SA POS")
        cigar = parts[3]
        mapq = parse_int(parts[4], "SA MAPQ")
        segments.append(build_segment(chrom, start, mapq, cigar))
    return segments


def build_segment(chrom: str, start: int, mapq: int, cigar: str) -> AlignmentSegment:
    ref_span = cigar_reference_span(cigar)
    if ref_span <= 0:
        raise SplitReadError(f"Could not determine reference span from CIGAR {cigar!r}")
    return AlignmentSegment(chrom=chrom, start=start, end=start + ref_span - 1, mapq=mapq)


def cigar_reference_span(cigar: str) -> int:
    if cigar == "*" or not cigar:
        return 0
    span = 0
    parsed = False
    for length_text, op in CIGAR_RE.findall(cigar):
        parsed = True
        if op in REFERENCE_CONSUMING_CIGAR_OPS:
            span += int(length_text)
    if not parsed:
        raise SplitReadError(f"Malformed CIGAR string: {cigar}")
    return span


def find_tag_value(optional_fields: list[str], tag_name: str) -> str | None:
    prefix = f"{tag_name}:"
    for field in optional_fields:
        if not field.startswith(prefix):
            continue
        parts = field.split(":", 2)
        if len(parts) != 3:
            continue
        return parts[2]
    return None


def format_window_label(chrom: str, start: int, end: int, window_size: int) -> str:
    midpoint = (start + end) // 2
    window_start = (midpoint // window_size) * window_size + 1
    window_end = window_start + window_size - 1
    return f"{chrom}:{window_start}-{window_end}"


def overlap_size(start_a: int, end_a: int, start_b: int, end_b: int) -> int:
    return min(end_a, end_b) - max(start_a, start_b) + 1


def chrom_aliases(chrom: str) -> list[str]:
    aliases = [chrom]
    if chrom.startswith("chr"):
        aliases.append(chrom[3:])
    else:
        aliases.append(f"chr{chrom}")
    return aliases


def clean_label(label: str) -> str:
    return " ".join(label.split())


def is_remote_alignment_source(source: str) -> bool:
    return "://" in source


def parse_int(value: str, field_name: str) -> int:
    try:
        return int(value)
    except ValueError as exc:
        raise SplitReadError(f"Invalid integer for {field_name}: {value!r}") from exc


def ensure_tool_available(tool_name: str) -> None:
    if shutil.which(tool_name):
        return
    raise SplitReadError(f"Required tool not found on PATH: {tool_name}")


if __name__ == "__main__":
    raise SystemExit(main())
