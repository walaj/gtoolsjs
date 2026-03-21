# BAM Region Subsetter

This folder contains a standalone CLI that subsets one genomic region from a list of BAM files and writes both the subsetted `.bam` files and their `.bai` indices locally.

It supports three modes:

- `direct`: use local `samtools` directly against local paths, `https://...`, or `gs://...` BAMs.
- `cloud`: create a short-lived Google Compute Engine VM, run the same extraction there, copy the results back, and delete the VM.
- `auto`: try `direct` first, then fall back to `cloud` if local remote access is not available or fails.

## Input format

Create a text file with one entry per line:

```text
# Plain path or URL
gs://my-public-bucket/sample1.bam
https://storage.googleapis.com/my-public-bucket/sample2.bam

# Or an explicit label plus a path/URL
tumor_a	gs://my-public-bucket/tumor_a.bam
normal_a	https://storage.googleapis.com/my-public-bucket/normal_a.bam
```

Comments and blank lines are ignored.

Each input BAM must also have an accessible index in the usual place, such as
`sample.bam.bai` or `sample.bai`, because `samtools view <bam> <region>` relies on random access.

## Direct mode

This is the fastest path if your local `samtools` can read the remote sources directly.

```bash
python3 bam_region_subsetter/subset_bams.py \
  --mode direct \
  --region chr1:1234-5679 \
  --bam-list bam_region_subsetter/public_bams.example.txt \
  --output-dir ./tmp/subsets
```

For `gs://...` sources, `samtools --version` ideally shows HTSlib built with `GCS=yes`. If it only has `libcurl=yes`, this tool will try the equivalent public `https://storage.googleapis.com/...` URL instead.

## Auto mode

This tries direct access first and falls back to a temporary VM if direct remote access fails.

```bash
python3 bam_region_subsetter/subset_bams.py \
  --mode auto \
  --region chr1:1234-5679 \
  --bam-list ./public_bams.txt \
  --output-dir ./subsets \
  --project my-gcp-project \
  --zone us-central1-a
```

## Cloud mode

Cloud mode requires:

- `gcloud` installed and authenticated
- a configured project and zone, or `--project` / `--zone`
- permission to create, SSH into, SCP from, and delete Compute Engine instances
- remote BAMs that are publicly readable or otherwise readable from the VM

The temporary VM uses a Debian image, installs `samtools` if needed, runs the same script in `direct` mode on the VM, copies the `output/` directory back to your machine with `gcloud compute scp`, and then deletes the VM.

Example:

```bash
python3 bam_region_subsetter/subset_bams.py \
  --mode cloud \
  --region chr1:1234-5679 \
  --bam-list ./public_bams.txt \
  --output-dir ./subsets \
  --project my-gcp-project \
  --zone us-central1-a \
  --vm-machine-type e2-small
```

Useful flags:

- `--force`: overwrite existing outputs
- `--threads 8`: pass more threads to `samtools`
- `--keep-instance-on-error`: keep the VM around if cloud execution fails
- `--vm-max-run-duration 30m`: safety cap so the VM auto-terminates if cleanup is interrupted

## Split-read locus summarizer

`list_split_read_loci.py` is a separate helper for a rough structural-variant-style pass over long-read alignments. It accepts the same kind of `samtools`-readable local path or remote URL/object path as input, scans primary alignments that carry an `SA` tag, keeps split segments that pass simple MAPQ/span filters, collapses them to distinct loci, and ranks the supported locus combinations by read count.

By default it reports pairwise locus support. If you provide a BED/GTF/GFF/GFF3 annotation file, overlapping segments are labeled with gene-like names; otherwise the script falls back to coarse genomic windows such as `chr4:168720001-168730000`.

Example without annotation:

```bash
python3 bam_region_subsetter/list_split_read_loci.py \
  ./my_long_reads.bam \
  --min-mapq 20 \
  --min-ref-span 100 \
  --window-size 10000
```

Example with gene labels:

```bash
python3 bam_region_subsetter/list_split_read_loci.py \
  ./my_long_reads.bam \
  --annotation ./genes.gtf.gz \
  --min-mapq 20 \
  --min-ref-span 100 \
  --output ./split_loci.tsv
```

Useful flags:

- `--count-mode set`: count exact multi-locus read sets instead of all pairwise combinations
- `--min-support 2`: only emit events with at least two supporting reads
- `--top 50`: only keep the top 50 rows after sorting by support
- `--show-read-names`: append a short example read-name list for each reported event
- `--samtools /path/to/samtools`: use a non-default `samtools`

## Read-name extraction between BAMs

`extract_reads_by_name_from_bam.sh` takes all read names from one BAM and extracts matching alignments from a second BAM.

It does this in two passes:

- pass 1: collect unique QNAMEs from the source BAM
- pass 2: stream the target BAM in its original order and keep records whose QNAME is in that set

This means the target BAM does not need to be read-name sorted.

Example:

```bash
./bam_region_subsetter/extract_reads_by_name_from_bam.sh \
  ./source_hits.bam \
  ./full_dataset.bam \
  ./matching_reads.bam
```

Useful flag:

- `--primary-only`: restrict both source-name collection and emitted records to primary alignments

## Outputs

For each input BAM, the script writes:

- a subsetted BAM named like `001_sample1.chr1_1234_5679.bam`
- a BAM index next to it, `001_sample1.chr1_1234_5679.bam.bai`
- a summary JSON like `subset_summary.chr1_1234_5679.json`

The numeric prefix keeps filenames unique even if different BAM URLs share the same basename.
