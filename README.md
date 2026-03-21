# BioCoord Workbench

A zero-build local web app for fast, gene-centric bioinformatics lookups.

## What it does

- Looks up a gene symbol and builds a landing page with:
  - Ensembl gene metadata
  - Canonical Ensembl transcript and protein
  - A preferred gene-level UniProt callout that favors reviewed Swiss-Prot entries when available
  - A separate canonical-transcript-linked UniProt callout when that differs from the preferred gene-level UniProt entry
  - Transcript-scoped RefSeq transcript and protein accessions with direct NCBI links
  - UniProt accessions and a transcript-to-RefSeq-to-UniProt mapping table
  - Transcript-by-transcript exon tables with genomic and cDNA coordinate spans
- Resolves a protein change such as `p.G12D` into transcript-level `hgvsc` values and genomic coordinates through Ensembl VEP
- Maps cDNA, CDS, or protein-translation intervals to genomic coordinates through Ensembl map endpoints
- For human requests, attempts a second projection to the alternate assembly (`GRCh37` <-> `GRCh38`)

## Run it

```bash
python3 server.py
```

Then open `http://127.0.0.1:8124` in a browser.

## Extra utilities

- `bam_region_subsetter/` contains a standalone CLI for pulling a genomic interval out of a list of BAM files, either directly with `samtools` or via a short-lived Google Compute Engine VM fallback.

## Implementation notes

- No Node or package manager is required.
- The backend uses only the Python standard library.
- The frontend is plain HTML, CSS, and JavaScript.
- The app caches remote JSON under `.cache/` so repeat lookups can run locally.
- Set `BIOCOORD_REMOTE_MODE=offline` to force cache-only operation, or `BIOCOORD_REMOTE_MODE=refresh` to ignore cached responses and refetch.
- The app is Ensembl-backed for gene structure and coordinate mapping. RefSeq accessions come from Ensembl transcript/protein cross-references, and canonical UniProt summaries come from the UniProt REST API.

## Current scope and limitations

- The UI defaults to `homo_sapiens` and the two human builds `grch37` / `grch38`.
- External enrichment can be scoped to the canonical transcript, the top 10 transcripts, or all transcripts.
- The gene page also has a display filter to hide predicted or unreviewed accessions such as `XM_`, `XR_`, `XP_`, and UniProt TrEMBL entries.
- Protein-only HGVS strings can be ambiguous. If you omit a transcript or protein accession, the app tries the canonical Ensembl transcript/protein first and then a gene-scoped HGVS form.
- Direct coordinate mapping currently expects Ensembl stable IDs for the `identifier` field.
- Exon cDNA spans are computed from ordered exon lengths in transcript space. This is practical for transcript overview pages, but it is not a replacement for dedicated transcript annotation pipelines.
- A true full local mirror of Ensembl, RefSeq, and UniProt is not bundled here. The cache is the practical local-first layer for this MVP.
