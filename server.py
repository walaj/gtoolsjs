#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from http import HTTPStatus
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import parse_qs, quote, urlencode, urlparse
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
STATIC_DIR = ROOT / "static"
CACHE_DIR = ROOT / ".cache"
DEFAULT_PORT = int(os.environ.get("PORT", "8124"))
USER_AGENT = "BioCoordWorkbench/0.1"
REMOTE_MODE = os.environ.get("BIOCOORD_REMOTE_MODE", "live").strip().lower()
BUILD_BASE_URLS = {
    "grch38": "https://rest.ensembl.org",
    "grch37": "https://grch37.rest.ensembl.org",
}
MAP_ENDPOINTS = {
    "cdna": "cdna",
    "cds": "cds",
    "translation": "translation",
}
AA_ONE_TO_THREE = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "Q": "Gln",
    "E": "Glu",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
    "*": "Ter",
}


@dataclass
class ApiProblem(Exception):
    message: str
    status: int = HTTPStatus.BAD_REQUEST
    detail: str | None = None


class EnsemblClient:
    def __init__(self, build: str) -> None:
        normalized = normalize_build(build)
        self.build = normalized
        self.base_url = BUILD_BASE_URLS[normalized]

    def get_json(self, path: str, params: dict[str, Any] | None = None) -> Any:
        query = urlencode(params or {}, doseq=True)
        url = f"{self.base_url}{path}"
        if query:
            separator = "&" if "?" in url else "?"
            url = f"{url}{separator}{query}"
        cached = load_cached_json("ensembl", url)
        if cached is not None and REMOTE_MODE != "refresh":
            return cached
        if REMOTE_MODE == "offline":
            raise ApiProblem(
                "Offline mode is enabled and this Ensembl request is not cached yet.",
                status=HTTPStatus.SERVICE_UNAVAILABLE,
                detail=url,
            )
        request = Request(
            url,
            headers={
                "Accept": "application/json",
                "Content-Type": "application/json",
                "User-Agent": USER_AGENT,
            },
        )
        data = request_json(request, url, "Ensembl")
        store_cached_json("ensembl", url, data)
        return data


def cache_file_path(provider: str, key: str) -> Path:
    digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
    return CACHE_DIR / provider / f"{digest}.json"


def load_cached_json(provider: str, key: str) -> Any | None:
    cache_path = cache_file_path(provider, key)
    if not cache_path.exists():
        return None
    try:
        with cache_path.open("r", encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, json.JSONDecodeError):
        return None


def store_cached_json(provider: str, key: str, payload: Any) -> None:
    cache_path = cache_file_path(provider, key)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with cache_path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle)


def fetch_remote_json(url: str, provider: str) -> Any:
    cached = load_cached_json(provider, url)
    if cached is not None and REMOTE_MODE != "refresh":
        return cached
    if REMOTE_MODE == "offline":
        raise ApiProblem(
            f"Offline mode is enabled and this {provider} request is not cached yet.",
            status=HTTPStatus.SERVICE_UNAVAILABLE,
            detail=url,
        )
    request = Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": USER_AGENT,
        },
    )
    payload = request_json(request, url, provider)
    store_cached_json(provider, url, payload)
    return payload


def request_json(request: Request, url: str, provider: str) -> Any:
    for attempt in range(3):
        try:
            with urlopen(request, timeout=25) as response:
                body = response.read().decode("utf-8")
            return json.loads(body)
        except HTTPError as exc:
            error_body = exc.read().decode("utf-8", errors="replace")
            if exc.code == HTTPStatus.TOO_MANY_REQUESTS and attempt < 2:
                retry_after = exc.headers.get("Retry-After")
                wait_seconds = float(retry_after) if retry_after else float(attempt + 1)
                time.sleep(min(wait_seconds, 5.0))
                continue
            detail = error_body.strip() or exc.reason
            raise ApiProblem(
                message=f"Upstream {provider} request failed with HTTP {exc.code}.",
                status=exc.code,
                detail=detail,
            ) from exc
        except URLError as exc:
            raise ApiProblem(
                message=f"Unable to reach {provider}.",
                status=HTTPStatus.BAD_GATEWAY,
                detail=str(exc.reason),
            ) from exc
        except json.JSONDecodeError as exc:
            raise ApiProblem(
                message=f"{provider} returned a non-JSON response.",
                status=HTTPStatus.BAD_GATEWAY,
                detail=str(exc),
            ) from exc
    raise ApiProblem(
        message=f"Unable to complete the {provider} request after retries.",
        status=HTTPStatus.BAD_GATEWAY,
        detail=url,
    )


class AppHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, directory=str(STATIC_DIR), **kwargs)

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        if parsed.path.startswith("/api/"):
            self.handle_api(parsed)
            return
        if parsed.path in {"/", ""}:
            self.path = "/index.html"
        super().do_GET()

    def handle_api(self, parsed: Any) -> None:
        query = {key: values[-1] for key, values in parse_qs(parsed.query).items() if values}
        try:
            if parsed.path == "/api/health":
                self.write_json({"ok": True})
                return
            if parsed.path == "/api/gene":
                payload = gene_lookup(
                    symbol=require_param(query, "symbol"),
                    species=query.get("species", "homo_sapiens"),
                    build=query.get("build", "grch38"),
                    xref_scope=query.get("xref_scope", "top10"),
                    include_uniprot_summary=query.get("include_uniprot_summary", "true"),
                )
                self.write_json(payload)
                return
            if parsed.path == "/api/protein-change":
                payload = protein_change_lookup(
                    symbol=query.get("symbol", ""),
                    protein_change=require_param(query, "protein_change"),
                    accession=query.get("accession", ""),
                    species=query.get("species", "homo_sapiens"),
                    build=query.get("build", "grch38"),
                )
                self.write_json(payload)
                return
            if parsed.path == "/api/map":
                payload = direct_coordinate_map(
                    identifier=require_param(query, "identifier"),
                    coordinate_type=require_param(query, "coordinate_type"),
                    region=require_param(query, "region"),
                    species=query.get("species", "homo_sapiens"),
                    build=query.get("build", "grch38"),
                )
                self.write_json(payload)
                return
            raise ApiProblem("Unknown endpoint.", status=HTTPStatus.NOT_FOUND)
        except ApiProblem as exc:
            self.write_json(
                {
                    "ok": False,
                    "error": exc.message,
                    "detail": exc.detail,
                },
                status=exc.status,
            )
        except Exception as exc:  # pragma: no cover - defensive fallback for runtime debugging
            self.write_json(
                {
                    "ok": False,
                    "error": "Unexpected server error.",
                    "detail": str(exc),
                },
                status=HTTPStatus.INTERNAL_SERVER_ERROR,
            )

    def write_json(self, payload: Any, status: int = HTTPStatus.OK) -> None:
        body = json.dumps(payload, indent=2).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def require_param(query: dict[str, str], name: str) -> str:
    value = (query.get(name) or "").strip()
    if not value:
        raise ApiProblem(f"Missing required parameter: {name}")
    return value


def normalize_build(build: str) -> str:
    normalized = (build or "grch38").strip().lower()
    if normalized not in BUILD_BASE_URLS:
        raise ApiProblem("Unsupported build. Use grch37 or grch38.")
    return normalized


def normalize_xref_scope(scope: str) -> str:
    normalized = (scope or "top10").strip().lower()
    if normalized not in {"canonical", "top10", "all"}:
        raise ApiProblem("Unsupported xref scope. Use canonical, top10, or all.")
    return normalized


def boolish(value: Any) -> bool:
    return str(value).lower() in {"1", "true", "yes", "y"}


def safe_list(value: Any) -> list[Any]:
    return value if isinstance(value, list) else []


def optional_json(
    client: EnsemblClient,
    path: str,
    params: dict[str, Any] | None = None,
    *,
    default: Any,
    swallow_statuses: tuple[int, ...] = (HTTPStatus.NOT_FOUND,),
) -> Any:
    try:
        return client.get_json(path, params)
    except ApiProblem as exc:
        if exc.status in swallow_statuses:
            return default
        raise


def empty_xref_summary() -> dict[str, list[dict[str, Any]]]:
    return {"uniprot": [], "refseq_transcripts": [], "refseq_proteins": []}


def build_external_link(accession: str, source: str) -> str | None:
    source_lower = source.lower()
    if accession.startswith(("NM_", "NR_", "XM_", "XR_")):
        return f"https://www.ncbi.nlm.nih.gov/nuccore/{accession}"
    if accession.startswith(("NP_", "XP_", "YP_")):
        return f"https://www.ncbi.nlm.nih.gov/protein/{accession}"
    if "uniprot" in source_lower:
        return f"https://www.uniprot.org/uniprotkb/{accession}"
    return None


def unique_xrefs(items: list[dict[str, Any]]) -> list[dict[str, Any]]:
    seen: set[tuple[str, str]] = set()
    output: list[dict[str, Any]] = []
    for item in items:
        accession = str(item.get("accession") or item.get("display_id") or "").strip()
        source = str(item.get("source") or item.get("dbname") or "").strip()
        key = (accession, source)
        if not accession or key in seen:
            continue
        seen.add(key)
        output.append(item)
    return output


def summarize_xrefs(xrefs: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    uniprot: list[dict[str, Any]] = []
    refseq_transcripts: list[dict[str, Any]] = []
    refseq_proteins: list[dict[str, Any]] = []

    for xref in xrefs:
        source = str(xref.get("dbname") or "")
        source_lower = source.lower()
        accession = str(xref.get("primary_id") or xref.get("display_id") or "")
        item = {
            "accession": accession,
            "display_id": xref.get("display_id") or accession,
            "description": xref.get("description") or "",
            "source": source,
            "link": build_external_link(accession, source),
        }
        if not accession:
            continue
        if "uniprot" in source_lower:
            uniprot.append(item)
        if accession.startswith(("NM_", "NR_", "XM_", "XR_")):
            refseq_transcripts.append(item)
        if accession.startswith(("NP_", "XP_", "YP_")):
            refseq_proteins.append(item)

    return {
        "uniprot": unique_xrefs(uniprot),
        "refseq_transcripts": unique_xrefs(refseq_transcripts),
        "refseq_proteins": unique_xrefs(refseq_proteins),
    }


def choose_xref_targets(transcripts: list[dict[str, Any]], scope: str) -> list[dict[str, Any]]:
    normalized_scope = normalize_xref_scope(scope)
    if normalized_scope == "canonical":
        return transcripts[:1]
    if normalized_scope == "top10":
        return transcripts[:10]
    return transcripts


def transcript_xref_bundle(client: EnsemblClient, species: str, transcript: dict[str, Any]) -> dict[str, Any]:
    transcript_summary = summarize_xrefs(
        safe_list(
            optional_json(
                client,
                f"/xrefs/id/{quote(transcript['id'])}",
                {"species": species},
                default=[],
                swallow_statuses=(HTTPStatus.NOT_FOUND, HTTPStatus.TOO_MANY_REQUESTS),
            )
        )
    )
    translation_summary = empty_xref_summary()
    translation_id = transcript.get("translation_id")
    if translation_id:
        translation_summary = summarize_xrefs(
            safe_list(
                optional_json(
                    client,
                    f"/xrefs/id/{quote(translation_id)}",
                    {"species": species},
                    default=[],
                    swallow_statuses=(HTTPStatus.NOT_FOUND, HTTPStatus.TOO_MANY_REQUESTS),
                )
            )
        )
    return {
        **transcript,
        "xref_summary": {
            "refseq_transcripts": transcript_summary["refseq_transcripts"],
            "refseq_proteins": translation_summary["refseq_proteins"],
            "uniprot": translation_summary["uniprot"],
        },
    }


def aggregate_transcript_xrefs(transcripts: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    buckets: dict[str, dict[tuple[str, str], dict[str, Any]]] = {
        "uniprot": {},
        "refseq_transcripts": {},
        "refseq_proteins": {},
    }
    for transcript in transcripts:
        summary = transcript.get("xref_summary") or empty_xref_summary()
        for key in buckets:
            for item in summary.get(key, []):
                bucket_key = (item["accession"], item["source"])
                existing = buckets[key].get(bucket_key)
                if existing is None:
                    buckets[key][bucket_key] = {
                        **item,
                        "is_canonical": transcript.get("is_canonical", False),
                        "transcript_ids": [transcript["id"]],
                    }
                    continue
                existing["is_canonical"] = existing["is_canonical"] or transcript.get("is_canonical", False)
                if transcript["id"] not in existing["transcript_ids"]:
                    existing["transcript_ids"].append(transcript["id"])
    return {key: list(bucket.values()) for key, bucket in buckets.items()}


def pick_canonical_transcript_uniprot(transcripts: list[dict[str, Any]]) -> dict[str, Any] | None:
    canonical = next((item for item in transcripts if item.get("is_canonical")), None)
    if not canonical:
        return None
    candidates = canonical.get("xref_summary", {}).get("uniprot", [])
    if not candidates:
        return None
    swissprot = next((item for item in candidates if "swissprot" in item["source"].lower()), None)
    return swissprot or candidates[0]


def pick_preferred_uniprot(transcripts: list[dict[str, Any]]) -> dict[str, Any] | None:
    candidates: list[dict[str, Any]] = []
    for transcript in transcripts:
        for item in transcript.get("xref_summary", {}).get("uniprot", []):
            candidates.append({**item, "linked_to_canonical_transcript": transcript.get("is_canonical", False)})
    if not candidates:
        return None
    candidates.sort(
        key=lambda item: (
            "swissprot" not in item["source"].lower(),
            not item.get("linked_to_canonical_transcript", False),
            item["accession"],
        )
    )
    return candidates[0]


def fetch_uniprot_summary(accession: str) -> dict[str, Any] | None:
    base_accession = accession.split("-", 1)[0]
    try:
        payload = fetch_remote_json(
            f"https://rest.uniprot.org/uniprotkb/{quote(base_accession)}.json",
            "uniprot",
        )
    except ApiProblem:
        return None

    protein_description = payload.get("proteinDescription") or {}
    recommended_name = (protein_description.get("recommendedName") or {}).get("fullName") or {}
    sequence = payload.get("sequence") or {}
    return {
        "accession": payload.get("primaryAccession") or base_accession,
        "entry_id": payload.get("uniProtkbId"),
        "entry_type": payload.get("entryType"),
        "protein_name": recommended_name.get("value"),
        "gene_name": ((payload.get("genes") or [{}])[0].get("geneName") or {}).get("value"),
        "organism": (payload.get("organism") or {}).get("scientificName"),
        "sequence_length": sequence.get("length"),
        "link": f"https://www.uniprot.org/uniprotkb/{payload.get('primaryAccession') or base_accession}",
    }


def sort_transcripts(transcripts: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return sorted(
        transcripts,
        key=lambda item: (
            not item.get("is_canonical", False),
            not item.get("mane_select", False),
            item.get("biotype") != "protein_coding",
            -(item.get("cdna_length") or 0),
            item.get("id") or "",
        ),
    )


def format_strand(value: Any) -> str:
    return "+" if str(value) in {"1", "+1"} else "-"


def format_region(seq_region_name: str | None, start: Any, end: Any, strand: Any) -> str:
    if seq_region_name is None or start is None or end is None:
        return ""
    return f"{seq_region_name}:{int(start):,}-{int(end):,} ({format_strand(strand)})"


def normalize_transcript(transcript: dict[str, Any], canonical_id: str | None) -> dict[str, Any]:
    strand = transcript.get("strand", 1)
    seq_region_name = transcript.get("seq_region_name")
    exons = safe_list(transcript.get("Exon"))
    ordered_exons = sorted(
        exons,
        key=lambda exon: (int(exon.get("start", 0)), int(exon.get("end", 0))),
        reverse=str(strand) == "-1",
    )

    normalized_exons: list[dict[str, Any]] = []
    cdna_cursor = 1
    for index, exon in enumerate(ordered_exons, start=1):
        start = int(exon.get("start", 0))
        end = int(exon.get("end", 0))
        length = (end - start) + 1 if start and end else None
        cdna_start = cdna_cursor if length else None
        cdna_end = (cdna_cursor + length - 1) if length else None
        if cdna_end:
            cdna_cursor = cdna_end + 1
        normalized_exons.append(
            {
                "number": index,
                "id": exon.get("id"),
                "start": start,
                "end": end,
                "length": length,
                "strand": strand,
                "seq_region_name": seq_region_name,
                "genomic_coordinates": format_region(seq_region_name, start, end, strand),
                "cdna_start": cdna_start,
                "cdna_end": cdna_end,
                "cdna_coordinates": f"cDNA {cdna_start}-{cdna_end}" if cdna_start and cdna_end else "",
            }
        )

    translation = transcript.get("Translation") if isinstance(transcript.get("Translation"), dict) else {}
    transcript_id = transcript.get("id")
    transcript_version = transcript.get("version")
    display_id = transcript_id if transcript_version is None else f"{transcript_id}.{transcript_version}"

    mane = transcript.get("MANE") or {}
    mane_select = bool(mane) or boolish(transcript.get("is_mane_select"))

    return {
        "id": transcript_id,
        "display_id": display_id,
        "name": transcript.get("display_name") or display_id,
        "biotype": transcript.get("biotype") or "",
        "is_canonical": transcript_id == canonical_id or boolish(transcript.get("is_canonical")),
        "mane_select": mane_select,
        "mane": mane,
        "start": transcript.get("start"),
        "end": transcript.get("end"),
        "strand": strand,
        "length": transcript.get("length"),
        "seq_region_name": seq_region_name,
        "genomic_coordinates": format_region(seq_region_name, transcript.get("start"), transcript.get("end"), strand),
        "translation_id": translation.get("id"),
        "translation_length": translation.get("length"),
        "protein_coding": transcript.get("biotype") == "protein_coding",
        "cdna_length": normalized_exons[-1]["cdna_end"] if normalized_exons else None,
        "exon_count": len(normalized_exons),
        "exons": normalized_exons,
    }


def choose_canonical_transcript(gene: dict[str, Any]) -> str | None:
    canonical = gene.get("canonical_transcript")
    if isinstance(canonical, str) and canonical:
        return canonical.split(".", 1)[0]
    for transcript in safe_list(gene.get("Transcript")):
        if boolish(transcript.get("is_canonical")):
            return transcript.get("id")
    transcripts = safe_list(gene.get("Transcript"))
    if transcripts:
        return transcripts[0].get("id")
    return None


def resolve_gene_id_from_xrefs(client: EnsemblClient, symbol: str, species: str) -> str | None:
    xrefs = safe_list(
        optional_json(
            client,
            f"/xrefs/symbol/{quote(species)}/{quote(symbol)}",
            default=[],
        )
    )
    gene_like = [
        item for item in xrefs
        if str(item.get("type") or item.get("object_type") or "").lower() == "gene"
    ]
    if not gene_like:
        gene_like = [item for item in xrefs if str(item.get("id") or "").upper().startswith("ENSG")]
    for item in gene_like:
        gene_id = item.get("id")
        if gene_id:
            return gene_id
    return None


def fetch_gene_record(client: EnsemblClient, symbol: str, species: str) -> dict[str, Any]:
    lookup = optional_json(
        client,
        f"/lookup/symbol/{quote(species)}/{quote(symbol)}",
        {"expand": 1},
        default=None,
    )
    gene_id = lookup.get("id") if isinstance(lookup, dict) else None
    object_type = str(lookup.get("object_type") or "").lower() if isinstance(lookup, dict) else ""
    if gene_id and object_type and object_type != "gene":
        gene_id = None
    if not gene_id:
        gene_id = resolve_gene_id_from_xrefs(client, symbol, species)
    if not gene_id:
        raise ApiProblem(f"No Ensembl gene found for symbol '{symbol}'.", status=HTTPStatus.NOT_FOUND)
    return client.get_json(
        f"/lookup/id/{quote(gene_id)}",
        {"expand": 1, "mane": 1, "utr": 1, "phenotypes": 1, "species": species},
    )


def gene_lookup(
    symbol: str,
    species: str,
    build: str,
    xref_scope: str = "top10",
    include_uniprot_summary: str | bool = True,
) -> dict[str, Any]:
    client = EnsemblClient(build)
    gene = fetch_gene_record(client, symbol, species)
    canonical_transcript_id = choose_canonical_transcript(gene)

    normalized_transcripts = [
        normalize_transcript(transcript, canonical_transcript_id)
        for transcript in safe_list(gene.get("Transcript"))
    ]
    transcripts = sort_transcripts(normalized_transcripts)
    xref_scope_value = normalize_xref_scope(xref_scope)
    xref_targets = choose_xref_targets(transcripts, xref_scope_value)
    if xref_targets:
        max_workers = 1 if xref_scope_value == "all" else min(4, len(xref_targets))
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            enriched_targets = list(
                executor.map(lambda item: transcript_xref_bundle(client, species, item), xref_targets)
            )
    else:
        enriched_targets = []

    enriched_by_id = {item["id"]: item for item in enriched_targets}
    transcripts = [{**item, **({"xref_summary": enriched_by_id[item["id"]]["xref_summary"]} if item["id"] in enriched_by_id else {})} for item in transcripts]
    canonical_transcript = next((item for item in transcripts if item["id"] == canonical_transcript_id), None)
    canonical_translation_id = canonical_transcript.get("translation_id") if canonical_transcript else None
    aggregate_xrefs = aggregate_transcript_xrefs(enriched_targets)
    canonical_transcript_uniprot = pick_canonical_transcript_uniprot(enriched_targets)
    preferred_uniprot = pick_preferred_uniprot(enriched_targets)
    uniprot_summary = (
        fetch_uniprot_summary(preferred_uniprot["accession"])
        if preferred_uniprot and boolish(include_uniprot_summary)
        else None
    )

    return {
        "ok": True,
        "query": {
            "symbol": symbol,
            "species": species,
            "build": client.build,
        },
        "gene": {
            "id": gene.get("id"),
            "symbol": gene.get("display_name") or symbol,
            "name": gene.get("external_name") or gene.get("display_name") or symbol,
            "description": gene.get("description") or "",
            "biotype": gene.get("biotype") or "",
            "assembly_name": gene.get("assembly_name") or ("GRCh37" if client.build == "grch37" else "GRCh38"),
            "seq_region_name": gene.get("seq_region_name"),
            "start": gene.get("start"),
            "end": gene.get("end"),
            "strand": gene.get("strand"),
            "coordinates": format_region(gene.get("seq_region_name"), gene.get("start"), gene.get("end"), gene.get("strand")),
            "canonical_transcript_id": canonical_transcript_id,
            "canonical_protein_id": canonical_translation_id,
        },
        "cross_references": {
            "scope": xref_scope_value,
            "transcripts_covered": len(enriched_targets),
            "uniprot": aggregate_xrefs["uniprot"],
            "refseq_transcripts": aggregate_xrefs["refseq_transcripts"],
            "refseq_proteins": aggregate_xrefs["refseq_proteins"],
            "preferred_uniprot": preferred_uniprot,
            "canonical_transcript_uniprot": canonical_transcript_uniprot,
            "uniprot_summary": uniprot_summary,
        },
        "transcripts": transcripts,
    }


def normalize_protein_change(raw_change: str) -> str:
    change = raw_change.strip()
    if not change:
        raise ApiProblem("Protein change is required.")
    if ":" in change:
        return change
    if not change.startswith("p."):
        change = f"p.{change}"
    one_letter_match = re.fullmatch(r"p\.([A-Z\*])(\d+)([A-Z\*])", change)
    if one_letter_match:
        ref, position, alt = one_letter_match.groups()
        return f"p.{AA_ONE_TO_THREE[ref]}{position}{AA_ONE_TO_THREE[alt]}"
    return change


def build_hgvs_candidates(
    protein_change: str,
    accession: str,
    symbol: str,
    canonical_transcript_id: str | None,
    canonical_protein_id: str | None,
) -> list[str]:
    normalized_change = normalize_protein_change(protein_change)
    raw_change = protein_change.strip() if protein_change.strip().startswith("p.") else f"p.{protein_change.strip()}"
    candidates: list[str] = []

    def add(candidate: str) -> None:
        value = candidate.strip()
        if value and value not in candidates:
            candidates.append(value)

    if ":" in normalized_change:
        add(normalized_change)

    accession = accession.strip()
    if accession:
        if ":" in accession:
            add(accession)
        else:
            add(f"{accession}:{normalized_change}")
            if normalized_change != raw_change:
                add(f"{accession}:{raw_change}")

    for prefix in [canonical_transcript_id, canonical_protein_id, symbol.strip() or None]:
        if prefix:
            add(f"{prefix}:{normalized_change}")
            if normalized_change != raw_change:
                add(f"{prefix}:{raw_change}")

    return candidates


def alternate_assembly(build: str) -> tuple[str, str]:
    if normalize_build(build) == "grch37":
        return ("GRCh37", "GRCh38")
    return ("GRCh38", "GRCh37")


def normalize_mapping_records(data: Any) -> list[dict[str, Any]]:
    source = []
    if isinstance(data, dict):
        source = safe_list(data.get("mappings")) or [data]
    elif isinstance(data, list):
        source = data

    records: list[dict[str, Any]] = []
    for item in source:
        if not isinstance(item, dict):
            continue
        mapped = item.get("mapped") if isinstance(item.get("mapped"), dict) else item
        original = item.get("original") if isinstance(item.get("original"), dict) else {}
        seq_region_name = mapped.get("seq_region_name") or mapped.get("seq_region")
        record = {
            "original_start": original.get("start"),
            "original_end": original.get("end"),
            "seq_region_name": seq_region_name,
            "start": mapped.get("start"),
            "end": mapped.get("end"),
            "strand": mapped.get("strand"),
            "coordinates": format_region(seq_region_name, mapped.get("start"), mapped.get("end"), mapped.get("strand")),
        }
        records.append(record)
    return [record for record in records if record.get("seq_region_name")]


def map_between_builds(client: EnsemblClient, species: str, seq_region_name: str, start: Any, end: Any, strand: Any) -> dict[str, Any] | None:
    if species not in {"homo_sapiens", "human"}:
        return None
    if not seq_region_name or start is None or end is None:
        return None
    source_assembly, target_assembly = alternate_assembly(client.build)
    region = f"{seq_region_name}:{int(start)}..{int(end)}:{1 if format_strand(strand) == '+' else -1}"
    try:
        data = client.get_json(
            f"/map/{quote(species)}/{source_assembly}/{quote(region, safe=':.')}/{target_assembly}",
        )
    except ApiProblem:
        return None
    mappings = normalize_mapping_records(data)
    if not mappings:
        return None
    return {
        "assembly": target_assembly,
        "mappings": mappings,
    }


def summarize_transcript_consequences(
    records: list[dict[str, Any]],
    canonical_transcript_id: str | None,
    symbol: str,
) -> list[dict[str, Any]]:
    consequences: list[dict[str, Any]] = []
    for record in records:
        for item in safe_list(record.get("transcript_consequences")):
            transcript_id = item.get("transcript_id")
            gene_symbol = item.get("gene_symbol") or ""
            if symbol and gene_symbol and gene_symbol.upper() != symbol.upper():
                continue
            consequences.append(
                {
                    "gene_symbol": gene_symbol,
                    "gene_id": item.get("gene_id"),
                    "transcript_id": transcript_id,
                    "protein_id": item.get("protein_id"),
                    "canonical": transcript_id == canonical_transcript_id or boolish(item.get("canonical")),
                    "mane_select": bool(item.get("mane_select")) or bool(item.get("mane")),
                    "consequence_terms": item.get("consequence_terms") or [],
                    "hgvsc": item.get("hgvsc"),
                    "hgvsp": item.get("hgvsp"),
                    "cdna_range": range_label(item.get("cdna_start"), item.get("cdna_end")),
                    "cds_range": range_label(item.get("cds_start"), item.get("cds_end")),
                    "protein_range": range_label(item.get("protein_start"), item.get("protein_end")),
                    "amino_acids": item.get("amino_acids"),
                    "codons": item.get("codons"),
                }
            )
    unique: dict[tuple[Any, Any, Any], dict[str, Any]] = {}
    for item in consequences:
        key = (item.get("transcript_id"), item.get("hgvsc"), item.get("hgvsp"))
        unique[key] = item
    return sorted(
        unique.values(),
        key=lambda item: (
            not item.get("canonical", False),
            not item.get("mane_select", False),
            item.get("transcript_id") or "",
        ),
    )


def range_label(start: Any, end: Any) -> str | None:
    if start is None and end is None:
        return None
    if start == end or end is None:
        return f"{start}"
    return f"{start}-{end}"


def protein_change_lookup(
    symbol: str,
    protein_change: str,
    accession: str,
    species: str,
    build: str,
) -> dict[str, Any]:
    client = EnsemblClient(build)
    canonical_transcript_id: str | None = None
    canonical_protein_id: str | None = None
    gene_record: dict[str, Any] | None = None

    if symbol.strip():
        gene_payload = gene_lookup(
            symbol=symbol.strip(),
            species=species,
            build=build,
            xref_scope="canonical",
            include_uniprot_summary=False,
        )
        gene_record = gene_payload["gene"]
        canonical_transcript_id = gene_record.get("canonical_transcript_id")
        canonical_protein_id = gene_record.get("canonical_protein_id")

    candidates = build_hgvs_candidates(
        protein_change=protein_change,
        accession=accession,
        symbol=symbol,
        canonical_transcript_id=canonical_transcript_id,
        canonical_protein_id=canonical_protein_id,
    )
    if not candidates:
        raise ApiProblem("No valid HGVS candidates could be built from the input.")

    attempts: list[dict[str, Any]] = []
    chosen_candidate = None
    records: list[dict[str, Any]] = []
    last_problem: ApiProblem | None = None

    for candidate in candidates:
        try:
            data = client.get_json(
                f"/vep/{quote(species)}/hgvs/{quote(candidate, safe='')}",
                {"hgvs": 1, "canonical": 1, "mane": 1, "uniprot": 1},
            )
            if isinstance(data, list) and data:
                attempts.append({"candidate": candidate, "status": "matched", "records": len(data)})
                chosen_candidate = candidate
                records = data
                break
            attempts.append({"candidate": candidate, "status": "empty"})
        except ApiProblem as exc:
            last_problem = exc
            attempts.append({"candidate": candidate, "status": "error", "detail": exc.detail or exc.message})

    if not records:
        if last_problem:
            raise ApiProblem(
                "No protein-change match was found.",
                status=HTTPStatus.NOT_FOUND,
                detail=last_problem.detail or last_problem.message,
            )
        raise ApiProblem("No protein-change match was found.", status=HTTPStatus.NOT_FOUND)

    top_record = records[0]
    mapped_other_build = map_between_builds(
        client,
        species,
        top_record.get("seq_region_name"),
        top_record.get("start"),
        top_record.get("end"),
        top_record.get("strand"),
    )
    consequences = summarize_transcript_consequences(records, canonical_transcript_id, symbol.strip())

    return {
        "ok": True,
        "query": {
            "symbol": symbol.strip(),
            "protein_change": protein_change,
            "accession": accession.strip(),
            "species": species,
            "build": client.build,
        },
        "resolved_candidate": chosen_candidate,
        "attempts": attempts,
        "genomic_match": {
            "assembly": top_record.get("assembly_name") or ("GRCh37" if client.build == "grch37" else "GRCh38"),
            "seq_region_name": top_record.get("seq_region_name"),
            "start": top_record.get("start"),
            "end": top_record.get("end"),
            "strand": top_record.get("strand"),
            "allele_string": top_record.get("allele_string"),
            "coordinates": format_region(
                top_record.get("seq_region_name"),
                top_record.get("start"),
                top_record.get("end"),
                top_record.get("strand"),
            ),
        },
        "alternate_build": mapped_other_build,
        "transcript_matches": consequences,
        "gene": gene_record,
    }


def direct_coordinate_map(
    identifier: str,
    coordinate_type: str,
    region: str,
    species: str,
    build: str,
) -> dict[str, Any]:
    client = EnsemblClient(build)
    endpoint = MAP_ENDPOINTS.get(coordinate_type.strip().lower())
    if not endpoint:
        raise ApiProblem("Unsupported coordinate type. Use cdna, cds, or translation.")

    params = {"species": species}
    if endpoint in {"cdna", "cds"}:
        params["include_original_region"] = 1

    data = client.get_json(
        f"/map/{endpoint}/{quote(identifier)}/{quote(region, safe='.:')}",
        params,
    )
    mappings = normalize_mapping_records(data)
    alternate = None
    if mappings:
        first = mappings[0]
        alternate = map_between_builds(
            client,
            species,
            first.get("seq_region_name"),
            first.get("start"),
            first.get("end"),
            first.get("strand"),
        )

    return {
        "ok": True,
        "query": {
            "identifier": identifier,
            "coordinate_type": endpoint,
            "region": region,
            "species": species,
            "build": client.build,
        },
        "mappings": mappings,
        "alternate_build": alternate,
        "raw": data,
    }


def main() -> None:
    if not STATIC_DIR.exists():
        raise SystemExit(f"Missing static directory: {STATIC_DIR}")
    server = ThreadingHTTPServer(("127.0.0.1", DEFAULT_PORT), AppHandler)
    print(f"BioCoord Workbench running at http://127.0.0.1:{DEFAULT_PORT}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
