#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable
from urllib.parse import quote, urlparse


class SubsetError(RuntimeError):
    pass


@dataclass(frozen=True)
class SourceEntry:
    index: int
    label: str
    source: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Subset a genomic region from a list of BAM files. In auto mode, "
            "the script tries local/direct samtools access first and falls "
            "back to a short-lived GCE VM if needed."
        )
    )
    parser.add_argument("--region", required=True, help="Genomic interval like chr1:1234-5679")
    parser.add_argument(
        "--bam-list",
        required=True,
        type=Path,
        help="Text file with one BAM path or URL per line, or label<TAB>path.",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Directory that will receive subsetted BAM files and BAM indices.",
    )
    parser.add_argument(
        "--mode",
        choices=("auto", "direct", "cloud"),
        default="auto",
        help="Execution mode. Default: auto.",
    )
    parser.add_argument(
        "--samtools",
        default="samtools",
        help="Path to the samtools executable for local/direct work.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Thread count to pass to samtools view/index. Default: 4.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing outputs in the output directory.",
    )
    parser.add_argument(
        "--project",
        default="",
        help="GCP project for cloud mode. Defaults to the active gcloud project.",
    )
    parser.add_argument(
        "--zone",
        default="",
        help="GCE zone for cloud mode. Defaults to the active gcloud compute/zone.",
    )
    parser.add_argument(
        "--vm-machine-type",
        default="e2-small",
        help="Machine type for the temporary VM in cloud mode. Default: e2-small.",
    )
    parser.add_argument(
        "--vm-image-family",
        default="debian-12",
        help="Boot image family for the temporary VM. Default: debian-12.",
    )
    parser.add_argument(
        "--vm-image-project",
        default="debian-cloud",
        help="Image project for the temporary VM. Default: debian-cloud.",
    )
    parser.add_argument(
        "--vm-boot-disk-size",
        default="20GB",
        help="Boot disk size for the temporary VM. Default: 20GB.",
    )
    parser.add_argument(
        "--vm-max-run-duration",
        default="30m",
        help="Hard runtime cap for the temporary VM. Default: 30m.",
    )
    parser.add_argument(
        "--vm-name-prefix",
        default="bam-subset",
        help="Prefix for the temporary VM name. Default: bam-subset.",
    )
    parser.add_argument(
        "--keep-instance-on-error",
        action="store_true",
        help="Keep the temporary VM if cloud mode fails, for debugging.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        region = normalize_region(args.region)
        threads = max(1, args.threads)
        bam_list = args.bam_list.expanduser().resolve()
        if not bam_list.is_file():
            raise SubsetError(f"BAM list not found: {bam_list}")
        entries = load_bam_list(bam_list)
        output_dir = args.output_dir.expanduser().resolve()
        output_dir.mkdir(parents=True, exist_ok=True)

        if args.mode == "direct":
            run_direct(entries, region, output_dir, args.samtools, threads, args.force)
            return 0
        if args.mode == "cloud":
            run_cloud(entries, region, output_dir, args, threads)
            return 0

        run_auto(entries, region, output_dir, args, threads)
        return 0
    except SubsetError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


def run_auto(
    entries: list[SourceEntry],
    region: str,
    output_dir: Path,
    args: argparse.Namespace,
    threads: int,
) -> None:
    try:
        remote_capabilities = get_samtools_capabilities(args.samtools)
    except SubsetError as exc:
        if any(not is_remote_source(entry.source) for entry in entries):
            raise
        print(
            f"Local samtools is not usable for direct mode ({exc}). Using the cloud fallback.",
            file=sys.stderr,
        )
        run_cloud(entries, region, output_dir, args, threads)
        return
    if can_attempt_direct(entries, remote_capabilities):
        try:
            print("Attempting direct samtools subsetting first.", file=sys.stderr)
            run_direct(entries, region, output_dir, args.samtools, threads, args.force)
            return
        except SubsetError as exc:
            if any(not is_remote_source(entry.source) for entry in entries):
                raise
            print(
                f"Direct subsetting failed, falling back to a temporary VM: {exc}",
                file=sys.stderr,
            )
    else:
        print(
            "Local samtools does not advertise the handlers needed for all remote inputs. "
            "Using the cloud fallback.",
            file=sys.stderr,
        )
    run_cloud(entries, region, output_dir, args, threads)


def run_direct(
    entries: list[SourceEntry],
    region: str,
    output_dir: Path,
    samtools: str,
    threads: int,
    force: bool,
) -> None:
    ensure_tool_available(samtools)
    samtools_capabilities = get_samtools_capabilities(samtools)
    expected = build_expected_outputs(entries, region)
    ensure_output_slots(output_dir, expected, region, force)
    expected_names = build_output_names(expected, region)

    with tempfile.TemporaryDirectory(prefix="bam-subset-direct-", dir=str(output_dir.parent)) as tmp:
        run_root = Path(tmp)
        stage_dir = run_root / "stage"
        work_dir = run_root / "work"
        stage_dir.mkdir()
        work_dir.mkdir()
        records: list[dict[str, str]] = []
        for entry in entries:
            output_name = expected[entry.index]["bam_name"]
            bam_path = stage_dir / output_name
            subset_single_entry(
                entry,
                region,
                bam_path,
                samtools,
                threads,
                samtools_capabilities,
                work_dir,
            )
            index_path = Path(f"{bam_path}.bai")
            records.append(
                {
                    "label": entry.label,
                    "source": entry.source,
                    "bam_file": output_name,
                    "bai_file": index_path.name,
                }
            )
        summary_name = summary_filename(region)
        write_summary(stage_dir / summary_name, region, "direct", records)
        finalize_stage(stage_dir, output_dir, force, expected_names)


def run_cloud(
    entries: list[SourceEntry],
    region: str,
    output_dir: Path,
    args: argparse.Namespace,
    threads: int,
) -> None:
    if any(not is_remote_source(entry.source) for entry in entries):
        raise SubsetError("Cloud mode only works with remote BAM URLs or gs:// objects.")

    ensure_tool_available("gcloud")
    project = args.project or get_gcloud_config_value("project")
    zone = args.zone or get_gcloud_config_value("compute/zone")
    if not project:
        raise SubsetError("No GCP project set. Pass --project or configure gcloud.")
    if not zone:
        raise SubsetError("No GCE zone set. Pass --zone or configure gcloud.")

    expected = build_expected_outputs(entries, region)
    ensure_output_slots(output_dir, expected, region, args.force)

    instance_name = build_instance_name(args.vm_name_prefix)
    remote_root_rel = f"bam-region-subsetter/{instance_name}"
    remote_root_scp = f"~/{remote_root_rel}"
    local_script = Path(__file__).resolve()

    with tempfile.TemporaryDirectory(prefix="bam-subset-cloud-", dir=str(output_dir.parent)) as tmp:
        local_stage_root = Path(tmp)
        manifest_path = local_stage_root / "remote_bams.txt"
        write_remote_manifest(entries, manifest_path)
        created = False

        try:
            create_instance(instance_name, project, zone, args)
            created = True
            wait_for_ssh(instance_name, project, zone)
            prepare_remote_host(instance_name, project, zone, remote_root_rel)
            scp_to_instance(
                [local_script, manifest_path],
                instance_name,
                f"{remote_root_scp}/",
                project,
                zone,
            )
            run_remote_worker(
                instance_name=instance_name,
                project=project,
                zone=zone,
                remote_root_rel=remote_root_rel,
                region=region,
                threads=threads,
            )
            scp_from_instance(
                f"{remote_root_scp}/output",
                local_stage_root,
                instance_name,
                project,
                zone,
            )
            remote_output_dir = local_stage_root / "output"
            if not remote_output_dir.is_dir():
                raise SubsetError("Cloud run finished but no output directory was copied back.")
            write_summary(
                remote_output_dir / summary_filename(region),
                region,
                "cloud",
                build_summary_records(entries, expected),
            )
            finalize_stage(
                remote_output_dir,
                output_dir,
                args.force,
                build_output_names(expected, region),
            )
        except Exception:
            if created and not args.keep_instance_on_error:
                delete_instance(instance_name, project, zone)
            elif created:
                print(
                    f"Cloud run failed. Keeping instance {instance_name} in {zone} for inspection.",
                    file=sys.stderr,
                )
            raise
        else:
            if created:
                delete_instance(instance_name, project, zone)


def subset_single_entry(
    entry: SourceEntry,
    region: str,
    output_bam: Path,
    samtools: str,
    threads: int,
    samtools_capabilities: dict[str, bool],
    work_dir: Path,
) -> None:
    if not is_remote_source(entry.source):
        source_path = Path(entry.source)
        if not source_path.is_file():
            raise SubsetError(f"Input BAM not found: {source_path}")

    resolved_source = resolve_source_for_samtools(entry.source, samtools_capabilities)
    print(f"Subsetting {entry.source} -> {output_bam.name}", file=sys.stderr)
    run_command(
        [
            samtools,
            "view",
            "-b",
            "-h",
            "-@",
            str(threads),
            "-o",
            str(output_bam),
            resolved_source,
            region,
        ],
        cwd=work_dir,
    )
    run_command([samtools, "index", "-@", str(threads), str(output_bam)], cwd=work_dir)
    run_command([samtools, "quickcheck", str(output_bam)], cwd=work_dir)


def build_expected_outputs(entries: Iterable[SourceEntry], region: str) -> dict[int, dict[str, str]]:
    region_slug = slugify(region.replace(":", "_").replace("-", "_"))
    outputs: dict[int, dict[str, str]] = {}
    for entry in entries:
        prefix = f"{entry.index:03d}_{slugify(entry.label)}"
        bam_name = f"{prefix}.{region_slug}.bam"
        outputs[entry.index] = {
            "bam_name": bam_name,
            "bai_name": f"{bam_name}.bai",
        }
    return outputs


def build_summary_records(
    entries: Iterable[SourceEntry],
    expected: dict[int, dict[str, str]],
) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for entry in entries:
        spec = expected[entry.index]
        records.append(
            {
                "label": entry.label,
                "source": entry.source,
                "bam_file": spec["bam_name"],
                "bai_file": spec["bai_name"],
            }
        )
    return records


def build_output_names(expected: dict[int, dict[str, str]], region: str) -> set[str]:
    names = {summary_filename(region)}
    for spec in expected.values():
        names.add(spec["bam_name"])
        names.add(spec["bai_name"])
    return names


def ensure_output_slots(
    output_dir: Path,
    expected: dict[int, dict[str, str]],
    region: str,
    force: bool,
) -> None:
    targets = {summary_filename(region)}
    for spec in expected.values():
        targets.add(spec["bam_name"])
        targets.add(spec["bai_name"])
    for name in targets:
        target = output_dir / name
        if target.exists() and not force:
            raise SubsetError(f"Refusing to overwrite existing output: {target}")


def finalize_stage(
    stage_dir: Path,
    output_dir: Path,
    force: bool,
    allowed_names: set[str] | None = None,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    items = sorted(stage_dir.iterdir(), key=lambda path: path.name)
    if allowed_names is not None:
        items = [item for item in items if item.name in allowed_names]
        missing = sorted(name for name in allowed_names if not (stage_dir / name).exists())
        if missing:
            missing_list = ", ".join(missing)
            raise SubsetError(f"Expected output files were not produced: {missing_list}")
    for item in items:
        destination = output_dir / item.name
        if destination.exists():
            if not force:
                raise SubsetError(f"Refusing to overwrite existing output: {destination}")
            if destination.is_dir():
                shutil.rmtree(destination)
            else:
                destination.unlink()
        shutil.move(str(item), str(destination))


def write_summary(path: Path, region: str, mode: str, records: list[dict[str, str]]) -> None:
    payload = {
        "region": region,
        "completed_mode": mode,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "outputs": records,
    }
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def load_bam_list(manifest_path: Path) -> list[SourceEntry]:
    entries: list[SourceEntry] = []
    manifest_dir = manifest_path.parent
    with manifest_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            label = ""
            source = line
            if "\t" in line:
                parts = line.split("\t")
                if len(parts) != 2:
                    raise SubsetError(
                        f"Invalid BAM list line {line_number}: expected source or label<TAB>source."
                    )
                label, source = parts[0].strip(), parts[1].strip()
            source = normalize_source(source, manifest_dir)
            if not label:
                label = derive_label(source)
            entries.append(SourceEntry(index=len(entries) + 1, label=label, source=source))
    if not entries:
        raise SubsetError(f"No BAM entries found in {manifest_path}")
    return entries


def normalize_source(source: str, manifest_dir: Path) -> str:
    parsed = urlparse(source)
    if parsed.scheme and len(parsed.scheme) > 1:
        return source
    return str((manifest_dir / source).expanduser().resolve())


def derive_label(source: str) -> str:
    parsed = urlparse(source)
    candidate = Path(parsed.path or source).name
    if candidate.endswith(".bam"):
        candidate = candidate[:-4]
    candidate = candidate or "input"
    return candidate


def normalize_region(raw_region: str) -> str:
    text = raw_region.strip()
    match = re.fullmatch(r"([^:\s]+):(\d[\d,]*)-(\d[\d,]*)", text)
    if not match:
        raise SubsetError(f"Region must look like chr1:1234-5679, got: {raw_region}")
    contig, start_text, end_text = match.groups()
    start = int(start_text.replace(",", ""))
    end = int(end_text.replace(",", ""))
    if start < 1 or end < 1 or end < start:
        raise SubsetError(f"Invalid genomic interval: {raw_region}")
    return f"{contig}:{start}-{end}"


def slugify(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._-")
    return slug or "item"


def is_remote_source(source: str) -> bool:
    parsed = urlparse(source)
    return bool(parsed.scheme and len(parsed.scheme) > 1)


def get_samtools_capabilities(samtools: str) -> dict[str, bool]:
    ensure_tool_available(samtools)
    completed = run_command([samtools, "--version"], capture_output=True)
    version_text = (completed.stdout or "") + "\n" + (completed.stderr or "")
    handlers = {
        "libcurl": "libcurl=yes" in version_text,
        "gcs": "GCS=yes" in version_text or "Google Cloud Storage:" in version_text,
    }
    return handlers


def can_attempt_direct(entries: Iterable[SourceEntry], capabilities: dict[str, bool]) -> bool:
    for entry in entries:
        if not is_remote_source(entry.source):
            continue
        scheme = urlparse(entry.source).scheme.lower()
        if scheme == "gs" and not (capabilities["gcs"] or capabilities["libcurl"]):
            return False
        if scheme in {"http", "https", "ftp"} and not capabilities["libcurl"]:
            return False
    return True


def resolve_source_for_samtools(source: str, capabilities: dict[str, bool]) -> str:
    parsed = urlparse(source)
    if parsed.scheme.lower() == "gs" and not capabilities["gcs"]:
        if not capabilities["libcurl"]:
            raise SubsetError(
                "samtools cannot access gs:// inputs because neither GCS nor libcurl support is available."
            )
        return gs_to_public_https(source)
    return source


def gs_to_public_https(source: str) -> str:
    parsed = urlparse(source)
    bucket = parsed.netloc
    object_path = parsed.path.lstrip("/")
    if not bucket or not object_path:
        raise SubsetError(f"Invalid gs:// path: {source}")
    return f"https://storage.googleapis.com/{bucket}/{quote(object_path, safe='/')}"


def ensure_tool_available(tool: str) -> None:
    if shutil.which(tool) is None:
        raise SubsetError(f"Required executable not found on PATH: {tool}")


def get_gcloud_config_value(property_name: str) -> str:
    completed = run_command(
        ["gcloud", "config", "get-value", property_name],
        capture_output=True,
    )
    value = (completed.stdout or "").strip()
    if value == "(unset)":
        return ""
    return value


def build_instance_name(prefix: str) -> str:
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%d%H%M%S")
    return f"{slugify(prefix)[:32]}-{timestamp}"[:63]


def create_instance(instance_name: str, project: str, zone: str, args: argparse.Namespace) -> None:
    run_command(
        [
            "gcloud",
            "--quiet",
            "compute",
            "instances",
            "create",
            instance_name,
            "--project",
            project,
            "--zone",
            zone,
            "--machine-type",
            args.vm_machine_type,
            "--image-family",
            args.vm_image_family,
            "--image-project",
            args.vm_image_project,
            "--boot-disk-size",
            args.vm_boot_disk_size,
            "--max-run-duration",
            args.vm_max_run_duration,
        ]
    )


def wait_for_ssh(instance_name: str, project: str, zone: str) -> None:
    last_error = ""
    for _ in range(20):
        try:
            run_command(
                [
                    "gcloud",
                    "--quiet",
                    "compute",
                    "ssh",
                    instance_name,
                    "--project",
                    project,
                    "--zone",
                    zone,
                    "--ssh-key-expire-after",
                    "15m",
                    "--command",
                    "true",
                ]
            )
            return
        except SubsetError as exc:
            last_error = str(exc)
            time.sleep(5)
    raise SubsetError(f"Temporary VM never became reachable over SSH. Last error: {last_error}")


def prepare_remote_host(instance_name: str, project: str, zone: str, remote_root_rel: str) -> None:
    setup_script = (
        "set -euo pipefail; "
        f"remote_root=$HOME/{shlex.quote(remote_root_rel)}; "
        'mkdir -p "$remote_root"; '
        'mkdir -p "$remote_root/output"; '
        "if ! command -v samtools >/dev/null 2>&1; then "
        "export DEBIAN_FRONTEND=noninteractive; "
        "sudo apt-get update; "
        "sudo apt-get install -y samtools; "
        "fi"
    )
    run_remote_command(instance_name, project, zone, setup_script)


def run_remote_worker(
    instance_name: str,
    project: str,
    zone: str,
    remote_root_rel: str,
    region: str,
    threads: int,
) -> None:
    worker = (
        "set -euo pipefail; "
        f"remote_root=$HOME/{shlex.quote(remote_root_rel)}; "
        'python3 "$remote_root/subset_bams.py" '
        "--mode direct "
        f"--region {shlex.quote(region)} "
        '--bam-list "$remote_root/remote_bams.txt" '
        '--output-dir "$remote_root/output" '
        f"--threads {threads} "
        "--samtools samtools "
        "--force"
    )
    run_remote_command(instance_name, project, zone, worker)


def run_remote_command(instance_name: str, project: str, zone: str, script: str) -> None:
    run_command(
        [
            "gcloud",
            "--quiet",
            "compute",
            "ssh",
            instance_name,
            "--project",
            project,
            "--zone",
            zone,
            "--ssh-key-expire-after",
            "15m",
            "--command",
            f"bash -lc {shlex.quote(script)}",
        ]
    )


def scp_to_instance(
    local_paths: list[Path],
    instance_name: str,
    remote_path: str,
    project: str,
    zone: str,
) -> None:
    run_command(
        [
            "gcloud",
            "--quiet",
            "compute",
            "scp",
            *[str(path) for path in local_paths],
            f"{instance_name}:{remote_path}",
            "--project",
            project,
            "--zone",
            zone,
            "--ssh-key-expire-after",
            "15m",
        ]
    )


def scp_from_instance(
    remote_path: str,
    local_destination: Path,
    instance_name: str,
    project: str,
    zone: str,
) -> None:
    run_command(
        [
            "gcloud",
            "--quiet",
            "compute",
            "scp",
            "--recurse",
            f"{instance_name}:{remote_path}",
            str(local_destination),
            "--project",
            project,
            "--zone",
            zone,
            "--ssh-key-expire-after",
            "15m",
        ]
    )


def delete_instance(instance_name: str, project: str, zone: str) -> None:
    try:
        run_command(
            [
                "gcloud",
                "--quiet",
                "compute",
                "instances",
                "delete",
                instance_name,
                "--project",
                project,
                "--zone",
                zone,
            ]
        )
    except SubsetError as exc:
        print(f"Warning: failed to delete temporary VM {instance_name}: {exc}", file=sys.stderr)


def write_remote_manifest(entries: list[SourceEntry], path: Path) -> None:
    lines = [f"{entry.label}\t{entry.source}" for entry in entries]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def summary_filename(region: str) -> str:
    return f"subset_summary.{slugify(region.replace(':', '_').replace('-', '_'))}.json"


def run_command(
    command: list[str],
    *,
    capture_output: bool = False,
    cwd: Path | None = None,
) -> subprocess.CompletedProcess[str]:
    print(f"[run] {shlex.join(command)}", file=sys.stderr)
    completed = subprocess.run(
        command,
        text=True,
        encoding="utf-8",
        errors="replace",
        capture_output=capture_output,
        cwd=str(cwd) if cwd is not None else None,
        check=False,
    )
    if completed.returncode == 0:
        return completed
    detail = (completed.stderr or "").strip() or (completed.stdout or "").strip()
    if detail:
        raise SubsetError(f"Command failed: {shlex.join(command)}\n{detail}")
    raise SubsetError(f"Command failed: {shlex.join(command)}")


if __name__ == "__main__":
    raise SystemExit(main())
