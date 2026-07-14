#!/usr/bin/env python
"""Fetch lightweight public-omics provenance files for Step04.

This script intentionally avoids large raw sequencing or raw mass-spectrometry
files. It downloads auditable source pages, GEO series-matrix files, GEO
supplementary processed files when they pass size/pattern guards, and manifests
for PRIDE/ProteomeXchange sources.

Use dry-run first:

    python no_bias_pipeline/04_disease_context/02_code/fetch_public_omics_provenance.py --dry-run

Then download lightweight files:

    python no_bias_pipeline/04_disease_context/02_code/fetch_public_omics_provenance.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html.parser
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable


USER_AGENT = "PAL-CS-step04-provenance-fetcher/1.0"

DEFAULT_OUTDIR = Path(
    "no_bias_pipeline/04_disease_context/01_inputs/provenance_rebuild"
)

DEFAULT_CONFIG = Path(
    "no_bias_pipeline/04_disease_context/01_inputs/public_omics_fetch_config.json"
)

DEFAULT_SKIP_NAME_PATTERNS = [
    r"\.sra$",
    r"\.fastq(\.gz)?$",
    r"\.fq(\.gz)?$",
    r"\.bam$",
    r"\.sam$",
    r"\.cram$",
    r"\.mzML$",
    r"\.mzXML$",
    r"\.raw$",
]


class LinkParser(html.parser.HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag.lower() != "a":
            return
        for key, value in attrs:
            if key.lower() == "href" and value:
                self.links.append(value)


@dataclass
class RemoteFile:
    dataset_id: str
    source_type: str
    url: str
    local_path: Path
    content_length: int | None
    action: str
    reason: str


def load_config(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def enabled_items(config: dict, key: str) -> list[dict]:
    items = config.get(key, [])
    return [item for item in items if item.get("enabled", True)]


def config_skip_patterns(config: dict) -> list[str]:
    return config.get("policy", {}).get("skip_name_patterns", DEFAULT_SKIP_NAME_PATTERNS)


def config_max_mb(config: dict, cli_max_mb: float | None) -> float:
    if cli_max_mb is not None:
        return cli_max_mb
    return float(config.get("policy", {}).get("max_download_mb", 500.0))


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def request(url: str, method: str = "GET", extra_headers: dict[str, str] | None = None) -> urllib.request.Request:
    headers = {"User-Agent": USER_AGENT}
    if extra_headers:
        headers.update(extra_headers)
    return urllib.request.Request(url, method=method, headers=headers)


def fetch_bytes(url: str, timeout: int = 60) -> bytes:
    with urllib.request.urlopen(request(url), timeout=timeout) as response:
        return response.read()


def head_content_length(url: str, timeout: int = 30) -> int | None:
    try:
        with urllib.request.urlopen(request(url, method="HEAD"), timeout=timeout) as response:
            value = response.headers.get("Content-Length")
            return int(value) if value else None
    except Exception:
        return None


def list_directory(url: str) -> list[str]:
    page = fetch_bytes(url).decode("utf-8", errors="replace")
    parser = LinkParser()
    parser.feed(page)
    links: list[str] = []
    base = urllib.parse.urlparse(url)
    for href in parser.links:
        if href in {"../", "/", ".."}:
            continue
        if href.startswith("?"):
            continue
        joined = urllib.parse.urljoin(url, href)
        parsed = urllib.parse.urlparse(joined)
        if parsed.netloc != base.netloc:
            continue
        if not parsed.path.startswith(base.path):
            continue
        if parsed.path.rstrip("/") == base.path.rstrip("/"):
            continue
        links.append(joined)
    return sorted(set(links))


def geo_series_dir(accession: str) -> str:
    match = re.fullmatch(r"GSE(\d+)", accession)
    if not match:
        raise ValueError(f"Not a GEO series accession: {accession}")
    digits = match.group(1)
    prefix = f"GSE{digits[:-3]}nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{accession}"


def should_skip_by_name(name: str, skip_patterns: list[str]) -> str | None:
    lower = name.lower()
    for pattern in skip_patterns:
        if re.search(pattern, lower):
            return f"large/raw-file pattern: {pattern}"
    return None


def ensure_parent(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(remote: RemoteFile, dry_run: bool, retries: int = 3) -> str:
    if remote.action != "download":
        return "skipped"
    if dry_run:
        return "dry_run"
    if remote.local_path.exists() and remote.local_path.stat().st_size > 0:
        if remote.content_length is None or remote.local_path.stat().st_size == remote.content_length:
            return "exists"
        try:
            remote.local_path.unlink()
        except OSError as exc:
            return f"error: existing file has size {remote.local_path.stat().st_size}, expected {remote.content_length}; could not remove: {exc}"
    ensure_parent(remote.local_path)
    partial_path = remote.local_path.with_suffix(remote.local_path.suffix + ".part")
    last_error = ""
    for attempt in range(1, retries + 1):
        try:
            resume_from = partial_path.stat().st_size if partial_path.exists() else 0
            headers = {"Range": f"bytes={resume_from}-"} if resume_from > 0 else None
            with urllib.request.urlopen(request(remote.url, extra_headers=headers), timeout=240) as response:
                status = getattr(response, "status", None)
                append = resume_from > 0 and status == 206
                mode = "ab" if append else "wb"
                if resume_from > 0 and not append:
                    resume_from = 0
                with partial_path.open(mode) as out:
                    while True:
                        chunk = response.read(1024 * 1024)
                        if not chunk:
                            break
                        out.write(chunk)
            if remote.content_length is not None and partial_path.stat().st_size != remote.content_length:
                last_error = (
                    f"incomplete download: got {partial_path.stat().st_size} bytes, "
                    f"expected {remote.content_length}"
                )
                try:
                    partial_path.unlink()
                except OSError:
                    pass
                time.sleep(min(2 * attempt, 10))
                continue
            partial_path.replace(remote.local_path)
            return "downloaded"
        except Exception as exc:
            last_error = str(exc)
            if partial_path.exists():
                try:
                    partial_path.unlink()
                except OSError:
                    pass
            time.sleep(min(2 * attempt, 10))
    return f"error: {last_error}"


def write_text(path: Path, text: str, dry_run: bool) -> None:
    if dry_run:
        return
    ensure_parent(path)
    path.write_text(text, encoding="utf-8")


def collect_geo_files(
    accession: str, outdir: Path, max_mb: float, skip_patterns: list[str]
) -> list[RemoteFile]:
    dataset_dir = outdir / accession
    base = geo_series_dir(accession)
    source_page = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}"
    candidates: list[RemoteFile] = [
        RemoteFile(
            dataset_id=accession,
            source_type="geo_source_page",
            url=source_page,
            local_path=dataset_dir / f"{accession}_geo_page.html",
            content_length=None,
            action="download",
            reason="GEO source page snapshot",
        )
    ]

    for subdir, source_type in [("matrix", "geo_series_matrix"), ("suppl", "geo_supplement")]:
        dir_url = f"{base}/{subdir}/"
        try:
            urls = list_directory(dir_url)
        except urllib.error.HTTPError as exc:
            candidates.append(
                RemoteFile(
                    dataset_id=accession,
                    source_type=source_type,
                    url=dir_url,
                    local_path=dataset_dir / f"{subdir}_directory_error.txt",
                    content_length=None,
                    action="skip",
                    reason=f"directory listing failed: HTTP {exc.code}",
                )
            )
            continue
        except Exception as exc:
            candidates.append(
                RemoteFile(
                    dataset_id=accession,
                    source_type=source_type,
                    url=dir_url,
                    local_path=dataset_dir / f"{subdir}_directory_error.txt",
                    content_length=None,
                    action="skip",
                    reason=f"directory listing failed: {exc}",
                )
            )
            continue

        for url in urls:
            name = urllib.parse.unquote(Path(urllib.parse.urlparse(url).path).name)
            if not name or name.endswith("/"):
                continue
            length = head_content_length(url)
            skip_reason = should_skip_by_name(name, skip_patterns)
            if skip_reason is not None:
                action = "skip"
                reason = skip_reason
            elif length is not None and length > max_mb * 1024 * 1024:
                action = "skip"
                reason = f"larger than max_mb={max_mb:g}"
            else:
                action = "download"
                reason = "within lightweight provenance policy"
            candidates.append(
                RemoteFile(
                    dataset_id=accession,
                    source_type=source_type,
                    url=url,
                    local_path=dataset_dir / name,
                    content_length=length,
                    action=action,
                    reason=reason,
                )
            )
    return candidates


def fetch_pride_manifests(project: str, outdir: Path, dry_run: bool) -> list[dict[str, str]]:
    dataset_dir = outdir / project
    urls = {
        "project_json": f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{project}",
        "files_json": f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{project}/files?page=0&size=200",
        "proteomecentral_page": f"https://proteomecentral.proteomexchange.org/dataset/{project}",
    }
    rows = []
    for label, url in urls.items():
        suffix = ".json" if label.endswith("json") else ".html"
        path = dataset_dir / f"{project}_{label}{suffix}"
        status = "dry_run"
        if not dry_run:
            try:
                data = fetch_bytes(url)
                ensure_parent(path)
                path.write_bytes(data)
                status = "downloaded"
            except Exception as exc:
                status = f"error: {exc}"
        rows.append(
            {
                "dataset_id": project,
                "source_type": f"pride_{label}",
                "url": url,
                "local_path": str(path),
                "content_length": "",
                "action": "download",
                "reason": "PRIDE/ProteomeXchange metadata manifest; raw MS files are not downloaded",
                "status": status,
            }
        )
    source_url = f"https://proteomecentral.proteomexchange.org/dataset/{project}\n"
    write_text(dataset_dir / "source_url.txt", source_url, dry_run)
    return rows


def fetch_source_snapshots(
    snapshot_configs: list[dict], outdir: Path, dry_run: bool
) -> list[dict[str, str]]:
    rows = []
    for snapshot in snapshot_configs:
        dataset_id = snapshot["dataset_id"]
        dataset_dir = outdir / dataset_id
        source_urls: list[str] = []
        for item in snapshot.get("urls", []):
            label = item["label"]
            url = item["url"]
            source_urls.append(url)
            suffix = ".json" if url.lower().endswith(".json") else ".html"
            path = dataset_dir / f"{label}{suffix}"
            status = "dry_run"
            if not dry_run:
                try:
                    data = fetch_bytes(url)
                    ensure_parent(path)
                    path.write_bytes(data)
                    status = "downloaded"
                except Exception as exc:
                    status = f"error: {exc}"
            rows.append(
                {
                    "dataset_id": dataset_id,
                    "source_type": label,
                    "url": url,
                    "local_path": str(path),
                    "content_length": "",
                    "action": "download",
                    "reason": "source page snapshot; raw instrument files are not downloaded",
                    "status": status,
                }
            )
        write_text(dataset_dir / "source_url.txt", "\n".join(source_urls) + "\n", dry_run)
    return rows


def build_boolean_query(query_config: dict) -> str:
    literal = query_config.get("literal_query")
    if literal:
        query = str(literal).strip()
    else:
        parts = []
        for group in query_config.get("expansion_groups", []):
            terms = [str(term).strip() for term in group if str(term).strip()]
            if not terms:
                continue
            parts.append("(" + " OR ".join(terms) + ")")
        query = " AND ".join(parts)
    excludes = [str(term).strip() for term in query_config.get("exclude_terms", []) if str(term).strip()]
    if excludes:
        query = f"({query}) NOT (" + " OR ".join(excludes) + ")"
    return query


def eutils_url(endpoint: str, params: dict[str, str | int]) -> str:
    base = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi"
    params = {**params, "tool": "PAL_CS_step04_fetcher", "retmode": "json"}
    return base + "?" + urllib.parse.urlencode(params)


def search_ncbi_gds(query_config: dict, search_dir: Path) -> dict:
    query_id = query_config["query_id"]
    query = build_boolean_query(query_config)
    retmax = int(query_config.get("max_results", 50))
    esearch = eutils_url("esearch", {"db": "gds", "term": query, "retmax": retmax})
    search_data = json.loads(fetch_bytes(esearch).decode("utf-8", errors="replace"))
    ids = search_data.get("esearchresult", {}).get("idlist", [])
    summary_data = {}
    if ids:
        esummary = eutils_url("esummary", {"db": "gds", "id": ",".join(ids)})
        summary_data = json.loads(fetch_bytes(esummary).decode("utf-8", errors="replace"))
    result = {
        "query_id": query_id,
        "database": "ncbi_gds",
        "query": query,
        "esearch_url": esearch,
        "record_count": int(search_data.get("esearchresult", {}).get("count", 0)),
        "returned_ids": ids,
        "esummary": summary_data,
    }
    path = search_dir / f"{query_id}.json"
    ensure_parent(path)
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    return result


def search_pride_projects(query_config: dict, search_dir: Path) -> dict:
    query_id = query_config["query_id"]
    query = build_boolean_query(query_config)
    retmax = int(query_config.get("max_results", 50))
    url = (
        "https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?"
        + urllib.parse.urlencode({"keyword": query, "page": 0, "size": retmax})
    )
    payload_text = fetch_bytes(url).decode("utf-8", errors="replace")
    result = {
        "query_id": query_id,
        "database": "pride_projects",
        "query": query,
        "search_url": url,
        "raw_response": json.loads(payload_text) if payload_text.strip().startswith("{") else payload_text,
    }
    path = search_dir / f"{query_id}.json"
    ensure_parent(path)
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    return result


def search_metabolomics_workbench(query_config: dict, search_dir: Path) -> dict:
    query_id = query_config["query_id"]
    query = build_boolean_query(query_config)
    # Metabolomics Workbench search endpoints are less uniform than NCBI E-utilities.
    # Store a deterministic query plan for manual/API follow-up without hardcoding terms.
    search_url = "https://www.metabolomicsworkbench.org/data/DRCCMetadata.php"
    result = {
        "query_id": query_id,
        "database": "metabolomics_workbench",
        "query": query,
        "search_url": search_url,
        "status": "query_plan_recorded_manual_or_api_follow_up_required",
    }
    path = search_dir / f"{query_id}.json"
    ensure_parent(path)
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    return result


def write_search_summary(search_dir: Path, results: list[dict]) -> None:
    path = search_dir / "search_summary.csv"
    ensure_parent(path)
    with path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = ["query_id", "database", "query", "record_count", "result_path", "status"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for result in results:
            query_id = result["query_id"]
            writer.writerow(
                {
                    "query_id": query_id,
                    "database": result["database"],
                    "query": result["query"],
                    "record_count": result.get("record_count", ""),
                    "result_path": str(search_dir / f"{query_id}.json"),
                    "status": result.get("status", "ok"),
                }
            )


def run_configured_searches(config: dict, outdir: Path) -> list[dict]:
    search_dir = outdir / "search_results"
    results: list[dict] = []
    for query_config in enabled_items(config, "query_sets"):
        database = query_config.get("database")
        try:
            if database == "ncbi_gds":
                result = search_ncbi_gds(query_config, search_dir)
            elif database == "pride_projects":
                result = search_pride_projects(query_config, search_dir)
            elif database == "metabolomics_workbench":
                result = search_metabolomics_workbench(query_config, search_dir)
            else:
                result = {
                    "query_id": query_config.get("query_id", "unknown_query"),
                    "database": str(database),
                    "query": build_boolean_query(query_config),
                    "status": f"unsupported_database: {database}",
                }
                path = search_dir / f"{result['query_id']}.json"
                ensure_parent(path)
                path.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
        except Exception as exc:
            result = {
                "query_id": query_config.get("query_id", "unknown_query"),
                "database": str(database),
                "query": build_boolean_query(query_config),
                "status": f"error: {exc}",
            }
            path = search_dir / f"{result['query_id']}.json"
            ensure_parent(path)
            path.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
        results.append(result)
        time.sleep(0.34)
    write_search_summary(search_dir, results)
    return results


def write_manifest(path: Path, rows: list[dict[str, str]], dry_run: bool) -> None:
    if dry_run:
        return
    ensure_parent(path)
    fieldnames = [
        "dataset_id",
        "source_type",
        "url",
        "local_path",
        "content_length",
        "action",
        "reason",
        "status",
        "sha256",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_checksums(outdir: Path, dry_run: bool) -> None:
    if dry_run or not outdir.exists():
        return
    for dataset_dir in [p for p in outdir.iterdir() if p.is_dir()]:
        rows = []
        for path in sorted(dataset_dir.rglob("*")):
            if not path.is_file():
                continue
            if path.name.startswith("checksums_sha256"):
                continue
            rows.append({"file": str(path), "sha256": sha256_file(path)})
        if not rows:
            continue
        checksum_path = dataset_dir / "checksums_sha256.csv"
        with checksum_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["file", "sha256"])
            writer.writeheader()
            writer.writerows(rows)


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--max-mb", type=float, default=None)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--search-only", action="store_true")
    parser.add_argument("--run-searches", action="store_true")
    parser.add_argument("--geo-only", action="store_true")
    parser.add_argument("--skip-geo", action="store_true")
    parser.add_argument("--skip-pride", action="store_true")
    parser.add_argument("--skip-metabolomics", action="store_true")
    args = parser.parse_args(list(argv) if argv is not None else None)

    config = load_config(args.config)
    max_mb = config_max_mb(config, args.max_mb)
    skip_patterns = config_skip_patterns(config)
    rows: list[dict[str, str]] = []
    args.outdir.mkdir(parents=True, exist_ok=True)

    search_results: list[dict] = []
    if args.search_only or args.run_searches:
        if args.dry_run:
            print("Search mode ignores --dry-run because API search writes only metadata files.", file=sys.stderr)
        search_results = run_configured_searches(config, args.outdir)

    if args.search_only:
        summary = {
            "generated_at_utc": utc_now(),
            "config": str(args.config),
            "outdir": str(args.outdir),
            "search_results": len(search_results),
            "search_summary": str(args.outdir / "search_results" / "search_summary.csv"),
        }
        print(json.dumps(summary, indent=2, ensure_ascii=False))
        return 0

    if not args.skip_geo:
        for item in enabled_items(config, "known_geo_accessions"):
            accession = item["accession"]
            source_url_path = args.outdir / accession / "source_url.txt"
            write_text(
                source_url_path,
                f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}\n",
                args.dry_run,
            )
            for remote in collect_geo_files(accession, args.outdir, max_mb, skip_patterns):
                status = download_file(remote, args.dry_run)
                sha = ""
                if (
                    not args.dry_run
                    and remote.local_path.exists()
                    and remote.action == "download"
                    and not status.startswith("error:")
                ):
                    sha = sha256_file(remote.local_path)
                rows.append(
                    {
                        "dataset_id": remote.dataset_id,
                        "source_type": remote.source_type,
                        "url": remote.url,
                        "local_path": str(remote.local_path),
                        "content_length": str(remote.content_length or ""),
                        "action": remote.action,
                        "reason": remote.reason,
                        "status": status,
                        "sha256": sha,
                    }
                )
                time.sleep(0.1)

    if not args.geo_only and not args.skip_pride:
        for item in enabled_items(config, "known_pride_projects"):
            project = item["project_id"]
            rows.extend(fetch_pride_manifests(project, args.outdir, args.dry_run))

    if not args.geo_only and not args.skip_metabolomics:
        rows.extend(fetch_source_snapshots(enabled_items(config, "source_snapshots"), args.outdir, args.dry_run))

    manifest_path = args.outdir / "fetch_manifest.csv"
    write_manifest(manifest_path, rows, args.dry_run)
    write_checksums(args.outdir, args.dry_run)

    summary = {
        "generated_at_utc": utc_now(),
        "config": str(args.config),
        "outdir": str(args.outdir),
        "dry_run": args.dry_run,
        "max_mb": max_mb,
        "search_results": len(search_results),
        "rows": len(rows),
        "download": sum(1 for row in rows if row["action"] == "download"),
        "skip": sum(1 for row in rows if row["action"] == "skip"),
        "manifest_path": str(manifest_path),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    if args.dry_run:
        for row in rows:
            print(
                f"{row['action'].upper()}\t{row['dataset_id']}\t"
                f"{row['source_type']}\t{row['content_length']}\t{row['url']}\t"
                f"{row['reason']}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
