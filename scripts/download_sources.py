#!/usr/bin/env python3
"""Download direct-file sources listed in data/sources.tsv."""

from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
from dataclasses import dataclass
from html.parser import HTMLParser
from pathlib import Path
from urllib.error import URLError
from urllib.parse import urljoin
from urllib.parse import urlparse
from urllib.request import Request, urlopen


@dataclass(frozen=True)
class Source:
    source_id: str
    name: str
    url: str
    resource_type: str
    priority: str
    license_note: str
    output_path: Path
    notes: str


class LinkParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag != "a":
            return
        for key, value in attrs:
            if key == "href" and value:
                self.links.append(value)


def load_sources(path: Path) -> list[Source]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "source_id",
            "name",
            "url",
            "resource_type",
            "priority",
            "license_note",
            "output_path",
            "notes",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")

        return [
            Source(
                source_id=row["source_id"],
                name=row["name"],
                url=row["url"],
                resource_type=row["resource_type"],
                priority=row["priority"],
                license_note=row["license_note"],
                output_path=Path(row["output_path"]),
                notes=row["notes"],
            )
            for row in reader
        ]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_source(
    source: Source,
    *,
    dry_run: bool = False,
    overwrite: bool = False,
    timeout: int = 120,
) -> tuple[str, str]:
    if source.resource_type != "url_file":
        if source.resource_type == "url_directory":
            return download_directory(source, dry_run=dry_run, overwrite=overwrite, timeout=timeout)
        return source.source_id, "skipped: resource_type is not url_file/url_directory"

    if dry_run:
        return source.source_id, f"dry-run: would download {source.url}"

    expected_size = remote_content_length(source.url, timeout=timeout)
    if (
        source.output_path.exists()
        and not overwrite
        and file_size_matches(source.output_path, expected_size)
    ):
        return source.source_id, sha256_file(source.output_path)

    source.output_path.parent.mkdir(parents=True, exist_ok=True)
    download_file(source.url, source.output_path, timeout=timeout)
    return source.source_id, sha256_file(source.output_path)


def download_directory(
    source: Source,
    *,
    dry_run: bool = False,
    overwrite: bool = False,
    timeout: int = 120,
) -> tuple[str, str]:
    links = list_directory_files(source.url, timeout=timeout)
    if dry_run:
        return source.source_id, f"dry-run: would download {len(links)} files"

    source.output_path.mkdir(parents=True, exist_ok=True)
    statuses = []
    for url in links:
        output_path = source.output_path / Path(urlparse(url).path).name
        expected_size = remote_content_length(url, timeout=timeout)
        if output_path.exists() and not overwrite and file_size_matches(output_path, expected_size):
            statuses.append(f"{output_path.name}:{sha256_file(output_path)}")
            continue
        download_file(url, output_path, timeout=timeout)
        statuses.append(f"{output_path.name}:{sha256_file(output_path)}")
    return source.source_id, ";".join(statuses)


def download_file(url: str, output_path: Path, *, timeout: int = 120) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp_path = output_path.with_name(f"{output_path.name}.part")
    request = Request(url, headers={"User-Agent": "disease-gene-predict/0.1"})
    with urlopen(request, timeout=timeout) as response:
        with temp_path.open("wb") as handle:
            shutil.copyfileobj(response, handle)
    temp_path.replace(output_path)


def file_size_matches(path: Path, expected_size: int | None) -> bool:
    return expected_size is None or path.stat().st_size == expected_size


def remote_content_length(url: str, *, timeout: int = 120) -> int | None:
    request = Request(url, method="HEAD", headers={"User-Agent": "disease-gene-predict/0.1"})
    try:
        with urlopen(request, timeout=timeout) as response:
            value = response.headers.get("Content-Length")
    except OSError:
        return None
    return int(value) if value and value.isdigit() else None


def list_directory_files(url: str, *, timeout: int = 120) -> list[str]:
    request = Request(url, headers={"User-Agent": "disease-gene-predict/0.1"})
    with urlopen(request, timeout=timeout) as response:
        html = response.read().decode("utf-8", "replace")
    parser = LinkParser()
    parser.feed(html)
    return [
        urljoin(url, link)
        for link in parser.links
        if link not in {"../", "/"}
        and not link.endswith("/")
        and not link.startswith("?")
        and "?" not in link
    ]


def write_checksums(rows: list[tuple[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["source_id", "sha256_or_status"])
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path("data/sources.tsv"))
    parser.add_argument("--checksums", type=Path, default=Path("data/checksums.tsv"))
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--timeout", type=int, default=120)
    args = parser.parse_args()

    rows = []
    for source in load_sources(args.sources):
        print(f"{source.source_id}\tstarting", flush=True)
        try:
            row = download_source(
                source,
                dry_run=args.dry_run,
                overwrite=args.overwrite,
                timeout=args.timeout,
            )
        except (OSError, URLError) as error:
            row = (source.source_id, f"error: {error}")
        rows.append(row)
        print(f"{row[0]}\t{row[1]}", flush=True)

    write_checksums(rows, args.checksums)


if __name__ == "__main__":
    main()
