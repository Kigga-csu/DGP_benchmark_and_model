#!/usr/bin/env python3
"""Clone or update external method repositories from a TSV manifest."""

from __future__ import annotations

import argparse
import csv
import subprocess
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class MethodRepo:
    method_id: str
    name: str
    repo_url: str
    local_path: Path
    priority: str
    status: str
    notes: str


def load_method_repos(path: Path) -> list[MethodRepo]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "method_id",
            "name",
            "repo_url",
            "local_path",
            "priority",
            "status",
            "notes",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")

        return [
            MethodRepo(
                method_id=row["method_id"],
                name=row["name"],
                repo_url=row["repo_url"],
                local_path=Path(row["local_path"]),
                priority=row["priority"],
                status=row["status"],
                notes=row["notes"],
            )
            for row in reader
        ]


def build_git_command(repo: MethodRepo, *, exists: bool) -> list[str]:
    if exists:
        return ["git", "-C", str(repo.local_path), "pull", "--ff-only"]
    return ["git", "clone", "--depth", "1", repo.repo_url, str(repo.local_path)]


def run_repo_command(repo: MethodRepo, *, dry_run: bool) -> tuple[str, int]:
    command = build_git_command(repo, exists=(repo.local_path / ".git").exists())
    if dry_run:
        return " ".join(command), 0

    repo.local_path.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(command, check=False)
    return " ".join(command), completed.returncode


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--methods", type=Path, default=Path("external/method_repos.tsv"))
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    failed = False
    for repo in load_method_repos(args.methods):
        command, returncode = run_repo_command(repo, dry_run=args.dry_run)
        status = "ok" if returncode == 0 else f"failed:{returncode}"
        print(f"{repo.method_id}\t{status}\t{command}", flush=True)
        failed = failed or returncode != 0
    raise SystemExit(1 if failed else 0)


if __name__ == "__main__":
    main()
