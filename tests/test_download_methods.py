import tempfile
import unittest
from pathlib import Path

from scripts.download_methods import MethodRepo, build_git_command, load_method_repos


class DownloadMethodsTests(unittest.TestCase):
    def test_load_method_repos_reads_manifest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            manifest = Path(tmpdir) / "methods.tsv"
            manifest.write_text(
                "method_id\tname\trepo_url\tlocal_path\tpriority\tstatus\tnotes\n"
                "migcn\tMiGCN\thttps://github.com/biomed-AI/MiGCN.git\texternal/methods/MiGCN\thigh\tplanned\tDGP baseline\n"
            )

            repos = load_method_repos(manifest)

        self.assertEqual(
            repos,
            [
                MethodRepo(
                    method_id="migcn",
                    name="MiGCN",
                    repo_url="https://github.com/biomed-AI/MiGCN.git",
                    local_path=Path("external/methods/MiGCN"),
                    priority="high",
                    status="planned",
                    notes="DGP baseline",
                )
            ],
        )

    def test_build_git_command_clones_missing_repo(self):
        repo = MethodRepo(
            method_id="migcn",
            name="MiGCN",
            repo_url="https://github.com/biomed-AI/MiGCN.git",
            local_path=Path("external/methods/MiGCN"),
            priority="high",
            status="planned",
            notes="DGP baseline",
        )

        self.assertEqual(
            build_git_command(repo, exists=False),
            ["git", "clone", "--depth", "1", repo.repo_url, str(repo.local_path)],
        )

    def test_build_git_command_updates_existing_repo(self):
        repo = MethodRepo(
            method_id="indigena",
            name="INDIGENA",
            repo_url="https://github.com/bio-ontology-research-group/indigena.git",
            local_path=Path("external/methods/indigena"),
            priority="high",
            status="planned",
            notes="Inductive baseline",
        )

        self.assertEqual(
            build_git_command(repo, exists=True),
            ["git", "-C", str(repo.local_path), "pull", "--ff-only"],
        )


if __name__ == "__main__":
    unittest.main()
