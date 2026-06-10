import tempfile
import unittest
from pathlib import Path

from scripts.download_sources import Source, list_directory_files, load_sources, sha256_file


class DownloadSourceTests(unittest.TestCase):
    def test_load_sources_reads_manifest_rows(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            manifest = Path(tmpdir) / "sources.tsv"
            manifest.write_text(
                "source_id\tname\turl\tresource_type\tpriority\tlicense_note\toutput_path\tnotes\n"
                "hpo_terms\tHPO terms\thttps://example.org/hp.obo\turl_file\thigh\tpublic\tdata/raw/hpo/hp.obo\tontology\n"
            )

            sources = load_sources(manifest)

        self.assertEqual(
            sources,
            [
                Source(
                    source_id="hpo_terms",
                    name="HPO terms",
                    url="https://example.org/hp.obo",
                    resource_type="url_file",
                    priority="high",
                    license_note="public",
                    output_path=Path("data/raw/hpo/hp.obo"),
                    notes="ontology",
                )
            ],
        )

    def test_sha256_file_hashes_file_content(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "sample.txt"
            path.write_text("abc")

            self.assertEqual(
                sha256_file(path),
                "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
            )

    def test_list_directory_files_ignores_sort_links_and_subdirectories(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            index = Path(tmpdir) / "index.html"
            index.write_text(
                '<a href="?C=N;O=D">Name</a>'
                '<a href="../">Parent Directory</a>'
                '<a href="nested/">nested/</a>'
                '<a href="_SUCCESS">_SUCCESS</a>'
                '<a href="part-00000.snappy.parquet">part</a>'
            )

            urls = list_directory_files(index.as_uri())

        self.assertEqual(
            urls,
            [
                index.as_uri().replace("index.html", "_SUCCESS"),
                index.as_uri().replace("index.html", "part-00000.snappy.parquet"),
            ],
        )


if __name__ == "__main__":
    unittest.main()
