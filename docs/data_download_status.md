# Data Download Status

Date: 2026-06-09

## Scope

Small-batch download for the `TIPU-DGP` benchmark direction:

- Open Targets `25.09` and `26.03`
- Tables only: direct target-disease associations, disease metadata, target metadata
- No full Open Targets evidence tables
- No DisGeNET full dump

## Completed Public Feature Sources

Downloaded under `data/raw/`:

- HPO ontology: `data/raw/hpo/hp.obo`
- HPO disease phenotype annotations: `data/raw/hpo/phenotype.hpoa`
- HPO gene phenotype annotations: `data/raw/hpo/genes_to_phenotype.txt`
- MGI gene phenotype report: `data/raw/mgi/MGI_GenePheno.rpt`
- MGI disease report: `data/raw/mgi/MGI_Geno_DiseaseDO.rpt`
- GO ontology: `data/raw/go/go.obo`
- GOA human annotations: `data/raw/go/goa_human.gaf.gz`
- HGNC complete gene set: `data/raw/hgnc/hgnc_complete_set.txt`
- Reactome UniProt pathway mapping: `data/raw/reactome/UniProt2Reactome_All_Levels.txt`
- STRING human physical links v12.0: `data/raw/string/9606.protein.physical.links.v12.0.txt.gz`

Derived mapping:

- `data/processed/mappings/hgnc_ensembl_ncbi_gene_map.tsv`

Checksum file:

- `data/checksums.tsv`

## Open Targets Small Batch

Manifest:

- `data/opentargets_small_sources.tsv`

Current local status:

- `data/raw/open_targets/25.09`: complete for benchmark v0
- `data/raw/open_targets/26.03`: complete for benchmark v0/v0.1

### 25.09 Status

Complete:

- `data/raw/open_targets/25.09/association_direct/`
- `data/raw/open_targets/25.09/disease/disease.parquet`
- `data/raw/open_targets/25.09/target/`

### 26.03 Status

Complete:

- `data/raw/open_targets/26.03/association_direct/`
- `data/raw/open_targets/26.03/disease/disease.parquet`
- `data/raw/open_targets/26.03/target/`

## Resume Command

To refresh or resume future small-batch downloads:

```bash
python scripts/download_sources.py \
  --sources data/opentargets_small_sources.tsv \
  --checksums data/opentargets_small_checksums.tsv \
  --timeout 300
```

The downloader now:

- ignores HTML sorting links such as `?C=N;O=D`
- writes to `.part` temporary files
- atomically replaces the final file only after a complete download
- checks remote `Content-Length` before skipping existing files

## Current Limitation

No full Open Targets evidence table has been downloaded. The current benchmark uses direct associations plus disease/target metadata only.
