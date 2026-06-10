# DGP Benchmark And Model

AAAI-oriented project for robust disease-gene prediction.

在 DGP 问题中建立新的 benchmark 标准，完成当前方法的性能测试，并找出真正有效的特征和模型。

## Current Artifacts

- `docs/disease_gene_predict_aaai_roadmap.md`: research direction and AAAI strategy.
- `docs/genotip_dgp_model_design.md`: genetics-informed benchmark and model design.
- `docs/paper_registry.tsv`: paper/method registry with code/data priority.
- `docs/benchmark_spec.md`: benchmark protocol for random, cold, temporal, degree-stratified, and PU settings.
- `docs/reproduction_plan.md`: staged plan for data loading, split generation, lightweight baselines, and recent method reproduction.
- `docs/method_reproduction_playbook.md`: external method reproduction plan and comparability policy.
- `docs/tipu_dgp_v0_usage.md`: current TIPU-DGP v0 model usage and next feature modules.
- `docs/tipu_dgp_build_status.md`: current real-data conversion, v0 runs, and next build step.
- `external/method_repos.tsv`: GitHub repository list for external method code.
- `wrappers/README.md`: standard wrapper interface for reproduced methods.

## Current Recommendation

Build a benchmark-first paper with a genetics-informed reference method: `GenoTIP-DGP`, a temporal-inductive positive-unlabeled disease-gene ranker that integrates GWAS-derived evidence. Avoid using random-split AUROC as the main claim because it can be inflated by random negatives, disease/gene popularity, and entity leakage.

## Next Step

Create versioned data manifests and implement the split generator before training any heavy model.
