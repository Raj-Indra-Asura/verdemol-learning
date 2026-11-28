# Unified 20-Week Learning Path

This is the table of contents. Start at [Day 1](START_HERE.md) and follow **Next** to read in order. Percentages mark planned milestones, not finished work. Authors: use the [handoff map](PRODUCT_PROGRESS_MAP.md) for what each week must produce and the [prompt menu](prompts/README.md) to write one part at a time. Hardware, runtime and publication entries below are targets, not guarantees.

## Phase 1: Foundations & Leakage-Proof Splits

- **[Week 01: Project Understanding & SMILES Standardization](roadmap/week-01-project-understanding-and-smiles/README.md)** (5% · *8 GB Codespace*) — RDKit SMILES canonicalization, charge neutralization, salt/mixture tagging, InChIKey dedup, uv.lock + CI
- **[Week 02: Datasets, Provenance & License Firewall](roadmap/week-02-datasets-provenance-and-license-firewall/README.md)** (12% · *8 GB Codespace*) — Reproduce the four pinned source groups: ApisTox, ADORE, six TDC endpoints and LOTUS. Use the [source-specific terms](datasets/README.md), not one license for the whole collection.
- **[Week 03: Splitters & Tanimoto Leakage Audit Gate](roadmap/week-03-splitters-and-tanimoto-leakage-audit/README.md)** (18% · *8 GB Codespace*) — Scaffold, MaxMin, Time, Occurrence, Cross-Taxa (AC2F) splitters + pairwise Tanimoto Leakage Audit Gate
- **[Week 04: Featurizer Registry & Tier-0 Sanity Baselines](roadmap/week-04-featurizer-registry-and-sanity-baselines/README.md)** (25% · *8 GB Codespace*) — scikit-fingerprints (Avalon, MACCS, ECFP4, AtomPairs) with Parquet cache + Tier 0 AtomCounts/RDKit2D baselines. The plan cites 0.81 ApisTox AUROC as a reference to check against a matching source and split, not a required score.

## Phase 2: GBDTs, Chemprop v2 & CheMeleon

- **[Week 05: GBDT Ensembles & Experiment Tracking](roadmap/week-05-gbdt-ensembles-and-experiment-tracking/README.md)** (32% · *8 GB Codespace*) — Tier 1 CatBoost, LightGBM, XGBoost, RF across 5 fixed seeds (42–46); inverse-frequency class weights from training rows only on classification tasks. Save out-of-fold predictions for Week 08. Log locally in MLflow; W&B is the full-plan mirror, not a requirement for offline practice.
- **[Week 06: D-MPNN Theory & Chemprop v2 Scratch Training](roadmap/week-06-dmpnn-theory-and-chemprop-v2-scratch/README.md)** (39% · *Kaggle T4 GPU*) — First-principles D-MPNN message-passing math + chemprop>=2.2.0 scratch training via unattended Kaggle T4
- **[Week 07: CheMeleon Foundation Model Fine-Tuning](roadmap/week-07-chemeleon-foundation-finetuning/README.md)** (46% · *Kaggle T4 GPU*) — Descriptor-pretrained CheMeleon (12.9M params, Zenodo weights) 5-seed fine-tuning across ApisTox, ADORE & 6 TDC tasks
- **[Week 08: Hybrid OOF Stacking & Statistical Significance](roadmap/week-08-hybrid-stacking-and-statistical-rigor/README.md)** (52% · *8 GB Codespace*) — Leak-free out-of-fold meta-stacker + 10,000-iter Paired Bootstrap 95% CIs & Holm-Bonferroni CLDs (H2)

## Phase 3: Uncertainty, AD, Explainability & Midterm

- **[Week 09: MAPIE v1 Conformal Uncertainty Quantification](roadmap/week-09-mapie-v1-conformal-uncertainty/README.md)** (59% · *8 GB Codespace*) — Conformal prediction theory + MAPIE v1 (SplitConformalClassifier, ConformalizedQuantileRegressor) targeting 90% +/- 3% coverage
- **[Week 10: Applicability Domain & OOD Abstention Gate](roadmap/week-10-applicability-domain-and-ood-abstention/README.md)** (66% · *8 GB Codespace*) — scikit-fingerprints AD checks (kNN/centroid Tanimoto distance), PAINS/Lipinski filters, explicit LOW_CONFIDENCE_OOD gate (H3)
- **[Week 11: SHAP, Substructure Masking & Counterfactuals](roadmap/week-11-shap-substructure-and-counterfactuals/README.md)** (72% · *8 GB Codespace*) — Descriptor SHAP, RDKit substructure masking, opposite-class counterfactuals, docs/failure_analysis.md (top 15 bee-tox FNs)
- **[Week 12: CSTU Midterm Exam Buffer & Halfway Audit](roadmap/week-12-midterm-buffer-and-halfway-audit/README.md)** (72% · *Light review*) — Protected CSTU midterm buffer (2 hrs max): halfway synthesis review + 20-question mastery quiz; zero new features

## Phase 4: Screening, Serving & Live Workbench

- **[Week 13: LOTUS & Bangladesh Botanical Screening](roadmap/week-13-lotus-and-bangladesh-botanical-screen/README.md)** (78% · *Kaggle T4 (29 GB RAM)*) — Batch inference (~3 min) + conformal AD screening over 10k-25k LOTUS Plantae compounds (neem azadirachtin & karanja karanjin)
- **[Week 14: Typed SDK, CLI & FastAPI Microservice](roadmap/week-14-typed-sdk-cli-and-fastapi-service/README.md)** (84% · *8 GB Codespace*) — VerdeMolPredictor typed SDK, Typer CLI (verdemol predict/screen/audit), FastAPI + Pydantic v2 microservice (HTTP 422)
- **[Week 15: Docker, Latency Profiling & ONNX Experiment](roadmap/week-15-docker-latency-and-onnx-experiment/README.md)** (88% · *8 GB Codespace*) — Multi-stage Dockerfile (<15s boot), p95 < 250 ms CPU latency profiling, PyTorch CPU vs. ONNX experiment (chemprop#1335)
- **[Week 16: Hugging Face Space & Open Dataset Publish](roadmap/week-16-huggingface-space-and-dataset-publish/README.md)** (92% · *8 GB Codespace + HF*) — Prepare a CPU Gradio demo and a dataset card; publish only assets cleared for sharing, with a local preview if blocked.

## Phase 5: PyPI, Upstream PRs, Report & Finals

- **[Week 17: PyPI Packaging & End-to-End CI](roadmap/week-17-pypi-packaging-and-github-actions-ci/README.md)** (95% · *8 GB Codespace + Actions*) — pyproject.toml (uv/hatchling), PyPI Trusted Publishing, >=85% pytest coverage on core modules, ruff + mypy zero-error CI
- **[Week 18: Upstream Open-Source PRs (Human-Written)](roadmap/week-18-upstream-oss-prs-deepchem-chemprop/README.md)** (97% · *8 GB Codespace*) — Open 2-3 strictly 100% human-written PRs in DeepChem, Chemprop v2, or scikit-fingerprints (zero-AI-code policy)
- **[Week 19: Technical Report, Blog Series & Thesis Pitch](roadmap/week-19-technical-report-and-blog-series/README.md)** (99% · *8 GB Codespace*) — Plan a 6–8 page technical report, three blog drafts (split leakage, CheMeleon versus trees, uncertainty in the web service), and a two-page CSE 4000 thesis pitch. Trace each claim to the learner's evidence.
- **[Week 20: CSTU Final Exam Buffer & v1.0 Handoff](roadmap/week-20-finals-buffer-and-thesis-handoff/README.md)** (100% · *Light review*) — Protected CSTU final exam buffer (2 hrs max): final retrospective in reflection-journal/, GitHub pin refresh, faculty outreach
