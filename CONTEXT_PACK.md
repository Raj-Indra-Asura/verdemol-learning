# Ground-Truth Context Pack (Read First Before AI Authoring)

Every AI authoring session generating content inside `verdemol-learning` MUST read this file first to prevent hallucinated APIs, license leaks, or hardware-infeasible notebooks.

## Fixed inputs from the original project plan

- **Scope:** Five phases, 20 weeks, $0 spend. The original study window is 30 November 2026–18 April 2027. Aim for 9–10 hours in a normal week. Keep the two-hour exam buffers and move their calendar slots if needed without reordering chapter dependencies.
- **Research design:** Use the [Week 02 dataset, split and metric table](roadmap/week-02-datasets-provenance-and-license-firewall/build-task.md#benchmark-choices-already-made). The six TDC task IDs are already chosen. Verify the sources; do not select a new panel.
- **Acceptance:** Use the [six production release gates](release-records/README.md#six-checks-for-v100). The Week 03 benchmark slice and the Week 10 unfamiliar-molecule check use different cutoffs. Authors verify the book by building the [reference project here](reference-implementation/README.md) against the [pinned full inputs](datasets/README.md); the learner's separate release still needs its own evidence.

## Planned production stack (not the book's installed environment)
These are targets for the separate build, not a tested lockfile for the book. Before teaching an API, check its version in the relevant environment and its official documentation; record both. Use the [book dependency list](pyproject.toml) for CPU practice. If a lesson needs an unlisted package, specify and verify the smallest setup in that lesson; do not make GPU libraries a Day-1 install.

- **Python:** 3.11 (teach `uv`; create and verify the production lock in Week 01)
- **Cheminformatics:** `rdkit`, `scikit-fingerprints`
- **Tabular ML:** `catboost`, `lightgbm`, `xgboost`, `scikit-learn`
- **Deep Learning:** `chemprop>=2.2.0` (MIT Green Group D-MPNN), `CheMeleon` foundation weights (Zenodo `10.5281/ZENODO.15426600`), PyTorch Lightning
- **Uncertainty & Explainability:** `mapie>=1.0` (`SplitConformalClassifier`, `ConformalizedQuantileRegressor`), `shap`
- **Serving & Tracking:** `fastapi`, `pydantic>=2`, `uvicorn`, `typer`, `gradio>=5`, `mlflow` (local SQLite). The full plan also logs scalars, small plots and JSON summaries to W&B within the free quota; if it is unavailable, keep the local record and note what was not synced.
- **Quality:** `pytest`, `ruff`, `mypy`, GitHub Actions CI

## Hardware Constraints
- **GitHub Codespaces Default:** **8 GB RAM, 16–32 GB storage** (lowest-cost tier). All CPU notebooks in `notebooks/` must run on `datasets/mini_samples/` in **< 25 seconds** and **< 1.5 GB RAM**.
- **Resource targets:** Keep peak Codespace workload RAM <3.5 GB, offline samples <2 MB and compressed processed splits <150 MB. The stricter CPU lab budget above still applies. Measure in the stated environment rather than promising free capacity.
- **Full research runs:** Plan for Kaggle T4 in Weeks 06, 07, and 13 (estimate: 26 T4 GPU hours total, including about 18 for Week 07). Pilot the pinned stack on 32 permitted molecules before scheduling the full runs; the book's ten-row sample is not that pilot. Colab Free is a debugging fallback, not a substitute for the five-seed benchmark. No available GPU means the CPU teaching track can continue, **not** that the full experiment passed.

## Mandatory Compliance Guardrails
1. **ApisTox (`CC-BY-NC-4.0`):** Never commit raw CSVs or non-commercial weights into git; always fetch via reproducible CLI script.
2. **`scikit-fingerprints` Upstream PRs:** Strictly 100% human-written code (zero AI-generated code allowed by maintainers).
3. **No Optional RAG Layer:** Keep VerdeMol focused on deterministic scientific ML, conformal UQ, and clean serving.
