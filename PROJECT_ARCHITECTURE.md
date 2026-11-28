# VerdeMol System Architecture & Lowest-Cost Resource Budget

## Five technical layers to build twice

The author implements and tests these layers in the [book's reference project](reference-implementation/README.md). The learner follows the same instructions in their own `verdemol` repo. Only the second is the learner's production release.
1. **Standardization & Leakage Gate (`data/`, `splits/`):** Deterministic RDKit canonicalization, salt/mixture logging, InChIKey deduplication, and pairwise Tanimoto leakage audit (0 exact overlap + `< 0.60` novel slice).
2. **4-Tier Modeling & Statistical Harness (`features/`, `models/`, `eval/`):** Tier 0 AtomCounts/RDKit2D, Tier 1 `scikit-fingerprints` + GBDTs, Tier 2 `Chemprop v2` / `CheMeleon` (Kaggle T4), Tier 3 OOF Stacker + 10,000-iter Paired Bootstrap & Holm–Bonferroni CLDs.
3. **Uncertainty, Applicability Domain & Explainability (`uncertainty/`, `explain/`):** `MAPIE v1` conformal sets/intervals (90% nominal), `scikit-fingerprints` AD checks + `LOW_CONFIDENCE_OOD`, SHAP + substructure masking + counterfactuals.
4. **SDK, CLI, FastAPI & Docker (`api/`, `cli.py`, `deployment/`):** `VerdeMolPredictor`, Typer commands `predict`, `screen` and `audit`; FastAPI routes `/predict`, `/screen` and `/health` with Pydantic v2. Test invalid SMILES (HTTP 422), container boot and single-molecule CPU latency. Keep native serving if the ONNX export fails.
5. **Public Workbench & Dataset (`ui/`):** CPU Gradio demo for molecule-text scoring, uncertainty charts and filtering LOTUS results, plus the subset cleared by the [sharing policy](LICENSE_FIREWALL.md). Keep a local demo if hosting or sharing is not available.

The [six release gates](release-records/README.md#six-checks-for-v100) give the numeric targets and evidence for the product. They are separate from the book's file and link checks.

## Lowest-Cost Codespace Hygiene (8 GB RAM, 16–32 GB Storage)
- Keep `datasets/mini_samples/` under 2 MB.
- Store processed splits as compressed Parquet (< 150 MB total).
- Plan full training and screening for the optional Kaggle track. Keep restricted checkpoints private; do not upload any artifact without checking its terms.
- Check free space before large installs. Keep cleanup scoped to the learner's own environment.
