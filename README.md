# VerdeMol Learning Book

VerdeMol asks one practical research question:

> Can a computer read a molecule, make useful environmental or human-health predictions, and clearly warn when a prediction should not be trusted?

This repository is a **learning book and verification laboratory**. It connects 20 ordered weeks into one end-to-end project. You follow the book, then build your own production project in a separate repository named `verdemol`. This repository also contains an AI-built [reference implementation](reference-implementation/README.md) used to test that the instructions really work.

A prediction is not proof that a substance is safe. The goal is to help decide what to study next, record uncertainty, and make the limits visible.

## Where the project stands

- **Repository structure and all 20 weekly routes:** present.
- **Learning chapters:** Weeks 01–20 have a seven-page route and navigation.
- **Fully implemented and replayed reference path:** Weeks 01–04.
- **Current connected evidence:** 58 tests pass; all four completed-week notebooks run; the pinned raw inputs are verified; nine prepared tables, 19 split tables, six feature caches, and 70 baseline runs were replayed.
- **Still pending:** human beginner review, GitHub Actions confirmation, and implementation/verification of Weeks 05–20.
- The percentages in the plan are **learning-plan milestones**, not claims that the full product is finished.

Start with [Week 01](roadmap/week-01-project-understanding-and-smiles/README.md). The completed weeks’ exact evidence is recorded in their checklists:

| Week | Implemented result | Evidence |
|---|---|---|
| 01 | SMILES standardization, fragment/charge reporting, InChIKey, duplicate groups, atomic CSV command | [Week 01 checklist](roadmap/week-01-project-understanding-and-smiles/validation-checklist.md) |
| 02 | Verified source acquisition, rights/provenance metadata, typed Parquet preparation and rejection ledger | [Week 02 checklist](roadmap/week-02-datasets-provenance-and-license-firewall/validation-checklist.md) |
| 03 | Grouped splitters, five train folds, calibration/test separation, and the Tanimoto leakage audit | [Week 03 checklist](roadmap/week-03-splitters-and-tanimoto-leakage-audit/validation-checklist.md) |
| 04 | Versioned feature registry/cache, row alignment, Tier-0 baselines and OOF predictions | [Week 04 checklist](roadmap/week-04-featurizer-registry-and-sanity-baselines/validation-checklist.md) |

Weeks 05–20 are the forward plan. Their skeleton pages describe the intended handoff but must be authored, implemented and verified before their status changes.

## What you will build

The separate learner repository follows this connected pipeline:

```text
SMILES
  -> standardized molecule identity
  -> verified source data and rights
  -> leakage-checked train/calibration/test splits
  -> reproducible molecular features
  -> tree, graph and foundation models
  -> fair paired model comparison
  -> uncertainty and out-of-domain warnings
  -> explanations and failure analysis
  -> botanical screening
  -> Python SDK, CLI and web service
  -> container, release, report and handoff
```

Every week uses named files and row identifiers from earlier weeks. This is not a collection of unrelated tutorials. A later week must be able to reload and audit the earlier result.

## The 20-week plan

### Phase 1 — Foundations and leakage-proof splits

1. **[Project understanding and SMILES](roadmap/week-01-project-understanding-and-smiles/README.md):** Python 3.11, `uv`, RDKit parsing, canonical SMILES, charge, fragments, InChIKey, tests and CI.
2. **[Datasets, provenance and License Firewall](roadmap/week-02-datasets-provenance-and-license-firewall/README.md):** verify bytes and checksums, define labels/units/rights, prepare nine local Parquet tables, and reconcile rejected rows.
3. **[Splitters and leakage audit](roadmap/week-03-splitters-and-tanimoto-leakage-audit/README.md):** scaffold, MaxMin, time, occurrence and cross-taxa assignments, with separate calibration/test rows and a fail-on-overlap gate.
4. **[Featurizer registry and baselines](roadmap/week-04-featurizer-registry-and-sanity-baselines/README.md):** AtomCounts, RDKit2D, MACCS, ECFP4, Avalon and AtomPairs; verified caches and simple fold-strict baselines.

### Phase 2 — Models and fair comparison

5. **[GBDT ensembles](roadmap/week-05-gbdt-ensembles-and-experiment-tracking/README.md):** fixed-seed CatBoost, LightGBM, XGBoost and random forest runs with OOF predictions.
6. **[D-MPNN and Chemprop](roadmap/week-06-dmpnn-theory-and-chemprop-v2-scratch/README.md):** teach message passing and train/reload a graph model from scratch.
7. **[CheMeleon fine-tuning](roadmap/week-07-chemeleon-foundation-finetuning/README.md):** compare descriptor-pretrained transfer learning with scratch graph models and trees.
8. **[Hybrid stacking and statistics](roadmap/week-08-hybrid-stacking-and-statistical-rigor/README.md):** stack aligned OOF predictions and use paired bootstrap confidence intervals plus multiple-test correction.

### Phase 3 — Reliability and explanation

9. **[MAPIE conformal uncertainty](roadmap/week-09-mapie-v1-conformal-uncertainty/README.md):** fit on the reserved calibration rows and measure coverage, set size and interval width.
10. **[Applicability domain and OOD abstention](roadmap/week-10-applicability-domain-and-ood-abstention/README.md):** return an explicit `LOW_CONFIDENCE_OOD` warning for unfamiliar chemistry.
11. **[SHAP, substructures and counterfactuals](roadmap/week-11-shap-substructure-and-counterfactuals/README.md):** explain fixed predictions, inspect false negatives and document explanation limits.
12. **[Midterm audit](roadmap/week-12-midterm-buffer-and-halfway-audit/README.md):** replay the current bundle; no new model features during the protected review week.

### Phase 4 — Screening and production service

13. **[LOTUS and Bangladesh botanical screening](roadmap/week-13-lotus-and-bangladesh-botanical-screen/README.md):** batch-score a documented subset and reconcile input, rejection and output counts. Rankings are not safety findings.
14. **[Typed SDK, CLI and FastAPI](roadmap/week-14-typed-sdk-cli-and-fastapi-service/README.md):** one typed contract for library, command line and HTTP, including invalid-input behavior.
15. **[Docker and ONNX experiment](roadmap/week-15-docker-latency-and-onnx-experiment/README.md):** measure container boot and CPU latency; retain the native path if ONNX export fails.
16. **[Demo and dataset release review](roadmap/week-16-huggingface-space-and-dataset-publish/README.md):** prepare a demo and file-by-file rights decision before public release.

### Phase 5 — Release and final handoff

17. **[Packaging and CI](roadmap/week-17-pypi-packaging-and-github-actions-ci/README.md):** build/install a wheel in a clean environment; run lint, types, tests and coverage checks.
18. **[Upstream contributions](roadmap/week-18-upstream-oss-prs-deepchem-chemprop/README.md):** human-written, review-aware contributions; no AI-written upstream patches or PR text.
19. **[Technical report and thesis pitch](roadmap/week-19-technical-report-and-blog-series/README.md):** trace every claim to evidence, limitations and a release inventory.
20. **[Final audit and handoff](roadmap/week-20-finals-buffer-and-thesis-handoff/README.md):** replay one path, list blockers and unfinished work, and give the next reader a truthful starting point.

The complete ordered route is in [LEARNING_PATH.md](LEARNING_PATH.md). Exact input/output connections are in [PRODUCT_PROGRESS_MAP.md](PRODUCT_PROGRESS_MAP.md).

## Research questions

These are questions to test, not promised results:

- **H1 — Transfer:** compare CheMeleon fine-tuning, a graph model trained from scratch, and fingerprint tree models on the same fixed tasks.
- **H2 — Hybrid model:** test whether OOF stacking improves paired performance after statistical correction.
- **H3 — Reliability:** test measured uncertainty coverage and whether unfamiliar examples produce visible OOD warnings. LOTUS is unlabelled, so it can test warnings but not measured coverage.

See the [course overview](COURSE_OVERVIEW.md) and [six release gates](release-records/README.md) for the complete scientific contract.

## Data and the License Firewall

The reference checks use four pinned source groups and 18 verified files:

- ApisTox
- ADORE
- six TDC ADMET/toxicity endpoints
- the frozen LOTUS catalog

Full source bytes live locally in `datasets/raw/` after restore. They are deliberately excluded from Git. [datasets/README.md](datasets/README.md) records restore commands, versions, checksums, row counts and rights.

Important: `MIT` permission for loader code does not grant permission to redistribute dataset contents. ApisTox uses non-commercial author terms. Several TDC upstream rights remain unspecified. Read the [License Firewall](LICENSE_FIREWALL.md) before sharing raw data, derived tables, predictions or model weights.

For quick exercises only, this repository includes the ten-row [practice sample](datasets/mini_samples/README.md). It has no measured outcome labels and cannot validate a model.

## How to use the book

1. Read [START_HERE.md](START_HERE.md).
2. Read [HOW_TO_NAVIGATE.md](HOW_TO_NAVIGATE.md), [LEARNING_RULES.md](LEARNING_RULES.md) and [LICENSE_FIREWALL.md](LICENSE_FIREWALL.md).
3. Follow one week in order:
   - short README preview;
   - complete learning notes;
   - exercises and lab;
   - build task in your separate `verdemol` repository;
   - checklist and evidence;
   - quiz;
   - reflection.
4. Keep the learner checkboxes blank until you perform the checks yourself.
5. Record failures as evidence. Do not turn an expected result into a claim that a run passed.

In Weeks 01–04 the notes first teach the ideas, then show the project before and after the week, the changed files, complete implementation code and tests, and checks for the handoff. These staged examples reconstruct a learning path from the current reference; they are not a claim about historical commits. Generated lockfiles, downloaded datasets and outputs are identified separately.

Useful shortcuts:

- [Quick navigation](QUICK_NAV.md)
- [Cross-reference: weeks, target code and labs](CROSS_REFERENCE.md)
- [Glossary](GLOSSARY.md)
- [Author prompts](prompts/README.md)
- [Progress tracker](progress-tracker.md)
- [Final handoff structure](final-submission/README.md)

## Reference implementation

The [reference implementation](reference-implementation/README.md) is the author's AI-built proof build. It:

- follows the same connected week-by-week path;
- keeps code, tests and environment locks in Git;
- keeps full data, models and generated outputs in ignored local artifact folders;
- records commands, versions, checksums, row reconciliation, failures and measured results;
- is separate from the learner's production `verdemol`.

Run repository integrity checks with:

```sh
python validation/validate_repo.py
python -m unittest discover -s validation -p 'test_*.py'
```

Run the currently implemented reference tests with:

```sh
uv sync --project reference-implementation --extra test --frozen
uv run --project reference-implementation --extra test --frozen pytest -q
```

Passing repository validation means the documented structure, notebooks, links and basic firewall checks pass. It does **not** by itself prove scientific quality or that Weeks 05–20 are complete.

## Release targets

Planned product milestones:

- Week 04: `v0.1.0`
- Week 08: `v0.2.0`
- Week 11: `v0.5.0-mvp` freeze
- Week 16: `v0.8.0`
- Week 19: `v1.0.0`

The plan's final release must account for six evidence gates: no leakage, fair comparison, reliable uncertainty, explained failures, a working timed service, and installable checked code. A target, tag, deployment or published result is recorded only after the actual evidence exists.

---

