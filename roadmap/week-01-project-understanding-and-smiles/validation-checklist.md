# Week 01 checklist: molecule standardization

Keep the learner boxes blank until you complete the work in your own `verdemol`. The author records separate reference-build evidence below.

## Learner checks

- [ ] `uv sync --extra test --frozen` installs the project in its own Python 3.11 environment.
- [ ] `uv run --extra test --frozen pytest` passes all focused tests, including the 15 edge cases.
- [ ] `CCO` and `OCC` produce the same canonical SMILES and InChIKey.
- [ ] `CCO.Cl` returns two fragments and a true mixture flag; neither part disappears.
- [ ] Blank and invalid SMILES report a clear error, and a bad CSV does not leave a partial output.
- [ ] The CPU notebook runs from a fresh kernel. Record its Python/RDKit version, command, elapsed time and peak RAM; do not infer a runtime from the sample's small size.
- [ ] CI runs the same frozen install and tests.
- [ ] If local data rights allow, run the full ApisTox check. Verify its publisher checksum first. Keep both source and output outside Git; record the row and duplicate counts, invalid rows, command and observed result.

**If something fails:** preserve the error and input row. Confirm the working folder, Python 3.11 environment, and pinned data checksum before changing code. Do not skip bad rows or alter the source to get a green result. Ask whether the observed failure should change the documented rule.

## Author's reference evidence

- **2026-11-29, staged lesson-code check:** Extracted the complete files from the notes into a temporary learner project, resolved a fresh lock, installed the test extra, and ran its tests: **31 passed**. The extracted CLI also standardized all 10 practice rows. This checks the documented reconstruction, not a new full-data replay or human beginner review.
- [x] Reference implementation and focused tests added; minimum 15 edge-case test cases are present.
- [x] Connected Week 01–04 suite: `reference-implementation/.venv/bin/pytest -q reference-implementation/tests` — **58 passed** with Python 3.11.18, RDKit 2025.03.6 and pytest 8.4.2 from `uv.lock`. The 30 Week 01-focused checks remain present in that suite.
- [x] Notebook: executed all cells in a fresh `python3` kernel with `jupyter nbconvert --to notebook --execute`; **passed** in 3.51 seconds. A 100 ms process-tree sample measured peak RSS of 222,136 KiB (about 217 MiB) on this machine; this is a local observation, not a required runtime or memory limit.
- [x] Full ApisTox integration: `uv run --project reference-implementation --frozen verdemol-standardize --input datasets/raw/apistox/dataset_final.csv --output reference-implementation/artifacts/week-01/apistox-standardized.csv` — **passed**. Source MD5: `61ad9ef27a80987105a4cdb074eb102f`; 1,035 source rows became 1,035 output rows, 0 duplicate InChIKey groups, 0 invalid rows, and 1,035 unique InChIKeys. Output SHA-256: `6b991c4597e5e3455e6652cfe04ecd6b2e927b768381770cbcf07630bc60120b`. The source and output remain local and ignored by Git.
- [x] Root GitHub workflow points at `reference-implementation/` and runs the frozen install and tests.
- [x] Connected replay on the current locked environment: the full 1,035-row ApisTox source produced 1,035 outputs, 1,035 unique InChIKeys, zero duplicate groups and the same output SHA-256 `6b991c4597e5e3455e6652cfe04ecd6b2e927b768381770cbcf07630bc60120b`. Week 01, 02 and 03 notebooks were each rerun from a fresh kernel with zero error outputs.
- [ ] Human review of the lesson and reference evidence: pending.

The boxes above describe different things: code being present is not the same as a check passing. After the checks, continue to the quiz. Then record your experience in the linked journal and update the [learner tracker](../../progress-tracker.md).

---

**Previous:** [Build task](build-task.md) · **Next:** [Quiz](quiz.md) · [Contents](../../LEARNING_PATH.md)
