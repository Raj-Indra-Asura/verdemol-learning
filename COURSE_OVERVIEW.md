# Course Overview: What VerdeMol Is & Why It Exists

## Plain-Language Summary
VerdeMol uses examples with known results to learn patterns in molecules. The learner will compare different ways to make predictions about effects on bees, aquatic life and people, then build a small tool that shows the predictions and their limits. The goal is to help decide **what to study next**, not to certify that a substance is safe. This is a semester project at Chandpur Science and Technology University (CSTU).

## Research questions (technical names for later)
- **H1 (Cross-Domain Transfer):** Compare descriptor-pretrained `CheMeleon`, a graph model trained from scratch, and fingerprint tree models across the [fixed ecological and ADMET benchmarks](roadmap/week-02-datasets-provenance-and-license-firewall/build-task.md#benchmark-choices-already-made). This tests whether pretraining helps across these tasks. Training and evaluating each task separately does not, by itself, prove that training on human data improved an ecological prediction.
- **H2 (Hybrid Ensembling):** Out-of-fold stacking of `CatBoost`/`LightGBM` (`scikit-fingerprints`) with fine-tuned `CheMeleon` outperforms any single model family under 5-seed Paired Bootstrap + Holm–Bonferroni correction.
- **H3 (Reliability & OOD Abstention):** Test whether the true answer lies in the reported set or interval 87%–93% of the time on labelled, in-domain examples (target: 90%). Separately check widening and `LOW_CONFIDENCE_OOD` warnings on unfamiliar examples; the original LOTUS test uses maximum similarity to training **< 0.35**. Those unlabelled examples can test warning behaviour, not coverage.

## Scope Guardrails
- Agree on tasks, measures and split rules before comparing models. A clear test with a negative result still answers a research question. Ten example molecules without measured outcomes cannot test any of these hypotheses.
- Optional RAG chatbot is intentionally excluded (already proven in `GridLens`).
- GSoC 2027 is treated as an optional bonus, not a hard deadline.
- Week 11 is the **MVP Freeze (`v0.5.0-mvp`)**; Weeks 12 and 20 are protected CSTU exam buffers.
