# Week 04: Featurizer Registry & Tier-0 Sanity Baselines

Turn each molecule into a repeatable table of numbers and check that row order, settings, splits, and scores stay connected.

- **Bring:** Week 02's prepared molecule table and target, plus Week 03's split, fold and row ID.
- **Make:** cached features, a registry that records every setting, and a simple score table.
- **Prove:** the same molecule has the same saved features, every split row gets the correct row, and preprocessing learns only from training data.
- **Wait:** tuning strong models belongs to later weeks. This week's score is a sanity check, not a winner.

Start with the notes, then run the CPU lab and build in your own `verdemol`. The checked author version lives separately in `reference-implementation/`.

The notes teach the ideas first, then show the before-and-after project tree and complete code for this week's changes.

**Author review:** pending · [Read the lesson](learning-notes.md) · [Build goal](build-task.md)

---

**Previous:** [Week 03 reflection](../week-03-splitters-and-tanimoto-leakage-audit/reflection.md) · **Next:** [Learning notes](learning-notes.md) · [Contents](../../LEARNING_PATH.md)
