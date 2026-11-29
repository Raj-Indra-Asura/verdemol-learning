# Week 02: Datasets, Provenance & License Firewall

Find out where every benchmark table came from, what its numbers mean, and what you are allowed to share.

In Week 01 you turned one SMILES string at a time into a repeatable canonical spelling and InChIKey. Now you connect those identifiers to the four real project data sources: ApisTox, ADORE, six TDC ADMET datasets, and the LOTUS plant catalog.

- **Bring:** the Week 01 SMILES cleaner (`standardize_smiles`), canonical IDs, and the ten-row offline sample.
- **Make:** verified raw-file downloads, a source/checksum/rights manifest, and clean local Parquet tables with explicit targets, units, row IDs, duplicate/conflict flags, and split fields.
- **Not yet:** computing molecular fingerprints, choosing train/test splits, deduplicating benchmark conflicts silently, or training any model.

Read the notes, run the CPU lab on small permitted examples, try the practice questions before checking the answers, and verify the build checklist. In Week 03 you will divide these verified tables into leak-free splits without losing track of where any row came from.

The notes teach the ideas first, then show the before-and-after project tree and complete code for this week's changes.

**Author review:** pending · [Read the lesson](learning-notes.md)

---

**Previous:** [Week 01 reflection](../week-01-project-understanding-and-smiles/reflection.md) · **Next:** [Learning notes](learning-notes.md) · [Contents](../../LEARNING_PATH.md)
