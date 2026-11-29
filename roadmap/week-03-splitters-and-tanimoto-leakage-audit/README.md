# Week 03: Splitters & Tanimoto Leakage Audit Gate

Keep the molecules used to learn apart from the ones used to calibrate uncertainty and check the final score.

In Week 02 you created clean local Parquet tables with canonical SMILES, InChIKeys, duplicate/conflict flags, and official split columns. Now you group repeated and structurally related molecules before splitting, reserve separate `train` folds, `calibration`, and `test` rows, and run an automated Tanimoto similarity audit across every split.

- **Bring:** Week 02 Parquet tables (`apistox`, `adore`, and the six TDC tasks), `row_id`, `inchikey`, `has_label_conflict`, `year`, `tax_group`, and published split fields.
- **Make:** versioned row-to-split Parquet assignments (`train` folds `0..4`, `calibration`, `test`), `split_manifest.json`, and `audit-splits` JSON/Markdown leakage reports.
- **Not yet:** computing molecular fingerprint feature matrices for training, fitting sanity baselines, or training any predictive model.

Read the notes, run the CPU lab, try the practice questions before checking the answers, and verify the checklist. In Week 04 you will attach cached numeric features to these exact frozen row IDs and folds.

The notes teach the ideas first, then show the before-and-after project tree and complete code for this week's changes.

**Author review:** pending · [Read the lesson](learning-notes.md)

---

**Previous:** [Week 02 reflection](../week-02-datasets-provenance-and-license-firewall/reflection.md) · **Next:** [Learning notes](learning-notes.md) · [Contents](../../LEARNING_PATH.md)
