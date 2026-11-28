# Week 04 Worked Solutions: Featurizer Registry & Tier-0 Sanity Baselines

Try [the seven practice questions](../../roadmap/week-04-featurizer-registry-and-sanity-baselines/exercises.md) first.

1. An ordered binary fingerprint gives each bit a fixed position, so the same molecule/settings produce the same vector and two vectors can align. The key must name the featurizer, all settings, feature width/type, schema and library versions.
2. Standard InChIKey can describe proton/bond alternatives as the same structure identifier. Their graph vectors can differ, and graph-based models need that distinction. Keying only by InChIKey can overwrite one valid vector with another or reuse the wrong vector.
3. The `fit` saw validation/test values while choosing the fill. Fit the median inside only the training rows for that fold and apply the fitted median to validation.
4. Check `row_id`, `inchikey`, and `canonical_smiles`. A safe shape is:

   ```python
   for split_row in split_rows:
       source = prepared_by_id[split_row["row_id"]]
       assert source["inchikey"] == split_row["inchikey"]
       assert source["canonical_smiles"] == split_row["canonical_smiles"]
       vector = cache_by_smiles[source["canonical_smiles"]]
       aligned.append(vector)
   ```

   Then verify every split row appears exactly once.

5. The model was scored on the same rows used to fit it. This can memorize examples and report an easy score. Build each fold as: fit folds 1–4 → predict fold 0; repeat; score predictions only after every train row has one OOF prediction from a model that did not see it.
6. The sample has `10` molecules. `atom_counts` has shape `(10, 18)` and ECFP4 `(10, 2048)`. In the reference organotin probe, `rdkit2d` can contain `NaN` partial-charge descriptors; the lab prints the exact failing columns. It prints the strict-versus-global scaler difference and labels all generated target values **synthetic**.
7. In `test_parquet_cache_roundtrip_reuse_tamper_and_alignment_checks`, mutate a split `canonical_smiles` and expect `Identity mismatch`; then load the ECFP4 cache under the radius-3 spec and expect `Stale feature cache`. Compare your checks with [the reference tests](../../reference-implementation/tests/test_features.py).

**Return to:** [Week 04 practice](../../roadmap/week-04-featurizer-registry-and-sanity-baselines/exercises.md)
