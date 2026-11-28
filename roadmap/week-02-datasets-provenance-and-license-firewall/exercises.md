# Week 02 practice: datasets, provenance & License Firewall

Try each problem before opening the [worked answers](../../solutions/week-02/README.md). Use the [notes](learning-notes.md) if a word or step is unclear.

## A. Think it through

1. PyTDC's Python library is released under an MIT license, and the LOTUS Zenodo deposit carries a `CC-BY-4.0` license. Why can you still **not** legally publish a combined table of predictions trained on ApisTox (`CC-BY-NC-4.0`) and all six TDC tasks without separate upstream rights checks? Separately, if a model outputs a higher number for `LD50_Zhu` (`-log10(mol/kg)`) and a higher number for `ADORE` (`log10(mg/L)`), which prediction indicates **higher** acute toxicity in each task?
2. The original project plan lists `29,945` records across the six TDC tasks and `95,191` LOTUS Plantae structures, whereas our pinned raw downloads contain `29,975` TDC CSV rows and `558,566` LOTUS `Archaeplastida` rows. Why must you **not** delete random rows to hit `29,945` or `95,191`, and what happens if your preparation script silently drops the two unparseable SMILES strings in `Solubility_AqSolDB`?

## B. Find the bug

3. A colleague wrote this script to combine `hERG` rows and publish a shared `dataset.parquet` into Git:

   ```python
   deduped = {}
   for row in csv.DictReader(open("datasets/raw/tdc/herg.csv")):
       std = standardize_smiles(row["Drug"])
       deduped[std.inchikey] = {"smiles": std.canonical_smiles, "y": float(row["Y"])}
   pd.DataFrame(deduped.values()).to_parquet("datasets/herg_clean.parquet")
   ```

   Identify **three** provenance, scientific, or firewall bugs in this snippet and show how Week 02's pattern fixes each one.

4. Another script tries to filter LOTUS to plant compounds and verify its Parquet output:

   ```python
   import gzip, csv, pyarrow.parquet as pq

   plant_rows = []
   with gzip.open("datasets/raw/lotus/260413_frozen_metadata.csv.gz", "rt") as f:
       for row in csv.DictReader(f):
           if row["structure_taxonomy_classyfire_01kingdom"] == "Plantae":
               plant_rows.append(row)

   # Re-read check skipped because write_table returned None without raising
   pq.write_table(table, out_path)
   ```

   Identify **three** bugs (column/value, row-definition, and integrity check) and explain how to fix them.

## C. Try it on files and tests

5. From the learning repository root, open [`week-02-lab.ipynb`](../../notebooks/week-02-lab.ipynb) and run every cell from a fresh kernel (**Kernel → Restart Kernel and Run All**). Record:
   - Which tasks have `commercial_use_allowed = False` vs. `True` and `redistribute_derived_allowed = False` vs. `True`.
   - What happened when `prepare_tdc_task` ran on the synthetic fixture with `quarantine_invalid=False` vs. `quarantine_invalid=True`.
   - Why `synthetic_ethanol_a` and `synthetic_ethanol_b` were flagged with `has_label_conflict=True` yet still retained.
6. In `tests/test_fetchers.py`, inspect or write two focused `pytest` assertions:
   - One proving `verify_prepared_outputs` raises `ValueError` if a saved `.parquet` file is modified by even a few bytes after `provenance_manifest.json` was written.
   - One proving `prepare_tdc_task(..., quarantine_invalid=False)` raises `ValueError` on an invalid SMILES without leaving a partial `.parquet` file on disk.
   Run `pytest` and explain why both checks are necessary before touching full research datasets.

**Side trips:** [CPU lab](../../notebooks/week-02-lab.ipynb) · [Worked answers](../../solutions/week-02/README.md) (after trying). Return here, then continue to the build task.

---

**Previous:** [Learning notes](learning-notes.md) · **Next:** [Build task](build-task.md) · [Contents](../../LEARNING_PATH.md)
