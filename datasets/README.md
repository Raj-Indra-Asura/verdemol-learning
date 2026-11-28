# Data for practice and for verification

The [small practice file](mini_samples/README.md) is for quick lessons. The **full source data** for the [reference implementation](../reference-implementation/README.md) belongs in `datasets/raw/` on the machine running the checks. The bytes are not part of a Git clone. Do **not** upload that folder to GitHub or to a model. Share the fetch instructions, schema, permitted examples and aggregate results instead.

## Get or check the full inputs

From the learning repo root, with Python 3.11+ and `curl`:

```sh
python datasets/fetch.py         # restore all four source groups on a new machine
python datasets/fetch.py --check # verify them again, offline, without changing files
```

For just one group, pass `apistox`, `adore`, `tdc` or `lotus`. The [source manifest](sources.tsv) pins each file's URL, byte length and publisher checksum. The [fetcher](fetch.py) checks cached copies, installs a new file only after verification, and reports errors rather than replacing changed data. Use the same command after Codespace deletion or on another permitted research machine. No login, paid API, dataset upload or manual browser download was needed for these releases.

## Source register

All **18 files (517,940,910 bytes)** were downloaded and checked on 2026-11-28. Archives are kept compressed. Counts below describe the source files, not standardized molecules, model results, or permission to redistribute.

| Local folder | Source, version and credit | What was verified | Use and sharing |
|---|---|---|---|
| `datasets/raw/apistox/` | Adamczyk, Poziemski & Siedlecki, [author release](https://github.com/j-adamczyk/ApisTox_dataset/tree/57c2c05de293a0f54c119744eb3ca9cb03bc030d); checksums from [Zenodo 11062077](https://doi.org/10.5281/zenodo.11062077) | 1,035 rows; the full labelled table and all six official split files (828 train / 207 test each). | The authors specify **CC BY-NC 4.0**. Even though the archive metadata lists CC BY, apply the stricter author terms. Local non-commercial study only under this project's policy; no raw data in Git. |
| `datasets/raw/adore/` | Schür, Gasser, Perez-Cruz, Schirmer & Baity-Jesi, [Eawag ERIC deposit](https://doi.org/10.25678/0008C9) | Complete ZIP, provider README and license. The filtered table in the ZIP has **33,448 rows**; all 11 challenge tables are included. The archive uses `a-CA2F-same` / `a-CA2F-diff` for cross-taxa challenges; keep publisher names. | Follow the supplied **CC BY 4.0** license and attribute Eawag and the authors. Read archive members as needed instead of expanding 2.75 GB. |
| `datasets/raw/tdc/` | Huang et al., [TDC / Harvard Dataverse](https://doi.org/10.7910/DVN/21LKWG); file IDs from [TDC metadata](https://github.com/mims-harvard/TDC/blob/c310c35f27e3f506411018ac43d97b8ba23ca652/tdc/metadata.py) | Six original labelled CSVs, **29,975 raw rows**. Original CSV bytes, not Dataverse's tab-separated conversion, match the publisher MD5 values. | Public research downloads. Follow each [toxicity task card](https://tdcommons.ai/single_pred_tasks/tox/) or [ADME task card](https://tdcommons.ai/single_pred_tasks/adme/) and cite its underlying source. Dataverse's deposit terms and PyTDC's code license do not settle upstream rights. Do not redistribute by default. |
| `datasets/raw/lotus/` | Rutz, Bisson & Allard, [LOTUS frozen Wikidata export, 13 Apr 2026](https://doi.org/10.5281/zenodo.19360665) | Both full compressed tables: 674,454 structure–organism–reference rows; 709,740 enriched rows with structure and organism taxonomy. | This **specific deposit is CC BY 4.0**, not a blanket CC0 grant. Cite the release. Sharing model scores also requires checking the rights for the model and its inputs. |

### TDC task and label context

| Plan name | Publisher file ID | Raw rows | Task card / original credit |
|---|---:|---:|---|
| DILI | 4259585 | 475 | [Liver injury](https://tdcommons.ai/single_pred_tasks/tox/#dili-drug-induced-liver-injury), Xu et al. |
| hERG | 4259588 | 655 | [hERG blockers](https://tdcommons.ai/single_pred_tasks/tox/#herg-blockers), Wang et al. |
| AMES | 4259564 | 7,278 | [Ames mutagenicity](https://tdcommons.ai/single_pred_tasks/tox/#ames-mutagenicity), Xu et al. |
| LD50_Zhu | 4267146 | 7,385 | [Acute toxicity](https://tdcommons.ai/single_pred_tasks/tox/#acute-toxicity-ld50), Zhu et al.; rat oral endpoint, not a human clinical label. |
| Lipophilicity_AZ | 4259595 | 4,200 | [Lipophilicity](https://tdcommons.ai/single_pred_tasks/adme/), AstraZeneca; loader ID `lipophilicity_astrazeneca`. |
| Solubility_AqSolDB | 4259610 | 9,982 | [Solubility](https://tdcommons.ai/single_pred_tasks/adme/), AqSolDB; card lists CC BY 4.0. |

The other five cards pair “Not Specified” with a CC BY link; resolve underlying rights before any public use. Five CSVs have `Drug_ID,Drug,Y`; LD50_Zhu has `ID,X,Y`. The plan's **29,945** is not a raw row count in these files: hERG has 648 distinct molecule strings in 655 rows; AMES has 7,255 in 7,278. Retain the source rows and record any label conflicts and deduplication decisions during preparation.

**LOTUS is a source catalog, not a labelled test set.** This release covers all taxa. The taxonomic field is `organism_taxonomy_02kingdom`, not the chemical classification field. Its values include `Archaeplastida` and missing values; it does not come as a pre-verified 95,191-compound “Plantae” table. Define and document the plant inclusion rule, join keys and unique structure IDs before selecting the Week 13 screening slice. Do not equate occurrence rows with unique plants or molecules.
