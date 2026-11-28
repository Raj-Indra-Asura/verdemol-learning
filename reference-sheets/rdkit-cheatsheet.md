# RDKit & scikit-fingerprints Cheatsheet

Verified against **RDKit 2025.03.6** and **scikit-fingerprints 1.18.0** in `reference-implementation/`. Extend when structural alerts (10) are introduced.

## Week 01: Parsing, Uncharging & Identifiers

- `Chem.MolFromSmiles(smiles)` — parses SMILES text; returns `None` on invalid input (always check `if mol is None`).
- `Chem.GetMolFrags(mol)` — returns disconnected fragments without removing salts or mixtures.
- `rdMolStandardize.Uncharger().uncharge(mol)` — neutralizes ionizable charges where chemically valid; leaves permanent quaternary charges intact.
- `Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)` — deterministic canonical SMILES preserving stereochemistry and isotopes.
- `Chem.MolToInchiKey(mol)` — 27-character standard structure key for exact deduplication and overlap auditing.

## Week 03: Scaffolds, Morgan Fingerprints & MaxMin Picking

- `MurckoScaffold.MurckoScaffoldSmiles(mol=mol)` (from `rdkit.Chem.Scaffolds`) — returns canonical Bemis–Murcko ring-and-linker scaffold SMILES, or `""` for acyclic molecules.
- `rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048).GetFingerprint(mol)` — non-deprecated RDKit 2024+/2025 API for circular Morgan bit vectors (radius 3, 2048 bits) used by VerdeMol's Gate 1 leakage audit.
- `DataStructs.BulkTanimotoSimilarity(query_fp, ref_fps)` — fast batch Tanimoto similarity `[0.0, 1.0]` between one query fingerprint and all training fingerprints.
- `rdSimDivPickers.MaxMinPicker().LazyBitVectorPick(fps, pool_size, pick_count, seed=42)` (from `rdkit.SimDivFilters`) — deterministic maximum-diversity subset selection over fingerprint vectors.

## Week 04: `scikit-fingerprints` & Composition Counts (`skfp 1.18.0` / `rdkit<=2025.3.6`)

- `ECFPFingerprint(fp_size=2048, radius=2, count=False)` — binary ECFP4 (`radius=2`, `uint8`, distinct from Week 03's Gate 1 `radius=3` ECFP6 audit).
- `MACCSFingerprint(count=False)` — `166` active MACCS structural keys (`uint8`) with SMARTS bit labels via `.get_feature_names_out()`.
- `AvalonFingerprint(fp_size=512, count=False)` — `512`-bit Avalon hashed substructure fingerprint (`uint8`).
- `AtomPairFingerprint(fp_size=2048, count=False)` — `2048`-bit hashed Atom Pair fingerprint (`uint8`).
- `RDKit2DDescriptorsFingerprint(normalized=False, clip_val=2147483647)` — `200` RDKit 2D physicochemical/topological descriptors (`float32`); Gasteiger partial-charge columns may yield `NaN` on organometallics (`Sn`, `Hg`), so always apply fold-local `SimpleImputer(strategy="median", keep_empty_features=True)`.
- Compatibility note: `scikit-fingerprints==1.18.0` requires `rdkit<=2025.3.6`, and `importlib.metadata.version("scikit-fingerprints")` reports its installed version cleanly (`skfp` exposes no `__version__` attribute).
