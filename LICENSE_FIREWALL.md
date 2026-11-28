# License Firewall Policy (`Apache-2.0` vs. `CC-BY-NC-4.0`)

| Asset | License | Storage & Distribution Rule |
|---|---|---|
| `verdemol` & `verdemol-learning` source code | **Apache-2.0** is the intended code license | Before publication, verify the license file in each repository. The intended code license does not grant rights to the data or weights. |
| **ApisTox** (honeybee ecotox) | Apply the authors' **CC BY-NC 4.0** terms | Local non-commercial verification only. **Never commit raw files.** Do not upload checkpoints without a separate rights review. |
| **ADORE** (aquatic ecotox) | **CC BY 4.0** | Commercial-safe with full Eawag ERIC attribution |
| **TDC ADMET** ([six fixed tasks](roadmap/week-02-datasets-provenance-and-license-firewall/build-task.md#benchmark-choices-already-made)) | The loader's MIT license is **not** a data license | Record the source, terms and attribution for each task before use |
| **LOTUS** (phytochemicals) | The [selected frozen deposit](https://doi.org/10.5281/zenodo.19360665) lists **CC BY 4.0** | Attribute this release. Permission to share source structures does not by itself clear model scores, weights or joined fields |

At Week 02 record the source URL, version, checksum, license evidence, attribution and permitted use for **each** asset. Carry these records through training and screening. Before Weeks 16–17 publish anything, check the exact files and their inputs, including weights, scores and sample rows. If permission is unclear, keep the asset out of the public bundle, document the block and use a clearly labelled, permitted demo instead. A filename scan is not a license review.

The [source register](datasets/README.md) and [download manifest](datasets/sources.tsv) can be shared. Full research inputs live under the ignored `datasets/raw/`; derived artifacts stay in `reference-implementation/artifacts/`. Do not force-add either directory to Git.
