# Cross-Database Structure Workflow

**English** · [简体中文](README.zh-CN.md)

This workflow deduplicates rare-earth alloy and hydride structures within each source, measures cross-database overlap, identifies hydrogen-storage families, matches hydrides to parent alloys and compares formation energies. It runs on user-supplied structure records and reference prototypes.

The rare-earth alloy and hydride case study covers 15 crystal-structure databases and three experimental alloy collections. The [case study results](#case-study-results) are available separately in `RE_census.sql`. The workflow runs independently of this file.

DeepSeek-V4.1-Flash was used to assist in developing the workflow code.

## Workflow

Structure records → within-source clustering and cross-source matching → framework assignment and parent matching → coverage and energy analysis

| Stage | Code | Method |
|---|---|---|
| A | `workflow.py`, `structure_matching.py` | Chemical scope, occupied sites and alloy or hydride assignment |
| B | `structure_matching.py` | Dimensionality, periodic matching, composition-disjoint calibration and complete linkage |
| C | `prototypes.py`, `framework.py`, `analyze.py` | Site roles, host families, parent correspondence, co-occurrence, H/M, experimental coverage and native hulls |
| D | `structure_matching.py`, `energy.py` | Joint clusters, element-resolved formation-energy offsets and Yb protocol comparisons |

### Run the workflow

We recommend **Python 3.12**. Run the following commands from the repository root to install dependencies and run the 12 crystallographic controls.

```sh
python -m pip install -r requirements.txt
python analysis/structure_matching.py
```

The repository includes the analysis code, reference templates and crystallographic controls. It contains no raw database records or data download scripts. Obtain and normalize the source records separately, then supply `blocks.jsonl.gz` and the local reference directory `aflow_catalog`. Choose a new directory for `work`.

```sh
python analysis/workflow.py blocks.jsonl.gz aflow_catalog work
python analysis/analyze.py work --output analysis_tables
```

`workflow.py` writes cluster representatives, family assignments and pairing evidence to `work/`. `analyze.py` reads that directory directly and writes tables to `analysis_tables/`. Energy comparisons use source-reported formation energies and exclude estimates flagged with `derived=true`. Large composition blocks can require substantial time and disk space for pairwise matching.

### Case study parameters

The following commands add experimental alloy records and labelled structure pairs for coverage analysis and threshold calibration.

```sh
python analysis/workflow.py blocks.jsonl.gz aflow_catalog study_work --experiments alloys.jsonl.gz --benchmark pairs.jsonl.gz
python analysis/analyze.py study_work --output study_tables --census-fraction-decimals 10
```

Both additional inputs are optional. For stoichiometric distances, this example rounds the computed structures’ atomic fractions to ten decimal places. Omit `--census-fraction-decimals` to use full precision.

### Analysis conventions

- **Representatives.** The default `--representative medoid` selects the member with the smallest total pairwise RMS in each within-source cluster. Input order breaks ties. The optional `--representative energy` mode ranks eligible members by `selection_energy` in eV/atom if all values are available and comparable. The medoid is retained if a value is missing or if it lies within 1e-8 eV/atom of the minimum. Each run exports one representative per cluster.
- **Yb audit.** After representative selection, split Alexandria records into the 2017–2019 and 2021–2025 protocols. Undated 1D and 2D releases join the latter. Check the site-resolved Bader populations, then select the lowest reported formation energy per reduced formula within each protocol. Compare native hull classifications on shared formulas.
- **Hydride assignment.** Retain independent evidence from the H-free framework. When such evidence is absent, inherit a derivative label only if the identified frameworks of geometrically verified parents support a single prototype family. A competing direct match such as GaRh3Y2 prevents an exclusive assignment from MgCu2 ancestry alone. Geometric correspondence is evaluated separately. Mg-rich status uses the metal-site composition.

### Input formats

- **Structures.** Each line of `blocks.jsonl.gz` is a JSON array of all terminal entries with one reduced composition across all sources. Keep stable input order, merge releases within each source, and use the final available frame for each ELEMENTA or OMat24 optimization task. Each object supplies `source`, `id`, nullable `formation_energy`, Boolean `derived`, cell lengths `a,b,c` in Å, angles `alpha,beta,gamma` in degrees, site labels `els` and fractional triples `frac`. Mixed sites use labels such as `Ni:0.75,Co:0.25`. For the energy option, provide `selection_energy` only for identity-checked terminal records with comparable energies. Use consistent source names, including `Materials Project`, `OMat24` and `JARVIS-DFT`.
- **Energy inputs.** Supply `native_hull` in eV/atom for Alexandria, OQMD, CAMD2022 and Materials Project. For Alexandria Yb structures also supply `yb_charges` as site-resolved Bader electron counts, `year` (nullable for undated lower-dimensional releases), `dimension` as `3D`, `2D` or `1D`, and `space_group` as an integer. The same-space-group and site-count comparison selects minima within joint formula, space-group and site-count strata.
- **References.** Provide the AFLOW Prototype Encyclopedia directories named by label, each containing `aflow.cif` and `info.json` with `prototype` and `space_group_number`. The required labels are defined in `analysis/prototypes.py` by `reference_pool`, `PARENT_RELATIONS`, `SUPERLATTICE` and `COMPETING_REFERENCES`. The code constructs four additional stacking references using two sets of literature-derived structural parameters and two ideal stacking models. Optional prepared JSON uses a mapping from label to `lattice` (3 × 3 in Å), `species`, `frac_coords`, and `meta` with `prototype` and `sg`.
- **Experiments.** Supply one JSON object per resolved in-scope measurement, with `collection` and a positive element-to-amount mapping `counts`. Expand grouped formulas before entry. The experimental comparison reduces amounts rounded to ten decimal places. The parent search instead uses H-free amounts scaled to the smallest coefficient and rounded to four decimals. Distance thresholds include equality with a 1e-12 numerical tolerance.
- **Calibration.** Supply one JSON object per provenance-labelled pair with `domain`, canonical composition `key`, `label` (`positive`, `negative`, or `uncertain`), and two structural objects `first` and `second`. Pairs labelled `uncertain` are excluded from calibration. All pairs with the same key share a split. The workflow computes the twelve-threshold curves and control results. The operating RMS is 0.020.

## Case study results

`RE_census.sql` lists the structures from the rare-earth alloy and hydride case study in 3,559,427 records, each with seven fields.

## Adapting the workflow to other materials

Researchers may modify the code to study other material systems. Adjust the element filters and composition rules, select appropriate prototypes and site roles, and recalibrate the matching thresholds using representative structures.

## License

The code is licensed under the [MIT License](LICENSE). Retain the copyright and permission notices in all copies or substantial portions of the code.

Source data and reference structures remain subject to their respective terms.
