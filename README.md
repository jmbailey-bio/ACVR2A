# Activin receptor IIA in pulmonary arterial hypertension

Passed internal AI review (2026-12-07).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24932297.svg)](https://doi.org/10.5281/zenodo.24932297)
[![Source and artifact checks](https://github.com/jmbailey-bio/ACVR2A/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ACVR2A/actions/workflows/verify.yml)

This preprint compares published PAH trial endpoints with three public-data analyses: donor-paired endothelial RNA-seq in GSE303084 (including a round-1 GEO metadata swap audit and flow-versus-static versus high-versus-low shear contrasts) plus lung FPKM in GSE272776, 960-point ectodomain burial in the 25 November 2026 ACVR2A miniprotein crystals and in activin and BMP complexes, and six achiral substitutions on dorsomorphin. The six ACVR2A-OPT compounds are computational substitutions on a promiscuous kinase scaffold, not tested inhibitors. The OpenFDA search for 2026 safety reports returned HTTP 429 (`OVER_RATE_LIMIT`, `Retry-After` 44,907 seconds) on 7 December 2026, archived in `openfda_rate_limit_status.json`; this archive does not contain FAERS counts.

[Read the manuscript](ACVR2A_Translational_Pharmacology_Preprint.pdf) or [inspect its Markdown source](ACVR2A_Translational_Pharmacology_Preprint.md). Archived on Zenodo: [10.5281/zenodo.24932297](https://doi.org/10.5281/zenodo.24932297). Code archive: [jmbailey-bio/ACVR2A](https://github.com/jmbailey-bio/ACVR2A).

## Reproduce the analyses

From this directory, use Python 3.12, uv, curl, and a local installation of Chrome or Chromium. The analysis scripts cache public source responses under `.cache/`. A later download can reflect database revisions. Figures read the tracked CSV tables directly. Set `CHROME_BIN` if Chrome is not on the default path. Set `OPENFDA_API_KEY` if the unauthenticated OpenFDA quota is exhausted; the key is not written into the cache filename.

```sh
uv run --python 3.12 clinical_sources.py
uv run --python 3.12 geo_acvr2a_genomics_audit.py
uv run --python 3.12 faers_acvr2a_analysis.py --self-test
uv run --python 3.12 faers_acvr2a_analysis.py
uv run --python 3.12 pdb_acvr2a_structure_sasa.py
uv run --python 3.12 validate_acvr2a_compounds_rdkit.py
uv run --python 3.12 make_acvr2a_figures.py
uv run --python 3.12 build_pdf.py
```

Dependencies are declared in `pyproject.toml` (`uv.lock` is gitignored). `primary.py` is the shared download helper. `faers_acvr2a_analysis.py --self-test` exercises all 12 offline OpenFDA client branches. The live command writes `faers_acvr2a_results.csv`, `faers_acvr2a_ddi.csv`, and `faers_acvr2a_label_audit.csv` when the API accepts the search.

## Analysis tables

| Files | Contents |
| --- | --- |
| [Literature](acvr2a_primary_literature.csv) | PubMed identifiers, DOIs, and issue dates for 18 screened papers (17 of them among the preprint's 25 references) |
| [Genetics](acvr2a_genetic_variants.csv) · [Samples](geo_acvr2a_samples.csv) · [Contrasts](geo_acvr2a_contrasts.csv) · [Genes](geo_acvr2a_genes.csv) · [Headline](geo_acvr2a_headline.csv) · [Flow markers](geo_acvr2a_flow_markers.csv) | Open Targets 26.09 direct-evidence scores (`enableIndirect: false`), paginated ClinVar alleles, donor metadata with `condition_from_title`, contrast denominators, and canonical flow-marker verification |
| [GSE303084 results](geo_acvr2a_audit_results.csv) · [GSE272776 FPKM](geo_acvr2a_fpkm_results.csv) · [Swap check](geo_acvr2a_label_swap.csv) · [Between-round Welch](geo_acvr2a_round_compatibility.csv) | Full-matrix contrasts indexed by `contrast_id` and `gene_ix` (< 45 MB per CSV, zero dropped genes) |
| [FAERS script](faers_acvr2a_analysis.py) · [Rate-limit log](openfda_rate_limit_status.json) | OpenFDA client, deduplication, specified contrasts, and live HTTP 429 status snapshot |
| [Sites](acvr2a_pdb_sasa_summary.csv) · [Atoms and rays](acvr2a_pdb_atom_sasa.csv) · [Contacts](acvr2a_pdb_pocket_residues.csv) | Biological assembly 1, 960- and 160-point SASA, triad means, and parent-vector geometry |
| [Compounds](acvr2a_compound_candidates.csv) | Canonical SMILES, descriptors, stereochemistry, and dimorphite-dl 2.1.0 pH 7.4 charge scenario |
| [Figure 1](figures/figure1_associations.png) · [Figure 2](figures/figure2_endothelium.png) · [Figure 3](figures/figure3_pockets.png) · [Figure 4](figures/figure4_chemistry.png) | Sequential publication figures rendered directly from the CSV tables |

Blank inference cells indicate an unestimable or zero-variance contrast. FDA report counts, when a later run writes them, describe submitted cases and do not estimate clinical incidence. Filter the atom table to `record=atom` before summing areas; rows marked `ray` are parent C–H geometry checks.

Jacob M. Bailey · Independent Researcher · ORCID 0009-0000-6433-5772
