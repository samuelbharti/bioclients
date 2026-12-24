# bioclients <img src="pkg-r/man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![CRAN status](https://www.r-pkg.org/badges/version/bioclients)](https://CRAN.R-project.org/package=bioclients)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/bioclients)](https://CRAN.R-project.org/package=bioclients)
[![r-universe](https://samuelbharti.r-universe.dev/badges/bioclients)](https://samuelbharti.r-universe.dev/bioclients)
[![R-CMD-check](https://github.com/samuelbharti/bioclients/actions/workflows/r.yml/badge.svg)](https://github.com/samuelbharti/bioclients/actions/workflows/r.yml)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21770870-1682D4)](https://doi.org/10.5281/zenodo.21770870)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/samuelbharti/bioclients/blob/main/LICENSE)
<!-- badges: end -->

bioclients looks up genes, variants and proteins from R. It calls gnomAD,
ClinVar, UniProt, Ensembl and 32 other databases in the same way, so you do not
have to write a client for each one.

Documentation is at <https://www.samuelbharti.com/bioclients/>.

## Installation

```r
install.packages("bioclients")
```

For the development version:

```r
pak::pak("samuelbharti/bioclients/pkg-r")
```

r-universe builds from `main` and serves prebuilt binaries, so it has fixes
before they reach CRAN:

```r
install.packages("bioclients", repos = "https://samuelbharti.r-universe.dev")
```

## Usage

```r
library(bioclients)

res <- mygene_gene("TP53")
res$status
#> [1] "ok"

biohttp::body_or_null(res)
#> # A tibble: 1 x 8
#>   symbol name              summary entrez ensembl_gene    uniprot hgnc  type_of_gene
#>   TP53   tumor protein p53 This g. 7157   ENSG00000141510 P04637  11998 protein-cod.
```

Every client returns an envelope and never raises an error, so you branch on
`res$status` and write no `tryCatch()` of your own. A source with nothing to
return answers `no_data`. Only `error`, `timeout` and `rate_limited` mean that
the source did not answer.

Ask about many genes at once and the answer comes back one row per input, in the
order you asked:

```r
res <- mygene_genes(c("TP53", "NOT_A_GENE", "BRAF"))
biohttp::body_or_null(res)
#> # A tibble: 3 x 8
#>   symbol     entrez ...
#>   TP53       7157
#>   NOT_A_GENE NA        <- kept as a row of NA
#>   BRAF       673
```

A miss keeps its row, because dropping it would shift every later row onto the
wrong gene.

## Articles

[Services by category](https://www.samuelbharti.com/bioclients/articles/services.html)
lists the 36 services grouped by the question they answer, with the identifier
each one takes. Worked examples, run against the live services:

- [Get started](https://www.samuelbharti.com/bioclients/articles/bioclients.html):
  the envelope, batch calls, identifiers and parsers.
- [Annotate a list of variants](https://www.samuelbharti.com/bioclients/articles/annotate-variants.html):
  Ensembl VEP, gnomAD and ClinVar in one table, one row per variant.
- [Profile a list of candidate genes](https://www.samuelbharti.com/bioclients/articles/gene-list.html):
  constraint, curated validity and disease association for each gene.
- [From a disease to a gene list](https://www.samuelbharti.com/bioclients/articles/disease-genes.html):
  what Open Targets, ClinGen and PanelApp each say about one disease.
- [Place a missense variant on the protein](https://www.samuelbharti.com/bioclients/articles/protein-context.html):
  domains, structures and other changes at one residue.
- [Large jobs](https://www.samuelbharti.com/bioclients/articles/large-jobs.html):
  failed requests, caching and rate limits.

## Motivation

Apps that annotate genes and variants tend to carry their own copy of each
client, and the copies drift over time. Before this package, three apps each had
a gnomAD client, and no two of them asked for the same fields. bioclients is the
one shared copy. Each service has one file, the request is kept separate from
the parser, and every service quirk that cost debugging time is written down
next to the code that handles it.

## Scope

bioclients fetches and parses, and stops there. Ranking, scoring, curation and
disease-to-gene assembly belong to the app that calls it. Retries, caching and
error handling belong to [`biohttp`](https://github.com/samuelbharti/biohttp)
underneath. There is no Shiny code here.

## Services

The tables group the services the same way as the reference index and the
Services by category article.

### Genes and identifiers

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| MyGene | `mygene_gene()` | `mygene_genes()` | `mygene_parse_hits()`, `mygene_parse_batch()` |

### Variants

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| Ensembl VEP | | `vep_variants()`, `vep_variants_all()` | `vep_parse_element()`, `vep_parse_colocated()`, `vep_parse_batch()` |
| Ensembl REST | `ensembl_vep_id()`, `ensembl_gene_model()` | | `ensembl_parse_vep()`, `ensembl_parse_gene_model()` |
| VariantValidator | `variantvalidator_normalize()` | | `variantvalidator_parse()` |
| ClinGen Allele Registry | | `clingen_alleles()` | `clingen_parse_allele()`, `clingen_parse_batch()` |
| MyVariant | | `myvariant_variants()` | `myvariant_parse_record()`, `myvariant_parse_batch()` |

### Population genetics

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| gnomAD constraint | `gnomad_constraint()` | `gnomad_constraints()` | `gnomad_parse_constraint()`, `gnomad_parse_constraints()` |
| gnomAD frequency | `gnomad_frequency()`, `gnomad_frequency_by_id()` | `gnomad_frequencies()` | `gnomad_parse_frequency()`, `gnomad_parse_variant()`, `gnomad_parse_variants()`, `gnomad_parse_populations()` |
| GWAS Catalog | `gwas_associations()` | | `gwas_parse_associations()` |

### Clinical genetics

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| ClinVar | `clinvar_classification()` | | `clinvar_parse_record()`, `clinvar_category()` |
| ClinGen gene validity | `clingen_validity_for()` | `clingen_gene_validity()` | `clingen_parse_validity()` |
| PanelApp | `panelapp_panel()`, `panelapp_panels()` | `panelapp_all_panels()` | `panelapp_parse_index()`, `panelapp_parse_panel()` |
| CIViC | `civic_gene()` | | `civic_parse_gene()` |

### Disease and phenotype

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| Open Targets | `opentargets_gene_diseases()`, `opentargets_disease_targets()`, `opentargets_resolve_disease()` | | `opentargets_parse_diseases()`, `opentargets_parse_targets()`, `opentargets_parse_matches()` |
| JensenLab DISEASES | `diseases_channel()`, `diseases_gene_associations()` | | `diseases_parse_channel()`, `diseases_merge_channels()` |
| HPO | `hpo_search()`, `hpo_term()`, `hpo_gene_annotation()` | | `hpo_parse_search()`, `hpo_parse_term()`, `hpo_parse_diseases()` |
| Monarch | `monarch_search()`, `monarch_associations()`, `monarch_gene_phenotypes()` | | `monarch_parse_search()`, `monarch_parse_associations()` |
| IMPC | `impc_mouse_ortholog()`, `impc_gene_phenotypes()` | | `impc_parse_ortholog()`, `impc_parse_phenotypes()` |

### Drugs and targets

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| Open Targets | `opentargets_drugs()`, `opentargets_pgx()` | | `opentargets_parse_drugs()`, `opentargets_parse_pgx()` |
| DGIdb | `dgidb_gene()` | `dgidb_genes()` | `dgidb_parse_genes()` |
| Pharos | `pharos_target()` | `pharos_targets()` | `pharos_parse_targets()` |

### Small molecules and metabolites

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| PubChem | | `pubchem_compounds()` | `pubchem_parse_properties()` |

### Clinical trials

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| ClinicalTrials.gov | `clinicaltrials_studies()` | | `clinicaltrials_parse_studies()` |

### Proteins and structure

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| UniProt | `uniprot_diseases()`, `uniprot_features()` | | `uniprot_parse_diseases()`, `uniprot_parse_features()` |
| InterPro | `interpro_entries()` | | `interpro_parse_entries()` |
| ProtVar | `protvar_function()`, `protvar_population()` | | `protvar_parse_function()`, `protvar_parse_population()` |
| AlphaFold | `alphafold_model()` | | `alphafold_parse_model()` |
| PDBe | `pdbe_structures()` | | `pdbe_parse_structures()` |
| Human Protein Atlas | `hpa_gene()` | | `hpa_parse_gene()` |

### Expression

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| GTEx | `gtex_median_expression()`, `gtex_gene_reference()` | | `gtex_parse_expression()`, `gtex_parse_reference()` |

### Function, pathways and networks

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| QuickGO | `quickgo_annotations()` | | `quickgo_parse_annotations()` |
| g:Profiler | `gprofiler_enrich()` | | `gprofiler_parse_enrich()` |
| Reactome | `reactome_pathways()` | | `reactome_parse_pathways()` |
| KEGG | `kegg_gene_pathways()`, `kegg_pathway_compounds()` | | `kegg_parse_pathways()`, `kegg_parse_compounds()` |
| STRING | `string_partners()`, `string_network()` | `string_map_ids()` | `string_parse_partners()`, `string_parse_network()` |
| OmniPath | `omnipath_interactions()` | | `omnipath_parse_interactions()`, `omnipath_parse_resources()` |

### Literature

| Service | Single call | Batch call | Parser |
| --- | --- | --- | --- |
| Europe PMC | `europepmc_search()`, `europepmc_count()` | | `europepmc_parse_results()`, `europepmc_parse_count()` |
| PubTator3 | `pubtator_gene_literature()` | | `pubtator_parse_results()`, `pubtator_parse_count()` |

Most lookups start with MyGene, because the other services are keyed on an
Entrez, Ensembl, UniProt or HGNC id and MyGene turns a symbol into those ids.
`NEWS.md` lists the service behaviour each client handles.

## Citation

The package is archived on Zenodo. Use the concept DOI, which always resolves to
the newest archived release:

> Bharti, S. (2026). *bioclients: Clients for Biological Database Web Services*.
> Zenodo. <https://doi.org/10.5281/zenodo.21770870>

`CITATION.cff` carries the same metadata and one identifier per archived
version, so `citation("bioclients")` in R and the "Cite this repository" button
on GitHub both work.

## Acknowledgements

Barret Schloerke and Carson Sievert advise this work as thesis advisors.
Posit Software, PBC funded early work on this package and holds copyright
together with the author.

## License

MIT. See `LICENSE`.
