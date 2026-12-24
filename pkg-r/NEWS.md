# bioclients 0.2.1

## All clients

* This version fixes results that were wrong or incomplete with no error. Each
  one was found by running real inputs against the live services. Where a
  result gains information, it is in a new column at the end of the table or
  in `detail`, and no column was renamed, removed or moved. In a batch table
  `status` stays the last column, after any new one. Some calls that returned
  a wrong answer now return `no_data` with the reason in `detail`.
* bioclients now needs biohttp 0.2.0 or later, the version on CRAN. It asked
  for 0.1.2. Installing or updating bioclients from CRAN brings the newer
  biohttp with it.

## ClinVar

* `clinvar_classification()` returns the record of the variant an SPDI names.
  The SPDI is searched in ClinVar's Canonical SPDI field, every record listed
  is read (up to 500), and the one kept is the record of that variant alone,
  so a haplotype or diplotype that holds the variant is skipped. It used the
  text search, which reads an SPDI as loose words, so
  `NC_000012.12:25245349:C:T` (KRAS G12D) returned G12A. When no record has
  the SPDI the result is `no_data`: `detail` gives the number of other records
  at the position and, for an insertion or a deletion, says that ClinVar
  matches the canonical SPDI.
* `clinvar_classification()` reads the titles of the records listed for an
  HGVS name, with the transcript version ignored. The record titled with the
  same change is returned: `NM_004333.6:c.1799T>A` returned BRAF L597Q, the
  first record listed, and now returns V600E. When every record is titled on
  that transcript with another change, the result is `no_data`, and `detail`
  names the records and the version ClinVar titles them with:
  `NM_001048174.2:c.452C>G` returned `c.536C>G`. When the titles are on
  another transcript, the first record is returned as before and `n_matches`
  says how many matched. The same holds for a record ClinVar titles in repeat
  notation, such as `c.1846AAG[2]`, which cannot be compared with a `del` or
  `dup` name.
* `clinvar_parse_record()` and `clinvar_classification()` give `NA` for
  `last_evaluated` when ClinVar has no date. It was "1/01/01 00:00", ClinVar's
  placeholder.
* `clinvar_classification()` looks an HGVS name up in ClinVar's Variant name
  field first, the names ClinVar keeps for a record. The whole list is read,
  up to 500 records, since the haplotypes and diplotypes that hold a variant
  are listed before its own record: `NM_000769.4:c.681G>A` (CYP2C19*2)
  returned the diplotype `CYP2C19*2/*2`. A name with bases written after `del`
  or `dup`, such as `NC_000013.11:g.32340301delT`, is also searched with the
  bases dropped. It searched the name as plain words, which lists any record
  that holds the two halves of the name: `NM_000152.5:c.-32-13T>G` listed 138
  records, and the one returned was `c.2432T>C`. When the field lists one
  record of a variant alone, that record is returned whatever its title, so
  `NM_000492.4:c.1520_1522delTCT` returns CFTR F508del, titled
  `c.1521_1523del`. A name the field does not hold, such as one on an older
  transcript version, is then searched as a quoted phrase in all fields, and a
  record is taken from that list only when its title has the same change:
  `NM_004333.4:c.1799T>A` now finds BRAF V600E where it was `no_data`. The
  plain words are searched last. When a name is found only in the text of
  other records, the result is `no_data` and `detail` names those records.
* `clinvar_classification()` returns an error when the ClinVar search or
  summary answers HTTP 200 with an error message in place of its result. It
  read that as an empty list.
* `clinvar_parse_record()` and `clinvar_classification()` give `NA` for
  `review_status` when the record has no germline classification. It was `""`.
* `clinvar_parse_record()` and `clinvar_classification()` gain
  `clinical_impact_review_status` and `oncogenicity_review_status`, the review
  status of the two somatic classifications, as the last columns. Each is `NA`
  when the record has no such classification.

## MyGene

* `mygene_gene()` matches a symbol against the official symbol, the aliases
  and the previous symbols, as `mygene_genes()` does. It used to search every
  field, so `"GBA"` returned LOC106627981, `"p53"` returned PURPL and
  `"insulin"` returned INS. Now `"GBA"` gives GBA1, `"p53"` gives TP53, and a
  word that is no symbol, alias or identifier is `no_data`. An Ensembl gene
  id, an Entrez id, a UniProt accession, a RefSeq id and an Ensembl transcript
  or protein id are each looked up on their own field. A version on an Ensembl
  or RefSeq id is dropped before the lookup, so `"NM_000546.5"`, a version
  RefSeq has replaced, gives TP53. `"ENST00000269305.9"` now resolves too; it
  was `no_data`.
* `mygene_gene()` and `mygene_genes()` no longer pick a gene for an alias that
  several genes share with the same score. `"PD1"` returned SPATA2, the first
  of three tied hits. The single call is now `no_data` and `detail` names
  PDCD1, SNCA and SPATA2. The batch row is `NA` with `status` `"no_data"`, and
  the new column `candidate_symbols` holds `"PDCD1; SNCA; SPATA2"`.
  `mygene_pick_hit()` returns `NULL` for such a tie.
* `mygene_genes()` accepts a taxonomy id given as a number, such as `species =
  9606`. MyGene answered it with HTTP 400.
* `mygene_gene()` returns an error when MyGene answers a symbol lookup with a
  body that is not a list of hits.
* `mygene_gene()` and `mygene_genes()` gain the column `n_uniprot`, the number
  of Swiss-Prot accessions MyGene lists for the gene. `uniprot` is still the
  first of them, and the order carries no meaning. GNAS has four.

## MyVariant

* `myvariant_id()` writes a delins or a change of several bases as
  `g.<start>_<end>delins<alt>`, the id MyVariant files the ClinVar record
  under. BRAF V600K is `chr7:g.140753336_140753337delinsTT`. It was written
  `chr7:g.140753336AC>TT`, which MyVariant does not have. A change with no
  anchor base, such as `TTT` to `A`, was written as a deletion and is now a
  delins.
* `myvariant_variants()` reads the ClinVar data of a duplication. MyVariant
  files it under `g.<pos>_<pos+1>dup`, so each insertion id goes out with that
  id, and the dup record is used when its alleles spell the same insertion.
  BRCA1 c.5266dup (`chr17:g.43057062_43057063insG`) had `clinvar_sig` `NA`.
* `clinvar_sig` lists the distinct classifications of all the variant's RCV
  records, most frequent first, joined with `"; "`. It was the first RCV, so
  CFTR F508del read "risk factor" where 14 of 18 RCVs say "Pathogenic". A
  variant with one RCV reads as before. A variant with several now holds a
  joined list, so a test for equality with one value needs `grepl()` or a
  split. `clinvar_classification()` gives ClinVar's own aggregate.
* `myvariant_id()` returns `NA` for an allele that is not a run of bases, such
  as the VCF alleles `*` and `<DEL>`.
* `gene` is the gene name on the most transcripts. It was the first listed,
  which can be a readthrough gene such as PMF1-BGLAP for PMF1.
* The help of `myvariant_parse_record()` says that `revel`, `cadd`, `clinpred`
  and `alphamissense` are dbNSFP rank scores.

## ClinGen Allele Registry

* `clingen_alleles()` reports `chrom`, `pos`, `ref` and `alt` as gnomAD writes
  them, left-aligned and with the base before an insertion or a deletion. It
  reported ClinGen's own coordinates, which put an indel at the right end of a
  repeat: `NM_000492.4:c.1521_1523del` was `7`, `117559591`, `CTT`, `""` and
  is now `7`, `117559590`, `ATCT`, `A`. An allele with no gnomAD record keeps
  ClinGen's coordinates.
* `clingen_alleles()` builds `myvariant_hg38` from the gnomAD locus of the
  allele with `myvariant_id()`, which is the id MyVariant keeps its gnomAD and
  ClinVar data under. It returned the first id ClinGen lists, which for an
  indel in a repeat has no ClinVar data: `NM_000314.8:c.800del` gave
  `chr10:g.87958018del` and now gives `chr10:g.87958013del`. An allele with no
  gnomAD record gets the listed id with the lowest start position. A new
  `myvariant_hg38_all` column holds every id ClinGen lists, joined with `;`,
  and the built id after them when ClinGen does not list it.

## VariantValidator

* `variantvalidator_normalize()` returns `chrom`, `pos`, `ref` and `alt` on
  the build asked for, and a new `assembly` column names that build. With
  `build = "GRCh37"` it returned the GRCh38 position.
* `variantvalidator_normalize()` takes a genomic description such as
  `NC_000017.11:g.7676154G>C`. It asks VariantValidator for the MANE Select
  transcript and returns one row per gene at the position. It returned
  `no_data`, because VariantValidator answers HTTP 404 when all transcripts
  are asked for a genomic description. A variant that only a MANE Plus
  Clinical transcript covers comes back with its gene, no protein change and a
  warning.
* `variantvalidator_parse()` returns one row per record. It returned the first
  record only.

## ProtVar

* `protvar_position()` reads the residue from the protein change and ignores
  an accession in front of it. `"ENSP00000269305.4:p.Arg175His"` gave 269305
  and now gives 175. A description that is not a protein change, such as
  `"NM_000546.6:c.524G>A"`, returns `NA`. It returned 546.
* `protvar_function()` and `protvar_population()` return `no_data` for an
  isoform accession such as `"P04637-2"`, and `detail` names the canonical
  accession. ProtVar has no data for an isoform, and `protvar_population()`
  reported it as a residue with no known variant.
* `protvar_function()` returns `no_data` for a position past the end of the
  protein, and `detail` gives the length. It returned the function text for
  any position. A position below 1 is `no_data` in both ProtVar functions.

## VEP

* `vep_pick_transcript()` picks the MANE Select transcript with the most
  severe consequence when a variant falls in the MANE Select transcripts of
  two genes (#56). It took the first one VEP listed, and VEP lists
  transcripts by id, so the pick was often a neighboring gene's
  `downstream_gene_variant`. `vep_parse_element()`, `vep_parse_batch()`,
  `vep_variants()` and `vep_variants_all()` then reported the wrong gene and a
  milder consequence. The order is the one in the Ensembl consequence table,
  and a tie keeps the first transcript listed.
* `vep_variants()` and `vep_variants_all()` report a MANE Plus Clinical
  transcript when the variant lies outside the coding sequence of the MANE
  Select transcript and the MANE Plus Clinical consequence is more severe, and
  the row has a new `mane_plus_clinical` column. 9-21994300-A-T, in exon 1
  beta of CDKN2A, was `upstream_gene_variant` of CDKN2B-AS1 and is now CDKN2A
  `missense_variant`; a KRAS exon 4A variant was `intron_variant` and is now
  `stop_gained`; SCN5A 3-38579495-G-A was `splice_region_variant` and is now
  `stop_gained`. A variant that is coding on MANE Select stays there.
* `vep_region()` sends the mitochondrion as `MT` when it is written `M` or
  `chrM`. VEP answered `intergenic_variant` for `chrM` before. The `key`
  column keeps the caller's form.
* `vep_variants()` and `vep_variants_all()` take `assembly`: `"GRCh38"` (the
  default) or `"GRCh37"`, also as `"hg38"` and `"hg19"`, in any case. A GRCh37
  position was always read as GRCh38 before. On GRCh37 the row reports the
  canonical transcript among those with the most severe consequence, and a
  variant written `chrM` or `M` is not sent, because the `chrM` of UCSC hg19
  is another mitochondrial sequence than Ensembl's `MT`.
* `vep_variants()` and `vep_variants_all()` say in `detail` how many variants
  VEP gave no result for, including an allele of `*`, and `vep_variants_all()`
  gives those rows the status `"no_data"` and also counts the rows of a failed
  chunk in `detail`. They were rows of `NA` with status `"ok"` and no `detail`
  before.
* `vep_parse_element()` fills `revel` from another transcript of the same gene
  with the same amino acid change when the reported transcript has no score
  (BRAF V600E was `NA`), and turns the `"?"` consequence of an unreadable
  allele into `NA`.

## Ensembl

* `ensembl_vep_id()` returns `allele_string`, and its `consequences` table has
  a `variant_allele` column, so each row says which allele of the rsID it is
  for. When an rsID sits at several locations, the record on a reference
  chromosome is used and not the first one. A `most_severe` of `"?"` is now
  `NA`.
* `ensembl_gene_model()` drops the version from a gene id
  (`ENSG00000157764.14` was an error) and answers a transcript id with
  `no_data` and the reason, without a request.

## gnomAD

* `gnomad_frequencies()` and `gnomad_frequency_by_id()` return `no_data` with
  a reason for a mitochondrial id, which gnomAD keeps in a separate table. It
  was a row of `NA` with status `"ok"` before.
* `gnomad_parse_populations()` keeps the `oth` group that the `gnomad_r2`
  datasets, `gnomad_r3` and `exac` send, labelled "Other". It was dropped
  before.
* `gnomad_frequency_by_id()` trims spaces from its id, and
  `gnomad_constraints()` sends a repeated symbol once.
* `gnomad_constraints()` and `gnomad_frequencies()` give a row the status
  `"error"` when gnomAD answers its request with an error message other than
  "Gene not found" or "Variant not found", and `detail` says how many rows
  that is and quotes the first message. Such a row had status `"ok"` before,
  so it read as a gene or variant gnomAD has no record of. gnomAD does not say
  which entry a message belongs to, so every entry without data in that
  request is marked. When everything that was sent ends that way, the result
  is an error envelope.
* `gnomad_frequencies()` and `gnomad_frequency_by_id()` do not send an id on a
  chromosome other than 1 to 22, X or Y, such as `99-100-A-T`. It is
  `no_data`. gnomAD answers "Invalid variant ID" for it, which
  `gnomad_frequencies()` returned as a row of `NA` with status `"ok"` and
  `gnomad_frequency_by_id()` as an error.

## PanelApp

* `panelapp_panel()` and `panelapp_parse_panel()` return the STR and region
  entries of a panel after its genes, with the new columns `entity_type` and
  `entity_name`. Only gene entries were read before, so on panel 263 C9orf72
  and AR looked red and NOP56 was missing, while their STR entries are green.
  A filter on `level` alone now also keeps STR and region rows, and a gene can
  appear once as a gene and once as an STR: add `entity_type == "gene"` to
  keep gene rows only.
* `panelapp_panel()` gains `panel_id` and `panel_name`, which name the child
  panel of each row of a super panel such as 486. They are `NA` on other
  panels.
* `panelapp_panel()` gives `level` `"grey"` for a confidence of 0, which
  PanelApp shows as "No list". It was `NA`.

## JensenLab DISEASES

* `diseases_channel()` and `diseases_gene_associations()` set `detail` when
  DISEASES has more rows than `limit`. The list was cut at 300 rows with no
  sign before.
* `diseases_channel()` returns one row per gene. The Knowledge channel sends a
  row per source, so a gene could appear several times. The highest score is
  kept, and the new column `sources` names the sources.
* `diseases_channel()` and `diseases_gene_associations()` trim the id and
  write its prefix in upper case, so `"doid:162"` works. It was `no_data`.
  More than one id is now a clear argument error.

## IMPC

* `impc_mouse_ortholog()` returns every mouse ortholog of a human gene, one
  row each. It returned the first one only, so a gene such as CES1, with eight
  orthologs, showed one.
* `impc_gene_phenotypes()` returns the significant phenotypes of all the mouse
  orthologs of a gene from one query, and the `phenotypes` table has new `mgi`
  and `marker_symbol` columns, at the end, that name the mouse gene of each
  row. It asked for the first ortholog only, so CES1 was `no_data` while four
  of its orthologs have phenotypes. For a gene with several orthologs, `mgi`,
  `marker_symbol` and `source_url` in `data` have one value per ortholog.
* `impc_parse_phenotypes()` lists every zygosity and allele a term was seen
  with in `zygosity`, `allele` and `allele_symbol`, joined with `"; "`. It
  kept the values of the first document only.

## Monarch

* `monarch_parse_associations()` has a new last column, `negated`, `TRUE` for
  an association that says a thing is absent, such as a phenotype excluded in
  a disease. The field was dropped, so an excluded phenotype read as one the
  disease has. `monarch_associations()` and `monarch_gene_phenotypes()` return
  the column.
* `monarch_associations()` says in `detail` how many associations were read
  and how many Monarch holds when it holds more than `limit`, and a new
  `max_pages` argument reads further pages. The default, `max_pages = 1`,
  returns the first `limit` rows as before. A result that stopped at 200 rows
  gave no sign that more existed. A `limit` outside 1 to 500, Monarch's page
  maximum, is now an error.

## Open Targets

* `opentargets_gene_diseases()`, `opentargets_drugs()` and `opentargets_pgx()`
  accept a lower-case Ensembl gene id. It was `no_data`.
* `opentargets_gene_diseases()`, `opentargets_disease_targets()`,
  `opentargets_drugs()` and `opentargets_pgx()` say in `detail` that an id is
  not known to Open Targets when it answers with no target or disease. An
  unknown or obsolete id read the same as a known one with no rows.
* `opentargets_gene_diseases()` and `opentargets_disease_targets()` give the
  rows read and the number Open Targets holds in `detail` when it holds more
  than `size`, and refuse a `size` outside 1 to 3000, the most Open Targets
  sends in one answer. The count was dropped, and a larger `size` came back as
  a query error.
* `opentargets_disease_targets()` and `opentargets_resolve_disease()` accept
  an Orphanet id written with the `ORPHA` prefix, such as `ORPHA:68336`, and
  send it as `Orphanet_68336`, the form Open Targets holds. It was sent as
  `ORPHA_68336`, which Open Targets does not know, so the result was
  `no_data`.

## HPO

* `hpo_search()` gives the terms read and the number matched in `detail` when
  more matched, and sends a `limit` above 100 as 100, the most HPO sends for
  one search. The total was dropped, and a larger `limit` returned 100 terms
  with no sign that more matched. A `limit` below 1 is now an error.

## Reactome

* `reactome_pathways()` returns pathways for a gene symbol again. Reactome
  removed its HGNC cross-references, so every gene came back as `no_data`. The
  symbol is now looked up through Reactome's GeneCards cross-reference, which
  holds the approved symbol.
* `reactome_pathways()` sends the symbol as written and no longer upper-cases
  it, so `"C2orf49"` is found. A symbol that finds nothing is asked once more
  in its approved form, so `"nf1"`, `"C2ORF49"` and `"c2orf49"` are found too.
* `reactome_pathways()` also accepts a UniProt accession, an Ensembl gene id
  or an Entrez gene id in `symbol`. A version or an isoform suffix is dropped.
  Some gene symbols have the shape of an accession, such as `"P2RY12"`, so an
  input of that shape is first looked up among the UniProt entries Reactome
  holds, at the cost of one more request. An entry Reactome holds is read as
  an accession, and anything else is asked as a gene symbol.

## AlphaFold

* `alphafold_model()` returns the model built for the accession asked for. For
  a protein with models for some isoforms and none for the canonical sequence,
  such as NF1 (`"P21359"`), it returned the first isoform's model under the
  canonical accession. That is now `no_data`, and `detail` names the isoforms
  that have a model. An isoform accession such as `"P21359-5"` returns that
  isoform's model.
* `alphafold_model()` and `alphafold_parse_model()` gain two columns:
  `uniprot_accession`, the accession of the model, and `sequence_length`, its
  number of residues.

## GTEx and HPA

* `gtex_median_expression()` no longer takes the first gene id when GTEx lists
  several for one symbol. It asks them one at a time, protein-coding genes
  first, and uses the first id with a median above zero. `"ELFN2"` returned
  the overlapping non-coding gene and `"MATR3"` was `no_data`. At most 5 ids
  are asked, an `_PAR_Y` id is not asked when its base id is listed, and
  `detail` names the id used and the ids not used.
* `gtex_gene_reference()` says in `detail` how many gene ids GTEx lists when a
  name has more than one page holds, as for `"Y_RNA"` with 756. The first page
  is returned.
* `gtex_gene_reference()` and `gtex_median_expression()` accept a versioned
  Ensembl gene id such as `"ENSG00000141510.17"`. It was `no_data` before.
* `gtex_gene_reference()` says in `detail` that GTEx v8 uses the 2017 gene
  names of GENCODE v26 when a symbol is not found, as for `"SEPTIN9"`.
* `hpa_gene()` accepts a versioned Ensembl gene id such as
  `"ENSG00000141510.17"`. It was `no_data` before.

## QuickGO

* `quickgo_annotations()` and `quickgo_parse_annotations()` have two new
  columns, `qualifier` and `negated`. A term QuickGO annotates only with a NOT
  qualifier, which says the gene product does not have the function, has
  `negated = TRUE`. It was listed like a positive annotation (O00182 has six
  such terms).
* `quickgo_annotations()` lists every distinct evidence code and reference of
  a term in `evidence` and `reference`, joined with `"; "`, experimental codes
  first. It kept the first line QuickGO sent, so a term with an experimental
  line could show `IBA` or `IEA`. A term with several lines now holds a joined
  list such as `"IDA; IBA"`, so code that tests `evidence` for equality with
  one code needs `grepl()`.

## Pharos

* `pharos_targets()` and `pharos_target()` report the highest development
  level over all targets of a symbol, and the new `n_targets` column gives the
  count. They took the first target Pharos listed, so HLA-A, which names 21
  targets, read `Tdark` where one target is `Tclin`.

## STRING

* `string_partners()` and `string_parse_partners()` have a new last column,
  `matched`, with STRING's own name for the protein the partners belong to.
  STRING answers a name it does not hold with its closest match, which is
  often an older or newer symbol of the same gene (`GBA1` gives GBA) and can
  be another gene (`TERC` gives the partners of GAR1). When `matched` differs
  from the input, `detail` now says which protein the rows belong to. A STRING
  id, an Ensembl id or a UniProt accession is resolved as before, with no
  note. A gene name shaped like a UniProt accession, such as `B3GNT1`, is read
  as one, and a name of the form `C6orf8` is always read as a name.
* `string_partners()` and `string_network()` have a new argument, `strict`.
  With `strict = TRUE`, `string_partners()` returns `no_data` for a name
  STRING matched to a protein with another name, and `string_network()` leaves
  such an input out of `queried` and drops the edges of its protein unless
  that protein was itself queried. `detail` names the input and the protein.
  The default, `FALSE`, keeps the results of 0.2.0. `strict` is for gene
  symbols: a RefSeq id, an Entrez id or a locus name of another species is
  treated as a name STRING does not hold.
* `string_network()` names in `detail` every input STRING matched to a protein
  with another name, as in `TERC (GAR1)`, and every input it has no match for.
  With `reconcile = TRUE` the identifier map is now read also when there are
  no edges, since that is where an unknown symbol reads as a gene with no
  partners. A STRING name that is itself one of the inputs is never renamed to
  another input: for `GAR1`, `TERC` and `DKC1` the edges of GAR1 stay GAR1,
  where they were labelled TERC. The identifier map is asked at most three
  times, and an input it gave no answer for, or whose request failed, is named
  in `detail` as not checked.

## DGIdb

* `dgidb_genes()` and `dgidb_gene()` find genes DGIdb names with a lower-case
  letter, such as C9orf72. They were rows of `NA`, as if DGIdb did not have
  the gene. Symbols the list query misses are looked up by name, 500 to a
  request, and one more request reads the interactions of the genes found.

## UniProt

* `uniprot_features()` returns `no_data` for an isoform accession the Proteins
  API has no features for, and `detail` names the canonical accession. It
  returned `ok` with zero rows.
* `uniprot_diseases()` returns `no_data` with a reason for an isoform
  accession (it names the entry to ask for) and for an inactive entry (it
  gives UniProt's reason and the accessions that replaced it). Both said
  "UniProt curates no disease involvement".
* `uniprot_diseases()` and `uniprot_parse_diseases()` read `causal` from the
  first sentence of the disease note. A "caused by" later in the note set it
  to `TRUE` on 7 of 7,336 human disease rows, such as asthma for Q6P3S1.

## GWAS Catalog

* `gwas_associations()` no longer fails when associations with equal p-values
  sit at a page edge. A read of every association now asks for the pages in
  the Catalog's own order and sorts the rows by `neg_log10_p`, so it holds
  each association once. In such a read, rows with equal p-values come in the
  Catalog's own order, newest association first, and a read of N pages, when N
  is more than 1, makes N + 1 requests. A read that `max_pages` stops keeps
  one copy of a repeated association and says in `detail` how many tied
  associations may be missing. Before, `gwas_associations(rsid = "rs7412")`
  returned an error on every call, with advice to reset the cache that did not
  help.
* The help of `gwas_parse_associations()` says that `location` and
  `mapped_genes` are not in the order of `rsid` on a row with several SNPs.
* `gwas_associations()` no longer returns an error for a repeated association
  when the Catalog sends no page count and no total. The repeat is kept once,
  and `detail` says how many came back twice and that associations with a tied
  p-value at a page edge may be missing. The Catalog sends both today, so this
  only affects the fallback read.

## PubTator3

* `pubtator_gene_literature()` looks a symbol up in PubTator's entity list and
  searches the id of the gene with that name, so `HLA-B` and `NKX2-1` return
  their counts. Before, they returned 0 with status `ok`. A symbol PubTator
  has no gene for, such as an alias or `MT-CO1`, is now `no_data` with a
  `detail` that points to the Entrez id.
* `pubtator_entity()` and `pubtator_gene_literature()` write a numeric Entrez
  id in full, so `100000` is `@GENE_100000`. Before, it fell back to the
  symbol. A value that is no id, such as `0`, `-1` or `7157.5`, is ignored and
  the symbol is used. The help says that a symbol count covers every species
  and an Entrez count covers one gene, and that a symbol call sends two
  requests, so a long loop should pass `throttle` or use Entrez ids.
* `pubtator_gene_literature()` now says in `detail` when PubTator lists the
  symbol first as a synonym of another gene, and names that gene and its id.
  The count and the entity do not change. This marks a symbol PubTator files
  under an older name, such as `GBA1`, whose articles sit under `@GENE_GBA`,
  and the help now says a count by symbol can be too low there and that the
  Entrez id is the sure route.

## Europe PMC

* `europepmc_search()` gains `sort = c("relevance", "date")`. The default
  keeps Europe PMC's relevance order, as before. `"date"` orders by print
  publication date, newest first, and that date can be ahead of today. The
  help said rows came newest first, which was not so, and now states the
  order.
* `europepmc_search()` checks `limit`, which has to be a whole number from 1
  to 1000, given as a number or as text that reads as one. Before, a `limit`
  of 0 or above 1000 returned `ok` with two rows of `NA`.
* `europepmc_search()` and `europepmc_count()` return an error when Europe PMC
  sends an error message in the body.
* `europepmc_parse_results()` returns `title` as plain text. HTML entities are
  decoded (numeric ones, the quotes and dashes, `&nbsp;`, `&hellip;`, `&deg;`,
  `&plusmn;`, `&times;`, `&micro;` and the Greek letters), inline tags such as
  `<i>` and `<sub>` are removed, and a power of ten is written with a caret,
  so `10<sup>7</sup>` reads `10^7`. A named body with no result list returns
  `NULL`. Before, such a body gave one row of `NA` for each field.

## OmniPath

* `omnipath_interactions()` gains `complexes = FALSE`. With `TRUE` it also
  returns the directed edges of the complexes that hold a gene, with the
  licence filter applied, and `within = TRUE` keeps a complex when every
  member is in the set. OmniPath finds complexes by UniProt accession, so a
  subunit that only acts inside a complex has to be given as its accession.
  `detail` names any symbol whose complexes were left out. The help states
  that these edges are left out by default.

# bioclients 0.2.0

## New services

* GWAS Catalog: `gwas_associations()` returns the published trait
  associations the NHGRI-EBI GWAS Catalog holds for an rsID or a gene symbol,
  one row per association with the trait and its ontology id, the p-value,
  the odds ratio or beta, the risk allele, and the study accession and PubMed
  id. It uses the v2 API, since v1 now answers HTTP 410. Pages are read
  strongest first up to `max_pages`, and `detail` says when the cap stopped
  the read. Calls keep to the Catalog's limits of 15 requests a second and
  100 a minute.
* PubChem: `pubchem_compounds()` takes compound names or PubChem CIDs and
  returns one row per input with the CID, title, formula, molecular weight,
  SMILES, InChIKey and IUPAC name. Names go one per request and CIDs up to 200
  per request, paced at PubChem's limit of 5 requests a second. A name that
  matches several compounds keeps the first CID PubChem lists, and
  `n_matches` says how many there were.
* ClinicalTrials.gov: `clinicaltrials_studies()` searches the API v2 for the
  studies of a condition, an intervention such as a drug, or other terms, and
  returns one row per study with its NCT id, title, status, type, phases,
  conditions, interventions, start date and whether results are posted. Pages
  are read up to `max_pages`, and `detail` says when the cap stopped the read.
* InterPro: `interpro_entries()` returns the families, domains, homologous
  superfamilies, repeats and sites InterPro matches on a UniProt accession,
  one row per entry, with the member-database signatures behind it and where
  it sits on the sequence. The request goes over HTTP/1.1, because InterPro
  answers an unknown accession with a reply that HTTP/2 rejects.
* g:Profiler: `gprofiler_enrich()` sends a gene list to g:GOSt and returns the
  over-represented GO terms, pathways and other term sets, with the corrected
  p-value, the overlap, a link to each term and the g:Profiler data version.
  An input g:Profiler cannot map, or that matches several genes, is left out
  of its test without an error, so `detail` names it and the `inputs`
  attribute lists what happened to every input.
* KEGG: `kegg_gene_pathways()` returns the pathways a human gene is in, from
  its Entrez id, and `kegg_pathway_compounds()` returns the compounds in a
  pathway map. KEGG makes its API available only for academic use by academic
  users, and both help pages say so. Calls keep to KEGG's limit of 3 a second.
* OmniPath: `omnipath_interactions()` returns the directed, signed
  interactions that touch a set of genes, with the resources and PubMed ids
  behind each edge, and `within = TRUE` keeps only the edges inside the set.
  The server ignores its `license` parameter, so the client keeps only the
  evidence from resources whose licence allows the use asked for, commercial
  by default. An edge that loses evidence gets its direction and sign worked
  out again from what is left, and is dropped when no allowed resource gives
  it a direction. Its consensus columns are `NA`, which at the commercial
  level is the case on many rows.

## All clients

* A client that takes one value stops with a message that names the argument
  when it is given several, before any request. It used to fail with "the
  condition has length > 1", or send a malformed request.
* Every batch call now has a `status` column: `mygene_genes()`,
  `myvariant_variants()`, `gnomad_constraints()` and `gnomad_frequencies()`
  join `vep_variants_all()`. It is `"ok"` for a row whose request was answered,
  the failing envelope's status for a row whose request failed, and
  `"no_data"` for a blank input, which is never sent. It is what tells a failed
  request from an input the service does not know, since both are rows of `NA`.

## Documentation

* The site has articles: Get started, Services by category, and worked
  examples that annotate a list of variants, profile a list of candidate
  genes, go from a disease to a gene list, place a missense variant on the
  protein, and run large jobs. Each is knitted ahead of time against the live
  services by `vignettes/articles/precompute.R`.
* The reference index groups the services by category: genes and identifiers,
  variants, population genetics, clinical genetics, disease and phenotype,
  drugs and targets, small molecules and metabolites, clinical trials,
  proteins and structure, expression, function and pathways, and literature.

## ClinVar

* `clinvar_classification()` gains `allele`, the protein change you mean, such
  as `"V600E"` or `"p.Val600Glu"` (#40). ClinVar's search often matches several
  records, and the first is not always the variant you asked for: `rs113488022`
  lists BRAF V600G before V600E, the HGVS name of V600E lists BRAF I208V first,
  and `rs121913343` lists TP53 R273G before R273C. With `allele`, the record
  that has that protein change is returned, or `no_data` when none has it.
* The result has a new column, `n_matches`: how many records fit the request.
  A value above 1 means the row may be for a different variant from the one
  you meant. Without `allele` the first record is still returned, so existing
  code keeps working.
* The help page now names the terms that match one record, an SPDI or a VCV
  accession, and no longer suggests an rsID as the best term.
* `allele` takes a full HGVS frameshift such as `p.Gln1756ProfsTer74`, and an
  in-frame deletion or duplication such as `p.Phe508del`. ClinVar leaves
  `protein_change` empty for an in-frame deletion, so the protein change in
  the record's title is read too. `rs113993960` with `allele = "p.Phe508del"`
  gave `no_data` before and now returns CFTR F508del, VCV000007105.
* `clinvar_parse_record()` adds `clinical_impact` and `oncogenicity`, the
  somatic classifications. A classification a record does not have is `NA`,
  not `""`, so a somatic-only record has `significance` `NA`.
* `clinvar_category()` takes a vector and returns `NA` for a missing
  significance. It returned `"Other"`.

## MyGene

* `mygene_gene()` and `mygene_genes()` now return an Ensembl id for genes that
  MyGene maps to more than one id, such as PTEN and MUC16. Before this,
  `ensembl_gene` was `NA` for all of them (#39). The extra ids sit on assembly
  patches or alternate haplotypes, and the one on a reference chromosome is
  kept. Taking the first id would not work: for HLA-A it is on an alternate
  haplotype. A gene whose ids all sit off the reference chromosomes, such as
  HLA-DRB3, gets `NA`. Lookups that start from `ensembl_gene`, such as
  `opentargets_gene_diseases()` and `hpa_gene()`, now work for these genes.
* `mygene_gene()` and `mygene_genes()` accept versioned Ensembl ids such as
  `ENSG00000141510.17`. MyGene indexes the bare id and found nothing for the
  versioned one.

## MyVariant

* `myvariant_variants()` splits a list longer than 1000 ids into requests of
  `chunk_size`, a new argument, where it used to stop with an error. An `NA` or
  blank id keeps its row, so row `i` always answers `ids[i]`.
* `myvariant_id()` takes vectors and returns one id per variant, `NA` for a
  variant with a missing part. It writes a 1-base deletion as `g.<n>del`, the
  form MyVariant indexes. The range form it wrote before found nothing.

## ClinGen Allele Registry

* `clingen_alleles()` reports `pos` as the 1-based VCF position. It reported
  ClinGen's 0-based start, one base too low for an SNV. An insertion or a
  deletion keeps the same value, which is the VCF anchor position.
* `clingen_alleles()` keeps one row per input, with a new `hgvs` column, and an
  `NA` or blank input gets an unresolved row. When ClinGen returns a different
  number of records than it was sent, the result is an `error` envelope, not a
  shifted table.
* An allele nobody has registered has `caid` `NA`, and `reason` says it is not
  registered. ClinGen sends it with the blank-node id `"_:CA"`, which was
  reported as the id.

## VariantValidator

* A variant VariantValidator rejects, for example for a reference mismatch, has
  `resolved = FALSE` and no normalised form. It was reported as resolved.
* The HGVS string is percent-encoded in the request path, so a `?` or a bracket
  reaches VariantValidator intact.

## UniProt and other accession clients

* `uniprot_parse_diseases()` no longer marks a disease as causal when UniProt
  says it "may be caused by" variants in the gene.
* An accession keeps its isoform suffix (`P04637-2`) and loses a trailing
  version (`P15056.255`, as VEP writes it). An accession with other stray
  characters gives `no_data`. It used to be joined into a different accession,
  `P046372` for `P04637-2`. This applies to UniProt, AlphaFold, PDBe, ProtVar
  and QuickGO.

## Open Targets

* Disease ids are matched in any case, such as `mondo:0018975`, and the gene
  lookups accept versioned Ensembl ids.

## Monarch

* A response with `items: null` is `no_data`, not rows of `NA`.

## Pharos

* `pharos_targets()` no longer returns `NA` for every symbol after the tenth.
  Pharos sends 10 targets unless asked for more, and one symbol can name more
  than one target, so the request asks for twice as many targets as symbols
  and asks again for all of them when Pharos reports more.

## QuickGO

* `quickgo_annotations()` reads every page, up to `max_pages`, a new argument
  that defaults to 10. It read only the first page. `limit` is now the number
  of annotation lines per page, from 1 to 200, and `detail` says when
  `max_pages` stopped the paging.
* Each term's `source_url` points at its own term.

## Reactome

* Each pathway's `source_url` points at its own pathway.

## IMPC and CIViC

* The gene symbol is sent in the case it was given, so an orf gene such as
  `C9orf72` is found. The client upper-cased it, and `C9ORF72` matches nothing.

## PubTator3

* `year` is the four-digit year. It held the full ISO date.

## gnomAD

* `gnomad_constraints()` no longer blanks a whole chunk when one symbol in it
  is unknown. gnomAD answers an unknown gene with "Gene not found" next to the
  data for the other genes, and that message used to fail the chunk, so one
  typo turned up to 19 other genes into `NA`. `gnomad_frequencies()` keeps the
  answered rows of a chunk in the same way.
* `gnomad_constraints()` and `gnomad_frequencies()` return the failing envelope
  when every request fails, so an outage no longer reads as `ok` with a table
  of `NA`. Both gain a `status` column for each row, and both refuse a
  `chunk_size` above 25, gnomAD's query cost cap.
* `gnomad_frequencies()` trims spaces from each id and sends only ids of the
  form `chrom-pos-ref-alt`. Any other id gets a row of `NA` with status
  `no_data`.
* `gnomad_constraint()` and `gnomad_frequency()` return `no_data` that names
  the gene or rsID when gnomAD has no record of it. They returned `error`
  before.
* The `exac` dataset is treated as GRCh37.

## Ensembl VEP

* `clin_sig` is `NA` for an allele that `clin_sig_allele` does not list. It
  used to fall back to the union over all alleles at the site, which gave the
  allele the significance of another allele.
* `vep_variants()` and `vep_variants_all()` stop with an error when `chrom`,
  `pos`, `ref` and `alt` differ in length. They used to recycle the shorter
  vectors into variants nobody asked for.

## PDBe and PanelApp

* `pdbe_structures()` gives each structure its own `source_url`. The link was
  taken from another row whenever a repeated or blank record was dropped, and
  for TP53 320 of 321 links pointed at the wrong structure.
* `panelapp_panels()` and `panelapp_all_panels()` have the same fix for
  `source_url` when a panel without an id is dropped.

# bioclients 0.1.1

## Ensembl VEP

* Results are matched back on the echoed `input` line and on `vcf_string`
  instead of on a key rebuilt from the reported coordinates. VEP left-trims
  and renumbers indels, so the rebuilt key matched only SNVs and every indel
  came back as an empty row.
* `vep_variants()` takes an `options` list of request flags, defaulting to
  `vep_default_options()`. `dbNSFP` is refused.
* `vep_parse_element()` adds `transcript`, `gene_id`, `biotype`, `hgvsc`,
  `hgvsp`, `canonical`, `codons`, `amino_acids`, `cadd_phred`, `cadd_raw`,
  `revel`, the four `spliceai_ds_*` scores, `spliceai_max` and `lof`.
* New `vep_parse_colocated()` reads the dbSNP record beside a variant: `rsid`,
  gnomAD genome and exome frequencies with their per-population maximum, and
  the clinical significance of the allele asked. `vep_parse_batch()` carries
  these columns.
* New `vep_variants_all()` takes any number of variants, chunks them at the
  200 VEP accepts per POST and dispatches the chunks through
  `biohttp::post_json_many()`. One row per input in input order; a failed
  chunk becomes rows of `NA` carrying the envelope status in `status`.
* `vep_variants_all()` puts the input in genome order and sends a repeated
  variant once, before chunking, instead of once per occurrence. A
  duplicate now always carries the same answer at every position it was
  asked at, which was not guaranteed before when duplicates could land in
  different chunks and see different transient failures. `chunk_size` and
  the promised row count and order are unchanged. It also
  applies a default `throttle` (one request per second) so an unpaced burst
  does not trip Ensembl's rate limiter; pass `throttle = NULL` to disable
  it.

## gnomAD

* New `gnomad_frequency_by_id()` looks a variant up by `chrom-pos-ref-alt`,
  which names one allele where an rsID names a site, and `gnomad_frequencies()`
  does the same for many ids, alias-batched and chunked like
  `gnomad_constraints()`. `gnomad_variant_id()` builds the id. The flat row
  from `gnomad_parse_variant()` carries exome and genome `af`, `ac`, `an` and
  `nhomalt`, a derived `grpmax`, `faf95` and `filters`.
* The 25-alias cost cap was re-verified against the live API for the variant
  query. The cost is one per alias whatever the selection set.

## ClinVar

* `clinvar_classification()` throttles by default at the documented
  E-utilities rate, 3 requests a second or 10 when `NCBI_API_KEY` is set, and
  sends `tool` and `email` read from `BIOHTTP_CALLER_IDENTITY` and
  `BIOHTTP_CONTACT_EMAIL` when they are set.

## MyGene

* `mygene_genes()` chunks a list longer than the 1000 identifiers MyGene
  takes per POST, dispatches the chunks through `biohttp::post_json_many()`
  and merges the hits back in input order.

## Packaging

Everything below is for the CRAN submission. Nothing here changes how the
package behaves, and no function's arguments or output shape moved.

* Every example that calls a service now runs under `\donttest{}` instead of
  `\dontrun{}`, 56 of them. `\dontrun{}` is for an example that
  cannot be executed, which none of these are: they are keyless public
  requests, a client returns an envelope instead of raising, and biohttp's
  disk cache is off unless a caller turns it on. So an example run with no
  network prints `NULL` and writes nothing.

* Every help page now cites the service behind it. The 29 service files each
  carry the canonical publication with a DOI and the service's own
  documentation URL, and the other topics in the file inherit it, so all 134
  exported topics have a `References` section. Each DOI was resolved through
  CrossRef and checked against the title, author and pagination written here.
  `uniprot_features()` carries two, because it calls the EBI Proteins API on a
  different host to the rest of the file, and each service gets its own
  citation.

* The `Description` field cites five of those references, for Ensembl, UniProt,
  gnomAD, Open Targets and AlphaFold DB, in the form CRAN asks for.

* `biohttp` is on CRAN now, at 0.1.2. So the `Remotes:` line is gone and we
  ask for `biohttp (>= 0.1.2)` instead. The tests ran against the CRAN build,
  not the newer one on GitHub, to be sure nothing here needs a version CRAN
  cannot give you.

* `cran-comments.md` records the submission notes.


# bioclients 0.1.0

First release. 29 clients, 125 exported functions, and the behaviour they depend
on checked against the live services instead of only against stored responses.
28 of the 29 confirmed; see "Known limits" for the one that did not, which was
down at the time, not wrong.

The envelope comes from `biohttp`, and its shape is fixed. What can still move
is the shape of a parser's output, since a service adding a field is a reason to
carry it. Anything that changes an existing column is a breaking change and gets
a version to say so.

## Coverage

* One client per service, 29 of them, covering every web service the app family
  calls. 125 exported functions in all.
* Every client is split in two. The parser takes an already parsed response body
  and returns a tibble, or `NULL` when there is nothing there. It
  touches no network, so it is tested directly against a stored response.
* The request half calls `biohttp`, passes a failing envelope straight through,
  turns a `NULL` parse into `no_data`, and wraps a success in `ok`. No client
  writes its own `tryCatch()`.
* Where a service supports it, a batch entry point returns one row per input
  **in input order**, with a row of `NA` for a miss. A shorter table would
  silently shift every row after it onto the wrong gene.

## Fixtures

* 51 stored response bodies, ported byte for byte out of the apps this package
  replaces. A test asserts they still match.
* A ported fixture that needs editing is treated as a signal, not a
  chore: it means the parser changed behaviour during the port, and that has to
  be justified, not fixed by editing the recording.

## Verified service behaviour

These cost real debugging time to establish in the apps and are easy to lose in
a port, so each one has a comment at the call site and a test where it is
testable.

Everything below has now been confirmed against the live service, not only
against a stored response. `tests/testthat/test-live.R` is where that happens.
It calls all 29 services once and then makes the specific assertions the claims
below depend on. It never runs on its own, and no CI job turns it on:

```sh
BIOCLIENTS_LIVE=true Rscript -e 'devtools::test("pkg-r", filter = "live")'
```

* **MyVariant silently returns `notfound`** for GRCh38 coordinates when the
  request omits `assembly=hg38`. Silent, not an error, which is exactly why it
  needs a test.
* **Ensembl VEP takes exactly 200 per POST**, gnomAD exactly 25 GraphQL aliases,
  MyVariant 1000 per batch. Verified ceilings, not tuning.
* **IMPC's `genotype-phenotype` core has no `human_gene_symbol` field**, so
  querying it by symbol returns HTTP 200 with zero documents. A miss is
  `no_data` and never `0`, because a gene never phenotyped and a gene phenotyped
  with no significant result are not the same answer.
* **Europe PMC and PubTator count zero as an answer**, so both come back `ok`. A
  gene with no literature is not an outage.
* **GTEx needs its own versioned GENCODE id**, from GTEx's own reference lookup.
  An Ensembl gene id from anywhere else will not work.
* **MyGene returns the HGNC id under `HGNC`, upper case.** Asking for `hgnc`
  returns nothing at all.
* **Monarch wants the CURIE colon unencoded**, so `HGNC:11998` has to reach it
  as-is, not as `HGNC%3A11998`.
* **PanelApp's index `search` parameter does not filter**, and Reactome answers
  a gene it does not know with a 404 instead of an empty array.
* **STRING replies with `text/json`**, so the content type check has to be off.
* **Ensembl takes `content-type` as a query parameter, not a header.** Leave it
  out and Ensembl serves its HTML browser page with HTTP 200, so the call looks
  like a success until the JSON parser reaches the first tag.
* **On the minus strand, Ensembl numbers exons from the highest coordinate**,
  because they are numbered in transcription order instead of by position.

## Credentials

* `clinvar_classification()` picks up `NCBI_API_KEY` from the environment at
  call time and passes it through `biohttp`'s `secret_query`, which attaches it
  at dispatch. The key never reaches the cache key, a printed request, or an
  error message. It is optional; without it NCBI allows 3 requests a second
  instead of 10.

## Changes from the live run

Four of the five behaviours that had never been checked against a real server
held exactly as the port described them: MyGene's upper case `HGNC`, Reactome's
404, PanelApp's `search` that does not filter, and Ensembl's array wrapping a
single record.

The fifth did not, and it was the one with an action already written into it.
Monarch was being called on two hosts, `api-v3.monarchinitiative.org` for search
and association and `api.monarchinitiative.org` for the entity route, because
that was how the apps did it and nobody had checked whether they were
interchangeable. They are. All three routes answer on both, and the entity
payload is identical between them down to the order of the ids. So Monarch is
one host now, which also means one circuit breaker instead of two. A host going
down used to open only half of them.

## Known limits

* `biohttp` is not on CRAN, so `DESCRIPTION` carries a `Remotes:` line.
* Pharos was returning HTTP 502 from its own gateway throughout the live run, so
  its probe is the one service the run could not confirm. That is an outage,
  not a finding about the port, and the check is left in place to say so
  the next time it is run.
