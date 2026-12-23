# bioclients (development version)

## VEP

* `vep_pick_transcript()` picks the MANE Select transcript with the most
  severe consequence when a variant falls in the MANE Select transcripts of
  two genes (#56). It took the first one VEP listed, and VEP lists
  transcripts by id, so the pick was often a neighboring gene's
  `downstream_gene_variant`. `vep_parse_element()`, `vep_parse_batch()`,
  `vep_variants()` and `vep_variants_all()` then reported the wrong gene and a
  milder consequence. The order is the one in the Ensembl consequence table,
  and a tie keeps the first transcript listed.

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
