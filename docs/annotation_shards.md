# Full-PLSDB annotation detail shards (experimental)

This component **does not extend the original 10,114-plasmid PLING graph or its risk scores**.
It exports a selected set of computational feature annotations for 72,556 PLSDB
accessions, using the independent `master_v1` CSV analyses. Source datasets
remain untouched.

## Build

From the PlasmidSurfer application checkout, next to the analysis folder:

```bash
python3 pipeline/scripts/export_plasmid_annotation_shards.py
```

Input by default: `../PlasmidSurfer/exports/master_v1/`.
Output by default: `wesbite/annotations/v1/`.
The exporter fails rather than overwrite any existing output directory.
It verifies the cohort size and checks all reported per-accession feature counts
against the exported rows **before making any shard public**. If the count is
blank and the analysis status is not OK, it preserves a JSON `null`. A blank
count with status OK is an error.

## Format

- `manifest.json`: schema v1, exact exported column ordering per layer,
  overall counts, pipeline-status distributions and interpretation notes.
- `<prefix>.json`: plasmid entries for an accession-hash partition where
  `prefix = SHA256(UTF-8 accession)[first two hexadecimal digits]`.
  There are up to 256 shard files. A browser can load a single shard when a
  selected plasmid needs details; no need to load all individual features.
- Each entry has status and original summary counts per tool; available feature
  records are positional arrays whose fields are documented in the manifest.
- The `ta_qc` object contains candidate-evidence/ambiguity summaries from the
  master CSV. **Homology to an experimental reference does not experimentally
  validate the predicted locus.**

Only allowlisted computed fields are exported. No original BioSample, location,
patient, or complete 131-field metadata table is published by this exporter.
Check local data rights/provenance before publication or deployment.

AMRFinder feature rows are not necessarily unique resistance genes.
IntegronFinder rows represent individual *elements*, not complete integrons.
ISEScan unresolved status must not be interpreted as a zero-feature result.
TA pairs are predicted candidate loci; role assignment and reference-support
caveats must remain visible.

Test with:

```bash
python3 -m unittest discover -s tests -p 'test_annotation_shards.py' -v
```

The initial exporter is data plumbing. A separate UI integration can be added
and tested once the on-disk shard sizes and QC summary have been reviewed.
