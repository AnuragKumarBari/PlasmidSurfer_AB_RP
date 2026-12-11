# Full PLSDB catalog extension — development milestone 1

This work extends the **existing** PlasmidSurfer project originally developed
by the SPREAD Hackathon team. It is developed separately on
`anurag/full-plsdb`. The original graph, data files, and scoring are unchanged.

## Data provenance and scope

- Source: PLSDB `2024_05_31_v2`, 72,556 plasmids.
- Original PLSDB metadata: 119 columns, plus 12 derived helper columns,
  preserved in a separate local metadata CSV/SQLite database.
- Independent computational annotation outputs: AMRFinderPlus, MOB-typer,
  IntegronFinder, ISEScan, and predicted Type II toxin–antitoxin loci.
- PLING: 14,440,468 supplied pairwise distance rows with 59,985 plasmids
  represented; 12,571 plasmids have no reported edges. Community assignments
  have **not** been provided to this first milestone.
- Six ISEScan runs are unresolved; these are **not** negative calls. The web catalog exports a missing ISEScan feature count as JSON `null` (not `0`) and displays the unresolved status.

The initial web catalog is an **accession-linked summary**, not a full-feature
or full-metadata browser. The comprehensive annotation tables and SQLite
catalog remain on the analysis workstation. Nothing in this milestone
recalculates the original PlasmidSurfer risk score.

## Build the standalone web catalog

Run from the *application repository* (`PlasmidSurfer_app_review`):

```bash
python3 pipeline/scripts/export_full_plsdb_catalog.py \
  --input ../PlasmidSurfer/exports/integration_v1/PlasmidSurfer_Search_Index_72556.csv \
  --output wesbite/full_plsdb_catalog.json
```

Serve the existing web directory locally:

```bash
cd wesbite && python3 -m http.server 8000
```

Open `http://localhost:8000/catalog.html` in the browser. The original graph
continues at `http://localhost:8000/index.html`.

### Run exporter tests

```bash
python3 -m unittest discover -s tests -p 'test_full_plsdb_catalog.py' -v
```

The build is read-only except for its designated JSON output. It verifies all
72,556 source accessions are unique, validates required columns and integer
counts, and writes the new JSON atomically so validation failures never
replace a previous valid export.

## Interpretability and limitations

- `amrfinder_records` refers to exported records, not distinct validated
  antimicrobial-resistance genes.
- `integron_elements` counts IntegronFinder elements, not necessarily complete
  integrons.
- `ta_candidate_loci` counts computational candidates; it does not establish
  experimental activity or confirmed toxin–antitoxin pairs.
- `has_pling_edge` only indicates that an accession occurs in the reported
  distance file. It is **not** a PLING community assignment or proof of
  analysis failure when absent.
- Geocoded country centroids and potentially precise BioSample-derived
  locations are **excluded** from the public-facing static JSON. The
  workstation retains their original provenance for future controlled use.
- The full site originally uses `wesbite/` (intentional existing directory
  spelling). This extension does not rename it.

## Safe Git workflow

The repository is a **fork**. Attribute the original application to the
SPREAD Hackathon team, and credit new extension contributions through the
actual source-code commits and project documentation. Keep bulk FASTA,
metadata archives, raw annotations, PLING distances, and the local SQLite
catalog off GitHub. Review any generated public JSON before committing it.

Suggested incremental commits:

1. `feat(catalog): add compact PLSDB index exporter`
2. `test(catalog): cover schema, provenance and input validation`
3. `feat(web): add standalone multi-species catalog search`
4. `docs(catalog): document full PLSDB data and limitations`
5. `chore(repo): ignore bulk local analysis files`

Next milestones: detail-query API or static detail shards, integration link
in existing navigation, verified community typing, PLING graph scalability,
accession-level annotation evidence, and browser-level integration tests.
