# Detailed annotation explorer UI (experimental)

This feature adds an on-demand per-accession view to `wesbite/catalog.html`.
It does **not** change Ricardo's original 10,114-plasmid PLING graph or its
risk scores. It uses the independent 72,556-plasmid PLSDB 2024_05_31_v2
annotation export as an additional evidence layer.

## Install and test

1. Extract the UI patch into the app checkout using `unzip -n`.
2. Run `python3 -m unittest discover -s tests -p 'test_annotation_explorer_ui.py' -v`.
3. Run `python3 pipeline/scripts/install_annotation_explorer_ui.py`. The installer
   makes two small changes: links the UI assets from `catalog.html`, and adds
   `/wesbite/annotations/v1/` to `.gitignore` so the 173.51 MiB generated
   data is not accidentally committed.
4. Review the changes using `git diff --check && git diff -- wesbite/catalog.html .gitignore`.
5. Serve the site: `python3 -m http.server 8000 --directory wesbite` and open
   `http://localhost:8000/catalog.html` in Firefox.
6. Search for a plasmid with annotations, click its table row, and inspect the
   new expandable feature layers below the existing summary.

The manifest is fetched once. For each selected accession, the browser computes
`SHA256(UTF-8 accession)[:2]`, requests only that partition (each under 1 MiB
in the initial audit), and retains at most three cached shards. HTTPS or
localhost is required for the browser's Web Crypto API. Feature tables render
50 records at a time; the scientist can load more records within a layer.

The entire `wesbite/annotations/v1/` directory is approximately **173.51 MiB**
uncompressed (256 shards). **Do not commit or deploy this bulk data as part of
the UI code change before reviewing distribution, size and repository/deployment
policies.** The UI will display an actionable error if the local shard files
are missing.

Scientific caveats from the exporter remain visible: AMRFinderPlus rows are
annotation records rather than necessarily unique genes; integron elements do
not necessarily imply complete integrons; predicted Type II TA loci, including
reference-supported loci, are not experimentally confirmed; unresolved ISEScan
analyses are missing rather than negative. All feature content is rendered as
text, never as executable HTML. No collection-site or patient fields are added.
