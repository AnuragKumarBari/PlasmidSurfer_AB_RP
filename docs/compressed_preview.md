# Compressed standalone static preview

`pipeline/scripts/build_compressed_preview.py` is a standard-library-only builder that reads the existing `wesbite/` website and `wesbite/annotations/v1/*.json` files and writes a *new directory outside the source website*. It never overwrites an existing destination or alters the source annotations.

From the repository root:

```bash
python3 pipeline/scripts/build_compressed_preview.py \
  --site wesbite --output ../PlasmidSurfer_compressed_preview_v2
```

The builder copies the existing website, replaces the 256 uncompressed annotation shards with deterministic gzip counterparts, and writes a deployment manifest with `"shard_encoding":"gzip"`. It checks each accession's SHA-256 partition, the per-accession feature counts, manifest aggregate counts, accession cohort agreement with the compact catalog, byte-for-byte gzip round trips, and total output size. The output is left untouched if already present; a partially created directory is cleaned on failure. If source inputs are missing or inconsistent, it fails rather than publishing an incomplete preview.

The browser loader in `wesbite/annotation_explorer.js` recognizes the manifest flag and requests `.json.gz`. It checks for gzip magic bytes before browser decompression, supporting both literal gzip assets and servers that transparently decode HTTP gzip responses. Browser behavior still requires manual or dedicated browser testing; Python tests alone do not prove JavaScript runtime behavior.

The output is *not automatically deployed*. Since annotation shards are intentionally ignored by Git, deploying the source fork directly **does not** include them. Deploy the validated standalone preview directory explicitly through an account you control, after verifying the deployment platform's current limits and response headers. This preview does not modify the upstream project's live website.

Scientific caveats: source PLSDB metadata and separately computed annotations must remain distinct. Annotation counts represent computational records or candidate loci, not necessarily distinct biological genes or experimentally confirmed phenotypes. Missing PLING distance is not proof of no analysis. Unresolved ISEScan analysis must not be interpreted as zero IS features. The static feature partitions are public data; review licenses and provenance before publishing.
