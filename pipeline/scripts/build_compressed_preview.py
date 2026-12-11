#!/usr/bin/env python3
"""Build a validated, lossless compressed PlasmidSurfer static preview.

Produces a standalone website copy; never changes the source website or Git.
Requires Python >= 3.8 and no third-party packages.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import shutil


def build(site, output, expected_plasmids=72556, expected_shards=256,
          max_bytes=100000000):
    site = Path(site).resolve()
    output = Path(output).resolve()
    source = site / "annotations" / "v1"
    temporary = output.with_name(output.name + ".partial")

    if output == site or site in output.parents:
        raise ValueError("Output must be outside the source website")
    if output.exists() or temporary.exists():
        raise FileExistsError("Output or its .partial directory already exists; refusing overwrite")
    if not output.parent.is_dir():
        raise FileNotFoundError("Output parent directory does not exist")
    if not (site / "index.html").is_file() or not (site / "full_plsdb_catalog.json").is_file():
        raise FileNotFoundError("Source website or compact catalog is missing")
    manifest_path = source / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema_version") != 1:
        raise ValueError("Unexpected source annotation manifest schema")
    if manifest.get("plasmid_count") != expected_plasmids:
        raise ValueError("Unexpected plasmid count in annotation manifest")
    expected_features = manifest.get("feature_counts")
    if not isinstance(expected_features, dict) or not expected_features:
        raise ValueError("Annotation feature counts missing from manifest")
    if manifest.get("shard_encoding") not in (None, "json"):
        raise ValueError("Expected uncompressed source JSON shards")
    shards = sorted(source.glob("[0-9a-f][0-9a-f].json"))
    if len(shards) != expected_shards:
        raise ValueError("Expected {} source shards, found {}".format(expected_shards, len(shards)))

    def ignore(directory, names):
        return {"annotations"} & set(names) if Path(directory).resolve() == site else set()

    raw_bytes = packed_bytes = 0
    all_accessions = set()
    actual_features = Counter()
    try:
        shutil.copytree(str(site), str(temporary), ignore=ignore)
        target = temporary / "annotations" / "v1"
        target.mkdir(parents=True, exist_ok=True)
        new_manifest = dict(manifest)
        new_manifest["shard_encoding"] = "gzip"
        (target / "manifest.json").write_text(
            json.dumps(new_manifest, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
        for number, path in enumerate(shards, 1):
            raw = path.read_bytes()
            data = json.loads(raw)
            if data.get("schema_version") != 1 or data.get("shard") != path.stem:
                raise ValueError("Invalid source shard {}".format(path.name))
            plasmids = data.get("plasmids")
            if not isinstance(plasmids, dict):
                raise ValueError("Missing plasmid map in {}".format(path.name))
            for accession, entry in plasmids.items():
                prefix = hashlib.sha256(accession.encode("utf-8")).hexdigest()[:2]
                if prefix != path.stem:
                    raise ValueError("Incorrect accession shard for {}".format(accession))
                if accession in all_accessions:
                    raise ValueError("Duplicate accession {}".format(accession))
                all_accessions.add(accession)
                for layer in expected_features:
                    features = entry["features"].get(layer, [])
                    count = entry["counts"][layer]
                    if not isinstance(features, list):
                        raise ValueError("Malformed features for {} {}".format(accession, layer))
                    if count is None:
                        if features:
                            raise ValueError("Unresolved result contains features for {} {}".format(accession, layer))
                    elif isinstance(count, bool) or not isinstance(count, int) or count != len(features):
                        raise ValueError("Feature count mismatch for {} {}".format(accession, layer))
                    actual_features[layer] += len(features)
            packed = gzip.compress(raw, compresslevel=6, mtime=0)
            if gzip.decompress(packed) != raw:
                raise ValueError("Gzip round-trip failure for {}".format(path.name))
            (target / (path.stem + ".json.gz")).write_bytes(packed)
            raw_bytes += len(raw)
            packed_bytes += len(packed)
            if number % 64 == 0:
                print("Validated {}/{} partitions".format(number, len(shards)))
        if len(all_accessions) != expected_plasmids:
            raise ValueError("Actual plasmid count does not match expected cohort")
        if dict(actual_features) != expected_features:
            raise ValueError("Aggregate annotation feature totals do not match manifest")
        catalog = json.loads((temporary / "full_plsdb_catalog.json").read_text(encoding="utf-8"))
        if catalog.get("count") != expected_plasmids or not isinstance(catalog.get("rows"), list):
            raise ValueError("Catalog cohort count mismatch")
        catalog_accessions = [row[0] for row in catalog["rows"]]
        if len(catalog_accessions) != expected_plasmids or set(catalog_accessions) != all_accessions:
            raise ValueError("Catalog accessions do not match annotation accessions")
        if len(set(catalog_accessions)) != expected_plasmids:
            raise ValueError("Duplicate accession in public catalog")
        if len(list(target.glob("*.json.gz"))) != expected_shards:
            raise ValueError("Compressed shard output incomplete")
        if list(target.glob("[0-9a-f][0-9a-f].json")):
            raise ValueError("Uncompressed shards unexpectedly included")
        total_bytes = sum(p.stat().st_size for p in temporary.rglob("*") if p.is_file())
        if total_bytes >= max_bytes:
            raise ValueError("Compressed website exceeds {} byte target".format(max_bytes))
        temporary.rename(output)
    except BaseException:
        if temporary.exists():
            shutil.rmtree(str(temporary))
        raise

    result = {"plasmids": len(all_accessions), "features": sum(actual_features.values()),
              "partitions": len(shards), "original_MiB": round(raw_bytes / 1048576, 2),
              "compressed_MiB": round(packed_bytes / 1048576, 2),
              "deployment_MB": round(total_bytes / 1000000, 2), "output": str(output)}
    print("VALIDATION: PASS")
    print(json.dumps(result, indent=2))
    print("Source website and Git history unchanged; no deployment performed.")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", default="wesbite", help="Source static site directory")
    parser.add_argument("--output", required=True, help="New output directory (must not exist)")
    parser.add_argument("--expected-plasmids", type=int, default=72556)
    parser.add_argument("--expected-shards", type=int, default=256)
    parser.add_argument("--max-bytes", type=int, default=100000000)
    args = parser.parse_args()
    build(args.site, args.output, args.expected_plasmids, args.expected_shards, args.max_bytes)


if __name__ == "__main__":
    main()
