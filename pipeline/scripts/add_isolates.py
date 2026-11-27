#!/usr/bin/env python3
"""
Put the unconnected plasmids back into an existing web/data.js.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd                                            # noqa: E402

from export_graph import build_node, pack_blobs                # noqa: E402


def log(m: str) -> None:
    print(m, file=sys.stderr, flush=True)


def read_data_js(path: Path) -> tuple[str, dict, str]:
    """Return (prefix, parsed object, suffix) so we can rewrite it in place."""
    raw = path.read_text(encoding="utf-8")
    i = raw.index("{")
    j = raw.rindex("}") + 1
    return raw[:i], json.loads(raw[i:j]), raw[j:]


def ring(k: int, n: int, r: float) -> tuple[float, float]:
    """k-th of n points on a circle of radius r."""
    a = 2 * math.pi * k / max(n, 1)
    return r * math.cos(a), r * math.sin(a)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", type=Path, required=True)
    ap.add_argument("--data", type=Path, default=Path("web/data.js"))
    ap.add_argument("--gap", type=float, default=1.35,
                    help="spacing between packed communities (as in layout())")
    args = ap.parse_args()

    prefix, obj, suffix = read_data_js(args.data)
    nodes = obj["nodes"]
    by_id = {n["id"]: n for n in nodes}
    log(f"  already in data.js   : {len(by_id):,}")

    s = pd.read_csv(args.scores, sep="\t", index_col=0, low_memory=False,
                    encoding="utf-8")
    s.index = s.index.astype(str)
    s = s[~s.index.duplicated(keep="first")]
    missing = [a for a in s.index if a not in by_id]
    log(f"  in scores table      : {len(s):,}")
    log(f"  missing from graph   : {len(missing):,}")
    if not missing:
        log("Nothing to add.")
        return

    comm_of = {a: str(s.at[a, "community"]) for a in s.index} \
        if "community" in s.columns else {a: "" for a in s.index}
    groups: dict[str, list[str]] = {}
    for a in s.index:
        groups.setdefault(comm_of[a], []).append(a)

    blobs = []
    kept_shape = added_ring = ringed_whole = 0
    for cid, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        drawn = [a for a in members if a in by_id]
        iso = [a for a in members if a not in by_id]

        if not drawn:
            k = len(iso)
            r = 3.0 + 7.0 * math.sqrt(k)
            local = {a: ring(i, k, r * 0.6) for i, a in enumerate(sorted(iso))}
            if k == 1:
                local = {iso[0]: (0.0, 0.0)}
            ringed_whole += k
            blobs.append((cid, local, max(r * 0.6, 1.0)))
            continue

        cx = sum(by_id[a]["x"] for a in drawn) / len(drawn)
        cy = sum(by_id[a]["y"] for a in drawn) / len(drawn)
        local = {a: (by_id[a]["x"] - cx, by_id[a]["y"] - cy) for a in drawn}
        kept_shape += len(drawn)
        r_in = max((math.hypot(*p) for p in local.values()), default=1.0)

        if iso:
            n = len(iso)
            r0 = r_in * 1.10 + 4.0
            per_node = (math.pi * r_in ** 2) / max(len(drawn), 1)
            r1 = math.sqrt(r0 ** 2 + n * per_node / math.pi)
            ga = math.pi * (3.0 - math.sqrt(5.0))
            for i, a in enumerate(sorted(iso)):
                rr = math.sqrt(r0 ** 2 + (i + 0.5) / n * (r1 ** 2 - r0 ** 2))
                local[a] = (rr * math.cos(i * ga), rr * math.sin(i * ga))
            added_ring += n

        r = max((math.hypot(*p) for p in local.values()), default=1.0)
        blobs.append((cid, local, float(r)))

    log(f"  kept force-layout    : {kept_shape:,} plasmids")
    log(f"  ringed around members: {added_ring:,}")
    log(f"  edgeless communities : {ringed_whole:,} plasmids")
    log(f"  re-packing {len(blobs):,} communities")

    pos = pack_blobs(blobs, args.gap)

    out = []
    for acc in s.index:
        x, y = pos.get(acc, (0.0, 0.0))
        if acc in by_id:
            n = dict(by_id[acc])
            n["x"], n["y"] = round(float(x), 2), round(float(y), 2)
        else:
            n = build_node(acc, s.loc[acc], (x, y), False)
        out.append(n)

    obj["nodes"] = out
    args.data.write_text(
        prefix + json.dumps(obj, separators=(",", ":")) + suffix,
        encoding="utf-8",
    )
    log(f"\nwrote {args.data}  ({len(out):,} nodes, "
        f"{len(obj.get('edges', [])):,} edges, "
        f"{args.data.stat().st_size / 1e6:.1f} MB)")
    if len(out) != len(s):
        log(f"  !! {len(s) - len(out):,} unaccounted for")


if __name__ == "__main__":
    main()

