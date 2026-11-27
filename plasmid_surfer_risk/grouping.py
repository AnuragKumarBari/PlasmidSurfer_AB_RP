"""
Grouping plasmids into near-identical families.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd


def _union_find(pairs) -> dict:
    """Connected components without pulling in networkx. Path-compressed."""
    parent: dict = {}

    def find(x):
        parent.setdefault(x, x)
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return {node: find(node) for node in parent}


def mash_components(mash_path: Path) -> pd.Series:
    """Connected components of the Mash similarity graph."""
    edges = pd.read_csv(mash_path, sep="\t", header=None,
                        names=["a", "b"], dtype=str, encoding="utf-8")
    if edges.empty:
        return pd.Series(dtype=str, name="group")
    if str(edges.iloc[0].a).strip().lower() in {"nuccore_acc", "a", "source", "plasmid_1"}:
        edges = edges.iloc[1:]
    if edges.empty:
        return pd.Series(dtype=str, name="group")
    comp = _union_find(edges.itertuples(index=False, name=None))
    s = pd.Series(comp, name="group")
    codes = {root: f"mash_{i}" for i, root in enumerate(sorted(set(s.values)))}
    return s.map(codes)


def pling_communities(pling_path: Path, level: str = "subcommunity") -> pd.Series | None:
    """Read a PLING community table if it exists."""
    if not Path(pling_path).exists():
        return None
    df = pd.read_csv(pling_path, sep=None, engine="python", dtype=str,
                     header=None, encoding="utf-8")
    if df.empty:
        return pd.Series(dtype=str, name="group")
    first = str(df.iloc[0, 0]).strip()
    if not first.replace("_", "").replace(".", "").isalnum() or \
            first.lower() in {"plasmid", "plasmid_id", "nuccore_acc", "id"}:
        df = df.iloc[1:]
    if df.empty:
        return pd.Series(dtype=str, name="group")
    ids = (df.iloc[:, 0].astype(str).str.strip()
           .str.replace(r"\.(fna|fasta|fa|gbk|gff)(\.gz)?$", "", regex=True))
    types = df.iloc[:, 1].astype(str).str.strip()
    if level == "community":
        types = types.map(lambda t: re.sub(r"_subcommunity_.*$", "", t))
    comm = "pling_" + types
    s = pd.Series(comm.values, index=ids.values, name="group")
    return s[~s.index.duplicated(keep="first")]


def assign_groups(typing: pd.DataFrame,
                  mash_path: Path,
                  pling_path: Path | None = None,
                  verbose: bool = True) -> pd.DataFrame:
    """Give every plasmid in `typing` a group id and record where it came from."""
    accs = typing["NUCCORE_ACC"].astype(str)
    out = pd.DataFrame(index=pd.Index(accs, name="NUCCORE_ACC"))
    out["group"] = pd.NA
    out["group_source"] = pd.NA

    if pling_path is not None:
        pl = pling_communities(pling_path)
        if pl is not None:
            hit = out.index.intersection(pl.index)
            out.loc[hit, "group"] = pl.reindex(hit).values
            out.loc[hit, "group_source"] = "pling"
            if verbose:
                print(f"  PLING communities    : {len(hit):>7,} plasmids "
                      f"({pl.loc[hit].nunique():,} communities)", file=sys.stderr)

    if Path(mash_path).exists():
        mc = mash_components(mash_path)
        todo = out.index[out.group.isna()]
        hit = todo.intersection(mc.index)
        out.loc[hit, "group"] = mc.reindex(hit).values
        out.loc[hit, "group_source"] = "mash"
        if verbose:
            print(f"  Mash components      : {len(hit):>7,} plasmids "
                  f"({pd.Series(mc.reindex(hit)).nunique():,} components)",
                  file=sys.stderr)

    mob = ("mob_" + typing["primary_cluster_id"].astype(str)).values
    mob = pd.Series(mob, index=accs.values)
    mob = mob[~mob.index.duplicated(keep="first")]
    todo = out.index[out.group.isna()]
    out.loc[todo, "group"] = mob.reindex(todo).values
    out.loc[todo, "group_source"] = "mob_cluster"
    if verbose:
        print(f"  MOB-suite fallback   : {len(todo):>7,} plasmids "
              f"({pd.Series(mob.reindex(todo)).nunique():,} clusters)",
              file=sys.stderr)

    orphan = out.group.isna()
    out.loc[orphan, "group"] = ["solo_" + a for a in out.index[orphan]]
    out.loc[orphan, "group_source"] = "singleton"

    if verbose:
        sizes = out.group.value_counts()
        print(f"  TOTAL                : {len(out):>7,} plasmids in "
              f"{out.group.nunique():,} groups "
              f"(median size {sizes.median():.0f}, max {sizes.max():,})",
              file=sys.stderr)
    return out

