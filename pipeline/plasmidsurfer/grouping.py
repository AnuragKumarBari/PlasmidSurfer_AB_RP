"""
Grouping plasmids into PLING communities or Mash similarity components.
"""

from __future__ import annotations

import re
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
    """Connected components of a headerless two-column Mash edge list."""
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
    """
    Read a PLING community table (`plasmid`, `type`) if it exists.

    When `level == "community"`, collapses subcommunity suffixes
    (e.g. `community_0_subcommunity_7133` -> `pling_community_0`).
    """
    if not Path(pling_path).exists():
        return None
    df = pd.read_csv(pling_path, sep=None, engine="python", dtype=str,
                     header=None, encoding="utf-8")
    if df.empty:
        return pd.Series(dtype=str, name="group")
    first = str(df.iloc[0, 0]).strip()
    if (not first.replace("_", "").replace(".", "").isalnum()
            or first.lower() in {"plasmid", "plasmid_id", "nuccore_acc", "id"}):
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

