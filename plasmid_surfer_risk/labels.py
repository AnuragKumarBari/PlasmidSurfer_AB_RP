"""
The target variable: observed dissemination success of a plasmid lineage.
"""

from __future__ import annotations

import re
import sys

import numpy as np
import pandas as pd

HOST_RANK_ORDER = {
    "species": 0, "genus": 1, "family": 2, "order": 3,
    "class": 4, "phylum": 5, "multi-phylla": 6, "multi-phyla": 6,
    "superkingdom": 7,
}


def _genus_of(name) -> str | float:
    """First token of a binomial is the genus ('Escherichia coli' or 'Escherichia_coli' -> 'Escherichia')."""
    if not isinstance(name, str) or not name.strip():
        return np.nan
    tok = re.split(r"[ _]", name.strip())[0]
    return tok if tok[:1].isupper() else np.nan


def _count_unique_multi(series: pd.Series) -> int:
    """Distinct values across comma-separated multi-valued cells."""
    seen: set[str] = set()
    for v in series.dropna():
        for part in str(v).split(","):
            p = part.strip()
            if p:
                seen.add(p)
    return len(seen)


def build_labels(typing: pd.DataFrame,
                 groups: pd.DataFrame,
                 metadata: pd.DataFrame | None = None,
                 use_metadata_components: bool = True,
                 min_members_for_metadata: int = 3,
                 verbose: bool = True) -> pd.DataFrame:
    """Compute the dissemination label per group, then broadcast to plasmids."""
    t = typing.copy()
    t["NUCCORE_ACC"] = t["NUCCORE_ACC"].astype(str)
    t = t.drop_duplicates("NUCCORE_ACC").set_index("NUCCORE_ACC")
    t = t.join(groups[["group"]], how="inner")

    proxy = t["mash_neighbor_identification"].map(_genus_of)
    if metadata is not None and "host_genus" in metadata.columns:
        real = metadata["host_genus"].reindex(t.index)
        t["host_genus"] = real.fillna(proxy)
        t["host_genus_source"] = np.where(real.notna(), "ncbi_taxonomy",
                                          "mob_suite_proxy")
        if verbose:
            frac = (real.notna().mean() * 100)
            print(f"  host genus           : {frac:.1f}% real NCBI taxonomy, "
                  f"rest MOB-suite proxy", file=sys.stderr)
    else:
        t["host_genus"] = proxy
        t["host_genus_source"] = "mob_suite_proxy"

    t["host_rank_ord"] = (t["observed_host_range_ncbi_rank"]
                          .astype(str).str.strip().str.lower()
                          .map(HOST_RANK_ORDER))

    for col in ("country", "compartments", "year"):
        if metadata is not None and col in metadata.columns:
            t[col] = metadata[col].reindex(t.index)

    g = t.groupby("group")
    stats = pd.DataFrame({
        "group_size":     g.size(),
        "n_host_genera":  g.host_genus.nunique(),
        "n_host_species": g.mash_neighbor_identification.nunique(),
        "host_rank_max":  g.host_rank_ord.max(),
    })
    stats["host_rank_max"] = stats["host_rank_max"].fillna(0)

    components = ["group_size", "n_host_genera", "host_rank_max"]

    meta_components: list[str] = []
    if "country" in t.columns:
        stats["n_countries"] = g.country.nunique()
        meta_components.append("n_countries")
    if "compartments" in t.columns:
        stats["n_compartments"] = g.compartments.apply(_count_unique_multi)
        meta_components.append("n_compartments")
    if "year" in t.columns:
        yr = g.year.agg(["min", "max"])
        stats["year_span"] = (yr["max"] - yr["min"]).fillna(0)
        stats["first_year"] = yr["min"]
        meta_components.append("year_span")

    if use_metadata_components:
        components += meta_components

    ranked = pd.DataFrame({c: stats[c].rank(pct=True, method="average")
                           for c in components})
    base = [c for c in components if c not in meta_components]

    if use_metadata_components and meta_components:
        small = stats["group_size"] < min_members_for_metadata
        raw = ranked.mean(axis=1)
        raw_small = ranked[base].mean(axis=1)
        stats["dissemination_raw"] = raw.where(~small, raw_small)
        if verbose:
            print(f"  small lineages (<{min_members_for_metadata} members): "
                  f"{int(small.sum()):,} scored on taxonomic components only",
                  file=sys.stderr)
    else:
        stats["dissemination_raw"] = ranked.mean(axis=1)

    stats["dissemination"] = stats["dissemination_raw"].rank(pct=True) * 100

    if verbose:
        print(f"  label components     : {', '.join(components)}",
              file=sys.stderr)

    out = t[["group", "host_genus", "host_genus_source"]].join(stats, on="group")
    out.attrs["label_components"] = components
    return out

