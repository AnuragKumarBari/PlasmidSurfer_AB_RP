"""
Klebsiella community scoring, percentile ranking, and redundancy comparison.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def to_percentile(s: pd.Series) -> pd.Series:
    """Convert a score series to 0-100 percentiles (preserving NaNs)."""
    return s.rank(pct=True, method="average") * 100.0


def amr_score_from_kleborate(kb: pd.DataFrame) -> pd.DataFrame:
    """
    Extract semicolon-separated AMR gene symbols per plasmid from Kleborate output.

    Supports either a `plasmid`/`NUCCORE_ACC`/`strain` identifier column and
    aggregates calls across standard Kleborate resistance columns.
    """
    df = kb.copy()
    cols_lower = {c.lower(): c for c in df.columns}
    id_col = next(
        (cols_lower[k] for k in ("nuccore_acc", "plasmid", "plasmid_id", "strain", "id")
         if k in cols_lower),
        df.columns[0],
    )
    df[id_col] = df[id_col].astype(str).str.strip()

    if "amr_genes" in cols_lower:
        col = cols_lower["amr_genes"]
        out = pd.DataFrame({
            "amr_genes": df.set_index(id_col)[col].fillna("").astype(str)
        })
        return out

    # Standard Kleborate resistance gene columns
    res_cols = [
        c for c in df.columns
        if c != id_col and any(
            tok in c.lower()
            for tok in ("bla", "agly", "col", "fcyn", "flq", "gly", "mls",
                        "phe", "rif", "sul", "tet", "tmt", "amr", "res")
        )
    ]

    def _collect(row) -> str:
        genes = set()
        for c in res_cols:
            val = str(row[c]).strip()
            if not val or val in {"-", "nan", "None", "NA", "0"}:
                continue
            for part in val.replace(",", ";").split(";"):
                g = part.strip().rstrip("*^?")
                if g and g != "-":
                    genes.add(g)
        return ";".join(sorted(genes))

    df = df.drop_duplicates(id_col).set_index(id_col)
    return pd.DataFrame({"amr_genes": df.apply(_collect, axis=1)}, index=df.index)


def community_scores(d: pd.DataFrame) -> pd.DataFrame:
    """
    Compute leave-one-out community AMR/mobility context and the potential_wave flag.

    For each plasmid i in a PLING lineage of size >= 2:
      - nb_amr_max    : maximum amr_severity among lineage-mates (excluding i)
      - nb_amr_mean   : mean amr_severity among lineage-mates (excluding i)
      - nb_mob_mean   : mean mobility_score among lineage-mates (excluding i)
      - frac_high_amr : fraction of lineage-mates with amr_severity >= 0.70
      - community_A   : 0.70 * nb_amr_mean + 0.30 * nb_mob_mean
      - community_B   : 0.50 * nb_amr_max  + 0.50 * nb_amr_mean
      - community_C   : max(0.0, nb_amr_max - amr_severity)
      - potential_wave: nb_amr_max >= 0.95 & amr_severity < 0.50
                        & mobility_score > 0.60 & frac_high_amr >= 0.20
    """
    out = pd.DataFrame(index=d.index)
    out["community"] = d["community"].astype(str)

    amr = pd.to_numeric(d["amr_severity"], errors="coerce").fillna(0.0)
    mob = pd.to_numeric(d["mobility_score"], errors="coerce").fillna(0.0)

    comm_sizes = out["community"].value_counts()
    out["community_size"] = out["community"].map(comm_sizes).astype(int)

    nb_amr_max = pd.Series(np.nan, index=d.index, dtype=float)
    nb_amr_mean = pd.Series(np.nan, index=d.index, dtype=float)
    nb_mob_mean = pd.Series(np.nan, index=d.index, dtype=float)
    frac_high = pd.Series(0.0, index=d.index, dtype=float)

    for cid, idx in out.groupby("community", sort=False).groups.items():
        if len(idx) < 2:
            continue
        vals_amr = amr.loc[idx].to_numpy(dtype=float)
        vals_mob = mob.loc[idx].to_numpy(dtype=float)
        n = len(idx)

        sum_amr = vals_amr.sum()
        sum_mob = vals_mob.sum()
        high_arr = (vals_amr >= 0.70).astype(float)
        sum_high = high_arr.sum()

        # Leave-one-out max via top-2 values
        order = np.argsort(vals_amr)
        top1_idx = order[-1]
        top1_val = vals_amr[top1_idx]
        top2_val = vals_amr[order[-2]]

        loo_max = np.full(n, top1_val, dtype=float)
        loo_max[top1_idx] = top2_val

        loo_amr_mean = (sum_amr - vals_amr) / (n - 1)
        loo_mob_mean = (sum_mob - vals_mob) / (n - 1)
        loo_high_frac = (sum_high - high_arr) / (n - 1)

        nb_amr_max.loc[idx] = loo_max
        nb_amr_mean.loc[idx] = loo_amr_mean
        nb_mob_mean.loc[idx] = loo_mob_mean
        frac_high.loc[idx] = loo_high_frac

    out["nb_amr_max"] = nb_amr_max
    out["nb_amr_mean"] = nb_amr_mean
    out["nb_mob_mean"] = nb_mob_mean
    out["frac_high_amr"] = frac_high

    out["community_A"] = 0.70 * nb_amr_mean + 0.30 * nb_mob_mean
    out["community_B"] = 0.50 * nb_amr_max + 0.50 * nb_amr_mean
    out["community_C"] = np.where(
        nb_amr_max.notna(),
        np.maximum(0.0, nb_amr_max - amr),
        0.0,
    )

    # Ecology score: rank-transformed lineage geographic + One-Health breadth
    countries = (d["country"].fillna("").astype(str).str.strip()
                 if "country" in d.columns else pd.Series("", index=d.index))
    comps = (d["compartments"].fillna("").astype(str).str.strip()
             if "compartments" in d.columns else pd.Series("", index=d.index))

    n_countries_map = {}
    n_compartments_map = {}
    for cid, idx in out.groupby("community", sort=False).groups.items():
        c_set = {c for c in countries.loc[idx] if c and c.lower() != "nan"}
        n_countries_map[cid] = len(c_set)
        comp_set = set()
        for cell in comps.loc[idx]:
            for part in cell.split(","):
                p = part.strip()
                if p and p.lower() != "nan":
                    comp_set.add(p)
        n_compartments_map[cid] = len(comp_set)

    nc_s = out["community"].map(n_countries_map).astype(float)
    ncomp_s = out["community"].map(n_compartments_map).astype(float)
    out["ecology_score"] = 0.5 * nc_s.rank(pct=True) + 0.5 * ncomp_s.rank(pct=True)

    out["potential_wave"] = (
        (out["community_size"] >= 2)
        & (nb_amr_max >= 0.95)
        & (amr < 0.50)
        & (mob > 0.60)
        & (frac_high >= 0.20)
    )
    return out


def compare_variants(d: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation matrix across raw score variants."""
    cols = [
        c for c in (
            "amr_severity", "mobility_score",
            "community_A", "community_B", "community_C",
            "ecology_score", "spread_score",
        )
        if c in d.columns
    ]
    return d[cols].corr(method="spearman")

