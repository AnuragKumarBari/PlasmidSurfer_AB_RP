"""
Rule-based AMR, Mobility, and Spread scoring tables (see docs/methods.md).
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

TIER_LABELS: dict[str, str] = {
    "multi_carbapenemase": "2+ carbapenemases",
    "metallo_carbapenemase": "metallo-carbapenemase (NDM/IMP/VIM)",
    "kpc": "KPC carbapenemase",
    "oxa48": "OXA-48-like carbapenemase",
    "other_serine_carbapenemase": "other serine-carbapenemase",
    "colistin": "colistin (mcr)",
    "esbl": "ESBL",
    "ampc": "plasmidic AmpC",
    "quinolone": "quinolone",
    "other_betalactam": "other beta-lactam",
    "other_amr": "other AMR gene",
    "none": "no AMR detected",
}

TIER_SCORES: dict[str, float] = {
    "multi_carbapenemase": 1.00,
    "metallo_carbapenemase": 0.95,
    "kpc": 0.90,
    "oxa48": 0.90,
    "other_serine_carbapenemase": 0.90,
    "colistin": 0.85,
    "esbl": 0.70,
    "ampc": 0.60,
    "quinolone": 0.45,
    "other_betalactam": 0.30,
    "other_amr": 0.15,
    "none": 0.00,
}

# Explicit variant tables for families whose numbering mixes classes.
OXA_48_LIKE = {
    "OXA-48", "OXA-162", "OXA-163", "OXA-181", "OXA-199", "OXA-204",
    "OXA-232", "OXA-244", "OXA-245", "OXA-247", "OXA-370", "OXA-405",
    "OXA-416", "OXA-436", "OXA-438", "OXA-439", "OXA-484", "OXA-505",
    "OXA-514", "OXA-515", "OXA-517", "OXA-519", "OXA-535", "OXA-546",
    "OXA-547", "OXA-566", "OXA-567", "OXA-788", "OXA-793", "OXA-894",
    "OXA-918", "OXA-920", "OXA-922", "OXA-923", "OXA-924", "OXA-1055",
    "OXA-1207",
}
OXA_OTHER_CARB = {
    "OXA-23", "OXA-24", "OXA-40", "OXA-51", "OXA-58", "OXA-72",
    "OXA-143", "OXA-235", "OXA-437",
}
GES_CARBAPENEMASES = {
    "GES-2", "GES-4", "GES-5", "GES-6", "GES-11", "GES-14",
    "GES-15", "GES-16", "GES-18", "GES-20", "GES-24",
}
SHV_ESBL = {
    "SHV-2", "SHV-2A", "SHV-3", "SHV-4", "SHV-5", "SHV-7", "SHV-9",
    "SHV-12", "SHV-15", "SHV-18", "SHV-24", "SHV-27", "SHV-30", "SHV-31",
    "SHV-38", "SHV-40", "SHV-41", "SHV-42", "SHV-45", "SHV-55", "SHV-57",
    "SHV-64", "SHV-66", "SHV-70", "SHV-105", "SHV-106", "SHV-120",
    "SHV-129", "SHV-134",
}
TEM_ESBL = {
    "TEM-3", "TEM-4", "TEM-5", "TEM-6", "TEM-7", "TEM-8", "TEM-9",
    "TEM-10", "TEM-12", "TEM-15", "TEM-16", "TEM-19", "TEM-20", "TEM-21",
    "TEM-24", "TEM-26", "TEM-29", "TEM-47", "TEM-52", "TEM-53", "TEM-63",
    "TEM-71", "TEM-72", "TEM-92", "TEM-104", "TEM-116", "TEM-121",
    "TEM-131", "TEM-138", "TEM-149", "TEM-184", "TEM-207",
}

_METALLO_RE = re.compile(r"^(?:BLA)?(NDM|IMP|VIM|GIM|SPM|SIM)(?:-|\b|\d)", re.I)
_KPC_RE = re.compile(r"^(?:BLA)?KPC(?:-|\b|\d)", re.I)
_SERINE_CARB_RE = re.compile(r"^(?:BLA)?(IMI|NMC-?A|SME|FRI|BIC|SFC)(?:-|\b|\d)", re.I)
_MCR_RE = re.compile(r"^MCR-?\d", re.I)
_ESBL_RE = re.compile(r"^(?:BLA)?(CTX-M|PER|VEB|BEL|TLA|BES|SFO)(?:-|\b|\d)", re.I)
_AMPC_RE = re.compile(r"^(?:BLA)?(CMY|DHA|FOX|ACC|ACT|MIR|MOX|LAT|CFE)(?:-|\b|\d)", re.I)
_QUINOLONE_RE = re.compile(r"^(QNR[ABCDESV]|AAC\(6'\)-IB-CR|OQX[AB]|QEPA)", re.I)
_BETALACTAM_RE = re.compile(r"^BLA", re.I)


def _classify_gene(gene_symbol: str) -> tuple[str, bool]:
    """Return (tier_key, is_carbapenemase) for a single AMR gene symbol."""
    raw = str(gene_symbol).strip()
    if not raw or raw.lower() in {"nan", "none", "na", "-"}:
        return "none", False

    upper = raw.upper()
    no_bla = re.sub(r"^BLA", "", upper)

    if _METALLO_RE.match(upper):
        return "metallo_carbapenemase", True
    if _KPC_RE.match(upper):
        return "kpc", True
    if no_bla in OXA_48_LIKE or no_bla.startswith("OXA-48"):
        return "oxa48", True
    if no_bla in OXA_OTHER_CARB:
        return "other_serine_carbapenemase", True
    if _SERINE_CARB_RE.match(upper) or no_bla in GES_CARBAPENEMASES:
        return "other_serine_carbapenemase", True
    if _MCR_RE.match(upper):
        return "colistin", False
    if _ESBL_RE.match(upper) or no_bla in SHV_ESBL or no_bla in TEM_ESBL or no_bla.startswith("GES-"):
        return "esbl", False
    if _AMPC_RE.match(upper):
        return "ampc", False
    if _QUINOLONE_RE.match(upper):
        return "quinolone", False
    if _BETALACTAM_RE.match(upper):
        return "other_betalactam", False
    return "other_amr", False


def amr_tier(genes_str: str) -> tuple[str, float, int]:
    """
    Score a semicolon- or comma-separated AMR gene string.

    Returns (tier_key, amr_severity, n_carbapenemases).
    """
    if not isinstance(genes_str, str) or not genes_str.strip():
        return "none", 0.0, 0

    genes = [
        g.strip() for g in re.split(r"[;,]", genes_str)
        if g.strip() and g.strip().lower() not in {"nan", "none", "na", "-"}
    ]
    if not genes:
        return "none", 0.0, 0

    best_tier = "none"
    best_score = 0.0
    carb_genes: set[str] = set()

    for g in genes:
        tier, is_carb = _classify_gene(g)
        score = TIER_SCORES[tier]
        if is_carb:
            # Count distinct carbapenemase determinants (case-insensitive)
            carb_genes.add(re.sub(r"^BLA", "", g.upper()))
        if score > best_score:
            best_score = score
            best_tier = tier

    n_carb = len(carb_genes)
    if n_carb >= 2:
        return "multi_carbapenemase", TIER_SCORES["multi_carbapenemase"], n_carb
    return best_tier, best_score, n_carb


def _is_present(val) -> bool:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return False
    s = str(val).strip()
    return bool(s) and s.lower() not in {"-", "nan", "none", "na"}


def mobility_rank_score(typing: pd.DataFrame) -> pd.DataFrame:
    """
    Compute mobility_score (0-1) from MOB-suite typing output.

    Base tier:
      conjugative           0.90
      mobilisable/mobilizable 0.60
      indeterminate/missing 0.35
      non-mobilisable       0.10
    Bonuses (+0.04 relaxase, +0.03 MPF, +0.03 oriT), capped at 1.0.
    """
    t = typing.copy()
    t["NUCCORE_ACC"] = t["NUCCORE_ACC"].astype(str)
    t = t.drop_duplicates("NUCCORE_ACC").set_index("NUCCORE_ACC")

    base_map = {
        "conjugative": 0.90,
        "mobilizable": 0.60,
        "mobilisable": 0.60,
        "non-mobilizable": 0.10,
        "non-mobilisable": 0.10,
    }

    raw_mob = (
        t["predicted_mobility"].astype(str).str.strip()
        if "predicted_mobility" in t.columns
        else pd.Series("", index=t.index)
    )
    mob_low = raw_mob.str.lower()
    base = mob_low.map(base_map).fillna(0.35)
    tier = np.where(mob_low.isin(base_map), mob_low.replace({
        "mobilisable": "mobilizable",
        "non-mobilisable": "non-mobilizable",
    }), "indeterminate")

    relax = t["relaxase_type(s)"].map(_is_present) if "relaxase_type(s)" in t.columns else pd.Series(False, index=t.index)
    mpf = t["mpf_type"].map(_is_present) if "mpf_type" in t.columns else pd.Series(False, index=t.index)
    orit = t["orit_type(s)"].map(_is_present) if "orit_type(s)" in t.columns else pd.Series(False, index=t.index)

    score = np.minimum(
        1.0,
        base + 0.04 * relax.astype(float) + 0.03 * mpf.astype(float) + 0.03 * orit.astype(float),
    )

    rep_col = (
        t["rep_type(s)"].fillna("").astype(str).replace({"-": "", "nan": "", "None": ""})
        if "rep_type(s)" in t.columns
        else pd.Series("", index=t.index)
    )
    pred_clean = raw_mob.replace({"nan": "", "None": ""})

    return pd.DataFrame({
        "mobility_score": score,
        "mobility_tier": tier,
        "predicted_mobility": pred_clean,
        "rep_types": rep_col,
    }, index=t.index)


def spread_score(d: pd.DataFrame, hub_ids: set[str] | None = None) -> pd.DataFrame:
    """
    Compute epidemiological spread score per lineage + hub connectivity.

    Lineage value = 0.35 * rank(n_countries) + 0.35 * rank(n_compartments) + 0.30 * rank(community_size)
    spread_score  = 0.80 * lineage_value + 0.20 * (1 if hub else 0)
    """
    hubs = hub_ids or set()
    comm = d["community"].astype(str)
    countries = (
        d["country"].fillna("").astype(str).str.strip()
        if "country" in d.columns
        else pd.Series("", index=d.index)
    )
    comps = (
        d["compartments"].fillna("").astype(str).str.strip()
        if "compartments" in d.columns
        else pd.Series("", index=d.index)
    )
    is_hub = pd.Series(d.index.isin(hubs), index=d.index, dtype=bool)

    stats = []
    for cid, idx in comm.groupby(comm, sort=False).groups.items():
        c_set = {c for c in countries.loc[idx] if c and c.lower() != "nan"}
        comp_set = set()
        for cell in comps.loc[idx]:
            for part in cell.split(","):
                p = part.strip()
                if p and p.lower() != "nan":
                    comp_set.add(p)
        stats.append({
            "community": cid,
            "community_size": int(len(idx)),
            "n_countries": int(len(c_set)),
            "n_compartments": int(len(comp_set)),
            "n_hubs": int(is_hub.loc[idx].sum()),
        })

    st = pd.DataFrame(stats).set_index("community")
    r_countries = st["n_countries"].rank(pct=True, method="average")
    r_comps = st["n_compartments"].rank(pct=True, method="average")
    r_size = st["community_size"].rank(pct=True, method="average")
    st["lineage_value"] = 0.35 * r_countries + 0.35 * r_comps + 0.30 * r_size

    out = pd.DataFrame(index=d.index)
    out["community"] = comm
    out["community_size"] = comm.map(st["community_size"]).astype(int)
    out["n_countries"] = comm.map(st["n_countries"]).astype(int)
    out["n_compartments"] = comm.map(st["n_compartments"]).astype(int)
    out["n_hubs"] = comm.map(st["n_hubs"]).astype(int)
    out["is_hub"] = is_hub
    out["spread_score"] = 0.80 * comm.map(st["lineage_value"]).astype(float) + 0.20 * is_hub.astype(float)
    return out

