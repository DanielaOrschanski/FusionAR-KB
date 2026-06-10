#!/usr/bin/env python3
"""Build processed JSON datasets for FusionAR-KB public app."""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(os.environ.get("FUSIONAR_DB_ROOT", Path(__file__).resolve().parents[2]))
OUT = Path(__file__).resolve().parents[1] / "data" / "processed"

ONCOGENES = [
    "SPOP", "RET", "MYH9", "MTOR", "MET", "MECOM", "MAPK1", "MACF1", "GNAS",
    "FGFR2", "FGFR3", "ERBB2", "EP300", "EGFR", "BRAF", "MYB", "MYC", "MYBL1",
    "ETV1", "FOXR2", "EWSR1", "FUS",
]
TUMOR_SUPR = [
    "ZBTB20", "TP53", "TBL1XR1", "SMARCA4", "SETD2", "RUNX1", "RB1", "PTEN",
    "NSD1", "NIPBL", "NF2", "NF1", "CREBBP", "CBFB", "ARID1A",
]
RTK_GENES = [
    "NTRK1", "NTRK2", "NTRK3", "ERBB2", "ALK", "EGFR", "FGFR1", "FGFR2", "FGFR3",
    "MET", "RET", "ROS1", "PDGFRA", "PDGFRB", "FLT1", "FLT3", "FLT4", "KDR",
    "KIT", "AXL", "IGF1R", "TEK", "EPHA2", "EPHA3",
]
TARGET_GENES = [
    "NTRK1", "NTRK2", "NTRK3", "ALK", "ROS1", "RET", "FGFR2", "FGFR3", "BRAF",
    "MET", "NRG1", "BCR", "EGFR", "FGFR1", "PDGFRA",
]
KINASE_GENES = [
    "ALK", "RET", "ROS1", "NTRK1", "NTRK2", "NTRK3", "FGFR1", "FGFR2", "FGFR3",
    "BRAF", "MET", "ERBB2",
]

FTR_CONFIG = {
    "melanoma": {
        "K": 12,
        "Th": 11 / 12,
        "tfb_cutoff": 11,
        "label": "Melanoma",
        "cohorts": None,
        "cancer": "Melanoma",
    },
    "thyroid_Tir446": {"K": 16, "Th": 0.125, "label": "Thyroid Tir446", "cohorts": ["Tir446"], "cancer": None},
}

LEVEL_RANK = {"A": 5, "B": 4, "C": 3, "D": 2, "E": 1}


def dump(name: str, obj: Any) -> None:
    path = OUT / f"{name}.json"
    with path.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=None, default=str)
    print(f"  wrote {path.name} ({path.stat().st_size // 1024} KB)")


def normalize_cols(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    ren = {"Cohorte": "Cohort", "confidence": "PS", "contig1": "Chr1", "contig2": "Chr2"}
    for old, new in ren.items():
        if old in df.columns and new not in df.columns:
            df = df.rename(columns={old: new})
    return df


def load_fusions() -> pd.DataFrame:
    path = ROOT / "ALL_Fusions_ES_Feb26.csv"
    df = pd.read_csv(path, low_memory=False)
    df = normalize_cols(df)
    if "Fusion" not in df.columns and {"gene1", "gene2"}.issubset(df.columns):
        df["Fusion"] = df["gene1"].astype(str) + "-" + df["gene2"].astype(str)
    df["ID"] = df["ID"].astype(str)
    df["Cohort"] = df["Cohort"].astype(str)
    df["gene1"] = df["gene1"].astype(str)
    df["gene2"] = df["gene2"].astype(str)
    df["PS"] = df["PS"].astype(str)
    df["FES"] = df.get("FES", "0").astype(str)
    df["peptide_sequence"] = df.get("peptide_sequence", ".").astype(str)
    df["has_protein"] = df["peptide_sequence"].ne(".")
    df["reported"] = df["FES"].eq("1")
    return df


def load_stats() -> pd.DataFrame:
    path = ROOT / "ALL_Stats_May26.csv"
    df = pd.read_csv(path, low_memory=False)
    df = normalize_cols(df)
    if "Cohorte" in df.columns and "Cohort" not in df.columns:
        df = df.rename(columns={"Cohorte": "Cohort"})
    df["ID"] = df["ID"].astype(str)
    df["Cohort"] = df["Cohort"].astype(str)
    if "Fusiones_conf_H" in df.columns:
        df["Fusiones_conf_H"] = pd.to_numeric(df["Fusiones_conf_H"], errors="coerce")
    if "tiempo" in df.columns:
        df["tiempo"] = pd.to_numeric(df["tiempo"], errors="coerce")
    if "evento" in df.columns:
        df["evento"] = pd.to_numeric(df["evento"], errors="coerce")
    if "MTT" in df.columns and "evento" not in df.columns:
        df["evento"] = df["MTT"].map(lambda x: 0 if x == "MET-" else (1 if pd.notna(x) else pd.NA))
    return df


def join_meta(fusions: pd.DataFrame, stats: pd.DataFrame) -> pd.DataFrame:
    meta = stats[["ID", "Cancer", "tissue"]].drop_duplicates("ID")
    drop = [c for c in ("Cancer", "tissue") if c in fusions.columns]
    base = fusions.drop(columns=drop, errors="ignore")
    return base.merge(meta, on="ID", how="left")


# --- CIViC -------------------------------------------------------------------

def parse_civic_pair(profile: str) -> tuple[str | None, str | None, str]:
    p = profile.strip()
    if p.startswith("v::"):
        gene = re.sub(r"\s+Fusion.*", "", p.replace("v::", "")).strip()
        return None, gene, "gene"
    m = re.match(r"^([A-Za-z0-9]+)::([A-Za-z0-9]+)", p)
    if m:
        return m.group(1), m.group(2), "pair"
    return None, None, "other"


def load_civic() -> pd.DataFrame:
    path = ROOT / "nightly-AcceptedClinicalEvidenceSummaries.tsv"
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df = df[df["evidence_status"] == "accepted"].copy()
    rows = []
    for _, r in df.iterrows():
        g1, g2, kind = parse_civic_pair(str(r["molecular_profile"]))
        rows.append({
            "profile": r["molecular_profile"],
            "gene1": g1,
            "gene2": g2,
            "match_kind": kind,
            "disease": r.get("disease"),
            "evidence_type": r.get("evidence_type"),
            "evidence_direction": r.get("evidence_direction"),
            "evidence_level": str(r.get("evidence_level", "")),
            "significance": r.get("significance"),
            "therapies": r.get("therapies"),
            "evidence_statement": r.get("evidence_statement"),
            "citation": r.get("citation"),
            "evidence_civic_url": r.get("evidence_civic_url"),
        })
    return pd.DataFrame(rows)


def fusion_key(g1: str, g2: str) -> str:
    return f"{g1}-{g2}"


FUSION_PAIR_RE = re.compile(r"([A-Za-z0-9._-]+)::([A-Za-z0-9._-]+)")


def load_fusion_assertions() -> pd.DataFrame:
    """CIViC accepted summaries restricted to fusion molecular profiles (R script parity)."""
    path = ROOT / "nightly-AcceptedClinicalEvidenceSummaries.tsv"
    df = pd.read_csv(path, sep="\t", low_memory=False)
    mp = df["molecular_profile"].astype(str)
    return df[mp.str.contains("fusion", case=False, na=False)].copy()


def civic_fusion_pairs(assertions: pd.DataFrame) -> pd.DataFrame:
    rows: list[tuple[str, str]] = []
    for mp in assertions["molecular_profile"].astype(str):
        m = FUSION_PAIR_RE.search(mp)
        if m:
            rows.append((m.group(1), m.group(2)))
    if not rows:
        return pd.DataFrame(columns=["fusion_gene1", "fusion_gene2"])
    return pd.DataFrame(rows, columns=["fusion_gene1", "fusion_gene2"]).drop_duplicates()


def match_civic_fusion_pairs(fusions: pd.DataFrame, pairs: pd.DataFrame) -> pd.DataFrame:
    """Match fusion events to CIViC pairs, including v::GENE and GENE::v wildcards."""
    if pairs.empty:
        return fusions.iloc[0:0].copy()
    keep = list(fusions.columns)
    wildcard_5 = pairs[pairs["fusion_gene1"] == "v"]
    wildcard_3 = pairs[pairs["fusion_gene2"] == "v"]
    specific = pairs[(pairs["fusion_gene1"] != "v") & (pairs["fusion_gene2"] != "v")]
    parts: list[pd.DataFrame] = []
    if not specific.empty:
        parts.append(
            fusions.merge(
                specific,
                left_on=["gene1", "gene2"],
                right_on=["fusion_gene1", "fusion_gene2"],
                how="inner",
            )
        )
    if not wildcard_3.empty:
        parts.append(
            fusions.merge(wildcard_3, left_on=["gene1"], right_on=["fusion_gene1"], how="inner")
        )
    if not wildcard_5.empty:
        parts.append(
            fusions.merge(wildcard_5, left_on=["gene2"], right_on=["fusion_gene2"], how="inner")
        )
    if not parts:
        return fusions.iloc[0:0].copy()
    return pd.concat(parts, ignore_index=True)[keep].drop_duplicates()


def _matched_sample_ids(fusions: pd.DataFrame, assertions: pd.DataFrame) -> set[str]:
    pairs = civic_fusion_pairs(assertions)
    matches = match_civic_fusion_pairs(fusions, pairs)
    if matches.empty:
        return set()
    return set(matches["ID"].astype(str).unique())


def unique_patient_count(sample_ids: set[str], stats: pd.DataFrame) -> int:
    if not sample_ids:
        return 0
    if "PatientID" not in stats.columns:
        return len(sample_ids)
    pids = stats.loc[stats["ID"].astype(str).isin(sample_ids), "PatientID"].dropna().astype(str)
    return int(pids.nunique())


def compute_clinical_benefit(fusions: pd.DataFrame, stats: pd.DataFrame) -> dict[str, int]:
    """Unique patients with fusions matching CIViC therapeutic/diagnostic/prognostic evidence."""
    assertions = load_fusion_assertions()
    treat = assertions[assertions["therapies"].astype(str).str.strip().ne("")]
    ids_treat = _matched_sample_ids(fusions, treat)
    ids_diag = _matched_sample_ids(fusions, assertions[assertions["evidence_type"] == "Diagnostic"])
    ids_prog = _matched_sample_ids(fusions, assertions[assertions["evidence_type"] == "Prognostic"])
    ids_all = ids_treat | ids_diag | ids_prog
    return {
        "therapeutic_patients": unique_patient_count(ids_treat, stats),
        "diagnostic_patients": unique_patient_count(ids_diag, stats),
        "prognostic_patients": unique_patient_count(ids_prog, stats),
        "clinical_benefit_patients": unique_patient_count(ids_all, stats),
        "therapeutic_samples": len(ids_treat),
        "diagnostic_samples": len(ids_diag),
        "prognostic_samples": len(ids_prog),
        "clinical_benefit_samples": len(ids_all),
    }


def build_clinical_index(fusions: pd.DataFrame, civic: pd.DataFrame) -> dict[str, Any]:
    pairs = fusions[["gene1", "gene2"]].drop_duplicates()
    pair_keys = {fusion_key(r.gene1, r.gene2) for r in pairs.itertuples()}
    genes = set(pairs["gene1"]) | set(pairs["gene2"])

    index: dict[str, dict] = {}
    for key in pair_keys:
        g1, g2 = key.split("-", 1)
        index[key] = {"gene1": g1, "gene2": g2, "evidence": [], "flags": {
            "has_clinical": False, "diagnostic": False, "prognostic": False,
            "therapeutic": False, "best_level": None,
        }}

    civic_support = civic[civic["evidence_direction"] == "Supports"]

    for _, ev in civic_support.iterrows():
        targets = []
        if ev["match_kind"] == "pair" and ev["gene1"] and ev["gene2"]:
            k = fusion_key(ev["gene1"], ev["gene2"])
            if k in index:
                targets.append(k)
            k2 = fusion_key(ev["gene2"], ev["gene1"])
            if k2 in index:
                targets.append(k2)
        elif ev["match_kind"] == "gene" and ev["gene2"]:
            g = ev["gene2"]
            for k, v in index.items():
                if g in (v["gene1"], v["gene2"]):
                    targets.append(k)
        for k in set(targets):
            stmt = str(ev["evidence_statement"] or "")
            if len(stmt) > 400:
                stmt = stmt[:397] + "..."
            entry = {
                "type": ev["evidence_type"],
                "disease": ev["disease"],
                "level": ev["evidence_level"],
                "significance": ev["significance"],
                "therapies": ev["therapies"],
                "statement": stmt,
                "citation": ev["citation"],
                "url": ev["evidence_civic_url"],
            }
            index[k]["evidence"].append(entry)
            f = index[k]["flags"]
            f["has_clinical"] = True
            et = str(ev["evidence_type"]).lower()
            if et == "diagnostic":
                f["diagnostic"] = True
            elif et == "prognostic":
                f["prognostic"] = True
            elif et == "predictive":
                f["therapeutic"] = True
            lvl = str(ev["evidence_level"])[:1]
            if lvl in LEVEL_RANK:
                if f["best_level"] is None or LEVEL_RANK[lvl] > LEVEL_RANK.get(f["best_level"], 0):
                    f["best_level"] = lvl

    return index


# --- Aggregations ------------------------------------------------------------

def kinase_status(dom: str) -> str:
    if pd.isna(dom) or dom in (".", "-", ""):
        return "No kinase domain"
    if "Protein_kinase_domain(100%)" in str(dom):
        return "Kinase domain (100%)"
    if "Protein_kinase_domain" in str(dom):
        return "Kinase domain (<100%)"
    return "No kinase domain"


def _ordered_groups(series: pd.Series, totals: pd.Series) -> list:
    order = totals.sort_values(ascending=False).index.tolist()
    return [g for g in order if g in set(series)]


def build_gene_interest(fusions: pd.DataFrame, group_col: str) -> list[dict]:
    total = fusions.groupby(group_col).size().reset_index(name="total")
    tmp = fusions.copy()
    tmp["Oncogenes"] = tmp.apply(lambda r: r["gene1"] in ONCOGENES or r["gene2"] in ONCOGENES, axis=1)
    tmp["TumorSupressor"] = tmp.apply(lambda r: r["gene1"] in TUMOR_SUPR or r["gene2"] in TUMOR_SUPR, axis=1)
    tmp["RTK"] = tmp.apply(lambda r: r["gene1"] in RTK_GENES or r["gene2"] in RTK_GENES, axis=1)
    rows = []
    for label, col in [("Oncogenes", "Oncogenes"), ("TumorSupressor", "TumorSupressor"), ("RTK", "RTK")]:
        c = tmp[tmp[col]].groupby(group_col).size().reset_index(name="n")
        c = c.merge(total, on=group_col)
        c["percent"] = 100 * c["n"] / c["total"]
        c["group_label"] = label
        c = c.rename(columns={group_col: "group"})
        rows.extend(c.to_dict(orient="records"))
    return rows


def build_kinase_percentage(high: pd.DataFrame, group_col: str) -> list[dict]:
    df = high.copy()
    df["Kinase_Status"] = df["retained_protein_domains"].map(
        lambda d: "Kinase domain" if isinstance(d, str) and "Protein_kinase_domain" in d else "Other"
    )
    counts = df.groupby([group_col, "Kinase_Status"]).size().reset_index(name="Fusions")
    totals = counts.groupby(group_col)["Fusions"].sum().reset_index(name="Total")
    out = counts.merge(totals, on=group_col)
    out["Percent"] = 100 * out["Fusions"] / out["Total"]
    out = out.rename(columns={group_col: "group"})
    return out.to_dict(orient="records")


def build_kinase_retention(high: pd.DataFrame, group_col: str) -> list[dict]:
    df = high.copy()
    df["Kinase_Status"] = df["retained_protein_domains"].map(kinase_status)
    df = df[df["Kinase_Status"] != "No kinase domain"]
    counts = df.groupby([group_col, "Kinase_Status"]).size().reset_index(name="Fusions")
    totals = high.groupby(group_col).size().reset_index(name="Total")
    out = counts.merge(totals, on=group_col)
    out["Percent"] = 100 * out["Fusions"] / out["Total"]
    out = out.rename(columns={group_col: "group"})
    return out.to_dict(orient="records")


def build_clinical_counts(fusions: pd.DataFrame, clinical: dict, group_col: str) -> list[dict]:
    rows = []
    for grp in sorted(fusions[group_col].dropna().unique()):
        sub = fusions[fusions[group_col] == grp]
        keys = {fusion_key(r.gene1, r.gene2) for r in sub.drop_duplicates(["gene1", "gene2"]).itertuples()}
        n_unique = len(keys)
        n_clin = n_diag = n_prog = n_ther = 0
        for k in keys:
            fl = clinical.get(k, {}).get("flags", {})
            if fl.get("has_clinical"):
                n_clin += 1
            if fl.get("diagnostic"):
                n_diag += 1
            if fl.get("prognostic"):
                n_prog += 1
            if fl.get("therapeutic"):
                n_ther += 1
        denom = max(n_unique, 1)
        rows.append({
            "group": grp,
            "unique_fusions": n_unique,
            "clinical_fusions": n_clin,
            "percent": round(100 * n_clin / denom, 2),
            "diagnostic": n_diag,
            "prognostic": n_prog,
            "therapeutic": n_ther,
            "diagnostic_pct": round(100 * n_diag / denom, 2),
            "prognostic_pct": round(100 * n_prog / denom, 2),
            "therapeutic_pct": round(100 * n_ther / denom, 2),
        })
    return rows


def build_target_heatmap_matrix(fusions: pd.DataFrame, group_col: str) -> dict:
    high = fusions[fusions["PS"] == "high"]
    groups = sorted(high[group_col].dropna().unique().tolist())
    genes = TARGET_GENES
    z = []
    for grp in groups:
        sub = high[high[group_col] == grp]
        z.append([
            int(((sub["gene1"] == g) | (sub["gene2"] == g)).sum())
            for g in genes
        ])
    return {"groups": groups, "genes": genes, "z": z}


def build_group_bundle(fusions: pd.DataFrame, stats: pd.DataFrame, clinical: dict, group_col: str) -> dict:
    high = fusions[fusions["PS"] == "high"]
    tfb_box = {}
    if "Fusiones_conf_H" in stats.columns and group_col in stats.columns:
        g = stats.groupby([group_col, "ID"])["Fusiones_conf_H"].first().reset_index()
        for grp, sub in g.groupby(group_col):
            tfb_box[str(grp)] = sub["Fusiones_conf_H"].dropna().tolist()

    def count_col(df: pd.DataFrame, mask=None):
        d = df if mask is None else df[mask]
        c = d.groupby(group_col).size().reset_index(name="n")
        return c.rename(columns={group_col: "group"}).to_dict(orient="records")

    peptide = high["peptide_sequence"].astype(str)
    protein_coding = peptide.ne(".")
    non_coding = peptide.eq(".")

    return {
        "high_counts": count_col(high),
        "coding_counts": count_col(high, protein_coding),
        "non_coding_counts": count_col(high, non_coding),
        "gene_interest": build_gene_interest(fusions, group_col),
        "kinase_percentage": build_kinase_percentage(high, group_col),
        "kinase_retention": build_kinase_retention(high, group_col),
        "clinical_counts": build_clinical_counts(fusions, clinical, group_col),
        "target_heatmap": build_target_heatmap_matrix(fusions, group_col),
        "tfb_box": tfb_box,
    }


def build_dashboard(fusions: pd.DataFrame, stats: pd.DataFrame, clinical: dict) -> dict:
    cohort_samples = stats.groupby("Cohort")["ID"].nunique().reset_index(name="samples")
    cancer_cohort = (
        stats.drop_duplicates(["Cancer", "Cohort", "ID"])
        .groupby(["Cancer", "Cohort"])["ID"].nunique().reset_index(name="n")
    )

    ev_types = {"Diagnostic": 0, "Prognostic": 0, "Therapeutic": 0}
    for v in clinical.values():
        fl = v.get("flags", {})
        if fl.get("diagnostic"):
            ev_types["Diagnostic"] += 1
        if fl.get("prognostic"):
            ev_types["Prognostic"] += 1
        if fl.get("therapeutic"):
            ev_types["Therapeutic"] += 1

    benefit = compute_clinical_benefit(fusions, stats)
    unique_pairs = int(fusions[["gene1", "gene2"]].drop_duplicates().shape[0])
    return {
        "kpis": {
            "samples": int(stats["ID"].nunique()),
            "fusions": int(len(fusions)),
            "unique_fusion_pairs": unique_pairs,
            "cohorts": int(stats["Cohort"].nunique()),
            "cancer_types": int(stats["Cancer"].dropna().nunique()),
            "clinical_fusion_pairs": sum(1 for v in clinical.values() if v["flags"]["has_clinical"]),
            **benefit,
        },
        "cohort_pie": cohort_samples.to_dict(orient="records"),
        "cancer_stacked": cancer_cohort.to_dict(orient="records"),
        "clinical_evidence_types": ev_types,
        "by_group": {
            "Cohort": build_group_bundle(fusions, stats, clinical, "Cohort"),
            "Cancer": build_group_bundle(fusions, stats, clinical, "Cancer"),
        },
    }


TISSUE_TUMOR = {"Tumoral", "Tumor", "Thyroid", "TEJIDO COMPLETO", "ORGANOIDE"}
TISSUE_NORMAL = {"Control", "Normal", "Lung adjacent normal"}
FTR_TH_DEFAULT = 0.5


def prepare_survival_frame(st: pd.DataFrame) -> tuple[pd.DataFrame, str | None]:
    st = st.copy()
    st["TFB"] = pd.to_numeric(st.get("Fusiones_conf_H"), errors="coerce")

    if "tiempo" in st.columns and "evento" in st.columns:
        st["tiempo"] = pd.to_numeric(st["tiempo"], errors="coerce")
        st["evento"] = pd.to_numeric(st["evento"], errors="coerce")
        df = st.dropna(subset=["TFB", "tiempo", "evento"])
        if len(df) >= 10:
            return df, "time/event"

    tcol, ecol = "OS_time(months)", "OS(0=_dead__1_=_alive)"
    if tcol in st.columns and ecol in st.columns:
        st["tiempo"] = pd.to_numeric(st[tcol], errors="coerce")
        raw = pd.to_numeric(st[ecol], errors="coerce")
        st["evento"] = raw.map(lambda x: 1 if x == 0 else (0 if x == 1 else pd.NA))
        df = st.dropna(subset=["TFB", "tiempo", "evento"])
        if len(df) >= 10:
            return df, "OS (months)"

    return pd.DataFrame(), None


def detect_survival_endpoints(st: pd.DataFrame, min_n: int = 10) -> list[str]:
    """Survival/time-event columns with enough paired samples to run Kaplan–Meier."""
    st = st.drop_duplicates("ID").copy()
    st["TFB"] = pd.to_numeric(st.get("Fusiones_conf_H"), errors="coerce")
    found: list[str] = []

    if "tiempo" in st.columns and "evento" in st.columns:
        sub = st.copy()
        sub["tiempo"] = pd.to_numeric(sub["tiempo"], errors="coerce")
        sub["evento"] = pd.to_numeric(sub["evento"], errors="coerce")
        n = int(sub.dropna(subset=["TFB", "tiempo", "evento"]).shape[0])
        if n >= min_n:
            found.append("OS (time/event)")

    tcol, ecol = "OS_time(months)", "OS(0=_dead__1_=_alive)"
    if tcol in st.columns and ecol in st.columns:
        sub = st.copy()
        sub["tiempo"] = pd.to_numeric(sub[tcol], errors="coerce")
        raw = pd.to_numeric(sub[ecol], errors="coerce")
        sub["evento"] = raw.map(lambda x: 1 if x == 0 else (0 if x == 1 else pd.NA))
        n = int(sub.dropna(subset=["TFB", "tiempo", "evento"]).shape[0])
        if n >= min_n and not any("OS" in x for x in found):
            found.append("OS (months)")

    if "PFS_months" in st.columns and "PFS(0=progress__1=no)" in st.columns:
        sub = st.copy()
        sub["tiempo"] = pd.to_numeric(sub["PFS_months"], errors="coerce")
        raw = pd.to_numeric(sub["PFS(0=progress__1=no)"], errors="coerce")
        sub["evento"] = raw.map(lambda x: 1 if x == 0 else (0 if x == 1 else pd.NA))
        n = int(sub.dropna(subset=["TFB", "tiempo", "evento"]).shape[0])
        if n >= min_n:
            found.append("PFS")

    if "DSS_time(months)" in st.columns and "OS(0=_dead__1_=_alive)" in st.columns:
        sub = st.copy()
        sub["tiempo"] = pd.to_numeric(sub["DSS_time(months)"], errors="coerce")
        raw = pd.to_numeric(sub["OS(0=_dead__1_=_alive)"], errors="coerce")
        sub["evento"] = raw.map(lambda x: 1 if x == 0 else (0 if x == 1 else pd.NA))
        n = int(sub.dropna(subset=["TFB", "tiempo", "evento"]).shape[0])
        if n >= min_n:
            found.append("DSS")

    if "MTT" in st.columns:
        n = int(st["MTT"].notna().sum())
        if n >= min_n:
            found.append("metastasis (MTT, no KM curve)")

    return found


def learn_significant_tfb_cutoff(df: pd.DataFrame, min_frac: float = 0.2) -> dict[str, Any] | None:
    """Find TFB cutoff with best log-rank p among 20–80% group-size constraints."""
    df = df.dropna(subset=["TFB", "tiempo", "evento"])
    n = len(df)
    if n < 10:
        return None
    min_n = max(5, int(min_frac * n))
    max_n = int(0.8 * n)
    best: dict[str, Any] | None = None
    try:
        from lifelines.statistics import logrank_test
    except ImportError:
        return None

    for c in sorted({int(x) for x in df["TFB"].unique()}):
        grp = df["TFB"].map(lambda x: "HIGH" if x > c else "LOW")
        lo, hi = df[grp == "LOW"], df[grp == "HIGH"]
        if len(lo) < min_n or len(hi) < min_n or len(lo) > max_n or len(hi) > max_n:
            continue
        p = float(logrank_test(lo["tiempo"], hi["tiempo"], lo["evento"], hi["evento"]).p_value)
        if best is None or p < best["p"]:
            best = {"tfb_cut": c, "p": p, "n_low": int(len(lo)), "n_high": int(len(hi))}
    return best


def run_ftr_km(df: pd.DataFrame, K: int, Th: float, tfb_cutoff: int | float | None = None) -> dict[str, Any]:
    df = df.dropna(subset=["TFB", "tiempo", "evento"]).copy()
    df["FTR"] = df["TFB"].clip(upper=K) / K
    df["risk"] = df["FTR"].map(lambda x: "HIGH" if x > Th else "LOW")
    km: list[dict] = []
    pval: float | None = None
    try:
        from lifelines import KaplanMeierFitter
        from lifelines.statistics import logrank_test

        for grp in ["LOW", "HIGH"]:
            g = df[df["risk"] == grp]
            if len(g) < 2:
                continue
            kmf = KaplanMeierFitter()
            kmf.fit(g["tiempo"], g["evento"], label=grp)
            for t, s in zip(kmf.survival_function_.index, kmf.survival_function_.iloc[:, 0]):
                km.append({"time": float(t), "survival": float(s), "group": grp})
        lo, hi = df[df["risk"] == "LOW"], df[df["risk"] == "HIGH"]
        if len(lo) >= 5 and len(hi) >= 5:
            pval = float(logrank_test(lo["tiempo"], hi["tiempo"], lo["evento"], hi["evento"]).p_value)
    except Exception:
        pass

    cut = tfb_cutoff if tfb_cutoff is not None else round(Th * K, 4)
    return {
        "n": int(len(df)),
        "K": int(K),
        "Th": float(Th),
        "tfb_cutoff": float(cut),
        "tfb_equiv_high": float(cut),
        "risk_counts": {k: int(v) for k, v in df["risk"].value_counts().to_dict().items()},
        "km_curves": km,
        "logrank_p": pval,
    }


def run_tfb_cutoff_km(df: pd.DataFrame, cutoff: float) -> dict[str, Any]:
    """Kaplan–Meier split by TFB > cutoff vs ≤ cutoff."""
    df = df.dropna(subset=["TFB", "tiempo", "evento"]).copy()
    df["risk"] = df["TFB"].map(lambda x: "HIGH" if x > cutoff else "LOW")
    km: list[dict] = []
    pval: float | None = None
    try:
        from lifelines import KaplanMeierFitter
        from lifelines.statistics import logrank_test

        for grp in ["LOW", "HIGH"]:
            g = df[df["risk"] == grp]
            if len(g) < 2:
                continue
            kmf = KaplanMeierFitter()
            kmf.fit(g["tiempo"], g["evento"], label=grp)
            for t, s in zip(kmf.survival_function_.index, kmf.survival_function_.iloc[:, 0]):
                km.append({"time": float(t), "survival": float(s), "group": grp})
        lo, hi = df[df["risk"] == "LOW"], df[df["risk"] == "HIGH"]
        if len(lo) >= 3 and len(hi) >= 3:
            pval = float(logrank_test(lo["tiempo"], hi["tiempo"], lo["evento"], hi["evento"]).p_value)
    except Exception:
        pass
    return {
        "n": int(len(df)),
        "cutoff": float(cutoff),
        "risk_counts": {k: int(v) for k, v in df["risk"].value_counts().to_dict().items()},
        "km_curves": km,
        "logrank_p": pval,
        "significant": pval is not None and pval < 0.05,
    }


def collect_ftr_examples(by_cohort: dict[str, Any]) -> list[dict[str, Any]]:
    examples: list[dict[str, Any]] = []
    for cohort, bundle in by_cohort.get("models", {}).items():
        for tissue, model in bundle.get("by_tissue", {}).items():
            p = model.get("logrank_p")
            if p is not None and p < 0.05 and model.get("km_curves"):
                examples.append({
                    "cohort": cohort,
                    "tissue": tissue,
                    **model,
                })
    examples.sort(key=lambda x: x.get("logrank_p") or 1)
    return examples


def build_ftr_explore(stats: pd.DataFrame, fusions: pd.DataFrame) -> dict[str, Any]:
    """Per-cohort sample records for interactive FTR explorer."""
    out: dict[str, Any] = {}
    fields_by_cohort: dict[str, list[str]] = {}
    for cohort in sorted(stats["Cohort"].dropna().unique()):
        st = stats[stats["Cohort"] == cohort].drop_duplicates("ID")
        fu = fusions[fusions["Cohort"] == cohort]
        ps_high = fu[fu["PS"] == "high"].groupby("ID").size()
        event_n = fu.groupby("ID").size()
        meta_fields = discover_metadata_fields(st)
        fields_by_cohort[str(cohort)] = meta_fields
        samples: list[dict] = []
        for _, row in st.iterrows():
            sid = str(row["ID"])
            tfb = pd.to_numeric(row.get("Fusiones_conf_H"), errors="coerce")
            rec: dict[str, Any] = {
                "id": sid,
                "tfb": float(tfb) if pd.notna(tfb) else None,
                "events": int(event_n.get(sid, 0)),
                "ps_high": int(ps_high.get(sid, 0)),
            }
            if "tiempo" in row and pd.notna(row.get("tiempo")):
                rec["time"] = float(row["tiempo"])
                rec["event"] = int(row["evento"]) if pd.notna(row.get("evento")) else None
            elif "OS_time(months)" in row.index:
                rec["time"] = float(pd.to_numeric(row.get("OS_time(months)"), errors="coerce") or 0)
                alive = pd.to_numeric(row.get("OS(0=_dead__1_=_alive)"), errors="coerce")
                rec["event"] = 1 if alive == 0 else (0 if alive == 1 else None)
            for f in meta_fields:
                rec[f"meta_{f}"] = _group_label(row.get(f))
            samples.append(rec)
        tfb_vals = [s["tfb"] for s in samples if s.get("tfb") is not None]
        ps_vals = [s["ps_high"] for s in samples]
        tfb_s = pd.Series(tfb_vals)
        out[str(cohort)] = {
            "samples": samples,
            "metadata_fields": meta_fields,
            "survival_endpoints": detect_survival_endpoints(st),
            "tfb_quartiles": {
                "q1": float(tfb_s.quantile(0.25)) if len(tfb_s) else None,
                "median": float(tfb_s.median()) if len(tfb_s) else None,
                "q3": float(tfb_s.quantile(0.75)) if len(tfb_s) else None,
                "mean": float(tfb_s.mean()) if len(tfb_s) else None,
            },
            "ps_high_total": int(sum(ps_vals)),
        }
    return out


def build_ftr_model(df: pd.DataFrame, Th: float = FTR_TH_DEFAULT) -> dict[str, Any] | None:
    learned = learn_significant_tfb_cutoff(df)
    if not learned:
        return None
    c = int(learned["tfb_cut"])
    K = max(2 * c, 1)
    out = run_ftr_km(df, K=K, Th=Th, tfb_cutoff=c)
    out["learned_p_at_cutoff"] = learned["p"]
    out["description"] = (
        f"TFB cutoff={c} (FTR>{Th} ↔ TFB>{c}) · K={K}=2×cutoff · "
        f"log-rank p={learned['p']:.4g} at discovery"
    )
    return out


def load_melanoma_survival() -> pd.DataFrame:
    path = ROOT / "Melanoma_TFB_TCR.csv"
    if not path.exists():
        return pd.DataFrame()
    raw = pd.read_csv(path, low_memory=False)
    st = raw.copy()
    st["TFB"] = pd.to_numeric(st["TFB"], errors="coerce")
    st["tiempo"] = pd.to_numeric(st["OS"].astype(str).str.replace(",", "."), errors="coerce")
    ls = st["LS"].astype(str).str.lower().str.strip() if "LS" in st.columns else pd.Series(dtype=str)
    st["evento"] = ls.map(lambda x: 1 if x == "dead" else (0 if x == "alive" else pd.NA))
    return st.dropna(subset=["TFB", "tiempo", "evento"])


def build_ftr_by_cohort(stats: pd.DataFrame) -> dict:
    if "Cohorte" in stats.columns and "Cohort" not in stats.columns:
        stats = stats.rename(columns={"Cohorte": "Cohort"})

    all_cohorts = sorted(stats["Cohort"].dropna().unique().tolist())
    if "Melanoma" not in all_cohorts:
        all_cohorts.append("Melanoma")
        all_cohorts.sort()

    out: dict[str, Any] = {"cohorts": all_cohorts, "models": {}, "unavailable": {}}

    for cohort in all_cohorts:
        if cohort == "Melanoma":
            surv = load_melanoma_survival()
            if surv.empty:
                out["unavailable"][cohort] = "Melanoma_TFB_TCR.csv has no OS/survival status data"
                continue
            cfg = FTR_CONFIG["melanoma"]
            K, Th = int(cfg["K"]), float(cfg["Th"])
            model = run_ftr_km(surv, K=K, Th=Th, tfb_cutoff=int(cfg.get("tfb_cutoff", 11)))
            model["description"] = cfg.get("description", f"Melanoma literature K={K}, Th={Th}")
            model["survival_endpoint"] = "OS (Melanoma_TFB_TCR.csv)"
            out["models"][cohort] = {
                "tissues_available": [],
                "tissue_options": ["all"],
                "by_tissue": {"all": model},
            }
            continue

        st = stats[stats["Cohort"] == cohort].copy()
        tissues = sorted({str(t) for t in st["tissue"].dropna().unique()})
        has_tumor = any(t in TISSUE_TUMOR for t in tissues)
        has_normal = any(t in TISSUE_NORMAL for t in tissues)
        tissue_opts = ["all"]
        if has_tumor:
            tissue_opts.append("tumor")
        if has_normal:
            tissue_opts.append("normal")

        models: dict[str, Any] = {}
        endpoints: dict[str, str] = {}
        for tkey in tissue_opts:
            sub = st.copy()
            if tkey == "tumor":
                sub = sub[sub["tissue"].astype(str).isin(TISSUE_TUMOR)]
            elif tkey == "normal":
                sub = sub[sub["tissue"].astype(str).isin(TISSUE_NORMAL)]
            surv, ep = prepare_survival_frame(sub)
            if surv.empty:
                continue
            if cohort == "Tir446" and tkey in ("all", "tumor"):
                cfg = FTR_CONFIG["thyroid_Tir446"]
                K, Th = int(cfg["K"]), float(cfg["Th"])
                m = run_ftr_km(surv, K=K, Th=Th, tfb_cutoff=round(Th * K, 2))
                m["description"] = cfg.get("description", f"Tir446 calibrated K={K}, Th={Th}")
            else:
                m = build_ftr_model(surv, Th=FTR_TH_DEFAULT)
            if m:
                m["survival_endpoint"] = ep or "unknown"
                models[tkey] = m
                endpoints[tkey] = ep or "unknown"

        if models:
            out["models"][cohort] = {
                "tissues_available": tissues,
                "tissue_options": list(models.keys()),
                "by_tissue": models,
                "endpoints": endpoints,
            }
        else:
            out["unavailable"][cohort] = (
                "No survival data (time/event or OS columns) in ALL_Stats for this cohort"
            )

    return out


def save_fusions_lite(fusions: pd.DataFrame) -> None:
    cols = [
        "ID", "Cohort", "Cancer", "tissue", "gene1", "gene2", "Fusion", "PS", "FES",
        "breakpoint1", "breakpoint2", "transcript_id1", "transcript_id2",
        "peptide_sequence", "retained_protein_domains", "has_protein", "reported",
        "gene_id1", "gene_id2", "direction1", "direction2", "site1", "site2",
        "display_contig1", "display_contig2", "Chr1", "Chr2", "reading_frame",
        "split_reads1", "split_reads2", "discordant_mates", "BES1", "BES2",
    ]
    lite = fusions[[c for c in cols if c in fusions.columns]]
    path = OUT / "fusions_lite.parquet"
    lite.to_parquet(path, index=False)
    print(f"  wrote {path.name} ({path.stat().st_size // 1024} KB)")


def build_exons_cache(fusions: pd.DataFrame) -> None:
    exons_rdata = Path("/home/daniela-orschanski/Documentos/FusionAR-DB-tools/exons-arriba.RData")
    out = OUT / "exons_lite.parquet"
    if not exons_rdata.exists():
        print(f"  skip exons_lite (missing {exons_rdata})")
        return
    try:
        import pyreadr
    except ImportError:
        print("  skip exons_lite (pyreadr not installed)")
        return
    genes = set(fusions["gene1"].astype(str)) | set(fusions["gene2"].astype(str))
    ex = pyreadr.read_r(str(exons_rdata))["exons"]
    sub = ex[ex["geneName"].isin(genes)]
    sub.to_parquet(out, index=False)
    print(f"  wrote {out.name} ({out.stat().st_size // 1024 // 1024} MB, {len(sub)} rows)")


def build_fusion_catalog(fusions: pd.DataFrame, clinical: dict) -> list[dict]:
    agg = (
        fusions.groupby(["gene1", "gene2", "Fusion"])
        .agg(
            n_events=("ID", "count"),
            n_samples=("ID", "nunique"),
            cohorts=("Cohort", lambda x: sorted(x.unique().tolist())),
            cancers=("Cancer", lambda x: sorted([c for c in x.dropna().unique() if c])),
            ps_high_pct=("PS", lambda x: round(100 * (x == "high").mean(), 1)),
            fes_reported=("FES", lambda x: (x == "1").any()),
            has_protein=("has_protein", "any"),
        )
        .reset_index()
    )
    rep = (
        fusions[fusions["has_protein"]]
        .groupby(["gene1", "gene2"])
        .agg(
            transcript_id1=("transcript_id1", lambda x: x.mode().iloc[0] if len(x.mode()) else ""),
            transcript_id2=("transcript_id2", lambda x: x.mode().iloc[0] if len(x.mode()) else ""),
            breakpoint1=("breakpoint1", lambda x: int(x.mode().iloc[0]) if len(x.mode()) else None),
            breakpoint2=("breakpoint2", lambda x: int(x.mode().iloc[0]) if len(x.mode()) else ""),
            peptide_sequence=("peptide_sequence", lambda x: x.mode().iloc[0] if len(x.mode()) else "."),
            retained_domains=("retained_protein_domains", lambda x: x.mode().iloc[0] if len(x.mode()) else "."),
        )
        .reset_index()
    )
    agg = agg.merge(rep, on=["gene1", "gene2"], how="left")
    catalog = []
    for r in agg.itertuples():
        key = fusion_key(r.gene1, r.gene2)
        clin = clinical.get(key, {"flags": {}, "evidence": []})
        fl = clin["flags"]
        badge = "None"
        if fl.get("has_clinical"):
            parts = []
            if fl.get("therapeutic"):
                parts.append("Therapeutic")
            if fl.get("diagnostic"):
                parts.append("Diagnostic")
            if fl.get("prognostic"):
                parts.append("Prognostic")
            badge = "Multiple" if len(parts) > 1 else (parts[0] if parts else "Clinical")
        catalog.append({
            "fusion": r.Fusion,
            "gene1": r.gene1,
            "gene2": r.gene2,
            "n_events": int(r.n_events),
            "n_samples": int(r.n_samples),
            "cohorts": r.cohorts,
            "cancers": r.cancers,
            "ps_high_pct": r.ps_high_pct,
            "fes_reported": bool(r.fes_reported),
            "has_protein": bool(r.has_protein),
            "clinical_badge": badge,
            "clinical_level": fl.get("best_level"),
            "transcript_id1": getattr(r, "transcript_id1", None),
            "transcript_id2": getattr(r, "transcript_id2", None),
            "breakpoint1": getattr(r, "breakpoint1", None),
            "breakpoint2": getattr(r, "breakpoint2", None),
            "peptide_sequence": getattr(r, "peptide_sequence", "."),
            "retained_domains": getattr(r, "retained_domains", "."),
            "n_evidence": len(clin.get("evidence", [])),
        })
    catalog.sort(key=lambda x: (-x["n_events"], x["fusion"]))
    return catalog


def build_isoforms(fusions: pd.DataFrame) -> dict[str, Any]:
    genes5 = sorted(fusions["gene1"].unique().tolist())
    genes3 = sorted(fusions["gene2"].unique().tolist())
    return {"genes5": genes5, "genes3": genes3}


def isoform_detail(fusions: pd.DataFrame, g5: str, g3: str) -> dict:
    sub = fusions[(fusions["gene1"] == g5) & (fusions["gene2"] == g3)]
    if sub.empty:
        return {"empty": True}
    bp5 = sub.groupby(["transcript_id1", "breakpoint1"]).size().reset_index(name="n")
    bp3 = sub.groupby(["transcript_id2", "breakpoint2"]).size().reset_index(name="n")
    return {
        "empty": False,
        "gene5": g5,
        "gene3": g3,
        "n_events": int(len(sub)),
        "n_samples": int(sub["ID"].nunique()),
        "cohorts": sorted(sub["Cohort"].unique().tolist()),
        "cancers": sorted([c for c in sub["Cancer"].dropna().unique() if c]),
        "novel": not sub["FES"].eq("1").any(),
        "protein_fusions": int(sub["has_protein"].sum()),
        "iso5": bp5.to_dict(orient="records"),
        "iso3": bp3.to_dict(orient="records"),
    }


def compute_ftr(stats: pd.DataFrame, key: str, cfg: dict) -> dict:
    if key == "melanoma":
        df = load_melanoma_survival()
        if df.empty:
            return {"key": key, "empty": True}
    else:
        df = stats.copy()
        if cfg.get("cohorts"):
            df = df[df["Cohort"].isin(cfg["cohorts"])]
        elif cfg.get("cancer"):
            df = df[df["Cancer"] == cfg["cancer"]]
        surv, _ = prepare_survival_frame(df)
        df = surv
        if df.empty:
            return {"key": key, "empty": True}

    K, Th = int(cfg["K"]), float(cfg["Th"])
    tfb_cut = cfg.get("tfb_cutoff", round(Th * K, 2))
    out = run_ftr_km(df, K=K, Th=Th, tfb_cutoff=tfb_cut)
    dist = (df["TFB"].clip(upper=K) / K).describe().to_dict()
    cut_label = int(tfb_cut) if float(tfb_cut).is_integer() else tfb_cut
    return {
        "key": key,
        "label": cfg["label"],
        "K": out["K"],
        "Th": out["Th"],
        "description": cfg.get(
            "description",
            f"FTR = min(TFB,K)/K; High if TFB > {cut_label} (K={K}, Th={Th:.4g})",
        ),
        "n": out["n"],
        "tfb_cutoff": out["tfb_cutoff"],
        "ftr_distribution": {k: float(v) if pd.notna(v) else None for k, v in dist.items()},
        "risk_counts": out["risk_counts"],
        "km_curves": out["km_curves"],
        "logrank_p": out["logrank_p"],
        "tfb_equiv_high": out["tfb_equiv_high"],
    }


def build_cohorts(fusions: pd.DataFrame, stats: pd.DataFrame, clinical: dict) -> list[dict]:
    rows = []
    for cohort in sorted(stats["Cohort"].dropna().unique()):
        st = stats[stats["Cohort"] == cohort]
        fu = fusions[fusions["Cohort"] == cohort]
        keys = {fusion_key(r.gene1, r.gene2) for r in fu.drop_duplicates(["gene1", "gene2"]).itertuples()}
        n_diag = n_prog = n_ther = n_clin = 0
        for k in keys:
            fl = clinical.get(k, {}).get("flags", {})
            if fl.get("has_clinical"):
                n_clin += 1
            if fl.get("diagnostic"):
                n_diag += 1
            if fl.get("prognostic"):
                n_prog += 1
            if fl.get("therapeutic"):
                n_ther += 1
        rows.append({
            "cohort": cohort,
            "cancer": st["Cancer"].mode().iloc[0] if len(st["Cancer"].mode()) else None,
            "n_samples": int(st["ID"].nunique()),
            "n_fusions": int(len(fu)),
            "unique_fusions": len(keys),
            "clinical_fusions": n_clin,
            "diagnostic_fusions": n_diag,
            "prognostic_fusions": n_prog,
            "therapeutic_fusions": n_ther,
            "ps_high": int((fu["PS"] == "high").sum()),
            "mean_tfb": float(st["Fusiones_conf_H"].mean()) if "Fusiones_conf_H" in st.columns else None,
        })
    return rows


def _cohort_clinical_evidence(keys: set[str], clinical: dict, limit: int = 80) -> list[dict]:
    rows = []
    for k in sorted(keys):
        entry = clinical.get(k)
        if not entry or not entry.get("evidence"):
            continue
        g1, g2 = entry.get("gene1", k.split("-", 1)[0]), entry.get("gene2", k.split("-", 1)[-1])
        for ev in entry["evidence"]:
            et = str(ev.get("type", "")).lower()
            label = {"diagnostic": "Diagnostic", "prognostic": "Prognostic", "predictive": "Therapeutic"}.get(et, ev.get("type"))
            rows.append({
                "fusion": f"{g1}-{g2}",
                "type": label,
                "level": ev.get("level"),
                "disease": ev.get("disease"),
                "significance": ev.get("significance"),
                "therapies": ev.get("therapies"),
                "statement": ev.get("statement"),
                "url": ev.get("url"),
            })
    rows.sort(key=lambda r: (LEVEL_RANK.get(str(r.get("level", ""))[:1], 0), r["fusion"]), reverse=True)
    return rows[:limit]


METADATA_SKIP_COLS = {
    "ID", "Cohort", "Cancer", "Cantidad_Fusiones", "Fusiones_conf_H", "Fusiones_conf_M",
    "Fusiones_conf_L", "fusiones_genes_interes", "fusiones_peptide_sequence", "total_kinase_fus",
    "high_kinase_fus", "PercentageKinaseHigh", "PercentageKinase", "tiempo", "evento",
    "Patient", "subject_id", "PatientID", "Patient_ID", "Sample.Name", "Sample Name",
    "sample_type", "BioSample", "Experiment", "Run", "SRA Study", "SRA.Study", "SRA Study",
    "Library Name", "Library.Name", "LibraryLayout", "LibrarySelection", "LibrarySource",
    "isolate", "isolate2", "id_base", "instrument_model", "diagnosis_id", "treatment_id",
}

METADATA_LABELS = {
    "tissue": "Tissue type",
    "tissuetype": "Tissue type (detailed)",
    "Grupo": "Sample group",
    "Histology": "Histology",
    "Gender": "Gender",
    "sex": "Sex",
    "Sexo": "Sex",
    "subtipo": "Breast subtype",
    "msi": "MSI status",
    "stage": "Stage",
    "MTT": "Metastasis (MTT)",
    "source_name": "Source / tissue",
    "disease": "Disease subtype",
    "disease_stage": "Disease stage",
    "progression": "Progression",
    "recurrence": "Recurrence",
    "Race": "Race",
    "Race/Ethnicity": "Race / ethnicity",
    "Smoker?": "Smoking status",
    "Diagnosis": "Diagnosis",
    "Diagnosis Subtype": "Diagnosis subtype",
    "Differentiation": "Differentiation",
    "Origen": "Tissue origin",
    "Family History": "Family history",
    "Dead_or_alive": "Vital status",
    "pT_stage": "pT stage",
    "pNstage": "pN stage",
    "treatment": "Treatment",
    "Observacion": "Sample observation",
    "QC": "QC status",
    "Male_1": "Sex (coded)",
}


def _metadata_label(field: str) -> str:
    return METADATA_LABELS.get(field, field.replace("_", " ").title())


def _is_useful_metadata_series(series: pd.Series, n_samples: int) -> bool:
    vals = series.dropna()
    vals = vals[vals.astype(str).str.strip().isin(("", "nan", "-", "NA", "Unknown")) == False]
    if len(vals) < max(4, n_samples * 0.25):
        return False
    nuniq = vals.nunique()
    if nuniq < 2 or nuniq > 12:
        return False
    top_frac = vals.value_counts().iloc[0] / len(vals)
    if top_frac > 0.92 and nuniq == 2:
        return True
    if top_frac > 0.85:
        return False
    return True


def discover_metadata_fields(st: pd.DataFrame) -> list[str]:
    n_samples = st["ID"].nunique()
    priority = [
        "tissue", "tissuetype", "Grupo", "source_name", "Histology", "subtipo", "msi",
        "Gender", "sex", "Sexo", "stage", "MTT", "disease", "disease_stage", "progression",
        "recurrence", "Race", "Race/Ethnicity", "Smoker?", "Diagnosis", "Diagnosis Subtype",
        "Differentiation", "Origen", "Family History", "Dead_or_alive", "pT_stage", "pNstage",
        "treatment", "Observacion", "QC", "Male_1",
    ]
    found: list[str] = []
    seen: set[str] = set()
    for col in priority:
        if col in st.columns and col not in METADATA_SKIP_COLS and _is_useful_metadata_series(st[col], n_samples):
            found.append(col)
            seen.add(col)
    for col in st.columns:
        if col in seen or col in METADATA_SKIP_COLS:
            continue
        if col.startswith(("STAR", "total_", "trim_", "DATASTORE", "ENA", "INSDC", "geo_loc")):
            continue
        if st[col].dtype not in (object, "bool") and not pd.api.types.is_integer_dtype(st[col]):
            continue
        if _is_useful_metadata_series(st[col], n_samples):
            found.append(col)
    return found


def _group_label(val) -> str:
    if pd.isna(val) or str(val).strip() in ("", "nan", "-"):
        return "Unknown"
    return str(val).strip()


def build_metadata_comparisons(
    st: pd.DataFrame, fu: pd.DataFrame, clinical: dict,
) -> list[dict]:
    """Fusion burden metrics stratified by sample metadata fields."""
    sample_meta = st.drop_duplicates("ID")
    n_samples = sample_meta["ID"].nunique()
    fields = discover_metadata_fields(st)
    comparisons: list[dict] = []

    for field in fields:
        groups: list[dict] = []
        for val, sub_st in sample_meta.groupby(field, dropna=False):
            label = _group_label(val)
            ids = set(sub_st["ID"].astype(str))
            sub_fu = fu[fu["ID"].astype(str).isin(ids)]
            if sub_fu.empty and len(ids) == 0:
                continue
            keys = {
                fusion_key(r.gene1, r.gene2)
                for r in sub_fu.drop_duplicates(["gene1", "gene2"]).itertuples()
            }
            n_clin = n_diag = n_ther = 0
            for k in keys:
                fl = clinical.get(k, {}).get("flags", {})
                if fl.get("has_clinical"):
                    n_clin += 1
                if fl.get("diagnostic"):
                    n_diag += 1
                if fl.get("therapeutic"):
                    n_ther += 1

            tfb = sub_st["Fusiones_conf_H"].dropna() if "Fusiones_conf_H" in sub_st.columns else pd.Series(dtype=float)
            n_ev = len(sub_fu)
            n_s = len(ids)
            sample_events = sub_fu.groupby("ID").size().astype(int).tolist()
            groups.append({
                "label": label,
                "n_samples": n_s,
                "n_events": n_ev,
                "events_per_sample": round(n_ev / max(n_s, 1), 2),
                "unique_pairs": len(keys),
                "ps_high": int((sub_fu["PS"] == "high").sum()) if len(sub_fu) else 0,
                "mean_tfb": float(tfb.mean()) if len(tfb) else None,
                "median_tfb": float(tfb.median()) if len(tfb) else None,
                "sample_event_counts": sample_events,
                "clinical_fusions": n_clin,
                "diagnostic_fusions": n_diag,
                "therapeutic_fusions": n_ther,
            })

        groups = [g for g in groups if g["n_samples"] > 0]
        if len(groups) < 2:
            continue
        groups.sort(key=lambda g: (-g["n_samples"], g["label"]))
        comparisons.append({
            "field": field,
            "label": _metadata_label(field),
            "n_groups": len(groups),
            "groups": groups,
        })

    comparisons.sort(key=lambda c: (c["field"] != "tissue", c["field"] != "Grupo", c["label"]))
    return comparisons


def build_cohort_profiles(fusions: pd.DataFrame, stats: pd.DataFrame, clinical: dict) -> dict[str, dict]:
    profiles: dict[str, dict] = {}
    for cohort in sorted(stats["Cohort"].dropna().unique()):
        st = stats[stats["Cohort"] == cohort].copy()
        fu = fusions[fusions["Cohort"] == cohort]
        keys = {fusion_key(r.gene1, r.gene2) for r in fu.drop_duplicates(["gene1", "gene2"]).itertuples()}
        n_unique = len(keys)
        n_diag = n_prog = n_ther = n_clin = 0
        diag_pairs, ther_pairs, prog_pairs = [], [], []
        for k in keys:
            entry = clinical.get(k, {})
            fl = entry.get("flags", {})
            if fl.get("has_clinical"):
                n_clin += 1
            if fl.get("diagnostic"):
                n_diag += 1
                diag_pairs.append(k)
            if fl.get("prognostic"):
                n_prog += 1
                prog_pairs.append(k)
            if fl.get("therapeutic"):
                n_ther += 1
                ther_pairs.append(k)

        tfb_vals = []
        if "Fusiones_conf_H" in st.columns:
            tfb_vals = st.groupby("ID")["Fusiones_conf_H"].first().dropna().astype(float).tolist()

        cancer_breakdown = (
            st.groupby("Cancer")["ID"].nunique().reset_index(name="n_samples")
            .sort_values("n_samples", ascending=False)
            .rename(columns={"Cancer": "label"})
            .to_dict(orient="records")
        )
        tissue_breakdown = []
        if "tissue" in st.columns:
            tissue_breakdown = (
                st.groupby("tissue")["ID"].nunique().reset_index(name="n_samples")
                .sort_values("n_samples", ascending=False)
                .rename(columns={"tissue": "label"})
                .to_dict(orient="records")
            )

        top_fusions = (
            fu.groupby(["gene1", "gene2"])
            .agg(events=("Fusion", "count"), samples=("ID", "nunique"))
            .reset_index()
            .sort_values("events", ascending=False)
            .head(15)
        )
        top_rows = []
        for r in top_fusions.itertuples():
            k = fusion_key(r.gene1, r.gene2)
            fl = clinical.get(k, {}).get("flags", {})
            top_rows.append({
                "fusion": f"{r.gene1}-{r.gene2}",
                "events": int(r.events),
                "samples": int(r.samples),
                "diagnostic": bool(fl.get("diagnostic")),
                "therapeutic": bool(fl.get("therapeutic")),
                "prognostic": bool(fl.get("prognostic")),
            })

        target_hits = []
        high = fu[fu["PS"] == "high"]
        for g in TARGET_GENES:
            n = int(((high["gene1"] == g) | (high["gene2"] == g)).sum())
            if n:
                target_hits.append({"gene": g, "events": n})

        clinical_keys = {
            k for k in keys if clinical.get(k, {}).get("flags", {}).get("has_clinical")
        }
        n_samples_clinical = int(
            fu[fu.apply(lambda r: fusion_key(r["gene1"], r["gene2"]) in clinical_keys, axis=1)]["ID"].nunique()
        )
        meta_comparisons = build_metadata_comparisons(st, fu, clinical)

        profiles[str(cohort)] = {
            "cohort": str(cohort),
            "cancer": st["Cancer"].mode().iloc[0] if len(st["Cancer"].mode()) else None,
            "n_samples": int(st["ID"].nunique()),
            "n_fusions": int(len(fu)),
            "unique_fusions": n_unique,
            "n_samples_clinical": n_samples_clinical,
            "n_metadata_fields": len(meta_comparisons),
            "clinical_fusions": n_clin,
            "diagnostic_fusions": n_diag,
            "prognostic_fusions": n_prog,
            "therapeutic_fusions": n_ther,
            "clinical_pct": round(100 * n_clin / max(n_unique, 1), 2),
            "diagnostic_pct": round(100 * n_diag / max(n_unique, 1), 2),
            "prognostic_pct": round(100 * n_prog / max(n_unique, 1), 2),
            "therapeutic_pct": round(100 * n_ther / max(n_unique, 1), 2),
            "ps_high": int((fu["PS"] == "high").sum()),
            "mean_tfb": float(st["Fusiones_conf_H"].mean()) if "Fusiones_conf_H" in st.columns else None,
            "median_tfb": float(pd.Series(tfb_vals).median()) if tfb_vals else None,
            "tfb_values": tfb_vals,
            "cancer_breakdown": cancer_breakdown,
            "tissue_breakdown": tissue_breakdown,
            "clinical_pairs": {
                "diagnostic": sorted(diag_pairs),
                "therapeutic": sorted(ther_pairs),
                "prognostic": sorted(prog_pairs),
            },
            "civic_evidence": _cohort_clinical_evidence(keys, clinical),
            "top_fusions": top_rows,
            "target_genes": target_hits,
            "metadata_comparisons": meta_comparisons,
        }
    return profiles


def parse_domains(text: str) -> list[dict]:
    if not text or text in (".", "-", "nan"):
        return []
    parts = re.split(r",\s*", str(text))
    out = []
    for p in parts:
        m = re.match(r"([^(]+)(?:\((\d+)%\))?", p.strip())
        if m:
            out.append({"name": m.group(1).strip(), "pct": int(m.group(2)) if m.group(2) else None})
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    print("FusionAR-KB data build")
    print(f"  root: {ROOT}")
    print(f"  out:  {OUT}")

    fusions = load_fusions()
    stats = load_stats()
    fusions = join_meta(fusions, stats)
    civic = load_civic()
    clinical = build_clinical_index(fusions, civic)

    dump("meta", {
        "version": "1.0.0",
        "name": "FusionAR-KB",
        "n_fusions": len(fusions),
        "n_samples": int(stats["ID"].nunique()),
        "sources": ["ALL_Fusions_ES_Feb26.csv", "ALL_Stats_May26.csv", "CIViC nightly evidence"],
    })
    dump("dashboard", build_dashboard(fusions, stats, clinical))
    dump("clinical_index", clinical)
    dump("fusion_catalog", build_fusion_catalog(fusions, clinical))
    dump("cohorts", build_cohorts(fusions, stats, clinical))
    dump("cohort_profiles", build_cohort_profiles(fusions, stats, clinical))
    dump("isoforms", build_isoforms(fusions))

    ftr_results = []
    for key, cfg in FTR_CONFIG.items():
        ftr_results.append(compute_ftr(stats, key, cfg))
    by_cohort = build_ftr_by_cohort(stats)
    dump("ftr", {
        "presets": ftr_results,
        "by_cohort": by_cohort,
        "examples": collect_ftr_examples(by_cohort),
        "explore": build_ftr_explore(stats, fusions),
    })
    save_fusions_lite(fusions)
    build_exons_cache(fusions)

    # Gene-level summary from ReportGenes if present
    genes_path = ROOT / "ReportGenes_TodasCohortes.xlsx"
    if genes_path.exists():
        genes = pd.read_excel(genes_path)
        genes = normalize_cols(genes)
        dump("top_genes", genes.to_dict(orient="records"))

    print("Done.")


if __name__ == "__main__":
    main()
