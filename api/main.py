"""FusionAR-KB public API."""

from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path
from typing import Any

import pandas as pd
from fastapi import FastAPI, HTTPException, Query
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import Response

from api.ftr_runtime import explore_summary, filter_explore_samples, run_tfb_cutoff_km
from api.plot_utils import (
    domain_retention_stats,
    external_links,
    fusion_events_table,
    fusion_exon_pair_diversity,
    fusion_product_stats,
    isoform_exon_tracks,
    render_arriba_png,
)

DATA_DIR = Path(__file__).resolve().parents[1] / "data" / "processed"

app = FastAPI(
    title="FusionAR-KB API",
    description="Public knowledge base for RNA-seq gene fusions",
    version="1.1.0",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)


_JSON_CACHE: dict[str, tuple[float, Any]] = {}


def _load(name: str) -> Any:
    path = DATA_DIR / f"{name}.json"
    if not path.exists():
        raise FileNotFoundError(path)
    mtime = path.stat().st_mtime
    cached = _JSON_CACHE.get(name)
    if cached and cached[0] == mtime:
        return cached[1]
    with path.open(encoding="utf-8") as fh:
        data = json.load(fh)
    _JSON_CACHE[name] = (mtime, data)
    return data


@lru_cache
def _fusions_df() -> pd.DataFrame:
    path = DATA_DIR / "fusions_lite.parquet"
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_parquet(path)


@app.get("/health")
def health() -> dict[str, str]:
    return {"status": "ok", "service": "fusionar-kb"}


@app.get("/api/meta")
def meta() -> Any:
    return _load("meta")


@app.get("/api/dashboard")
def dashboard() -> Any:
    return _load("dashboard")


@app.get("/api/cohorts")
def cohorts() -> Any:
    return _load("cohorts")


@app.get("/api/cohort-profiles")
def cohort_profiles() -> Any:
    return _load("cohort_profiles")


@app.get("/api/fusions")
def fusions(
    q: str | None = Query(None),
    clinical_only: bool = Query(False),
    limit: int = Query(200, ge=1, le=2000),
    offset: int = Query(0, ge=0),
) -> dict[str, Any]:
    catalog: list[dict] = _load("fusion_catalog")
    if q:
        ql = q.lower()
        catalog = [
            f for f in catalog
            if ql in f["fusion"].lower()
            or ql in f["gene1"].lower()
            or ql in f["gene2"].lower()
        ]
    if clinical_only:
        catalog = [f for f in catalog if f["clinical_badge"] != "None"]
    total = len(catalog)
    return {"total": total, "items": catalog[offset : offset + limit]}


@app.get("/api/genes")
def gene_suggest(
    q: str = Query("", max_length=50),
    limit: int = Query(12, ge=1, le=50),
) -> dict[str, list[str]]:
    iso = _load("isoforms")
    all_genes = sorted(set(iso.get("genes5", [])) | set(iso.get("genes3", [])))
    if not q.strip():
        return {"genes": all_genes[:limit]}
    ql = q.strip().upper()
    matches = [g for g in all_genes if ql in g.upper()]
    matches.sort(key=lambda g: (not g.upper().startswith(ql), g))
    return {"genes": matches[:limit]}


@app.get("/api/gene-search")
def gene_search(
    gene: str = Query(..., min_length=1),
    position: str = Query(..., pattern="^(5|3|5'|3')$"),
) -> dict[str, Any]:
    pos = "5" if position.startswith("5") else "3"
    df = _fusions_df()
    gene_col = "gene1" if pos == "5" else "gene2"
    q = gene.strip().upper()
    sub = df[df[gene_col].astype(str).str.upper() == q].copy()
    if pos == "5":
        partner_col, bp_col, tx_col = "gene2", "breakpoint1", "transcript_id1"
    else:
        partner_col, bp_col, tx_col = "gene1", "breakpoint2", "transcript_id2"

    if sub.empty:
        return {"empty": True, "gene": gene.strip(), "position": pos}

    gene_canon = str(sub[gene_col].iloc[0])

    partners = (
        sub.groupby(partner_col)
        .agg(events=("Fusion", "count"), samples=("ID", "nunique"))
        .reset_index()
        .rename(columns={partner_col: "partner"})
        .sort_values("events", ascending=False)
        .to_dict(orient="records")
    )

    samples_per_cohort = (
        sub.groupby("Cohort")["ID"].nunique().reset_index(name="samples").to_dict(orient="records")
    )
    events_per_cohort = sub.groupby("Cohort").size().reset_index(name="events").to_dict(orient="records")

    isoform = (
        sub.groupby([tx_col, bp_col]).size().reset_index(name="count")
        .rename(columns={tx_col: "transcript", bp_col: "breakpoint"})
        .sort_values("count", ascending=False)
        .to_dict(orient="records")
    )

    partner_matrix = (
        sub.groupby([partner_col, bp_col]).size().reset_index(name="count")
        .rename(columns={partner_col: "partner", bp_col: "breakpoint"})
        .to_dict(orient="records")
    )

    bp_div = sub.groupby(bp_col).size().reset_index(name="count").rename(columns={bp_col: "breakpoint"})
    tx_div = sub.groupby(tx_col).size().reset_index(name="count").rename(columns={tx_col: "transcript"})

    catalog: list[dict] = _load("fusion_catalog")
    partner_list = [p["partner"] for p in partners]
    partner_upper = {p.upper() for p in partner_list}
    matched = [
        f for f in catalog
        if (pos == "5" and f["gene1"].upper() == gene_canon.upper() and f["gene2"].upper() in partner_upper)
        or (pos == "3" and f["gene2"].upper() == gene_canon.upper() and f["gene1"].upper() in partner_upper)
    ]

    iso_rows = isoform
    exon_tracks = isoform_exon_tracks(gene_canon, iso_rows, pos)

    return {
        "empty": False,
        "mode": "gene",
        "gene": gene_canon,
        "position": pos,
        "links": external_links(gene_canon),
        "summary": {
            "n_events": int(len(sub)),
            "n_samples": int(sub["ID"].nunique()),
            "n_cohorts": int(sub["Cohort"].nunique()),
            "n_partners": int(sub[partner_col].nunique()),
            "n_unique_breakpoints": int(sub[bp_col].nunique()),
            "n_unique_transcripts": int(sub[tx_col].nunique()),
            "protein_fusions": int(sub["has_protein"].sum()),
            "fes_reported": int(sub["reported"].sum()),
        },
        "partners": partners,
        "samples_per_cohort": samples_per_cohort,
        "events_per_cohort": events_per_cohort,
        "isoform_scatter": isoform,
        "partner_matrix": partner_matrix,
        "breakpoint_diversity": bp_div.to_dict(orient="records"),
        "transcript_diversity": tx_div.to_dict(orient="records"),
        "fusion_pairs": matched[:100],
        "exon_tracks": exon_tracks,
    }


@app.get("/api/fusion-search")
def fusion_search(
    gene1: str = Query(..., min_length=1),
    gene2: str = Query(..., min_length=1),
) -> dict[str, Any]:
    df = _fusions_df()
    g1q, g2q = gene1.strip().upper(), gene2.strip().upper()
    sub = df[(df["gene1"].astype(str).str.upper() == g1q) & (df["gene2"].astype(str).str.upper() == g2q)].copy()
    if sub.empty:
        return {"empty": True, "gene1": gene1.strip(), "gene2": gene2.strip()}

    g1 = str(sub["gene1"].iloc[0])
    g2 = str(sub["gene2"].iloc[0])

    iso5 = (
        sub.groupby(["transcript_id1", "breakpoint1"]).size().reset_index(name="count")
        .rename(columns={"transcript_id1": "transcript", "breakpoint1": "breakpoint"})
        .to_dict(orient="records")
    )
    iso3 = (
        sub.groupby(["transcript_id2", "breakpoint2"]).size().reset_index(name="count")
        .rename(columns={"transcript_id2": "transcript", "breakpoint2": "breakpoint"})
        .to_dict(orient="records")
    )
    bp5 = sub.groupby("breakpoint1").size().reset_index(name="count").rename(columns={"breakpoint1": "breakpoint"})
    bp3 = sub.groupby("breakpoint2").size().reset_index(name="count").rename(columns={"breakpoint2": "breakpoint"})
    tx5 = sub.groupby("transcript_id1").size().reset_index(name="count").rename(columns={"transcript_id1": "transcript"})
    tx3 = sub.groupby("transcript_id2").size().reset_index(name="count").rename(columns={"transcript_id2": "transcript"})

    catalog: list[dict] = _load("fusion_catalog")
    match = next(
        (f for f in catalog if f["gene1"].upper() == g1.upper() and f["gene2"].upper() == g2.upper()),
        None,
    )

    return {
        "empty": False,
        "mode": "fusion",
        "gene1": g1,
        "gene2": g2,
        "fusion": f"{g1}-{g2}",
        "summary": {
            "n_events": int(len(sub)),
            "n_samples": int(sub["ID"].nunique()),
            "n_cohorts": int(sub["Cohort"].nunique()),
            "n_unique_breakpoints_5": int(sub["breakpoint1"].nunique()),
            "n_unique_breakpoints_3": int(sub["breakpoint2"].nunique()),
            "n_unique_transcripts_5": int(sub["transcript_id1"].nunique()),
            "n_unique_transcripts_3": int(sub["transcript_id2"].nunique()),
            "protein_fusions": int(sub["has_protein"].sum()),
            "fes_reported": int(sub["reported"].sum()),
        },
        "samples_per_cohort": sub.groupby("Cohort")["ID"].nunique().reset_index(name="samples").to_dict(orient="records"),
        "isoform_5": iso5,
        "isoform_3": iso3,
        "breakpoint_diversity_5": bp5.to_dict(orient="records"),
        "breakpoint_diversity_3": bp3.to_dict(orient="records"),
        "transcript_diversity_5": tx5.to_dict(orient="records"),
        "transcript_diversity_3": tx3.to_dict(orient="records"),
        "exon_tracks_5": isoform_exon_tracks(g1, iso5, "5"),
        "exon_tracks_3": isoform_exon_tracks(g2, iso3, "3"),
        "catalog": match,
        "links_fusion": external_links(g1, g2),
        "links_gene1": external_links(g1),
        "links_gene2": external_links(g2),
    }


@app.get("/api/fusions/{gene1}/{gene2}")
def fusion_detail(gene1: str, gene2: str) -> dict[str, Any]:
    catalog: list[dict] = _load("fusion_catalog")
    g1q, g2q = gene1.strip().upper(), gene2.strip().upper()
    match = next(
        (f for f in catalog if f["gene1"].upper() == g1q and f["gene2"].upper() == g2q),
        None,
    )
    if not match:
        raise HTTPException(404, f"Fusion {gene1}-{gene2} not found")
    g1, g2 = match["gene1"], match["gene2"]
    key = f"{g1}-{g2}"
    clinical = _load("clinical_index")
    clin = clinical.get(key, {"flags": {}, "evidence": []})
    iso = _pair_isoforms(g1, g2)
    iso5 = iso.get("iso5") or []
    iso3 = iso.get("iso3") or []
    return {
        **match,
        "clinical": clin,
        "isoforms": iso,
        "exon_tracks_5": isoform_exon_tracks(g1, iso5, "5"),
        "exon_tracks_3": isoform_exon_tracks(g2, iso3, "3"),
        "domain_retention": domain_retention_stats(g1, g2),
        "exon_pair_diversity": fusion_exon_pair_diversity(g1, g2),
        "fusion_product_stats": fusion_product_stats(g1, g2),
        "events": fusion_events_table(g1, g2),
        "links": external_links(g1, g2),
        "links_gene1": external_links(g1),
        "links_gene2": external_links(g2),
    }


@app.get("/api/fusions/{gene1}/{gene2}/arriba.png")
def fusion_arriba_png(
    gene1: str,
    gene2: str,
    transcript_id1: str | None = None,
    breakpoint1: int | None = Query(None),
    transcript_id2: str | None = None,
    breakpoint2: int | None = Query(None),
) -> Response:
    png = render_arriba_png(
        gene1,
        gene2,
        transcript_id1=transcript_id1,
        breakpoint1=breakpoint1,
        transcript_id2=transcript_id2,
        breakpoint2=breakpoint2,
    )
    if not png:
        raise HTTPException(404, "ARRIBA diagram not available for this fusion")
    return Response(content=png, media_type="image/png")


def _pair_isoforms(g5: str, g3: str) -> dict:
    df = _fusions_df()
    sub = df[(df["gene1"] == g5) & (df["gene2"] == g3)]
    if sub.empty:
        return {"empty": True}
    iso5 = sub.groupby(["transcript_id1", "breakpoint1"]).size().reset_index(name="count")
    iso3 = sub.groupby(["transcript_id2", "breakpoint2"]).size().reset_index(name="count")
    return {
        "empty": False,
        "iso5": iso5.rename(columns={"transcript_id1": "transcript", "breakpoint1": "breakpoint"}).to_dict(orient="records"),
        "iso3": iso3.rename(columns={"transcript_id2": "transcript", "breakpoint2": "breakpoint"}).to_dict(orient="records"),
        "n_events": int(len(sub)),
        "n_samples": int(sub["ID"].nunique()),
    }


def _parse_domains(text: str) -> list[dict]:
    if not text or text in (".", "-"):
        return []
    parts = re.split(r",\s*", str(text))
    out = []
    for p in parts:
        m = re.match(r"([^(]+)(?:\((\d+)%\))?", p.strip())
        if m:
            out.append({"name": m.group(1).strip(), "pct": int(m.group(2)) if m.group(2) else None})
    return out
@app.get("/api/isoforms/genes")
def isoform_genes() -> Any:
    return _load("isoforms")


@app.get("/api/ftr")
def ftr() -> Any:
    return _load("ftr")


@app.get("/api/ftr/km")
def ftr_km_custom(
    cohort: str,
    cutoff: float = Query(..., description="TFB cutoff (HIGH if TFB > cutoff)"),
    metadata_field: str | None = None,
    metadata_group: str | None = None,
) -> dict[str, Any]:
    ftr_data = _load("ftr")
    explore = ftr_data.get("explore", {}).get(cohort)
    if not explore:
        raise HTTPException(404, f"No FTR explore data for cohort {cohort}")
    samples = filter_explore_samples(explore["samples"], metadata_field, metadata_group)
    surv = [
        s for s in samples
        if s.get("time") is not None and s.get("event") is not None and s.get("tfb") is not None
    ]
    if len(surv) < 6:
        raise HTTPException(400, "Not enough samples with survival and TFB data for this selection")
    df = pd.DataFrame({
        "TFB": [float(s["tfb"]) for s in surv],
        "tiempo": [float(s["time"]) for s in surv],
        "evento": [int(s["event"]) for s in surv],
    })
    out = run_tfb_cutoff_km(df, cutoff)
    out["summary"] = explore_summary(samples)
    return out


@app.get("/api/top-genes")
def top_genes(cohort: str | None = None) -> Any:
    try:
        genes = _load("top_genes")
    except FileNotFoundError:
        return []
    if cohort:
        return [g for g in genes if str(g.get("Cohort", "")) == cohort]
    return genes
