"""Fusion plots: exon tracks and ARRIBA diagram rendering."""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path
import re
from typing import Any

import pandas as pd

ROOT = Path(os.environ.get("FUSIONAR_DB_ROOT", Path(__file__).resolve().parents[2]))
DATA_DIR = Path(__file__).resolve().parents[1] / "data" / "processed"
FUSIONS_CSV = Path(os.environ.get("FUSIONAR_FUSIONS_CSV", str(ROOT / "ALL_Fusions_ES_Feb26.csv")))
ARRIBA_R = Path(__file__).resolve().parent / "arriba_plot.R"
EXONS_RDATA = Path(
    os.environ.get(
        "FUSIONAR_EXONS_RDATA",
        str(Path.home() / "Documentos/FusionAR-DB-tools/exons-arriba.RData"),
    )
)
DRAW_SCRIPT = Path(
    os.environ.get(
        "FUSIONAR_DRAW_SCRIPT",
        str(Path(__file__).resolve().parent / "draw_fusions_PROPIO.R"),
    )
)

PLOT_COLS = [
    "ID", "gene1", "gene2", "Chr1", "Chr2", "display_contig1", "display_contig2",
    "breakpoint1", "breakpoint2", "gene_id1", "gene_id2", "transcript_id1", "transcript_id2",
    "direction1", "direction2", "site1", "site2", "peptide_sequence", "reading_frame",
    "split_reads1", "split_reads2", "discordant_mates", "PS", "Fusion", "FES", "BES1", "BES2",
    "retained_protein_domains",
]


@lru_cache
def _exons_df() -> pd.DataFrame:
    path = DATA_DIR / "exons_lite.parquet"
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_parquet(path)


@lru_cache
def _fusions_full() -> pd.DataFrame:
    """Event-level fusion rows for domains, events table, and ARRIBA input."""
    if FUSIONS_CSV.is_file():
        use = [c for c in PLOT_COLS if c in pd.read_csv(FUSIONS_CSV, nrows=0).columns]
        return pd.read_csv(FUSIONS_CSV, usecols=use, low_memory=False)
    return _fusions_lite()


def external_links(g1: str, g2: str | None = None) -> dict[str, str]:
    if g2:
        pair = f"{g1}-{g2}"
        return {
            "cosmic": f"https://cancer.sanger.ac.uk/cosmic/search?q={pair}",
            "pubmed": f"https://pubmed.ncbi.nlm.nih.gov/?term={g1}+{g2}+fusion",
            "chimerdb": f"http://www.chimerdb.org/search?query={g1}-{g2}",
            "civic": f"https://civicdb.org/search?q={g1}%3A%3A{g2}",
        }
    return {
        "cosmic": f"https://cancer.sanger.ac.uk/cosmic/search?q={g1}",
        "pubmed": f"https://pubmed.ncbi.nlm.nih.gov/?term={g1}+gene+fusion",
        "chimerdb": f"http://www.chimerdb.org/search?query={g1}",
        "civic": f"https://civicdb.org/search?q={g1}",
    }


@lru_cache
def _fusions_lite() -> pd.DataFrame:
    path = DATA_DIR / "fusions_lite.parquet"
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_parquet(path)


def _transcript_exons(ex: pd.DataFrame, gene: str, transcript: str) -> pd.DataFrame:
    tx = str(transcript)
    m = ex[(ex["geneName"] == gene) & (ex["type"] == "exon")]
    hit = m[m["transcript"] == tx]
    if not hit.empty:
        return hit
    base = tx.split(".")[0]
    return m[m["transcript"].astype(str).str.startswith(base)]


def breakpoint_to_exon(ex: pd.DataFrame, gene: str, transcript: str, bp: int) -> str | None:
    m = _transcript_exons(ex, gene, transcript)
    if m.empty:
        return None
    bp = int(bp)
    hit = m[(m["start"] <= bp) & (m["end"] >= bp)]
    if not hit.empty:
        return str(hit.iloc[0]["exonNumber"])
    m = m.copy()
    m["dist"] = (m["start"] - bp).abs().combine((m["end"] - bp).abs(), min)
    return str(m.loc[m["dist"].idxmin(), "exonNumber"])


def fusion_exon_pair_diversity(g1: str, g2: str) -> list[dict[str, Any]]:
    """Count fusion events by unique 5′–3′ exon pair (mapped from breakpoints + transcripts)."""
    df = _fusions_lite()
    g1q, g2q = g1.strip().upper(), g2.strip().upper()
    sub = df[
        (df["gene1"].astype(str).str.upper() == g1q)
        & (df["gene2"].astype(str).str.upper() == g2q)
    ]
    if sub.empty:
        return []

    ex = _exons_df()
    grouped = (
        sub.groupby(["transcript_id1", "transcript_id2", "breakpoint1", "breakpoint2"])
        .size()
        .reset_index(name="count")
    )

    tallies: dict[tuple[str, str], int] = {}
    for row in grouped.itertuples():
        e1 = breakpoint_to_exon(ex, g1, str(row.transcript_id1), int(row.breakpoint1))
        e2 = breakpoint_to_exon(ex, g2, str(row.transcript_id2), int(row.breakpoint2))
        if e1 is None or e2 is None:
            continue
        key = (e1, e2)
        tallies[key] = tallies.get(key, 0) + int(row.count)

    rows = [
        {
            "exon5": e1,
            "exon3": e2,
            "label": f"{g1} exon {e1} — {g2} exon {e2}",
            "count": n,
        }
        for (e1, e2), n in tallies.items()
    ]
    rows.sort(key=lambda r: (-r["count"], r["label"]))
    return rows


_READING_FRAME_LABELS: dict[str, str] = {
    "in-frame": "In-frame",
    "out-of-frame": "Out-of-frame",
    "stop-codon": "Stop codon",
    ".": "Not assigned",
}


def fusion_product_stats(g1: str, g2: str) -> dict[str, Any]:
    """Peptide coding class and reading-frame distribution for a fusion pair."""
    df = _fusions_full()
    g1q, g2q = g1.strip().upper(), g2.strip().upper()
    sub = df[
        (df["gene1"].astype(str).str.upper() == g1q)
        & (df["gene2"].astype(str).str.upper() == g2q)
    ]
    if sub.empty:
        return {"n_events": 0, "coding": [], "reading_frame": [], "ps": []}

    n_events = len(sub)
    pep = sub["peptide_sequence"].astype(str)
    n_non_coding = int((pep == ".").sum())
    n_protein = n_events - n_non_coding

    if "reading_frame" not in sub.columns:
        sub = sub.copy()
        sub["reading_frame"] = "."

    rf_rows: list[dict[str, Any]] = []
    for frame, count in sub["reading_frame"].astype(str).value_counts().items():
        rf_rows.append({
            "frame": str(frame),
            "label": _READING_FRAME_LABELS.get(str(frame), str(frame).replace("-", " ").title()),
            "count": int(count),
        })
    rf_rows.sort(key=lambda r: (-r["count"], r["label"]))

    ps_rows: list[dict[str, Any]] = []
    if "PS" in sub.columns:
        for ps_val, count in sub["PS"].astype(str).value_counts().items():
            label = str(ps_val).strip().capitalize()
            if label == "High":
                label = "3 (high)"
            elif label == "Medium":
                label = "2 (medium)"
            elif label == "Low":
                label = "1 (low)"
            ps_rows.append({"label": label, "count": int(count)})
        ps_rows.sort(key=lambda r: (-r["count"], r["label"]))

    return {
        "n_events": n_events,
        "coding": [
            {"label": "Non-coding", "count": n_non_coding},
            {"label": "Protein-coding", "count": n_protein},
        ],
        "reading_frame": rf_rows,
        "ps": ps_rows,
    }


def _parse_domain_parts(raw: str) -> list[dict[str, Any]]:
    if not raw or raw == ".":
        return []
    parts = []
    for chunk in str(raw).split("|"):
        chunk = chunk.strip()
        if not chunk:
            continue
        m = re.match(r"^(.+?)\((\d+)%\)$", chunk)
        if m:
            parts.append({"name": m.group(1), "pct": int(m.group(2))})
        else:
            parts.append({"name": chunk, "pct": None})
    return parts


def domain_retention_stats(g1: str, g2: str) -> dict[str, Any]:
    """Per domain: how many fusion events retain it at 100%."""
    df = _fusions_full()
    g1q, g2q = g1.strip().upper(), g2.strip().upper()
    sub = df[
        (df["gene1"].astype(str).str.upper() == g1q)
        & (df["gene2"].astype(str).str.upper() == g2q)
    ]
    n_events = len(sub)
    domain_total: dict[str, int] = {}
    domain_full: dict[str, int] = {}
    for _, row in sub.iterrows():
        doms = _parse_domain_parts(str(row.get("retained_protein_domains", ".")))
        by_name: dict[str, int] = {}
        for d in doms:
            pct = d["pct"] if d["pct"] is not None else 0
            by_name[d["name"]] = max(by_name.get(d["name"], 0), pct)
        for name, pct in by_name.items():
            domain_total[name] = domain_total.get(name, 0) + 1
            if pct == 100:
                domain_full[name] = domain_full.get(name, 0) + 1
    domains = [
        {
            "name": name,
            "n_total": domain_total[name],
            "n_full": domain_full.get(name, 0),
            "pct_full": round(100 * domain_full.get(name, 0) / domain_total[name], 1),
        }
        for name in sorted(domain_total.keys())
    ]
    domains.sort(key=lambda d: (-d["n_full"], d["name"]))
    return {"n_events": n_events, "domains": domains}


def _pick_representative_event(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Pick one row for plot/peptide display from a group of equivalent events."""
    with_pep = [r for r in rows if r.get("peptide_sequence") not in (".", "", None)]
    pool = with_pep if with_pep else rows
    pool.sort(
        key=lambda r: (
            -len(str(r.get("peptide_sequence", ""))),
            str(r.get("transcript_id1", "")),
        )
    )
    return pool[0]


def fusion_events_table(g1: str, g2: str) -> list[dict[str, Any]]:
    """Summarized rows: identical fusion signatures collapsed with n_events."""
    df = _fusions_full()
    g1q, g2q = g1.strip().upper(), g2.strip().upper()
    sub = df[
        (df["gene1"].astype(str).str.upper() == g1q)
        & (df["gene2"].astype(str).str.upper() == g2q)
    ].copy()
    if sub.empty:
        return []

    for c in ("Fusion", "FES", "BES1", "BES2", "PS", "retained_protein_domains"):
        if c not in sub.columns:
            sub[c] = "."

    gene1 = str(sub.iloc[0]["gene1"])
    gene2 = str(sub.iloc[0]["gene2"])
    ex = _exons_df()

    expanded: list[dict[str, Any]] = []
    for _, row in sub.iterrows():
        tx1 = str(row["transcript_id1"])
        bp1 = int(row["breakpoint1"])
        tx2 = str(row["transcript_id2"])
        bp2 = int(row["breakpoint2"])
        expanded.append({
            "fusion": str(row["Fusion"]),
            "fes": str(row["FES"]),
            "bes1": str(row["BES1"]),
            "bes2": str(row["BES2"]),
            "ps": str(row["PS"]),
            "retained_domains": str(row["retained_protein_domains"]),
            "breakpoint1": bp1,
            "breakpoint2": bp2,
            "transcript_id1": tx1,
            "transcript_id2": tx2,
            "peptide_sequence": str(row.get("peptide_sequence", ".")),
            "exon1": breakpoint_to_exon(ex, gene1, tx1, bp1) or "—",
            "exon2": breakpoint_to_exon(ex, gene2, tx2, bp2) or "—",
        })

    summary_cols = [
        "fusion", "fes", "bes1", "bes2", "ps", "retained_domains", "exon1", "exon2",
    ]
    groups: dict[tuple, list[dict[str, Any]]] = {}
    for item in expanded:
        key = tuple(item[c] for c in summary_cols)
        groups.setdefault(key, []).append(item)

    rows: list[dict[str, Any]] = []
    for _, members in groups.items():
        rep = _pick_representative_event(members)
        rows.append({
            **{c: rep[c] for c in summary_cols},
            "breakpoint1": rep["breakpoint1"],
            "breakpoint2": rep["breakpoint2"],
            "transcript_id1": rep["transcript_id1"],
            "transcript_id2": rep["transcript_id2"],
            "peptide_sequence": rep["peptide_sequence"],
            "n_events": len(members),
            "has_plot": rep["peptide_sequence"] not in (".", ""),
        })
    rows.sort(key=lambda r: (-r["n_events"], r["exon1"], r["exon2"]))
    return rows


def _transcript_base(tx: str) -> str:
    return str(tx).split(".")[0]


def fusion_event_row(
    g1: str,
    g2: str,
    transcript_id1: str,
    breakpoint1: int,
    transcript_id2: str,
    breakpoint2: int,
) -> pd.DataFrame | None:
    df = _fusions_full()
    g1q, g2q = g1.strip().upper(), g2.strip().upper()
    tx1b = _transcript_base(transcript_id1)
    tx2b = _transcript_base(transcript_id2)
    sub = df[
        (df["gene1"].astype(str).str.upper() == g1q)
        & (df["gene2"].astype(str).str.upper() == g2q)
        & (df["transcript_id1"].astype(str).str.split(".").str[0] == tx1b)
        & (df["breakpoint1"].astype(int) == int(breakpoint1))
        & (df["transcript_id2"].astype(str).str.split(".").str[0] == tx2b)
        & (df["breakpoint2"].astype(int) == int(breakpoint2))
    ].copy()
    if sub.empty:
        return None
    with_protein = sub[sub["peptide_sequence"].astype(str).ne(".")]
    if not with_protein.empty:
        return with_protein.iloc[[0]]
    return sub.iloc[[0]]


def isoform_exon_tracks(
    gene: str,
    isoform_rows: list[dict],
    position: str,
) -> dict[str, Any]:
    """Exon segments + breakpoint markers for Shiny-style isoform plot."""
    if not isoform_rows:
        return {"segments": [], "transcripts": []}

    ex = _exons_df()
    ex_g = ex[ex["geneName"] == gene].copy()
    if ex_g.empty:
        return {"segments": [], "transcripts": []}

    transcripts = sorted({str(r["transcript"]) for r in isoform_rows if r.get("transcript")})
    ex_g = ex_g[ex_g["transcript"].isin(transcripts) & (ex_g["type"] == "exon")]
    if ex_g.empty:
        return {"segments": [], "transcripts": transcripts}

    bps = [int(r["breakpoint"]) for r in isoform_rows if r.get("breakpoint") is not None]
    if bps:
        lo, hi = min(bps), max(bps)
        tx_with_bp = ex_g[(ex_g["start"] <= hi) & (ex_g["end"] >= lo)]["transcript"].unique()
        if len(tx_with_bp):
            ex_g = ex_g[ex_g["transcript"].isin(tx_with_bp)]

    segments = []
    for _, row in ex_g.iterrows():
        segments.append({
            "transcript": str(row["transcript"]),
            "start": int(row["start"]),
            "end": int(row["end"]),
            "exonNumber": str(row["exonNumber"]),
        })

    return {"segments": segments, "transcripts": transcripts, "position": position}


def representative_fusion_row(g1: str, g2: str) -> pd.DataFrame | None:
    df = _fusions_full()
    g1q, g2q = g1.strip().upper(), g2.strip().upper()
    sub = df[(df["gene1"].astype(str).str.upper() == g1q) & (df["gene2"].astype(str).str.upper() == g2q)].copy()
    if sub.empty:
        return None
    sub = sub[sub["peptide_sequence"].astype(str).ne(".")]
    if sub.empty:
        sub = df[(df["gene1"].astype(str).str.upper() == g1q) & (df["gene2"].astype(str).str.upper() == g2q)]
    # Mode transcript pair with protein if possible
    mode = (
        sub.groupby(["transcript_id1", "transcript_id2", "breakpoint1", "breakpoint2"])
        .size()
        .reset_index(name="n")
        .sort_values("n", ascending=False)
    )
    if not mode.empty:
        m = mode.iloc[0]
        pick = sub[
            (sub["transcript_id1"] == m["transcript_id1"])
            & (sub["transcript_id2"] == m["transcript_id2"])
            & (sub["breakpoint1"] == m["breakpoint1"])
            & (sub["breakpoint2"] == m["breakpoint2"])
        ]
        if not pick.empty:
            return pick.iloc[[0]]
    return sub.iloc[[0]]


def render_arriba_png(
    g1: str,
    g2: str,
    *,
    transcript_id1: str | None = None,
    breakpoint1: int | None = None,
    transcript_id2: str | None = None,
    breakpoint2: int | None = None,
) -> bytes | None:
    if transcript_id1 and breakpoint1 is not None and transcript_id2 and breakpoint2 is not None:
        row = fusion_event_row(g1, g2, transcript_id1, breakpoint1, transcript_id2, breakpoint2)
    else:
        row = representative_fusion_row(g1, g2)
    if row is None or row.empty:
        return None
    if str(row.iloc[0].get("peptide_sequence", ".")) == ".":
        return None

    with tempfile.TemporaryDirectory() as tmp:
        csv_path = Path(tmp) / "fusion.csv"
        png_path = Path(tmp) / "fusion.png"
        row.to_csv(csv_path, index=False)
        env = {
            **os.environ,
            "FUSIONAR_DB_ROOT": str(ROOT),
            "FUSIONAR_EXONS_RDATA": str(EXONS_RDATA),
            "FUSIONAR_DRAW_SCRIPT": str(DRAW_SCRIPT),
            "FUSION_CSV": str(csv_path),
            "FUSION_PNG": str(png_path),
        }
        if not DRAW_SCRIPT.is_file():
            return None
        if not EXONS_RDATA.is_file():
            return None
        if not shutil.which("Rscript"):
            return None
        proc = subprocess.run(
            ["Rscript", str(ARRIBA_R)],
            capture_output=True,
            text=True,
            timeout=120,
            env=env,
        )
        if proc.returncode != 0 or not png_path.exists():
            return None
        return png_path.read_bytes()
