"""Runtime FTR / TFB Kaplan–Meier for interactive explorer."""

from __future__ import annotations

from typing import Any

import pandas as pd


def run_tfb_cutoff_km(df: pd.DataFrame, cutoff: float) -> dict[str, Any]:
    df = df.dropna(subset=["TFB", "tiempo", "evento"]).copy()
    if df.empty:
        return {"n": 0, "cutoff": cutoff, "risk_counts": {}, "km_curves": [], "logrank_p": None, "significant": False}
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


def filter_explore_samples(
    samples: list[dict],
    metadata_field: str | None,
    metadata_group: str | None,
) -> list[dict]:
    if not metadata_field or not metadata_group:
        return samples
    key = f"meta_{metadata_field}"
    return [s for s in samples if s.get(key) == metadata_group]


def explore_summary(samples: list[dict]) -> dict[str, Any]:
    tfb = [s["tfb"] for s in samples if s.get("tfb") is not None]
    ps_high = sum(int(s.get("ps_high", 0)) for s in samples)
    tfb_s = pd.Series(tfb)
    return {
        "n_samples": len(samples),
        "ps_high_events": ps_high,
        "tfb_mean": float(tfb_s.mean()) if len(tfb_s) else None,
        "tfb_median": float(tfb_s.median()) if len(tfb_s) else None,
        "tfb_q1": float(tfb_s.quantile(0.25)) if len(tfb_s) else None,
        "tfb_q3": float(tfb_s.quantile(0.75)) if len(tfb_s) else None,
        "tfb_min": float(tfb_s.min()) if len(tfb_s) else None,
        "tfb_max": float(tfb_s.max()) if len(tfb_s) else None,
    }
