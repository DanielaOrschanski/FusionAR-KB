"use client";

import { useCallback, useEffect, useMemo, useState } from "react";
import type { FtrCohortModel, FtrData, FtrKmResult } from "@/lib/api";
import { Plot } from "./Plot";
import { HelpTip } from "./HelpTip";
import type { PlotParams } from "react-plotly.js";

import { getApiBase } from "@/lib/apiBase";

const TISSUE_LABELS: Record<string, string> = {
  all: "All tissues",
  tumor: "Tumor / tumoral only",
  normal: "Control / normal / adjacent only",
};

type Tab = "examples" | "explorer";

export function FtrView() {
  const [data, setData] = useState<FtrData | null>(null);
  const [tab, setTab] = useState<Tab>("examples");

  useEffect(() => {
    fetch(`${getApiBase()}/api/ftr`).then((r) => r.json()).then((d: FtrData) => setData(d));
  }, []);

  if (!data) return <div className="card p-8 text-center text-[var(--muted)]">Loading FTR models…</div>;

  return (
    <div className="space-y-6">
      <div className="flex flex-wrap items-center gap-2">
        {(["examples", "explorer"] as Tab[]).map((t) => (
          <button
            key={t}
            type="button"
            onClick={() => setTab(t)}
            className={`rounded-lg px-4 py-2 text-sm font-medium ${
              tab === t ? "bg-[var(--primary)] text-white" : "bg-[var(--surface-2)]"
            }`}
          >
            {t === "examples" ? "Examples" : "Explorer"}
          </button>
        ))}
        <HelpTip
          text={
            tab === "examples"
              ? "Examples: cohorts where high vs low TFB already shows significant survival separation (log-rank p < 0.05). Read-only curated Kaplan–Meier curves with fixed cutoffs."
              : "Explorer: pick any cohort, filter samples by metadata, adjust the TFB cutoff, and generate a new survival curve. Survival endpoints available per cohort are shown in the dropdown."
          }
        />
      </div>

      {tab === "examples" ? (
        <>
          <p className="text-sm text-[var(--muted)]">
            FTR = min(TFB, K) / K · High risk if FTR &gt; Th. These examples highlight cohorts with significant survival splits at established TFB cutoffs.
          </p>
          <FtrExamplesTab examples={data.examples ?? []} />
        </>
      ) : (
        <>
          <p className="text-sm text-[var(--muted)]">
            Use the controls below to explore how TFB stratifies survival in a cohort. Set a cutoff, optionally restrict to a metadata subgroup, then generate the curve.
          </p>
          <FtrExplorerTab data={data} />
        </>
      )}
    </div>
  );
}

function FtrExamplesTab({ examples }: { examples: Array<FtrCohortModel & { cohort: string; tissue: string }> }) {
  if (!examples.length) {
    return (
      <div className="card p-8 text-center text-[var(--muted)]">
        No significant FTR examples in the current build (log-rank p &lt; 0.05). Re-run data build after updating survival stats.
      </div>
    );
  }

  return (
    <div className="grid gap-6 xl:grid-cols-2">
      {examples.map((ex) => (
        <FtrPanel
          key={`${ex.cohort}-${ex.tissue}`}
          label={ex.cohort}
          model={ex}
          tissue={ex.tissue}
          highlightSignificant
        />
      ))}
    </div>
  );
}

function FtrExplorerTab({ data }: { data: FtrData }) {
  const cohorts = data.by_cohort.cohorts.filter((c) => data.explore?.[c]);

  const cohortLabel = (c: string) => {
    const eps = data.explore?.[c]?.survival_endpoints ?? [];
    if (eps.length) return `${c} (${eps.join(", ")})`;
    return `${c} (no survival data)`;
  };
  const [cohort, setCohort] = useState(cohorts[0] ?? "");
  const explore = cohort ? data.explore?.[cohort] : undefined;
  const [metaField, setMetaField] = useState("");
  const [metaGroup, setMetaGroup] = useState("");
  const [cutoff, setCutoff] = useState(6);
  const [km, setKm] = useState<FtrKmResult | null>(null);
  const [loading, setLoading] = useState(false);
  const [err, setErr] = useState("");

  useEffect(() => {
    if (explore?.metadata_fields?.length) {
      setMetaField(explore.metadata_fields[0]);
      setMetaGroup("");
    }
  }, [cohort, explore]);

  const filteredSamples = useMemo(() => {
    if (!explore) return [];
    if (!metaField || !metaGroup) return explore.samples;
    const key = `meta_${metaField}`;
    return explore.samples.filter((s) => s[key] === metaGroup);
  }, [explore, metaField, metaGroup]);

  const metaGroups = useMemo(() => {
    if (!explore || !metaField) return [];
    const key = `meta_${metaField}`;
    return Array.from(new Set(explore.samples.map((s) => String(s[key] ?? "Unknown")))).sort();
  }, [explore, metaField]);

  const tfbStats = useMemo(() => {
    const vals = filteredSamples.map((s) => Number(s.tfb)).filter((v) => !Number.isNaN(v));
    if (!vals.length) return null;
    const sorted = [...vals].sort((a, b) => a - b);
    const q = (p: number) => sorted[Math.floor(p * (sorted.length - 1))];
    const psHigh = filteredSamples.reduce((sum, s) => sum + Number(s.ps_high ?? 0), 0);
    return {
      n: filteredSamples.length,
      ps_high: psHigh,
      mean: vals.reduce((a, b) => a + b, 0) / vals.length,
      median: q(0.5),
      q1: q(0.25),
      q3: q(0.75),
      min: sorted[0],
      max: sorted[sorted.length - 1],
    };
  }, [filteredSamples]);

  useEffect(() => {
    if (tfbStats) setCutoff(Math.round(tfbStats.median));
  }, [cohort, metaField, metaGroup, tfbStats]);

  const runKm = useCallback(async () => {
    if (!cohort) return;
    setLoading(true);
    setErr("");
    try {
      const q = new URLSearchParams({
        cohort,
        cutoff: String(cutoff),
      });
      if (metaField && metaGroup) {
        q.set("metadata_field", metaField);
        q.set("metadata_group", metaGroup);
      }
      const res = await fetch(`${getApiBase()}/api/ftr/km?${q}`);
      if (!res.ok) {
        const body = await res.json().catch(() => ({}));
        throw new Error(body.detail ?? res.statusText);
      }
      setKm(await res.json());
    } catch (e) {
      setErr(e instanceof Error ? e.message : "KM failed");
      setKm(null);
    } finally {
      setLoading(false);
    }
  }, [cohort, cutoff, metaField, metaGroup]);

  if (!cohorts.length) {
    return (
      <div className="card p-8 text-center text-[var(--muted)]">
        Explorer requires rebuilt FTR data with per-sample records. Run <code>scripts/build_data.py</code>.
      </div>
    );
  }

  return (
    <div className="space-y-6">
      <div className="card flex flex-wrap gap-4 p-4">
        <label className="text-sm">
          <span className="mb-1 block text-xs font-medium text-[var(--muted)]">Cohort</span>
          <select className="rounded-lg border px-3 py-2" value={cohort} onChange={(e) => setCohort(e.target.value)}>
            {cohorts.map((c) => (
              <option key={c} value={c}>{cohortLabel(c)}</option>
            ))}
          </select>
        </label>
        <label className="text-sm">
          <span className="mb-1 block text-xs font-medium text-[var(--muted)]">Metadata field</span>
          <select className="rounded-lg border px-3 py-2" value={metaField} onChange={(e) => { setMetaField(e.target.value); setMetaGroup(""); }}>
            <option value="">All samples</option>
            {(explore?.metadata_fields ?? []).map((f) => (
              <option key={f} value={f}>{f}</option>
            ))}
          </select>
        </label>
        {metaField && (
          <label className="text-sm">
            <span className="mb-1 block text-xs font-medium text-[var(--muted)]">Group</span>
            <select className="rounded-lg border px-3 py-2" value={metaGroup} onChange={(e) => setMetaGroup(e.target.value)}>
              <option value="">All groups</option>
              {metaGroups.map((g) => (
                <option key={g} value={g}>{g}</option>
              ))}
            </select>
          </label>
        )}
        {explore && (
          <p className="w-full text-xs text-[var(--muted)]">
            {(explore.survival_endpoints ?? []).some((e) => !e.includes("no KM curve"))
              ? `KM curve available with: ${(explore.survival_endpoints ?? []).filter((e) => !e.includes("no KM curve")).join(", ") || "—"}`
              : (explore.survival_endpoints ?? []).length
                ? `No complete KM endpoint. Partial metadata: ${explore.survival_endpoints.join(", ")}`
                : "No OS/time/event data available to generate survival curves for this cohort."}
          </p>
        )}
      </div>

      {tfbStats && (
        <div className="card grid gap-3 p-5 sm:grid-cols-2 lg:grid-cols-4">
          <Stat label="Samples" value={String(tfbStats.n)} />
          <Stat label="PS = 3 (high) events" value={String(tfbStats.ps_high)} />
          <Stat label="TFB mean / median" value={`${tfbStats.mean.toFixed(2)} / ${tfbStats.median.toFixed(2)}`} />
          <Stat label="TFB Q1 – Q3" value={`${tfbStats.q1.toFixed(1)} – ${tfbStats.q3.toFixed(1)}`} />
        </div>
      )}

      <div className="card p-5">
        <div className="flex items-center">
          <label className="block text-sm font-medium">
            TFB cutoff (HIGH if TFB &gt; cutoff): <strong>{cutoff}</strong>
          </label>
          <HelpTip text="Samples with TFB above the cutoff are labeled HIGH risk; the rest are LOW. Move the slider, then click Generate survival curve to refresh the Kaplan–Meier plot and log-rank p-value." />
        </div>
        {tfbStats && (
          <input
            type="range"
            min={Math.max(0, Math.floor(tfbStats.min))}
            max={Math.ceil(tfbStats.max)}
            value={cutoff}
            onChange={(e) => setCutoff(Number(e.target.value))}
            className="mt-3 w-full"
          />
        )}
        <button
          type="button"
          onClick={runKm}
          disabled={loading}
          className="mt-4 rounded-lg bg-[var(--primary)] px-4 py-2 text-sm font-medium text-white disabled:opacity-50"
        >
          {loading ? "Generating curve…" : "Generate survival curve"}
        </button>
        {err && <p className="mt-2 text-sm text-red-600">{err}</p>}
      </div>

      {km && (
        <FtrKmPanel km={km} cohort={cohort} cutoff={cutoff} metaLabel={metaGroup || "All samples"} />
      )}
    </div>
  );
}

function FtrKmPanel({
  km,
  cohort,
  cutoff,
  metaLabel,
}: {
  km: FtrKmResult;
  cohort: string;
  cutoff: number;
  metaLabel: string;
}) {
  const low = km.km_curves.filter((p) => p.group === "LOW");
  const high = km.km_curves.filter((p) => p.group === "HIGH");
  const sig = km.significant;
  const kmData: PlotParams["data"] = [
    { type: "scatter", mode: "lines", name: `LOW (TFB ≤ ${cutoff})`, x: low.map((p) => p.time), y: low.map((p) => p.survival), line: { color: "#0b4f8a", width: 2.5 } },
    { type: "scatter", mode: "lines", name: `HIGH (TFB > ${cutoff})`, x: high.map((p) => p.time), y: high.map((p) => p.survival), line: { color: sig ? "#dc2626" : "#94a3b8", width: 2.5 } },
  ];

  return (
    <div className={`card p-6 ${sig ? "ring-2 ring-emerald-400/50" : ""}`}>
      <h2 className="text-xl font-bold">{cohort} · {metaLabel}</h2>
      <div className="mt-3 grid gap-3 sm:grid-cols-4">
        <Stat label="TFB cutoff" value={String(cutoff)} />
        <Stat label="LOW n" value={String(km.risk_counts.LOW ?? 0)} />
        <Stat label="HIGH n" value={String(km.risk_counts.HIGH ?? 0)} />
        <Stat label="Log-rank p" value={km.logrank_p != null ? km.logrank_p.toExponential(2) : "—"} />
      </div>
      <p className={`mt-2 text-sm font-medium ${sig ? "text-emerald-700" : "text-[var(--muted)]"}`}>
        {sig ? "Significant separation (p < 0.05)" : "Not significant at this cutoff"}
      </p>
      <Plot
        data={kmData}
        layout={{
          title: { text: `Survival by TFB cutoff — ${cohort}` },
          xaxis: { title: { text: "Time" } },
          yaxis: { title: { text: "Survival probability" }, range: [0, 1.05] },
        }}
        className="mt-4 h-[400px]"
      />
    </div>
  );
}

function FtrPanel({
  label,
  model,
  tissue,
  highlightSignificant,
}: {
  label: string;
  model: FtrCohortModel;
  tissue?: string;
  highlightSignificant?: boolean;
}) {
  const low = model.km_curves?.filter((p) => p.group === "LOW") ?? [];
  const high = model.km_curves?.filter((p) => p.group === "HIGH") ?? [];
  const sig = model.logrank_p != null && model.logrank_p < 0.05;
  const tfbCut = model.tfb_cutoff ?? model.tfb_equiv_high;
  const cutDisplay = tfbCut != null && Number.isInteger(tfbCut) ? String(tfbCut) : tfbCut?.toFixed(2);
  const kmData: PlotParams["data"] = [
    { type: "scatter", mode: "lines", name: `LOW (TFB ≤ ${cutDisplay})`, x: low.map((p) => p.time), y: low.map((p) => p.survival), line: { color: "#0b4f8a", width: 2 } },
    { type: "scatter", mode: "lines", name: `HIGH (TFB > ${cutDisplay})`, x: high.map((p) => p.time), y: high.map((p) => p.survival), line: { color: highlightSignificant && sig ? "#dc2626" : "#64748b", width: 2 } },
  ];

  return (
    <div className={`card p-6 ${highlightSignificant && sig ? "ring-2 ring-emerald-400/40" : ""}`}>
      <div className="flex flex-wrap justify-between gap-3">
        <h2 className="text-lg font-bold">{label}{tissue && tissue !== "all" ? ` · ${TISSUE_LABELS[tissue] ?? tissue}` : ""}</h2>
        <span className="rounded-lg bg-[var(--surface-2)] px-3 py-1 font-mono text-xs">
          TFB cutoff={cutDisplay} · K={model.K} · Th={model.Th.toFixed(4)}
        </span>
      </div>
      {model.description && <p className="mt-2 text-xs text-[var(--muted)]">{model.description}</p>}
      <div className="mt-4 grid gap-3 sm:grid-cols-4">
        <Stat label="Samples (n)" value={String(model.n)} />
        <Stat label="HIGH risk" value={String(model.risk_counts?.HIGH ?? 0)} />
        <Stat label="LOW risk" value={String(model.risk_counts?.LOW ?? 0)} />
        <Stat label="Log-rank p" value={model.logrank_p != null ? model.logrank_p.toExponential(2) : "—"} />
      </div>
      {(low.length > 0 || high.length > 0) ? (
        <Plot
          data={kmData}
          layout={{
            xaxis: { title: { text: model.survival_endpoint?.toLowerCase().includes("month") ? "Time (months)" : "Time" } },
            yaxis: { title: { text: "Survival probability" }, range: [0, 1.05] },
          }}
          className="mt-4 h-[340px]"
        />
      ) : (
        <p className="mt-4 text-sm text-[var(--muted)]">Insufficient events for Kaplan–Meier curve.</p>
      )}
    </div>
  );
}

function Stat({ label, value }: { label: string; value: string }) {
  return (
    <div className="rounded-xl border border-[var(--border)] p-3 text-center">
      <p className="text-xs text-[var(--muted)]">{label}</p>
      <p className="font-bold">{value}</p>
    </div>
  );
}
