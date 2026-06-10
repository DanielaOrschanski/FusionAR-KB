"use client";

import { useMemo, useState } from "react";
import type { CohortProfile, CohortProfiles, CohortRow, MetadataComparison } from "@/lib/api";
import { Plot } from "./Plot";
import { HelpTip } from "./HelpTip";
import type { PlotParams } from "react-plotly.js";

const CIVIC_COLORS = { Diagnostic: "#1d4ed8", Prognostic: "#d97706", Therapeutic: "#059669" };

const BOXPLOT_COLORS = ["#0b4f8a", "#0d9488", "#7c3aed", "#d97706", "#059669", "#dc2626", "#6366f1"];

type Props = {
  cohorts: CohortRow[];
  profiles: CohortProfiles;
};

export function CohortsView({ cohorts, profiles }: Props) {
  const [selected, setSelected] = useState<string[]>([]);
  const [filter, setFilter] = useState("");

  const sorted = useMemo(
    () => [...cohorts].sort((a, b) => b.clinical_fusions - a.clinical_fusions),
    [cohorts],
  );

  const filtered = useMemo(() => {
    const q = filter.trim().toLowerCase();
    if (!q) return sorted;
    return sorted.filter(
      (c) => c.cohort.toLowerCase().includes(q) || (c.cancer ?? "").toLowerCase().includes(q),
    );
  }, [filter, sorted]);

  const activeProfiles = useMemo(
    () => selected.map((id) => profiles[id]).filter(Boolean) as CohortProfile[],
    [selected, profiles],
  );

  if (!cohorts.length) {
    return <div className="card p-8 text-center text-[var(--muted)]">No cohort data — start API and rebuild.</div>;
  }

  const toggle = (cohort: string) => {
    setSelected((prev) =>
      prev.includes(cohort) ? prev.filter((c) => c !== cohort) : [...prev, cohort],
    );
  };

  return (
    <div className="space-y-6">
      <section className="card p-5">
        <div className="flex flex-wrap items-end justify-between gap-4">
          <div>
          <div className="flex items-center gap-1">
            <h2 className="text-lg font-semibold text-[var(--primary)]">Select cohorts</h2>
            <HelpTip text="Pick one cohort for descriptive charts, or several to compare side by side. Clinical metrics use accepted fusion-level evidence matched to each cohort." />
          </div>
            <p className="mt-1 text-sm text-[var(--muted)]">
              Choose one cohort for descriptive charts, or two or more for comparative analysis.
              Clinical evidence is sourced from CIViC accepted summaries.
            </p>
          </div>
          <div className="flex flex-wrap gap-2">
            <button type="button" className="btn-secondary text-sm" onClick={() => setSelected(sorted.map((c) => c.cohort))}>
              Select all
            </button>
            <button type="button" className="btn-secondary text-sm" onClick={() => setSelected([])}>
              Clear
            </button>
          </div>
        </div>
        <input
          type="search"
          placeholder="Filter by cohort or cancer…"
          value={filter}
          onChange={(e) => setFilter(e.target.value)}
          className="mt-4 w-full max-w-md rounded-lg border border-[var(--border)] bg-[var(--surface)] px-3 py-2 text-sm"
        />
        <div className="mt-4 flex flex-wrap gap-2">
          {filtered.map((c) => {
            const on = selected.includes(c.cohort);
            return (
              <button
                key={c.cohort}
                type="button"
                onClick={() => toggle(c.cohort)}
                className={`rounded-full border px-3 py-1.5 text-sm transition ${
                  on
                    ? "border-[var(--primary)] bg-[var(--primary)] text-white"
                    : "border-[var(--border)] bg-[var(--surface-2)] hover:border-[var(--primary)]"
                }`}
              >
                {c.cohort}
                {c.cancer ? <span className="ml-1 opacity-75">· {c.cancer}</span> : null}
              </button>
            );
          })}
        </div>
      </section>

      {activeProfiles.length === 1 && <SingleCohortPanel profile={activeProfiles[0]} />}
      {activeProfiles.length >= 2 && <ComparePanel profiles={activeProfiles} />}
      {selected.length === 0 && <AllCohortsSummary cohorts={sorted} />}
    </div>
  );
}

function AllCohortsSummary({ cohorts }: { cohorts: CohortRow[] }) {
  const bar: PlotParams["data"] = [
    {
      type: "bar",
      name: "Diagnostic",
      x: cohorts.map((c) => c.cohort),
      y: cohorts.map((c) => c.diagnostic_fusions ?? 0),
      marker: { color: CIVIC_COLORS.Diagnostic },
    },
    {
      type: "bar",
      name: "Therapeutic",
      x: cohorts.map((c) => c.cohort),
      y: cohorts.map((c) => c.therapeutic_fusions ?? 0),
      marker: { color: CIVIC_COLORS.Therapeutic },
    },
    {
      type: "bar",
      name: "Prognostic",
      x: cohorts.map((c) => c.cohort),
      y: cohorts.map((c) => c.prognostic_fusions ?? 0),
      marker: { color: CIVIC_COLORS.Prognostic },
    },
  ];

  return (
    <div className="card p-5">
      <h2 className="mb-2 font-semibold text-[var(--primary)]">Clinical fusion pairs by cohort</h2>
      <p className="mb-4 text-sm text-[var(--muted)]">Select cohorts above to drill down or compare.</p>
      <Plot data={bar} layout={{ barmode: "group", xaxis: { tickangle: -45 }, legend: { orientation: "v", x: 1.02, y: 1, xanchor: "left", yanchor: "top" }, margin: { r: 130 } }} className="h-[400px]" />
    </div>
  );
}

function SingleCohortPanel({ profile }: { profile: CohortProfile }) {
  const civicBar: PlotParams["data"] = [
    { type: "bar", name: "Diagnostic", x: ["Clinical pairs"], y: [profile.diagnostic_fusions], marker: { color: CIVIC_COLORS.Diagnostic } },
    { type: "bar", name: "Therapeutic", x: ["Clinical pairs"], y: [profile.therapeutic_fusions], marker: { color: CIVIC_COLORS.Therapeutic } },
    { type: "bar", name: "Prognostic", x: ["Clinical pairs"], y: [profile.prognostic_fusions], marker: { color: CIVIC_COLORS.Prognostic } },
  ];

  const tfbHist: PlotParams["data"] = profile.tfb_values.length
    ? [{
        type: "histogram",
        x: profile.tfb_values,
        name: "TFB (high-confidence fusions per sample)",
        marker: { color: "#0b4f8a" },
      }]
    : [];

  const topFusions: PlotParams["data"] = [{
    type: "bar",
    orientation: "h",
    y: profile.top_fusions.map((f) => f.fusion).reverse(),
    x: profile.top_fusions.map((f) => f.events).reverse(),
    marker: {
      color: profile.top_fusions.map((f) =>
        f.therapeutic ? CIVIC_COLORS.Therapeutic : f.diagnostic ? CIVIC_COLORS.Diagnostic : f.prognostic ? CIVIC_COLORS.Prognostic : "#94a3b8",
      ).reverse(),
    },
    text: profile.top_fusions.map((f) => `${f.events} ev · ${f.samples} samp`).reverse(),
    textposition: "outside",
  }];

  return (
    <div className="space-y-6">
      <section className="card p-5">
        <h2 className="text-xl font-bold text-[var(--primary)]">{profile.cohort}</h2>
        <p className="text-sm text-[var(--muted)]">{profile.cancer ?? "Mixed / unknown cancer"} · {profile.n_samples} samples</p>
        <div className="mt-4 grid gap-3 sm:grid-cols-3">
          <Stat label="Unique fusion pairs (gene1–gene2)" value={String(profile.unique_fusions)} />
          <Stat
            label="Samples with clinical evidence"
            value={String(profile.n_samples_clinical ?? 0)}
            sub={`of ${profile.n_samples} samples`}
          />
          <Stat
            label="Metadata categories"
            value={String(profile.n_metadata_fields ?? 0)}
            sub="fields usable to stratify samples"
          />
        </div>
      </section>

      <div className="grid gap-6 lg:grid-cols-2">
        <div className="card p-5">
          <div className="mb-4 flex items-center">
            <h3 className="font-semibold">High-PS fusions per sample</h3>
            <HelpTip text="Distribution of high-confidence fusion counts per sample in this cohort. Only fusions with PS = 3 (high) are counted. PS (prediction score) reflects fusion call confidence from the caller." />
          </div>
          {tfbHist.length ? (
            <Plot data={tfbHist} layout={{ xaxis: { title: { text: "High-PS fusions per sample (PS = 3)" } } }} className="h-[280px]" />
          ) : (
            <p className="text-sm text-[var(--muted)]">No TFB data for this cohort.</p>
          )}
        </div>
        <div className="card p-5">
          <div className="mb-4 flex items-center">
            <h3 className="font-semibold">Clinical evidence by type</h3>
            <HelpTip text="Unique fusion pairs in this cohort with clinical evidence, split by diagnostic, therapeutic, or prognostic annotations." />
          </div>
          <Plot data={civicBar} layout={{ barmode: "group", yaxis: { title: { text: "Unique pairs" } } }} className="h-[280px]" />
        </div>
      </div>

      <MetadataComparisonPanel key={profile.cohort} comparisons={profile.metadata_comparisons ?? []} cohort={profile.cohort} />

      <div className="grid gap-6 lg:grid-cols-2">
        {profile.cancer_breakdown.length > 1 && (
          <div className="card p-5">
            <h3 className="mb-4 font-semibold">Samples by cancer type</h3>
            <Plot
              data={[{ type: "pie", labels: profile.cancer_breakdown.map((r) => r.label), values: profile.cancer_breakdown.map((r) => r.n_samples), hole: 0.35 }]}
              className="h-[260px]"
            />
          </div>
        )}
        {profile.tissue_breakdown.length > 0 && (
          <div className="card p-5">
            <h3 className="mb-4 font-semibold">Samples by tissue</h3>
            <Plot
              data={[{ type: "pie", labels: profile.tissue_breakdown.map((r) => r.label ?? "Unknown"), values: profile.tissue_breakdown.map((r) => r.n_samples), hole: 0.35 }]}
              className="h-[260px]"
            />
          </div>
        )}
      </div>

      <div className="card p-5">
        <h3 className="mb-4 font-semibold">Top fusion pairs</h3>
        <p className="mb-2 text-xs text-[var(--muted)]">Bar color indicates clinical evidence type when present.</p>
        <Plot data={topFusions} layout={{ margin: { l: 120 }, xaxis: { title: { text: "Events" } } }} className="h-[360px]" />
      </div>

      {profile.target_genes.length > 0 && (
        <div className="card p-5">
          <h3 className="mb-4 font-semibold">Potential target genes (PS = high)</h3>
          <Plot
            data={[{ type: "bar", x: profile.target_genes.map((g) => g.gene), y: profile.target_genes.map((g) => g.events), marker: { color: "#7c3aed" } }]}
            className="h-[240px]"
          />
        </div>
      )}

      <CivicEvidenceTable evidence={profile.civic_evidence} cohort={profile.cohort} />
    </div>
  );
}

function ComparePanel({ profiles }: { profiles: CohortProfile[] }) {
  const names = profiles.map((p) => p.cohort);

  const civicCompare: PlotParams["data"] = [
    { type: "bar", name: "Diagnostic", x: names, y: profiles.map((p) => p.diagnostic_fusions), marker: { color: CIVIC_COLORS.Diagnostic } },
    { type: "bar", name: "Therapeutic", x: names, y: profiles.map((p) => p.therapeutic_fusions), marker: { color: CIVIC_COLORS.Therapeutic } },
    { type: "bar", name: "Prognostic", x: names, y: profiles.map((p) => p.prognostic_fusions), marker: { color: CIVIC_COLORS.Prognostic } },
  ];

  const civicPctCompare: PlotParams["data"] = [
    { type: "bar", name: "Diagnostic %", x: names, y: profiles.map((p) => p.diagnostic_pct), marker: { color: CIVIC_COLORS.Diagnostic } },
    { type: "bar", name: "Therapeutic %", x: names, y: profiles.map((p) => p.therapeutic_pct), marker: { color: CIVIC_COLORS.Therapeutic } },
    { type: "bar", name: "Prognostic %", x: names, y: profiles.map((p) => p.prognostic_pct), marker: { color: CIVIC_COLORS.Prognostic } },
  ];

  const tfbBox: PlotParams["data"] = profiles
    .filter((p) => p.tfb_values.length > 0)
    .map((p) => ({
      type: "box" as const,
      name: p.cohort,
      y: p.tfb_values,
      boxpoints: "outliers" as const,
    }));

  const insights = buildCompareInsights(profiles);

  return (
    <div className="space-y-6">
      <section className="card p-5">
        <h2 className="text-xl font-bold text-[var(--primary)]">Comparative analysis</h2>
        <p className="mt-1 text-sm text-[var(--muted)]">
          Comparing {profiles.length} cohorts — clinical metrics from CIViC accepted evidence on unique fusion pairs.
        </p>
        <ul className="mt-4 space-y-2 text-sm">
          {insights.map((line) => (
            <li key={line} className="rounded-lg bg-[var(--surface-2)] px-3 py-2">{line}</li>
          ))}
        </ul>
      </section>

      <div className="grid gap-6 lg:grid-cols-2">
        <div className="card p-5">
          <h3 className="mb-4 font-semibold">Clinical pairs by type (counts)</h3>
          <Plot data={civicCompare} layout={{ barmode: "group", xaxis: { tickangle: -20 }, legend: { orientation: "h" } }} className="h-[320px]" />
        </div>
        <div className="card p-5">
          <h3 className="mb-4 font-semibold">Clinical pairs by type (% of unique pairs)</h3>
          <Plot data={civicPctCompare} layout={{ barmode: "group", yaxis: { ticksuffix: "%" }, xaxis: { tickangle: -20 } }} className="h-[320px]" />
        </div>
      </div>

      <div className="card p-5">
        <div className="mb-4 flex items-center">
          <h3 className="font-semibold">High-PS fusions per sample</h3>
          <HelpTip text="Distribution of high-confidence fusion counts per sample across selected cohorts. Only fusions with PS = 3 (high) are counted. PS (prediction score) reflects fusion call confidence from the caller." />
        </div>
        {tfbBox.length ? (
          <Plot data={tfbBox} layout={{ yaxis: { title: { text: "High-PS fusions per sample (PS = 3)" } } }} className="h-[320px]" />
        ) : (
          <p className="text-sm text-[var(--muted)]">No TFB data available for selected cohorts.</p>
        )}
      </div>

      <div className="card overflow-x-auto">
        <h3 className="border-b border-[var(--border)] p-4 font-semibold">Side-by-side metrics</h3>
        <table className="w-full min-w-[720px] text-left text-sm">
          <thead className="bg-[var(--surface-2)]">
            <tr>
              <th className="p-3">Metric</th>
              {profiles.map((p) => (
                <th key={p.cohort} className="p-3">{p.cohort}</th>
              ))}
            </tr>
          </thead>
          <tbody>
            {(
              [
                ["Samples", (p: CohortProfile) => String(p.n_samples)],
                ["Unique pairs", (p: CohortProfile) => String(p.unique_fusions)],
                ["Samples w/ clinical evidence", (p: CohortProfile) => String(p.n_samples_clinical ?? 0)],
                ["Metadata categories", (p: CohortProfile) => String(p.n_metadata_fields ?? 0)],
              ] as [string, (p: CohortProfile) => string | number][]
            ).map(([label, fn]) => (
              <tr key={label} className="border-t border-[var(--border)]">
                <td className="p-3 font-medium">{label}</td>
                {profiles.map((p) => (
                  <td key={p.cohort} className="p-3">{String(fn(p))}</td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </div>

      {profiles.map((p) => (
        <CivicEvidenceTable key={p.cohort} evidence={p.civic_evidence} cohort={p.cohort} compact />
      ))}
    </div>
  );
}

function CivicEvidenceTable({
  evidence,
  cohort,
  compact = false,
}: {
  evidence: CohortProfile["civic_evidence"];
  cohort: string;
  compact?: boolean;
}) {
  if (!evidence.length) {
    return (
      <div className="card p-5 text-sm text-[var(--muted)]">
        No CIViC accepted evidence for fusion pairs observed in {cohort}.
      </div>
    );
  }

  return (
    <div className="card overflow-x-auto">
      <h3 className="border-b border-[var(--border)] p-4 font-semibold">
        CIViC evidence — {cohort}
        {!compact && <span className="ml-2 text-sm font-normal text-[var(--muted)]">({evidence.length} records)</span>}
      </h3>
      <table className="w-full min-w-[880px] text-left text-sm">
        <thead className="bg-[var(--surface-2)]">
          <tr>
            <th className="p-3">Fusion</th>
            <th className="p-3">Type</th>
            <th className="p-3">Level</th>
            <th className="p-3">Disease</th>
            <th className="p-3">Statement</th>
            <th className="p-3">CIViC</th>
          </tr>
        </thead>
        <tbody>
          {evidence.map((ev, i) => (
            <tr key={`${ev.fusion}-${ev.type}-${i}`} className="border-t border-[var(--border)]">
              <td className="p-3 font-medium">{ev.fusion}</td>
              <td className="p-3">
                <span
                  className="rounded px-2 py-0.5 text-xs font-medium text-white"
                  style={{ background: CIVIC_COLORS[ev.type as keyof typeof CIVIC_COLORS] ?? "#64748b" }}
                >
                  {ev.type}
                </span>
              </td>
              <td className="p-3">{ev.level ?? "—"}</td>
              <td className="p-3 text-[var(--muted)]">{ev.disease ?? "—"}</td>
              <td className="max-w-md p-3 text-[var(--muted)]">{ev.statement ?? "—"}</td>
              <td className="p-3">
                {ev.url ? (
                  <a href={ev.url} target="_blank" rel="noopener noreferrer" className="text-[var(--primary)] underline">
                    View
                  </a>
                ) : "—"}
              </td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function Stat({ label, value, sub }: { label: string; value: string; sub?: string }) {
  return (
    <div className="rounded-lg border border-[var(--border)] bg-[var(--surface-2)] p-3">
      <p className="text-xs text-[var(--muted)]">{label}</p>
      <p className="text-xl font-bold">{value}</p>
      {sub ? <p className="text-xs text-[var(--muted)]">{sub}</p> : null}
    </div>
  );
}

type MetricKey = "events_per_sample" | "n_events" | "unique_pairs" | "mean_tfb" | "ps_high";

const METRIC_OPTIONS: { key: MetricKey; label: string; format: (g: MetadataComparison["groups"][0]) => number | null }[] = [
  { key: "events_per_sample", label: "Fusion events / sample", format: (g) => g.events_per_sample },
  { key: "n_events", label: "Total fusion events", format: (g) => g.n_events },
  { key: "unique_pairs", label: "Unique fusion pairs", format: (g) => g.unique_pairs },
  { key: "mean_tfb", label: "Mean TFB (high-confidence)", format: (g) => g.mean_tfb },
  { key: "ps_high", label: "PS = high events", format: (g) => g.ps_high },
];

function MetadataComparisonPanel({
  comparisons,
  cohort,
}: {
  comparisons: MetadataComparison[];
  cohort: string;
}) {
  const defaultField = comparisons.find((c) => c.field === "tissue")?.field ?? comparisons[0]?.field ?? "";
  const [field, setField] = useState(defaultField);
  const [metric, setMetric] = useState<MetricKey>("events_per_sample");

  const active = useMemo(
    () => comparisons.find((c) => c.field === field) ?? comparisons[0],
    [comparisons, field],
  );

  if (!comparisons.length) {
    return (
      <div className="card p-5">
        <h3 className="font-semibold text-[var(--primary)]">Metadata vs fusion burden</h3>
        <p className="mt-2 text-sm text-[var(--muted)]">
          No stratifiable sample metadata found for {cohort} (need categorical fields with at least two groups).
        </p>
      </div>
    );
  }

  const metricDef = METRIC_OPTIONS.find((m) => m.key === metric)!;
  const labels = active.groups.map((g) => g.label);

  const mainChart: PlotParams["data"] = metric === "events_per_sample"
    ? active.groups.map((g, i) => {
        const color = BOXPLOT_COLORS[i % BOXPLOT_COLORS.length];
        return {
          type: "box" as const,
          name: g.label,
          y: g.sample_event_counts ?? [],
          boxpoints: "all" as const,
          jitter: 0.35,
          pointpos: 0,
          marker: { size: 5, opacity: 0.75, color },
          line: { color, width: 1.5 },
          fillcolor: `${color}33`,
        };
      })
    : [{
        type: "bar",
        x: labels,
        y: active.groups.map((g) => metricDef.format(g) ?? 0),
        marker: { color: "#0b4f8a" },
        text: active.groups.map((g) => {
          const v = metricDef.format(g) ?? 0;
          return metric === "events_per_sample" || metric === "mean_tfb" ? v.toFixed(2) : String(v);
        }),
        textposition: "outside",
      }];

  const civicBar: PlotParams["data"] = [
    { type: "bar", name: "Diagnostic", x: labels, y: active.groups.map((g) => g.diagnostic_fusions), marker: { color: CIVIC_COLORS.Diagnostic } },
    { type: "bar", name: "Therapeutic", x: labels, y: active.groups.map((g) => g.therapeutic_fusions), marker: { color: CIVIC_COLORS.Therapeutic } },
  ];

  const insight = buildMetadataInsight(active, metric);

  return (
    <section className="card p-5">
      <div className="flex items-center">
        <h3 className="text-lg font-semibold text-[var(--primary)]">Metadata vs fusion burden</h3>
        <HelpTip text="Choose a sample metadata field and a metric to compare groups within the cohort. Fusion events per sample shows the distribution across individual samples; other metrics show group summaries." />
      </div>

      <div className="mt-4 flex flex-wrap gap-4">
        <label className="text-sm">
          <span className="mb-1 block font-medium text-[var(--muted)]">Metadata field</span>
          <select
            value={field}
            onChange={(e) => setField(e.target.value)}
            className="rounded-lg border border-[var(--border)] bg-[var(--surface)] px-3 py-2"
          >
            {comparisons.map((c) => (
              <option key={c.field} value={c.field}>
                {c.label} ({c.n_groups} groups)
              </option>
            ))}
          </select>
        </label>
        <label className="text-sm">
          <span className="mb-1 block font-medium text-[var(--muted)]">Metric</span>
          <select
            value={metric}
            onChange={(e) => setMetric(e.target.value as MetricKey)}
            className="rounded-lg border border-[var(--border)] bg-[var(--surface)] px-3 py-2"
          >
            {METRIC_OPTIONS.map((m) => (
              <option key={m.key} value={m.key}>{m.label}</option>
            ))}
          </select>
        </label>
      </div>

      {insight ? (
        <p className="mt-4 rounded-lg bg-[var(--surface-2)] px-3 py-2 text-sm">{insight}</p>
      ) : null}

      <div className="mt-6 grid gap-6 lg:grid-cols-2">
        <div>
          <h4 className="mb-2 text-sm font-medium">
            {metric === "events_per_sample"
              ? `Fusion events per sample by ${active.label.toLowerCase()}`
              : `${metricDef.label} by ${active.label.toLowerCase()}`}
          </h4>
          <Plot
            data={mainChart}
            layout={{
              yaxis: { title: { text: metric === "events_per_sample" ? "Fusion events per sample" : metricDef.label } },
              xaxis: { tickangle: metric === "events_per_sample" ? 0 : labels.some((l) => l.length > 14) ? -25 : 0 },
              margin: { t: 20 },
              showlegend: metric === "events_per_sample",
            }}
            className="h-[300px]"
          />
        </div>
        <div>
          <h4 className="mb-2 text-sm font-medium">Fusions with clinical relevance by {active.label.toLowerCase()}</h4>
          <Plot
            data={civicBar}
            layout={{ barmode: "group", yaxis: { title: { text: "Unique pairs" } }, legend: { orientation: "h" } }}
            className="h-[300px]"
          />
        </div>
      </div>

      <div className="mt-4 overflow-x-auto">
        <table className="w-full min-w-[720px] text-left text-sm">
          <thead className="border-b border-[var(--border)] bg-[var(--surface-2)]">
            <tr>
              <th className="p-2">{active.label}</th>
              <th className="p-2">Samples</th>
              <th className="p-2">Events</th>
              <th className="p-2">Events/sample</th>
              <th className="p-2">Unique pairs</th>
              <th className="p-2">Mean TFB</th>
              <th className="p-2">PS high</th>
              <th className="p-2">CIViC diag.</th>
              <th className="p-2">CIViC ther.</th>
            </tr>
          </thead>
          <tbody>
            {active.groups.map((g) => (
              <tr key={g.label} className="border-b border-[var(--border)]">
                <td className="p-2 font-medium">{g.label}</td>
                <td className="p-2">{g.n_samples}</td>
                <td className="p-2">{g.n_events.toLocaleString()}</td>
                <td className="p-2">{g.events_per_sample.toFixed(2)}</td>
                <td className="p-2">{g.unique_pairs}</td>
                <td className="p-2">{g.mean_tfb?.toFixed(1) ?? "—"}</td>
                <td className="p-2">{g.ps_high.toLocaleString()}</td>
                <td className="p-2">{g.diagnostic_fusions}</td>
                <td className="p-2">{g.therapeutic_fusions}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  );
}

function buildMetadataInsight(comparison: MetadataComparison, metric: MetricKey): string | null {
  if (comparison.groups.length < 2) return null;
  const metricFn = METRIC_OPTIONS.find((m) => m.key === metric)!.format;
  const ranked = [...comparison.groups].sort((a, b) => (metricFn(b) ?? 0) - (metricFn(a) ?? 0));
  const top = ranked[0];
  const second = ranked[1];
  const topVal = metricFn(top) ?? 0;
  const secondVal = metricFn(second) ?? 0;
  if (topVal === 0 && secondVal === 0) return null;

  const metricLabel = METRIC_OPTIONS.find((m) => m.key === metric)!.label.toLowerCase();
  let diff = "";
  if (secondVal > 0) {
    const pct = ((topVal - secondVal) / secondVal) * 100;
    diff = ` (+${pct.toFixed(0)}% vs ${second.label})`;
  }
  const fmt = (v: number) => (Number.isInteger(v) ? String(v) : v.toFixed(2));
  return `${top.label} shows the highest ${metricLabel} (${fmt(topVal)}${diff}) when stratifying by ${comparison.label.toLowerCase()}.`;
}

function buildCompareInsights(profiles: CohortProfile[]): string[] {
  const lines: string[] = [];
  const by = (fn: (p: CohortProfile) => number) =>
    [...profiles].sort((a, b) => fn(b) - fn(a));

  const tfbLeader = by((p) => p.mean_tfb ?? -1)[0];
  if (tfbLeader?.mean_tfb != null) {
    lines.push(`${tfbLeader.cohort} has the highest mean TFB (${tfbLeader.mean_tfb.toFixed(1)} high-confidence fusions per sample).`);
  }

  const diagLeader = by((p) => p.diagnostic_pct)[0];
  if (diagLeader.diagnostic_fusions > 0) {
    lines.push(`${diagLeader.cohort} leads in diagnostic CIViC pairs (${diagLeader.diagnostic_fusions} pairs, ${diagLeader.diagnostic_pct}% of unique pairs).`);
  }

  const therLeader = by((p) => p.therapeutic_pct)[0];
  if (therLeader.therapeutic_fusions > 0) {
    lines.push(`${therLeader.cohort} has the greatest share of targetable (therapeutic) CIViC pairs (${therLeader.therapeutic_fusions} pairs, ${therLeader.therapeutic_pct}%).`);
  }

  const clinLeader = by((p) => p.clinical_pct)[0];
  if (clinLeader.clinical_fusions > 0) {
    lines.push(`${clinLeader.cohort} shows the highest overall CIViC clinical coverage (${clinLeader.clinical_pct}% of unique fusion pairs).`);
  }

  if (lines.length === 0) {
    lines.push("Selected cohorts have limited CIViC evidence on observed fusion pairs.");
  }

  return lines;
}
