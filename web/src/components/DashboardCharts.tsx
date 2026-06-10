"use client";

import { useMemo, useState } from "react";
import type { DashboardData } from "@/lib/api";
import { Plot } from "./Plot";
import { GroupToggle } from "./GroupToggle";
import { HelpTip } from "./HelpTip";
import { GENES_OF_INTEREST_HELP } from "@/lib/genePanels";
import type { PlotParams } from "react-plotly.js";

const EVIDENCE_COLORS = { Diagnostic: "#1d4ed8", Prognostic: "#d97706", Therapeutic: "#059669" };

export function DashboardCharts({ data }: { data: DashboardData }) {
  const [groupBy, setGroupBy] = useState<"Cohort" | "Cancer">("Cohort");
  const [showPercent, setShowPercent] = useState(true);
  const bundle = data.by_group[groupBy];

  const pie: PlotParams["data"] = [{
    type: "pie",
    labels: data.cohort_pie.map((r) => r.Cohort),
    values: data.cohort_pie.map((r) => r.samples),
    textinfo: "label+percent",
    hole: 0.35,
  }];

  const cancers = Array.from(new Set(data.cancer_stacked.map((r) => r.Cancer)));
  const cohorts = Array.from(new Set(data.cancer_stacked.map((r) => r.Cohort)));
  const stacked: PlotParams["data"] = cohorts.map((c) => ({
    type: "bar" as const,
    name: c,
    x: cancers,
    y: cancers.map((can) => data.cancer_stacked.find((r) => r.Cancer === can && r.Cohort === c)?.n ?? 0),
  }));

  const tfbTraces = useMemo(() => {
    return Object.entries(bundle.tfb_box).map(([g, vals]) => ({
      type: "box" as const,
      name: g,
      y: vals,
      boxpoints: "all" as const,
      jitter: 0.3,
      marker: { size: 4, opacity: 0.5 },
    }));
  }, [bundle.tfb_box]);

  const { highBar, distBar, giChart, tkPctChart, tkRetChart, clinBar, clinYMax } = useMemo(() => {
    const highRows = bundle.high_counts;
    const highTotal = highRows.reduce((s, r) => s + r.n, 0) || 1;
    const highBarData: PlotParams["data"] = [{
      type: "bar",
      x: highRows.map((r) => r.group),
      y: highRows.map((r) => (showPercent ? (100 * r.n) / highTotal : r.n)),
      text: highRows.map((r) => (showPercent ? `${((100 * r.n) / highTotal).toFixed(1)}%` : String(r.n))),
      textposition: "outside",
      marker: { color: "#0b4f8a" },
    }];

    let codingRows = bundle.coding_counts ?? [];
    let nonCodingRows = bundle.non_coding_counts ?? [];
    if (!nonCodingRows.length && bundle.high_counts?.length && codingRows.length) {
      const highBy = Object.fromEntries(bundle.high_counts.map((r) => [r.group, r.n]));
      nonCodingRows = codingRows.map((r) => ({
        group: r.group,
        n: Math.max(0, (highBy[r.group] ?? 0) - r.n),
      }));
    } else if (!codingRows.length && bundle.protein_counts?.length) {
      codingRows = bundle.protein_counts;
      if (!nonCodingRows.length && bundle.high_counts?.length) {
        const highBy = Object.fromEntries(bundle.high_counts.map((r) => [r.group, r.n]));
        nonCodingRows = codingRows.map((r) => ({
          group: r.group,
          n: Math.max(0, (highBy[r.group] ?? 0) - r.n),
        }));
      }
    }
    const groups = Array.from(
      new Set([...codingRows.map((r) => r.group), ...nonCodingRows.map((r) => r.group)]),
    );
    const nFor = (rows: typeof codingRows, g: string) => rows.find((r) => r.group === g)?.n ?? 0;
    const distBarData: PlotParams["data"] = [
      {
        type: "bar",
        name: "Protein coding",
        x: groups,
        y: groups.map((g) => {
          const cod = nFor(codingRows, g);
          const non = nFor(nonCodingRows, g);
          const total = cod + non;
          if (total === 0) return 0;
          return showPercent ? (100 * cod) / total : cod;
        }),
        marker: { color: "#0d9488" },
      },
      {
        type: "bar",
        name: "Non-coding",
        x: groups,
        y: groups.map((g) => {
          const cod = nFor(codingRows, g);
          const non = nFor(nonCodingRows, g);
          const total = cod + non;
          if (total === 0) return 0;
          return showPercent ? (100 * non) / total : non;
        }),
        marker: { color: "#7c3aed" },
      },
    ];

    const giGroups = Array.from(new Set(bundle.gene_interest.map((r) => r.group_label)));
    const giX = Array.from(new Set(bundle.gene_interest.map((r) => r.group)));
    const giChartData: PlotParams["data"] = giGroups.map((g) => ({
      type: "bar" as const,
      name: g,
      x: giX,
      y: giX.map((x) => {
        const row = bundle.gene_interest.find((r) => r.group === x && r.group_label === g);
        return showPercent ? (row?.percent ?? 0) : (row?.n ?? 0);
      }),
    }));

    const tkPct = bundle.kinase_percentage;
    const tkPctX = Array.from(new Set(tkPct.map((r) => r.group)));
    const tkPctChartData: PlotParams["data"] = [
      {
        type: "bar" as const,
        name: "Kinase domain",
        x: tkPctX,
        y: tkPctX.map((x) => {
          const row = tkPct.find((r) => r.group === x && r.Kinase_Status === "Kinase domain");
          return showPercent ? (row?.Percent ?? 0) : (row?.Fusions ?? 0);
        }),
        marker: { color: "#2563eb" },
      },
      {
        type: "bar" as const,
        name: "Other",
        x: tkPctX,
        y: tkPctX.map((x) => {
          const row = tkPct.find((r) => r.group === x && r.Kinase_Status === "Other");
          return showPercent ? (row?.Percent ?? 0) : (row?.Fusions ?? 0);
        }),
        marker: { color: "#cbd5e1" },
      },
    ];

    const tkRet = bundle.kinase_retention;
    const tkRetX = Array.from(new Set(tkRet.map((r) => r.group)));
    const tkRetChartData: PlotParams["data"] = [
      {
        type: "bar" as const,
        name: "Kinase domain (100%)",
        x: tkRetX,
        y: tkRetX.map((x) => {
          const row = tkRet.find((r) => r.group === x && r.Kinase_Status === "Kinase domain (100%)");
          return showPercent ? (row?.Percent ?? 0) : (row?.Fusions ?? 0);
        }),
        marker: { color: "#2563eb" },
      },
      {
        type: "bar" as const,
        name: "Kinase domain (<100%)",
        x: tkRetX,
        y: tkRetX.map((x) => {
          const row = tkRet.find((r) => r.group === x && r.Kinase_Status === "Kinase domain (<100%)");
          return showPercent ? (row?.Percent ?? 0) : (row?.Fusions ?? 0);
        }),
        marker: { color: "#f97316" },
      },
    ];

    const clin = bundle.clinical_counts;
    const clinGroups = clin.map((r) => r.group);
    const evidenceTypes = [
      { key: "diagnostic" as const, label: "Diagnostic", pctKey: "diagnostic_pct" as const, color: EVIDENCE_COLORS.Diagnostic },
      { key: "therapeutic" as const, label: "Therapeutic", pctKey: "therapeutic_pct" as const, color: EVIDENCE_COLORS.Therapeutic },
      { key: "prognostic" as const, label: "Prognostic", pctKey: "prognostic_pct" as const, color: EVIDENCE_COLORS.Prognostic },
    ];
    const clinBarData: PlotParams["data"] = evidenceTypes.map(({ key, label, pctKey, color }) => ({
      type: "bar" as const,
      name: label,
      x: clinGroups,
      y: clin.map((r) => (showPercent ? r[pctKey] : r[key])),
      marker: { color },
    }));
    const maxClinY = showPercent
      ? Math.max(...clin.map((r) => r.diagnostic_pct + r.therapeutic_pct + r.prognostic_pct), 1)
      : Math.max(...clin.map((r) => r.diagnostic + r.therapeutic + r.prognostic), 1);

    return {
      highBar: highBarData,
      distBar: distBarData,
      giChart: giChartData,
      tkPctChart: tkPctChartData,
      tkRetChart: tkRetChartData,
      clinBar: clinBarData,
      clinYMax: maxClinY * 1.12,
    };
  }, [bundle, showPercent]);

  const evPie: PlotParams["data"] = [{
    type: "pie",
    labels: Object.keys(data.clinical_evidence_types),
    values: Object.values(data.clinical_evidence_types),
    marker: { colors: ["#1d4ed8", "#d97706", "#059669"] },
  }];

  return (
    <div className="space-y-6">
      <div className="grid gap-6 lg:grid-cols-2">
        <ChartCard
          title="Samples per Cohort"
          help="Number of RNA-seq samples in each cohort. Use this to see cohort size before comparing fusion metrics."
        >
          <Plot data={pie} className="h-[320px]" />
        </ChartCard>
        <ChartCard
          title="Samples per Cancer Type (by Cohort)"
          help="Sample counts split by cancer type and cohort. Useful when a cohort mixes or represents a single cancer context."
        >
          <Plot data={stacked} layout={{ barmode: "stack", xaxis: { tickangle: -30 } }} className="h-[320px]" />
        </ChartCard>
      </div>

      <GroupToggle groupBy={groupBy} onGroupBy={setGroupBy} showPercentToggle={false} />

      <ChartCard
        title={`Fusions per Sample by ${groupBy} (TFB high-confidence)`}
        help="Each point is one sample. Shows the distribution of high-confidence fusion counts (TFB) within each group. Compare spread and outliers across cohorts or cancer types."
      >
        <Plot data={tfbTraces} layout={{ yaxis: { title: { text: "Nº of Fusions" } }, xaxis: { tickangle: -45 } }} className="h-[300px]" />
      </ChartCard>

      <GroupToggle
        groupBy={groupBy}
        onGroupBy={setGroupBy}
        showPercent={showPercent}
        onShowPercent={setShowPercent}
        groupByToggle={false}
        percentHelp="Applies to the charts below (not the TFB boxplot). Percentages are relative within each bar group; counts show raw fusion events."
      />

      <ChartCard
        title="Fusions' Distributions (PS = high)"
        help="Left: share of all high-PS events by group. Right: stacked bars per group — 100% is all high-PS fusions in that group, split into protein coding vs non-coding. Use Percentages/Counts to switch between % composition and absolute counts."
      >
        <div className="grid gap-6 lg:grid-cols-2">
          <div>
            <p className="mb-2 text-sm text-[var(--muted)]">High-PS events by {groupBy.toLowerCase()}</p>
            <Plot
              data={highBar}
              layout={{
                yaxis: {
                  title: { text: showPercent ? "% of high-PS fusions" : "Total high-PS fusions" },
                  ticksuffix: showPercent ? "%" : undefined,
                },
                xaxis: { tickangle: -45 },
              }}
              className="h-[300px]"
            />
          </div>
          <div>
            <p className="mb-2 text-sm text-[var(--muted)]">Protein coding vs non-coding</p>
            <Plot
              data={distBar}
              layout={{
                barmode: "stack",
                showlegend: true,
                legend: { orientation: "h", y: 1.15 },
                yaxis: {
                  title: { text: showPercent ? "% of high-PS fusions" : "Count" },
                  ticksuffix: showPercent ? "%" : undefined,
                  ...(showPercent ? { range: [0, 100] } : {}),
                },
                xaxis: { tickangle: -45 },
              }}
              className="h-[300px]"
            />
          </div>
        </div>
      </ChartCard>

      <ChartCard
        title={`Kinase Fusions (PS = high) — by ${groupBy}`}
        help="Kinase-domain fusions among high-PS events. Left: events with any kinase domain vs other. Right: full kinase retention (100%) vs partial."
      >
        <div className="grid gap-6 lg:grid-cols-2">
          <div>
            <p className="mb-2 text-sm text-[var(--muted)]">Kinase domain presence</p>
            <Plot
              data={tkPctChart}
              layout={{
                barmode: showPercent ? "stack" : "group",
                yaxis: showPercent ? { ticksuffix: "%", range: [0, 100] } : { title: { text: "Nº of fusions" } },
                xaxis: { tickangle: -45 },
              }}
              className="h-[300px]"
            />
          </div>
          <div>
            <p className="mb-2 text-sm text-[var(--muted)]">Kinase domain retention (100% vs &lt;100%)</p>
            <Plot
              data={tkRetChart}
              layout={{
                barmode: "group",
                yaxis: showPercent ? { ticksuffix: "%" } : { title: { text: "Nº of fusions" } },
                xaxis: { tickangle: -45 },
              }}
              className="h-[300px]"
            />
          </div>
        </div>
      </ChartCard>

      <ChartCard
        title={`Genes of interest (${showPercent ? "%" : "counts"} of fusions per ${groupBy})`}
        help={GENES_OF_INTEREST_HELP}
      >
        <Plot
          data={giChart}
          layout={{
            barmode: "stack",
            yaxis: showPercent ? { ticksuffix: "%" } : { title: { text: "Fusion events" } },
            xaxis: { tickangle: -45 },
          }}
          className="h-[340px]"
        />
      </ChartCard>

      <div className="grid gap-6 lg:grid-cols-[minmax(200px,1fr)_minmax(0,2.5fr)]">
        <ChartCard
          title="Clinical evidence types (unique pairs, atlas-wide)"
          help="Atlas-wide count of unique gene–gene pairs with accepted clinical evidence, split by diagnostic, therapeutic, or prognostic role."
        >
          <Plot
            data={evPie}
            layout={{ showlegend: true, margin: { t: 30, b: 20, l: 20, r: 20 } }}
            className="h-[260px]"
          />
        </ChartCard>
        <ChartCard
          title={`Clinical fusions by ${groupBy}`}
          help="Unique fusion pairs with clinical evidence in each group, stacked by evidence type. Toggle Percentages/Counts to compare proportions or raw pair counts."
        >
          <Plot
            data={clinBar}
            layout={{
              barmode: "stack",
              yaxis: showPercent
                ? { title: { text: "% unique pairs" }, ticksuffix: "%", range: [0, clinYMax] }
                : { title: { text: "Unique pairs with evidence" }, range: [0, clinYMax] },
              xaxis: { tickangle: -45 },
              legend: { orientation: "h", y: 1.12 },
            }}
            className="h-[360px]"
          />
        </ChartCard>
      </div>

      <ChartCard
        title={`Potential targets heatmap (PS = high) — by ${groupBy}`}
        help="High-PS fusion events involving curated actionable genes (e.g. ALK, RET, NTRK). Darker cells mean more events for that gene in that group."
      >
        <Plot
          data={[{
            type: "heatmap",
            x: bundle.target_heatmap.genes,
            y: bundle.target_heatmap.groups,
            z: bundle.target_heatmap.z,
            colorscale: [
              [0, "#ffffff"],
              [0.01, "#bfdbfe"],
              [0.25, "#3b82f6"],
              [0.6, "#1d4ed8"],
              [1, "#0b4f8a"],
            ],
            zmin: 0,
            showscale: true,
          }]}
          layout={{ xaxis: { side: "bottom" } }}
          className="h-[420px]"
        />
      </ChartCard>
    </div>
  );
}

function ChartCard({
  title,
  help,
  children,
}: {
  title: string;
  help?: string;
  children: React.ReactNode;
}) {
  return (
    <div className="card p-5">
      <h2 className="mb-4 flex items-center text-lg font-semibold text-[var(--primary)]">
        <span>{title}</span>
        {help ? <HelpTip text={help} /> : null}
      </h2>
      {children}
    </div>
  );
}
