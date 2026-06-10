"use client";

import { useMemo } from "react";
import { Plot } from "./Plot";
import type { PlotParams } from "react-plotly.js";

type ExonSegment = { transcript: string; start: number; end: number; exonNumber: string };
type IsoRow = { transcript: string; breakpoint: number; count: number };

const ISO_COLORS = { low: "#A2CD5A", high: "#556B2F" };

export function IsoformExonPlot({
  data,
  exonTracks,
  position,
  gene,
}: {
  data: IsoRow[];
  exonTracks?: { segments?: ExonSegment[] };
  position: string;
  gene: string;
}) {
  if (!data.length) return <p className="p-4 text-sm text-[var(--muted)]">No isoform data</p>;

  const transcripts = Array.from(new Set(data.map((d) => d.transcript)));
  const tIndex = Object.fromEntries(transcripts.map((t, i) => [t, i]));
  const segments = exonTracks?.segments ?? [];

  const shapes: NonNullable<PlotParams["layout"]["shapes"]> = [];
  segments.forEach((seg) => {
    const y = tIndex[seg.transcript];
    if (y === undefined) return;
    shapes.push({
      type: "rect",
      xref: "x",
      yref: "y",
      x0: seg.start,
      x1: seg.end,
      y0: y - 0.22,
      y1: y + 0.22,
      fillcolor: "#1e293b",
      line: { width: 0 },
      opacity: 0.85,
    });
  });

  transcripts.forEach((tx, i) => {
    const pts = data.filter((d) => d.transcript === tx);
    if (!pts.length) return;
    const xs = pts.map((p) => p.breakpoint);
    shapes.push({
      type: "line",
      xref: "x",
      yref: "y",
      x0: Math.min(...xs),
      x1: Math.max(...xs),
      y0: i,
      y1: i,
      line: { color: "#cbd5e1", width: 3 },
    });
  });

  const traces: PlotParams["data"] = [{
    type: "scatter",
    mode: "markers",
    x: data.map((d) => d.breakpoint),
    y: data.map((d) => tIndex[d.transcript]),
    marker: {
      size: data.map((d) => 8 + Math.min(d.count * 2, 22)),
      color: data.map((d) => d.count),
      colorscale: [[0, ISO_COLORS.low], [1, ISO_COLORS.high]],
      showscale: true,
      colorbar: { title: { text: "Count" } },
      line: { width: 1, color: "#fff" },
    },
    text: data.map((d) => `Transcript: ${d.transcript}<br>BP: ${d.breakpoint}<br>Count: ${d.count}`),
    hoverinfo: "text",
  }];

  return (
    <Plot
      data={traces}
      layout={{
        title: { text: `${gene} (${position}′) — isoforms & exons`, font: { size: 13 } },
        shapes,
        xaxis: { title: { text: `Genomic breakpoint (${position}′)` } },
        yaxis: {
          tickmode: "array",
          tickvals: transcripts.map((_, i) => i),
          ticktext: transcripts,
          automargin: true,
          title: { text: "Transcript" },
        },
        margin: { l: 160, t: 50 },
      }}
      className="h-[340px]"
    />
  );
}

export function PartnerMatrixPlot({
  data,
  gene,
  position,
}: {
  data: Array<{ partner: string; breakpoint: number; count: number }>;
  gene: string;
  position: string;
}) {
  const partners = useMemo(() => {
    const totals = new Map<string, number>();
    data.forEach((d) => totals.set(d.partner, (totals.get(d.partner) ?? 0) + d.count));
    return Array.from(totals.keys()).sort((a, b) => (totals.get(b) ?? 0) - (totals.get(a) ?? 0));
  }, [data]);

  if (!data.length) return <p className="p-4 text-sm text-[var(--muted)]">No partner data</p>;

  const pIndex = Object.fromEntries(partners.map((p, i) => [p, i]));
  const nPartners = partners.length;
  const leftMargin = Math.min(260, Math.max(100, ...partners.map((p) => p.length * 7)));
  const chartHeight = Math.max(380, Math.min(920, nPartners * 26 + 120));

  const hoverText = data.map(
    (d) => `Partner: ${d.partner}<br>BP in ${gene}: ${d.breakpoint}<br>Frequency: ${d.count}`,
  );

  return (
    <Plot
      data={[{
        type: "scatter",
        mode: "markers",
        x: data.map((d) => d.breakpoint),
        y: data.map((d) => pIndex[d.partner]),
        marker: {
          size: data.map((d) => 8 + Math.min(d.count * 2, 20)),
          color: data.map((d) => d.count),
          colorscale: [[0, ISO_COLORS.low], [1, ISO_COLORS.high]],
          showscale: true,
          colorbar: { title: { text: "Frequency" }, len: 0.6 },
        },
        text: hoverText,
        hoverinfo: "text",
      }]}
      layout={{
        xaxis: { title: { text: `Breakpoint in ${gene} (${position}′)` } },
        yaxis: {
          tickmode: "array",
          tickvals: partners.map((_, i) => i),
          ticktext: partners,
          tickfont: { size: nPartners > 25 ? 9 : 11 },
          automargin: true,
          title: { text: "Partner" },
          range: [-0.5, nPartners - 0.5],
          fixedrange: true,
        },
        margin: { l: leftMargin, t: 30, b: 60, r: 80 },
        height: chartHeight,
      }}
      className="w-full"
    />
  );
}
