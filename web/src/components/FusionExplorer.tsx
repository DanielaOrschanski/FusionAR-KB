"use client";

import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { ClinicalBadge } from "./ClinicalBadge";
import { DomainPanel } from "./DomainPanel";
import { ExternalLinks } from "./ExternalLinks";
import { IsoformExonPlot, PartnerMatrixPlot } from "./IsoformExonPlot";
import { Plot } from "./Plot";
import type { PlotParams } from "react-plotly.js";
import type { FusionItem } from "@/lib/api";
import { HelpTip } from "./HelpTip";
import { Search } from "lucide-react";
import { getApiBase } from "@/lib/apiBase";

const PARTNERS_HELP =
  "Partner matrix for the queried gene at the selected 5′ or 3′ position. Rows are partner genes and columns are genomic breakpoints; cell intensity reflects how many fusion events match that partner–breakpoint combination.";

const ISOFORMS_HELP =
  "Exon-level view of fusion breakpoints across transcript isoforms. Each marker shows where fusions break on a transcript; size reflects event frequency at that transcript and position.";

type ExonTracks = { segments?: Array<{ transcript: string; start: number; end: number; exonNumber: string }> };

type GeneSearchResult = {
  empty: boolean;
  mode: "gene";
  gene: string;
  position: string;
  links?: Record<string, string>;
  summary?: Record<string, number>;
  partners?: { partner: string; events: number; samples: number }[];
  samples_per_cohort?: { Cohort: string; samples: number }[];
  isoform_scatter?: Array<{ transcript: string; breakpoint: number; count: number }>;
  partner_matrix?: Array<{ partner: string; breakpoint: number; count: number }>;
  breakpoint_diversity?: Array<{ breakpoint: number; count: number }>;
  transcript_diversity?: Array<{ transcript: string; count: number }>;
  fusion_pairs?: FusionItem[];
  exon_tracks?: ExonTracks;
};

type FusionSearchResult = {
  empty: boolean;
  mode: "fusion";
  gene1: string;
  gene2: string;
  fusion: string;
  links_fusion?: Record<string, string>;
  links_gene1?: Record<string, string>;
  links_gene2?: Record<string, string>;
  summary?: Record<string, number>;
  samples_per_cohort?: { Cohort: string; samples: number }[];
  isoform_5?: Array<{ transcript: string; breakpoint: number; count: number }>;
  isoform_3?: Array<{ transcript: string; breakpoint: number; count: number }>;
  breakpoint_diversity_5?: Array<{ breakpoint: number; count: number }>;
  breakpoint_diversity_3?: Array<{ breakpoint: number; count: number }>;
  transcript_diversity_5?: Array<{ transcript: string; count: number }>;
  transcript_diversity_3?: Array<{ transcript: string; count: number }>;
  exon_tracks_5?: ExonTracks;
  exon_tracks_3?: ExonTracks;
  catalog?: FusionItem;
};

type FusionEvent = {
  fusion: string;
  fes: string;
  bes1: string;
  bes2: string;
  ps: string;
  retained_domains: string;
  breakpoint1: number;
  breakpoint2: number;
  transcript_id1: string;
  transcript_id2: string;
  peptide_sequence: string;
  exon1: string;
  exon2: string;
  n_events: number;
  has_plot: boolean;
};

type Detail = FusionItem & {
  clinical?: { flags: Record<string, boolean | string | null>; evidence: Array<Record<string, string>> };
  links?: Record<string, string>;
  links_gene1?: Record<string, string>;
  links_gene2?: Record<string, string>;
  isoforms?: { iso5?: Array<{ transcript: string; breakpoint: number; count: number }>; iso3?: Array<{ transcript: string; breakpoint: number; count: number }> };
  exon_tracks_5?: ExonTracks;
  exon_tracks_3?: ExonTracks;
  domain_retention?: { n_events: number; domains: Array<{ name: string; n_total: number; n_full: number; pct_full: number }> };
  exon_pair_diversity?: Array<{ exon5: string; exon3: string; label: string; count: number }>;
  fusion_product_stats?: {
    n_events: number;
    coding: Array<{ label: string; count: number }>;
    reading_frame: Array<{ frame: string; label: string; count: number }>;
    ps: Array<{ label: string; count: number }>;
  };
  events?: FusionEvent[];
};

type SearchMode = "gene" | "fusion";

function parseFusionInput(raw: string): { g5: string; g3: string } | null {
  const t = raw.trim();
  const m = t.match(/^([A-Za-z0-9]+)\s*[-–—:]\s*([A-Za-z0-9]+)$/i);
  if (m) return { g5: m[1].toUpperCase(), g3: m[2].toUpperCase() };
  return null;
}

function GeneSuggestInput({
  value,
  onChange,
  onPick,
  placeholder,
  className = "",
}: {
  value: string;
  onChange: (v: string) => void;
  onPick?: (v: string) => void;
  placeholder: string;
  className?: string;
}) {
  const [open, setOpen] = useState(false);
  const [suggestions, setSuggestions] = useState<string[]>([]);
  const wrapRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    const q = value.trim();
    if (q.length < 1) {
      setSuggestions([]);
      return;
    }
    const t = setTimeout(() => {
      fetch(`${getApiBase()}/api/genes?q=${encodeURIComponent(q)}&limit=12`)
        .then((r) => r.json())
        .then((d: { genes: string[] }) => setSuggestions(d.genes ?? []))
        .catch(() => setSuggestions([]));
    }, 200);
    return () => clearTimeout(t);
  }, [value]);

  useEffect(() => {
    const onDoc = (e: MouseEvent) => {
      if (wrapRef.current && !wrapRef.current.contains(e.target as Node)) setOpen(false);
    };
    document.addEventListener("mousedown", onDoc);
    return () => document.removeEventListener("mousedown", onDoc);
  }, []);

  const filtered = useMemo(() => {
    const q = value.trim().toUpperCase();
    if (!q) return suggestions;
    return suggestions.filter((g) => g.toUpperCase().includes(q));
  }, [suggestions, value]);

  return (
    <div ref={wrapRef} className={`relative ${className}`}>
      <Search className="absolute left-3 top-2.5 h-4 w-4 text-[var(--muted)]" />
      <input
        className="w-full rounded-lg border border-[var(--border)] bg-[var(--surface-2)] py-2 pl-9 pr-3 text-sm outline-none focus:border-[var(--primary)]"
        placeholder={placeholder}
        value={value}
        onChange={(e) => { onChange(e.target.value); setOpen(true); }}
        onFocus={() => setOpen(true)}
        onKeyDown={(e) => { if (e.key === "Escape") setOpen(false); }}
        autoComplete="off"
      />
      {open && filtered.length > 0 && (
        <ul className="absolute z-20 mt-1 max-h-48 w-full overflow-y-auto rounded-lg border border-[var(--border)] bg-white shadow-lg">
          {filtered.map((g) => (
            <li key={g}>
              <button
                type="button"
                className="block w-full px-3 py-2 text-left text-sm hover:bg-[var(--surface-2)]"
                onMouseDown={(e) => {
                  e.preventDefault();
                  onChange(g);
                  onPick?.(g);
                  setOpen(false);
                }}
              >
                {g}
              </button>
            </li>
          ))}
        </ul>
      )}
    </div>
  );
}

export function FusionExplorer() {
  const [mode, setMode] = useState<SearchMode>("gene");
  const [gene, setGene] = useState("");
  const [position, setPosition] = useState<"5" | "3">("3");
  const [gene5, setGene5] = useState("");
  const [gene3, setGene3] = useState("");
  const [fusionQuery, setFusionQuery] = useState("");
  const [geneResult, setGeneResult] = useState<GeneSearchResult | null>(null);
  const [fusionResult, setFusionResult] = useState<FusionSearchResult | null>(null);
  const [selected, setSelected] = useState<Detail | null>(null);
  const [loading, setLoading] = useState(false);
  const [detailLoading, setDetailLoading] = useState(false);
  const [detailError, setDetailError] = useState<string | null>(null);

  const searchGene = useCallback(async () => {
    if (!gene.trim()) return;
    setLoading(true);
    setSelected(null);
    setDetailError(null);
    setFusionResult(null);
    const res = await fetch(`${getApiBase()}/api/gene-search?gene=${encodeURIComponent(gene.trim())}&position=${position}`);
    setGeneResult(await res.json());
    setLoading(false);
  }, [gene, position]);

  async function loadDetail(g1: string, g2: string): Promise<boolean> {
    const res = await fetch(`${getApiBase()}/api/fusions/${encodeURIComponent(g1)}/${encodeURIComponent(g2)}`);
    if (res.ok) {
      setSelected(await res.json());
      setDetailError(null);
      return true;
    }
    const msg = res.status === 404
      ? `Fusion ${g1} — ${g2} not found in catalog.`
      : `Could not load fusion details (HTTP ${res.status}).`;
    setDetailError(msg);
    return false;
  }

  const searchFusion = useCallback(async (g5: string, g3: string) => {
    if (!g5.trim() || !g3.trim()) return;
    setLoading(true);
    setSelected(null);
    setDetailError(null);
    setGeneResult(null);
    const res = await fetch(
      `${getApiBase()}/api/fusion-search?gene1=${encodeURIComponent(g5.trim())}&gene2=${encodeURIComponent(g3.trim())}`
    );
    const data: FusionSearchResult = await res.json();
    setFusionResult(data);
    if (!data.empty) {
      const ok = await loadDetail(g5.trim(), g3.trim());
      if (!ok) setDetailError((prev) => prev ?? `Could not load details for ${g5.trim()} — ${g3.trim()}.`);
    }
    setLoading(false);
  }, []);

  useEffect(() => {
    if (mode !== "gene") return;
    const t = setTimeout(() => {
      if (gene.trim().length >= 2) searchGene();
    }, 400);
    return () => clearTimeout(t);
  }, [gene, position, mode, searchGene]);

  useEffect(() => {
    if (mode !== "fusion") return;
    const parsed = parseFusionInput(fusionQuery);
    if (parsed) {
      setGene5(parsed.g5);
      setGene3(parsed.g3);
    }
  }, [fusionQuery, mode]);

  useEffect(() => {
    if (mode !== "fusion") return;
    const t = setTimeout(() => {
      if (gene5.trim().length >= 2 && gene3.trim().length >= 2) {
        searchFusion(gene5, gene3);
      }
    }, 500);
    return () => clearTimeout(t);
  }, [gene5, gene3, mode, searchFusion]);

  async function selectPair(g1: string, g2: string) {
    setDetailLoading(true);
    setSelected(null);
    setDetailError(null);
    try {
      await loadDetail(g1, g2);
    } finally {
      setDetailLoading(false);
    }
  }

  return (
    <div className="space-y-6">
      <div className="card p-4">
        <div className="mb-4 flex gap-2">
          {(["gene", "fusion"] as const).map((m) => (
            <button
              key={m}
              type="button"
              onClick={() => { setMode(m); setSelected(null); }}
              className={`rounded-lg px-4 py-2 text-sm font-medium ${mode === m ? "bg-[var(--primary)] text-white" : "bg-[var(--surface-2)]"}`}
            >
              {m === "gene" ? "By gene & position" : "By fusion pair (5′–3′)"}
            </button>
          ))}
        </div>

        {mode === "gene" ? (
          <div className="grid gap-4 md:grid-cols-3">
            <GeneSuggestInput
              className="md:col-span-2"
              value={gene}
              onChange={setGene}
              placeholder="Gene symbol (e.g. NTRK1, ALK, BRAF)"
            />
            <div className="flex gap-2">
              {(["5", "3"] as const).map((p) => (
                <button
                  key={p}
                  type="button"
                  onClick={() => setPosition(p)}
                  className={`flex-1 rounded-lg px-3 py-2 text-sm font-medium ${position === p ? "bg-[var(--primary)] text-white" : "bg-[var(--surface-2)]"}`}
                >
                  {p}&prime; position
                </button>
              ))}
            </div>
          </div>
        ) : (
          <div className="grid gap-4 lg:grid-cols-3">
            <GeneSuggestInput
              className="lg:col-span-3"
              value={fusionQuery}
              onChange={setFusionQuery}
              placeholder="Fusion name e.g. KIAA1549-BRAF or KIAA1549::BRAF"
            />
            <GeneSuggestInput
              value={gene5}
              onChange={setGene5}
              placeholder="5′ gene (e.g. KIAA1549)"
            />
            <GeneSuggestInput
              value={gene3}
              onChange={setGene3}
              placeholder="3′ gene (e.g. BRAF)"
            />
            <button
              type="button"
              onClick={() => searchFusion(gene5, gene3)}
              className="rounded-lg bg-[var(--primary)] px-4 py-2 text-sm font-medium text-white"
            >
              Search fusion
            </button>
          </div>
        )}
      </div>

      {loading && <LoadingPanel message="Searching…" />}

      {mode === "gene" && geneResult && !geneResult.empty && geneResult.summary && (
        <GeneResults result={geneResult} onSelect={selectPair} detailLoading={detailLoading} />
      )}

      {mode === "gene" && geneResult?.empty && gene.trim() && !loading && (
        <Empty msg={`No fusions found for ${gene} in ${position}′ position.`} />
      )}

      {mode === "fusion" && fusionResult && !fusionResult.empty && (
        <FusionResults result={fusionResult} detail={selected} detailLoading={loading && !selected} />
      )}

      {mode === "fusion" && fusionResult?.empty && (gene5 || gene3) && !loading && (
        <Empty msg={`No fusion found for ${gene5} (5′) — ${gene3} (3′).`} />
      )}

      {detailError && (
        <div className="card border-red-200 bg-red-50 p-4 text-sm text-red-800">{detailError}</div>
      )}

      {detailLoading && mode === "gene" && (
        <LoadingPanel message="Loading fusion pair details…" />
      )}

      {selected && mode === "gene" && !detailLoading && (
        <div className="card">
          <FusionDetail detail={selected} />
        </div>
      )}
    </div>
  );
}

function GeneResults({
  result,
  onSelect,
  detailLoading,
}: {
  result: GeneSearchResult;
  onSelect: (g1: string, g2: string) => void;
  detailLoading?: boolean;
}) {
  const s = result.summary!;
  return (
    <>
      <ExternalLinks links={result.links ?? {}} title={`External databases — ${result.gene}`} />
      <SummaryCards title={`${result.gene} (${result.position}′)`} items={[
        ["Events", s.n_events], ["Samples", s.n_samples], ["Cohorts", s.n_cohorts],
        ["Partners", s.n_partners], ["Unique BPs", s.n_unique_breakpoints], ["Transcripts", s.n_unique_transcripts],
      ]} />
      <ChartBox title={`Partners of ${result.gene} (${result.position}′)`} help={PARTNERS_HELP}>
        <PartnerMatrixPlot
          data={result.partner_matrix ?? []}
          gene={result.gene}
          position={result.position}
        />
      </ChartBox>
      <div className="grid gap-6 lg:grid-cols-2">
        <ChartBox title="Breakpoint diversity">
          <BreakpointDiversityChart data={result.breakpoint_diversity ?? []} />
        </ChartBox>
        <ChartBox title="Transcript diversity (isoform frequency)">
          <TranscriptDiversityChart data={result.transcript_diversity ?? []} />
        </ChartBox>
      </div>
      <ChartBox title={`Isoforms — ${result.gene} (${result.position}′)`} help={ISOFORMS_HELP}>
        <IsoformExonPlot
          gene={result.gene}
          position={result.position}
          data={result.isoform_scatter ?? []}
          exonTracks={result.exon_tracks}
        />
      </ChartBox>
      <ChartBox title="Samples per cohort">
        <Plot
          data={[{ type: "bar", x: (result.samples_per_cohort ?? []).map((r) => r.Cohort), y: (result.samples_per_cohort ?? []).map((r) => r.samples), marker: { color: "#7c3aed" } }]}
          layout={{ xaxis: { tickangle: -45 }, yaxis: { title: { text: "Unique samples" } } }}
          className="h-[260px]"
        />
      </ChartBox>
      <div className="grid gap-6 lg:grid-cols-5">
        <div className="card lg:col-span-2 max-h-[70vh] overflow-y-auto">
          <p className="border-b border-[var(--border)] p-4 text-sm font-semibold">Fusion pairs</p>
          {(result.fusion_pairs ?? []).map((f) => (
            <button key={`${f.gene1}-${f.gene2}`} type="button" onClick={() => onSelect(f.gene1, f.gene2)}
              className="block w-full border-b border-[var(--border)] px-4 py-3 text-left hover:bg-[var(--surface-2)]">
              <div className="flex justify-between gap-2">
                <span className="font-medium">{f.gene1} — {f.gene2}</span>
                <ClinicalBadge badge={f.clinical_badge} level={f.clinical_level} />
              </div>
              <span className="text-xs text-[var(--muted)]">{f.n_events} events · {f.n_samples} samples</span>
            </button>
          ))}
        </div>
        <div className="card lg:col-span-3 p-4 text-sm text-[var(--muted)]">
          {detailLoading
            ? "Loading fusion pair details…"
            : "Select a fusion pair to open the full detail panel below."}
        </div>
      </div>
    </>
  );
}

function FusionResults({
  result,
  detail,
  detailLoading,
}: {
  result: FusionSearchResult;
  detail: Detail | null;
  detailLoading?: boolean;
}) {
  const s = result.summary!;
  return (
    <>
      <h2 className="flex flex-wrap items-center gap-3 text-xl font-bold">
        {result.fusion}
        {detail && <ClinicalBadge badge={detail.clinical_badge} level={detail.clinical_level} />}
      </h2>
      <ExternalLinks links={result.links_fusion ?? {}} title="Fusion pair databases" />
      <div className="grid gap-4 lg:grid-cols-2">
        <ExternalLinks links={result.links_gene1 ?? {}} title={`${result.gene1} (5′)`} />
        <ExternalLinks links={result.links_gene2 ?? {}} title={`${result.gene2} (3′)`} />
      </div>
      <SummaryCards title={result.fusion} items={[
        ["Events", s.n_events], ["Samples", s.n_samples], ["Cohorts", s.n_cohorts],
        ["BPs 5′", s.n_unique_breakpoints_5], ["BPs 3′", s.n_unique_breakpoints_3],
        ["Tx 5′", s.n_unique_transcripts_5],
      ]} />
      <div className="grid gap-6 lg:grid-cols-2">
        <ChartBox title={`Breakpoint diversity — ${result.gene1} (5′)`}>
          <BreakpointDiversityChart data={result.breakpoint_diversity_5 ?? []} />
        </ChartBox>
        <ChartBox title={`Breakpoint diversity — ${result.gene2} (3′)`}>
          <BreakpointDiversityChart data={result.breakpoint_diversity_3 ?? []} />
        </ChartBox>
      </div>
      <div className="grid gap-6 lg:grid-cols-2">
        <ChartBox title={`Transcript diversity — ${result.gene1} (5′)`}>
          <TranscriptDiversityChart data={result.transcript_diversity_5 ?? []} />
        </ChartBox>
        <ChartBox title={`Transcript diversity — ${result.gene2} (3′)`}>
          <TranscriptDiversityChart data={result.transcript_diversity_3 ?? []} />
        </ChartBox>
      </div>
      <div className="grid gap-6 lg:grid-cols-2">
        <ChartBox title={`Isoforms ${result.gene1} (5′)`} help={ISOFORMS_HELP}>
          <IsoformExonPlot gene={result.gene1} position="5" data={result.isoform_5 ?? []} exonTracks={result.exon_tracks_5} />
        </ChartBox>
        <ChartBox title={`Isoforms ${result.gene2} (3′)`} help={ISOFORMS_HELP}>
          <IsoformExonPlot gene={result.gene2} position="3" data={result.isoform_3 ?? []} exonTracks={result.exon_tracks_3} />
        </ChartBox>
      </div>
      {detailLoading && <LoadingPanel message="Loading fusion pair details…" />}
      {detail && !detailLoading && (
        <div className="card">
          <FusionDetail detail={detail} skipOverview />
        </div>
      )}
    </>
  );
}

function FusionDetail({ detail, skipOverview = false }: { detail: Detail; skipOverview?: boolean }) {
  const [selectedEvent, setSelectedEvent] = useState<FusionEvent | null>(null);
  const [plotLoading, setPlotLoading] = useState(false);
  const [plotError, setPlotError] = useState(false);
  const flags = detail.clinical?.flags ?? {};
  const iso5 = detail.isoforms?.iso5 ?? [];
  const iso3 = detail.isoforms?.iso3 ?? [];
  const retention = detail.domain_retention;
  const events = detail.events ?? [];

  useEffect(() => {
    setSelectedEvent(null);
  }, [detail.gene1, detail.gene2]);

  const arribaUrl = useMemo(() => {
    if (!selectedEvent?.has_plot) return null;
    const q = new URLSearchParams({
      transcript_id1: selectedEvent.transcript_id1,
      breakpoint1: String(selectedEvent.breakpoint1),
      transcript_id2: selectedEvent.transcript_id2,
      breakpoint2: String(selectedEvent.breakpoint2),
    });
    return `${getApiBase()}/api/fusions/${encodeURIComponent(detail.gene1)}/${encodeURIComponent(detail.gene2)}/arriba.png?${q}`;
  }, [selectedEvent, detail.gene1, detail.gene2]);

  useEffect(() => {
    if (!arribaUrl) {
      setPlotLoading(false);
      setPlotError(false);
      return;
    }
    setPlotLoading(true);
    setPlotError(false);
  }, [arribaUrl]);

  const eventKey = (ev: FusionEvent) =>
    `${ev.fusion}|${ev.fes}|${ev.bes1}|${ev.bes2}|${ev.ps}|${ev.exon1}|${ev.exon2}|${ev.retained_domains}`;

  return (
    <div className="space-y-6 p-5">
      {!skipOverview && (
        <>
          <div className="flex flex-wrap items-start justify-between gap-3">
            <div>
              <h2 className="text-xl font-bold">{detail.gene1} — {detail.gene2}</h2>
              <ClinicalBadge badge={detail.clinical_badge} level={detail.clinical_level} />
            </div>
          </div>

          <ExternalLinks links={detail.links ?? {}} title="Fusion databases" />
          <div className="grid gap-4 lg:grid-cols-2">
            <ExternalLinks links={detail.links_gene1 ?? {}} title={`${detail.gene1} (5′)`} />
            <ExternalLinks links={detail.links_gene2 ?? {}} title={`${detail.gene2} (3′)`} />
          </div>
        </>
      )}

      {flags.has_clinical && (
        <div className="rounded-lg bg-emerald-50 p-3 text-sm text-emerald-900">
          Accepted supporting clinical evidence
        </div>
      )}

      {!skipOverview && (iso5.length > 0 || iso3.length > 0) && (
        <div className="grid gap-4 lg:grid-cols-2">
          {iso5.length > 0 && (
            <ChartBox title={`Breakpoint diversity — ${detail.gene1} (5′)`}>
              <BreakpointDiversityChart data={bpFromIso(iso5)} />
            </ChartBox>
          )}
          {iso3.length > 0 && (
            <ChartBox title={`Breakpoint diversity — ${detail.gene2} (3′)`}>
              <BreakpointDiversityChart data={bpFromIso(iso3)} />
            </ChartBox>
          )}
        </div>
      )}

      {!skipOverview && (iso5.length > 0 || iso3.length > 0) && (
        <div className="grid gap-4 lg:grid-cols-2">
          {iso5.length > 0 && (
            <ChartBox title={`Transcript diversity — ${detail.gene1} (5′)`}>
              <TranscriptDiversityChart data={txFromIso(iso5)} />
            </ChartBox>
          )}
          {iso3.length > 0 && (
            <ChartBox title={`Transcript diversity — ${detail.gene2} (3′)`}>
              <TranscriptDiversityChart data={txFromIso(iso3)} />
            </ChartBox>
          )}
        </div>
      )}

      {!skipOverview && (iso5.length > 0 || iso3.length > 0) && (
        <div className="grid gap-4 lg:grid-cols-2">
          {iso5.length > 0 && (
            <ChartBox title={`Isoforms ${detail.gene1} (5′)`}>
              <IsoformExonPlot gene={detail.gene1} position="5" data={iso5.map(mapIso)} exonTracks={detail.exon_tracks_5} />
            </ChartBox>
          )}
          {iso3.length > 0 && (
            <ChartBox title={`Isoforms ${detail.gene2} (3′)`}>
              <IsoformExonPlot gene={detail.gene2} position="3" data={iso3.map(mapIso)} exonTracks={detail.exon_tracks_3} />
            </ChartBox>
          )}
        </div>
      )}

      {((detail.exon_pair_diversity?.length ?? 0) > 0 || (detail.fusion_product_stats?.n_events ?? 0) > 0) && (
        <div
          className={`grid gap-4 ${
            (detail.exon_pair_diversity?.length ?? 0) > 0 && (detail.fusion_product_stats?.n_events ?? 0) > 0
              ? "lg:grid-cols-2"
              : "grid-cols-1"
          }`}
        >
          {(detail.exon_pair_diversity?.length ?? 0) > 0 && (
            <ChartBox title={`Exon pair diversity — ${detail.gene1} (5′) / ${detail.gene2} (3′)`}>
              <p className="mb-3 text-sm text-[var(--muted)]">
                Combinaciones exón–exón en los puntos de ruptura de este par génico.
              </p>
              <ExonPairDiversityChart
                data={detail.exon_pair_diversity!}
                gene5={detail.gene1}
                gene3={detail.gene2}
              />
              {(detail.fusion_product_stats?.ps?.length ?? 0) > 0 && (
                <div className="mt-6 border-t border-[var(--border)] pt-5">
                  <h4 className="font-semibold text-[var(--primary)]">PS (protein support)</h4>
                  <p className="mt-1 mb-3 text-sm text-[var(--muted)]">
                    Distribution by PS score: 3 = high, 2 = medium, 1 = low confidence.
                  </p>
                  <PsDistributionChart data={detail.fusion_product_stats!.ps} />
                </div>
              )}
            </ChartBox>
          )}
          {detail.fusion_product_stats && detail.fusion_product_stats.n_events > 0 && (
            <FusionProductCharts stats={detail.fusion_product_stats} />
          )}
        </div>
      )}

      {retention && retention.domains.length > 0 && (
        <DomainPanel
          gene1={detail.gene1}
          gene2={detail.gene2}
          nEvents={retention.n_events}
          domains={retention.domains}
        />
      )}

      {events.length > 0 && (
        <section>
          <h3 className="font-semibold text-[var(--primary)]">Fusion events</h3>
          <p className="mt-1 text-sm text-[var(--muted)]">
            Select a row to view the protein sequence and fusion plot for that specific event.
          </p>
          <div className="mt-3 overflow-x-auto rounded-xl border border-[var(--border)]">
            <table className="min-w-full text-left text-xs">
              <thead className="bg-[var(--surface-2)] text-[var(--muted)]">
                <tr>
                  <th className="px-2 py-2">Fusion</th>
                  <th className="px-2 py-2">PS</th>
                  <th className="px-2 py-2">Retained domains</th>
                  <th className="px-2 py-2">BP1</th>
                  <th className="px-2 py-2">BP2</th>
                  <th className="px-2 py-2">Transcript 1</th>
                  <th className="px-2 py-2">Transcript 2</th>
                  <th className="px-2 py-2">Peptide</th>
                  <th className="px-2 py-2">Exon1</th>
                  <th className="px-2 py-2">Exon2</th>
                  <th className="px-2 py-2">N</th>
                </tr>
              </thead>
              <tbody>
                {events.map((ev) => {
                  const key = eventKey(ev);
                  const active = selectedEvent && eventKey(selectedEvent) === key;
                  return (
                    <tr
                      key={key}
                      onClick={() => setSelectedEvent(ev)}
                      className={`cursor-pointer border-t border-[var(--border)] hover:bg-sky-50 ${active ? "bg-sky-100" : ""}`}
                    >
                      <td className="px-2 py-2 font-medium">{ev.fusion}</td>
                      <td className="px-2 py-2">{ev.ps}</td>
                      <td className="max-w-[200px] truncate px-2 py-2" title={ev.retained_domains}>{ev.retained_domains}</td>
                      <td className="px-2 py-2">{ev.breakpoint1}</td>
                      <td className="px-2 py-2">{ev.breakpoint2}</td>
                      <td className="px-2 py-2">{ev.transcript_id1}</td>
                      <td className="px-2 py-2">{ev.transcript_id2}</td>
                      <td className="px-2 py-2">{ev.peptide_sequence === "." ? "—" : "Yes"}</td>
                      <td className="px-2 py-2">{ev.exon1}</td>
                      <td className="px-2 py-2">{ev.exon2}</td>
                      <td className="px-2 py-2">{ev.n_events}</td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        </section>
      )}

      {selectedEvent && selectedEvent.peptide_sequence !== "." && (
        <section>
          <h3 className="font-semibold text-[var(--primary)]">Predicted protein sequence</h3>
          <p className="mt-1 text-xs text-[var(--muted)]">
            Exon {selectedEvent.exon1} ({detail.gene1}) — Exon {selectedEvent.exon2} ({detail.gene2})
          </p>
          <pre className="mt-2 max-h-48 overflow-auto rounded-lg bg-slate-900 p-3 text-xs text-slate-100">
            {selectedEvent.peptide_sequence}
          </pre>
        </section>
      )}

      {arribaUrl && (
        <section>
          <h3 className="mb-3 font-semibold text-[var(--primary)]">Fusion Plot</h3>
          <p className="mb-3 text-sm text-[var(--muted)]">
            Diagram for the selected fusion event ({selectedEvent?.transcript_id1} / {selectedEvent?.transcript_id2}).
          </p>
          <div className="overflow-x-auto rounded-xl border border-[var(--border)] bg-white p-2">
            {plotLoading && (
              <div className="flex min-h-[220px] flex-col items-center justify-center gap-2 py-10 text-sm text-[var(--muted)]">
                <span className="inline-block h-6 w-6 animate-spin rounded-full border-2 border-[var(--primary)] border-t-transparent" />
                <p>Generando fusion plot… Esto puede tardar unos segundos.</p>
              </div>
            )}
            {plotError && !plotLoading && (
              <p className="p-6 text-center text-sm text-red-600">
                Fusion plot unavailable. Requires R, exons-arriba.RData, and the draw script on the API host
                (see README — not included in the default Docker image).
              </p>
            )}
            {/* eslint-disable-next-line @next/next/no-img-element */}
            <img
              src={arribaUrl}
              alt={`${detail.gene1}-${detail.gene2} fusion plot`}
              className={`mx-auto max-w-full ${plotLoading ? "hidden" : ""}`}
              onLoad={() => setPlotLoading(false)}
              onError={() => {
                setPlotLoading(false);
                setPlotError(true);
              }}
            />
          </div>
        </section>
      )}
    </div>
  );
}

function mapIso(r: { transcript: string | number; breakpoint: number; count: number }) {
  return { transcript: String(r.transcript), breakpoint: Number(r.breakpoint), count: r.count };
}

function bpFromIso(rows: Array<{ breakpoint: number; count: number }>) {
  const m = new Map<number, number>();
  rows.forEach((r) => m.set(Number(r.breakpoint), (m.get(Number(r.breakpoint)) ?? 0) + r.count));
  return Array.from(m.entries()).map(([breakpoint, count]) => ({ breakpoint, count })).sort((a, b) => b.count - a.count);
}

function txFromIso(rows: Array<{ transcript: string | number; count: number }>) {
  const m = new Map<string, number>();
  rows.forEach((r) => {
    const t = String(r.transcript);
    m.set(t, (m.get(t) ?? 0) + r.count);
  });
  return Array.from(m.entries()).map(([transcript, count]) => ({ transcript, count })).sort((a, b) => b.count - a.count);
}

function BreakpointDiversityChart({ data }: { data: Array<{ breakpoint: number; count: number }> }) {
  if (!data.length) return <p className="p-4 text-sm text-[var(--muted)]">No breakpoint data</p>;
  const sorted = [...data].sort((a, b) => a.breakpoint - b.breakpoint);
  const x = sorted.map((r) => r.breakpoint);
  const y = sorted.map((r) => r.count);
  const xMin = Math.min(...x);
  const xMax = Math.max(...x);
  const xPad = xMax === xMin ? Math.max(500, xMin * 0.001) : (xMax - xMin) * 0.08;

  const stems: PlotParams["data"] = sorted.map((r) => ({
    type: "scatter" as const,
    mode: "lines" as const,
    x: [r.breakpoint, r.breakpoint],
    y: [0, r.count],
    line: { color: "rgba(11, 79, 138, 0.45)", width: 2 },
    hoverinfo: "skip" as const,
    showlegend: false,
  }));

  return (
    <Plot
      data={[
        ...stems,
        {
          type: "scatter",
          mode: "text+markers" as const,
          x,
          y,
          text: y.map(String),
          textposition: "top center",
          marker: { color: "#0b4f8a", size: 10, line: { color: "#fff", width: 1 } },
          hovertemplate: "Breakpoint: %{x:,}<br>Events: %{y}<extra></extra>",
        },
      ]}
      layout={{
        xaxis: {
          title: { text: "Genomic position (bp)" },
          type: "linear",
          range: [xMin - xPad, xMax + xPad],
          tickformat: ",",
        },
        yaxis: { title: { text: "Fusion events" }, rangemode: "tozero" },
        showlegend: false,
        margin: { t: 28, r: 16 },
      }}
      className="h-[280px]"
    />
  );
}

function ExonPairDiversityChart({
  data,
  gene5,
  gene3,
}: {
  data: Array<{ exon5: string; exon3: string; label: string; count: number }>;
  gene5: string;
  gene3: string;
}) {
  if (!data.length) return <p className="p-4 text-sm text-[var(--muted)]">No exon pair data</p>;
  const sorted = [...data].sort((a, b) => a.count - b.count);
  const total = sorted.reduce((s, r) => s + r.count, 0);
  const labels = sorted.map(
    (r) => r.label || `${gene5} exon ${r.exon5} — ${gene3} exon ${r.exon3}`,
  );
  const pcts = sorted.map((r) => (r.count / total) * 100);
  const countText = sorted.map((r) => `${r.count} (${((r.count / total) * 100).toFixed(1)}%)`);
  const maxLabelChars = Math.max(...labels.map((l) => l.length));

  return (
    <Plot
      data={[{
        type: "bar",
        orientation: "h",
        y: labels,
        x: pcts,
        text: countText,
        textposition: "outside",
        customdata: labels,
        hovertemplate: "%{customdata}<br>%{x:.1f}% — %{text}<extra></extra>",
        marker: {
          color: pcts.map((p) => `rgba(124, 58, 237, ${0.35 + (p / 100) * 0.55})`),
          line: { color: "#6d28d9", width: 1 },
        },
      }]}
      layout={{
        xaxis: { title: { text: "% of fusion events" }, range: [0, Math.min(110, Math.max(...pcts) * 1.35 + 12)] },
        yaxis: {
          type: "category",
          categoryorder: "array",
          categoryarray: labels,
          showticklabels: false,
          title: { text: "Exon pair", standoff: 12 },
        },
        margin: { l: Math.max(200, maxLabelChars * 6.5), r: 88, t: 36, b: 40 },
        height: Math.max(220, sorted.length * 56 + 96),
        annotations: labels.map((label) => ({
          x: 0,
          y: label,
          xref: "paper",
          yref: "y",
          text: label,
          showarrow: false,
          xanchor: "right",
          xshift: -6,
          font: { size: 11, color: "#0f1c2e" },
          align: "right",
        })),
      }}
      className="min-h-[220px]"
    />
  );
}

const PS_PIE_COLORS: Record<string, string> = {
  "3 (high)": "#0b4f8a",
  "2 (medium)": "#0d9488",
  "1 (low)": "#94a3b8",
};

const PS_LABEL_MAP: Record<string, string> = {
  High: "3 (high)",
  Medium: "2 (medium)",
  Low: "1 (low)",
};

function PsDistributionChart({ data }: { data: Array<{ label: string; count: number }> }) {
  const rows = data.filter((r) => r.count > 0).map((r) => ({
    ...r,
    label: PS_LABEL_MAP[r.label] ?? r.label,
  }));
  if (!rows.length) return <p className="p-4 text-sm text-[var(--muted)]">No PS data</p>;
  const total = rows.reduce((s, r) => s + r.count, 0);
  return (
    <Plot
      data={[{
        type: "pie",
        labels: rows.map((r) => r.label),
        values: rows.map((r) => r.count),
        text: rows.map((r) => `${r.count} (${((r.count / total) * 100).toFixed(1)}%)`),
        textinfo: "label+percent",
        textposition: "outside",
        marker: {
          colors: rows.map((r) => PS_PIE_COLORS[r.label] ?? "#6366f1"),
        },
        hole: 0.35,
      }]}
      layout={{
        showlegend: false,
        margin: { t: 28, b: 28, l: 28, r: 28 },
        height: 280,
      }}
      className="h-[280px]"
    />
  );
}

const CODING_PIE_COLORS = ["#94a3b8", "#0d9488"];
const FRAME_PIE_COLORS = ["#0b4f8a", "#ea580c", "#dc2626", "#64748b"];

function FusionProductCharts({
  stats,
}: {
  stats: NonNullable<Detail["fusion_product_stats"]>;
}) {
  const coding = stats.coding.filter((r) => r.count > 0);
  const frames = stats.reading_frame.filter((r) => r.count > 0);
  const codingTotal = coding.reduce((s, r) => s + r.count, 0);
  const frameTotal = frames.reduce((s, r) => s + r.count, 0);

  return (
    <div className="card flex h-full flex-col gap-4 p-5">
      <div>
        <h3 className="font-semibold text-[var(--primary)]">Fusion product type</h3>
        <p className="mt-1 text-sm text-[var(--muted)]">
          {stats.n_events} events — Non-coding (peptide &quot;.&quot;) vs protein-coding.
        </p>
        {codingTotal > 0 ? (
          <Plot
            data={[{
              type: "pie",
              labels: coding.map((r) => r.label),
              values: coding.map((r) => r.count),
              text: coding.map((r) => `${r.count} (${((r.count / codingTotal) * 100).toFixed(1)}%)`),
              textinfo: "label+percent",
              textposition: "outside",
              marker: { colors: CODING_PIE_COLORS },
              hole: 0.35,
            }]}
            layout={{
              showlegend: false,
              margin: { t: 24, b: 24, l: 24, r: 24 },
              height: 260,
            }}
            className="h-[260px]"
          />
        ) : (
          <p className="p-4 text-sm text-[var(--muted)]">No coding data</p>
        )}
      </div>
      <div>
        <h3 className="font-semibold text-[var(--primary)]">Reading frame</h3>
        <p className="mt-1 text-sm text-[var(--muted)]">Distribution by reading-frame class.</p>
        {frameTotal > 0 ? (
          <Plot
            data={[{
              type: "pie",
              labels: frames.map((r) => r.label),
              values: frames.map((r) => r.count),
              text: frames.map((r) => `${r.count} (${((r.count / frameTotal) * 100).toFixed(1)}%)`),
              textinfo: "label+percent",
              textposition: "outside",
              marker: { colors: FRAME_PIE_COLORS.slice(0, frames.length) },
              hole: 0.35,
            }]}
            layout={{
              showlegend: false,
              margin: { t: 24, b: 24, l: 24, r: 24 },
              height: 280,
            }}
            className="h-[280px]"
          />
        ) : (
          <p className="p-4 text-sm text-[var(--muted)]">No reading-frame data</p>
        )}
      </div>
    </div>
  );
}

function TranscriptDiversityChart({ data }: { data: Array<{ transcript: string; count: number }> }) {
  if (!data.length) return <p className="p-4 text-sm text-[var(--muted)]">No transcript data</p>;
  const total = data.reduce((s, r) => s + r.count, 0);
  const sorted = [...data].sort((a, b) => b.count - a.count);
  return (
    <Plot
      data={[{
        type: "bar",
        x: sorted.map((r) => r.transcript),
        y: sorted.map((r) => (r.count / total) * 100),
        text: sorted.map((r) => `${r.count} (${((r.count / total) * 100).toFixed(1)}%)`),
        textposition: "outside",
        marker: { color: "#0d9488" },
      }]}
      layout={{
        xaxis: { title: { text: "Transcript" }, tickangle: -45 },
        yaxis: {
          title: { text: "Frequency (%)" },
          range: [0, Math.min(100, Math.max(...sorted.map((r) => (r.count / total) * 100)) * 1.25)],
        },
      }}
      className="h-[280px]"
    />
  );
}

function SummaryCards({ title, items }: { title: string; items: [string, number][] }) {
  return (
    <div>
      <h2 className="mb-3 text-lg font-semibold">{title}</h2>
      <div className="grid gap-3 sm:grid-cols-3 lg:grid-cols-6">
        {items.map(([l, v]) => (
          <div key={l} className="card p-3 text-center">
            <p className="text-xs text-[var(--muted)]">{l}</p>
            <p className="text-xl font-bold text-[var(--primary)]">{v}</p>
          </div>
        ))}
      </div>
    </div>
  );
}

function ChartBox({ title, help, children }: { title: string; help?: string; children: React.ReactNode }) {
  return (
    <div className="card p-5">
      {title ? (
        <h3 className="mb-3 flex items-center font-semibold text-[var(--primary)]">
          {title}
          {help ? <HelpTip text={help} /> : null}
        </h3>
      ) : null}
      {children}
    </div>
  );
}

function LoadingPanel({ message }: { message: string }) {
  return (
    <div className="card flex items-center justify-center gap-3 p-10 text-[var(--muted)]">
      <span className="inline-block h-5 w-5 animate-spin rounded-full border-2 border-[var(--primary)] border-t-transparent" />
      <p className="text-sm">{message}</p>
    </div>
  );
}

function Empty({ msg }: { msg: string }) {
  return <div className="card p-8 text-center text-[var(--muted)]">{msg}</div>;
}
