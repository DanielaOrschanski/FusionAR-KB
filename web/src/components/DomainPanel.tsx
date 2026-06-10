"use client";

import { Plot } from "./Plot";

type DomainRetention = {
  name: string;
  n_total: number;
  n_full: number;
  pct_full: number;
};

function domainLookupUrl(name: string): string {
  const q = encodeURIComponent(name.replace(/_/g, " "));
  return `https://www.ebi.ac.uk/interpro/search/text/${q}`;
}

export function DomainPanel({
  gene1,
  gene2,
  nEvents,
  domains,
}: {
  gene1: string;
  gene2: string;
  nEvents: number;
  domains: DomainRetention[];
}) {
  if (!domains.length) {
    return (
      <section>
        <h3 className="font-semibold text-[var(--primary)]">Predicted retained protein domains</h3>
        <p className="mt-2 text-sm text-[var(--muted)]">No domain retention data for this fusion pair.</p>
      </section>
    );
  }

  const sorted = [...domains].sort((a, b) => b.pct_full - a.pct_full || b.n_full - a.n_full);
  const labels = sorted.map((d) => d.name);
  const barColors = sorted.map((_, i) => `hsl(${210 + i * 47}, 62%, ${42 + (i % 3) * 8}%)`);

  return (
    <section>
      <h3 className="font-semibold text-[var(--primary)]">Predicted retained protein domains</h3>
      <p className="mt-1 text-xs text-[var(--muted)]">
        Share of fusion events ({nEvents} total) that retain each Pfam domain at 100% — {gene1}–{gene2}
      </p>
      <Plot
        data={[{
          type: "bar",
          orientation: "h",
          y: labels,
          x: sorted.map((d) => d.pct_full),
          text: sorted.map((d) => `${d.n_full}/${d.n_total} (${d.pct_full}%)`),
          textposition: "outside",
          marker: { color: barColors },
        }]}
        layout={{
          xaxis: { title: { text: "% events with 100% retention" }, range: [0, 110] },
          yaxis: { automargin: true },
          margin: { l: 180, r: 80 },
          height: Math.max(220, sorted.length * 36 + 80),
        }}
        className="min-h-[220px]"
      />
      <ul className="mt-3 grid gap-2 sm:grid-cols-2">
        {sorted.map((d) => (
          <li key={d.name} className="flex flex-wrap items-center justify-between gap-2 rounded-xl border border-[var(--border)] bg-[var(--surface-2)] px-3 py-2 text-sm">
            <div>
              <span className="font-medium">{d.name}</span>
              <span className="text-[var(--muted)]">
                {" "}
                — {d.n_full} of {d.n_total} events at 100%
              </span>
            </div>
            <a
              href={domainLookupUrl(d.name)}
              target="_blank"
              rel="noopener noreferrer"
              className="shrink-0 rounded-lg border border-[var(--primary)] px-2 py-1 text-xs font-medium text-[var(--primary)] hover:bg-[var(--primary)] hover:text-white"
            >
              InterPro
            </a>
          </li>
        ))}
      </ul>
    </section>
  );
}
