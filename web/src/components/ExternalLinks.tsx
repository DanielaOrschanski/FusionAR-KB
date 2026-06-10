"use client";

import { BookOpen, Database, Dna, ExternalLink, ShieldCheck } from "lucide-react";
import type { LucideIcon } from "lucide-react";

const DB: Record<string, { label: string; icon: LucideIcon; bg: string; fg: string }> = {
  cosmic: { label: "COSMIC", icon: Database, bg: "#fee2e2", fg: "#b91c1c" },
  pubmed: { label: "PubMed", icon: BookOpen, bg: "#dbeafe", fg: "#1d4ed8" },
  chimerdb: { label: "ChimerDB", icon: Dna, bg: "#d1fae5", fg: "#047857" },
  civic: { label: "CIViC", icon: ShieldCheck, bg: "#ede9fe", fg: "#6d28d9" },
};

export function ExternalLinks({
  links,
  title,
  compact = false,
}: {
  links: Record<string, string>;
  title?: string;
  compact?: boolean;
}) {
  if (!links || !Object.keys(links).length) return null;
  return (
    <div>
      {title ? <p className="mb-2 text-sm font-semibold text-[var(--primary)]">{title}</p> : null}
      <div className={`flex flex-wrap gap-3 ${compact ? "" : "mt-1"}`}>
        {Object.entries(links).map(([key, url]) => {
          const meta = DB[key] ?? { label: key, icon: ExternalLink, bg: "#f1f5f9", fg: "#334155" };
          const Icon = meta.icon;
          return (
            <a
              key={key}
              href={url}
              target="_blank"
              rel="noreferrer"
              className="inline-flex items-center gap-2 rounded-xl border border-[var(--border)] px-4 py-2.5 text-sm font-semibold shadow-sm transition hover:scale-[1.02] hover:shadow-md"
              style={{ backgroundColor: meta.bg, color: meta.fg }}
            >
              <Icon className="h-5 w-5 shrink-0" />
              {meta.label}
              <ExternalLink className="h-4 w-4 opacity-70" />
            </a>
          );
        })}
      </div>
    </div>
  );
}
