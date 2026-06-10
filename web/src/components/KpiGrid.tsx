import type { LucideIcon } from "lucide-react";

export function KpiGrid({
  items,
  columns = 4,
}: {
  items: { label: string; value: string | number; hint?: string; accent?: string; icon: LucideIcon }[];
  columns?: 4 | 6;
}) {
  const gridClass =
    columns === 6
      ? "grid-cols-1 sm:grid-cols-2 lg:grid-cols-3 xl:grid-cols-6"
      : "grid-cols-1 sm:grid-cols-2 lg:grid-cols-4";

  return (
    <div className={`grid w-full gap-4 ${gridClass}`}>
      {items.map((k) => {
        const Icon = k.icon;
        return (
          <div key={k.label} className="card flex min-w-0 gap-3 p-4">
            <div
              className="flex h-11 w-11 shrink-0 items-center justify-center rounded-xl"
              style={{ backgroundColor: `${k.accent ?? "var(--primary)"}18`, color: k.accent ?? "var(--primary)" }}
            >
              <Icon className="h-5 w-5" />
            </div>
            <div className="min-w-0 flex-1">
              <p className="text-xs font-medium uppercase tracking-wide text-[var(--muted)]">{k.label}</p>
              <p className="mt-0.5 text-2xl font-bold" style={{ color: k.accent ?? "var(--primary)" }}>
                {typeof k.value === "number" ? k.value.toLocaleString() : k.value}
              </p>
              {k.hint ? <p className="mt-0.5 text-xs text-[var(--muted)]">{k.hint}</p> : null}
            </div>
          </div>
        );
      })}
    </div>
  );
}
