"use client";

import clsx from "clsx";
import { HelpTip } from "./HelpTip";

export function GroupToggle({
  groupBy,
  onGroupBy,
  showPercent,
  onShowPercent,
  showPercentToggle = true,
  groupByToggle = true,
  percentHelp,
}: {
  groupBy: "Cohort" | "Cancer";
  onGroupBy: (v: "Cohort" | "Cancer") => void;
  showPercent?: boolean;
  onShowPercent?: (v: boolean) => void;
  showPercentToggle?: boolean;
  groupByToggle?: boolean;
  percentHelp?: string;
}) {
  if (!groupByToggle && !showPercentToggle) return null;

  return (
    <div className="mb-4 flex flex-wrap items-center gap-4">
      {groupByToggle && (
        <div className="flex items-center gap-2">
          <span className="text-sm font-medium text-[var(--muted)]">Group by:</span>
          {(["Cohort", "Cancer"] as const).map((g) => (
            <button
              key={g}
              type="button"
              onClick={() => onGroupBy(g)}
              className={clsx(
                "rounded-lg px-3 py-1.5 text-sm font-medium transition",
                groupBy === g ? "bg-[var(--primary)] text-white" : "bg-[var(--surface-2)] text-[var(--muted)] hover:text-[var(--text)]"
              )}
            >
              {g}
            </button>
          ))}
        </div>
      )}
      {showPercentToggle && onShowPercent && (
        <label className="flex cursor-pointer items-center gap-2 text-sm text-[var(--muted)]">
          <input
            type="checkbox"
            checked={showPercent}
            onChange={(e) => onShowPercent(e.target.checked)}
            className="h-4 w-4 rounded border-[var(--border)]"
          />
          <span>Percentages (ON) / Counts (OFF)</span>
          {percentHelp ? <HelpTip text={percentHelp} /> : null}
        </label>
      )}
    </div>
  );
}
