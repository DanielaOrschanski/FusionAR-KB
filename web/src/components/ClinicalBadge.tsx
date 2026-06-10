import clsx from "clsx";

export function ClinicalBadge({ badge, level }: { badge: string; level?: string | null }) {
  const cls =
    badge === "Therapeutic" ? "badge-therapeutic" :
    badge === "Diagnostic" ? "badge-diagnostic" :
    badge === "Prognostic" ? "badge-prognostic" :
    badge === "Multiple" ? "badge-therapeutic" :
    "badge-none";
  const label = badge === "None" ? "No clinical evidence" : badge;
  return (
    <span className={clsx("badge-clinical", cls)}>
      {label}
      {level && badge !== "None" ? <span className="opacity-70">· {level}</span> : null}
    </span>
  );
}
