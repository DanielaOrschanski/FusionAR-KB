"use client";

import { useEffect, useRef, useState } from "react";
import { HelpCircle } from "lucide-react";

export function HelpTip({ text }: { text: string }) {
  const [open, setOpen] = useState(false);
  const ref = useRef<HTMLSpanElement>(null);

  useEffect(() => {
    if (!open) return;
    const close = (e: MouseEvent) => {
      if (ref.current && !ref.current.contains(e.target as Node)) setOpen(false);
    };
    document.addEventListener("mousedown", close);
    return () => document.removeEventListener("mousedown", close);
  }, [open]);

  return (
    <span ref={ref} className="relative inline-flex align-middle">
      <button
        type="button"
        aria-label="Help"
        onClick={() => setOpen((v) => !v)}
        className="ml-1.5 inline-flex h-5 w-5 items-center justify-center rounded-full text-[var(--muted)] transition hover:bg-[var(--surface-2)] hover:text-[var(--primary)]"
      >
        <HelpCircle className="h-4 w-4" />
      </button>
      {open ? (
        <span
          role="tooltip"
          className="absolute left-0 top-full z-50 mt-2 w-72 max-h-64 overflow-y-auto max-w-[min(28rem,calc(100vw-2rem))] rounded-lg border border-[var(--border)] bg-[var(--surface)] p-3 text-left text-xs font-normal normal-case leading-relaxed text-[var(--text)] shadow-lg"
        >
          {text}
        </span>
      ) : null}
    </span>
  );
}
