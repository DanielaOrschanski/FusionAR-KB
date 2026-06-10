"use client";

import Link from "next/link";
import { usePathname } from "next/navigation";
import { Dna, LayoutDashboard, Microscope, LineChart, BookOpen } from "lucide-react";
import clsx from "clsx";

const nav = [
  { href: "/", label: "Dashboard", icon: LayoutDashboard },
  { href: "/explore/fusions", label: "Fusions", icon: Microscope },
  { href: "/explore/cohorts", label: "Cohorts", icon: BookOpen },
  { href: "/explore/ftr", label: "FTR Score", icon: LineChart },
];

export function Shell({ children }: { children: React.ReactNode }) {
  const path = usePathname();
  return (
    <div className="min-h-screen">
      <header className="sticky top-0 z-50 border-b border-[var(--border)] glass">
        <div className="mx-auto flex max-w-7xl items-center justify-between px-4 py-3 md:px-6">
          <Link href="/" className="flex items-center gap-3">
            <div className="flex h-10 w-10 items-center justify-center rounded-xl bg-[var(--primary)] text-white shadow-md">
              <Dna className="h-5 w-5" />
            </div>
            <div>
              <p className="text-sm font-bold tracking-tight text-[var(--primary)]">FusionAR-KB</p>
              <p className="text-xs text-[var(--muted)]">Public fusion knowledge base</p>
            </div>
          </Link>
          <nav className="hidden gap-1 md:flex">
            {nav.map((item) => {
              const active = path === item.href || (item.href !== "/" && path.startsWith(item.href));
              const Icon = item.icon;
              return (
                <Link
                  key={item.href}
                  href={item.href}
                  className={clsx(
                    "flex items-center gap-2 rounded-lg px-3 py-2 text-sm font-medium transition",
                    active ? "bg-[var(--primary)] text-white" : "text-[var(--muted)] hover:bg-[var(--surface-2)] hover:text-[var(--text)]"
                  )}
                >
                  <Icon className="h-4 w-4" />
                  {item.label}
                </Link>
              );
            })}
          </nav>
        </div>
        <nav className="flex gap-1 overflow-x-auto border-t border-[var(--border)] px-4 py-2 md:hidden">
          {nav.map((item) => (
            <Link key={item.href} href={item.href} className="whitespace-nowrap rounded-lg bg-[var(--surface-2)] px-3 py-1.5 text-xs font-medium">
              {item.label}
            </Link>
          ))}
        </nav>
      </header>
      <main className="mx-auto max-w-7xl px-4 py-8 md:px-6">{children}</main>
      <footer className="border-t border-[var(--border)] py-8 text-center text-xs text-[var(--muted)]">
        FusionAR-KB · Multi-cohort fusion atlas · CIViC clinical evidence · FTR stratification · hg38 / ARRIBA
      </footer>
    </div>
  );
}
