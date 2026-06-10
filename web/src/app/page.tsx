import { fetchApi, type DashboardData } from "@/lib/api";
import { KpiGrid } from "@/components/KpiGrid";
import { DashboardCharts } from "@/components/DashboardCharts";
import { Users, Dna, Layers, Activity, Stethoscope, Pill, TrendingUp } from "lucide-react";

export const dynamic = "force-dynamic";

export default async function DashboardPage() {
  let data: DashboardData | null = null;
  let err = "";
  try {
    data = await fetchApi<DashboardData>("/api/dashboard");
  } catch (e) {
    err = e instanceof Error ? e.message : "API unavailable";
  }

  if (!data) {
    return (
      <div className="card p-8 text-center">
        <h1 className="text-xl font-bold">FusionAR-KB Dashboard</h1>
        <p className="mt-2 text-[var(--muted)]">Start the API and run the data build:</p>
        <pre className="mt-4 rounded-lg bg-slate-100 p-4 text-left text-sm">{err}</pre>
      </div>
    );
  }

  const k = data.kpis;
  return (
    <div className="space-y-8">
      <section>
        <h1 className="text-3xl font-bold tracking-tight">Dashboard</h1>
      </section>

      <div className="space-y-4">
        <KpiGrid
          columns={4}
          items={[
            { label: "Samples", value: k.samples, icon: Users },
            { label: "Fusion events", value: k.fusions, icon: Dna },
            { label: "Cohorts", value: k.cohorts, icon: Layers },
            { label: "Cancer types", value: k.cancer_types, icon: Activity },
          ]}
        />

        <KpiGrid
          columns={4}
          items={[
          {
            label: "Clinical fusions",
            value: k.clinical_fusion_pairs,
            accent: "#7c3aed",
            hint: "Unique pairs with clinical evidence",
            icon: Stethoscope,
          },
          {
            label: "Targetable samples",
            value: k.therapeutic_samples,
            accent: "#7c3aed",
            hint: "Samples with therapy-associated fusions",
            icon: Pill,
          },
          {
            label: "Diagnostic samples",
            value: k.diagnostic_samples,
            accent: "#7c3aed",
            hint: "Samples with diagnostic fusion evidence",
            icon: Stethoscope,
          },
          {
            label: "Prognostic samples",
            value: k.prognostic_samples,
            accent: "#7c3aed",
            hint: "Samples with prognostic fusion evidence",
            icon: TrendingUp,
          },
        ]}
        />
      </div>

      <DashboardCharts data={data} />
    </div>
  );
}
