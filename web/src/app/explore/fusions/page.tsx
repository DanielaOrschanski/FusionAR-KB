import { FusionExplorer } from "@/components/FusionExplorer";

export const dynamic = "force-dynamic";

export default function FusionsPage() {
  return (
    <div className="space-y-6">
      <div>
        <h1 className="text-3xl font-bold">Explore · Fusions</h1>
        <p className="mt-2 text-[var(--muted)]">
          Search fusion pairs across cohorts. Select a fusion for CIViC clinical evidence, retained domains,
          protein sequence and isoform context.
        </p>
      </div>
      <FusionExplorer />
    </div>
  );
}
