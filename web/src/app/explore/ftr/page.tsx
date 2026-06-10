import { FtrView } from "@/components/FtrView";

export default function FtrPage() {
  return (
    <div className="space-y-6">
      <div>
        <h1 className="text-3xl font-bold">Explore · FTR Score</h1>
        <p className="mt-2 max-w-3xl text-[var(--muted)]">
          <strong>Fusion Tumor Risk (FTR)</strong> normalizes tumor fusion burden (TFB) per cohort:
          FTR = min(TFB, K) / K. Risk is High when FTR &gt; Th. Only the selected cohort is plotted below.
        </p>
      </div>
      <FtrView />
    </div>
  );
}
