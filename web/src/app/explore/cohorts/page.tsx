import { fetchApi, type CohortProfiles, type CohortRow } from "@/lib/api";
import { CohortsView } from "@/components/CohortsView";

export const dynamic = "force-dynamic";

export default async function CohortsPage() {
  let cohorts: CohortRow[] = [];
  let profiles: CohortProfiles = {};
  try {
    [cohorts, profiles] = await Promise.all([
      fetchApi<CohortRow[]>("/api/cohorts"),
      fetchApi<CohortProfiles>("/api/cohort-profiles"),
    ]);
  } catch {
    cohorts = [];
    profiles = {};
  }
  return (
    <div className="space-y-6">
      <div>
        <h1 className="text-3xl font-bold">Explore · Cohorts</h1>
        <p className="mt-2 text-[var(--muted)]">
          Select a cohort to explore sample metadata (tissue, histology, stage, etc.) stratified against
          fusion burden and TFB. Choose two or more cohorts for cross-cohort comparison.
          Clinical evidence is backed by CIViC accepted summaries.
        </p>
      </div>
      <CohortsView cohorts={cohorts} profiles={profiles} />
    </div>
  );
}
