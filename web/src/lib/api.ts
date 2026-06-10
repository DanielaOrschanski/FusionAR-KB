import { getApiBase } from "./apiBase";

export async function fetchApi<T>(path: string): Promise<T> {
  const res = await fetch(`${getApiBase()}${path}`, {
    cache: process.env.NODE_ENV === "development" ? "no-store" : undefined,
    next: process.env.NODE_ENV === "development" ? undefined : { revalidate: 3600 },
  });
  if (!res.ok) throw new Error(`API ${path}: ${res.status}`);
  return res.json() as Promise<T>;
}

export type GroupBundle = {
  high_counts: { group: string; n: number }[];
  coding_counts: { group: string; n: number }[];
  non_coding_counts: { group: string; n: number }[];
  gene_interest: { group: string; n: number; total: number; percent: number; group_label: string }[];
  kinase_percentage: { group: string; Kinase_Status: string; Fusions: number; Total: number; Percent: number }[];
  kinase_retention: { group: string; Kinase_Status: string; Fusions: number; Total: number; Percent: number }[];
  clinical_counts: {
    group: string;
    unique_fusions: number;
    clinical_fusions: number;
    percent: number;
    diagnostic: number;
    prognostic: number;
    therapeutic: number;
    diagnostic_pct: number;
    prognostic_pct: number;
    therapeutic_pct: number;
  }[];
  target_heatmap: { groups: string[]; genes: string[]; z: number[][] };
  tfb_box: Record<string, number[]>;
};

export type DashboardData = {
  kpis: {
    samples: number;
    fusions: number;
    unique_fusion_pairs: number;
    cohorts: number;
    cancer_types: number;
    clinical_fusion_pairs: number;
    therapeutic_patients: number;
    diagnostic_patients: number;
    prognostic_patients: number;
    clinical_benefit_patients: number;
    therapeutic_samples: number;
    diagnostic_samples: number;
    prognostic_samples: number;
    clinical_benefit_samples: number;
  };
  cohort_pie: { Cohort: string; samples: number }[];
  cancer_stacked: { Cancer: string; Cohort: string; n: number }[];
  clinical_evidence_types: Record<string, number>;
  by_group: { Cohort: GroupBundle; Cancer: GroupBundle };
};

export type FusionItem = {
  fusion: string;
  gene1: string;
  gene2: string;
  n_events: number;
  n_samples: number;
  cohorts: string[];
  cancers: string[];
  ps_high_pct: number;
  fes_reported: boolean;
  has_protein: boolean;
  clinical_badge: string;
  clinical_level: string | null;
  n_evidence: number;
};

export type CohortRow = {
  cohort: string;
  cancer: string | null;
  n_samples: number;
  n_fusions: number;
  unique_fusions: number;
  clinical_fusions: number;
  diagnostic_fusions: number;
  prognostic_fusions: number;
  therapeutic_fusions: number;
  ps_high: number;
  mean_tfb: number | null;
};

export type CohortProfile = {
  cohort: string;
  cancer: string | null;
  n_samples: number;
  n_fusions: number;
  unique_fusions: number;
  n_samples_clinical: number;
  n_metadata_fields: number;
  clinical_fusions: number;
  diagnostic_fusions: number;
  prognostic_fusions: number;
  therapeutic_fusions: number;
  clinical_pct: number;
  diagnostic_pct: number;
  prognostic_pct: number;
  therapeutic_pct: number;
  ps_high: number;
  mean_tfb: number | null;
  median_tfb: number | null;
  tfb_values: number[];
  cancer_breakdown: { label: string; n_samples: number }[];
  tissue_breakdown: { label: string; n_samples: number }[];
  clinical_pairs: { diagnostic: string[]; therapeutic: string[]; prognostic: string[] };
  civic_evidence: {
    fusion: string;
    type: string;
    level: string | null;
    disease: string | null;
    significance: string | null;
    therapies: string | null;
    statement: string | null;
    url: string | null;
  }[];
  top_fusions: {
    fusion: string;
    events: number;
    samples: number;
    diagnostic: boolean;
    therapeutic: boolean;
    prognostic: boolean;
  }[];
  target_genes: { gene: string; events: number }[];
  metadata_comparisons: MetadataComparison[];
};

export type MetadataGroupStats = {
  label: string;
  n_samples: number;
  n_events: number;
  events_per_sample: number;
  unique_pairs: number;
  ps_high: number;
  mean_tfb: number | null;
  median_tfb: number | null;
  sample_event_counts?: number[];
  clinical_fusions: number;
  diagnostic_fusions: number;
  therapeutic_fusions: number;
};

export type MetadataComparison = {
  field: string;
  label: string;
  n_groups: number;
  groups: MetadataGroupStats[];
};

export type CohortProfiles = Record<string, CohortProfile>;

export type FtrCohortModel = {
  n: number;
  K: number;
  Th: number;
  tfb_cutoff?: number;
  tfb_equiv_high: number;
  risk_counts: Record<string, number>;
  km_curves: { time: number; survival: number; group: string }[];
  logrank_p: number | null;
  description?: string;
  survival_endpoint?: string;
};

export type FtrExploreCohort = {
  samples: Array<Record<string, string | number | null>>;
  metadata_fields: string[];
  survival_endpoints: string[];
  tfb_quartiles: { q1: number | null; median: number | null; q3: number | null; mean?: number | null };
  ps_high_total: number;
};

export type FtrKmResult = {
  n: number;
  cutoff: number;
  risk_counts: Record<string, number>;
  km_curves: { time: number; survival: number; group: string }[];
  logrank_p: number | null;
  significant: boolean;
  summary?: {
    n_samples: number;
    ps_high_events: number;
    tfb_mean: number | null;
    tfb_median: number | null;
    tfb_q1: number | null;
    tfb_q3: number | null;
    tfb_min: number | null;
    tfb_max: number | null;
  };
};

export type FtrData = {
  presets: Array<Record<string, unknown>>;
  by_cohort: {
    cohorts: string[];
    models: Record<string, {
      tissues_available: string[];
      tissue_options: string[];
      by_tissue: Record<string, FtrCohortModel>;
      endpoints?: Record<string, string>;
    }>;
    unavailable?: Record<string, string>;
  };
  examples?: Array<FtrCohortModel & { cohort: string; tissue: string }>;
  explore?: Record<string, FtrExploreCohort>;
};
