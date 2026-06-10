/** Gene sets used in dashboard “Genes of interest” (mirrors ETL lists). */

export const ONCOGENES = [
  "SPOP", "RET", "MYH9", "MTOR", "MET", "MECOM", "MAPK1", "MACF1", "GNAS",
  "FGFR2", "FGFR3", "ERBB2", "EP300", "EGFR", "BRAF", "MYB", "MYC", "MYBL1",
  "ETV1", "FOXR2", "EWSR1", "FUS",
];

export const TUMOR_SUPPRESSORS = [
  "ZBTB20", "TP53", "TBL1XR1", "SMARCA4", "SETD2", "RUNX1", "RB1", "PTEN",
  "NSD1", "NIPBL", "NF2", "NF1", "CREBBP", "CBFB", "ARID1A",
];

export const RTK_GENES = [
  "NTRK1", "NTRK2", "NTRK3", "ERBB2", "ALK", "EGFR", "FGFR1", "FGFR2", "FGFR3",
  "MET", "RET", "ROS1", "PDGFRA", "PDGFRB", "FLT1", "FLT3", "FLT4", "KDR",
  "KIT", "AXL", "IGF1R", "TEK", "EPHA2", "EPHA3",
];

export const GENES_OF_INTEREST_HELP =
  `Fusions where either gene belongs to a curated panel. ` +
  `Oncogenes: ${ONCOGENES.join(", ")}. ` +
  `Tumor suppressors: ${TUMOR_SUPPRESSORS.join(", ")}. ` +
  `RTK: ${RTK_GENES.join(", ")}.`;
