#!/usr/bin/env Rscript
# Fusion plot PNG — clean exon diagram with first/last exon labels only.

fusion_csv <- Sys.getenv("FUSION_CSV")
output_png <- Sys.getenv("FUSION_PNG")
if (!nzchar(fusion_csv) || !nzchar(output_png)) {
  stop("Set FUSION_CSV and FUSION_PNG environment variables")
}

root_db <- Sys.getenv("FUSIONAR_DB_ROOT", "/home/daniela-orschanski/Documentos/FusionAR-DB")
draw_script <- Sys.getenv(
  "FUSIONAR_DRAW_SCRIPT",
  file.path(root_db, "draw_fusions_PROPIO.R")
)
exons_rdata <- Sys.getenv(
  "FUSIONAR_EXONS_RDATA",
  "/home/daniela-orschanski/Documentos/FusionAR-DB-tools/exons-arriba.RData"
)

path_archivos <- root_db
options(fusionar.center_plot = TRUE)
suppressPackageStartupMessages({
  source(draw_script)
})
load(exons_rdata)

.fusion_labels <- new.env(parent = emptyenv())
.fusion_labels$items <- list()

.base_drawExon_bigger <- drawExon_bigger

drawExon_bigger <- function(left, right, y, color, color_claro = "white", title, type) {
  side <- if (identical(color_claro, "#DCD0FF")) {
    "g1"
  } else if (identical(color_claro, "#FFDBBB")) {
    "g2"
  } else {
    "other"
  }
  .base_drawExon_bigger(left, right, y, color, color_claro, "", type)
  if (type == "exon" && nzchar(title) && title != "intergenic" && title != "dummy") {
    .fusion_labels$items[[length(.fusion_labels$items) + 1]] <- list(
      x = (left + right) / 2,
      y = if (side == "g1") y + 0.12 else y - 0.12,
      title = as.character(title),
      side = side
    )
  }
}

draw_exon_labels <- function(fontSize) {
  items <- .fusion_labels$items
  if (length(items) == 0) return

  keep <- list()
  for (side in c("g1", "g2")) {
    side_items <- items[vapply(items, function(it) identical(it$side, side), logical(1))]
    if (length(side_items) == 0) next
    nums <- suppressWarnings(as.numeric(vapply(side_items, function(it) it$title, character(1))))
    valid <- !is.na(nums)
    if (!any(valid)) next
    edge_nums <- c(min(nums[valid]), max(nums[valid]))
    for (it in side_items) {
      n <- suppressWarnings(as.numeric(it$title))
      if (!is.na(n) && n %in% edge_nums) keep[[length(keep) + 1]] <- it
    }
  }

  col <- "#334155"
  for (it in keep) {
    text(it$x, it$y, it$title, cex = 0.68 * fontSize, font = 2, col = col)
  }
}

plot_fusion_clean <- function(fusions, exons, fontSize = 1.05) {
  .fusion_labels$items <- list()
  par(bg = "#fafafa", family = "sans", xpd = NA)
  plot_Fusion_without_coverage(fusions = fusions, exons = exons, fontSize = fontSize)
  draw_exon_labels(fontSize)
}

fus <- read.csv(fusion_csv, stringsAsFactors = FALSE)
if ("gene1" %in% names(fus) && "gene2" %in% names(fus)) {
  fus$ID <- paste0(fus$gene1[1], " — ", fus$gene2[1])
}
if (!("contig1" %in% names(fus)) && "display_contig1" %in% names(fus)) {
  fus$contig1 <- fus$display_contig1
}
if (!("contig2" %in% names(fus)) && "display_contig2" %in% names(fus)) {
  fus$contig2 <- fus$display_contig2
}
if (!("contig1" %in% names(fus)) && "Chr1" %in% names(fus)) {
  fus$contig1 <- gsub("^chr", "", fus$Chr1, ignore.case = TRUE)
}
if (!("contig2" %in% names(fus)) && "Chr2" %in% names(fus)) {
  fus$contig2 <- gsub("^chr", "", fus$Chr2, ignore.case = TRUE)
}

png(
  output_png,
  width = 1360,
  height = 540,
  res = 120,
  bg = "#fafafa",
  type = "cairo"
)
tryCatch(
  {
    par(mar = c(0.4, 0.4, 0.4, 0.4))
    plot_fusion_clean(fusions = fus, exons = exons, fontSize = 1.08)
  },
  error = function(e) {
    plot(0, 0, type = "n", xlab = "", ylab = "", xaxt = "n", yaxt = "n", bty = "n", bg = "#fafafa")
    text(0, 0, paste("Could not render fusion plot:", e$message), cex = 0.9, col = "#64748b")
  }
)
dev.off()
