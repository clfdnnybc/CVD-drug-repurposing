# =============================================================================
# 06 Drug downstream | ATC class enrichment among candidates
# -----------------------------------------------------------------------------
# Purpose : Fisher test of ATC level-1 classes vs all LINCS compounds.
# Inputs  : candidate drugs; ChEMBL ATC
# Outputs : OR and adjusted P; Fig. 6A; Table S14
# Paper   : Results 3.6; Fig. 6A
# Origin  : author's original analysis script (drug_downstream/3)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(ggplot2)})
FAM <- FONT_FAMILY   # same source as Helvetica
OUT <- file.path(RESULTS, "06_drug_downstream", "atc_enrichment")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. Data ============
atc <- fread(CHEMBL_ATC)
moa <- fread(CHEMBL_MECHANISM)
drug_set <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
pert <- fread(LINCS_PERT_INFO)
pert <- pert[pert_type == "trt_cp" & inchi_key != "-666" & !is.na(inchi_key)]
pi2key <- unique(pert[, .(pert_iname, inchi_key)])

atc_cols <- c("inchi_key", "atc_code", "level1", "level1_description",
              "level2", "level2_description")

# ============ 2. Background (all trt_cp drugs) → ATC ============
all_atc <- merge(pi2key, atc[, ..atc_cols], by = "inchi_key", allow.cartesian = TRUE)
n_all <- uniqueN(pi2key$pert_iname)
n_all_atc <- uniqueN(all_atc$pert_iname)

# ============ 3. top200 → ATC ============
top200 <- drug_set[1:200]
top200_key <- pi2key[pert_iname %in% top200$pert_iname]
top200_atc <- merge(top200_key, atc[, ..atc_cols], by = "inchi_key", allow.cartesian = TRUE)
n_top_atc <- uniqueN(top200_atc$pert_iname)

cat(sprintf("[Coverage] top200 with ATC: %d/200 (%.1f%%); background with ATC: %d/%d (%.1f%%)\n",
            n_top_atc, 100*n_top_atc/200, n_all_atc, n_all, 100*n_all_atc/n_all))

# ============ 4. ATC level1 distribution + Fisher enrichment ============
lvl1_top <- top200_atc[, .(n_drugs = uniqueN(pert_iname)), by = .(level1, level1_description)]
lvl1_bg  <- all_atc[, .(n_drugs = uniqueN(pert_iname)), by = .(level1, level1_description)]

classes <- sort(union(lvl1_top$level1, lvl1_bg$level1))
enr <- rbindlist(lapply(classes, function(cl) {
  a <- lvl1_top[level1 == cl, n_drugs]; if (length(a) == 0) a <- 0
  b <- lvl1_bg[level1 == cl, n_drugs];  if (length(b) == 0) b <- 0
  # 2x2 Fisher: top200 with/without this class vs background with/without
  mat <- matrix(c(a, n_top_atc - a, b, n_all_atc - b), nrow = 2)
  ft <- fisher.test(mat)
  desc <- if (cl %in% lvl1_top$level1) lvl1_top[level1 == cl, level1_description] else
          lvl1_bg[level1 == cl, level1_description]
  data.table(level1 = cl, level1_description = desc,
             top200_n = a, top200_pct = 100 * a / n_top_atc,
             bg_n = b, bg_pct = 100 * b / n_all_atc,
             or = ft$estimate, pvalue = ft$p.value)
}))
enr[, padj := p.adjust(pvalue, method = "BH")]
enr <- enr[order(pvalue)]
fwrite(enr, file.path(OUT, "atc_level1_enrichment.csv"))

cat("\n[ATC level1 enrichment] top200 vs background (sorted by p):\n")
print(enr[, .(level1, level1_description, top200_pct = round(top200_pct, 1),
              bg_pct = round(bg_pct, 1), or = round(or, 2),
              padj = signif(padj, 2))])

# ============ 5. Figure: level1 distribution comparison (top200 vs background) ============
plot_dt <- enr[order(-top200_pct)]
plot_dt[, level1 := factor(level1, levels = plot_dt$level1)]
plong <- melt(plot_dt[, .(level1, level1_description, top200_pct, bg_pct)],
              id.vars = c("level1", "level1_description"),
              variable.name = "group", value.name = "pct")
plong[group == "top200_pct", group := "Top200 candidates"]
plong[group == "bg_pct", group := "All LINCS compounds"]

p <- ggplot(plong, aes(x = level1, y = pct, fill = group)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_fill_manual(values = c("Top200 candidates" = "firebrick", "All LINCS compounds" = "steelblue")) +
  labs(x = "ATC Level 1 (anatomical class)", y = "Proportion (%)", fill = "") +
  theme_minimal(base_size = 15, base_family = FAM) +
  theme(legend.position = "top",
        legend.text = element_text(size = 13),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12),
        axis.text.y = element_text(size = 13),
        axis.title = element_text(size = 14),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 8, 4, 4))
cairo_pdf(file.path(OUT, "barplot_atc_level1.pdf"), width = 7.0, height = 3.6, family = FAM)
print(p); dev.off()

# ============ 6. Top20 drug details (ATC + MoA) ============
moa_cols <- c("inchi_key", "mechanism_of_action", "action_type")
top20 <- drug_set[1:20]
top20_key <- pi2key[pert_iname %in% top20$pert_iname]
d20 <- merge(top20_key, atc[, ..atc_cols], by = "inchi_key", allow.cartesian = TRUE)
d20 <- merge(d20, moa[, ..moa_cols], by = "inchi_key", allow.cartesian = TRUE)
d20 <- merge(d20, top20[, .(pert_iname, n_top100, n_tissues, n_traits, avg_rank)],
             by = "pert_iname", allow.cartesian = TRUE)
# Take one representative ATC + MoA per drug (deduplicated)
d20_sum <- d20[, .(atc_codes = paste(unique(atc_code), collapse = "; "),
                   level1_desc = paste(unique(level1_description), collapse = "; "),
                   moa = paste(unique(mechanism_of_action[!is.na(mechanism_of_action)]), collapse = "; ")),
               by = .(pert_iname, n_top100, n_tissues, n_traits, avg_rank)][order(-n_top100)]
fwrite(d20_sum, file.path(OUT, "top20_drugs_atc_moa.csv"))
cat("\n[Top20 drugs · ATC class + MoA]:\n")
print(d20_sum[, .(pert_iname, n_top100, level1_desc, moa = substr(moa, 1, 40))])

cat("\nDone! Output in", OUT, "\n")
