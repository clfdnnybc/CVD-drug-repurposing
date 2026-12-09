# Fig S16 - PPARg virtual-screen score distribution (horizontal histogram, axis labels kept horizontal)
suppressMessages({library(data.table); library(ggplot2)})
DIR <- "/home/clfdnnybc/Desktop/claude_workspace/论文图表/新增分析/vscreen"
d <- fread(file.path(DIR, "vs_pparg_ranked.tsv"))
d <- d[!is.na(affinity)]
n_out <- sum(d$affinity > -4)
d2 <- d[affinity <= -4]

tzd <- unique(d[name %in% c("TROGLITAZONE","ROSIGLITAZONE","PIOGLITAZONE"), .(name, affinity)])
tzd[, lab := tools::toTitleCase(tolower(name))]

p <- ggplot(d2, aes(x = affinity)) +
  geom_histogram(binwidth = 0.25, boundary = 0, fill = "grey78",
                 colour = "grey35", linewidth = 0.2) +
  geom_vline(data = tzd, aes(xintercept = affinity), colour = "#B4544A",
             linetype = "22", linewidth = 0.45) +
  geom_text(data = tzd, aes(x = affinity, y = Inf, label = lab),
            hjust = 1.06, vjust = -0.45, size = 2.6, colour = "#8C3B33",
            family = "Nimbus Sans") +
  coord_flip() +
  scale_x_reverse(limits = c(-3.9, -12), breaks = seq(-12, -4, 1)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = "Docking score (kcal/mol)", y = "Number of compounds") +
  theme_classic(base_size = 9, base_family = "Nimbus Sans") +
  theme(axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        axis.text = element_text(colour = "grey15", size = 8),
        axis.title = element_text(size = 9),
        plot.margin = margin(5, 8, 5, 5))

cairo_pdf(file.path(DIR, "FigS16_PPARG_virtual_screening.pdf"), width = 3.4, height = 2.9)
print(p); dev.off()
cat("ok; omitted:", n_out, "\n")
