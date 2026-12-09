# Direct row labels, colors and shapes distinguish the three within-study comparisons.
plot_effects <- function(results, out) {
    contrasts <- c("HET_vs_WT", "HCM_vs_Donor", "HOM_vs_WT")
    labels <- c("One-copy disruption vs WT", "HCM heart vs donor", "Two-copy disruption vs WT")
    colors <- c("#14766F", "#2D507B", "#AA572F")
    symbols <- c(16, 18, 17)
    genes <- c("ATP2A2", "RYR2", "PLN")
    group_top <- c(11.35, 7.5, 3.65)
    offsets <- c(0.85, 1.75, 2.65)
    limits <- range(c(0, results$ci_low, results$ci_high))
    ticks <- pretty(limits, n = 5)
    xlim <- range(ticks)
    draw <- function() {
        layout(matrix(1:2, nrow = 1), widths = c(0.44, 0.56))
        par(mar = c(3.45, 0.35, 0.55, 0.55), xaxs = "i", yaxs = "i",
            family = "sans", fg = "#233548", col.axis = "#33485B")
        plot.new()
        plot.window(xlim = c(0, 1), ylim = c(0.25, 11.9))
        for (j in seq_along(genes)) {
            text(0.01, group_top[j], genes[j], adj = 0, font = 4, cex = 1.10, col = "#172C3E")
            text(rep(0.05, 3), group_top[j] - offsets, labels, adj = 0, cex = 0.96,
                 col = "#33485B")
        }
        par(mar = c(3.45, 0.1, 0.55, 0.7))
        plot.new()
        plot.window(xlim = xlim, ylim = c(0.25, 11.9))
        abline(v = ticks, col = "#E1E7EB", lwd = 0.8)
        abline(v = 0, col = "#657784", lty = 2, lwd = 1.1)
        for (j in seq_along(genes)) {
            subset <- results[results$gene == genes[j], ]
            subset <- subset[match(contrasts, subset$contrast), ]
            y <- group_top[j] - offsets
            segments(subset$ci_low, y, subset$ci_high, y, col = colors, lwd = 2)
            segments(subset$ci_low, y - 0.12, subset$ci_low, y + 0.12, col = colors)
            segments(subset$ci_high, y - 0.12, subset$ci_high, y + 0.12, col = colors)
            points(subset$log2FC, y, pch = symbols, col = colors, cex = 1.17)
        }
        axis(1, at = ticks, labels = format(ticks, trim = TRUE), tck = -0.019,
             mgp = c(2, 0.54, 0), cex.axis = 0.95, col = "#8C99A2")
        mtext(expression(log[2]~"fold change (95% CI)"), side = 1, line = 2.0, cex = 1.0)
    }
    png(file.path(out, "figure1.png"), width = 6.75, height = 4.15, units = "in",
        res = 300, pointsize = 12, bg = "white")
    draw()
    dev.off()
    pdf(file.path(out, "figure1.pdf"), width = 6.75, height = 4.15, pointsize = 12,
        useDingbats = FALSE)
    draw()
    dev.off()
}

plot_qc <- function(pc_eht, pc_hearts, out) {
    cols <- c(WT = "#657784", HET = "#14766F", HOM = "#AA572F", Donor = "#81919F", HCM = "#2D507B")
    pdf(file.path(out, "pca_qc.pdf"), width = 8.2, height = 4.3, useDingbats = FALSE)
    par(mfrow = c(1, 2), mar = c(4.1, 4.0, 3.8, 1), mgp = c(2.35, 0.68, 0), las = 1)
    panel <- function(pc, title, groups) {
        scores <- pc$scores
        plot(scores$PC1, scores$PC2, pch = 19,
             col = adjustcolor(cols[as.character(scores$group)], alpha.f = 0.75),
             xlab = sprintf("PC1 (%.1f%%)", pc$pct[1]), ylab = sprintf("PC2 (%.1f%%)", pc$pct[2]))
        mtext(title, side = 3, line = 2.15, font = 2, cex = 1.12)
        legend("top", inset = c(0, -0.13), xpd = NA, legend = groups, col = cols[groups],
               pch = 19, bty = "n", horiz = TRUE, cex = 0.86)
    }
    panel(pc_eht, "Engineered cardiac tissue", c("WT", "HET", "HOM"))
    panel(pc_hearts, "Human left ventricle", c("Donor", "HCM"))
    dev.off()
}
