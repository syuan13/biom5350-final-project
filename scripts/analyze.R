# Run from the repository root. All public sample labels come from GEO metadata.
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(edgeR))
input <- file.path("data", "downloads")
out <- "outputs"
dir.create(out, showWarnings = FALSE)
panel <- read.delim("data/genes.tsv", colClasses = "character")
stopifnot(nrow(panel) == 3L, !anyDuplicated(panel$gene))

geo_metadata <- function(accession) {
    path <- file.path(input, paste0(accession, "_series_matrix.txt.gz"))
    con <- gzfile(path, "rt")
    on.exit(close(con))
    lines <- readLines(con, warn = FALSE)
    fields <- function(key) {
        rows <- lines[startsWith(lines, paste0(key, "\t"))]
        lapply(strsplit(rows, "\t", fixed = TRUE), function(x) {
            gsub('^"|"$', "", x[-1])
        })
    }
    meta <- data.frame(gsm = fields("!Sample_geo_accession")[[1]],
                       sample = fields("!Sample_title")[[1]])
    for (values in fields("!Sample_characteristics_ch1")) {
        keys <- unique(tolower(sub(":.*", "", values)))
        stopifnot(length(keys) == 1L, length(values) == nrow(meta))
        meta[[keys]] <- sub("^[^:]+: *", "", values)
    }
    stopifnot(!anyDuplicated(meta$gsm), !anyDuplicated(meta$sample))
    meta
}

# Return each deposited human profile in exactly the same Ensembl-gene order.
read_hearts <- function(meta) {
    archive <- file.path(input, "GSE141910_RAW.tar")
    members <- paste0(meta$gsm, "_", meta$sample, ".csv.gz")
    available <- untar(archive, list = TRUE)
    stopifnot(all(members %in% available))
    scratch <- tempfile("magnet-")
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))
    untar(archive, files = members, exdir = scratch)
    read_profile <- function(i) {
        path <- file.path(scratch, members[i])
        x <- read.csv(path, check.names = FALSE, colClasses = c("character", "numeric"))
        stopifnot(ncol(x) == 2L, names(x)[2] == meta$sample[i],
                  !anyDuplicated(x[[1]]), all(is.finite(x[[2]])))
        x
    }
    first <- read_profile(1)
    ids <- first[[1]]
    expr <- matrix(NA_real_, length(ids), nrow(meta), dimnames = list(ids, meta$gsm))
    expr[, 1] <- first[[2]]
    for (i in seq.int(2, nrow(meta))) {
        profile <- read_profile(i)
        # Guard against reordered rows or a missing gene in a deposited file.
        stopifnot(setequal(ids, profile[[1]]))
        expr[, i] <- profile[[2]][match(ids, profile[[1]])]
    }
    expr
}

# Engineered tissues: use NCBI's count matrix with explicit units and matched GSMs.
eht <- geo_metadata("GSE224129")
genotypes <- c("cMyBP-C+/+" = "WT", "cMyBP-C+/-" = "HET", "cMyBP-C-/-" = "HOM")
eht$group <- factor(unname(genotypes[eht$genotype]), levels = c("WT", "HET", "HOM"))
stopifnot(!anyNA(eht$group), all(table(eht$group) == 4L))
counts <- as.matrix(read.delim(file.path(input, "GSE224129_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
                               row.names = 1, check.names = FALSE))
stopifnot(setequal(colnames(counts), eht$gsm), !anyDuplicated(colnames(counts)),
          all(is.finite(counts)), all(counts >= 0), all(counts == round(counts)))
counts <- counts[, eht$gsm, drop = FALSE]
eht$raw_library_size <- unname(colSums(counts))
design_eht <- model.matrix(~ group, data = eht)
y <- DGEList(counts)
keep <- filterByExpr(y, design = design_eht)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
eht$tmm_factor <- y$samples$norm.factors
v <- voom(y, design_eht, plot = FALSE)
fit_eht <- eBayes(lmFit(v, design_eht))

# Patient hearts: select HCM and non-failing donors, then adjust for age and sex.
heart_all <- geo_metadata("GSE141910")
groups <- c("Non-Failing Donor" = "Donor", "Hypertrophic cardiomyopathy (HCM)" = "HCM")
hearts <- heart_all[heart_all$etiology %in% names(groups), ]
hearts$group <- factor(unname(groups[hearts$etiology]), levels = c("Donor", "HCM"))
hearts$age <- as.numeric(hearts$age)
hearts$sex <- factor(hearts$sex)
stopifnot(all(table(hearts$group) == c(166L, 28L)), !anyNA(hearts[, c("age", "sex")]),
          all(is.finite(hearts$age)), nlevels(hearts$sex) == 2L)
expr <- read_hearts(hearts)
# The submitter supplied SVA/voom-transformed expression. It is already on a log2 scale.
variable <- apply(expr, 1, var) > 0
expr <- expr[variable, , drop = FALSE]
design_hearts <- model.matrix(~ group + age + sex, data = hearts)
stopifnot(qr(design_hearts)$rank == ncol(design_hearts))
fit_hearts <- eBayes(lmFit(expr, design_hearts), trend = TRUE)

# Save the three preselected genes after fitting and moderating across the transcriptome.
# Each interval uses its own gene's moderated standard error and degrees of freedom.
panel_estimates <- function(fit, ids, coefficient, label) {
    stopifnot(all(ids %in% rownames(fit$coefficients)))
    k <- match(ids, rownames(fit$coefficients))
    estimate <- fit$coefficients[k, coefficient]
    se <- fit$stdev.unscaled[k, coefficient] * sqrt(fit$s2.post[k])
    margin <- qt(0.975, fit$df.total[k]) * se
    data.frame(gene = panel$gene, contrast = label, log2FC = unname(estimate),
               ci_low = unname(estimate - margin), ci_high = unname(estimate + margin),
               p = unname(fit$p.value[k, coefficient]))
}
results <- rbind(panel_estimates(fit_eht, panel$NCBI_GeneID, "groupHET", "HET_vs_WT"),
                 panel_estimates(fit_hearts, panel$Ensembl_gene_id, "groupHCM", "HCM_vs_Donor"),
                 panel_estimates(fit_eht, panel$NCBI_GeneID, "groupHOM", "HOM_vs_WT"))
results$q_BH9 <- p.adjust(results$p, method = "BH")
results <- results[order(match(results$gene, panel$gene)), ]
write.csv(results, file.path(out, "effects.csv"), row.names = FALSE)
write.csv(eht[, c("gsm", "sample", "group", "raw_library_size", "tmm_factor")],
          file.path(out, "engineered_samples.csv"), row.names = FALSE)
write.csv(hearts[, c("gsm", "sample", "group", "age", "sex")],
          file.path(out, "heart_samples.csv"), row.names = FALSE)

# PCA uses the 500 most variable genes within each study and centers each gene.
pca_scores <- function(expression, meta) {
    stopifnot(identical(colnames(expression), meta$gsm))
    top <- head(order(apply(expression, 1, var), decreasing = TRUE), 500)
    pc <- prcomp(t(expression[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
    pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    list(scores = data.frame(gsm = meta$gsm, group = meta$group, PC1 = pc$x[, 1], PC2 = pc$x[, 2]),
         pct = pct[1:2])
}
pc_eht <- pca_scores(v$E, eht)
pc_hearts <- pca_scores(expr, hearts)
write.csv(rbind(transform(pc_eht$scores, study = "GSE224129"),
                transform(pc_hearts$scores, study = "GSE141910")),
          file.path(out, "pca_scores.csv"), row.names = FALSE)
study_qc <- data.frame(study = c("GSE224129", "GSE141910"),
                       samples = c(nrow(eht), nrow(hearts)),
                       genes_before = c(nrow(counts), length(variable)),
                       genes_modelled = c(nrow(y), nrow(expr)),
                       PC1_percent = c(pc_eht$pct[1], pc_hearts$pct[1]),
                       PC2_percent = c(pc_eht$pct[2], pc_hearts$pct[2]))
write.csv(study_qc, file.path(out, "study_qc.csv"), row.names = FALSE)
source(file.path("scripts", "figures.R"))
plot_effects(results, out)
plot_qc(pc_eht, pc_hearts, out)
writeLines(capture.output(sessionInfo()), file.path(out, "R_session.txt"))
print(results, row.names = FALSE, digits = 3)
