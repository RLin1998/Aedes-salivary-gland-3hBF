# Figure 2C and 2D. Restore source order before MinProb so sorting the CSV
# does not change the assignment of random draws to proteins.
protein_input <- function(path) {
  raw <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  stopifnot(all(c("Accession", "AAEL", "source_row") %in% names(raw)),
            identical(sort(raw$source_row), seq_len(nrow(raw))), nrow(raw) > 0L)
  raw <- raw[order(raw$source_row), ]
  labs <- paste0(rep(c("NBF_", "BF_"), each = 3), 1:3)
  samples <- paste0("intensity_", labs)
  stopifnot(!anyDuplicated(names(raw)), all(samples %in% names(raw)),
            !anyNA(raw$Accession), all(nzchar(raw$Accession)), !anyDuplicated(raw$Accession),
            !anyDuplicated(na.omit(raw$AAEL)))
  x <- as.matrix(raw[, samples])
  rownames(x) <- raw$Accession
  stopifnot(is.numeric(x), all(is.finite(x[!is.na(x)])), all(x >= 0, na.rm = TRUE))
  # Zero in the supplied protein matrix denotes a missing measurement.
  x[x == 0] <- NA_real_
  # Keep the original source names in the exported sample coordinates.
  colnames(x) <- c(paste0("WT-", 1:3), paste0("after_blood_meal-", 1:3))
  info <- data.frame(Accession = rownames(x), AAEL = raw$AAEL,
                     WT_missing = rowSums(is.na(x[, 1:3])),
                     BF_missing = rowSums(is.na(x[, 4:6])),
                     retained = rowSums(!is.na(x)) >= 3, row.names = rownames(x))
  list(info = info, raw = x, log = log2(x[info$retained, ] + 1), table = raw, labs = labs)
}

fit_protein <- function(dat, seed = 42L, complete_only = FALSE) {
  x <- dat$log
  if (complete_only) {
    x <- x[complete.cases(x), , drop = FALSE]
  } else {
    # Load the namespace before seeding to isolate the random imputation step.
    stopifnot(requireNamespace("imputeLCMD", quietly = TRUE))
    set.seed(seed)
    invisible(capture.output(x <- imputeLCMD::impute.MinProb(x, q = 0.01)))
  }
  stopifnot(all(is.finite(x)))
  group <- factor(rep(c("WT", "BF3h"), each = 3))
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  contrast <- limma::makeContrasts(BF3h_vs_WT = BF3h - WT, levels = design)
  fit <- limma::lmFit(x, design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, contrast))
  z <- limma::topTable(fit, coef = "BF3h_vs_WT", number = Inf,
                       adjust.method = "BH", sort.by = "none")
  stopifnot(identical(rownames(z), rownames(x)), all(is.finite(z$adj.P.Val)))
  z$Sig <- ifelse(z$adj.P.Val < 0.05 & abs(z$logFC) >= 0.378,
                  ifelse(z$logFC > 0, "Up", "Down"), "None")
  list(res = cbind(dat$info[rownames(z), ], z), expr = x)
}

# Repeat both the imputation and model fitting. GSEA always uses its own
# fixed seed so changes in ranked statistics are the only varying input.
protein_sensitivity <- function(dat, modules, main, main_gsea, seeds = 1:100) {
  calls <- matrix("None", nrow(main$res), length(seeds))
  gs <- vector("list", length(seeds))
  for (i in seq_along(seeds)) {
    if (seeds[i] == 42L) {
      z <- main$res
      g <- main_gsea
    } else {
      z <- fit_protein(dat, seeds[i])$res
      g <- protein_gsea(z, modules)
    }
    stopifnot(identical(z$Accession, main$res$Accession))
    calls[, i] <- z$Sig
    gs[[i]] <- data.frame(seed = seeds[i], g[, c("ID", "setSize", "NES", "p.adjust")])
    if (i %% 10 == 0) message("Imputation sensitivity ", i, "/", length(seeds))
  }
  by_id <- data.frame(main$res[, c("Accession", "AAEL", "WT_missing", "BF_missing", "Sig")],
                      n_seeds = length(seeds), up_calls = rowSums(calls == "Up"),
                      down_calls = rowSums(calls == "Down"))
  by_id$calls <- by_id$up_calls + by_id$down_calls
  by_seed <- data.frame(seed = seeds, Up = colSums(calls == "Up"), Down = colSums(calls == "Down"))
  complete <- fit_protein(dat, complete_only = TRUE)$res
  list(features = by_id, seeds = by_seed, gsea = do.call(rbind, gs),
       complete = complete, complete_gsea = protein_gsea(complete, modules))
}
