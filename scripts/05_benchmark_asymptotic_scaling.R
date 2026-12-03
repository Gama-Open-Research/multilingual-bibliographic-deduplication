# ==============================================================================
# SUITE 3: ASYMPTOTIC SCALING & TRIANGLE-INEQUALITY PRUNING BENCHMARK
# Evaluates empirical runtime and O(1) pruning from N = 200 to N = 3,000 records
# across real combined multilingual open-access journal articles (total 4,882).
# ==============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(bibliometrix)
  library(stringdist)
  library(synthesisr)
  library(ASySD)
  library(bibliolatam)
})

cat("======================================================================\n")
cat("SUITE 3: ASYMPTOTIC SCALING BENCHMARK (N = 200 .. 3,000 REAL RECORDS)\n")
cat("======================================================================\n")

c1 <- read.csv("data/real_academic_journals_corpus.csv", stringsAsFactors = FALSE)
c2 <- read.csv("data/multilingual_journals_corpus.csv", stringsAsFactors = FALSE)
cols <- c("TI", "AU", "SO", "PY", "DI", "DT", "CR")
for (cc in setdiff(cols, names(c1))) c1[[cc]] <- NA_character_
for (cc in setdiff(cols, names(c2))) c2[[cc]] <- NA_character_
pool <- rbind(c1[, cols], c2[, cols])
pool <- pool[!is.na(pool$TI) & nchar(trimws(pool$TI)) >= 20L & !is.na(pool$AU) & nzchar(trimws(pool$AU)), ]
norm_t <- bibliolatam:::normalize_title_str(pool$TI)
pool <- pool[!duplicated(norm_t) & nchar(norm_t) >= 20L, ]
pool$PY <- ifelse(is.na(pool$PY), 2022L, as.integer(pool$PY))
pool$DT <- "ARTICLE"
pool$CR <- ifelse(is.na(pool$CR) | !nzchar(pool$CR), "PACKER A, 2014, SCIELO, V1, P1", pool$CR)
cat(sprintf("Combined deduplicated real journal pool: %d unique articles\n", nrow(pool)))

sizes <- c(200L, 500L, 1000L, 1500L, 2000L, 3000L)
scaling_rows <- list()

for (N in sizes) {
  set.seed(7700L + N)
  half <- N %/% 2L
  n_dup <- round(half * 0.20) # 20% cross-database overlap without secondary DOI
  n_uniq <- half - n_dup
  idx <- sample(nrow(pool), n_dup + 2L * n_uniq, replace = FALSE)

  dup1 <- pool[idx[1:n_dup], ]; dup2 <- dup1
  dup2$DI <- NA_character_
  dup2$TI <- iconv(dup2$TI, to = "ASCII//TRANSLIT")

  b1 <- rbind(dup1, pool[idx[(n_dup + 1):(n_dup + n_uniq)], ])
  b2 <- rbind(dup2, pool[idx[(n_dup + n_uniq + 1):(n_dup + 2L * n_uniq)], ])

  # 1. bibliolatam
  bl1 <- as_bibliometrix(b1, "scielo"); bl2 <- as_bibliometrix(b2, "oasisbr")
  t0 <- proc.time()
  r_bl <- merge_bibliolatam(bl1, bl2, match_by = c("doi", "title"), similarity_threshold = 0.90)
  t_bl <- as.numeric((proc.time() - t0)["elapsed"])
  st <- attr(r_bl, "merge_stats")
  prune_pct <- round((st$cartesian_length_bound_pruned / (half * half)) * 100, 2)

  # 2. bibliometrix::duplicatedMatching
  bm_c <- rbind(bl1, bl2)
  t0 <- proc.time()
  invisible(suppressWarnings(bibliometrix::duplicatedMatching(bm_c, Field = "TI", exact = FALSE, tol = 0.95)))
  t_bmd <- as.numeric((proc.time() - t0)["elapsed"])

  # 3. synthesisr
  comb <- rbind(b1, b2)
  syn_df <- data.frame(author = comb$AU, year = as.character(comb$PY), journal = comb$SO,
                       doi = comb$DI, title = comb$TI, stringsAsFactors = FALSE)
  t0 <- proc.time()
  invisible(synthesisr::deduplicate(syn_df, match_by = "title", method = "string_osa",
                                    to_lower = TRUE, rm_punctuation = TRUE))
  t_syn <- as.numeric((proc.time() - t0)["elapsed"])

  # 4. ASySD
  asy_df <- data.frame(author = comb$AU, year = as.character(comb$PY), journal = ifelse(is.na(comb$SO), "", comb$SO),
                       doi = comb$DI, title = comb$TI, pages = "", volume = "", number = "", abstract = "", isbn = "",
                       record_id = paste0("R", seq_len(nrow(comb))), label = "L", source = "S", stringsAsFactors = FALSE)
  t0 <- proc.time()
  invisible(capture.output(suppressMessages(suppressWarnings(ASySD::dedup_citations(asy_df, merge_citations = TRUE)))))
  t_asy <- as.numeric((proc.time() - t0)["elapsed"])

  scaling_rows[[length(scaling_rows) + 1L]] <- data.frame(
    total_records = N,
    cartesian_pairs = half * half,
    bibliolatam_sec = round(t_bl, 3),
    asysd_sec = round(t_asy, 3),
    synthesisr_sec = round(t_syn, 3),
    bm_duplicatedMatching_sec = round(t_bmd, 3),
    speedup_vs_bm_dupMatch = round(t_bmd / max(t_bl, 0.001), 2),
    speedup_vs_synthesisr = round(t_syn / max(t_bl, 0.001), 2),
    cartesian_length_pruned_pct = prune_pct,
    stringsAsFactors = FALSE
  )
  r <- scaling_rows[[length(scaling_rows)]]
  cat(sprintf("N=%4d (%7d pairs) | BL: %5.3fs (Poda %.1f%%) | ASySD: %5.3fs | syn: %6.3fs | BM-dup: %6.3fs\n",
              N, half * half, r$bibliolatam_sec, prune_pct, r$asysd_sec, r$synthesisr_sec, r$bm_duplicatedMatching_sec))
}

scaling_df <- do.call(rbind, scaling_rows)
write.csv(scaling_df, "results/05_asymptotic_scaling_summary.csv", row.names = FALSE)
write(jsonlite::toJSON(scaling_df, pretty = TRUE, auto_unbox = TRUE), file = "results/05_asymptotic_scaling_results.json")
cat("Saved results/05_asymptotic_scaling_summary.csv & .json\n")
