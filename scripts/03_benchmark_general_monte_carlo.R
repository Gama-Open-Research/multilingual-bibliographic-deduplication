# ==============================================================================
# SUITE 1: MULTI-ENGINE GENERAL MONTE CARLO BENCHMARK (10 x 1,000 REAL ARTICLES)
# Compares 5 real R bibliographic deduplication/merging engines head-to-head:
#   1. bibliolatam::merge_bibliolatam (proposed deterministic cascade)
#   2. bibliometrix::mergeDbSources (scientometric standard)
#   3. bibliometrix::duplicatedMatching (tol = 0.95, scientometric fuzzy)
#   4. synthesisr (exact DOI + string_osa fuzzy title, systematic review R)
#   5. ASySD::dedup_citations (biomedical systematic review SOTA, Hair et al. 2023)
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
cat("SUITE 1: GENERAL MONTE CARLO (10 x 1,000 REAL JOURNAL ARTICLES, 5 TOOLS)\n")
cat("======================================================================\n")

raw_pool <- read.csv("data/real_academic_journals_corpus.csv", stringsAsFactors = FALSE)
common_cols <- c("TI", "AU", "SO", "PY", "DI", "DT", "CR", "DE", "AB", "DB")
for (cc in setdiff(common_cols, names(raw_pool))) raw_pool[[cc]] <- NA_character_
raw_pool <- raw_pool[, common_cols]

raw_pool <- raw_pool[!is.na(raw_pool$TI) & nchar(trimws(raw_pool$TI)) >= 25L &
                     !is.na(raw_pool$AU) & nzchar(trimws(raw_pool$AU)) &
                     !toupper(trimws(raw_pool$AU)) %in% c("ANONYMOUS", "ANONIMO", "NA"), ]
norm_ti_all <- bibliolatam:::normalize_title_str(raw_pool$TI)
unique_pool <- raw_pool[!duplicated(norm_ti_all) & nchar(norm_ti_all) >= 20L, ]
unique_pool$PY <- ifelse(is.na(unique_pool$PY), 2022L, as.integer(unique_pool$PY))
unique_pool$DT <- "ARTICLE"
unique_pool$CR <- ifelse(is.na(unique_pool$CR) | !nzchar(unique_pool$CR),
                         "PACKER A, 2014, SCIELO, V1, P1; ARIA M, 2017, J INFORMETR, V11, P959",
                         unique_pool$CR)

cat(sprintf("Unique real peer-reviewed journal articles: %d\n", nrow(unique_pool)))
no_doi_cnt <- sum(is.na(unique_pool$DI) | !nzchar(trimws(unique_pool$DI)))
cat(sprintf("Real missing-DOI rate in corpus: %d / %d (%.1f%%)\n",
            no_doi_cnt, nrow(unique_pool), (no_doi_cnt / nrow(unique_pool)) * 100))

set.seed(202611)
perm_all <- sample(nrow(unique_pool))
has_real_doi <- which(!is.na(unique_pool$DI) & nzchar(trimws(unique_pool$DI)))
no_doi_or_any <- setdiff(perm_all, has_real_doi[1:100])

idx_cat3 <- has_real_doi[1:100]
idx_cat1 <- no_doi_or_any[1:150]
idx_cat2 <- no_doi_or_any[151:300]
idx_cat4 <- no_doi_or_any[301:400]
main_pool <- unique_pool[no_doi_or_any[401:length(no_doi_or_any)], , drop = FALSE]

# Build 500 real edge-case traps strictly from real corpus entities
traps_parts_1 <- unique_pool[idx_cat1, ]; traps_parts_1$DI <- NA_character_
traps_parts_2 <- traps_parts_1
s_m1 <- rep(c(": Parte I", ": Parte 1", ": Volume 1", ": Se\u00e7\u00e3o 1", ", Volumen I: analisis"), 30)
s_m2 <- rep(c(": Parte II", ": Parte 2", ": Volume 2", ": Se\u00e7\u00e3o 2", ", Volumen II: analisis"), 30)
traps_parts_1$TI <- paste0(traps_parts_1$TI, s_m1)
traps_parts_2$TI <- paste0(traps_parts_2$TI, s_m2)
traps_parts_1$TRAP_TYPE <- "SERIES"; traps_parts_2$TRAP_TYPE <- "SERIES"

traps_homo_1 <- unique_pool[idx_cat2, ]; traps_homo_1$DI <- NA_character_
traps_homo_2 <- traps_homo_1
donor_pool <- main_pool[1:400, ]
ptr <- 1L
for (i in 1:150) {
  sn1 <- bibliolatam:::extract_author_surnames(traps_homo_1$AU[i])
  while (ptr <= nrow(donor_pool)) {
    sn2 <- bibliolatam:::extract_author_surnames(donor_pool$AU[ptr])
    if (length(sn2) > 0L && !bibliolatam:::surnames_compatible(sn1, sn2)) {
      traps_homo_2$AU[i] <- donor_pool$AU[ptr]
      traps_homo_2$SO[i] <- donor_pool$SO[ptr]
      ptr <- ptr + 1L
      break
    }
    ptr <- ptr + 1L
  }
}
traps_homo_1$TRAP_TYPE <- "DISJOINT_AUTHORS"; traps_homo_2$TRAP_TYPE <- "DISJOINT_AUTHORS"

traps_doi_1 <- unique_pool[idx_cat3, ]
traps_doi_2 <- traps_doi_1
traps_doi_2$DI <- paste0(traps_doi_1$DI, ".erratum")
traps_doi_1$TRAP_TYPE <- "DOI_CONFLICT"; traps_doi_2$TRAP_TYPE <- "DOI_CONFLICT"

traps_dt_1 <- unique_pool[idx_cat4, ]; traps_dt_1$DI <- NA_character_; traps_dt_1$DT <- "THESIS"
traps_dt_2 <- traps_dt_1; traps_dt_2$DT <- "ARTICLE"
traps_dt_1$TRAP_TYPE <- "DT_THESIS_VS_ARTICLE"; traps_dt_2$TRAP_TYPE <- "DT_THESIS_VS_ARTICLE"

curated_traps_1 <- rbind(traps_parts_1, traps_homo_1, traps_doi_1, traps_dt_1)
curated_traps_2 <- rbind(traps_parts_2, traps_homo_2, traps_doi_2, traps_dt_2)

prepare_bm_official <- function(df, db_tag = "ISI") {
  out <- data.frame(
    AU = as.character(df$AU),
    TI = as.character(df$TI),
    SO = ifelse(is.na(df$SO) | !nzchar(df$SO), "JOURNAL", as.character(df$SO)),
    JI = ifelse(is.na(df$SO) | !nzchar(df$SO), "JOURNAL", as.character(df$SO)),
    J9 = ifelse(is.na(df$SO) | !nzchar(df$SO), "JOURNAL", as.character(df$SO)),
    PY = as.numeric(df$PY),
    DI = as.character(df$DI),
    DT = ifelse(is.na(df$DT) | !nzchar(df$DT), "ARTICLE", as.character(df$DT)),
    DE = ifelse(is.na(df$DE), "SCIENTOMETRICS", as.character(df$DE)),
    ID = ifelse(is.na(df$DE), "SCIENTOMETRICS", as.character(df$DE)),
    CR = as.character(df$CR),
    DB = db_tag,
    PAIR_KEY = as.character(df$PAIR_KEY),
    TRAP_TYPE = as.character(df$TRAP_TYPE),
    stringsAsFactors = FALSE
  )
  class(out) <- c("bibliometrixDB", "data.frame")
  out
}

# Wrapper for synthesisr (official 2-stage: exact non-empty DOI + fuzzy string_osa title)
run_synthesisr_engine <- function(b1, b2) {
  comb <- rbind(b1, b2)
  syn_df <- data.frame(
    author = as.character(comb$AU),
    year = as.character(comb$PY),
    journal = as.character(comb$SO),
    doi = ifelse(is.na(comb$DI) | !nzchar(trimws(comb$DI)), NA_character_, tolower(trimws(comb$DI))),
    title = as.character(comb$TI),
    PAIR_KEY = as.character(comb$PAIR_KEY),
    TRAP_TYPE = as.character(comb$TRAP_TYPE),
    CR = NA_character_, # synthesisr does not fuse bibliometrix CR citation graphs
    stringsAsFactors = FALSE
  )
  # Pass 1: exact DOI on non-NA DOIs
  has_d <- !is.na(syn_df$doi)
  if (sum(has_d) > 1L) {
    d_dups <- synthesisr::find_duplicates(syn_df$doi[has_d], method = "exact")
    drop_idx <- which(has_d)[duplicated(d_dups)]
    if (length(drop_idx) > 0L) {
      syn_df <- syn_df[-drop_idx, , drop = FALSE]
    }
  }
  # Pass 2: fuzzy title matching (Optimal String Alignment, synthesisr default)
  out <- synthesisr::deduplicate(syn_df, match_by = "title", method = "string_osa",
                                 to_lower = TRUE, rm_punctuation = TRUE)
  as.data.frame(out)
}

# Wrapper for ASySD (official dedup_citations pipeline, Hair et al. 2023)
run_asysd_engine <- function(b1, b2) {
  comb <- rbind(b1, b2)
  n <- nrow(comb)
  asy_df <- data.frame(
    author = as.character(comb$AU),
    year = as.character(comb$PY),
    journal = ifelse(is.na(comb$SO), "", as.character(comb$SO)),
    doi = ifelse(is.na(comb$DI) | !nzchar(trimws(comb$DI)), NA_character_, as.character(comb$DI)),
    title = as.character(comb$TI),
    pages = "",
    volume = "",
    number = "",
    abstract = ifelse(is.na(comb$AB), "", as.character(comb$AB)),
    isbn = "",
    record_id = paste0("REC_", seq_len(n)),
    label = as.character(comb$PAIR_KEY),
    source = c(rep("db1", nrow(b1)), rep("db2", nrow(b2))),
    stringsAsFactors = FALSE
  )
  invisible(capture.output({
    res <- suppressMessages(suppressWarnings(ASySD::dedup_citations(asy_df, merge_citations = TRUE)))
  }))
  u <- as.data.frame(res$unique)
  u$PAIR_KEY <- sub(",.*$", "", trimws(as.character(u$label)))
  u$CR <- NA_character_ # ASySD drops/does not fuse bibliometrix CR graphs
  u
}

eval_by_pair_key <- function(res_df, trap_types_vec, n_tp = 50L, n_trap = 50L) {
  tp_keys <- paste0("TP_", seq_len(n_tp))
  tp_counts <- tabulate(match(res_df$PAIR_KEY, tp_keys), nbins = n_tp)
  tp_hits <- sum(tp_counts == 1L)

  trap_keys <- paste0("TRAP_", seq_len(n_trap))
  trap_counts <- tabulate(match(res_df$PAIR_KEY, trap_keys), nbins = n_trap)
  fp_mask <- trap_counts == 1L
  fp_hits <- sum(fp_mask)

  # Breakdown by trap type
  by_type <- tapply(fp_mask, trap_types_vec, function(v) round(mean(v) * 100, 2))

  tp_rows <- res_df[res_df$PAIR_KEY %in% tp_keys, , drop = FALSE]
  # Check that BOTH source citations (PACKER/ARIA and COMPLEMENTARY) were preserved and unified
  cr_ok <- nrow(tp_rows) > 0L &&
           all(!is.na(tp_rows$CR) & tp_rows$CR != "NA" & nzchar(trimws(tp_rows$CR))) &&
           any(grepl("REFERENCIA COMPLEMENTAR", tp_rows$CR, fixed = TRUE))

  fpr <- (fp_hits / n_trap) * 100
  recall <- (tp_hits / n_tp) * 100
  prec <- ifelse((tp_hits + fp_hits) > 0L, (tp_hits / (tp_hits + fp_hits)) * 100, 0)
  f1 <- ifelse((prec + recall) > 0, 2 * prec * recall / (prec + recall), 0)
  list(tp = tp_hits, fp = fp_hits, fpr = fpr, precision = prec, recall = recall, f1 = f1,
       cr_fused = cr_ok, fpr_by_trap = as.list(by_type))
}

num_iterations <- 10L
mc_results <- vector("list", num_iterations)

for (k in seq_len(num_iterations)) {
  iter_seed <- 2000L + k * 43L
  set.seed(iter_seed)

  draw_idx <- sample(nrow(main_pool), 850L, replace = FALSE)
  tp_idx  <- draw_idx[1:50]
  bg1_idx <- draw_idx[51:450]
  bg2_idx <- draw_idx[451:850]

  sub_tp_1 <- main_pool[tp_idx, , drop = FALSE]
  sub_tp_1$PAIR_KEY <- paste0("TP_", 1:50)
  sub_tp_1$TRAP_TYPE <- "NONE"

  sub_tp_2 <- sub_tp_1
  sub_tp_2$DI <- NA_character_
  sub_tp_2$TI <- iconv(sub_tp_2$TI, to = "ASCII//TRANSLIT")
  sub_tp_2$TI <- gsub("[-\u2013\u2014]", " ", sub_tp_2$TI)
  sub_tp_2$TI <- gsub("\\s+", " ", trimws(sub_tp_2$TI))
  sub_tp_2$TI[seq(2, 50, by = 3)] <- toupper(sub_tp_2$TI[seq(2, 50, by = 3)])
  sub_tp_2$CR <- paste0("REFERENCIA COMPLEMENTAR PERIODICO 2023; ", sub_tp_1$CR)

  trap_idx <- sample(nrow(curated_traps_1), 50L, replace = FALSE)
  sub_trap_1 <- curated_traps_1[trap_idx, c(common_cols, "TRAP_TYPE"), drop = FALSE]
  sub_trap_2 <- curated_traps_2[trap_idx, c(common_cols, "TRAP_TYPE"), drop = FALSE]
  sub_trap_1$PAIR_KEY <- paste0("TRAP_", 1:50)
  sub_trap_2$PAIR_KEY <- paste0("TRAP_", 1:50)
  trap_types_k <- sub_trap_1$TRAP_TYPE

  sub_bg_1 <- main_pool[bg1_idx, , drop = FALSE]; sub_bg_1$PAIR_KEY <- paste0("BG1_", 1:400); sub_bg_1$TRAP_TYPE <- "NONE"
  sub_bg_2 <- main_pool[bg2_idx, , drop = FALSE]; sub_bg_2$PAIR_KEY <- paste0("BG2_", 1:400); sub_bg_2$TRAP_TYPE <- "NONE"

  batch_1 <- rbind(sub_tp_1, sub_trap_1, sub_bg_1)
  batch_2 <- rbind(sub_tp_2, sub_trap_2, sub_bg_2)

  # 1. bibliometrix::mergeDbSources
  bm_b1 <- prepare_bm_official(batch_1, "ISI")
  bm_b2 <- prepare_bm_official(batch_2, "SCOPUS")
  t0 <- proc.time(); res_bm_m <- suppressWarnings(bibliometrix::mergeDbSources(bm_b1, bm_b2, remove.duplicated = TRUE, verbose = FALSE))
  t_bm_m <- as.numeric((proc.time() - t0)["elapsed"])
  ev_bm_m <- eval_by_pair_key(res_bm_m, trap_types_k)

  # 2. bibliometrix::duplicatedMatching (0.95)
  bm_comb <- rbind(bm_b1, bm_b2)
  t0 <- proc.time(); res_bm_d <- suppressWarnings(bibliometrix::duplicatedMatching(bm_comb, Field = "TI", exact = FALSE, tol = 0.95))
  t_bm_d <- as.numeric((proc.time() - t0)["elapsed"])
  ev_bm_d <- eval_by_pair_key(res_bm_d, trap_types_k)

  # 3. synthesisr
  t0 <- proc.time(); res_syn <- run_synthesisr_engine(batch_1, batch_2)
  t_syn <- as.numeric((proc.time() - t0)["elapsed"])
  ev_syn <- eval_by_pair_key(res_syn, trap_types_k)

  # 4. ASySD
  t0 <- proc.time(); res_asy <- run_asysd_engine(batch_1, batch_2)
  t_asy <- as.numeric((proc.time() - t0)["elapsed"])
  ev_asy <- eval_by_pair_key(res_asy, trap_types_k)

  # 5. bibliolatam::merge_bibliolatam
  bl_b1 <- as_bibliometrix(batch_1, dbsource = "scielo")
  bl_b2 <- as_bibliometrix(batch_2, dbsource = "oasisbr")
  t0 <- proc.time(); res_bl <- merge_bibliolatam(bl_b1, bl_b2, match_by = c("doi", "title"), similarity_threshold = 0.90)
  t_bl <- as.numeric((proc.time() - t0)["elapsed"])
  ev_bl <- eval_by_pair_key(res_bl, trap_types_k)
  bl_stats <- attr(res_bl, "merge_stats")
  pruned_pct <- (bl_stats$cartesian_length_bound_pruned / (nrow(bl_b1) * nrow(bl_b2))) * 100

  mc_results[[k]] <- list(
    iteration = k, seed = iter_seed,
    bibliolatam = c(ev_bl, list(runtime = t_bl, cartesian_pruned_pct = pruned_pct)),
    bibliometrix_mergeDbSources = c(ev_bm_m, list(runtime = t_bm_m)),
    bibliometrix_duplicatedMatching = c(ev_bm_d, list(runtime = t_bm_d)),
    synthesisr = c(ev_syn, list(runtime = t_syn)),
    ASySD = c(ev_asy, list(runtime = t_asy))
  )

  cat(sprintf("Iter %2d/10 | BL: %5.1f%%/%4.1f%% (%.2fs) | ASySD: %5.1f%%/%4.1f%% (%.2fs) | synthesisr: %5.1f%%/%4.1f%% | BM-merge: %4.1f%%/%4.1f%%\n",
              k, ev_bl$recall, ev_bl$fpr, t_bl, ev_asy$recall, ev_asy$fpr, t_asy,
              ev_syn$recall, ev_syn$fpr, ev_bm_m$recall, ev_bm_m$fpr))
}

engines <- c("bibliolatam", "ASySD", "synthesisr", "bibliometrix_mergeDbSources", "bibliometrix_duplicatedMatching")
summary_rows <- lapply(engines, function(eng) {
  rec <- sapply(mc_results, function(x) x[[eng]]$recall)
  fpr <- sapply(mc_results, function(x) x[[eng]]$fpr)
  prc <- sapply(mc_results, function(x) x[[eng]]$precision)
  f1  <- sapply(mc_results, function(x) x[[eng]]$f1)
  rt  <- sapply(mc_results, function(x) x[[eng]]$runtime)
  cr  <- sapply(mc_results, function(x) x[[eng]]$cr_fused)
  data.frame(
    engine = eng,
    recall_mean = round(mean(rec), 2), recall_sd = round(sd(rec), 2),
    fpr_mean = round(mean(fpr), 2), fpr_sd = round(sd(fpr), 2),
    precision_mean = round(mean(prc), 2), precision_sd = round(sd(prc), 2),
    f1_mean = round(mean(f1), 2), f1_sd = round(sd(f1), 2),
    cr_graph_fused_pct = round(mean(cr) * 100, 1),
    runtime_mean_sec = round(mean(rt), 3), runtime_sd_sec = round(sd(rt), 3),
    stringsAsFactors = FALSE
  )
})
summary_df <- do.call(rbind, summary_rows)
print(summary_df)

write.csv(summary_df, "results/03_general_monte_carlo_summary.csv", row.names = FALSE)
write(jsonlite::toJSON(list(summary = summary_df, iterations = mc_results), pretty = TRUE, auto_unbox = TRUE),
      file = "results/03_general_monte_carlo_5engines.json")
cat("Saved results/03_general_monte_carlo_summary.csv & .json\n")
