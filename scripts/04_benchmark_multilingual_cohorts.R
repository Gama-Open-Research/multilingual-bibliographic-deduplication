# ==============================================================================
# SUITE 2: MULTILINGUAL & CROSS-LINGUAL MONTE CARLO BENCHMARK (5 ENGINES)
# Part A: Quantitative Diacritic, Orthographic & Onomastic Profile (n = 1,783)
# Part B: Intra-Language Monte Carlo (5 strata x 10 runs = 50 simulations)
# Part C: Cross-Lingual & Structural Failure Modes (C1..C7 x 10 runs = 90 sims)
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
cat("SUITE 2: MULTILINGUAL & CROSS-LINGUAL MONTE CARLO (5 ENGINES)\n")
cat("======================================================================\n")

corpus <- read.csv("data/multilingual_journals_corpus.csv", stringsAsFactors = FALSE)
groups <- c("EN_CONTROL", "PT_BR", "PT_PT", "ES_MX", "ES_OTHER")

# Part A: Morphological & Onomastic Audit
analyze_stratum <- function(df) {
  ti <- df$TI; au <- df$AU
  ti_ascii <- iconv(ti, to = "ASCII//TRANSLIT")
  ti_ascii[is.na(ti_ascii)] <- ti[is.na(ti_ascii)]
  accent_dists <- mapply(function(a, b) utils::adist(a, b)[1, 1], ti, ti_ascii)
  lens <- pmax(nchar(ti), 1L)
  accent_ratio <- accent_dists / lens
  has_non_ascii <- grepl("[^\x01-\x7F]", ti)
  has_hyphen_apos <- grepl("[-'\u2019\u2013\u2014]", ti)
  has_pt_pt_ortho <- grepl("facto|project|adop\u00e7|ac\u00e7|direc\u00e7|recep\u00e7|percep\u00e7|\u00f3ptim|econ\u00f3m|electr\u00f3n|planeament|equipa|controlo|registo|sec\u00e7|infe\u00e7", tolower(ti))
  has_es_chars <- grepl("\u00f1|\u00fc|\u00bf|\u00a1", tolower(ti))
  has_compound_au <- vapply(au, function(a_str) {
    parts <- trimws(unlist(strsplit(as.character(a_str), ";", fixed = TRUE)))
    any(vapply(parts, function(p) {
      toks <- unlist(strsplit(gsub(",", " ", p), "\\s+"))
      length(toks[nzchar(toks)]) >= 3L
    }, logical(1L)))
  }, logical(1L))
  has_particles_au <- grepl("\\b(DA|DE|DO|DAS|DOS|DEL|LA|LAS|LOS|Y|SAN|SANTA|FILHO|NETO|JUNIOR)\\b", toupper(au))
  list(
    n_articles = nrow(df),
    mean_title_len = round(mean(lens), 2),
    pct_with_diacritics = round(mean(has_non_ascii) * 100, 2),
    mean_diacritic_edits = round(mean(accent_dists), 2),
    mean_diacritic_density_pct = round(mean(accent_ratio) * 100, 2),
    pct_failing_tol95_by_accents_alone = round(mean(accent_ratio > 0.05) * 100, 2),
    pct_with_hyphens_or_apostrophes = round(mean(has_hyphen_apos) * 100, 2),
    pct_with_pt_pt_orthography = round(mean(has_pt_pt_ortho) * 100, 2),
    pct_with_spanish_specific_chars = round(mean(has_es_chars) * 100, 2),
    pct_compound_surnames = round(mean(has_compound_au) * 100, 2),
    pct_particles_or_agnatic_surnames = round(mean(has_particles_au) * 100, 2)
  )
}
morph_profile <- lapply(setNames(groups, groups), function(g) analyze_stratum(corpus[corpus$LANG_GROUP == g, ]))

odf <- read.csv("data/oasisbr_bilingual_audit_sample.csv", stringsAsFactors = FALSE)
is_biling_ti <- grepl(" / | = | \\[.*\\b(the|of|in|and|analysis|study)\\b", tolower(odf$TI))
oasis_audit <- list(n_oasis = nrow(odf), n_bilingual_concat = sum(is_biling_ti), pct = round(mean(is_biling_ti) * 100, 2))

# Engine wrappers
prepare_bm_df <- function(df, db_tag = "ISI") {
  for (col in c("VL", "BP", "AB", "DE", "CR", "DT", "DI")) {
    if (!col %in% names(df)) df[[col]] <- NA_character_
  }
  out <- data.frame(
    AU = as.character(df$AU), TI = as.character(df$TI),
    SO = ifelse(is.na(df$SO) | !nzchar(df$SO), "JOURNAL", as.character(df$SO)),
    JI = ifelse(is.na(df$SO) | !nzchar(df$SO), "JOURNAL", as.character(df$SO)),
    J9 = ifelse(is.na(df$SO) | !nzchar(df$SO), "JOURNAL", as.character(df$SO)),
    PY = as.numeric(df$PY), DI = as.character(df$DI),
    DT = ifelse(is.na(df$DT) | !nzchar(df$DT), "ARTICLE", as.character(df$DT)),
    DE = ifelse(is.na(df$DE), "KEYWORD", as.character(df$DE)),
    ID = ifelse(is.na(df$DE), "KEYWORD", as.character(df$DE)),
    CR = ifelse(is.na(df$CR) | !nzchar(df$CR), "REF_DEFAULT, 2020, J, V1, P1", as.character(df$CR)),
    VL = as.character(df$VL), BP = as.character(df$BP),
    DB = db_tag, PAIR_KEY = as.character(df$PAIR_KEY),
    stringsAsFactors = FALSE
  )
  class(out) <- c("bibliometrixDB", "data.frame")
  out
}

run_synthesisr <- function(df1, df2) {
  comb <- rbind(df1, df2)
  syn_df <- data.frame(
    author = as.character(comb$AU), year = as.character(comb$PY),
    journal = as.character(comb$SO),
    doi = ifelse(is.na(comb$DI) | !nzchar(trimws(comb$DI)), NA_character_, tolower(trimws(comb$DI))),
    title = as.character(comb$TI), PAIR_KEY = as.character(comb$PAIR_KEY),
    CR = NA_character_, stringsAsFactors = FALSE
  )
  has_d <- !is.na(syn_df$doi)
  if (sum(has_d) > 1L) {
    d_dups <- synthesisr::find_duplicates(syn_df$doi[has_d], method = "exact")
    idx_has <- which(has_d)
    drop_idx <- idx_has[duplicated(d_dups)]
    if (length(drop_idx) > 0L) syn_df <- syn_df[-drop_idx, , drop = FALSE]
  }
  as.data.frame(synthesisr::deduplicate(syn_df, match_by = "title", method = "string_osa",
                                        to_lower = TRUE, rm_punctuation = TRUE))
}

run_asysd <- function(df1, df2) {
  for (col in c("VL", "BP", "AB")) {
    if (!col %in% names(df1)) df1[[col]] <- NA_character_
    if (!col %in% names(df2)) df2[[col]] <- NA_character_
  }
  comb <- rbind(df1, df2)
  asy_df <- data.frame(
    author = as.character(comb$AU), year = as.character(comb$PY),
    journal = ifelse(is.na(comb$SO), "", as.character(comb$SO)),
    doi = ifelse(is.na(comb$DI) | !nzchar(trimws(comb$DI)), NA_character_, as.character(comb$DI)),
    title = as.character(comb$TI),
    pages = ifelse(is.na(comb$BP), "", as.character(comb$BP)),
    volume = ifelse(is.na(comb$VL), "", as.character(comb$VL)),
    number = "", abstract = "", isbn = "",
    record_id = paste0("REC_", seq_len(nrow(comb))),
    label = as.character(comb$PAIR_KEY),
    source = c(rep("db1", nrow(df1)), rep("db2", nrow(df2))),
    stringsAsFactors = FALSE
  )
  invisible(capture.output({
    res <- suppressMessages(suppressWarnings(ASySD::dedup_citations(asy_df, merge_citations = TRUE)))
  }))
  u <- as.data.frame(res$unique)
  u$PAIR_KEY <- sub(",.*$", "", trimws(as.character(u$label)))
  u$CR <- NA_character_
  u
}

eval_out <- function(res_df, n_tp, n_trap) {
  tp_det <- if (n_tp > 0L) sum(tabulate(match(res_df$PAIR_KEY, paste0("TP_", seq_len(n_tp))), nbins = n_tp) == 1L) else 0L
  fp_det <- if (n_trap > 0L) sum(tabulate(match(res_df$PAIR_KEY, paste0("TRAP_", seq_len(n_trap))), nbins = n_trap) == 1L) else 0L
  rec <- if (n_tp > 0L) (tp_det / n_tp) * 100 else NA_real_
  fpr <- if (n_trap > 0L) (fp_det / n_trap) * 100 else NA_real_
  prec <- if ((tp_det + fp_det) > 0L) (tp_det / (tp_det + fp_det)) * 100 else if (n_tp == 0L && fp_det == 0L) 100 else 0
  list(recall = rec, fpr = fpr, precision = prec)
}

perturb_secondary_index <- function(df, lang_grp) {
  out <- df; n <- nrow(out)
  ti_trans <- iconv(out$TI, to = "ASCII//TRANSLIT")
  ti_trans[is.na(ti_trans)] <- out$TI[is.na(ti_trans)]
  ti_trans <- gsub("[-\u2013\u2014]", " ", ti_trans)
  ti_trans <- gsub("[\u00bf\u00a1]", "", ti_trans)
  ti_trans <- gsub("\\s+", " ", trimws(ti_trans))
  ti_trans[seq_len(n) %% 3L == 0L] <- toupper(ti_trans[seq_len(n) %% 3L == 0L])
  out$TI <- ti_trans
  out$AU <- vapply(seq_len(n), function(idx) {
    au_raw <- as.character(out$AU[idx])
    au_ascii <- iconv(au_raw, to = "ASCII//TRANSLIT"); if (is.na(au_ascii)) au_ascii <- au_raw
    authors <- trimws(unlist(strsplit(au_ascii, ";", fixed = TRUE)))
    if (length(authors) == 0L) return(au_raw)
    first_a <- authors[1]
    toks <- unlist(strsplit(first_a, "\\s+")); toks <- toks[nzchar(toks)]
    if (lang_grp %in% c("ES_MX", "ES_OTHER") && length(toks) >= 3L) {
      first_a <- if (idx %% 2L == 0L) paste0(toks[1], "-", toks[2], " ", paste(toks[3:length(toks)], collapse = " ")) else paste(toks[1], toks[length(toks)])
    } else if (lang_grp %in% c("PT_BR", "PT_PT") && length(toks) >= 3L) {
      toks_np <- toks[!tolower(toks) %in% c("da", "de", "do", "das", "dos")]
      if (length(toks_np) >= 2L) first_a <- paste(toks_np, collapse = " ")
    }
    if (length(authors) > 1L && idx %% 2L == 1L) paste(c(first_a, authors[-1]), collapse = "; ") else first_a
  }, character(1L))
  out$DI <- NA_character_
  out
}

build_stratum_traps <- function(trap_seed_df, extra_authors_pool, lang_grp) {
  t1 <- trap_seed_df; t2 <- trap_seed_df
  idx_s <- 1:10; t1$DI[idx_s] <- NA_character_; t2$DI[idx_s] <- NA_character_
  if (lang_grp == "PT_BR") {
    s1 <- rep(c(": Parte I", ": Parte 1", ": Volume 1", ": Se\u00e7\u00e3o 1", " - Ensaio I"), 2)
    s2 <- rep(c(": Parte II", ": Parte 2", ": Volume 2", ": Se\u00e7\u00e3o 2", " - Ensaio II"), 2)
  } else if (lang_grp == "PT_PT") {
    s1 <- rep(c(": Parte I", ": Parte 1", ": Volume I", ": Sec\u00e7\u00e3o 1", " - Fase I"), 2)
    s2 <- rep(c(": Parte II", ": Parte 2", ": Volume II", ": Sec\u00e7\u00e3o 2", " - Fase II"), 2)
  } else if (lang_grp %in% c("ES_MX", "ES_OTHER")) {
    s1 <- rep(c(": Parte I", ": Parte 1", ": Volumen I", ": Secci\u00f3n 1", ": Tomo I"), 2)
    s2 <- rep(c(": Parte II", ": Parte 2", ": Volumen II", ": Secci\u00f3n 2", ": Tomo II"), 2)
  } else {
    s1 <- rep(c(": Part I", ": Part 1", ": Volume 1", ": Section 1", " - Phase I"), 2)
    s2 <- rep(c(": Part II", ": Part 2", ": Volume 2", ": Section 2", " - Phase II"), 2)
  }
  t1$TI[idx_s] <- paste0(t1$TI[idx_s], s1); t2$TI[idx_s] <- paste0(t2$TI[idx_s], s2)

  idx_h <- 11:20; t1$DI[idx_h] <- NA_character_; t2$DI[idx_h] <- NA_character_
  ptr <- 1L
  for (m in seq_along(idx_h)) {
    sn_o <- bibliolatam:::extract_author_surnames(t1$AU[idx_h[m]])
    placed <- FALSE
    while (ptr <= length(extra_authors_pool)) {
      cand <- extra_authors_pool[ptr]; ptr <- ptr + 1L
      sn_c <- bibliolatam:::extract_author_surnames(cand)
      if (length(sn_c) > 0L && !bibliolatam:::surnames_compatible(sn_o, sn_c)) {
        t2$AU[idx_h[m]] <- cand; placed <- TRUE; break
      }
    }
    if (!placed) t2$AU[idx_h[m]] <- "ZIMMERMANN K"
  }

  idx_d <- 21:30
  b_dois <- ifelse(is.na(t1$DI[idx_d]) | !nzchar(t1$DI[idx_d]), paste0("10.1590/real.", idx_d), t1$DI[idx_d])
  t1$DI[idx_d] <- b_dois; t2$DI[idx_d] <- paste0(b_dois, ".erratum")

  idx_dt <- 31:40; t1$DI[idx_dt] <- NA_character_; t2$DI[idx_dt] <- NA_character_
  t1$DT[idx_dt] <- "THESIS"; t2$DT[idx_dt] <- "ARTICLE"

  t1$PAIR_KEY <- paste0("TRAP_", 1:40); t2$PAIR_KEY <- paste0("TRAP_", 1:40)
  list(t1 = t1, t2 = t2)
}

run_5_engines <- function(df1, df2, n_tp, n_trap) {
  bm1 <- prepare_bm_df(df1, "ISI"); bm2 <- prepare_bm_df(df2, "SCOPUS")
  r_bmm <- suppressWarnings(bibliometrix::mergeDbSources(bm1, bm2, remove.duplicated = TRUE, verbose = FALSE))
  r_bmf <- suppressWarnings(bibliometrix::duplicatedMatching(rbind(bm1, bm2), Field = "TI", exact = FALSE, tol = 0.95))
  r_syn <- run_synthesisr(bm1, bm2)
  r_asy <- run_asysd(bm1, bm2)
  bl1 <- as_bibliometrix(bm1, "scielo"); bl2 <- as_bibliometrix(bm2, "oasisbr")
  r_bl <- merge_bibliolatam(bl1, bl2, match_by = c("doi", "title"), similarity_threshold = 0.90)
  list(
    bibliolatam = eval_out(r_bl, n_tp, n_trap),
    ASySD = eval_out(r_asy, n_tp, n_trap),
    synthesisr = eval_out(r_syn, n_tp, n_trap),
    bm_mergeDbSources = eval_out(r_bmm, n_tp, n_trap),
    bm_duplicatedMatching = eval_out(r_bmf, n_tp, n_trap)
  )
}

# Part B: Intra-Language Monte Carlo (5 strata x 10 runs)
cat("\n--- Part B: Intra-Language Monte Carlo (5 Strata x 10 Runs x 5 Engines) ---\n")
num_iter <- 10L
eng_names <- c("bibliolatam", "ASySD", "synthesisr", "bm_mergeDbSources", "bm_duplicatedMatching")
intra_rows <- list()

for (g_idx in seq_along(groups)) {
  grp <- groups[g_idx]
  pool_g <- corpus[corpus$LANG_GROUP == grp, , drop = FALSE]
  pool_g$PY <- ifelse(is.na(pool_g$PY), 2022, pool_g$PY)
  runs <- vector("list", num_iter)
  for (k in seq_len(num_iter)) {
    set.seed(5000L + g_idx * 100L + k)
    n_tp <- 40L; n_trap <- 40L
    n_bg <- min(50L, floor((nrow(pool_g) - n_tp - n_trap) / 2L))
    s_idx <- sample(nrow(pool_g), n_tp + n_trap + 2L * n_bg, replace = FALSE)
    tp1 <- pool_g[s_idx[1:n_tp], , drop = FALSE]; tp1$PAIR_KEY <- paste0("TP_", seq_len(n_tp))
    tp2 <- perturb_secondary_index(tp1, grp)
    traps <- build_stratum_traps(pool_g[s_idx[41:80], , drop = FALSE], pool_g$AU[-s_idx[1:80]], grp)
    bg1 <- pool_g[s_idx[81:(80 + n_bg)], , drop = FALSE]; bg1$PAIR_KEY <- paste0("BG1_", seq_len(n_bg))
    bg2 <- pool_g[s_idx[(81 + n_bg):(80 + 2L * n_bg)], , drop = FALSE]; bg2$PAIR_KEY <- paste0("BG2_", seq_len(n_bg))
    runs[[k]] <- run_5_engines(rbind(tp1, traps$t1, bg1), rbind(tp2, traps$t2, bg2), n_tp, n_trap)
  }
  for (eng in eng_names) {
    rec <- sapply(runs, function(x) x[[eng]]$recall)
    fpr <- sapply(runs, function(x) x[[eng]]$fpr)
    prc <- sapply(runs, function(x) x[[eng]]$precision)
    intra_rows[[length(intra_rows) + 1L]] <- data.frame(
      stratum = grp, engine = eng,
      recall_mean = round(mean(rec), 2), recall_sd = round(sd(rec), 2),
      fpr_mean = round(mean(fpr), 2), fpr_sd = round(sd(fpr), 2),
      precision_mean = round(mean(prc), 2), precision_sd = round(sd(prc), 2),
      stringsAsFactors = FALSE
    )
  }
  bl_r <- intra_rows[[length(intra_rows) - 4L]]
  asy_r <- intra_rows[[length(intra_rows) - 3L]]
  syn_r <- intra_rows[[length(intra_rows) - 2L]]
  bmm_r <- intra_rows[[length(intra_rows) - 1L]]
  cat(sprintf("%-10s | BL: %5.1f%%/%4.1f%% | ASySD: %5.1f%%/%4.1f%% | syn: %5.1f%%/%4.1f%% | BM-merge: %5.1f%%/%4.1f%%\n",
              grp, bl_r$recall_mean, bl_r$fpr_mean, asy_r$recall_mean, asy_r$fpr_mean,
              syn_r$recall_mean, syn_r$fpr_mean, bmm_r$recall_mean, bmm_r$fpr_mean))
}
intra_df <- do.call(rbind, intra_rows)

# Part C: Cross-Lingual & Structural Failure Modes (C1..C7 x 10 runs)
cat("\n--- Part C: Cross-Lingual & Structural Failure Modes (C1..C7 x 10 Runs x 5 Engines) ---\n")
pt_pt_pool <- corpus[corpus$LANG_GROUP == "PT_PT", ]; pt_br_pool <- corpus[corpus$LANG_GROUP == "PT_BR", ]
es_mx_pool <- corpus[corpus$LANG_GROUP == "ES_MX", ]; es_ot_pool <- corpus[corpus$LANG_GROUP == "ES_OTHER", ]
en_pool    <- corpus[corpus$LANG_GROUP == "EN_CONTROL", ]

convert_pt_pt_to_pt_br <- function(titles) {
  x <- titles
  subs <- list(
    c("Factores", "Fatores"), c("factores", "fatores"), c("Factor", "Fator"), c("factor", "fator"),
    c("Adop\u00e7\u00e3o", "Ado\u00e7\u00e3o"), c("adop\u00e7\u00e3o", "ado\u00e7\u00e3o"),
    c("Ac\u00e7\u00e3o", "A\u00e7\u00e3o"), c("ac\u00e7\u00e3o", "a\u00e7\u00e3o"),
    c("Direc\u00e7\u00e3o", "Dire\u00e7\u00e3o"), c("direc\u00e7\u00e3o", "dire\u00e7\u00e3o"),
    c("Infe\u00e7\u00e3o", "Infec\u00e7\u00e3o"), c("infe\u00e7\u00e3o", "infec\u00e7\u00e3o"),
    c("Projecto", "Projeto"), c("projecto", "projeto"),
    c("Econ\u00f3mico", "Econ\u00f4mico"), c("econ\u00f3mico", "econ\u00f4mico"),
    c("\u00d3ptimo", "\u00d3timo"), c("\u00f3ptimo", "\u00f3timo"),
    c("Electr\u00f3nico", "Eletr\u00f4nico"), c("electr\u00f3nico", "eletr\u00f4nico"),
    c("Planeamento", "Planejamento"), c("planeamento", "planejamento"),
    c("Equipa", "Equipe"), c("equipa", "equipe"), c("Controlo", "Controle"), c("controlo", "controle"),
    c("Registo", "Registro"), c("registo", "registro"), c("Sector", "Setor"), c("sector", "setor"),
    c("Sec\u00e7\u00e3o", "Se\u00e7\u00e3o"), c("sec\u00e7\u00e3o", "se\u00e7\u00e3o")
  )
  for (p in subs) x <- gsub(p[1], p[2], x, fixed = TRUE)
  x
}

pt_ortho_cands <- pt_pt_pool[convert_pt_pt_to_pt_br(pt_pt_pool$TI) != pt_pt_pool$TI, ]
if (nrow(pt_ortho_cands) < 30L) {
  pt_br_inv <- pt_br_pool
  inv_ti <- gsub("fatores", "factores", gsub("projeto", "projecto", gsub("planejamento", "planeamento",
            gsub("equipe", "equipa", gsub("controle", "controlo", gsub("registro", "registo", pt_br_inv$TI))))))
  ch <- inv_ti != pt_br_inv$TI; extra_pt <- pt_br_inv[ch, ]; extra_pt$TI <- inv_ti[ch]
  pt_ortho_cands <- rbind(pt_ortho_cands, extra_pt)
}

es_all <- rbind(es_mx_pool, es_ot_pool)
es_comp_pool <- es_all[vapply(es_all$AU, function(a) length(unlist(strsplit(trimws(unlist(strsplit(a, ";", fixed = TRUE))[1]), "\\s+"))) >= 3L, logical(1L)), ]

cross_rows <- list()
run_cross_scenario <- function(sc_name, builder_fn) {
  runs <- vector("list", 10L)
  for (k in 1:10) {
    set.seed(9000L + k * 37L)
    dat <- builder_fn(k)
    runs[[k]] <- run_5_engines(dat$df1, dat$df2, dat$n_tp, dat$n_trap)
  }
  for (eng in eng_names) {
    rec <- sapply(runs, function(x) x[[eng]]$recall)
    fpr <- sapply(runs, function(x) x[[eng]]$fpr)
    cross_rows[[length(cross_rows) + 1L]] <<- data.frame(
      scenario = sc_name, engine = eng,
      recall_mean = if (all(is.na(rec))) NA_real_ else round(mean(rec, na.rm = TRUE), 2),
      recall_sd   = if (all(is.na(rec))) NA_real_ else round(sd(rec, na.rm = TRUE), 2),
      fpr_mean    = if (all(is.na(fpr))) NA_real_ else round(mean(fpr, na.rm = TRUE), 2),
      fpr_sd      = if (all(is.na(fpr))) NA_real_ else round(sd(fpr, na.rm = TRUE), 2),
      stringsAsFactors = FALSE
    )
  }
  sub_df <- tail(do.call(rbind, cross_rows), 5)
  fmt <- function(r, f) sprintf("%s/%s", ifelse(is.na(r), "--", sprintf("%.1f%%", r)), ifelse(is.na(f), "--", sprintf("%.1f%%", f)))
  cat(sprintf("%-36s | BL: %11s | ASySD: %11s | syn: %11s | BM-m: %11s\n",
              sc_name,
              fmt(sub_df$recall_mean[1], sub_df$fpr_mean[1]),
              fmt(sub_df$recall_mean[2], sub_df$fpr_mean[2]),
              fmt(sub_df$recall_mean[3], sub_df$fpr_mean[3]),
              fmt(sub_df$recall_mean[4], sub_df$fpr_mean[4])))
}

# C1: PT-PT <-> PT-BR Orthography
run_cross_scenario("C1_PT_PT_vs_PT_BR_Orthography", function(k) {
  n_tp <- min(30L, nrow(pt_ortho_cands)); idx <- sample(nrow(pt_ortho_cands), n_tp)
  d1 <- pt_ortho_cands[idx, ]; d1$DI <- NA_character_; d1$PY <- 2022; d1$PAIR_KEY <- paste0("TP_", seq_len(n_tp))
  d2 <- d1; d2$TI <- convert_pt_pt_to_pt_br(d1$TI)
  half <- seq_len(n_tp) %% 2L == 0L; d2$TI[half] <- iconv(d2$TI[half], to = "ASCII//TRANSLIT")
  tr1 <- pt_br_pool[sample(nrow(pt_br_pool), 20L), ]; tr1$DI <- NA_character_; tr1$PY <- 2022
  tr2 <- tr1; tr2$AU <- "MAGALHAES TAVARES N"
  tr1$PAIR_KEY <- paste0("TRAP_", 1:20); tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  list(df1 = rbind(d1, tr1), df2 = rbind(d2, tr2), n_tp = n_tp, n_trap = 20L)
})

# C2: Hispanic Compound Surnames + SAN/SANTA Traps
run_cross_scenario("C2_ES_CompoundSurnames_and_SAN_Traps", function(k) {
  n_tp <- min(35L, nrow(es_comp_pool)); idx <- sample(nrow(es_comp_pool), n_tp)
  d1 <- es_comp_pool[idx, ]; d1$DI <- NA_character_; d1$PY <- 2022; d1$PAIR_KEY <- paste0("TP_", seq_len(n_tp))
  d2 <- d1; d2$TI <- iconv(d2$TI, to = "ASCII//TRANSLIT")
  d2$AU <- vapply(seq_len(n_tp), function(i) {
    fa <- trimws(unlist(strsplit(iconv(d1$AU[i], to = "ASCII//TRANSLIT"), ";", fixed = TRUE))[1])
    toks <- unlist(strsplit(fa, "\\s+")); init <- toks[length(toks)]
    if (i %% 3L == 1L) paste(toks[length(toks) - 1L], init)
    else if (i %% 3L == 2L) paste(toks[1L], init)
    else paste0(toks[1L], "-", toks[2L], ", ", init)
  }, character(1L))
  tr1 <- es_mx_pool[sample(nrow(es_mx_pool), 20L), ]; tr1$DI <- NA_character_; tr1$PY <- 2022; tr2 <- tr1
  tr1$AU[1:10] <- c("SAN MARTIN J", "SAN PEDRO L", "SANTA CRUZ R", "SANTA ANNA A", "DEL RIO M",
                    "HERNANDEZ GOMEZ P", "LOPEZ OBRADOR A", "RAMIREZ FLORES C", "MORALES SOTO E", "ORTEGA DIAZ V")
  tr2$AU[1:10] <- c("SAN ROMAN F", "SAN JUAN C", "SANTA MARIA T", "SANTA ROSA B", "DEL VALLE K",
                    "MARTINEZ RUIZ D", "CASTILLO PEREZ H", "VARGAS MENDOZA J", "AGUILAR ROJAS N", "NAVARRO VEGA S")
  tr1$AU[11:20] <- "GONZALEZ CAMACHO R"; tr2$AU[11:20] <- "VELAZQUEZ MONROY L"
  tr1$PAIR_KEY <- paste0("TRAP_", 1:20); tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  list(df1 = rbind(d1, tr1), df2 = rbind(d2, tr2), n_tp = n_tp, n_trap = 20L)
})

# C3: OAI-PMH Concatenated Bilingual Titles Without DOI
run_cross_scenario("C3_OAI_Concatenated_Bilingual_NoDOI", function(k) {
  d1 <- rbind(pt_br_pool[sample(nrow(pt_br_pool), 15L), ], es_mx_pool[sample(nrow(es_mx_pool), 15L), ])
  d1$DI <- NA_character_; d1$PY <- 2022; d1$PAIR_KEY <- paste0("TP_", 1:30)
  d2 <- d1
  delims <- ifelse(1:30 %% 2L == 0L, " / ", " = ")
  d2$TI <- paste0(d1$TI, delims, en_pool$TI[sample(nrow(en_pool), 30L)])
  tr1 <- pt_br_pool[sample(nrow(pt_br_pool), 20L), ]; tr1$DI <- NA_character_; tr1$PY <- 2022
  tr2 <- tr1; tr2$TI <- paste0(tr1$TI, " / ", en_pool$TI[sample(nrow(en_pool), 20L)]); tr2$AU <- "ZIMMERMANN K"
  tr1$PAIR_KEY <- paste0("TRAP_", 1:20); tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  list(df1 = rbind(d1, tr1), df2 = rbind(d2, tr2), n_tp = 30L, n_trap = 20L)
})

# C4: PT <-> ES Cross-Lingual Cognates With Sibling Surnames
run_cross_scenario("C4_PT_vs_ES_Cognate_Collision", function(k) {
  cognate_pt <- c(
    "Avalia\u00e7\u00e3o da produ\u00e7\u00e3o cient\u00edfica em sa\u00fade p\u00fablica na Am\u00e9rica Latina",
    "Educa\u00e7\u00e3o superior e inclus\u00e3o social na Am\u00e9rica Latina contempor\u00e2nea",
    "An\u00e1lise bibliom\u00e9trica da comunica\u00e7\u00e3o cient\u00edfica em peri\u00f3dicos abertos",
    "Determinantes sociais da sa\u00fade mental em estudantes universit\u00e1rios",
    "Gest\u00e3o do conhecimento e inova\u00e7\u00e3o tecnol\u00f3gica em universidades p\u00fablicas"
  )
  cognate_es <- c(
    "Evaluaci\u00f3n de la producci\u00f3n cient\u00edfica en salud p\u00fablica en Am\u00e9rica Latina",
    "Educaci\u00f3n superior e inclusi\u00f3n social en Am\u00e9rica Latina contempor\u00e1nea",
    "An\u00e1lisis bibliom\u00e9trico de la comunicaci\u00f3n cient\u00edfica en peri\u00f3dicos abiertos",
    "Determinantes sociales de la salud mental en estudiantes universitarios",
    "Gesti\u00f3n del conocimiento e innovaci\u00f3n tecnol\u00f3gica en universidades p\u00fablicas"
  )
  sel <- sample(1:5, 20, replace = TRUE)
  tr1 <- pt_br_pool[1:20, ]; tr1$TI <- paste(cognate_pt[sel], "estudo", 1:20)
  tr1$AU <- rep(c("SILVA M", "RODRIGUES C", "GOMES F", "SANTOS R", "PEREIRA L"), 4)
  tr1$SO <- "Cadernos de Saude Publica"; tr1$DI <- NA_character_; tr1$PY <- 2023; tr1$PAIR_KEY <- paste0("TRAP_", 1:20)

  tr2 <- es_mx_pool[1:20, ]; tr2$TI <- paste(cognate_es[sel], "estudio", 1:20)
  tr2$AU <- rep(c("SILVA J", "RODRIGUEZ P", "GOMEZ A", "SANTOS D", "PEREYRA G"), 4)
  tr2$SO <- "Salud Publica de Mexico"; tr2$DI <- NA_character_; tr2$PY <- 2023; tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  list(df1 = tr1, df2 = tr2, n_tp = 0L, n_trap = 20L)
})

# C5: Spanish Multi-Part Series With Subtitles
run_cross_scenario("C5_Spanish_Series_With_Subtitle", function(k) {
  tr1 <- es_mx_pool[sample(nrow(es_mx_pool), 20L), ]; tr1$DI <- NA_character_; tr1$PY <- 2022; tr2 <- tr1
  m1 <- rep(c(", Volumen I: analisis regional", ", Secci\u00f3n 1: marco teorico", ", Tomo I: epoca colonial", ", Entrega 1: resultados"), 5)
  m2 <- rep(c(", Volumen II: analisis regional", ", Secci\u00f3n 2: marco teorico", ", Tomo II: epoca colonial", ", Entrega 2: resultados"), 5)
  tr1$TI <- paste0(tr1$TI, m1); tr2$TI <- paste0(tr2$TI, m2)
  tr1$PAIR_KEY <- paste0("TRAP_", 1:20); tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  list(df1 = tr1, df2 = tr2, n_tp = 0L, n_trap = 20L)
})

# C6a: Translated PT/ES <-> EN With Shared DOI
run_cross_scenario("C6a_Translated_With_Shared_DOI", function(k) {
  d1 <- pt_br_pool[sample(nrow(pt_br_pool), 30L), ]
  d1$DI <- paste0("10.1590/biling.2023.", sprintf("%03d", 1:30)); d1$PY <- 2023; d1$PAIR_KEY <- paste0("TP_", 1:30)
  d2 <- d1; d2$TI <- en_pool$TI[sample(nrow(en_pool), 30L)]
  list(df1 = d1, df2 = d2, n_tp = 30L, n_trap = 0L)
})

# C6b: Translated PT/ES <-> EN Without DOI With Journal Locator (SO + VL + BP + AU)
run_cross_scenario("C6b_Translated_NoDOI_With_SO_VL_BP", function(k) {
  d1 <- pt_br_pool[sample(nrow(pt_br_pool), 30L), ]
  d1$DI <- NA_character_; d1$PY <- 2023; d1$SO <- "Cadernos de Saude Publica"
  d1$VL <- as.character(35 + (1:30 %% 5)); d1$BP <- as.character(10 + 1:30); d1$PAIR_KEY <- paste0("TP_", 1:30)
  d2 <- d1; d2$TI <- en_pool$TI[sample(nrow(en_pool), 30L)]; d2$SO <- "Cadernos de Sa\u00fade P\u00fablica"
  d2$VL <- paste0(d1$VL, ".0"); d2$BP <- paste0(d1$BP, "-", as.integer(d1$BP) + 14L)

  tr1 <- d1[1:20, ]; tr1$PAIR_KEY <- paste0("TRAP_", 1:20)
  tr2 <- d2[1:20, ]; tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  tr2$BP[1:10] <- as.character(500 + 1:10) # Different starting page
  tr2$AU[11:20] <- "KOWALSKI Z"            # Disjoint author
  list(df1 = rbind(d1, tr1), df2 = rbind(d2, tr2), n_tp = 30L, n_trap = 20L)
})

# C7: Real DOI Separator Variants (_ / - / .) vs Digit-Boundary Shift Traps
doi_cands <- corpus[!is.na(corpus$DI) & nzchar(corpus$DI) & grepl("[-._]", sub("^[^/]+/", "", corpus$DI)), ]
run_cross_scenario("C7_DOI_Separator_Variants_vs_Shifts", function(k) {
  d1 <- doi_cands[sample(nrow(doi_cands), 30L), ]; d1$PY <- 2022; d1$PAIR_KEY <- paste0("TP_", 1:30)
  d2 <- d1
  d2$DI <- vapply(d2$DI, function(d) {
    parts <- strsplit(d, "/", fixed = TRUE)[[1]]
    suf <- paste(parts[-1], collapse = "/")
    suf2 <- if (grepl("-", suf, fixed = TRUE)) sub("-", "_", suf, fixed = TRUE)
            else if (grepl(".", suf, fixed = TRUE)) sub(".", "-", suf, fixed = TRUE)
            else sub("_", "-", suf, fixed = TRUE)
    paste0(parts[1], "/", suf2)
  }, character(1L))

  tr1 <- en_pool[sample(nrow(en_pool), 20L), ]; tr1$PY <- 2022
  tr1$DI <- sprintf("10.1103/physrevc.%d.%d0", 1:20, 100 + 1:20)
  tr2 <- tr1
  tr2$DI <- sprintf("10.1103/physrevc.%d%d.%d0", 1:20, (100 + 1:20) %/% 100, (100 + 1:20) %% 100)
  tr1$PAIR_KEY <- paste0("TRAP_", 1:20); tr2$PAIR_KEY <- paste0("TRAP_", 1:20)
  list(df1 = rbind(d1, tr1), df2 = rbind(d2, tr2), n_tp = 30L, n_trap = 20L)
})

cross_df <- do.call(rbind, cross_rows)

write.csv(intra_df, "results/04_intra_language_summary.csv", row.names = FALSE)
write.csv(cross_df, "results/04_cross_lingual_summary.csv", row.names = FALSE)
write(jsonlite::toJSON(list(
  morphology_audit = morph_profile,
  oasisbr_bilingual_audit = oasis_audit,
  intra_language = intra_df,
  cross_lingual = cross_df
), pretty = TRUE, auto_unbox = TRUE), file = "results/04_multilingual_cohorts_5engines.json")
cat("Saved results/04_intra_language_summary.csv, 04_cross_lingual_summary.csv & .json\n")
