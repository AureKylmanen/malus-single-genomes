#!/usr/bin/env Rscript
# shift_detection.R - where on the tree does piN/piS shift? Let the data place the shift(s)
# instead of defining "core vs outside" in advance.
#
# Used for: Supplementary Table (shifts).
#
# Three methods, on log10(piN/piS) per species:
#   1. Exhaustive BM shift scan (always): y = mu + sum delta_k * [tip below shifted branch k], BM residuals
#      (+ known measurement error from the gene-bootstrap CI, --me TRUE). Every branch tried for K = 1,
#      every pair for K = 2. Ranked by BIC; BIC weights over single-shift placements. Answers:
#      is the core stem the best single placement, and by how much? Because the best of ~29 placements
#      beats "no shift" by chance, a parametric bootstrap under no shift (--nsim, default 500) gives
#      p_null_best (best placement, any branch) and p_null_core (core stem, pre-specified).
#   2. PhylogeneticEM (CRAN; BM and scOU, K = 0..--kmax_em, model selection built in) on a chronos-ultrametric
#      tree, y standardised (raw log10 piN/piS range is too small for its lasso initialisation).
#   3. l1ou (GitHub khabbazian/l1ou, optional; pBIC + 100 bootstrap detection rates). Needs igraph < 2.1 or the
#      one-line patch graph.edgelist -> graph_from_edgelist in l1ou/R/*.R.
# Each method is run for every tree x gene set:
#   trees: ML (tree/concat.treefile) and fusca forced into the core (tree/robust/con_fusca_in_core.treefile, an IQ-TREE run constrained to that topology; skipped if missing)
#   sets:  selection/v2/sets/pinpis_<set>.tsv (09 format: species, piS, piN_piS, ci_low, ci_high)
#   --exclude Malus_fusca[,...]  drop species (sensitivity runs; use a separate --outdir)
#   extra: --extra label=path[,label=path] for other tables in the same format (e.g. species means over individuals)
# Species = species_table.tsv include == yes (the 16 diploid species), Pyrus used for rooting then dropped.
#
# Usage (from the working directory; R with ape; PhylogeneticEM / l1ou optional):
#   nohup Rscript scripts/05_lineage/shift_detection.R --ncores=8 > selection/v2/shifts/run.log 2>&1 &
#   Rscript scripts/05_lineage/shift_detection.R --no_em=TRUE --no_l1ou=TRUE   # scan only, seconds
# Outputs in selection/v2/shifts/:
#   scan_<tree>_<set>.tsv   every single-shift placement (tips, fold change, BIC, dBIC, BIC weight)
#   null_<tree>_<set>.tsv   null-simulation dBIC values behind p_null_best / p_null_core
#   scan_<tree>_<set>.pdf   tree, branch colour/width = BIC weight of a single shift there; tip labels with piN/piS
#   em_<BM|scOU>_<tree>_<set>.pdf  PhylogeneticEM selected solution
#   shift_summary.tsv       one row per tree x set (all three methods)

suppressPackageStartupMessages(library(ape))

# ------------------------------------------------------------------ options
opt <- list(base = ".", outdir = "selection/v2/shifts", table = "species_table.tsv",
            trees = "ML=tree/concat.treefile,fusca_in_core=tree/robust/con_fusca_in_core.treefile",
            setdir = "selection/v2/sets", sets = "all,og_shared,og_shared_len,busco_shared", extra = "",
            outgroup = "Pyrus_betulifolia", core = "Malus_domestica,Malus_baccata",
            exclude = "", me = "TRUE", nsim = "500", seed = "1", kmax_em = "4", ncores = "8", l1ou_boot = "100", no_em = "FALSE", no_l1ou = "FALSE")
for (a in commandArgs(trailingOnly = TRUE)) {
  kv <- sub("^--", "", a)
  k <- sub("=.*$", "", kv)
  if (!k %in% names(opt)) stop("unknown option --", k, "; known: ", paste(names(opt), collapse = ", "))
  opt[[k]] <- if (grepl("=", kv)) sub("^[^=]*=", "", kv) else "TRUE"
}
flag <- function(x) toupper(x) %in% c("TRUE", "T", "1", "YES")
b <- normalizePath(opt$base)
od <- file.path(b, opt$outdir)
dir.create(od, recursive = TRUE, showWarnings = FALSE)
ncores <- as.integer(opt$ncores)

pairs_kv <- function(s) {
  if (!nzchar(s)) return(character(0))
  p <- strsplit(strsplit(s, ",")[[1]], "=")
  setNames(vapply(p, `[`, "", 2), vapply(p, `[`, "", 1))
}
trees <- pairs_kv(opt$trees)
datasets <- setNames(file.path(opt$setdir, paste0("pinpis_", strsplit(opt$sets, ",")[[1]], ".tsv")),
                     strsplit(opt$sets, ",")[[1]])
datasets <- c(datasets, pairs_kv(opt$extra))

tab <- read.delim(file.path(b, opt$table), stringsAsFactors = FALSE)
incl <- tab$species[tolower(trimws(tab$include)) == "yes"]
incl <- incl[!grepl("^Pyrus", incl)]
if (nzchar(opt$exclude)) incl <- setdiff(incl, strsplit(opt$exclude, ",")[[1]])

# ------------------------------------------------------------------ helpers
prep_tree <- function(path, keep) {
  tr <- read.tree(path)
  og <- intersect(strsplit(opt$outgroup, ",")[[1]], tr$tip.label)
  if (!length(og)) og <- grep("^Pyrus", tr$tip.label, value = TRUE)
  if (!length(og)) stop(path, ": no outgroup tip (--outgroup) found")
  miss <- setdiff(keep, tr$tip.label)
  if (length(miss)) stop(path, " lacks: ", paste(miss, collapse = ", "))
  tr <- root(tr, outgroup = og, resolve.root = TRUE)
  tr <- drop.tip(tr, setdiff(tr$tip.label, keep))
  tr$node.label <- NULL
  tr$edge.length[is.na(tr$edge.length) | tr$edge.length <= 0] <- 1e-6
  tr
}

edge_tips <- function(tr) {
  n <- Ntip(tr)
  kids <- split(tr$edge[, 2], tr$edge[, 1])
  get <- function(nd) if (nd <= n) nd else unlist(lapply(kids[[as.character(nd)]], get))
  lapply(tr$edge[, 2], function(nd) sort(tr$tip.label[get(nd)]))
}

core_tips <- function(tr) {
  cs <- intersect(strsplit(opt$core, ",")[[1]], tr$tip.label)
  sort(extract.clade(tr, getMRCA(tr, cs))$tip.label)
}

short <- function(x) sub("^Malus_", "", x)
lab_set <- function(s, all) {
  if (length(s) <= length(all) / 2 || length(s) < 4) return(paste(short(s), collapse = ","))
  paste0("all but ", paste(short(setdiff(all, s)), collapse = ","))
}

# GLS with V = s2 * C + diag(me2); ML over s2
fit <- function(y, X, C, me2) {
  n <- length(y)
  ll_at <- function(ls2) {
    V <- exp(ls2) * C + diag(me2, n)
    Vi <- chol2inv(chol(V))
    beta <- solve(t(X) %*% Vi %*% X, t(X) %*% Vi %*% y)
    r <- y - X %*% beta
    ll <- -0.5 * (n * log(2 * pi) + as.numeric(determinant(V)$modulus) + as.numeric(t(r) %*% Vi %*% r))
    list(ll = ll, beta = as.numeric(beta), s2 = exp(ls2))
  }
  o <- optimize(function(l) -ll_at(l)$ll, c(-30, 5))
  r <- ll_at(o$minimum)
  k <- ncol(X) + 1
  r$k <- k
  r$BIC <- -2 * r$ll + k * log(n)
  r$AICc <- -2 * r$ll + 2 * k + 2 * k * (k + 1) / max(n - k - 1, 1)
  r
}

# ------------------------------------------------------------------ 1. exhaustive scan
scan_shifts <- function(tr, y, me2, tag) {
  tips <- tr$tip.label
  y <- y[tips]
  me2 <- me2[tips]
  C <- vcv(tr)[tips, tips]
  C <- C / max(C)
  sets <- edge_tips(tr)
  # one candidate per distinct design column; the two root branches are equivalent given the intercept
  keys <- character(0)
  cand <- integer(0)
  for (e in seq_along(sets)) {
    s <- sets[[e]]
    k <- paste(s, collapse = "|")
    kc <- paste(sort(setdiff(tips, s)), collapse = "|")
    if (length(s) == length(tips) || k %in% keys || kc %in% keys) next
    keys <- c(keys, k)
    cand <- c(cand, e)
  }
  ind <- function(e) as.numeric(tips %in% sets[[e]])
  one <- matrix(1, length(y), 1)
  m0 <- fit(y, one, C, me2)
  core <- core_tips(tr)
  is_core <- function(e) setequal(sets[[e]], core) || setequal(sets[[e]], setdiff(tips, core))

  single <- do.call(rbind, lapply(cand, function(e) {
    m <- fit(y, cbind(one, ind(e)), C, me2)
    data.frame(edge = e, tips = lab_set(sets[[e]], tips), n_tips = length(sets[[e]]),
               delta_log10 = m$beta[2], fold = 10^m$beta[2], logLik = m$ll, BIC = m$BIC, AICc = m$AICc,
               core_stem = is_core(e), stringsAsFactors = FALSE)
  }))
  single <- single[order(single$BIC), ]
  single$dBIC_best <- single$BIC - min(single$BIC)
  single$dBIC_vs_K0 <- single$BIC - m0$BIC
  w <- exp(-0.5 * single$dBIC_best)
  single$wBIC <- w / sum(w)

  pr <- combn(cand, 2)
  double <- do.call(rbind, lapply(seq_len(ncol(pr)), function(i) {
    X <- cbind(one, ind(pr[1, i]), ind(pr[2, i]))
    if (qr(X)$rank < 3) return(NULL)
    m <- fit(y, X, C, me2)
    data.frame(e1 = pr[1, i], e2 = pr[2, i], BIC = m$BIC, AICc = m$AICc,
               has_core = is_core(pr[1, i]) || is_core(pr[2, i]), stringsAsFactors = FALSE)
  }))
  double <- double[order(double$BIC), ]

  # parametric bootstrap under no shift: how often does the best of all placements gain this much by chance?
  # p_best: any placement; p_core: the core stem specifically (one pre-specified branch, also simulated)
  nsim <- as.integer(opt$nsim)
  p_best <- p_core <- NA
  if (nsim > 0) {
    V0 <- m0$s2 * C + diag(me2, length(y))
    L <- t(chol(V0))
    ce0 <- cand[vapply(cand, is_core, TRUE)]
    gains <- t(vapply(seq_len(nsim), function(i) {
      ys <- as.numeric(m0$beta[1] + L %*% rnorm(length(y)))
      b0 <- fit(ys, one, C, me2)$BIC
      bics <- vapply(cand, function(e) fit(ys, cbind(one, ind(e)), C, me2)$BIC, 0)
      c(min(bics) - b0, if (length(ce0)) bics[cand == ce0[1]] - b0 else NA)
    }, c(0, 0)))
    obs_best <- min(single$dBIC_vs_K0)
    p_best <- (1 + sum(gains[, 1] <= obs_best)) / (nsim + 1)
    if (length(ce0)) p_core <- (1 + sum(gains[, 2] <= single$dBIC_vs_K0[single$core_stem])) / (nsim + 1)
    write.table(data.frame(sim = seq_len(nsim), best_dBIC = gains[, 1], core_dBIC = gains[, 2]),
                file.path(od, paste0("null_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }

  write.table(single, file.path(od, paste0("scan_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  # plot: branch colour / width by single-shift BIC weight
  we <- numeric(nrow(tr$edge))
  we[single$edge] <- single$wBIC
  pal <- colorRampPalette(c("grey75", "#D9822B"))(101)
  tl <- tr
  tl$tip.label <- sprintf("%s  %.3f", short(tips), 10^y)
  pdf(file.path(od, paste0("scan_", tag, ".pdf")), width = 7, height = 0.32 * length(tips) + 2)
  plot(tl, edge.color = pal[round(we * 100) + 1], edge.width = 1 + 5 * we, cex = 0.75, label.offset = 0.0005)
  ce <- which(vapply(seq_along(sets), is_core, TRUE))
  if (length(ce)) edgelabels("core", ce[1], frame = "none", adj = c(0.5, -0.6), cex = 0.7)
  title(main = paste0(tag, ": BIC weight of a single shift on each branch"), cex.main = 0.85,
        sub = sprintf("best single: %s (x%.3f, dBIC vs no shift %.1f)", single$tips[1], single$fold[1],
                      single$dBIC_vs_K0[1]), cex.sub = 0.75)
  dev.off()

  best2 <- double[1, ]
  list(single = single, m0 = m0, best2 = best2, p_best = p_best, p_core = p_core,
       best2_tips = paste(lab_set(sets[[best2$e1]], tips), lab_set(sets[[best2$e2]], tips), sep = " + "),
       sets = sets, core = core)
}

# ------------------------------------------------------------------ 2. PhylogeneticEM
ultra <- function(tr) {
  tu <- suppressWarnings(suppressMessages(chronos(tr, lambda = 1, quiet = TRUE)))
  class(tu) <- "phylo"
  tu$edge.length <- tu$edge.length / max(node.depth.edgelength(tu))
  tu
}

run_em <- function(tu, y, tag) {
  if (flag(opt$no_em) || !requireNamespace("PhylogeneticEM", quietly = TRUE)) return(NULL)
  # y is standardised first: log10 piN/piS spans only ~0.05 units, which makes the lasso initialisation
  # fail and EM stall at K = 0. Shift sizes are back-transformed. Run under BM (same model as the scan)
  # and scOU (stationary OU, PhylogeneticEM default).
  yc <- y[tu$tip.label]
  mu <- mean(yc)
  sdv <- sd(yc)
  Y <- matrix((yc - mu) / sdv, nrow = 1, dimnames = list("log10_piNpiS_std", tu$tip.label))
  sets <- edge_tips(tu)
  ct <- core_tips(tu)
  out <- list()
  for (proc in c("BM", "scOU")) {
    r <- tryCatch({
      res <- suppressWarnings(if (proc == "BM") {
        PhylogeneticEM::PhyloEM(phylo = tu, Y_data = Y, process = "BM", random.root = FALSE,
                                K_max = as.integer(opt$kmax_em), progress.bar = FALSE)
      } else {
        PhylogeneticEM::PhyloEM(phylo = tu, Y_data = Y, process = "scOU", random.root = TRUE,
                                stationary.root = TRUE, alpha = PhylogeneticEM::find_grid_alpha(tu, nbr_alpha = 10),
                                K_max = as.integer(opt$kmax_em), parallel_alpha = ncores > 1, Ncores = ncores,
                                progress.bar = FALSE)
      })
      pdf(file.path(od, paste0("em_", proc, "_", tag, ".pdf")), width = 7, height = 6)
      plot(res)
      dev.off()
      pp <- PhylogeneticEM::params_process(res)
      e <- pp$shifts$edges
      list(K = length(e),
           shifts = if (length(e)) paste(sprintf("%s (x%.3f)", vapply(e, function(i) lab_set(sets[[i]], tu$tip.label), ""),
                                                 10^(pp$shifts$values * sdv)), collapse = " + ") else "none",
           core = length(e) > 0 && any(vapply(e, function(i) setequal(sets[[i]], ct) ||
                                                setequal(sets[[i]], setdiff(tu$tip.label, ct)), TRUE)))
    }, error = function(err) { message("  PhylogeneticEM ", proc, " failed: ", conditionMessage(err)); NULL })
    out[[proc]] <- r
  }
  out
}

# ------------------------------------------------------------------ 3. l1ou
run_l1ou <- function(tu, y) {
  if (flag(opt$no_l1ou) || !requireNamespace("l1ou", quietly = TRUE)) return(NULL)
  tryCatch({
    tp <- reorder(tu, "postorder")
    ad <- l1ou::adjust_data(tp, y[tp$tip.label])
    em <- l1ou::estimate_shift_configuration(ad$tree, ad$Y, criterion = "pBIC")
    sets <- edge_tips(ad$tree)
    e <- em$shift.configuration
    boot <- tryCatch(l1ou::l1ou_bootstrap_support(em, nItrs = as.integer(opt$l1ou_boot), multicore = ncores > 1,
                                                  nCores = ncores)$detection.rate, error = function(err) NULL)
    ce <- which(vapply(sets, function(s) setequal(s, core_tips(ad$tree)), TRUE))
    list(K = length(e),
         shifts = if (length(e)) paste(vapply(e, function(i) lab_set(sets[[i]], ad$tree$tip.label), ""), collapse = " + ") else "none",
         core_boot = if (!is.null(boot) && length(ce)) boot[ce[1]] else NA)
  }, error = function(err) { message("  l1ou failed: ", conditionMessage(err)); NULL })
}

# ------------------------------------------------------------------ main
cat("species (include = yes):", length(incl), "\n")
cat("PhylogeneticEM:", if (flag(opt$no_em)) "off" else requireNamespace("PhylogeneticEM", quietly = TRUE),
    "| l1ou:", if (flag(opt$no_l1ou)) "off" else requireNamespace("l1ou", quietly = TRUE), "\n")
set.seed(as.integer(opt$seed))
summ <- list()
for (tn in names(trees)) for (dn in names(datasets)) {
  dp <- file.path(b, datasets[[dn]])
  tp <- file.path(b, trees[[tn]])
  if (!file.exists(dp)) { message("skip (missing data): ", dp); next }
  if (!file.exists(tp)) { message("skip (missing tree): ", tp); next }
  d <- read.delim(dp, stringsAsFactors = FALSE)
  d <- d[d$species %in% incl, ]
  y <- setNames(log10(d$piN_piS), d$species)
  me2 <- if (flag(opt$me) && all(c("ci_low", "ci_high") %in% names(d))) {
    setNames(((log10(d$ci_high) - log10(d$ci_low)) / (2 * qnorm(0.975)))^2, d$species)
  } else setNames(rep(0, nrow(d)), d$species)
  tr <- prep_tree(tp, d$species)
  tag <- paste(tn, dn, sep = "_")
  cat(sprintf("\n=== tree %s | gene set %s | n = %d\n", tn, dn, Ntip(tr)))

  sc <- scan_shifts(tr, y, me2, tag)
  s <- sc$single
  rk <- which(s$core_stem)
  cat(sprintf("  no shift BIC %.2f\n", sc$m0$BIC))
  cat("  top single-shift placements (BIC weight):\n")
  for (i in seq_len(min(5, nrow(s))))
    cat(sprintf("    %d. %-40s x%.3f  dBIC vs none %+6.2f  w %.2f%s\n", i, s$tips[i], s$fold[i], s$dBIC_vs_K0[i],
                s$wBIC[i], if (s$core_stem[i]) "  <- core stem" else ""))
  if (length(rk)) cat(sprintf("  core stem: rank %d of %d, BIC weight %.2f\n", rk, nrow(s), s$wBIC[rk]))
  else cat("  core stem: not a branch in this tree\n")
  cat(sprintf("  null simulations (no shift, n = %s): P(best placement gains this much) = %.3g; P(core stem gains this much) = %.3g\n",
              opt$nsim, sc$p_best, sc$p_core))
  cat(sprintf("  best two-shift model: %s (BIC %.2f, vs best single %+.2f)\n", sc$best2_tips, sc$best2$BIC,
              sc$best2$BIC - min(s$BIC)))

  tu <- ultra(tr)
  em <- run_em(tu, y, tag)
  for (pn in names(em)) if (!is.null(em[[pn]]))
    cat(sprintf("  PhylogeneticEM %s: K = %d; %s%s\n", pn, em[[pn]]$K, em[[pn]]$shifts, if (em[[pn]]$core) "  (core stem)" else ""))
  l1 <- run_l1ou(tu, y)
  if (!is.null(l1)) cat(sprintf("  l1ou (pBIC): K = %d; %s; core-stem bootstrap detection %.2f\n", l1$K, l1$shifts, l1$core_boot))

  bestK <- c(K0 = sc$m0$BIC, K1 = min(s$BIC), K2 = sc$best2$BIC)
  summ[[tag]] <- data.frame(
    tree = tn, gene_set = dn, n = Ntip(tr), core_tips = paste(short(sc$core), collapse = ","),
    best_K_BIC = sub("K", "", names(which.min(bestK))),
    best_single = s$tips[1], best_single_fold = round(s$fold[1], 4), best_single_dBIC_vs_K0 = round(s$dBIC_vs_K0[1], 2),
    core_rank = if (length(rk)) rk else NA, n_placements = nrow(s),
    core_wBIC = if (length(rk)) round(s$wBIC[rk], 3) else NA,
    core_dBIC_vs_K0 = if (length(rk)) round(s$dBIC_vs_K0[rk], 2) else NA,
    p_null_best = signif(sc$p_best, 3), p_null_core = signif(sc$p_core, 3),
    best_double = sc$best2_tips, best_double_dBIC_vs_single = round(sc$best2$BIC - min(s$BIC), 2),
    em_BM_K = if (is.null(em$BM)) NA else em$BM$K, em_BM_shifts = if (is.null(em$BM)) NA else em$BM$shifts,
    em_OU_K = if (is.null(em$scOU)) NA else em$scOU$K, em_OU_shifts = if (is.null(em$scOU)) NA else em$scOU$shifts,
    l1ou_K = if (is.null(l1)) NA else l1$K, l1ou_shifts = if (is.null(l1)) NA else l1$shifts,
    l1ou_core_boot = if (is.null(l1)) NA else l1$core_boot, stringsAsFactors = FALSE)
}
summ <- do.call(rbind, summ)
write.table(summ, file.path(od, "shift_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n-> ", file.path(od, "shift_summary.tsv"), "\n-> ", od, "/scan_*.tsv/.pdf, em_*.pdf\n", sep = "")
