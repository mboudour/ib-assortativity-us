# Interior-boundary (I-B) assortativity profiles for stacked school networks.
# Base R only. Works directly on two in-memory data frames:
#   nodes: one row per student, with columns personid, schoolid, and the
#          partition / attribute columns (e.g. race, sex, grade)
#   edges: one row per nomination, with columns sender, target, schoolid,
#          and optionally a weight column (e.g. value)
#
# For each school:
#   * partition P = race (missing codes dropped with their ties); a student
#     is BOUNDARY if he or she has at least one incident nomination (sent or
#     received) to/from a student of another race, otherwise INTERIOR;
#   * for each attribute A (sex, grade): Newman's categorical assortativity on
#     all ties and on each tie type II, IB, BI, BB, with node-permutation
#     p-values; heterogeneity across types (Q and pairwise contrasts) under
#     tie-type-label permutation, Holm-adjusted; ARI and NMI between race and A.
# Across schools: Spearman correlations of Q and of r_BB - r_II with ARI and
# NMI (permutation p-values), and a sign test of r_BB - r_II.
#
# Usage:
#   source("ib_profiles_stacked.R")
#   res <- ib_profiles_stacked(nodes, edges)                    # unweighted
#   resw <- ib_profiles_stacked(nodes, edges, weight = "value") # weighted by value
#   ib_write(res, "ib_out_unweighted"); ib_write(resw, "ib_out_weighted")
# Compositional control for the heterogeneity test (option strata):
#   "none"         tie-type labels permuted over all ties (default)
#   "degree"       labels permuted only among ties whose sender and receiver
#                  fall in the same total-degree classes (nbins quantile classes
#                  per school), so the degree composition of every tie type is
#                  held fixed under the null
#   "degree_grade" as "degree", and also within classes of the grade gap
#                  between sender and receiver (0, 1, 2+, missing)
#   e.g. ress <- ib_profiles_stacked(nodes, edges, strata = "degree_grade")
# Robustness options:
#   ties = "mutual"        keep only reciprocated nominations
#   exclude_capped = TRUE  drop students whose total nominations (cap_col)
#                          reach the nomination limit (cap), with their ties
# Only aggregate statistics are written.

ib_profiles_stacked <- function(nodes, edges,
                                partition = "race", attrs = c("sex", "grade"),
                                id = "personid", school = "schoolid",
                                source = "sender", target = "target",
                                weight = NULL, missing = c(0, NA),
                                directed = TRUE, min_nodes = 20,
                                strata = c("none", "degree", "degree_grade"),
                                nbins = 4, grade_col = "grade",
                                ties = c("all", "mutual"),
                                exclude_capped = FALSE, cap_col = "totalnoms", cap = 10,
                                nperm = 2000, seed = 20261207, verbose = TRUE) {
  strata <- match.arg(strata)
  ties <- match.arg(ties)
  set.seed(seed)

  r_cat <- function(x, y, K, w = NULL) {
    if (length(x) == 0) return(NA_real_)
    idx <- (x - 1L) * K + y
    if (is.null(w)) {
      cnt <- tabulate(idx, K * K); tot <- length(x)
    } else {
      cnt <- numeric(K * K); rs <- rowsum(w, idx)
      cnt[as.integer(rownames(rs))] <- rs[, 1]; tot <- sum(w)
    }
    if (tot <= 0) return(NA_real_)
    e <- matrix(cnt, K, K, byrow = TRUE) / tot
    s <- sum(rowSums(e) * colSums(e))
    if (s >= 1) return(NA_real_)
    (sum(diag(e)) - s) / (1 - s)
  }
  ari <- function(a, b) {
    tab <- table(a, b); n <- sum(tab); ch2 <- function(x) x * (x - 1) / 2
    sij <- sum(ch2(tab)); sa <- sum(ch2(rowSums(tab))); sb <- sum(ch2(colSums(tab)))
    ex <- sa * sb / ch2(n); mx <- (sa + sb) / 2
    if (mx == ex) NA_real_ else (sij - ex) / (mx - ex)
  }
  nmi <- function(a, b) {
    p <- table(a, b) / length(a); pa <- rowSums(p); pb <- colSums(p)
    pp <- outer(pa, pb); nz <- p > 0
    mi <- sum(p[nz] * log(p[nz] / pp[nz]))
    ha <- -sum(pa[pa > 0] * log(pa[pa > 0])); hb <- -sum(pb[pb > 0] * log(pb[pb > 0]))
    den <- (ha + hb) / 2
    if (den > 0) mi / den else NA_real_
  }
  two_sided <- function(nl, o) {
    if (is.na(o)) return(NA_real_)
    mu <- mean(nl, na.rm = TRUE)
    (1 + sum(abs(nl - mu) >= abs(o - mu), na.rm = TRUE)) / (length(nl) + 1)
  }
  clean <- function(v) { v[v %in% missing] <- NA; v }

  prof_rows <- list(); het_rows <- list(); agr_rows <- list()
  schools <- sort(unique(nodes[[school]]))

  for (sc in schools) {
    nd <- nodes[nodes[[school]] == sc, , drop = FALSE]
    el <- edges[edges[[school]] == sc, , drop = FALSE]
    if (exclude_capped) {
      capv <- suppressWarnings(as.numeric(nd[[cap_col]]))
      nd <- nd[is.na(capv) | capv < cap, , drop = FALSE]
    }
    part <- clean(nd[[partition]])
    nd <- nd[!is.na(part), , drop = FALSE]; part <- part[!is.na(part)]
    n <- nrow(nd)
    if (n < min_nodes) { if (verbose) message("skip ", sc, " (n=", n, ")"); next }
    ids <- as.character(nd[[id]])
    s <- match(as.character(el[[source]]), ids)
    t <- match(as.character(el[[target]]), ids)
    w0 <- if (is.null(weight)) NULL else as.numeric(el[[weight]])
    keep <- !is.na(s) & !is.na(t) & s != t
    if (!is.null(w0)) keep <- keep & !is.na(w0) & w0 > 0
    s <- s[keep]; t <- t[keep]; if (!is.null(w0)) w0 <- w0[keep]
    if (ties == "mutual" && length(s) > 0) {
      key_st <- paste(s, t); key_ts <- paste(t, s)
      mk <- key_st %in% key_ts
      s <- s[mk]; t <- t[mk]; if (!is.null(w0)) w0 <- w0[mk]
    }
    if (length(s) == 0) next

    cross <- part[s] != part[t]
    bnd <- logical(n); bnd[c(s[cross], t[cross])] <- TRUE
    deg <- tabulate(c(s, t), n)
    br <- unique(quantile(deg, probs = seq(0, 1, length.out = nbins + 1), names = FALSE))
    dclass <- if (length(br) > 1) findInterval(deg, br[-c(1, length(br))]) else rep(0L, n)
    gnum <- suppressWarnings(as.numeric(clean(nd[[grade_col]])))
    ts <- ifelse(bnd[s], "B", "I"); tt <- ifelse(bnd[t], "B", "I")
    if (directed) {
      lab <- paste0(ts, tt); types <- c("II", "IB", "BI", "BB")
    } else {
      lab <- ifelse(ts == tt, paste0(ts, tt), "IB"); types <- c("II", "IB", "BB")
    }
    prs <- combn(types, 2)

    for (attr in attrs) {
      f <- factor(clean(nd[[attr]]))
      codes <- as.integer(f); K <- nlevels(f)
      if (K < 2) next
      ok <- !is.na(codes[s]) & !is.na(codes[t])
      S <- s[ok]; Tt <- t[ok]; L <- lab[ok]
      W <- if (is.null(w0)) NULL else w0[ok]
      key <- if (strata == "none") rep("all", length(S)) else paste(dclass[S], dclass[Tt])
      if (strata == "degree_grade") {
        gap <- pmin(abs(gnum[S] - gnum[Tt]), 2); gap[is.na(gap)] <- 9
        key <- paste(key, gap)
      }
      sidx <- Filter(function(ix) length(ix) > 1, split(seq_along(S), key))
      perm_labels <- function() {
        out <- L
        for (ix in sidx) out[ix] <- L[ix][sample.int(length(ix))]
        out
      }

      m <- !is.na(codes)
      agr_rows[[length(agr_rows) + 1]] <- data.frame(
        school = sc, attribute = attr, n_nodes = n, n_boundary = sum(bnd),
        n_ties = length(S), ari = ari(part[m], codes[m]), nmi = nmi(part[m], codes[m]))

      rr <- function(mm, cc) {
        Sx <- S[mm]; Tx <- Tt[mm]; Wx <- if (is.null(W)) NULL else W[mm]
        if (directed) r_cat(cc[Sx], cc[Tx], K, Wx)
        else r_cat(c(cc[Sx], cc[Tx]), c(cc[Tx], cc[Sx]), K,
                   if (is.null(Wx)) NULL else c(Wx, Wx))
      }
      profile <- function(cc, labels) {
        out <- c(all = rr(rep(TRUE, length(S)), cc))
        for (Ty in types) out[Ty] <- rr(labels == Ty, cc)
        out
      }
      obs <- profile(codes, L)

      vidx <- which(!is.na(codes))
      null <- matrix(NA_real_, nperm, length(obs), dimnames = list(NULL, names(obs)))
      for (p in seq_len(nperm)) {
        cc <- codes; cc[vidx] <- codes[vidx][sample.int(length(vidx))]
        null[p, ] <- profile(cc, L)
      }
      for (k in names(obs)) {
        prof_rows[[length(prof_rows) + 1]] <- data.frame(
          school = sc, attribute = attr, type = k,
          ties = if (k == "all") length(S) else sum(L == k),
          r = unname(obs[k]), null_mean = mean(null[, k], na.rm = TRUE),
          p = two_sided(null[, k], obs[k]))
      }

      stats <- function(labels) {
        r <- profile(codes, labels)
        wt <- sapply(types, function(Ty) {
          mm <- labels == Ty
          if (is.null(W)) mean(mm) else sum(W[mm]) / sum(W)
        })
        R <- r[types]; v <- !is.na(R)
        Q <- if (sum(v) >= 2) {
          rbar <- sum(wt[v] * R[v]) / sum(wt[v]); sum(wt[v] * (R[v] - rbar)^2)
        } else NA_real_
        d <- apply(prs, 2, function(pr) R[pr[2]] - R[pr[1]])
        names(d) <- apply(prs, 2, function(pr) paste0(pr[2], "-", pr[1]))
        c(Q = Q, d)
      }
      o <- stats(L)
      nl <- matrix(NA_real_, nperm, length(o), dimnames = list(NULL, names(o)))
      for (p in seq_len(nperm)) nl[p, ] <- stats(perm_labels())
      pv <- sapply(names(o), function(k) {
        if (is.na(o[k])) return(NA_real_)
        if (k == "Q") return((1 + sum(nl[, k] >= o[k], na.rm = TRUE)) / (nperm + 1))
        two_sided(nl[, k], o[k])
      })
      ph <- c(pv[1], p.adjust(pv[-1], method = "holm"))
      het_rows[[length(het_rows) + 1]] <- data.frame(
        school = sc, attribute = attr, strata = strata, contrast = names(o), obs = unname(o),
        null_mean = unname(colMeans(nl, na.rm = TRUE)),
        null_sd = unname(apply(nl, 2, sd, na.rm = TRUE)), p = unname(pv), p_holm = unname(ph))
    }
    if (verbose) message(sprintf("done %s (n=%d, boundary=%d, ties=%d)", sc, n, sum(bnd), length(s)))
  }

  prof <- do.call(rbind, prof_rows); het <- do.call(rbind, het_rows); agr <- do.call(rbind, agr_rows)

  perm_spearman <- function(x, y, B = 5000) {
    ok <- !(is.na(x) | is.na(y)); x <- x[ok]; y <- y[ok]
    if (length(x) < 4) return(c(NA, NA, length(x)))
    rho <- cor(x, y, method = "spearman")
    null <- replicate(B, cor(x, sample(y), method = "spearman"))
    c(rho, (1 + sum(abs(null) >= abs(rho))) / (B + 1), length(x))
  }
  acr <- list()
  for (attr in attrs) {
    h <- het[het$attribute == attr, ]
    q <- setNames(h$obs[h$contrast == "Q"], h$school[h$contrast == "Q"])
    d <- setNames(h$obs[h$contrast == "BB-II"], h$school[h$contrast == "BB-II"])
    g <- agr[agr$attribute == attr, ]
    for (sn in c("Q", "BB-II")) {
      st <- if (sn == "Q") q else d
      for (meas in c("ari", "nmi")) {
        res <- perm_spearman(st[g$school], g[[meas]])
        acr[[length(acr) + 1]] <- data.frame(attribute = attr,
          test = sprintf("spearman(%s,%s)", sn, meas), n_schools = res[3],
          value = res[1], p = res[2])
      }
    }
    dd <- d[!is.na(d)]; npos <- sum(dd > 0); nneg <- sum(dd < 0)
    acr[[length(acr) + 1]] <- data.frame(attribute = attr, test = "sign test BB-II > 0",
      n_schools = npos + nneg, value = if (npos + nneg > 0) npos / (npos + nneg) else NA,
      p = if (npos + nneg > 0) binom.test(npos, npos + nneg)$p.value else NA)
  }
  list(profiles = prof, heterogeneity = het, agreement = agr,
       across = do.call(rbind, acr),
       settings = list(partition = partition, attrs = attrs, weight = weight,
                       directed = directed, min_nodes = min_nodes, strata = strata,
                       ties = ties, exclude_capped = exclude_capped,
                       nbins = nbins, nperm = nperm))
}

ib_write <- function(res, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  write.csv(res$profiles, file.path(outdir, "ib_profiles.csv"), row.names = FALSE)
  write.csv(res$heterogeneity, file.path(outdir, "ib_heterogeneity.csv"), row.names = FALSE)
  write.csv(res$agreement, file.path(outdir, "partition_agreement.csv"), row.names = FALSE)
  write.csv(res$across, file.path(outdir, "across_schools.csv"), row.names = FALSE)
  invisible(outdir)
}
