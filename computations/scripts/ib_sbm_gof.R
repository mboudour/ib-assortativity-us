# Goodness of fit of group-level preference models for interior-boundary (I-B)
# sex and grade assortativity profiles in stacked school networks. Base R only.
#
# For each school (students with valid race, sex and grade only):
#   * observed I-B profile: race is the partition (boundary = at least one
#     cross-race nomination, sent or received); for each attribute A (sex,
#     grade) Newman's categorical assortativity on all ties and on tie types
#     II, IB, BI, BB, plus Q = sum_T w_T (r_T - rbar)^2 and r_BB - r_II;
#   * two stochastic block models on the race x sex x grade groups, fitted by
#     maximum likelihood to the directed group-to-group tie counts:
#       "and"   one-dimensional preferences combined multiplicatively,
#               H[r,s] = h_race[r1,s1] * h_sex[r2,s2] * h_grade[r3,s3]
#               (the AND rule of Martin-Gutierrez, Cartier van Dissel and
#               Karimi 2026, Communications Physics 9:142);
#       "multi" a separate tie probability for every ordered pair of groups;
#       "dcsbm" degree-corrected saturated model: the observed number of ties
#               between every ordered pair of groups is kept exactly, and
#               senders and receivers are drawn within groups in proportion to
#               their observed out- and in-degrees (Karrer and Newman 2011,
#               directed), so both group composition and degree are held fixed;
#   * nsim networks simulated from each fitted model on the same students;
#     the I-B profile of each simulated network is computed, and the observed
#     statistics are compared with their simulated distributions
#     (two-sided Monte Carlo p-values).
# Across schools: sign tests of observed minus simulated mean for r_BB - r_II
# and counts of schools with p < 0.05, per model and attribute.
#
# Usage:
#   source("ib_sbm_gof.R")
#   gof <- ib_sbm_gof(nodes, edges, nsim = 200)
#   ib_gof_write(gof, "ib_out_sbm_gof")
# Only aggregate statistics are written.

ib_sbm_gof <- function(nodes, edges,
                       partition = "race", attrs = c("sex", "grade"),
                       dims = c("race", "sex", "grade"),
                       id = "personid", school = "schoolid",
                       source = "sender", target = "target",
                       missing = c(0, NA), min_nodes = 20,
                       models = c("and", "multi", "dcsbm"),
                       nsim = 200, seed = 20261212, verbose = TRUE) {
  set.seed(seed)
  clean <- function(v) { v[v %in% missing] <- NA; v }

  r_cat <- function(x, y, K) {
    if (length(x) == 0) return(NA_real_)
    e <- matrix(tabulate((x - 1L) * K + y, K * K), K, K, byrow = TRUE) / length(x)
    s <- sum(rowSums(e) * colSums(e))
    if (s >= 1) return(NA_real_)
    (sum(diag(e)) - s) / (1 - s)
  }
  types <- c("II", "IB", "BI", "BB")

  # I-B profile statistics for one network (s, t integer node indices)
  profile_stats <- function(s, t, part, acodes) {
    cross <- part[s] != part[t]
    bnd <- logical(length(part)); bnd[c(s[cross], t[cross])] <- TRUE
    lab <- paste0(ifelse(bnd[s], "B", "I"), ifelse(bnd[t], "B", "I"))
    out <- c()
    for (a in names(acodes)) {
      cc <- acodes[[a]]; K <- max(cc)
      r <- c(all = r_cat(cc[s], cc[t], K))
      for (Ty in types) { m <- lab == Ty; r[Ty] <- r_cat(cc[s[m]], cc[t[m]], K) }
      w <- sapply(types, function(Ty) mean(lab == Ty))
      R <- r[types]; v <- !is.na(R)
      Q <- if (sum(v) >= 2) { rb <- sum(w[v] * R[v]) / sum(w[v]); sum(w[v] * (R[v] - rb)^2) } else NA
      st <- c(r, Q = Q, "BB-II" = unname(R["BB"] - R["II"]))
      names(st) <- paste(a, names(st), sep = ":")
      out <- c(out, st)
    }
    out
  }

  rows <- list(); fits <- list()
  for (sc in sort(unique(nodes[[school]]))) {
    nd <- nodes[nodes[[school]] == sc, , drop = FALSE]
    el <- edges[edges[[school]] == sc, , drop = FALSE]
    X <- lapply(dims, function(d) clean(nd[[d]]))
    ok <- Reduce(`&`, lapply(X, function(v) !is.na(v)))
    nd <- nd[ok, , drop = FALSE]
    n <- nrow(nd)
    if (n < min_nodes) { if (verbose) message("skip ", sc, " (n=", n, ")"); next }
    f <- lapply(dims, function(d) factor(clean(nd[[d]])))
    names(f) <- dims
    if (any(sapply(f, nlevels) < 2)) { if (verbose) message("skip ", sc, " (a dimension has 1 level)"); next }
    codes <- lapply(f, as.integer)
    v <- sapply(f, nlevels)

    ids <- as.character(nd[[id]])
    s <- match(as.character(el[[source]]), ids); t <- match(as.character(el[[target]]), ids)
    keep <- !is.na(s) & !is.na(t) & s != t
    s <- s[keep]; t <- t[keep]
    dup <- duplicated(cbind(s, t)); s <- s[!dup]; t <- t[!dup]
    if (length(s) == 0) next

    part <- codes[[partition]]
    acodes <- codes[attrs]
    obs <- profile_stats(s, t, part, acodes)

    # groups: race x sex x grade (only combinations present)
    gkey <- do.call(paste, c(codes, sep = "_"))
    gf <- factor(gkey); g <- as.integer(gf); G <- nlevels(gf)
    gcode <- do.call(rbind, lapply(strsplit(levels(gf), "_"), as.integer))  # G x D
    Ng <- tabulate(g, G)
    M <- outer(Ng, Ng) - diag(Ng)                # possible ordered pairs per cell
    E <- matrix(tabulate((g[s] - 1L) * G + g[t], G * G), G, G, byrow = TRUE)
    cells <- which(M > 0)
    rr <- (cells - 1L) %% G + 1L; cc2 <- (cells - 1L) %/% G + 1L   # row r, col s
    Mc <- M[cells]; Ec <- E[cells]

    loglik <- function(H) {
      H <- pmin(pmax(H, 1e-12), 1 - 1e-12)
      sum(Ec * log(H) + (Mc - Ec) * log(1 - H))
    }

    # multi: exact MLE
    Hmulti <- Ec / Mc
    ll_multi <- sum(ifelse(Ec > 0, Ec * log(pmax(Hmulti, 1e-300)), 0) +
                    ifelse(Mc - Ec > 0, (Mc - Ec) * log(pmax(1 - Hmulti, 1e-300)), 0))
    k_multi <- length(cells)

    # AND: H = prod_d h_d[r_d, s_d], h = plogis(theta), analytic gradient
    D <- length(dims)
    off <- c(0, cumsum(v^2))
    pidx <- sapply(seq_len(D), function(d) off[d] + (gcode[rr, d] - 1L) * v[d] + gcode[cc2, d])
    npar <- off[D + 1]
    Hfun <- function(th) {
      h <- plogis(th)
      exp(rowSums(matrix(log(h[pidx]), ncol = D)))
    }
    fn <- function(th) -loglik(Hfun(th))
    gr <- function(th) {
      h <- plogis(th); H <- pmin(Hfun(th), 1 - 1e-12)
      u <- Ec - (Mc - Ec) * H / (1 - H)
      gq <- numeric(npar)
      for (d in seq_len(D)) {
        rs <- rowsum(u, pidx[, d])
        gq[as.integer(rownames(rs))] <- gq[as.integer(rownames(rs))] + rs[, 1]
      }
      -(gq * (1 - h))
    }
    p0 <- mean(Ec) / mean(Mc)
    th0 <- rep(qlogis(min(0.5, p0^(1 / D))), npar)
    opt <- optim(th0, fn, gr, method = "BFGS", control = list(maxit = 2000))
    Hand <- Hfun(opt$par)
    ll_and <- -opt$value
    k_and <- sum(v^2) - choose(D, 2)
    fits[[length(fits) + 1]] <- data.frame(school = sc, n_nodes = n, n_ties = length(s),
      groups = G, loglik_and = ll_and, loglik_multi = ll_multi,
      aic_and = 2 * k_and - 2 * ll_and, aic_multi = 2 * k_multi - 2 * ll_multi,
      converged_and = opt$convergence == 0)

    # simulation: per cell, count ~ Binomial(M, H); pairs drawn uniformly
    # within the block (with replacement, duplicates dropped)
    ord <- order(g); start <- c(0L, cumsum(Ng))[seq_len(G)]

    # degree-corrected sampler: draw a node of group gv with prob ∝ weight
    make_drawer <- function(w) {
      o <- order(g); ws <- w[o]; gs <- g[o]
      Wg <- numeric(G); tmp <- rowsum(ws, gs); Wg[as.integer(rownames(tmp))] <- tmp[, 1]
      ws[Wg[gs] == 0] <- 1
      Wg <- numeric(G); tmp <- rowsum(ws, gs); Wg[as.integer(rownames(tmp))] <- tmp[, 1]
      cw <- ave(ws, gs, FUN = cumsum) / Wg[gs] + (gs - 1)
      cw[length(cw)] <- G
      function(gv) {
        x <- (gv - 1) + runif(length(gv)) * (1 - 1e-9)
        o[pmin(findInterval(x, cw) + 1L, length(o))]
      }
    }
    kout <- tabulate(s, n); kin <- tabulate(t, n)
    draw_out <- make_drawer(kout); draw_in <- make_drawer(kin)
    sim_dc <- function() {
      cid <- rep(seq_along(cells), Ec)
      if (length(cid) == 0) return(list(s = integer(0), t = integer(0)))
      sg <- rr[cid]; tg <- cc2[cid]
      si <- draw_out(sg); ti <- draw_in(tg)
      # redraw self-loops and duplicate pairs so that group tie counts are kept
      for (it in 1:50) {
        bad <- si == ti | duplicated(cbind(si, ti))
        if (!any(bad)) break
        si[bad] <- draw_out(sg[bad]); ti[bad] <- draw_in(tg[bad])
      }
      d <- si != ti & !duplicated(cbind(si, ti))
      list(s = si[d], t = ti[d])
    }
    simulate <- function(H) {
      k <- rbinom(length(cells), Mc, H)
      nz <- which(k > 0)
      if (length(nz) == 0) return(list(s = integer(0), t = integer(0)))
      cid <- rep(nz, k[nz])
      r_g <- rr[cid]; s_g <- cc2[cid]
      Nr <- Ng[r_g]; Ns <- Ng[s_g]
      ii <- ceiling(runif(length(cid)) * Nr)
      jj <- ifelse(r_g == s_g,
                   { j0 <- ceiling(runif(length(cid)) * (Ns - 1)); j0 + (j0 >= ii) },
                   ceiling(runif(length(cid)) * Ns))
      si <- ord[start[r_g] + ii]
      ti <- ord[start[s_g] + jj]
      d <- !duplicated(cbind(si, ti))
      list(s = si[d], t = ti[d])
    }
    for (model in models) {
      H <- if (model == "and") Hand else Hmulti
      sims <- t(replicate(nsim, {
        z <- if (model == "dcsbm") sim_dc() else simulate(H)
        profile_stats(z$s, z$t, part, acodes)
      }))
      for (k in names(obs)) {
        sv <- sims[, k]; sv <- sv[!is.na(sv)]
        p <- if (is.na(obs[k]) || length(sv) == 0) NA else
          min(1, 2 * min((1 + sum(sv >= obs[k])) / (length(sv) + 1),
                         (1 + sum(sv <= obs[k])) / (length(sv) + 1)))
        parts <- strsplit(k, ":")[[1]]
        rows[[length(rows) + 1]] <- data.frame(school = sc, model = model,
          attribute = parts[1], statistic = parts[2], obs = unname(obs[k]),
          sim_mean = if (length(sv)) mean(sv) else NA,
          sim_q025 = if (length(sv)) unname(quantile(sv, .025)) else NA,
          sim_q975 = if (length(sv)) unname(quantile(sv, .975)) else NA,
          p_mc = p, nsim_valid = length(sv))
      }
    }
    if (verbose) message(sprintf("done %s (n=%d, ties=%d, groups=%d)", sc, n, length(s), G))
  }
  res <- do.call(rbind, rows); fit <- do.call(rbind, fits)

  # across schools
  acr <- list()
  for (model in models) for (a in attrs) for (st in c("BB-II", "Q")) {
    x <- res[res$model == model & res$attribute == a & res$statistic == st, ]
    dlt <- x$obs - x$sim_mean; dlt <- dlt[!is.na(dlt)]
    npos <- sum(dlt > 0); nneg <- sum(dlt < 0)
    acr[[length(acr) + 1]] <- data.frame(model = model, attribute = a, statistic = st,
      n_schools = npos + nneg, median_obs_minus_sim = median(dlt),
      share_obs_above_sim = npos / max(1, npos + nneg),
      sign_test_p = if (npos + nneg > 0) binom.test(npos, npos + nneg)$p.value else NA,
      schools_p05 = sum(x$p_mc < 0.05, na.rm = TRUE))
  }
  list(gof = res, fits = fit, across = do.call(rbind, acr),
       settings = list(dims = dims, partition = partition, attrs = attrs, models = models,
                       nsim = nsim, min_nodes = min_nodes))
}

ib_gof_write <- function(gof, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  write.csv(gof$gof, file.path(outdir, "sbm_gof_profiles.csv"), row.names = FALSE)
  write.csv(gof$fits, file.path(outdir, "sbm_fits.csv"), row.names = FALSE)
  write.csv(gof$across, file.path(outdir, "sbm_gof_across_schools.csv"), row.names = FALSE)
  invisible(outdir)
}
