#!/usr/bin/env Rscript
# ERGM goodness-of-fit for interior-boundary (I-B) assortativity profiles.
# Faux Add Health networks (package ergm). Stratifying partition P = Race;
# attributes A = Sex, Grade.
#
# 1. Fit a standard homophily ERGM:
#      edges + nodefactor(Grade, Race [ref = largest], Sex) + nodematch(Grade, Race, Sex)
#      + gwesp(0.25, fixed) [+ mutual if directed]
# 2. Simulate nsim networks from the fit.
# 3. Compare the observed I-B profile (r_all, r_T for each arc type, Q)
#    with its simulated distribution (two-sided Monte Carlo p).
#
# Usage (from project root):
#   Rscript computations/scripts/ergm_gof_ib_faux.R computations/outputs/addhealth_faux 1000

args <- commandArgs(trailingOnly = TRUE)
out  <- if (length(args) >= 1) args[1] else "computations/outputs/addhealth_faux"
nsim <- if (length(args) >= 2) as.integer(args[2]) else 1000
dir.create(out, recursive = TRUE, showWarnings = FALSE)

suppressMessages(library(ergm))
set.seed(20261130)

nets <- c("faux.mesa.high", "faux.magnolia.high", "faux.dixon.high", "faux.desert.high")

# --- I-B profile -----------------------------------------------------------
r_cat <- function(x, y, K) {
  if (length(x) == 0) return(NA_real_)
  e <- table(factor(x, levels = 1:K), factor(y, levels = 1:K)) / length(x)
  s <- sum(rowSums(e) * colSums(e))
  if (s >= 1) return(NA_real_)
  (sum(diag(e)) - s) / (1 - s)
}

ib_profile <- function(g, race_name, attr_name, levels_attr) {
  directed <- is.directed(g)
  el <- as.edgelist(g)
  s <- el[, 1]; t <- el[, 2]
  race <- as.character(get.vertex.attribute(g, race_name))
  a <- match(as.character(get.vertex.attribute(g, attr_name)), levels_attr)
  bnd <- rep(FALSE, network.size(g))
  cross <- race[s] != race[t]
  bnd[s[cross]] <- TRUE; bnd[t[cross]] <- TRUE
  ts <- ifelse(bnd[s], "B", "I"); tt <- ifelse(bnd[t], "B", "I")
  if (directed) {
    lab <- paste0(ts, tt); types <- c("II", "IB", "BI", "BB")
  } else {
    lab <- ifelse(ts == tt, paste0(ts, tt), "IB"); types <- c("II", "IB", "BB")
  }
  ok <- !is.na(a[s]) & !is.na(a[t])
  x <- a[s[ok]]; y <- a[t[ok]]; lab <- lab[ok]
  K <- length(levels_attr)
  rr <- function(m) {
    if (directed) r_cat(x[m], y[m], K) else r_cat(c(x[m], y[m]), c(y[m], x[m]), K)
  }
  r_all <- rr(rep(TRUE, length(x)))
  r <- sapply(types, function(T) rr(lab == T))
  w <- sapply(types, function(T) mean(lab == T))
  v <- !is.na(r)
  rbar <- sum(w[v] * r[v]) / sum(w[v])
  Q <- sum(w[v] * (r[v] - rbar)^2)
  c(all = r_all, setNames(r, paste0("r_", types)), Q = Q)
}

# --- main loop -------------------------------------------------------------
rows <- list()
sink(file.path(out, "ergm_gof_fits.txt"))
for (nm in nets) {
  e <- new.env(); data(list = nm, package = "ergm", envir = e)
  g <- get(nm, envir = e)
  va <- list.vertex.attributes(g)
  RACE  <- va[tolower(va) == "race"]
  SEX   <- va[tolower(va) == "sex"]
  GRADE <- va[tolower(va) == "grade"]

  f <- as.formula(paste0(
    "g ~ edges",
    " + nodefactor('", GRADE, "') + nodefactor('", RACE, "', levels = -LARGEST) + nodefactor('", SEX, "')",
    " + nodematch('", GRADE, "') + nodematch('", RACE, "') + nodematch('", SEX, "')",
    " + gwesp(0.25, fixed = TRUE)",
    if (is.directed(g)) " + mutual" else ""))

  cat("\n==========", nm, "==========\n")
  fit <- ergm(f, control = control.ergm(seed = 20261130))
  print(summary(fit))

  sims <- simulate(fit, nsim = nsim, seed = 20261130,
                   control = control.simulate.ergm(MCMC.interval = 10000))

  for (attr in c(SEX, GRADE)) {
    lv <- sort(unique(as.character(get.vertex.attribute(g, attr))))
    obs <- ib_profile(g, RACE, attr, lv)
    sim <- t(sapply(sims, ib_profile, race_name = RACE, attr_name = attr, levels_attr = lv))
    for (k in names(obs)) {
      sv <- sim[, k]; sv <- sv[!is.na(sv)]
      p <- min(1, 2 * min((1 + sum(sv >= obs[k])) / (length(sv) + 1),
                          (1 + sum(sv <= obs[k])) / (length(sv) + 1)))
      rows[[length(rows) + 1]] <- data.frame(
        network = nm, directed = is.directed(g), attribute = tolower(attr),
        statistic = k, obs = obs[k], sim_mean = mean(sv),
        sim_q025 = unname(quantile(sv, 0.025)), sim_q975 = unname(quantile(sv, 0.975)),
        p_mc = p, nsim_valid = length(sv))
    }
  }
}
sink()

res <- do.call(rbind, rows)
rownames(res) <- NULL
write.csv(res, file.path(out, "ergm_gof_ib_profiles.csv"), row.names = FALSE)
print(format(res, digits = 3), row.names = FALSE)
