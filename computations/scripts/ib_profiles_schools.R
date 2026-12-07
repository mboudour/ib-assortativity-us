#!/usr/bin/env Rscript
# Interior-boundary (I-B) assortativity profiles for many networks (schools).
# Base R only (no packages needed). R translation of ib_profiles_schools.py.
#
# For every network found in --dir (files <name>_nodes.csv and <name>_edges.csv):
#   * stratifying partition P = values of --partition (e.g. race); a node is
#     BOUNDARY if it has at least one incident arc (in or out) to a node of
#     another block, otherwise INTERIOR; nodes with a missing partition value
#     are dropped with their ties;
#   * for each attribute A in --attrs (e.g. sex grade):
#       - Newman's categorical assortativity on all arcs and on each arc type
#         II, IB, BI, BB, with node-permutation p-values (A shuffled over nodes);
#       - heterogeneity across types: Q = sum_T w_T (r_T - rbar)^2 and all
#         pairwise contrasts r_T - r_T', under arc-type-label permutation
#         (scalar r preserved), Holm-adjusted;
#       - adjusted Rand index (ARI) and normalized mutual information (NMI)
#         between P and the partition induced by A (node level, ignores ties).
# Across networks: Spearman correlations of Q and of r_BB - r_II with ARI and
# NMI (permutation p-values), and a sign test of r_BB - r_II.
#
# Undirected networks (--undirected): each edge is used in both orientations,
# so IB and BI coincide and are reported as IB.
#
# Input:
#   <name>_nodes.csv : column --id (default id) plus partition/attribute columns
#   <name>_edges.csv : columns --source, --target (default source, target)
# Values listed after --missing (default: "" NA nan) are treated as missing.
#
# Outputs (in --out): ib_profiles.csv, ib_heterogeneity.csv,
#   partition_agreement.csv, across_networks.csv
#
# Usage:
#   Rscript ib_profiles_schools.R --dir <folder> --out <output folder> \
#       --partition race --attrs sex grade --missing "" NA 0 9 --nperm 2000
#   (add --undirected for undirected networks)

# ------------------------------------------------------------ arguments
opt <- list(dir = NULL, out = NULL, partition = "race", attrs = c("sex", "grade"),
            id = "id", source = "source", target = "target", undirected = FALSE,
            missing = c("", "NA", "nan"), nperm = "2000", seed = "20261205")
args <- commandArgs(trailingOnly = TRUE)
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (key == "undirected") { opt$undirected <- TRUE; i <- i + 1; next }
  j <- i + 1; vals <- character(0)
  while (j <= length(args) && !grepl("^--[a-z]", args[j])) { vals <- c(vals, args[j]); j <- j + 1 }
  opt[[key]] <- vals
  i <- j
}
if (is.null(opt$dir) || is.null(opt$out)) stop("--dir and --out are required")
nperm <- as.integer(opt$nperm)
set.seed(as.integer(opt$seed))
dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------ helpers
r_cat <- function(x, y, K) {
  n <- length(x)
  if (n == 0) return(NA_real_)
  e <- matrix(tabulate((x - 1L) * K + y, K * K), K, K, byrow = TRUE) / n
  s <- sum(rowSums(e) * colSums(e))
  if (s >= 1) return(NA_real_)
  (sum(diag(e)) - s) / (1 - s)
}

ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  ch2 <- function(x) x * (x - 1) / 2
  sij <- sum(ch2(tab)); sa <- sum(ch2(rowSums(tab))); sb <- sum(ch2(colSums(tab)))
  ex <- sa * sb / ch2(n); mx <- (sa + sb) / 2
  if (mx == ex) NA_real_ else (sij - ex) / (mx - ex)
}

nmi <- function(a, b) {
  p <- table(a, b) / length(a)
  pa <- rowSums(p); pb <- colSums(p)
  pp <- outer(pa, pb); nz <- p > 0
  mi <- sum(p[nz] * log(p[nz] / pp[nz]))
  ha <- -sum(pa[pa > 0] * log(pa[pa > 0])); hb <- -sum(pb[pb > 0] * log(pb[pb > 0]))
  den <- (ha + hb) / 2
  if (den > 0) mi / den else NA_real_
}

perm_spearman <- function(x, y, B = 5000) {
  ok <- !(is.na(x) | is.na(y)); x <- x[ok]; y <- y[ok]
  if (length(x) < 4) return(c(NA, NA, length(x)))
  rho <- cor(x, y, method = "spearman")
  null <- replicate(B, cor(x, sample(y), method = "spearman"))
  c(rho, (1 + sum(abs(null) >= abs(rho))) / (B + 1), length(x))
}

clean <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v) | v %in% opt$missing] <- NA
  v
}

two_sided <- function(nl, o) {
  if (is.na(o)) return(NA_real_)
  mu <- mean(nl, na.rm = TRUE)
  (1 + sum(abs(nl - mu) >= abs(o - mu), na.rm = TRUE)) / (length(nl) + 1)
}

# ------------------------------------------------------------ main loop
node_files <- sort(Sys.glob(file.path(opt$dir, "*_nodes.csv")))
if (length(node_files) == 0) stop("No *_nodes.csv files in ", opt$dir)
prof_rows <- list(); het_rows <- list(); agr_rows <- list()

for (nf in node_files) {
  name <- sub("_nodes\\.csv$", "", basename(nf))
  ef <- file.path(opt$dir, paste0(name, "_edges.csv"))
  if (!file.exists(ef)) { message("skip (no edge file): ", name); next }
  nodes <- read.csv(nf, colClasses = "character", na.strings = character(0), check.names = FALSE)
  edges <- read.csv(ef, colClasses = "character", na.strings = character(0), check.names = FALSE)
  names(nodes) <- tolower(names(nodes)); names(edges) <- tolower(names(edges))

  part <- clean(nodes[[tolower(opt$partition)]])
  nodes <- nodes[!is.na(part), , drop = FALSE]
  part <- part[!is.na(part)]
  ids <- trimws(nodes[[tolower(opt$id)]])
  s <- match(trimws(edges[[tolower(opt$source)]]), ids)
  t <- match(trimws(edges[[tolower(opt$target)]]), ids)
  keep <- !is.na(s) & !is.na(t) & s != t
  s <- s[keep]; t <- t[keep]
  n <- nrow(nodes)

  cross <- part[s] != part[t]
  bnd <- logical(n); bnd[c(s[cross], t[cross])] <- TRUE
  ts <- ifelse(bnd[s], "B", "I"); tt <- ifelse(bnd[t], "B", "I")
  if (opt$undirected) {
    lab <- ifelse(ts == tt, paste0(ts, tt), "IB"); types <- c("II", "IB", "BB")
  } else {
    lab <- paste0(ts, tt); types <- c("II", "IB", "BI", "BB")
  }
  prs <- combn(types, 2)

  for (attr in opt$attrs) {
    f <- factor(clean(nodes[[tolower(attr)]]))
    codes <- as.integer(f); K <- nlevels(f)
    ok <- !is.na(codes[s]) & !is.na(codes[t])
    S <- s[ok]; Tt <- t[ok]; L <- lab[ok]

    m <- !is.na(codes)
    agr_rows[[length(agr_rows) + 1]] <- data.frame(
      network = name, attribute = attr, n_nodes = n, n_boundary = sum(bnd),
      n_arcs = length(S), ari = ari(part[m], codes[m]), nmi = nmi(part[m], codes[m]))

    rr <- function(Sx, Tx, cc) {
      if (opt$undirected) r_cat(c(cc[Sx], cc[Tx]), c(cc[Tx], cc[Sx]), K)
      else r_cat(cc[Sx], cc[Tx], K)
    }
    profile <- function(cc, labels) {
      out <- c(all = rr(S, Tt, cc))
      for (Ty in types) { mm <- labels == Ty; out[Ty] <- rr(S[mm], Tt[mm], cc) }
      out
    }
    obs <- profile(codes, L)

    # node permutation: each r_T against 0
    vidx <- which(!is.na(codes))
    null <- matrix(NA_real_, nperm, length(obs), dimnames = list(NULL, names(obs)))
    for (p in seq_len(nperm)) {
      cc <- codes; cc[vidx] <- codes[vidx][sample.int(length(vidx))]
      null[p, ] <- profile(cc, L)
    }
    for (k in names(obs)) {
      prof_rows[[length(prof_rows) + 1]] <- data.frame(
        network = name, attribute = attr, type = k,
        arcs = if (k == "all") length(S) else sum(L == k),
        r = unname(obs[k]), null_mean = mean(null[, k], na.rm = TRUE),
        p = two_sided(null[, k], obs[k]))
    }

    # arc-type permutation: heterogeneity
    stats <- function(labels) {
      r <- profile(codes, labels)
      w <- sapply(types, function(Ty) mean(labels == Ty))
      R <- r[types]; v <- !is.na(R)
      Q <- if (sum(v) >= 2) { rbar <- sum(w[v] * R[v]) / sum(w[v]); sum(w[v] * (R[v] - rbar)^2) } else NA_real_
      d <- apply(prs, 2, function(pr) R[pr[2]] - R[pr[1]])
      names(d) <- apply(prs, 2, function(pr) paste0(pr[2], "-", pr[1]))
      c(Q = Q, d)
    }
    o <- stats(L)
    nl <- matrix(NA_real_, nperm, length(o), dimnames = list(NULL, names(o)))
    for (p in seq_len(nperm)) nl[p, ] <- stats(sample(L))
    pv <- sapply(names(o), function(k) {
      if (is.na(o[k])) return(NA_real_)
      if (k == "Q") return((1 + sum(nl[, k] >= o[k], na.rm = TRUE)) / (nperm + 1))
      two_sided(nl[, k], o[k])
    })
    ph <- c(pv[1], p.adjust(pv[-1], method = "holm"))
    het_rows[[length(het_rows) + 1]] <- data.frame(
      network = name, attribute = attr, contrast = names(o), obs = unname(o),
      null_mean = unname(colMeans(nl, na.rm = TRUE)), p = unname(pv), p_holm = unname(ph))
  }
  message(sprintf("done %s (n=%d, boundary=%d, arcs=%d)", name, n, sum(bnd), length(s)))
}

prof <- do.call(rbind, prof_rows)
het <- do.call(rbind, het_rows)
agr <- do.call(rbind, agr_rows)
write.csv(prof, file.path(opt$out, "ib_profiles.csv"), row.names = FALSE)
write.csv(het, file.path(opt$out, "ib_heterogeneity.csv"), row.names = FALSE)
write.csv(agr, file.path(opt$out, "partition_agreement.csv"), row.names = FALSE)

# ------------------------------------------------------------ across networks
acr <- list()
for (attr in opt$attrs) {
  h <- het[het$attribute == attr, ]
  q <- setNames(h$obs[h$contrast == "Q"], h$network[h$contrast == "Q"])
  d <- setNames(h$obs[h$contrast == "BB-II"], h$network[h$contrast == "BB-II"])
  g <- agr[agr$attribute == attr, ]
  for (sn in c("Q", "BB-II")) {
    st <- if (sn == "Q") q else d
    for (meas in c("ari", "nmi")) {
      res <- perm_spearman(st[g$network], g[[meas]])
      acr[[length(acr) + 1]] <- data.frame(attribute = attr,
        test = sprintf("spearman(%s,%s)", sn, meas), n_networks = res[3],
        value = res[1], p = res[2])
    }
  }
  dd <- d[!is.na(d)]; npos <- sum(dd > 0); nneg <- sum(dd < 0)
  acr[[length(acr) + 1]] <- data.frame(attribute = attr, test = "sign test BB-II > 0",
    n_networks = npos + nneg, value = if (npos + nneg > 0) npos / (npos + nneg) else NA,
    p = if (npos + nneg > 0) binom.test(npos, npos + nneg)$p.value else NA)
}
acr <- do.call(rbind, acr)
write.csv(acr, file.path(opt$out, "across_networks.csv"), row.names = FALSE)

print(format(agr, digits = 3), row.names = FALSE)
print(format(acr, digits = 4), row.names = FALSE)
