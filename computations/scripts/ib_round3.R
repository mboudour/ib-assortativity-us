# Round 3 of the interior-boundary (I-B) analyses on stacked school networks.
# Base R only. Needs ib_profiles_stacked.R and ib_sbm_gof.R in the working
# directory (or give their folder in `src`).
#
#   source("ib_round3.R")
#   ib_round3(nodes, edges)            # writes everything under ./ib_round3/
#
# A. Completing the table of reference partitions (reference attribute defines
#    interior/boundary; the other two are the measured attributes):
#      A_ref_grade          grade as reference; race, sex measured
#      A_ref_grade_degree   same, degree-stratified heterogeneity test
#      A_ref_sex_degree     sex as reference; race, grade measured, degree-stratified
# B. Degree-corrected saturated block model (dcsbm), plus the AND and
#    saturated models where not yet run, for each reference partition:
#      B_gof_ref_race       dcsbm only (AND and saturated already run)
#      B_gof_ref_sex        and, multi, dcsbm
#      B_gof_ref_grade      and, multi, dcsbm
# C. Robustness of the main result (race reference; sex, grade measured;
#    degree-stratified test throughout):
#      C_mutual             reciprocated nominations only
#      C_capped             students at the 10-nomination limit removed
#      C_large              schools with at least 100 students only
#      C_weighted           ties weighted by value
#      C_community          communities instead of schools as units
# Only aggregate statistics are written.

ib_round3 <- function(nodes, edges, out = "ib_round3", src = ".",
                      nperm = 500, nsim = 200, nsim_secondary = 100) {
  source(file.path(src, "ib_profiles_stacked.R"))
  source(file.path(src, "ib_sbm_gof.R"))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  step <- function(tag, fun, writer = ib_write) {
    t0 <- Sys.time(); message("== ", tag)
    res <- fun()
    writer(res, file.path(out, tag))
    message("   finished ", tag, " in ", format(round(Sys.time() - t0, 1)))
  }

  # A. reference partitions
  step("A_ref_grade", function() ib_profiles_stacked(nodes, edges,
       partition = "grade", attrs = c("race", "sex"), nperm = nperm, verbose = FALSE))
  step("A_ref_grade_degree", function() ib_profiles_stacked(nodes, edges,
       partition = "grade", attrs = c("race", "sex"), strata = "degree",
       nperm = nperm, verbose = FALSE))
  step("A_ref_sex_degree", function() ib_profiles_stacked(nodes, edges,
       partition = "sex", attrs = c("race", "grade"), strata = "degree",
       nperm = nperm, verbose = FALSE))

  # B. block-model goodness of fit
  step("B_gof_ref_race", function() ib_sbm_gof(nodes, edges, partition = "race",
       attrs = c("sex", "grade"), models = "dcsbm", nsim = nsim, verbose = FALSE),
       ib_gof_write)
  step("B_gof_ref_sex", function() ib_sbm_gof(nodes, edges, partition = "sex",
       attrs = c("race", "grade"), models = c("and", "multi", "dcsbm"),
       nsim = nsim_secondary, verbose = FALSE), ib_gof_write)
  step("B_gof_ref_grade", function() ib_sbm_gof(nodes, edges, partition = "grade",
       attrs = c("race", "sex"), models = c("and", "multi", "dcsbm"),
       nsim = nsim_secondary, verbose = FALSE), ib_gof_write)

  # C. robustness of the main result
  base <- function(...) ib_profiles_stacked(nodes, edges, partition = "race",
                                            attrs = c("sex", "grade"), strata = "degree",
                                            nperm = nperm, verbose = FALSE, ...)
  step("C_mutual", function() base(ties = "mutual"))
  step("C_capped", function() base(exclude_capped = TRUE))
  step("C_large", function() base(min_nodes = 100))
  step("C_weighted", function() base(weight = "value"))
  edges2 <- edges
  edges2$community <- sub("\\.[0-9]+$", "", edges2$schoolid)
  step("C_community", function() ib_profiles_stacked(nodes, edges2, partition = "race",
       attrs = c("sex", "grade"), school = "community", strata = "degree",
       nperm = nperm, verbose = FALSE))
  message("All done. Results in ", normalizePath(out))
  invisible(out)
}
