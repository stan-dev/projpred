# The directory of the stored `brmsfit`s: the environment variable
# `PROJPRED_TESTS_BFITS` (an absolute path; GitHub CI keeps this directory
# between runs, so that most runs do not compile the brms models) or
# tests/testthat/bfits. For a stored fit, brms compares the data, the Stan code
# and the algorithm, so delete the stored fits after a change of the seed or of
# the number of chains or iterations.
bfits_dir <- function() {
  dir_bfits <- Sys.getenv("PROJPRED_TESTS_BFITS")
  if (!nzchar(dir_bfits)) dir_bfits <- testthat::test_path("bfits")
  if (!dir.exists(dir_bfits)) dir.create(dir_bfits, recursive = TRUE)
  return(dir_bfits)
}

# The negative binomial brms fit of test_negbinomial_proj.R. It is in this file
# because the key of the GitHub CI cache has a hash of the helper files, but not
# of the test files:
get_bfit_nb <- function() {
  dat <- withr::with_seed(6, {
    dat <- data.frame(x1 = rnorm(80), x2 = rnorm(80))
    dat$y <- rnbinom(80, size = 2, mu = exp(1 + 0.6 * dat$x1))
    dat
  })
  return(suppressWarnings(suppressMessages(brms::brm(
    y ~ x1 + x2, family = brms::negbinomial(), data = dat, chains = 1,
    iter = 400, seed = 1141, refresh = 0,
    file = file.path(bfits_dir(), "negbinomial_proj"), file_refit = "on_change"
  ))))
}
