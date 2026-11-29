# Unit tests for the pure functions behind the paper's numbers (llm/bugs.md 6.5).
#   Rscript tests/run_tests.R          # from the repo root; exit 1 on any failure
# build_paper.sh runs this at stage 0.
suppressMessages(library(testthat))
REPO <- normalizePath(".")
stopifnot(file.exists(file.path(REPO, "R/startup/cluster_utils.R")))
res <- testthat::test_dir(file.path(REPO, "tests/testthat"), reporter = "summary",
                          env = new.env(parent = globalenv()), stop_on_failure = FALSE)
df <- as.data.frame(res)
if (any(df$failed > 0) || any(df$error)) quit(status = 1)
