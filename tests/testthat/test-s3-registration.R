# roxygen2 can emit export(summary.x) instead of S3method(summary, x) when it
# fails to recognise `summary` as a generic, which silently breaks dispatch.

test_that("summary/print methods are registered as S3 methods in NAMESPACE", {
  pkg_dir <- system.file(package = "OncoImplexus")
  if (!file.exists(file.path(pkg_dir, "NAMESPACE"))) {
    pkg_dir <- normalizePath(testthat::test_path("..", ".."))
  }
  skip_if_not(file.exists(file.path(pkg_dir, "NAMESPACE")), "NAMESPACE not found")
  ns <- parseNamespaceFile(basename(pkg_dir), dirname(pkg_dir), mustExist = FALSE)
  registered <- paste(ns$S3methods[, 1], ns$S3methods[, 2], sep = ".")

  expected <- c("summary.chromoanagenesis", "summary.chromoanasynthesis",
                "summary.mixed_mechanisms", "print.chromoanagenesis")
  expect_true(all(expected %in% registered),
              info = paste("missing:", paste(setdiff(expected, registered), collapse = ", ")))
  expect_false(any(expected %in% ns$exports))
})
