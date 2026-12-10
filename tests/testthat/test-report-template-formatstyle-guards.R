# Regression test for a real bug found in main_report.Rmd: the
# chromoanasynthesis section called
#   formatStyle("repair_signature", ...)
# unconditionally, even on samples where repair-fingerprinting wasn't run
# (so cs_sum has no repair_signature column at all). DT::formatStyle()
# errors on a missing column, which crashed report generation for those
# samples. The fix wraps every such call in
#   if ("repair_signature" %in% <display columns>) { ... }
# matching what the chromothripsis and chromoplexy sections already did.
#
# This test can't easily render the full Rmd (it needs a complete detection
# result + repair object), so instead it statically parses the R code
# chunks and asserts the invariant that caused the crash can't recur:
# every formatStyle() call on a column that may be absent from the table
# must be preceded, within the same chunk, by a guard checking that exact
# column name with %in%.

read_report_template <- function(name) {
  path <- system.file("report_templates", name, package = "OncoImplexus")
  if (path == "" || !file.exists(path)) {
    path <- testthat::test_path("..", "..", "inst", "report_templates", name)
  }
  testthat::skip_if_not(file.exists(path), paste(name, "not found"))
  readLines(path)
}

extract_r_chunks <- function(lines) {
  starts <- grep("^```\\{r", lines)
  ends <- grep("^```\\s*$", lines)
  chunks <- list()
  for (s in starts) {
    e <- ends[ends > s][1]
    if (!is.na(e)) chunks[[length(chunks) + 1]] <- lines[(s + 1):(e - 1)]
  }
  chunks
}

test_that("every formatStyle() call on repair_signature is guarded by a column-existence check", {
  lines <- read_report_template("main_report.Rmd")
  chunks <- extract_r_chunks(lines)

  style_calls <- 0
  for (chunk in chunks) {
    call_lines <- grep('formatStyle\\("repair_signature"', chunk)
    if (length(call_lines) == 0) next
    style_calls <- style_calls + length(call_lines)

    guard_lines <- grep('if\\s*\\(\\s*"repair_signature"\\s*%in%', chunk)
    expect_true(
      length(guard_lines) > 0,
      info = "formatStyle(\"repair_signature\", ...) found with no %in% guard anywhere in its chunk"
    )

    for (call_line in call_lines) {
      expect_true(
        any(guard_lines < call_line),
        info = sprintf(
          "formatStyle(\"repair_signature\", ...) at chunk line %d is not preceded by its guard",
          call_line
        )
      )
    }
  }

  # Sanity check: this test is only meaningful if it actually found the
  # calls it's supposed to be guarding (chromothripsis, chromoplexy,
  # chromoanasynthesis sections). If main_report.Rmd is restructured such
  # that none are found, this assertion should fail loudly rather than
  # silently passing on zero checks.
  expect_equal(style_calls, 3)
})
