test_that("SVs keeps supplied sv_id and generates one only when absent", {
  sv <- SVs(chrom1 = c("1", "2"), pos1 = c(100, 200), chrom2 = c("1", "3"), pos2 = c(500, 900),
            SVtype = c("DEL", "TRA"), strand1 = c("+", "+"), strand2 = c("-", "-"),
            sv_id = c("callA", "callB"))
  expect_equal(sv@sv_id, c("callA", "callB"))

  sv2 <- SVs(chrom1 = c("1", "2"), pos1 = c(100, 200), chrom2 = c("1", "3"), pos2 = c(500, 900),
             SVtype = c("DEL", "TRA"), strand1 = c("+", "+"), strand2 = c("-", "-"))
  expect_equal(sv2@sv_id, c("1", "2"))
})

test_that("SVs refuses an sv_id of the wrong length instead of renumbering", {
  expect_error(
    SVs(chrom1 = c("1", "2"), pos1 = c(100, 200), chrom2 = c("1", "3"), pos2 = c(500, 900),
        SVtype = c("DEL", "TRA"), strand1 = c("+", "+"), strand2 = c("-", "-"),
        sv_id = "callA"),
    "sv_id has length 1 but there are 2 SVs"
  )
})
