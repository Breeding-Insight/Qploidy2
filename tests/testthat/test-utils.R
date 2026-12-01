test_that("fread_gz reads gzip and plain files without R.utils", {
  df <- data.frame(a = 1:3, b = c("x", "y", "z"))

  gz_file <- tempfile(fileext = ".csv.gz")
  plain_file <- tempfile(fileext = ".csv")
  on.exit(unlink(c(gz_file, plain_file)), add = TRUE)

  con <- gzfile(gz_file, "w")
  write.csv(df, con, row.names = FALSE)
  close(con)
  write.csv(df, plain_file, row.names = FALSE)

  expect_equal(fread_gz(gz_file, data.table = FALSE), df)
  expect_equal(fread_gz(plain_file, data.table = FALSE), df)
})
