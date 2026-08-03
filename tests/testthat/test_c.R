test_that("colMax/rowMax honour na.rm", {
    m <- matrix(c(1, NA, 3, 4, 5, NA), nrow = 2)
    ## columns: (1, NA), (3, 4), (5, NA)
    expect_equal(unname(colMax(m, na.rm = TRUE)), c(1, 4, 5))
    ## which.* return the flat (global) index of the max within x
    expect_equal(unname(which.colMax(m, na.rm = TRUE)), c(1L, 4L, 5L))
    ## rows: (1, 3, 5), (NA, 4, NA)
    expect_equal(unname(rowMax(m, na.rm = TRUE)), c(5, 4))
    expect_equal(unname(which.rowMax(m, na.rm = TRUE)), c(5L, 4L))
    ## na.rm = FALSE keeps the previous behaviour (NA is rejected by .C)
    expect_error(colMax(m, na.rm = FALSE))
    ## no NA -> both settings agree
    m2 <- matrix(as.double(1:6), nrow = 2)
    expect_equal(colMax(m2, na.rm = TRUE), colMax(m2, na.rm = FALSE))
})
