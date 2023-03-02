expect_error <- function(expr, pattern, fixed = FALSE) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error), fixed = fixed))
}
