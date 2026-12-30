dense_embedding <- function(embedding) {
  if (
    methods::is(embedding, "sparseMatrix") &&
      prod(as.double(dim(embedding))) > 33554432
  ) {
    thisutils::log_message(
      "Sparse embedding exceeds the 256 MiB dense input budget",
      message_type = "error"
    )
  }
  as.matrix(embedding)
}

with_threads <- function(cores, expr) {
  if (
    !is.numeric(cores) ||
      length(cores) != 1L ||
      !is.finite(cores) ||
      cores < 1 ||
      cores > .Machine$integer.max ||
      cores != floor(cores)
  ) {
    thisutils::log_message(
      "{.arg cores} must be a positive integer",
      message_type = "error"
    )
  }
  previous <- openmp_info()$max_threads
  on.exit(set_thread_limit(previous), add = TRUE)
  set_thread_limit(thisutils::detect_cores(max_threads = cores))
  force(expr)
}
