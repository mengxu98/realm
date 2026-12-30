native_fit <- function(object, coords, options, mode = 0L) {
  if (length(dim(object)) != 2L) {
    thisutils::log_message("Expected a matrix", message_type = "error")
  }
  labels <- rownames(object)
  dims <- as.integer(dim(object))
  rows <- cols <- integer()
  if (methods::is(object, "sparseMatrix")) {
    object <- Matrix::drop0(methods::as(object, "dgCMatrix"))
    if (mode == 2L) {
      object <- dense_embedding(object)
    } else {
      csr <- Matrix::t(object)
      rows <- csr@p
      cols <- csr@i
      object <- csr@x
    }
  }
  if (methods::is(object, "Matrix")) {
    object <- as.matrix(object)
  }
  storage.mode(object) <- "double"
  if (is.null(coords)) {
    xy <- matrix(numeric(), 0L, 0L)
  } else {
    xy <- t(align_coords(coords, labels))
    storage.mode(xy) <- "double"
    if (
      ncol(xy) != dims[1L] || !nrow(xy) %in% c(2L, 3L) || !all(is.finite(xy))
    ) {
      thisutils::log_message(
        "{.arg coords} must be finite with one row per observation and 2 or 3 columns",
        message_type = "error"
      )
    }
  }
  if (any(lengths(options) != 1L)) {
    thisutils::log_message(
      "Fitting options must be scalars",
      message_type = "error"
    )
  }
  flags <- intersect(
    names(options),
    c(
      "local_bandwidth",
      "adaptive_rank",
      "freeze_p",
      "update_edges",
      "update_basis",
      "use_macro",
      "warm_start",
      "check_connectivity",
      "return_graphs",
      "mixed_precision_pcg",
      "inexact_cg"
    )
  )
  for (key in flags) {
    if (!is.logical(options[[key]]) || is.na(options[[key]])) {
      thisutils::log_message(
        "{.arg {key}} must be TRUE or FALSE",
        message_type = "error"
      )
    }
  }
  numbers <- setdiff(names(options), flags)
  for (key in numbers) {
    if (!is.numeric(options[[key]])) {
      thisutils::log_message(
        "{.arg {key}} must be numeric",
        message_type = "error"
      )
    }
  }
  values <- vapply(options, as.numeric, numeric(1L))
  .Call(fit_input, mode, object, dims, rows, cols, xy, values)
}

native_graph <- function(graph, n, labels) {
  if (is.null(graph)) {
    return(NULL)
  }
  A <- methods::new(
    "dgCMatrix",
    p = graph$p,
    i = graph$i,
    x = graph$x,
    Dim = as.integer(c(n, n))
  )
  if (any(A@x == 0)) {
    A <- Matrix::drop0(A)
  }
  if (!is.null(labels)) {
    dimnames(A) <- list(labels, labels)
  }
  A
}

align_coords <- function(coords, labels) {
  ids <- if (!is.data.frame(coords) || .row_names_info(coords, 1L) > 0L) {
    rownames(coords)
  }
  if (!is.null(labels) && !is.null(ids)) {
    if (
      length(ids) != length(labels) ||
        anyNA(labels) ||
        anyNA(ids) ||
        any(!nzchar(ids)) ||
        any(!nzchar(labels)) ||
        anyDuplicated(ids) ||
        anyDuplicated(labels)
    ) {
      thisutils::log_message(
        "{.arg coords} must have unique row names matching the observations",
        message_type = "error"
      )
    }
    if (!identical(ids, labels)) {
      index <- match(labels, ids)
      if (anyNA(index)) {
        thisutils::log_message(
          "{.arg coords} row names must match the observations",
          message_type = "error"
        )
      }
      coords <- coords[index, , drop = FALSE]
    }
  }
  as.matrix(coords)
}

auto_value <- function(value, key) {
  if (
    is.character(value) &&
      length(value) == 1L &&
      !is.na(value) &&
      tolower(trimws(value)) == "auto"
  ) {
    return(-1)
  }
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value < 0 ||
      (key == "omega" && value > 1) ||
      (key == "k_spat" &&
        (value < 1 || value != floor(value) || value > .Machine$integer.max))
  ) {
    thisutils::log_message("Invalid {.arg {key}} value", message_type = "error")
  }
  value
}
