#' @title Reciprocal Embedding and Affinity Learning on Manifolds
#'
#' @useDynLib realm, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importClassesFrom Matrix dgCMatrix
#'
#' @description
#' Iterative manifold learning for spatial and single-cell transcriptomics,
#' coupling unsupervised spatial calibration, damped affinity reweighting,
#' per-cell spatial gating, shrunk local affine subspaces and spectral
#' dispersion.
#'
#' @author Meng Xu (Maintainer), \email{mengxu98@qq.com}
#'
#' @source <https://mengxu98.github.io/realm/>
#'
#' @md
#' @docType package
#' @name realm-package
#' @aliases NULL
"_PACKAGE"

#' @title The logo of realm
#'
#' @description
#' The realm logo, using ASCII or Unicode characters.
#' Use [cli::ansi_strip()] to remove ANSI styling.
#'
#' @md
#' @param unicode Unicode symbols on UTF-8 platforms.
#' Default is [cli::is_utf8_output()].
#'
#' @return
#' A character vector with class `realm_logo`.
#'
#' @export
#' @examples
#' realm_logo()
realm_logo <- function(unicode = cli::is_utf8_output()) {
  logo <- c(
    "      0         1        2       3     4
         ________  ____ _/ /___ ___
        / ___/ _ \\/ __ `/ / __ `__ \\
       / /  /  __/ /_/ / / / / / / /
      /_/   \\___/\\__,_/_/_/ /_/ /_/
      5         6        7       8     9"
  )

  hexa <- c("*", ".", "o", "*", ".", "o", "*", ".", "o", "*")
  if (isTRUE(unicode)) {
    hexa <- c("*" = "\u2b22", "o" = "\u2b21", "." = ".")[hexa]
  }

  cols <- c(
    "blue",
    "cyan",
    "green",
    "yellow",
    "magenta",
    "cyan",
    "blue",
    "green",
    "yellow",
    "magenta"
  )

  col_hexa <- mapply(
    function(x, y) cli::make_ansi_style(y)(x),
    hexa,
    cols,
    SIMPLIFY = FALSE
  )

  for (i in 0:9) {
    pat <- paste0("\\b", i, "\\b")
    logo <- sub(pat, col_hexa[[i + 1L]], logo)
  }

  structure(
    cli::col_blue(logo),
    class = "realm_logo"
  )
}

#' @title Print realm logo
#'
#' @md
#' @param x A `realm_logo` object.
#' @param ... Additional parameters to other functions.
#'
#' @return Invisibly returns `x`.
#'
#' @method print realm_logo
#' @export
print.realm_logo <- function(x, ...) {
  cat(x, ..., sep = "\n")
  invisible(x)
}

.onAttach <- function(libname, pkgname) {
  if (!interactive()) {
    return(invisible())
  }
  verbose <- thisutils::get_verbose()
  if (isTRUE(verbose)) {
    version <- utils::packageVersion(pkgname)
    date <- utils::packageDate(pkgname)
    url <- utils::packageDescription(pkgname, fields = "URL")

    msg <- paste0(
      cli::col_grey(strrep("-", 60)),
      "\n",
      cli::col_blue("Version: ", version, " (", date, " update)"),
      "\n",
      cli::col_blue("Website: ", cli::style_italic(url)),
      "\n\n",
      cli::col_grey("This message can be suppressed by:"),
      "\n",
      cli::col_grey("  suppressPackageStartupMessages(library(realm))"),
      "\n",
      cli::col_grey("  or options(log_message.verbose = FALSE)"),
      "\n",
      cli::col_grey(strrep("-", 60))
    )

    packageStartupMessage(realm_logo())
    packageStartupMessage(msg)
  }
}
