#' Functions moved to the voipred package
#'
#' The value-of-information functions \code{evpi_val()},
#' \code{mu_max_trunc_bvn()} and \code{calc_NB_moments()} have moved to the
#' voipred package
#' (\url{https://amirfarahmand0.github.io/voipred/}).
#'
#' @param ... Ignored.
#' @name predtools-defunct
#' @aliases evpi_val mu_max_trunc_bvn calc_NB_moments
#' @keywords internal
NULL

voi_moved <- function(name) {
  .Defunct(msg = paste0(
    name, "() has moved to the voipred package: ",
    "https://amirfarahmand0.github.io/voipred/"))
}

#' @rdname predtools-defunct
#' @export
evpi_val <- function(...) voi_moved("evpi_val")

#' @rdname predtools-defunct
#' @export
mu_max_trunc_bvn <- function(...) voi_moved("mu_max_trunc_bvn")

#' @rdname predtools-defunct
#' @export
calc_NB_moments <- function(...) voi_moved("calc_NB_moments")
