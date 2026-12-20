#' @name SPOTlightModel
#' @rdname SPOTlightModel
#' @title The SPOTlightModel class
#'
#' @description \code{trainNMF()} returns a \code{SPOTlightModel}: a list with
#'   the elements \code{mod} (the NMF model: \code{w}, \code{d}, \code{h},
#'   \code{iter} and \code{tol}) and \code{topic} (the topic profile of each
#'   cell type, cell types by topics), plus a record of how it was trained.
#'   Code that uses \code{res$mod} or \code{res[["topic"]]} keeps working,
#'   and the whole object can be passed to \code{runDeconvolution()}.
#'
#' @slot .Data the list of elements, \code{mod} and \code{topic}.
#' @slot params list of training parameters and the number of cells per
#'   cell type.
#' @slot version character string, the SPOTlight version that trained the
#'   model.
#'
#' @param object a \code{SPOTlightModel}.
#'
#' @return \code{show()} prints a summary of the model and returns
#'   \code{NULL} invisibly.
#'
#' @author Marc Elosua Bayes
#'
#' @examples
#' set.seed(321)
#' sce <- mockSC(ng = 200, nc = 10, nt = 3)
#' spe <- mockSP(sce)
#' mgs <- getMGS(sce)
#' mod <- trainNMF(sce, rownames(spe), groups = sce$type, mgs = mgs,
#'     group_id = "type", verbose = FALSE)
#' mod
#' dim(mod$topic)
#' res <- runDeconvolution(spe, mod, verbose = FALSE)
#'
#' @aliases SPOTlightModel-class show,SPOTlightModel-method
#' @importFrom methods setClass setValidity setMethod new show validObject
#' @importFrom utils packageVersion
#' @exportClass SPOTlightModel
setClass("SPOTlightModel",
    contains = "list",
    slots = c(params = "list", version = "character"))

setValidity("SPOTlightModel", function(object) {
    msg <- NULL
    if (!all(c("mod", "topic") %in% names(object)))
        return("a SPOTlightModel needs the elements 'mod' and 'topic'")
    mod <- object$mod
    topic <- object$topic
    if (!is.list(mod) || !all(c("w", "d", "h") %in% names(mod)))
        msg <- c(msg, "'mod' must be a list with elements w, d and h")
    if (!is.matrix(topic))
        msg <- c(msg, "'topic' must be a matrix")
    if (is.null(msg) && ncol(topic) != nrow(mod$h))
        msg <- c(msg, "'topic' must have one column per topic of 'mod'")
    if (is.null(msg) && ncol(mod$w) != nrow(mod$h))
        msg <- c(msg, "'mod$w' and 'mod$h' must have the same topics")
    if (length(object@version) > 1)
        msg <- c(msg, "'version' must be a single string")
    if (is.null(msg)) TRUE else msg
})

#' @rdname SPOTlightModel
#' @export
setMethod("show", "SPOTlightModel", function(object) {
    mod <- object$mod
    n <- object@params$n_cells
    cat(sprintf("SPOTlightModel: NMF of %d genes x %d cells, %d topics\n",
        nrow(mod$w), ncol(mod$h), ncol(mod$w)))
    types <- rownames(object$topic)
    if (!is.null(n))
        types <- sprintf("%s (%d)", names(n), as.integer(n))
    cat("cell types (cells):", .wrap_names(types), "\n")
    if (!is.null(mod$iter))
        cat(sprintf("%s in %d iterations (tolerance %.1e)\n",
            if (isTRUE(mod$tol <= object@params$tol)) "converged"
            else "not converged", mod$iter, mod$tol))
    if (length(object@version))
        cat("trained with SPOTlight", object@version, "\n")
    cat("elements: mod (", toString(names(mod)), "), topic\n", sep = "")
    invisible(NULL)
})

# Up to 'n' names, then how many more
.wrap_names <- function(x, n = 6) {
    if (length(x) <= n)
        return(toString(x))
    paste0(toString(x[seq_len(n)]), ", ... (", length(x) - n, " more)")
}

# Build a SPOTlightModel from the NMF fit and topic profiles
.SPOTlightModel <- function(mod, topic, params = list()) {
    new("SPOTlightModel", list(mod = mod, topic = topic),
        params = params,
        version = as.character(packageVersion("SPOTlight")))
}
