# Sums of variable names ---------------------------------------------------
#
# terms() needs a time that grows faster than linearly with the number of
# terms (about 20 s for 7000 terms), and its result has a matrix with one row
# and one column per term. If the right-hand side of a formula is only a sum of
# variable names, the functions below give the same results without terms().

# For each string of `x`: whether it is the term label of one variable, that
# is, a syntactic name, or another name in backticks. `FALSE` for a name with
# characters that have a meaning in term labels (for example `:` or `|`), and
# for `.` and `...`.
is_name_label <- function(x) {
  is_syntactic <- function(nms) nms == make.names(nms)
  out <- is_syntactic(x) & !grepl("^[.]+[0-9]*$", x)
  todo <- which(!out & grepl("^`[[:alnum:]._ -]+`$", x))
  out[todo] <- !is_syntactic(unquote_names(x[todo]))
  return(out)
}

# The term labels of `formula` if its right-hand side is a sum of variable
# names, in the order of terms(). `NULL` in other cases: no variable, any other
# term, a removed intercept, or the response as a predictor. An explicit
# intercept (`1 + x`) is allowed.
plain_sum_labels <- function(formula) {
  if (!is.call(formula) || !identical(formula[[1L]], as.name("~"))) {
    return(NULL)
  }
  # A loop, as in split_plus():
  nms <- character()
  stack <- list(formula[[length(formula)]])
  top <- 1L
  plus <- as.name("+")
  while (top > 0L) {
    e <- stack[[top]]
    top <- top - 1L
    while (is.call(e) && identical(e[[1L]], plus) && length(e) == 3L) {
      top <- top + 1L
      stack[top] <- list(e[[3L]])
      e <- e[[2L]]
    }
    if (is.name(e)) {
      nms[length(nms) + 1L] <- as.character(e)
    } else if (!identical(e, 1)) {
      return(NULL)
    }
  }
  nms <- unique(nms)
  if (length(nms) == 0 ||
      (length(formula) == 3L && is.name(formula[[2L]]) &&
       as.character(formula[[2L]]) %in% nms)) {
    return(NULL)
  }
  quoted <- nms != make.names(nms)
  nms[quoted] <- paste0("`", nms[quoted], "`")
  if (!all(is_name_label(nms))) {
    return(NULL)
  }
  return(nms)
}

# `update(formula, <response> ~ .)`, where `response` is a string.
update_response <- function(formula, response) {
  labels <- plain_sum_labels(formula)
  if (is.null(labels) || response %in% labels) {
    return(update(formula, paste(response, "~ .")))
  }
  # (the same nesting of the `+` calls as from update())
  vars <- lapply(unquote_names(labels), as.name)
  rhs <- vars[[1]]
  for (v in vars[-1]) {
    rhs <- as.call(list(as.name("+"), rhs, v))
  }
  return(stats::formula(as.call(list(as.name("~"), str2lang(response), rhs)),
                        env = environment(formula)))
}

# Whether `formula` has a `|` or `||` anywhere (for example in a group term).
has_bar <- function(formula) {
  return(any(c("|", "||") %in% all.names(formula)))
}

## This function splits the given formula in response (left) and predictors
## (right).
## @param formula Formula object that specifies a model.
## @return a list containing the plain linear terms, interaction terms, group
##   terms, response and a boolean global intercept indicating whether the
##   intercept is included or not.
extract_terms_response <- function(formula, call = rlang::caller_env()) {
  # The result depends only on the expression of `formula` (not on its
  # environment):
  key <- c(class(formula), deparse(formula, width.cutoff = 500L))
  cached_by_strings("extract_terms_response", key, function() {
    extract_terms_response_uncached(formula, call = call)
  })
}

extract_terms_response_uncached <- function(formula,
                                            call = rlang::caller_env()) {
  labels_plain <- plain_sum_labels(formula)
  if (!is.null(labels_plain)) {
    return(list(
      individual_terms = labels_plain,
      interaction_terms = character(),
      additive_terms = character(),
      group_terms = character(),
      response = extract_response(
        if (length(formula) == 3L) as.list(formula)[2L] else NA
      ),
      global_intercept = TRUE,
      offset_terms = NULL
    ))
  }
  tt <- terms(formula)
  terms_ <- attr(tt, "term.labels")
  ## when converting the terms_ to a list the first element is
  ## "list" itself, so we remove it
  allterms_ <- as.list(attr(tt, "variables")[-1])
  response <- attr(tt, "response")
  global_intercept <- attr(tt, "intercept") == 1
  offs_attr <- attr(tt, "offset")

  if (response) {
    response <- allterms_[response]
  } else {
    response <- NA
  }

  if (length(offs_attr)) {
    offset_terms <- sapply(allterms_[offs_attr], deparse)
  } else {
    offset_terms <- NULL
  }

  # A smooth term with a namespace would count as an interaction (the `:`):
  for (trm in grep("::", terms_, fixed = TRUE, value = TRUE)) {
    if (length(called_funs(str2lang(trm),
                           c(smooth_funs, smooth_funs_excluded),
                           ns = TRUE)) > 0) {
      rlang::abort(paste0(
        "Smooth terms with a namespace are not supported (term `", trm,
        "`). Write s() or t2() without the namespace."
      ), call = call)
    }
  }
  hier <- grepl("\\|", terms_)
  int <- grepl(":", terms_)
  group_terms <- terms_[hier]
  group_terms <- parse_group_terms(group_terms, call = call)
  interaction_terms <- terms_[int & !hier]
  individual_terms <- terms_[!hier & !int]
  additive_terms <- parse_additive_terms(individual_terms, call = call)
  individual_terms <- setdiff(individual_terms, additive_terms)

  response <- extract_response(response)
  return(nlist(
    individual_terms,
    interaction_terms,
    additive_terms,
    group_terms,
    response,
    global_intercept,
    offset_terms
  ))
}

expand_formula <- function(formula, data) {
  if (!is.null(plain_sum_labels(formula))) {
    # (without other attributes and classes, as from terms())
    env <- environment(formula) %||% globalenv()
    attributes(formula) <- NULL
    return(stats::formula(formula, env = env))
  }
  return(formula(terms(formula, data = data)))
}

# The functions of smooth terms, the arguments that they can have apart from
# the predictors, and the allowed values of argument `bs`. The span of each of
# these bases contains the linear functions of the predictors (see
# smooth_covered_terms()), and brms gives each of them unpenalized columns
# (see smooth_targets_brms()). The basis "fs" (a factor smooth) is allowed in
# s() apart from these (see check_smooth_call()); it penalizes the effects of
# each level, also the linear ones.
smooth_funs <- c("s", "t2")
# The smooth functions of mgcv that projpred does not support:
smooth_funs_excluded <- c("te", "ti")
smooth_arg_nms <- c("k", "bs", "by")
smooth_bs_allowed <- c("tp", "cr", "ps")

# Whether the expression `e` is a call to s() or t2().
is_smooth_call <- function(e) {
  is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% smooth_funs
}

# The functions from `funs` (a character vector) that the expression `expr`
# calls, at any depth. With `ns = TRUE`, only the calls with a namespace count
# (for example `mgcv::s()`), otherwise only the calls without one. Text inside
# a string is not a call.
called_funs <- function(expr, funs, ns = FALSE) {
  # A loop with a stack of calls, not recursion (see has_mo_call()):
  found <- character()
  stack <- if (is.call(expr)) list(expr) else list()
  while (length(stack) > 0L) {
    e <- stack[[length(stack)]]
    stack[[length(stack)]] <- NULL
    fn <- e[[1L]]
    has_ns <- is.call(fn) && length(fn) == 3L && is.name(fn[[1L]]) &&
      as.character(fn[[1L]]) %in% c("::", ":::")
    if (has_ns) {
      fn <- fn[[3L]]
    }
    if (has_ns == ns && is.name(fn) && as.character(fn) %in% funs) {
      found <- c(found, as.character(fn))
    }
    # The function can be a call itself, as in `f(s(x))(y)`:
    args <- c(as.list(e)[-1L], if (!has_ns && is.call(fn)) list(fn))
    stack <- c(stack, args[vapply(args, is.call, logical(1))])
  }
  return(unique(found))
}

# The parts of the smooth term `smooth` (a string, for example
# "s(x, z, k = 5)", or a call): the function name `fun`, the predictors
# `preds` (the unnamed arguments, as expressions) and the other arguments
# `args` (a named list of expressions).
smooth_term_info <- function(smooth) {
  cl <- if (is.character(smooth)) str2lang(smooth) else smooth
  args <- as.list(cl)[-1]
  is_named <- nzchar(names(args) %||% rep("", length(args)))
  return(list(fun = deparse_combine(cl[[1]]), preds = unname(args[!is_named]),
              args = args[is_named]))
}

# Returns the predictors of a smooth term (its unnamed arguments), for example
# c("x", "z") for "s(x, z, k = 5)".
smooth_args <- function(smooth) {
  preds <- smooth_term_info(smooth)$preds
  return(vapply(preds, deparse_combine, character(1)))
}

# Returns the `by` variable of a smooth term (for example "id" for
# "s(x, by = id)", with backticks for a non-syntactic name), or `NULL` if the
# term has no argument `by`.
smooth_by <- function(smooth) {
  by <- smooth_term_info(smooth)$args[["by"]]
  if (is.null(by)) {
    return(NULL)
  }
  return(paste(deparse(by, backtick = TRUE), collapse = " "))
}

# Whether `smooth` (a string or a call) is a factor smooth, an s() term with
# `bs = "fs"` (for example "s(x, id, bs = \"fs\")").
smooth_is_fs <- function(smooth) {
  info <- smooth_term_info(smooth)
  return(info$fun == "s" && identical(info$args[["bs"]], "fs"))
}

# The factor of the factor smooth `smooth` (its last predictor, with backticks
# for a non-syntactic name), or `NULL` if `smooth` is not a factor smooth.
smooth_fs_factor <- function(smooth) {
  if (!smooth_is_fs(smooth)) {
    return(NULL)
  }
  preds <- smooth_term_info(smooth)$preds
  return(paste(deparse(preds[[length(preds)]], backtick = TRUE),
               collapse = " "))
}

# The predictors of a smooth term that are also linear search terms (see
# split_formula()): all predictors, except the factor of a factor smooth (the
# smooth has penalized effects for the levels, as a group-level term).
smooth_lin_preds <- function(smooth) {
  preds <- smooth_args(smooth)
  if (smooth_is_fs(smooth)) {
    preds <- preds[-length(preds)]
  }
  return(preds)
}

# The smallest value of argument `k` that mgcv does not change, for basis `bs`
# of a smooth term with function `fun` and `n_preds` predictors. For
# `fun = "t2"`, this is the value for one margin.
smooth_k_min <- function(fun, bs, n_preds) {
  if (fun == "s" && bs == "tp") {
    # The dimension of the null space of the penalty, plus 1 (the default
    # order `m` of the penalty is the smallest one with 2 * m > n_preds + 1):
    m <- (n_preds + 1L) %/% 2L + 1L
    return(choose(m + n_preds - 1L, n_preds) + 1)
  }
  return(unname(c(tp = 3, cr = 3, ps = 4)[bs]))
}

# The value of the argument `e` of a smooth term (an expression) if `e` is a
# literal for which `is_type()` is `TRUE` or, with `allow_c`, a call to c()
# with such literals as unnamed arguments. Otherwise `NULL`.
smooth_arg_literal <- function(e, is_type, allow_c) {
  is_lit <- function(x) !is.language(x) && is_type(x) && length(x) == 1
  if (is_lit(e)) {
    return(e)
  }
  if (allow_c && is.call(e) && identical(e[[1]], as.name("c")) &&
      length(e) > 1 && is.null(names(e)) &&
      all(vapply(as.list(e)[-1], is_lit, logical(1)))) {
    return(unlist(as.list(e)[-1]))
  }
  return(NULL)
}

# Checks the smooth term `cl` (a call to s() or t2()): stops for arguments
# that projpred does not allow (see `?init_refmodel`).
check_smooth_call <- function(cl, call = rlang::caller_env()) {
  info <- smooth_term_info(cl)
  trm <- paste0("`", deparse_combine(cl), "`")
  allowed <- paste(
    "In s() and t2() terms, only the arguments `k`, `bs` and `by` are",
    "allowed apart from the predictors."
  )
  n_preds <- length(info$preds)
  nms_bad <- setdiff(names(info$args), smooth_arg_nms)
  if (length(nms_bad) > 0) {
    rlang::abort(paste0(
      allowed, " The term ", trm, " has the argument(s) ",
      paste0("`", nms_bad, "`", collapse = ", "), "."
    ), call = call)
  }
  if (anyDuplicated(names(info$args))) {
    rlang::abort(paste0(
      "The term ", trm, " has an argument more than once."
    ), call = call)
  }
  if (n_preds == 0) {
    rlang::abort(paste0("The term ", trm, " has no predictor."), call = call)
  }
  if (!all(vapply(info$preds, is.language, logical(1)))) {
    rlang::abort(paste0(
      allowed, " The term ", trm, " has an unnamed argument that is not a ",
      "predictor. Arguments `k` and `bs` need their names."
    ), call = call)
  }
  if (any(vapply(info$preds, has_named_smooth_arg, logical(1),
                 in_smooth = TRUE))) {
    rlang::abort(paste0(
      allowed, " The term ", trm, " has a call with a named argument as a ",
      "predictor."
    ), call = call)
  }
  by <- info$args[["by"]]
  if (!is.null(by)) {
    if (!is.name(by)) {
      rlang::abort(paste0(
        "In the term ", trm, ", argument `by` must be the name of a ",
        "factor variable, not another expression."
      ), call = call)
    }
    if (as.character(by) %in%
        unquote_names(vapply(info$preds, deparse_combine, character(1)))) {
      rlang::abort(paste0(
        "In the term ", trm, ", the `by` variable must not be a ",
        "predictor of the term."
      ), call = call)
    }
  }
  is_t2 <- info$fun == "t2"
  # The number of values that an argument can have:
  n_ok <- if (is_t2) c(1L, n_preds) else 1L
  n_hint <- if (is_t2 && n_preds > 1) {
    paste0(" (or, with `c()`, one value for each of the ", n_preds,
           " predictors)")
  } else {
    ""
  }
  bs <- if (is_t2) "cr" else "tp"
  if (smooth_is_fs(cl)) {
    # A factor smooth: the factor is the last predictor (see
    # check_smooth_by_data()); the smooth of each level has the default basis
    # "tp" of the other predictors.
    if (n_preds < 2) {
      rlang::abort(paste0(
        "In the term ", trm, ", the basis \"fs\" needs a numeric ",
        "predictor and a factor as the last predictor."
      ), call = call)
    }
    if (!is.null(by)) {
      rlang::abort(paste0(
        "In the term ", trm, ", the basis \"fs\" does not allow argument ",
        "`by`."
      ), call = call)
    }
    n_preds <- n_preds - 1L
    bs <- "tp"
  } else if (!is.null(info$args[["bs"]])) {
    bs <- smooth_arg_literal(info$args[["bs"]], is.character, allow_c = is_t2)
    if (is.null(bs) || !length(bs) %in% n_ok ||
        !all(bs %in% smooth_bs_allowed)) {
      rlang::abort(paste0(
        "In the term ", trm, ", argument `bs` must be one of the strings ",
        paste0("\"", smooth_bs_allowed, "\"", collapse = ", "),
        if (!is_t2) " (or \"fs\" for a factor smooth)", n_hint,
        ", not a variable or another expression."
      ), call = call)
    }
    if (!is_t2 && bs != "tp" && n_preds > 1) {
      rlang::abort(paste0(
        "In the term ", trm, ", the basis \"", bs, "\" needs a single ",
        "predictor."
      ), call = call)
    }
  }
  if (!is.null(info$args[["k"]])) {
    k <- smooth_arg_literal(info$args[["k"]], is.numeric, allow_c = is_t2)
    k_min <- vapply(bs, smooth_k_min, numeric(1), fun = info$fun,
                    n_preds = n_preds)
    # `k` and `k_min` have length 1 or `n_preds`:
    if (is.null(k) || !length(k) %in% n_ok ||
        !all(is.finite(k) & k == round(k)) || any(k < k_min)) {
      rlang::abort(paste0(
        "In the term ", trm, ", argument `k` must be a whole number of at ",
        "least ", paste(unique(k_min), collapse = " or "), " for the ",
        "basis ", paste0("\"", unique(bs), "\"", collapse = " or "),
        n_hint, ", not a variable or another expression."
      ), call = call)
    }
  }
  return(invisible(TRUE))
}

# Names without backticks, as smooth_args() gives them.
unquote_names <- function(nms) {
  gsub("`", "", nms, fixed = TRUE)
}

# Returns the linear terms of `formula` that are also a predictor of a smooth
# term or (in a formula with an intercept) the variable of a mo() term, for
# example `x` next to `s(x)`, `s(x, k = 5)` or `mo(x)`. With the bases that
# projpred allows (`smooth_bs_allowed`), the smooth term contains the linear
# term, and the intercept and the columns of `mo(x)` span the linear term, so
# the coefficient of the linear term is not identifiable. A factor smooth
# covers only the main effect of its factor (see smooth_covered_preds()).
# Interaction terms (such as `x:z` next to `t2(x, z)` or next to `mo(x):z`)
# are not checked.
smooth_covered_terms <- function(formula) {
  terms <- extract_terms_response(formula)
  linear <- terms$individual_terms
  covered <- unlist(lapply(terms$additive_terms, smooth_covered_preds))
  if (isTRUE(terms$global_intercept)) {
    covered <- c(covered, mo_term_vars(linear))
  }
  return(linear[linear %in% unique(covered)])
}

# The predictors of the smooth term `smooth` whose linear terms the smooth term
# contains (see smooth_covered_terms()). A factor smooth contains the main
# effect of its factor, but its slopes are penalized for each level, so the
# linear terms of its other predictors stay.
smooth_covered_preds <- function(smooth) {
  if (smooth_is_fs(smooth)) {
    preds <- smooth_args(smooth)
    return(preds[length(preds)])
  }
  return(smooth_args(smooth))
}

remove_duplicates <- function(formula) {
  dups <- smooth_covered_terms(formula)
  if (length(dups) > 0) {
    update(formula, as.formula(paste0(
      ". ~ . - ",
      paste(dups, collapse = " - ")
    )))
  } else {
    formula
  }
}

## At any point inside projpred, the response can be a single object or instead
## it can represent multiple outputs. In this function we recover the response/s
## as a character vector so we can index the dataframe.
## @param response The response as retrieved from the formula object.
## @return the response as a character vector.
extract_response <- function(response) {
  if (length(response) > 1) {
    stop("Object `response` must not have length greater than 1.")
  }
  response_name_ch <- as.character(response[[1]])
  if ("cbind" %in% response_name_ch) {
    ## remove cbind
    response_name_ch <- response_name_ch[-which(response_name_ch == "cbind")]
  } else {
    response_name_ch <- as.character(response)
  }
  return(response_name_ch)
}

# Parse group terms
#
# @param group_terms Character vector of group terms, but as extracted by
#   labels(terms()), i.e., lacking the surrounding parentheses.
#
# @return Character vector of parsed group terms, but as extracted by
#   labels(terms()), i.e., lacking the surrounding parentheses.
parse_group_terms <- function(group_terms, call = rlang::caller_env()) {
  # A term has one `|` or one `||` (uncorrelated group-level effects):
  is_dbl <- is_dbl_bar(group_terms)
  parts <- strsplit(sub("||", "|", group_terms, fixed = TRUE), "\\|")
  has_call <- vapply(parts, function(grp_trm_split) {
    if (length(grp_trm_split) != 2) {
      rlang::abort(paste0(
        "projpred does not support group terms with more than one `|` ",
        "character (except for `||` and for `(<terms> |<ID>| <group>)` in ",
        "the reference model formula) or a `|` inside a function call."
      ), call = call)
    }
    grepl("\\(", grp_trm_split[2])
  }, logical(1))
  if (any(has_call)) {
    rlang::abort(paste0(
      "Function calls on the right-hand side of a group-term `|` ",
      "character are not allowed."
    ), call = call)
  }
  grp_fctrs <- trimws(vapply(parts, "[", character(1), 2))
  grp_fctrs_mixed <- intersect(grp_fctrs[is_dbl], grp_fctrs[!is_dbl])
  if (length(grp_fctrs_mixed) > 0) {
    rlang::abort(paste0(
      "projpred does not support group terms with `|` and group terms with ",
      "`||` for the same grouping factor (",
      paste0("`", grp_fctrs_mixed, "`", collapse = ", "), "). If the ",
      "group-level effects of a grouping factor are uncorrelated in the ",
      "reference model, write all its group terms with `||`."
    ), call = call)
  }
  return(group_terms)
}

# Whether a group term (a term label or a term in parentheses) has `||`
# (uncorrelated group-level effects).
is_dbl_bar <- function(group_terms) {
  grepl("||", group_terms, fixed = TRUE)
}

# Remove the correlation IDs of brms group terms: `(<terms> |<ID>| <group>)`
# becomes `(<terms> | <group>)`. R parses `a |id| g` as `(a | id) | g`. Only
# the `+`, `-` and `(` calls of the right-hand side are searched, so a `|`
# inside another call (for example `I(a | b | c)`) does not change. With
# `verbose = TRUE`, a message names the removed IDs. The output is a list with
# the new `formula` and `grp_fctrs_shared_id`, the grouping factors with more
# than one term, all with the same ID (brms correlates these terms).
rm_group_ids <- function(formula, verbose = TRUE) {
  if (!has_bar(formula)) {
    return(list(formula = formula, grp_fctrs_shared_id = character(),
                grp_fctrs_some_id = character()))
  }
  ids <- character()
  fctrs <- character()
  # As in the term labels of terms(): one string, with backticks:
  dprs <- function(x) {
    paste(deparse(x, width.cutoff = 500L, backtick = TRUE), collapse = " ")
  }
  rm_id <- function(e) {
    if (!is.call(e)) {
      return(e)
    }
    if (identical(e[[1]], as.name("|")) && length(e) == 3 &&
        is.call(e[[2]]) && identical(e[[2]][[1]], as.name("|")) &&
        length(e[[2]]) == 3) {
      ids <<- c(ids, dprs(e[[2]][[3]]))
      fctrs <<- c(fctrs, dprs(e[[3]]))
      e[[2]] <- e[[2]][[2]]
      return(e)
    }
    if (identical(e[[1]], as.name("|")) && length(e) == 3) {
      # A group term without an ID:
      ids <<- c(ids, "")
      fctrs <<- c(fctrs, dprs(e[[3]]))
      return(e)
    }
    if (as.character(e[[1]])[1] %in% c("+", "-", "(")) {
      for (i in seq_along(e)[-1]) {
        e[[i]] <- rm_id(e[[i]])
      }
    }
    return(e)
  }
  formula[[length(formula)]] <- rm_id(formula[[length(formula)]])
  if (any(nzchar(ids)) && verbose) {
    message("Removing the correlation ID(s) ",
            paste0("`", unique(ids[nzchar(ids)]), "`", collapse = ", "),
            " from the group terms of the reference model formula. The ",
            "submodels contain only the predictor of the response, so they ",
            "do not have correlations with the group terms of other ",
            "responses or distributional parameters.")
  }
  # The grouping factors with more than one term, all with the same ID:
  shared <- vapply(split(ids, fctrs), function(ids_f) {
    length(ids_f) > 1 && all(nzchar(ids_f)) && length(unique(ids_f)) == 1
  }, logical(1))
  # The grouping factors with an ID that at least two of their terms have, so
  # that some of their terms are correlated:
  some <- vapply(split(ids, fctrs), function(ids_f) {
    anyDuplicated(ids_f[nzchar(ids_f)]) > 0
  }, logical(1))
  return(list(formula = formula,
              grp_fctrs_shared_id = names(shared)[shared],
              grp_fctrs_some_id = names(some)[some]))
}

# The grouping factors that have more than one group term. `group_terms` as in
# parse_group_terms().
grp_fctrs_multi <- function(group_terms) {
  grp_fctrs <- trimws(sub("^.*\\|", "", group_terms))
  return(unique(grp_fctrs[duplicated(grp_fctrs)]))
}

# The `|` group terms of `formula` (without `.`) as a data frame: the term
# label, its left-hand side and its grouping factor.
bar_terms <- function(formula, dbl = FALSE) {
  labs <- join_lines(attr(terms(formula), "term.labels"))
  labs <- labs[grepl("|", labs, fixed = TRUE) & is_dbl_bar(labs) == dbl]
  parts <- strsplit(labs, if (dbl) "||" else "|", fixed = TRUE)
  is_ok <- lengths(parts) == 2
  parts <- parts[is_ok]
  return(data.frame(
    label = labs[is_ok],
    lhs = trimws(vapply(parts, "[", character(1), 1)),
    fctr = trimws(vapply(parts, "[", character(1), 2)),
    stringsAsFactors = FALSE
  ))
}

# Several `|` group terms of one grouping factor are uncorrelated with each
# other. If each of these terms has one group-level effect (the intercept, or
# one term without the intercept), `formula` (without `.`) gets `||` terms for
# them (see merge_dbl_bar_terms()), for example `(x || g)` for
# `(1 | g) + (0 + x | g)`. The `||` terms of the same grouping factor are
# merged into these, also without a `|` term, for example `(x || g)` for
# `(1 || g) + (0 + x || g)`. Other terms do not change. Some terms of the
# grouping factors `grp_fctrs_corr` (element `grp_fctrs_some_id` of
# rm_group_ids()) are correlated, so these do not change. `dummies` as in
# dbl_bar_dummies_brms(). With `data` (for a brms reference model), a `|` term
# has one group-level effect only if its model matrix in `data` has one column:
# in a `||` term, brms would give the columns of a factor uncorrelated
# group-level effects.
norm_group_bars <- function(formula, grp_fctrs_corr = character(),
                            dummies = NULL, data = NULL) {
  if (!has_bar(formula)) {
    return(formula)
  }
  bars <- bar_terms(formula)
  bars_dbl <- bar_terms(formula, dbl = TRUE)
  grp_fctrs <- unique(c(bars$fctr, bars_dbl$fctr))
  for (grp_fctr in setdiff(grp_fctrs, grp_fctrs_corr)) {
    bars_g <- rbind(bars_dbl[bars_dbl$fctr == grp_fctr, , drop = FALSE],
                    bars[bars$fctr == grp_fctr, , drop = FALSE])
    if (nrow(bars_g) < 2) {
      next
    }
    is_dbl <- is_dbl_bar(bars_g$label)
    is_single <- vapply(seq_len(nrow(bars_g)), function(k) {
      lhs <- bars_g$lhs[k]
      if (is_dbl[k]) {
        return(TRUE)
      }
      info <- grp_lhs_info(lhs)
      if (length(info$labels) + info$intercept != 1) {
        return(FALSE)
      }
      if (is.null(data)) {
        return(TRUE)
      }
      ncol(stats::model.matrix(
        stats::as.formula(paste("~", lhs), env = environment(formula)),
        data = data
      )) == 1
    }, logical(1))
    if (!all(is_single)) {
      next
    }
    terms_new <- merge_dbl_bar_terms(bars_g$lhs, grp_fctr, dummies = dummies)
    if (length(terms_new) == nrow(bars_g) && all(is_dbl)) {
      next
    }
    formula <- update(formula, paste0(
      ". ~ . - ", paste0("(", bars_g$label, ")", collapse = " - "), " + ",
      paste(terms_new, collapse = " + ")
    ))
  }
  return(formula)
}

# brms models all coefficients of a `||` group term as uncorrelated: each
# column of the model matrix of its left-hand side has its own group-level SD.
# The submodel fits of projpred have one `|` term per term of the left-hand
# side (see expand_dbl_bars()), so the columns of a factor would be correlated.
# For the `||` terms of `formula` (without `.`), this function gives the
# factors (also character and logical variables) of the left-hand sides whose
# columns in `data` are indicators of their levels (treatment contrasts). The
# output is a list with one element per such factor, with the name
# `<term label> || <grouping factor>`. Each element has the expressions (as
# strings) of the indicator columns, for example `as.numeric(f == "b")`: `full`
# for all levels, `contr` for the columns of the contrasts (`NULL` if these are
# not indicators), and `ref_full`, which is `TRUE` if the `||` term of the
# reference model has the columns `full`. expand_dbl_bars() writes one `|` term
# per expression. As in brms, the columns follow the `||` term as written (see
# dbl_bar_full()): with the group-level intercept, the first level has no
# column. Another term with more than one column (for example an ordered
# factor, an expression such as `factor(x)` or an interaction with a factor)
# stops.
dbl_bar_dummies_brms <- function(formula, data,
                                 call = rlang::caller_env()) {
  bars <- bar_terms(formula, dbl = TRUE)
  dummies <- list()
  for (i in seq_len(nrow(bars))) {
    fml_lhs <- stats::as.formula(paste("~", bars$lhs[i]),
                                 env = environment(formula))
    mm <- stats::model.matrix(fml_lhs, data = data)
    labs <- join_lines(attr(terms(fml_lhs), "term.labels"))
    for (j in seq_along(labs)) {
      lab_expr <- str2lang(labs[j])
      mm_j <- mm[, attr(mm, "assign") == j, drop = FALSE]
      x <- if (is.name(lab_expr)) data[[as.character(lab_expr)]] else NULL
      if (!(is.factor(x) || is.character(x) || is.logical(x))) {
        # Not a variable with levels, so the term must have one column. The
        # check is without the intercept: with it, an expression that gives a
        # factor with two levels (for example `factor(x)`) has one column.
        n_cols <- ncol(stats::model.matrix(
          stats::as.formula(paste("~ 0 +", labs[j]),
                            env = environment(formula)),
          data = data
        ))
        if (n_cols > 1) {
          stop_dbl_bar_cols(bars$label[i], labs[j], call = call)
        }
        next
      }
      lvls <- if (is.factor(x)) levels(x) else as.character(unique(x))
      exprs <- lvl_exprs(mm_j, x, lvls, lab_expr)
      if (is.null(exprs)) {
        stop_dbl_bar_cols(bars$label[i], labs[j], call = call)
      }
      mm_lab <- function(fml_txt) {
        mm_l <- stats::model.matrix(
          stats::as.formula(fml_txt, env = environment(formula)), data = data
        )
        mm_l[, attr(mm_l, "assign") == 1, drop = FALSE]
      }
      full <- lvl_exprs(mm_lab(paste("~ 0 +", labs[j])), x, lvls, lab_expr)
      ref_full <- length(exprs) == length(full)
      contr <- if (ref_full) {
        lvl_exprs(mm_lab(paste("~", labs[j])), x, lvls, lab_expr)
      } else {
        exprs
      }
      dummies[[paste0(labs[j], " || ", bars$fctr[i])]] <- list(
        full = full, contr = contr, ref_full = ref_full
      )
    }
  }
  return(dummies)
}

# The expressions (as strings) of the indicator columns `mm_cols` of the
# levels `lvls` of the variable `x` with the expression `lab_expr`, for
# example `as.numeric(f == "b")`. `NULL` if a column is not the indicator of
# one level.
lvl_exprs <- function(mm_cols, x, lvls, lab_expr) {
  exprs <- lapply(seq_len(ncol(mm_cols)), function(k) {
    is_lvl <- vapply(lvls, function(lvl) {
      all(mm_cols[, k] == as.numeric(as.character(x) == lvl))
    }, logical(1))
    if (sum(is_lvl) != 1) {
      return(NULL)
    }
    paste(deparse(
      call("as.numeric", call("==", lab_expr, lvls[is_lvl])),
      width.cutoff = 500L, backtick = TRUE
    ), collapse = " ")
  })
  if (any(vapply(exprs, is.null, logical(1)))) {
    return(NULL)
  }
  return(unlist(exprs))
}

# The factors of `dummies` (see dbl_bar_dummies_brms()) in the left-hand side
# `lhs` (a string or an expression) of a `||` group term of grouping factor
# `grp_fctr`, as a logical vector with the names of `dummies`. `TRUE` means
# that the factor has the indicator columns of all levels (element `full`),
# `FALSE` that it has those of its contrasts (element `contr`). As in
# stats::model.matrix(), only the first factor of a left-hand side without the
# intercept has the columns of all levels.
dbl_bar_full <- function(lhs, grp_fctr, dummies) {
  info <- grp_lhs_info(lhs)
  keys <- paste0(info$labels, " || ", grp_fctr)
  keys <- keys[keys %in% names(dummies)]
  return(setNames(!info$intercept & seq_along(keys) == 1, keys))
}

stop_dbl_bar_cols <- function(grp_trm, lab, call) {
  rlang::abort(paste0(
    "In the group term `(", grp_trm, ")`, the term `", lab, "` has more than ",
    "one coefficient and is not a factor variable with treatment contrasts. ",
    "For such ",
    "a term, projpred does not support `||` in a brms reference model: brms ",
    "models all coefficients of a `||` group term as uncorrelated, but the ",
    "submodels of projpred would have correlations between the coefficients ",
    "of `", lab, "`."
  ), call = call)
}

# The coefficient names of the group-level terms of a submodel fit (empty for
# a fit without such names).
fit_grp_cnms <- function(fit) {
  if (inherits(fit, "merMod")) {
    return(unlist(fit@cnms, use.names = FALSE))
  }
  if (inherits(fit, "gamm4")) {
    return(unlist(fit$mer@cnms, use.names = FALSE))
  }
  if (inherits(fit, "clmm")) {
    return(unlist(lapply(ordinal::VarCorr(fit), rownames), use.names = FALSE))
  }
  return(character())
}

# Stops if `newdata` has a value of a factor of `dummies` (see
# dbl_bar_dummies_brms()) that the data `data` of the reference model do not
# have, and the submodel fits `fits` (one fit per projected draw) have an
# indicator column of that factor. All indicator columns are zero for such a
# value, so the predictions would use the group-level effects of another
# level, or none.
check_dbl_bar_levels <- function(fits, newdata, data, dummies) {
  if (length(dummies) == 0 || !is.list(fits) || length(fits) == 0) {
    return(invisible(NULL))
  }
  cnms <- fit_grp_cnms(fits[[1]])
  for (key in names(dummies)) {
    if (!any(dummies[[key]]$full %in% cnms)) {
      next
    }
    v <- as.character(str2lang(sub(" \\|\\| .*$", "", key)))
    if (!v %in% names(newdata) || !v %in% names(data)) {
      next
    }
    vals_new <- setdiff(unique(as.character(newdata[[v]])),
                        unique(as.character(data[[v]])))
    if (length(vals_new) > 0) {
      abort_no_call(paste0(
        "The new data (`newdata` or `d_test$data`) have the value(s) ",
        paste0("`", utils::head(vals_new, 5), "`", collapse = ", "),
        if (length(vals_new) > 5) ", ...",
        " of `", v, "`, which the data of the reference model do not have. ",
        "The submodel has group-level effects of the levels of `", v, "` ",
        "(from a `||` group term), so projpred cannot predict for such a ",
        "value."
      ))
    }
  }
  return(invisible(NULL))
}

## Parse additive terms (smooth terms) from a list of individual terms. See
## `?init_refmodel` for allowed smooth terms.
## @param terms list of terms to parse
## @return a vector of smooth terms
parse_additive_terms <- function(terms, call = rlang::caller_env()) {
  funs_all <- c(smooth_funs, smooth_funs_excluded)
  # The regular expression selects the terms to parse. The calls of the parsed
  # term decide (the name of a function can also occur inside a string):
  is_cand <- rep(FALSE, length(terms))
  for (fun in funs_all) {
    is_cand <- is_cand | grepl(make_function_regexp(fun), terms)
  }
  exprs <- lapply(terms[is_cand], str2lang)
  funs <- lapply(exprs, called_funs, funs = funs_all)
  if (any(smooth_funs_excluded %in% unlist(funs))) {
    rlang::abort(
      "te() and ti() terms are not supported, please use t2() instead.",
      call = call
    )
  }
  # The s() terms come first, then the t2() terms:
  idxs <- unlist(lapply(smooth_funs, function(fun) {
    which(vapply(funs, function(funs_trm) fun %in% funs_trm, logical(1)))
  }))
  smooth <- terms[is_cand][idxs]
  exprs <- exprs[idxs]
  is_top <- vapply(exprs, is_smooth_call, logical(1))
  for (e in exprs[is_top]) {
    check_smooth_call(e, call = call)
  }
  if (!all(is_top)) {
    rlang::abort(paste0(
      "A call to s() or t2() inside another call is not supported (term ",
      paste0("`", smooth[!is_top], "`", collapse = ", "), ")."
    ), call = call)
  }
  # mgcv labels a smooth term by its function, its predictors and its `by`
  # variable, so two smooth terms that differ only in `k` or `bs` have the same
  # label:
  trms_top <- unique(vapply(exprs[is_top], deparse_combine, character(1)))
  keys_noby <- vapply(trms_top, function(trm) {
    paste0(sub("\\(.*$", "", trm), "(",
           paste(smooth_args(trm), collapse = ","), ")")
  }, character(1))
  bys <- vapply(trms_top, function(trm) smooth_by(trm) %||% "", character(1))
  keys <- paste0(keys_noby, ":", bys)
  if (anyDuplicated(keys)) {
    rlang::abort(paste0(
      "The smooth terms ",
      paste0("`", trms_top[keys %in% keys[duplicated(keys)]], "`",
             collapse = ", "),
      " have the same predictors. Smooth terms that differ only in the ",
      "arguments `k` or `bs` are not allowed in one formula."
    ), call = call)
  }
  # Together with the main effect of the factor, a smooth term with a factor
  # `by` variable spans the smooth term of the same predictors without `by`,
  # so the fit cannot separate the two terms. (Two smooth terms of the same
  # predictors with different `by` variables overlap in a smooth of the
  # predictors; only the penalties separate them. They are allowed.)
  overlap <- nzchar(bys) & keys_noby %in% keys_noby[!nzchar(bys)]
  if (any(overlap)) {
    rlang::abort(paste0(
      "The smooth terms ",
      paste0("`", trms_top[keys_noby %in% keys_noby[overlap]], "`",
             collapse = ", "),
      " have the same predictors, with and without argument `by`. A ",
      "smooth term with a factor `by` variable contains the smooth term ",
      "without `by`, so only one of them is allowed in one formula."
    ), call = call)
  }
  return(smooth)
}

# Checks whether a call to s() or t2() in the expression `e` contains a named
# argument (for example `k = 5` or `by = g`) at any position, also in a call
# inside the s() or t2() call (for example `s(poly(x, degree = 2))`).
has_named_smooth_arg <- function(e, in_smooth = FALSE) {
  if (!is.call(e)) {
    return(FALSE)
  }
  fn <- e[[1]]
  in_smooth <- in_smooth ||
    (is.name(fn) && as.character(fn) %in% c("s", "t2"))
  if (in_smooth && any(nzchar(names(e)[-1]))) {
    return(TRUE)
  }
  return(any(vapply(as.list(e)[-1], has_named_smooth_arg, logical(1),
                    in_smooth = in_smooth)))
}

make_function_regexp <- function(fname) {
  disallowed_prechars <- "[:alnum:]._"
  return(paste0("(^", fname, "|", "[^", disallowed_prechars, "]+", fname, ")",
                "\\(.+\\)"))
}

## Because the formula can imply multiple or single response, in this function
## we make sure that a formula has a single response. Then, in the case of
## multiple responses we split the formula.
## @param formula A formula specifying a model.
## @return a formula or a list of formulas with a single response each.
validate_response_formula <- function(formula) {
  ## if multi-response model, split the formula to have
  ## one formula per model.
  ## only use this for mixed effects models, for glms or gams

  terms_ <- extract_terms_response(formula)
  response <- terms_$response

  if (length(response) > 1) {
    # update() rewrites the right-hand side in the same way for each response,
    # so call it only once and then replace the response (for many draws, the
    # update() calls are costly):
    formula_1 <- update(formula, paste0(response[1], " ~ ."))
    return(c(list(formula_1), lapply(response[-1], function(r) {
      formula_r <- formula_1
      formula_r[[2]] <- str2lang(r)
      formula_r
    })))
  } else {
    return(list(formula))
  }
}

## By combining different submodels we may arrive to a formula with repeated
## terms.
## This function gets rid of duplicated terms_.
## @param formula A formula specifying a model.
## @param duplicates if FALSE removes linear terms if their corresponding smooth
## is included. Default TRUE
## @param dummies Passed to flatten_group_terms().
## @return a formula without duplicated structure.
flatten_formula <- function(formula, duplicates = TRUE, dummies = NULL) {
  terms_ <- extract_terms_response(formula)
  group_terms <- terms_$group_terms
  interaction_terms <- terms_$interaction_terms
  individual_terms <- terms_$individual_terms
  additive_terms <- terms_$additive_terms

  if (length(individual_terms) > 0 ||
      length(interaction_terms) > 0 ||
      length(group_terms) > 0 ||
      length(additive_terms) > 0) {
    full <- update(
      formula,
      paste(
        c(". ~ ",
          flatten_individual_terms(individual_terms),
          flatten_additive_terms(additive_terms),
          flatten_interaction_terms(interaction_terms),
          flatten_group_terms(group_terms, dummies = dummies)),
        collapse = " + "
      )
    )
    if (!duplicates)
      remove_duplicates(full)
    else
      full
  } else {
    formula
  }
}

## Remove duplicated linear terms.
## @param terms A vector of linear terms as strings.
## @return a vector of unique linear individual terms.
flatten_individual_terms <- function(terms_) {
  if (length(terms_) == 0) {
    return(terms_)
  }
  return(unique(terms_))
}

## Remove duplicated linear interaction terms.
## @param terms A vector of linear interaction terms as strings.
## @return a vector of unique linear interaction terms.
flatten_interaction_terms <- function(terms_) {
  if (length(terms_) == 0) {
    return(terms_)
  }
  ## TODO: do this right; a:b == b:a.
  return(unique(terms_))
}

## Remove duplicated additive terms.
## @param terms A vector of additive terms as strings.
## @return a vector of unique linear interaction terms.
flatten_additive_terms <- function(terms_) {
  if (length(terms_) == 0) {
    return(terms_)
  }
  return(unique(terms_))
}

## Unifies group terms removing any duplicates.
## @param terms A vector of linear group terms as strings.
## @param dummies Passed to merge_dbl_bar_terms().
## @return a vector of unique group terms.
flatten_group_terms <- function(terms_, dummies = NULL) {
  if (length(terms_) == 0) {
    return(terms_)
  }
  split_terms_ <- strsplit(terms_, "[ ]*\\|([^\\|]*\\||)[ ]*")
  # The `|` terms of a grouping factor become one term, and its `||` terms
  # (uncorrelated group-level effects) become one `||` term (more than one if a
  # merge changes the columns of a factor, see merge_dbl_bar_terms()):
  is_dbl <- is_dbl_bar(terms_)
  grp_of_term <- vapply(split_terms_, function(t) t[2], character(1))
  keys <- unique(data.frame(g = grp_of_term, dbl = is_dbl,
                            stringsAsFactors = FALSE))
  group_names <- keys$g

  group_terms <- lapply(seq_len(nrow(keys)), function(i) {
    is_i <- grp_of_term == keys$g[i] & is_dbl == keys$dbl[i]
    vapply(split_terms_[is_i], function(t) t[1], character(1))
  })

  group_terms <- lapply(seq_along(group_terms), function(i) {
    g <- group_terms[[i]]
    g_name <- group_names[i]
    if (keys$dbl[i]) {
      return(merge_dbl_bar_terms(g, g_name, dummies = dummies))
    }

    partial_form <- as.formula(paste0(". ~ ", paste(g, collapse = " + ")))
    t <- terms(partial_form)
    t.labels <- attr(terms(partial_form), "term.labels")

    # The merged term has an intercept if a part has one (a `0 +` of another
    # part does not remove it):
    if (any(vapply(g, function(lhs) grp_lhs_info(lhs)$intercept, logical(1)))) {
      attr(t, "intercept") <- 1
    }

    if (length(t.labels) < 1) {
      t.labels <- c("1")
    }

    if (!attr(t, "intercept")) {
      return(paste0(
        "(0 + ", paste(t.labels, collapse = " + "), " | ", g_name, ")"
      ))
    } else {
      return(paste0(
        "(", paste(t.labels, collapse = " + "), " | ", g_name, ")"
      ))
    }
  })
  return(unlist(group_terms))
}

# The intercept and the term labels of the left-hand side `lhs` (a string or
# an expression) of a group term.
grp_lhs_info <- function(lhs) {
  if (is.character(lhs)) {
    lhs <- str2lang(lhs)
  }
  tt <- terms(eval(call("~", lhs)))
  return(list(intercept = attr(tt, "intercept") == 1,
              labels = join_lines(attr(tt, "term.labels"))))
}

# One `||` term (in parentheses) for the left-hand sides `lhs_parts` of the
# `||` terms of grouping factor `g_name`. The group-level effects of a `||`
# term are uncorrelated term by term, so the result has the terms of all parts
# and an intercept if a part has one: `(1 || g)`, `(x || g)` (with the
# intercept) or `(0 + x || g)`. The labels `first` come first.
flatten_dbl_bar_term <- function(lhs_parts, g_name, first = character()) {
  infos <- lapply(lhs_parts, grp_lhs_info)
  labs <- unique(unlist(lapply(infos, "[[", "labels")))
  labs <- c(intersect(first, labs), setdiff(labs, first))
  has_int <- any(vapply(infos, "[[", logical(1), "intercept"))
  if (length(labs) == 0) {
    lhs <- if (has_int) "1" else "0"
  } else {
    lhs <- paste0(if (!has_int) "0 + ", paste(labs, collapse = " + "))
  }
  return(paste0("(", lhs, " || ", g_name, ")"))
}

# The `||` terms (in parentheses) for the left-hand sides `lhs_parts` of the
# `||` terms of grouping factor `g_name`. Without a factor of `dummies` (see
# dbl_bar_dummies_brms()), this is one term (see flatten_dbl_bar_term()). A
# merge can change the indicator columns of a factor (see dbl_bar_full()), for
# example `(1 || g) + (0 + f || g)` (all levels of `f`) and `(f || g)` (no
# column for the first level). A part joins a merged term only if each factor
# of `dummies` then has the columns of its part or those of the reference
# model; otherwise it starts a new term. In a merged term, the factors come
# first: those with the columns of all levels in the reference model, then the
# others in the order of the reference model. So the columns do not depend on
# the order of the parts.
merge_dbl_bar_terms <- function(lhs_parts, g_name, dummies = NULL) {
  lhs_parts <- unique(lhs_parts)
  keys_g <- names(dummies)
  keys_g <- keys_g[endsWith(keys_g %||% character(), paste0(" || ", g_name))]
  if (length(keys_g) == 0) {
    return(flatten_dbl_bar_term(lhs_parts, g_name))
  }
  ref_full <- vapply(dummies[keys_g], "[[", logical(1), "ref_full")
  labs_g <- sub(" \\|\\| .*$", "", keys_g)
  first <- c(labs_g[ref_full], labs_g[!ref_full])
  merge_ok <- function(parts) {
    term_m <- flatten_dbl_bar_term(parts, g_name, first = first)
    # (The left-hand side of the `(lhs || g)` call of `term_m`.)
    full_m <- dbl_bar_full(str2lang(term_m)[[2]][[2]], g_name, dummies)
    full_p <- unlist(lapply(parts, dbl_bar_full, grp_fctr = g_name,
                            dummies = dummies))
    all(vapply(names(full_m), function(key) {
      full_m[[key]] == ref_full[[key]] ||
        all(full_p[names(full_p) == key] == full_m[[key]])
    }, logical(1)))
  }
  groups <- list()
  for (lhs in lhs_parts) {
    k <- Position(function(grp) merge_ok(c(grp, lhs)), groups)
    if (is.na(k)) {
      groups <- c(groups, list(lhs))
    } else {
      groups[[k]] <- c(groups[[k]], lhs)
    }
  }
  return(vapply(groups, flatten_dbl_bar_term, character(1), g_name = g_name,
                first = first))
}

# The formula for a submodel fit: each `||` group term of `formula` becomes one
# `|` term per term of its left-hand side, for example `(x + z || g)` becomes
# `(1 | g) + (0 + x | g) + (0 + z | g)`. So the fitters and the functions that
# read a fit get only `|` terms. A term with several columns (for example a
# factor) keeps the correlations between its columns, except if `dummies`
# (see dbl_bar_dummies_brms()) has its indicator columns: then each of these
# columns becomes one term, for example `(0 + as.numeric(f == "b") | g)`. The
# columns follow the `||` term as written (see dbl_bar_full()).
expand_dbl_bars <- function(formula, dummies = NULL) {
  dbl <- as.name("||")
  split_bar <- function(e) {
    # `e` is a `lhs || g` call:
    info <- grp_lhs_info(e[[2]])
    grp_fctr <- paste(deparse(e[[3]], width.cutoff = 500L, backtick = TRUE),
                      collapse = " ")
    full <- dbl_bar_full(e[[2]], grp_fctr, dummies)
    lhs_k <- c(if (info$intercept) list(1),
               unlist(lapply(info$labels, function(lab) {
                 key <- paste0(lab, " || ", grp_fctr)
                 d <- dummies[[key]]
                 if (is.null(d)) {
                   exprs <- lab
                 } else {
                   exprs <- if (full[[key]]) d$full else d$contr
                   if (length(exprs) == 0) {
                     stop("The contrasts of `", lab, "` in a `||` group ",
                          "term do not give indicator columns.")
                   }
                 }
                 lapply(exprs, function(x) call("+", 0, str2lang(x)))
               }), recursive = FALSE))
    if (length(lhs_k) == 0) {
      stop("A `||` group term needs an intercept or at least one other term.")
    }
    bars <- lapply(lhs_k, function(l) call("(", call("|", l, e[[3]])))
    return(Reduce(function(a, b) call("+", a, b), bars))
  }
  expand <- function(e) {
    if (!is.call(e)) {
      return(e)
    }
    if (identical(e[[1]], as.name("(")) && is.call(e[[2]]) &&
        identical(e[[2]][[1]], dbl) && length(e[[2]]) == 3) {
      return(split_bar(e[[2]]))
    }
    if (identical(e[[1]], dbl) && length(e) == 3) {
      return(split_bar(e))
    }
    if (as.character(e[[1]])[1] %in% c("+", "-", "(")) {
      for (i in seq_along(e)[-1]) {
        e[[i]] <- expand(e[[i]])
      }
    }
    return(e)
  }
  rhs <- expand(formula[[length(formula)]])
  if (identical(rhs, formula[[length(formula)]])) {
    return(formula)
  }
  formula[[length(formula)]] <- rhs
  # (update() writes the nested sums of the new terms as one sum.)
  return(update(formula, . ~ .))
}

## Simplify and split a formula by breaking it into all possible submodels.
## @param formula A formula for a valid model.
## @param data The reference model data.
## @param add_lower_terms Passed to argument `add_lower_terms` of
##   split_group_term() and split_interaction_term().
## @return a vector of all the minimal valid terms that make up for submodels.
split_formula <- function(formula, data = NULL, add_lower_terms = TRUE) {
  terms_ <- extract_terms_response(formula)
  group_terms <- terms_$group_terms
  interaction_terms <- terms_$interaction_terms
  individual_terms <- terms_$individual_terms
  additive_terms <- terms_$additive_terms
  global_intercept <- terms_$global_intercept

  # The predictors of the smooth terms (without the factors of the factor
  # smooths):
  additive <- unique(unlist(lapply(additive_terms, smooth_lin_preds)))
  if (is.null(additive)) {
    additive <- character()
  }

  ## if there are group levels we should split that into basic components
  group_split <- unlist(lapply(group_terms, split_group_term,
                               add_lower_terms = add_lower_terms))
  allterms_ <- c(
    unlist(lapply(additive_terms, split_additive_term,
                  add_lower_terms = add_lower_terms)),
    unlist(lapply(interaction_terms, split_interaction_term,
                  add_lower_terms = add_lower_terms))
  )
  group_replace <- regmatches(
    group_split,
    gregexpr("\\w+(?![^(]*\\))", group_split, perl = TRUE)
  )
  groups_to_replace <- group_split[unlist(lapply(
    group_replace,
    function(x) length(x) > 0
  ))]
  is_repl <- !is.na(match(group_replace, additive))
  to_replace <- group_split[is_repl]
  not_replace <- setdiff(group_split, to_replace)
  # The smooth term of `formula` with only this predictor (with its arguments
  # `k` and `bs`), else s() of the predictor:
  smooth_preds <- lapply(additive_terms, smooth_args)
  smooth_repl <- vapply(unlist(group_replace[is_repl]), function(pred) {
    c(additive_terms[vapply(smooth_preds, identical, logical(1), pred)],
      paste0("s(", pred, ")"))[1]
  }, character(1))
  replacement <- to_replace
  regmatches(
    replacement,
    regexpr("\\w+(?![^(]*\\))", replacement, perl = TRUE)
  ) <- smooth_repl
  group_split <- c(not_replace, replacement)
  # For a group-level slope of the variable of a mo() term, the population-level
  # part of the search term is the mo() term (for example `mo(x) + (x | g)`),
  # as for a smooth term above:
  mo_trms <- individual_terms[vapply(individual_terms, function(trm) {
    is_mo_call(str2lang(trm))
  }, logical(1))]
  mo_map <- stats::setNames(mo_trms, vapply(mo_trms, function(trm) {
    mo_term_vars(trm)[1] %||% NA_character_
  }, character(1)))
  mo_map <- mo_map[!is.na(names(mo_map))]
  if (length(mo_map) > 0) {
    group_split <- vapply(group_split, function(trm) {
      parts <- split_plus(trm)
      hit <- !grepl("|", parts, fixed = TRUE) & parts %in% names(mo_map)
      parts[hit] <- mo_map[parts[hit]]
      paste(parts, collapse = " + ")
    }, character(1), USE.NAMES = FALSE)
  }
  nodups <- unique(c(individual_terms, additive))
  allterms_ <- c(allterms_, group_split, nodups)

  ## exclude the intercept if there is no intercept in `formula`
  if (!global_intercept) {
    allterms_nobias <- unlist(lapply(allterms_, function(term) {
      paste0(term, " + 0")
    }))
    return(unique(allterms_nobias))
  } else {
    return(c("1", unique(allterms_)))
  }
}

## Starting from an interaction term `term`, all lower-order interaction
## (including main-effect) terms are added to `term` via `+` (if
## `add_lower_terms` is `TRUE`; otherwise, the function is a no-op and 
## returns `term`).
## @param term An interaction term as a string.
## @param add_lower_terms A single logical value indicating whether all
##   lower-order interaction (including main-effect) terms of `term` should be
##   added via `+`. In other words, if `add_lower_terms` is `FALSE`, `term` is
##   returned as-is.
## @return The right-hand side of a formula as a single character string.
split_interaction_term <- function(term, add_lower_terms = TRUE) {
  if (!add_lower_terms) {
    return(term)
  }
  ## strong heredity by default
  main_terms <- unlist(strsplit(term, ":"))
  return(paste(
    unlist(lapply(seq_along(main_terms), function(n_main_terms) {
      lapply(utils::combn(main_terms, m = n_main_terms, simplify = FALSE),
             paste, collapse = ":")
    })),
    collapse = " + "
  ))
}

# The search terms of the smooth term `term` (a string). A smooth term with a
# `by` variable (a factor, see check_smooth_by_data()) comes with the main
# effect of the factor, because the smooths of the levels do not contain it.
# The main effect is also a search term of its own. With `add_lower_terms =
# FALSE`, the smooth term comes alone (as in the table of possible predictor
# terms of project()).
split_additive_term <- function(term, add_lower_terms = TRUE) {
  main <- smooth_by(term)
  if (is.null(main)) {
    return(term)
  }
  return(c(main, if (add_lower_terms) paste(main, "+", term) else term))
}

# The variables of the grouping factor (the right-hand side of the last `|` or
# `||`) of the group-level term `term` (a string such as "x | g" or
# "(1 | g:h)"). Without a bar, all variables of `term`.
grp_term_factors <- function(term) {
  e <- str2lang(term)
  while (is.call(e) && identical(e[[1]], as.name("("))) {
    e <- e[[2]]
  }
  if (is.call(e) && as.character(e[[1]]) %in% c("|", "||")) {
    return(all.vars(e[[3]]))
  }
  return(all.vars(e))
}

# Checks the `by` variables and the factors of the factor smooths
# (`bs = "fs"`) of the smooth terms `smooth_terms` (strings) in `data`: each
# must be an unordered factor with at least two levels. The other predictors
# of a factor smooth must not be factors. An
# ordered factor gives no smooth for its first level, and a numeric variable
# gives a varying-coefficient term; projpred does not support these. A
# character variable becomes a factor (mgcv::smoothCon() needs a factor).
# `pop_terms` are the labels of the population-level terms of the formula.
# A `by` variable must not be a grouping factor of the group-level terms
# `grp_terms` (strings such as "x | g"): the smooth of each level has an
# unpenalized null space, so a level that the fit does not know has no
# prediction. (lost_levels() recodes the variables on the left-hand side of
# the bar, and a new level of such a variable stops in the predictions.)
# init_refmodel() checks the reference model formula, and parse_args_varsel()
# the search terms. With `data = NULL`, only the terms are checked. Returns
# `data`.
check_smooth_by_data <- function(smooth_terms, data,
                                 pop_terms = character(),
                                 grp_terms = character(),
                                 call = rlang::caller_env()) {
  grp_vars <- unique(unlist(lapply(grp_terms, grp_term_factors)))
  for (trm in smooth_terms) {
    is_fs <- smooth_is_fs(trm)
    by <- if (is_fs) smooth_fs_factor(trm) else smooth_by(trm)
    if (is.null(by)) {
      next
    }
    by_raw <- by
    by <- unquote_names(by)
    if (!is_fs && by %in% grp_vars) {
      rlang::abort(paste0(
        "The `by` variable `", by, "` of the smooth term `", trm, "` ",
        "must not be a grouping factor of a group-level term (a level ",
        "that the fit does not know would have no prediction). Use a ",
        "factor smooth instead, for example `s(",
        paste(c(smooth_args(trm), by_raw), collapse = ", "),
        ", bs = \"fs\")`."
      ), call = call)
    }
    if (!is.data.frame(data)) {
      next
    }
    role <- if (is_fs) {
      "The factor (the last predictor)"
    } else {
      "The `by` variable"
    }
    if (!by %in% names(data)) {
      rlang::abort(paste0(
        role, " `", by, "` of the smooth term `", trm, "` is not a ",
        "column of the data."
      ), call = call)
    }
    if (is.character(data[[by]])) {
      data[[by]] <- factor(data[[by]])
    }
    x <- data[[by]]
    if (!is.factor(x) || is.ordered(x)) {
      rlang::abort(paste0(
        role, " `", by, "` of the smooth term `", trm, "` must be an ",
        "unordered factor (", if (is.ordered(x)) {
          "ordered factors are not supported"
        } else if (is.numeric(x)) {
          "a numeric variable is not supported"
        } else {
          "convert it with factor() in the data"
        }, ")."
      ), call = call)
    }
    if (nlevels(droplevels(x)) < 2) {
      rlang::abort(paste0(
        role, " `", by, "` of the smooth term `", trm, "` must have at ",
        "least two levels in the data."
      ), call = call)
    }
    if (is_fs) {
      # The other predictors give the smooth of each level:
      others <- intersect(unquote_names(smooth_lin_preds(trm)), names(data))
      if (any(vapply(data[others], function(v) {
        is.factor(v) || is.character(v)
      }, logical(1)))) {
        rlang::abort(paste0(
          "In the factor smooth `", trm, "`, only the last predictor can ",
          "be a factor."
        ), call = call)
      }
      # The predictions for a level that the fit does not know set this level
      # to a known one and drop the factor smooth (see gam_fs_newdata()), so
      # the factor must not be in other terms (apart from its main effect,
      # which the factor smooth covers, and group-level terms):
      bys <- unquote_names(unlist(lapply(smooth_terms, smooth_by)))
      pop_vars <- unlist(lapply(setdiff(pop_terms, by), function(pt) {
        all.vars(str2lang(pt))
      }))
      if (by %in% c(bys, pop_vars)) {
        rlang::abort(paste0(
          "The factor `", by, "` of the factor smooth `", trm, "` must ",
          "not be a `by` variable or a variable of a population-level ",
          "term other than its main effect."
        ), call = call)
      }
    }
  }
  return(invisible(data))
}

## Simplify a single group term by breaking it down in as many terms_
## as varying effects. It also explicitly adds or removes the varying intercept.
## @param term A group term as a string.
## @param add_lower_terms A single logical value indicating whether all
##   group-level slopes should also be added (via `+`, but also as separate
##   elements) as population-level slopes. Also passed to argument
##   `add_lower_terms` of split_interaction_term().
## @return a vector of all the minimally valid submodels for the group term
## including a single varying effect with and without varying intercept.
split_group_term <- function(term, add_lower_terms = TRUE) {
  ## this expands whatever terms() did not expand
  term <- gsub(
    "\\)$", "",
    gsub(
      "^\\(", "",
      flatten_group_terms(term)
    )
  )
  ## if ("\\-" %in% term) {
  ##   stop("Use of `-` is not supported, omit terms or use the ",
  ##        "method update on the formula, or write `0 +` to remove ",
  ##        "the intercept.")
  ## }

  chunks <- strsplit(term, "[ ]*\\|([^\\|]*\\||)[ ]*")[[1]]
  lhs <- as.formula(paste0("~", chunks[1]))
  tt <- extract_terms_response(lhs)
  terms_ <- c(tt$individual_terms, tt$interaction_terms)

  ## split possible interaction terms
  int_t <- grepl(":", terms_)
  int_v <- terms_[int_t]
  lin_v <- terms_[!int_t]

  ## don't add the intercept twice
  terms_ <- setdiff(terms_, "1")
  group <- chunks[2]

  group_intercept <- tt$global_intercept

  if (is_dbl_bar(term)) {
    # Uncorrelated group-level effects: a group-level slope does not need the
    # group-level intercept, so each slope is a term without it.
    slope_term <- function(v) {
      if (add_lower_terms) {
        return(paste0(v, " + ", "(0 + ", v, " || ", group, ")"))
      }
      return(paste0("(0 + ", v, " || ", group, ")"))
    }
    group_terms <- c(
      if (group_intercept) list(paste0("(1 || ", group, ")")),
      lapply(lin_v, slope_term),
      lapply(int_v, function(v) {
        slope_term(split_interaction_term(v, add_lower_terms = add_lower_terms))
      })
    )
    return(group_terms)
  }

  if (group_intercept) {
    group_terms <- list(paste0("(1 | ", group, ")"))
    if (add_lower_terms) {
      group_terms <- c(
        group_terms,
        lapply(lin_v, function(v) {
          paste0(v, " + ", "(", v, " | ", group, ")")
        })
      )
      group_terms <- c(
        group_terms,
        lapply(int_v, function(v) {
          paste0(
            split_interaction_term(v, add_lower_terms = add_lower_terms),
            " + ",
            "(",
            split_interaction_term(v, add_lower_terms = add_lower_terms),
            " | ",
            group,
            ")"
          )
        })
      )

      ## add v + ( 1 | group)
      group_terms <- c(
        group_terms,
        lapply(lin_v, function(v) {
          paste0(v, " + ", "(1 | ", group, ")")
        })
      )
      group_terms <- c(
        group_terms,
        lapply(int_v, function(v) {
          paste0(
            split_interaction_term(v, add_lower_terms = add_lower_terms),
            " + ",
            "(1 | ",
            group,
            ")"
          )
        })
      )
    } else {
      group_terms <- c(
        group_terms,
        lapply(lin_v, function(v) {
          paste0("(", v, " | ", group, ")")
        })
      )
      group_terms <- c(
        group_terms,
        lapply(int_v, function(v) {
          paste0(
            "(",
            split_interaction_term(v, add_lower_terms = add_lower_terms),
            " | ",
            group,
            ")"
          )
        })
      )
    }
  } else {
    if (add_lower_terms) {
      group_terms <- lapply(lin_v, function(v) {
        paste0(v, " + ", "(0 + ", v, " | ", group, ")")
      })
      group_terms <- c(group_terms, lapply(int_v, function(v) {
        paste0(
          split_interaction_term(v, add_lower_terms = add_lower_terms),
          " + ",
          "(0 + ",
          split_interaction_term(v, add_lower_terms = add_lower_terms),
          " | ",
          group,
          ")"
        )
      }))
    } else {
      group_terms <- lapply(lin_v, function(v) {
        paste0("(0 + ", v, " | ", group, ")")
      })
      group_terms <- c(group_terms, lapply(int_v, function(v) {
        paste0(
          "(0 + ",
          split_interaction_term(v, add_lower_terms = add_lower_terms),
          " | ",
          group,
          ")"
        )
      }))
    }
  }

  return(group_terms)
}

## Checks whether a formula contains group terms or not.
## @param formula A formula for a valid model.
## @return TRUE if the formula contains group terms, FALSE otherwise.
formula_contains_group_terms <- function(formula) {
  group_terms <- extract_terms_response(formula)$group_terms
  return(length(group_terms) > 0)
}

## Checks whether a formula contains additive terms or not.
## @param formula A formula for a valid model.
## @return TRUE if the formula contains additive terms, FALSE otherwise.
formula_contains_additive_terms <- function(formula) {
  additive_terms <- extract_terms_response(formula)$additive_terms
  return(length(additive_terms) > 0)
}

## Utility to both subset the formula and update the data
## @param formula A formula for a valid model.
## @param terms_ A vector of terms to subset.
## @param data The original data frame for the full formula.
## @param y The response vector. Default NULL.
## @param split_formula If TRUE breaks the response down into single response
##   formulas. Default FALSE. It only works if `y` represents a multi-output
##   response.
## @param y_unqs Only relevant for augmented-data projection, in which case this
##   needs to be the vector of unique response values (for an ordinal response,
##   these need to be ordered correctly, see [extend_family()]'s argument
##   `augdat_y_unqs`).
## @param with_data If FALSE (only for `y_unqs = NULL`), only the formula is
##   made and the returned data are `data` unchanged.
## @return a list including the updated formula and data
subset_formula_and_data <- function(formula, terms_, data, y = NULL,
                                    split_formula = FALSE, y_unqs = NULL,
                                    with_data = TRUE) {
  formula <- make_formula(terms_, formula = formula)
  response_name <- extract_terms_response(formula)$response

  if (is.null(y_unqs)) {
    response_cols <- paste0(".", response_name)

    if (NCOL(y) > 1) {
      response_cols <- paste0(response_cols, ".", seq_len(ncol(y)))
      if (!split_formula) {
        response_vector <- paste0(
          "cbind(",
          paste(response_cols, collapse = ", "),
          ")"
        )
        formula <- update(formula, paste0(response_vector, " ~ ."))
      } else {
        formula <- lapply(response_cols, function(response) {
          update(formula, paste0(response, " ~ ."))
        })
      }
    } else {
      formula <- update(formula, paste(response_cols, "~ ."))
    }

    ## don't overwrite original y name
    if (with_data) {
      data <- data.frame(.z = y, data)
      colnames(data)[seq_len(NCOL(y))] <- response_cols
    }
  } else {
    # Create the augmented dataset:
    stopifnot(is.data.frame(data))
    data <- do.call(rbind, lapply(y_unqs, function(y_unq) {
      data[[response_name]] <- y_unq
      return(data)
    }))
    data[[response_name]] <- factor(data[[response_name]], levels = y_unqs)
  }

  return(nlist(formula, data))
}

## Subsets a formula by the given terms.
## @param terms_ A vector of terms to subset from the right hand side.
## @return A formula object with the collapsed terms.
make_formula <- function(terms_, formula = NULL) {
  if (length(terms_) == 0) {
    terms_ <- c("1")
  }
  if (is.null(formula)) {
    return(as.formula(paste0(". ~ ", paste(terms_, collapse = " + "))))
  }
  return(update(formula, paste0(". ~ ", paste(terms_, collapse = " + "))))
}

## Utility to count the number of terms in a given formula.
## @param formula The right hand side of a formula for a valid model
## either as a formula object or as a string.
## @return the number of terms in the formula.
count_terms_in_formula <- function(formula) {
  if (!inherits(formula, "formula")) {
    formula <- as.formula(paste0("~ ", formula))
  }
  tt <- extract_terms_response(formula)
  ind_interaction_terms <- length(tt$individual_terms) +
    length(tt$interaction_terms) +
    length(tt$additive_terms)
  group_terms <- sum(unlist(lapply(tt$group_terms, count_terms_in_group_term)))
  return(ind_interaction_terms + group_terms + tt$global_intercept)
}

## Utility to count the number of terms in a given group term.
## @param term A group term as a string.
## @return the number of terms in the group term.
count_terms_in_group_term <- function(term) {
  term <- gsub("[\\(\\)]", "", flatten_group_terms(term))

  chunks <- strsplit(term, "[ ]*\\|([^\\|]*\\||)[ ]*")[[1]]
  lhs <- as.formula(paste0("~", chunks[1]))
  tt <- extract_terms_response(lhs)
  terms_ <- c(tt$individual_terms, tt$interaction_terms)

  # The group-level intercept counts only if the term has one (`(0 + x | g)`
  # has none):
  return(length(setdiff(terms_, c("0", "1"))) +
           as.integer(isTRUE(tt$global_intercept)))
}

# Cache for results that depend only on strings (term labels, formula text).
# The fold-wise searches of cv_varsel() and the steps of a search use the same
# strings again, so these results are computed once. The cache is a
# utils::hashtab(), so a key can be any character vector (with names and `NA`)
# or a list of atomic vectors. The cache is emptied when it has `max_n`
# entries; otherwise it stays for the R session.
string_cache <- new.env(parent = emptyenv())

# The value of `compute()` for `key` (a character vector or a list of atomic
# vectors), from the cache if possible. `type` separates the functions that
# use the cache.
cached_by_strings <- function(type, key, compute, max_n = 10000L) {
  tab <- string_cache$tab
  if (is.null(tab)) {
    tab <- utils::hashtab("identical")
    string_cache$tab <- tab
  }
  k <- list(type, key)
  hit <- utils::gethash(tab, k)
  if (!is.null(hit)) {
    return(hit[[1]])
  }
  value <- compute()
  if (utils::numhash(tab) >= max_n) {
    utils::clrhash(tab)
  }
  utils::sethash(tab, k, list(value))
  return(value)
}

# The parts of the term strings `term_strings` (for example "x1 + x2" or
# "I(a + b) + (1 | g)") at the `+` signs that join terms. A `+` inside a call
# (as in I(a + b) or log(x + 1)) does not split. The parts are deparsed again,
# so their spacing is that of terms() labels (for example "poly(x3, 2)" for
# "poly(x3,2)"), and non-syntactic names keep their backticks.
split_plus <- function(term_strings) {
  # A loop, not recursion: the call tree of a long `+` chain is deep. The loop
  # goes down the left operands and puts the right operands on a stack (`top`
  # is the index of its last element), so the parts come in their order.
  parts_of <- function(expr) {
    parts <- character()
    stack <- list(expr)
    top <- 1L
    while (top > 0L) {
      e <- stack[[top]]
      top <- top - 1L
      while (is.call(e) && identical(e[[1L]], as.name("+")) &&
             length(e) == 3L) {
        top <- top + 1L
        stack[top] <- list(e[[3L]])
        e <- e[[2L]]
      }
      parts[length(parts) + 1L] <- join_lines(
        paste(deparse(e, width.cutoff = 500L, backtick = TRUE), collapse = "\n")
      )
    }
    return(parts)
  }
  return(as.character(unlist(
    lapply(term_strings, function(x) parts_of(str2lang(x))),
    use.names = FALSE
  )))
}

# Term labels with the variables of an interaction in sorted order, so that, for
# example, "x2:x1" and "x1:x2" are equal (as for terms()). The lines of a long
# label are joined (see join_lines()).
norm_term_labels <- function(labels) {
  cached_by_strings("norm_term_labels", labels, function() {
    vapply(strsplit(join_lines(labels), ":", fixed = TRUE), function(parts) {
      paste(sort(trimws(parts)), collapse = ":")
    }, character(1))
  })
}

# `terms_` (predictor terms from the user) with each element replaced by the
# element of `table` that is the same term in another notation: another
# spacing (for example "poly(x,2)" for "poly(x, 2)") or another order of the
# variables of an interaction. An element without such a match does not
# change.
match_term_notation <- function(terms_, table) {
  todo <- which(!(terms_ %in% table))
  if (length(todo) == 0 || length(table) == 0) {
    return(terms_)
  }
  dprs <- function(e) {
    join_lines(paste(deparse(e, width.cutoff = 500L, backtick = TRUE),
                     collapse = "\n"))
  }
  # One term (a string) with the variables of its interaction sorted. Only the
  # `:` calls at the top of the term count, not a `:` inside a call or inside
  # a string:
  norm_term <- function(trm) {
    e <- str2lang(trm)
    vars <- character()
    while (is.call(e) && identical(e[[1L]], as.name(":")) && length(e) == 3L) {
      vars <- c(vars, dprs(e[[3L]]))
      e <- e[[2L]]
    }
    return(paste(sort(c(vars, dprs(e))), collapse = ":"))
  }
  # The key of each element (a term or a sum of terms), or `NA` for a string
  # that is not R code:
  norm <- function(x) {
    vapply(x, function(x_i) {
      if (is.null(tryCatch(str2lang(x_i), error = function(e) NULL))) {
        return(NA_character_)
      }
      paste(vapply(split_plus(x_i), norm_term, character(1)), collapse = " + ")
    }, character(1), USE.NAMES = FALSE)
  }
  idxs <- match(norm(terms_[todo]), norm(table), incomparables = NA_character_)
  terms_[todo[!is.na(idxs)]] <- table[idxs[!is.na(idxs)]]
  return(terms_)
}

# For each search term: its term labels (see norm_term_labels()) and, for a
# search term with one label, the string that select_possible_terms_size()
# returns for it. Cached for each set of search terms, so that
# select_possible_terms_size() does not parse the same formulas again for each
# candidate and step. Returns `NULL` if a search term has a smooth, group-level
# or offset term or no intercept (the fast path does not cover these cases).
search_term_info <- function(search_terms) {
  cached_by_strings("search_term_info", search_terms, function() {
    search_term_info_uncached(search_terms)
  })
}

search_term_info_uncached <- function(search_terms) {
  is_name <- is_name_label(search_terms)
  info <- lapply(seq_along(search_terms), function(j) {
    x <- search_terms[[j]]
    if (identical(x, "1")) {
      return(list(labels = character(0), label_out = "1"))
    }
    if (is_name[j]) {
      return(list(labels = x, label_out = x))
    }
    tt <- extract_terms_response(make_formula(x))
    if (length(tt$additive_terms) > 0 || length(tt$group_terms) > 0 ||
        length(tt$offset_terms) > 0 || !isTRUE(tt$global_intercept)) {
      return(NULL)
    }
    lbls <- c(tt$individual_terms, tt$interaction_terms)
    label_out <- NA_character_
    if (length(lbls) == 1) {
      label_out <- to_character_rhs(flatten_formula(make_formula(x)))
    }
    return(list(labels = norm_term_labels(lbls), label_out = label_out))
  })
  if (any(vapply(info, is.null, logical(1)))) {
    return(NULL)
  }
  # A linear term next to a mo() term of the same variable does not enter the
  # search after the mo() term (see select_possible_terms_size()); the fast
  # path does not cover this rule:
  lbls_all <- unlist(lapply(info, "[[", "labels"))
  if (any(mo_term_vars(lbls_all) %in% lbls_all)) {
    return(NULL)
  }
  return(setNames(info, search_terms))
}

# select_possible_terms_size() for search terms without smooth, group-level
# and offset terms (see search_term_info()). Without these terms, the size of a
# candidate submodel is the number of its distinct term labels plus one for the
# intercept, and a candidate with one new label is returned as that label.
# Other candidates go through the formula code of select_possible_terms_size().
select_possible_terms_size_simple <- function(chosen, terms, size, term_info,
                                              terms_chosen) {
  labels_chosen <- norm_term_labels(c(terms_chosen$individual_terms,
                                      terms_chosen$interaction_terms))
  is_valid <- vapply(terms, function(x) {
    length(union(labels_chosen, term_info[[x]]$labels)) + 1L == size
  }, logical(1))
  valid <- terms[is_valid]
  if (length(valid) == 0) {
    return(NULL)
  }
  if (length(chosen) > 0) {
    add_chosen <- paste0(" + ", paste(chosen, collapse = "+"))
    # (The parts of the chosen terms at their top level: a `+` inside a term,
    # for example in `(0 + x | g)`, is not a separator.)
    remove_chosen <- paste0(" - ", paste(split_plus(chosen), collapse = " - "))
  } else {
    add_chosen <- ""
    remove_chosen <- ""
  }
  out <- vapply(valid, function(x) {
    info_x <- term_info[[x]]
    if (!is.na(info_x$label_out) && !any(info_x$labels %in% labels_chosen)) {
      return(info_x$label_out)
    }
    return(to_character_rhs(flatten_formula(make_formula(
      paste(x, add_chosen, remove_chosen)
    ))))
  }, character(1))
  return(unique(unname(out)))
}

## Select next possible terms without surpassing a specific size
## @param chosen A list of currently chosen terms
## @param terms A list of all possible terms
## @param size Maximum allowed size
## @param use_term_info A single logical value indicating whether to use
##   search_term_info() for `terms` (faster; the result is the same)
select_possible_terms_size <- function(chosen, terms, size,
                                       use_term_info = FALSE) {
  if (size < 1) {
    stop("size must be at least 1")
  }
  key <- list(size, use_term_info, chosen, terms)
  cached_by_strings("select_possible_terms_size", key, function() {
    select_possible_terms_size_uncached(chosen, terms, size, use_term_info)
  })
}

select_possible_terms_size_uncached <- function(chosen, terms, size,
                                                use_term_info = FALSE) {
  term_info <- if (use_term_info) search_term_info(terms) else NULL

  # The terms of the already chosen submodel (the same for all candidates):
  terms_chosen <- extract_terms_response(make_formula(c(chosen)))
  if (!is.null(term_info) &&
      length(terms_chosen$additive_terms) == 0 &&
      length(terms_chosen$group_terms) == 0 &&
      isTRUE(terms_chosen$global_intercept)) {
    return(select_possible_terms_size_simple(chosen, terms, size, term_info,
                                             terms_chosen))
  }
  # The predictors of the chosen smooth terms whose linear terms these smooth
  # terms contain (see smooth_covered_preds()) and, with an intercept, the
  # variables of the chosen mo() terms (see smooth_covered_terms()), without
  # backticks:
  additive <- unquote_names(c(
    unlist(lapply(terms_chosen$additive_terms, smooth_covered_preds)),
    if (isTRUE(terms_chosen$global_intercept)) {
      mo_term_vars(terms_chosen$individual_terms)
    }
  ))
  # The chosen linear terms (the chosen elements can be sums of terms), without
  # backticks:
  linear_chosen <- unquote_names(terms_chosen$individual_terms)
  # A smooth term or a mo() term can enter only after the linear terms of its
  # variables (also the factor of a factor smooth and the `by` factor) if these
  # linear terms are search terms (without a smooth term). With the bases that
  # projpred allows, a smooth term contains the linear term (and with the
  # intercept, a mo() term does), so the term then adds the nonlinear part (a
  # factor smooth adds penalized effects of the levels), and a submodel has the
  # same size on all search paths. A factor smooth contains the main effect of
  # its factor, so the factor could not enter after it. (The order of a mo()
  # term also applies without an intercept; it does not change the sizes
  # there.) Names are compared without backticks, as smooth_args() gives them:
  linear_search <- unique(unquote_names(unlist(lapply(terms, function(x) {
    tt <- extract_terms_response(make_formula(x))
    if (length(tt$additive_terms) > 0) {
      return(NULL)
    }
    return(tt$individual_terms)
  }))))
  valid_sub_trm_combs <- lapply(terms, function(x) {
    ## if we are adding a linear term whose smooth is already
    ## included, we reject it
    terms_new <- extract_terms_response(make_formula(x))
    linear <- terms_new$individual_terms
    smooth_vars <- unquote_names(c(
      unlist(lapply(terms_new$additive_terms, function(trm) {
        c(smooth_args(trm), smooth_by(trm))
      })),
      mo_term_vars(linear)
    ))
    if (!all(intersect(smooth_vars, linear_search) %in%
               unquote_names(c(terms_chosen$individual_terms,
                               linear)))) {
      return(NA)
    }
    # The linear terms of the candidate whose smooth term (or, with an
    # intercept, whose mo() term) is chosen but which are not chosen
    # themselves. The projection drops them (a smooth term contains its linear
    # term, and so does a mo() term with an intercept), so they do not count in
    # the size:
    linear_u <- unquote_names(linear)
    dups <- unique(linear[linear_u %in% additive &
                            !linear_u %in% linear_chosen])

    size_crr <- count_terms_chosen(c(chosen, x)) - length(dups)
    if (size_crr == size) {
      if (length(dups) > 0) {
        tt <- terms(formula(paste("~", x, "-", paste(dups, collapse = "-"))))
        x <- setdiff(join_lines(attr(tt, "term.labels")), chosen)
        if (length(x) == 0) {
          # (a guard only: a candidate of a larger size has a new term)
          return(NA)
        }
        # (an element can leave several terms, for example a group-level
        # term next to another term)
        is_grp <- grepl("\\|", x) & !grepl("[()]", x)
        x[is_grp] <- paste0("(", x[is_grp], ")")
        x <- paste(x, collapse = " + ")
      }
      return(x)
    } else {
      return(NA)
    }
  })
  valid_sub_trm_combs <- unlist(
    valid_sub_trm_combs[!is.na(valid_sub_trm_combs)]
  )
  if (length(chosen) > 0) {
    add_chosen <- paste0(" + ", paste(chosen, collapse = "+"))
    # (The parts of the chosen terms at their top level: a `+` inside a term,
    # for example in `(0 + x | g)`, is not a separator.)
    remove_chosen <- paste0(" - ", paste(split_plus(chosen), collapse = " - "))
  } else {
    add_chosen <- ""
    remove_chosen <- ""
  }
  valid_sub_trm_combs <- unique(unlist(lapply(valid_sub_trm_combs, function(x) {
    to_character_rhs(flatten_formula(make_formula(
      paste(x, add_chosen, remove_chosen)
    )))
  })))
  return(valid_sub_trm_combs)
}

## Cast a right hand side formula to a character vector.
## @param rhs a right hand side formula of the type . ~ x + z + ...
## @return a character vector containing only the right hand side.
to_character_rhs <- function(rhs) {
  chr <- as.character(rhs)
  return(join_lines(chr[length(chr)]))
}

# Deparsed code (from as.character(), deparse() or terms() labels) breaks a long
# expression into lines. Join the lines with one space, as in a short
# expression.
join_lines <- function(x) {
  gsub("[[:space:]]*\n[[:space:]]*", " ", x)
}

## Given a refmodel structure, count the number of terms included.
## @param list_of_terms Subset of terms from formula.
## @param duplicates if FALSE removes linear terms if their corresponding smooth
##   is included. Default TRUE
## @return number of terms (counting the intercept as a term)
count_terms_chosen <- function(list_of_terms, duplicates = TRUE) {
  if (length(list_of_terms) == 0) {
    list_of_terms <- "1"
  }
  formula <- make_formula(list_of_terms)
  return(
    count_terms_in_formula(flatten_formula(formula, duplicates = duplicates))
  )
}

# Custom search terms `search_terms` without the linear terms that cannot enter
# the forward search. A linear term v is dropped from an element E if
#  * E also has a smooth term that contains v (see smooth_covered_preds()) or,
#    with an intercept, a mo() term of v,
#  * no element has v without a smooth term, and
#  * another element F has a smooth term or (with an intercept) a mo() term
#    that contains v, but not v, and the term labels of F are a subset of
#    those of E without v (all labels, also a linear term next to its smooth
#    term).
# While v is not chosen, F gives a smaller size increase than E, so the search
# chooses F (and the smooth or mo() term) before E. After that term, v adds
# nothing (a smooth term contains its linear term, and so does a mo() term
# with an intercept), and select_possible_terms_size() never selects it. F can
# still be blocked by the rule that a smooth or mo() term enters only after
# its linear terms; this function does not check that case. The mo() rule
# applies only if no element removes the intercept. Gives a message that names
# the dropped terms.
drop_unreachable_linear <- function(search_terms) {
  tts <- lapply(search_terms, function(x) {
    extract_terms_response(make_formula(x))
  })
  icpt <- all(vapply(tts, function(tt) isTRUE(tt$global_intercept),
                     logical(1)))
  info <- lapply(seq_along(search_terms), function(j) {
    x <- search_terms[j]
    tt <- tts[[j]]
    sm_vars <- unquote_names(unlist(lapply(tt$additive_terms,
                                           smooth_covered_preds)))
    list(linear_raw = tt$individual_terms,
         linear = unquote_names(tt$individual_terms),
         # Whether the element has a smooth term. A mo() term does not count,
         # as for `linear_search` in select_possible_terms_size(), so a linear
         # term next to a mo() term without a smooth term stays a linear
         # search term:
         has_smooth = length(sm_vars) > 0,
         smooth_vars = c(sm_vars, if (icpt) {
           unquote_names(mo_term_vars(tt$individual_terms))
         }),
         # all term labels, also a linear term next to its smooth term (so
         # that a subset of term labels means a smaller size), without
         # backticks
         labels = if (identical(x, "1")) {
           character()
         } else {
           unquote_names(norm_term_labels(labels(terms(flatten_formula(
             make_formula(x), duplicates = TRUE
           )))))
         })
  })
  linear_search <- unique(unlist(lapply(info, function(i) {
    if (!i$has_smooth) i$linear else NULL
  })))
  # an element other than `j` with a smooth term of `v` (or, with an intercept,
  # a mo() term of `v`) but without `v`, whose term labels are a subset of
  # those of element `j` without `v`
  smaller_without <- function(v, j) {
    any(vapply(seq_along(info)[-j], function(k) {
      f <- info[[k]]
      v %in% f$smooth_vars && !v %in% f$linear &&
        all(f$labels %in% setdiff(info[[j]]$labels, v))
    }, logical(1)))
  }
  dropped <- character()
  out <- vapply(seq_along(search_terms), function(j) {
    i <- info[[j]]
    cand <- i$linear %in% i$smooth_vars & !i$linear %in% linear_search
    drop <- i$linear_raw[cand][vapply(i$linear[cand], smaller_without,
                                      logical(1), j = j)]
    if (length(drop) == 0) {
      return(search_terms[j])
    }
    dropped <<- c(dropped, unquote_names(drop))
    # (as for the duplicates in select_possible_terms_size())
    tt <- terms(formula(paste("~", search_terms[j], "-",
                              paste(drop, collapse = "-"))))
    lbls <- join_lines(attr(tt, "term.labels"))
    is_grp <- grepl("\\|", lbls) & !grepl("[()]", lbls)
    lbls[is_grp] <- paste0("(", lbls[is_grp], ")")
    if (attr(tt, "intercept") == 0) {
      lbls <- c(lbls, "0")
    }
    return(paste(lbls, collapse = " + "))
  }, character(1))
  if (length(dropped)) {
    message("The linear term(s) ", paste(unique(dropped), collapse = ", "),
            " can enter the forward search only after their smooth terms ",
            "(or mo() terms), where they add nothing. They are dropped from ",
            "`search_terms`.")
  }
  return(unique(out))
}

# The size of the submodel with all of the search terms `search_terms` (not
# counting the intercept), that is, the largest size of a forward search. With
# the default search terms, this counts a linear term and a smooth term of the
# same variable as two terms (see select_possible_terms_size()).
nterms_search_all <- function(search_terms) {
  search_terms <- unique(search_terms)
  is_icpt <- search_terms == "1"
  if (all(is_icpt | is_name_label(search_terms))) {
    return(sum(!is_icpt))
  }
  return(count_terms_chosen(unique(split_plus(search_terms))) - 1L)
}

## Helper function to evaluate right hand side formulas in a context
## Caution: This does not evaluate the right-hand side of a *full formula* such
## as `y ~ x`, but the right-hand side of a *right-hand side formula* such as
## `~ x`.
## @param formula Formula to evaluate.
## @param data Data with which to evaluate.
## @return output from the evaluation
eval_rhs <- function(formula, data) {
  stopifnot(length(formula) == 2)
  eval_el2(formula = formula, data = data)
}

# Helper function to evaluate the left-hand side of a `formula` in a specific
# environment `data`. This refers to full formulas such as `y ~ 1` or `y ~ x`
# (in R, there is no such thing like a "left-hand side formula").
#
# @param formula A `formula` whose left-hand side should be evaluated.
# @param data Passed to argument `envir` of eval().
#
# @return The output from eval().
eval_lhs <- function(formula, data) {
  stopifnot(length(formula) == 3)
  eval_el2(formula = formula, data = data)
}

# Helper function to evaluate the second element of a `formula` in a specific
# environment `data`.
#
# @param formula A `formula` whose second element should be evaluated.
# @param data Passed to argument `envir` of eval().
#
# @return The output from eval().
eval_el2 <- function(formula, data) {
  eval(formula[[2]], data, environment(formula))
}

# Same as eval_el2(), but avoids evaluation of argument `data` if `formula` is
# `NULL`:
eval_el2_not_null <- function(formula, data) {
  if (!is.null(formula)) {
    return(eval_el2(formula = formula, data = data))
  } else {
    return(NULL)
  }
}

## Extract left hand side of a formula as a formula itself by removing the right
## hand side.
## @param x Formula
## @return updated formula with an intercept in the right hand side.
lhs <- function(x) {
  x <- as.formula(x)
  if (length(x) == 3L) update(x, . ~ 1) else NULL
}

# Collapse "raw" predictor terms (the columns of the model matrix, for example
# those of contrasts, dummy codings, or polynomial terms) into their
# corresponding original terms from a model formula.
#
# @param path Vector of ranked "raw" predictor terms: column names of
#   `model.matrix(formula, data = data)`.
# @param formula The model formula (from which the ranking in `path` was
#   derived).
# @param data The model data (from which the ranking in `path` was derived).
#
# @return A character vector of collapsed predictor terms, in the order of their
#   first column in `path`. These terms occur in `formula`; an element of `path`
#   that is not a column (for example `NA`) is returned as it is.
collapse_ranked_predictors <- function(path, formula, data) {
  # `data` is the model frame of search_L1(), with the contrasts of the
  # reference model:
  x <- model.matrix(formula, data = data)
  # Match the columns to the terms by the "assign" attribute (0: the
  # intercept), not by the text of the column names:
  term_idx <- attr(x, "assign")
  # The labels of a long term have line breaks (see join_lines()). Its column
  # names can also have them; join_lines() on `path` and on the column names
  # keeps the match also if `path` has joined column names:
  term_labels <- join_lines(attr(terms(formula, data = data), "term.labels"))
  path <- join_lines(path)
  term_of_col <- term_labels[term_idx[term_idx > 0]]
  path_terms <- term_of_col[match(path, join_lines(colnames(x)[term_idx > 0]))]
  path_terms[is.na(path_terms)] <- path[is.na(path_terms)]
  return(unique(path_terms))
}

split_formula_random_gamm4 <- function(formula) {
  tt <- extract_terms_response(formula)
  if (length(tt$group_terms) == 0) {
    return(nlist(formula, random = NULL))
  }
  parens_group_terms <- unlist(lapply(tt$group_terms, function(t) {
    paste0("(", t, ")")
  }))
  random <- as.formula(paste(
    "~",
    paste(parens_group_terms, collapse = " + ")
  ))
  formula <- update(formula, make_formula(c(
    tt$individual_terms, tt$interaction_terms, tt$additive_terms,
    tt$offset_terms
  )))
  return(nlist(formula, random))
}

# utility to recover the full gam + random formula from a stan_gamm4 model
#' @noRd
#' @export
formula.gamm4 <- function(x, ...) {
  formula <- x$formula
  if (is.null(x$glmod)) {
    return(formula)
  }
  ref <- extract_terms_response(x$glmod$formula)$group_terms
  ref <- unlist(lapply(ref, function(t) {
    paste0("(", t, ")")
  }))
  ref <- paste(ref, collapse = " + ")
  # Keep only the terms of the model, as for a model without group-level
  # terms. The search adds the linear terms of the smooth variables as
  # candidates.
  # (Uncorrelated group terms of one grouping factor become one `||` term
  # before flatten_formula() merges the terms of a grouping factor.)
  form <- flatten_formula(norm_group_bars(
    update(formula, paste(". ~ . + ", ref))
  ))
  # TODO (GAMMs): Once rstanarm issue #253 has been resolved, we probably need
  # to include offset terms here (in the output of formula.gamm4()) as well.
  return(form)
}
