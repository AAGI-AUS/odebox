# odebox_function.R
#
# Helper functions for rate equations: written in R and translated to Stan,
# or written directly in Stan.

#' Helper functions for rate equations
#'
#' Helper functions keep rate equations short: a canopy's leaf area, a
#' temperature response or a smooth switch can be written once and called from
#' any equation. Write them as ordinary R functions and pass them to
#' [odebox_create_model()] in a named list,
#' `functions = list(lai = function(B, sla) sla * B)`: the list names become
#' the Stan function names. `odebox_create_function()` is only needed to add a
#' description, to declare arguments that are not real numbers, or to write the
#' function directly in Stan.
#'
#' @section Writing helpers in R:
#' odebox translates a small, scalar subset of R to Stan, the same subset that
#' rate equations use:
#'
#' * arithmetic (`+ - * / ^`, `%%`), comparisons and logical operators
#'   (`&` and `&&` both become Stan's `&&`);
#' * calls to Stan's mathematical functions, most of which share R's names
#'   (`exp`, `log`, `sqrt`, `abs`, `inv_logit`, `fmax`, ...), and to other
#'   helpers. `ceiling()` and `gamma()` become Stan's `ceil()` and `tgamma()`;
#' * local variables assigned with `<-` or `=` before the final expression;
#' * `if (cond) a else b`, as the final expression or inside one.
#'
#' The value of the last expression is returned, as in R, and an explicit
#' `return()` is also accepted. A helper sees only its arguments: parameters,
#' states and forcing variables must be passed in as arguments. Vectorised R
#' functions (`ifelse()`, `pmax()`, `sum()`, ...), indexing and loops are not
#' translated; use their scalar Stan equivalents (`if`/`else`, `fmax()`), or
#' write the function in Stan with `signature` and `body`.
#'
#' Whole numbers are written as real literals (`1` becomes `1.0`), so `1 / 2`
#' is 0.5 in Stan as in R.
#'
#' The same R function is used, unchanged, when the model is exported to
#' deSolve with [odebox_render_desolve()], so the two always agree. Stan
#' functions without an R equivalent of the same name are provided for the
#' export (see [odebox_render_desolve()]).
#'
#' @param fun An R function of scalar arguments. Not used with `signature`.
#' @param definition Optional description, written as a comment above the
#'   function in the Stan code.
#' @param types Optional named character vector of Stan types for some
#'   arguments, e.g. `c(n = "int")`. Arguments not named are `real`.
#' @param returns Stan type of the returned value.
#' @param signature,body A function written directly in Stan: the header, e.g.
#'   `"real lai(real B, real sla)"`, and a character vector of body lines,
#'   including `return`. Use these for anything the translation does not
#'   cover. The function name is read from `signature`. Helpers written in Stan
#'   need an R version for [odebox_render_desolve()].
#'
#' @return An `odebox_function` object, for the `functions` list of
#'   [odebox_create_model()].
#' @seealso [odebox_function_stan()] to see the generated Stan code.
#' @examples
#' green <- function(t, t_sen) inv_logit(-(t - t_sen) / 7)
#' lai <- function(B, t, t_sen) {
#'   sla <- 0.008
#'   sla * B * green(t, t_sen)
#' }
#' cat(odebox_function_stan(lai), sep = "\n")
#'
#' # A description, and a function written in Stan
#' f_int <- odebox_create_function(function(LAI, kappa) 1 - exp(-kappa * LAI),
#'                                 definition = "Fraction of light intercepted")
#' cat(odebox_function_stan(f_int, name = "f_int"), sep = "\n")
#' step_up <- odebox_create_function(signature = "real step_up(real x)",
#'                                   body = "return x > 0 ? 1.0 : 0.0;")
#' @export
odebox_create_function <- function(fun = NULL, definition = NULL, types = NULL,
                                   returns = "real", signature = NULL, body = NULL) {
  if (!is.null(definition) && (!is.character(definition) || length(definition) != 1)) {
    stop("`definition` must be a single string.", call. = FALSE)
  }
  if (!is.null(signature) || !is.null(body)) {
    if (!is.null(fun)) {
      stop("Give either an R function (`fun`) or Stan code (`signature` and `body`), not both.",
           call. = FALSE)
    }
    if (!is.character(signature) || length(signature) != 1) {
      stop("`signature` must be a single string, e.g. \"real lai(real B, real sla)\".",
           call. = FALSE)
    }
    if (!is.character(body) || length(body) == 0) {
      stop("`body` must be a non-empty character vector of Stan code.", call. = FALSE)
    }
    # <return type> <name>(...): the name is the identifier just before "("
    if (!grepl("^\\s*[A-Za-z].*\\s[A-Za-z][A-Za-z0-9_]*\\s*\\(", signature, perl = TRUE)) {
      stop("Cannot read the function name from signature '", signature, "'. ",
           "Write it as '<return type> <name>(<type> <argument>, ...)'.", call. = FALSE)
    }
    name <- sub("^.*?([A-Za-z][A-Za-z0-9_]*)\\s*\\(.*$", "\\1", signature, perl = TRUE)
    return(structure(list(name = name, definition = definition, signature = signature,
                          body = body, fun = NULL), class = "odebox_function"))
  }

  if (!is.function(fun) || is.primitive(fun)) {
    stop("`fun` must be an R function, e.g. function(B, sla) sla * B.", call. = FALSE)
  }
  arg_names <- names(formals(fun))
  if (!is.null(types)) {
    if (!is.character(types) || is.null(names(types)) || any(names(types) == "")) {
      stop("`types` must be a named character vector, e.g. c(n = \"int\").", call. = FALSE)
    }
    unknown <- setdiff(names(types), arg_names)
    if (length(unknown) > 0) {
      stop("`types` names arguments the function does not have: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
  }
  if (!is.character(returns) || length(returns) != 1) {
    stop("`returns` must be a single Stan type, e.g. \"real\".", call. = FALSE)
  }
  structure(list(name = NULL, definition = definition, signature = NULL, body = NULL,
                 fun = fun, types = types, returns = returns), class = "odebox_function")
}

#' Stan code of a helper function
#'
#' Shows the Stan code that odebox generates for a helper function, to check
#' the translation from R.
#'
#' @param f An R function or an `odebox_function` from
#'   [odebox_create_function()].
#' @param name Name of the function in Stan. Defaults to the name of the
#'   object passed as `f`, or the name read from the Stan signature.
#' @return A character vector of Stan code lines.
#' @export
odebox_function_stan <- function(f, name = NULL) {
  if (is.null(name)) {
    arg <- substitute(f)
    if (is.symbol(arg)) name <- as.character(arg)
  }
  if (is.function(f)) f <- odebox_create_function(f)
  if (!inherits(f, "odebox_function")) {
    stop("`f` must be an R function or an odebox_function.", call. = FALSE)
  }
  if (!is.null(f$signature)) name <- f$name
  if (is.null(name)) {
    stop("Give the function a name with `name`.", call. = FALSE)
  }
  f <- odebox_resolve_function(f, name)
  odebox_function_lines(f)
}

# Stan code lines for one resolved helper (no indentation)
odebox_function_lines <- function(f) {
  # Translated bodies are indented relative to the function; bodies written in
  # Stan are indented unless they already are
  body <- if (!is.null(f$fun)) paste0("  ", f$body) else
    ifelse(grepl("^  ", f$body), f$body, paste0("  ", f$body))
  c(if (!is.null(f$definition)) paste("//", f$definition), paste0(f$signature, " {"), body, "}")
}

# Name a helper and, for one written in R, translate it to Stan
odebox_resolve_function <- function(f, name) {
  odebox_check_name(name, "Function", reserved = c(odebox_function_reserved, "d"))
  if (is.null(f$fun)) {
    if (!identical(f$name, name)) {
      stop("Function '", name, "' is listed under a different name from its Stan signature '",
           f$signature, "'.", call. = FALSE)
    }
    return(f)
  }
  stan <- odebox_translate_function(f$fun, name, f$types, f$returns)
  f$name <- name
  f$signature <- stan$signature
  f$body <- stan$body
  f
}

#' Check and order the helper functions of a model
#'
#' Accepts R functions and `odebox_function` objects, takes each name from the
#' list names (or from a Stan signature), translates R functions to Stan and
#' orders the helpers so that each is defined before the helpers that call it.
#' @noRd
odebox_prepare_functions <- function(functions) {
  if (is.null(functions) || length(functions) == 0) return(NULL)
  if (is.function(functions) || inherits(functions, "odebox_function")) {
    stop("`functions` must be a named list, e.g. functions = list(lai = function(B, sla) sla * B).",
         call. = FALSE)
  }
  if (!is.list(functions)) {
    stop("`functions` must be a named list of R functions or odebox_function objects.",
         call. = FALSE)
  }
  list_names <- names(functions) %||% rep("", length(functions))
  out <- vector("list", length(functions))
  for (i in seq_along(functions)) {
    f <- functions[[i]]
    if (is.function(f)) f <- odebox_create_function(f)
    if (!inherits(f, "odebox_function")) {
      stop("Element ", i, " of `functions` is not an R function or an odebox_function.",
           call. = FALSE)
    }
    name <- if (!is.na(list_names[i]) && nzchar(list_names[i])) list_names[i] else f$name
    if (is.null(name)) {
      stop("Element ", i, " of `functions` has no name. Name the list elements: ",
           "functions = list(lai = function(B, sla) sla * B).", call. = FALSE)
    }
    out[[i]] <- odebox_resolve_function(f, name)
  }
  names(out) <- vapply(out, function(f) f$name, character(1))
  dup <- unique(names(out)[duplicated(names(out))])
  if (length(dup) > 0) {
    stop("Functions defined more than once: ", paste(dup, collapse = ", "), call. = FALSE)
  }

  # A helper may call others: define each before its callers
  calls <- lapply(out, function(f) {
    body <- paste(f$body, collapse = "\n")
    which(vapply(names(out), function(nm) {
      nm != f$name && grepl(paste0("(?<![A-Za-z0-9_])", nm, "\\s*\\("), body, perl = TRUE)
    }, logical(1)))
  })
  order <- tryCatch(odebox_topological_sort(unname(calls)), error = function(e) {
    stop("Helper functions call each other in a cycle: ", paste(names(out), collapse = ", "),
         call. = FALSE)
  })
  out[order]
}

# Translation from R to Stan ---------------------------------------------------

# R functions with a different name in Stan
odebox_r_stan_names <- c(ceiling = "ceil", gamma = "tgamma")

# R functions that are not translated, with a hint
odebox_r_untranslated <- c(
  ifelse = "use `if (cond) a else b`",
  pmax = "use fmax(a, b)",
  pmin = "use fmin(a, b)",
  sum = "helpers work on single numbers",
  prod = "helpers work on single numbers",
  mean = "helpers work on single numbers",
  length = "helpers work on single numbers",
  c = "helpers work on single numbers",
  seq = "helpers work on single numbers",
  rep = "helpers work on single numbers",
  `[` = "helpers work on single numbers",
  `[[` = "helpers work on single numbers",
  `$` = "helpers take their values as arguments",
  `for` = "loops are not translated",
  `while` = "loops are not translated",
  `repeat` = "loops are not translated",
  `function` = "define nested helpers separately, in the `functions` list",
  `%/%` = "use floor(a / b)",
  `%in%` = "compare with == instead",
  `::` = "call the function without the package prefix"
)

odebox_r_binary_ops <- c(`+` = "+", `-` = "-", `*` = "*", `/` = "/", `^` = "^",
                         `<` = "<", `>` = ">", `<=` = "<=", `>=` = ">=", `==` = "==",
                         `!=` = "!=", `&&` = "&&", `||` = "||", `&` = "&&", `|` = "||")

# Translate an R function to a Stan function: returns list(signature, body)
odebox_translate_function <- function(fun, name, types = NULL, returns = "real") {
  fail <- function(...) {
    stop("Cannot translate function '", name, "' to Stan: ", ..., call. = FALSE)
  }

  fmls <- formals(fun)
  arg_names <- names(fmls) %||% character(0)
  if ("..." %in% arg_names) fail("`...` arguments are not supported.")
  has_default <- vapply(fmls, function(x) !(is.symbol(x) && identical(as.character(x), "")),
                        logical(1))
  if (any(has_default)) {
    fail("arguments cannot have default values (", paste(arg_names[has_default], collapse = ", "),
         ").")
  }
  for (a in arg_names) odebox_check_name(a, paste0("Argument of '", name, "':"), reserved = character(0))
  arg_types <- stats::setNames(rep("real", length(arg_names)), arg_names)
  if (!is.null(types)) arg_types[names(types)] <- types

  signature <- paste0(returns, " ", name, "(",
                      paste(arg_types, arg_names, sep = " ", collapse = ", "), ")")

  expr <- function(e, vars) {
    if (is.null(e)) fail("an expression is empty.")
    if (is.symbol(e)) {
      nm <- as.character(e)
      if (nm %in% vars) return(nm)
      if (nm == "pi") return("pi()")
      if (nm == "Inf") return("positive_infinity()")
      if (nm %in% c("T", "F")) fail("write TRUE or FALSE in full instead of ", nm, ".")
      fail("`", nm, "` is not an argument or local variable. A helper sees only its arguments: ",
           "add `", nm, "` as an argument and pass it in from the rate equation.")
    }
    if (is.logical(e) && length(e) == 1 && !is.na(e)) return(if (e) "1" else "0")
    if (is.integer(e) && length(e) == 1 && !is.na(e)) return(as.character(e))
    if (is.double(e) && length(e) == 1 && !is.na(e)) {
      if (is.infinite(e)) return(if (e > 0) "positive_infinity()" else "negative_infinity()")
      s <- deparse(e)
      if (grepl("^[0-9]+$", s)) s <- paste0(s, ".0")
      return(s)
    }
    if (!is.call(e)) fail("`", paste(deparse(e), collapse = " "), "` cannot be used in Stan.")

    head <- e[[1]]
    if (!is.symbol(head)) fail("`", paste(deparse(e), collapse = " "), "` is not a simple call.")
    fn <- as.character(head)
    args <- as.list(e)[-1]
    if (fn %in% names(odebox_r_untranslated)) {
      fail("`", fn, "` is not translated: ", odebox_r_untranslated[[fn]], ".")
    }
    if (fn %in% c("<-", "=", "<<-", "->")) {
      fail("assignments are allowed only as statements before the final expression.")
    }
    if (fn == "(") return(paste0("(", expr(args[[1]], vars), ")"))
    if (fn == "{") {
      if (length(args) == 1) return(expr(args[[1]], vars))
      fail("a `{ }` block with several statements can only be a branch of the final `if`.")
    }
    if (fn == "if") {
      if (length(args) != 3) fail("`if` needs an `else` branch, since it must give a value.")
      return(paste0("(", expr(args[[1]], vars), " ? ", expr(args[[2]], vars), " : ",
                    expr(args[[3]], vars), ")"))
    }
    if (fn %in% c("-", "+") && length(args) == 1) {
      return(paste0(fn, expr(args[[1]], vars)))
    }
    if (fn == "!") {
      a <- args[[1]]
      inner <- expr(a, vars)
      simple <- !is.call(a) || identical(a[[1]], as.name("(")) ||
        !(as.character(a[[1]]) %in% c(names(odebox_r_binary_ops), "%%", "if", "!"))
      return(paste0("!", if (simple) inner else paste0("(", inner, ")")))
    }
    if (fn %in% names(odebox_r_binary_ops) && length(args) == 2) {
      return(paste(expr(args[[1]], vars), odebox_r_binary_ops[[fn]], expr(args[[2]], vars)))
    }
    if (fn == "%%") {
      return(paste0("fmod(", expr(args[[1]], vars), ", ", expr(args[[2]], vars), ")"))
    }
    if (grepl("^%.*%$", fn)) fail("the operator `", fn, "` is not translated.")
    if (fn == "return") fail("`return()` can only be the final statement.")
    if (!is.null(names(args)) && any(nzchar(names(args)))) {
      fail("Stan has no named arguments; call `", fn, "()` with positional arguments only.")
    }
    if (fn == "log" && length(args) != 1) fail("`log()` takes one argument in Stan; use log(x) / log(base).")
    stan_fn <- if (fn %in% names(odebox_r_stan_names)) odebox_r_stan_names[[fn]] else fn
    if (!grepl("^[A-Za-z][A-Za-z0-9_]*$", stan_fn)) fail("`", fn, "` is not a Stan function name.")
    paste0(stan_fn, "(", paste(vapply(args, expr, character(1), vars = vars), collapse = ", "), ")")
  }

  is_assignment <- function(s) {
    is.call(s) && as.character(s[[1]]) %in% c("<-", "=")
  }

  # Translate statements; the last one gives the return value
  block <- function(stmts, vars, indent) {
    if (length(stmts) == 0) fail("the function body is empty.")
    lines <- character(0)
    n <- length(stmts)
    for (i in seq_len(n)) {
      s <- stmts[[i]]
      if (i < n) {
        if (!is_assignment(s)) {
          fail("only assignments (`x <- ...`) can come before the final expression; found `",
               paste(deparse(s), collapse = " "), "`.")
        }
        lhs <- s[[2]]
        if (!is.symbol(lhs)) fail("assign to a plain name, not `", paste(deparse(lhs), collapse = " "), "`.")
        nm <- as.character(lhs)
        if (nm %in% arg_names) fail("argument `", nm, "` cannot be changed; assign to a new name.")
        value <- expr(s[[3]], vars)
        if (nm %in% vars) {
          lines <- c(lines, paste0(indent, nm, " = ", value, ";"))
        } else {
          odebox_check_name(nm, paste0("Local variable of '", name, "':"), reserved = character(0))
          lines <- c(lines, paste0(indent, "real ", nm, " = ", value, ";"))
          vars <- c(vars, nm)
        }
      } else {
        lines <- c(lines, tail_stmt(s, vars, indent))
      }
    }
    lines
  }

  as_stmts <- function(s) {
    if (is.call(s) && identical(s[[1]], as.name("{"))) as.list(s)[-1] else list(s)
  }

  tail_stmt <- function(s, vars, indent) {
    if (is_assignment(s)) {
      fail("the last statement is an assignment; end with the value to return.")
    }
    if (is.call(s) && identical(s[[1]], as.name("return"))) {
      if (length(s) != 2) fail("`return()` needs one value.")
      return(paste0(indent, "return ", expr(s[[2]], vars), ";"))
    }
    if (is.call(s) && identical(s[[1]], as.name("if"))) {
      # if / else if / else chain, each branch a block ending in its value
      inner <- paste0(indent, "  ")
      lines <- character(0)
      opener <- "if ("
      repeat {
        if (length(s) != 4) fail("`if` needs an `else` branch, since it must give a value.")
        lines <- c(lines, paste0(indent, opener, expr(s[[2]], vars), ") {"),
                   block(as_stmts(s[[3]]), vars, inner))
        s <- s[[4]]
        if (is.call(s) && identical(s[[1]], as.name("if"))) {
          opener <- "} else if ("
          next
        }
        return(c(lines, paste0(indent, "} else {"), block(as_stmts(s), vars, inner),
                 paste0(indent, "}")))
      }
    }
    paste0(indent, "return ", expr(s, vars), ";")
  }

  list(signature = signature, body = block(as_stmts(body(fun)), arg_names, ""))
}
