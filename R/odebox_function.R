# odebox_function.R
#
# Helper functions for rate equations: written in R and translated to Stan,
# or written directly in Stan.

#' Create a helper function for rate equations
#'
#' Helper functions keep rate equations short: a canopy's leaf area, a
#' temperature response or a smooth switch can be written once and called from
#' any rate equation or other helper. They are declared like states and
#' parameters, and passed to [odebox_create_model()] in a list,
#' `functions = list(lai_function, green_function)`.
#'
#' @section Writing the equation:
#' `equation` is a one-sided formula in R, translated to Stan. odebox
#' translates a small subset of R, the same subset that rate equations use:
#'
#' * arithmetic (`+ - * / ^`, `%%`), comparisons and logical operators
#'   (`&` and `&&` both become Stan's `&&`);
#' * calls to Stan's mathematical functions, most of which share R's names
#'   (`exp`, `log`, `sqrt`, `abs`, `inv_logit`, `fmax`, ...), and to other
#'   helpers. `ceiling()` and `gamma()` become Stan's `ceil()` and `tgamma()`;
#' * within braces, `~ { ... }`, local variables assigned with `<-` or `=`
#'   before the final expression;
#' * `if (cond) a else b`, as the final expression or inside one.
#'
#' The value of the last expression is returned. A helper sees only its
#' arguments: parameters, states, forcing variables and the time `t` must be
#' passed in as arguments. Vectorised R functions (`ifelse()`, `pmax()`,
#' `sum()`, ...), indexing and loops are not translated; use their Stan
#' equivalents for single numbers (`if`/`else`, `fmax()`), or write the body in
#' Stan with `stan`.
#'
#' Whole numbers are written as real numbers (`1` becomes `1.0`), so `1 / 2`
#' is 0.5 in Stan as in R.
#'
#' The same equation is used in R when the model is exported to deSolve with
#' [odebox_render_desolve()], so the two always agree. Stan functions without
#' an R equivalent of the same name are provided for the export (see
#' [odebox_render_desolve()]).
#'
#' Printing the helper shows its Stan code.
#'
#' @param name Name of the function, used to call it in rate equations.
#' @param definition Description, written as a comment above the function in
#'   the Stan code.
#' @param units Units of the returned value.
#' @param arguments Names of the arguments, in the order the function is
#'   called with, e.g. `c("B", "t", "t_sen")`.
#' @param equation One-sided formula giving the returned value from the
#'   arguments, e.g. `~ 0.008 * B * green(t, t_sen)`. Use braces for local
#'   variables: `~ { sla <- 0.008; sla * B }`.
#' @param types Optional named character vector of Stan types for some
#'   arguments, e.g. `c(n = "int")`. Arguments not named are `real`.
#' @param returns Stan type of the returned value.
#' @param stan Optional body of the function written directly in Stan, as a
#'   character vector of lines including `return`, for anything the
#'   translation does not cover. It replaces the translation of `equation` in
#'   the Stan program; `equation` is then used only for the deSolve export, and
#'   can be left out if the model is not exported.
#'
#' @return An `odebox_function` object, for the `functions` list of
#'   [odebox_create_model()].
#' @examples
#' green_function <- odebox_create_function(
#'   name = "green",
#'   definition = "Green fraction of the canopy",
#'   units = "-",
#'   arguments = c("t", "t_sen"),
#'   equation = ~ inv_logit(-(t - t_sen) / 7)
#' )
#' lai_function <- odebox_create_function(
#'   name = "lai",
#'   definition = "Green leaf area index",
#'   units = "m2/m2",
#'   arguments = c("B", "t", "t_sen"),
#'   equation = ~ {
#'     lar <- 0.008
#'     lar * B * green(t, t_sen)
#'   }
#' )
#' lai_function
#'
#' # A body written in Stan, with the same function in R for deSolve
#' step_function <- odebox_create_function(
#'   name = "step_up", definition = "1 above zero, 0 otherwise", units = "-",
#'   arguments = "x", equation = ~ if (x > 0) 1 else 0,
#'   stan = "return x > 0 ? 1.0 : 0.0;"
#' )
#' @export
odebox_create_function <- function(name, definition, units, arguments, equation = NULL,
                                   types = NULL, returns = "real", stan = NULL) {
  odebox_check_name(name, "Function", reserved = c(odebox_function_reserved, "d"))
  if (!is.character(definition) || length(definition) != 1) {
    stop("Function '", name, "': `definition` must be a single string.", call. = FALSE)
  }
  if (!is.character(units) || length(units) != 1) {
    stop("Function '", name, "': `units` must be a single string.", call. = FALSE)
  }
  if (!is.character(arguments) || anyNA(arguments)) {
    stop("Function '", name, "': `arguments` must be a character vector of argument names, ",
         "e.g. c(\"B\", \"t\").", call. = FALSE)
  }
  for (a in arguments) {
    odebox_check_name(a, paste0("Argument of '", name, "':"), reserved = character(0))
  }
  dup <- unique(arguments[duplicated(arguments)])
  if (length(dup) > 0) {
    stop("Function '", name, "' has arguments named more than once: ",
         paste(dup, collapse = ", "), call. = FALSE)
  }
  if (!is.null(equation) && (!inherits(equation, "formula") || length(equation) != 2)) {
    stop("Function '", name, "': `equation` must be a one-sided formula, e.g. ~ 0.008 * B.",
         call. = FALSE)
  }
  if (is.null(equation) && is.null(stan)) {
    stop("Function '", name, "' needs `equation` (or its body in Stan, `stan`).", call. = FALSE)
  }
  if (!is.null(stan) && (!is.character(stan) || length(stan) == 0 || anyNA(stan))) {
    stop("Function '", name, "': `stan` must be a character vector of Stan code lines.",
         call. = FALSE)
  }
  if (!is.null(types)) {
    if (!is.character(types) || is.null(names(types)) || any(names(types) == "")) {
      stop("`types` must be a named character vector, e.g. c(n = \"int\").", call. = FALSE)
    }
    unknown <- setdiff(names(types), arguments)
    if (length(unknown) > 0) {
      stop("Function '", name, "': `types` names arguments it does not have: ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }
  }
  if (!is.character(returns) || length(returns) != 1) {
    stop("`returns` must be a single Stan type, e.g. \"real\".", call. = FALSE)
  }

  # The equation as an R function of the arguments, for the translation and
  # for deSolve
  fun <- NULL
  if (!is.null(equation)) {
    fun <- function() NULL
    formals(fun) <- stats::setNames(rep(list(quote(expr = )), length(arguments)), arguments)
    body(fun) <- equation[[2]]
    environment(fun) <- baseenv()
  }

  arg_types <- stats::setNames(rep("real", length(arguments)), arguments)
  if (!is.null(types)) arg_types[names(types)] <- types
  signature <- paste0(returns, " ", name, "(",
                      paste(arg_types, arguments, sep = " ", collapse = ", "), ")")
  body <- if (!is.null(stan)) stan else
    odebox_translate_function(fun, name, types, returns)$body

  structure(list(
    name = name,
    definition = definition,
    units = units,
    arguments = arguments,
    equation = equation,
    signature = signature,
    body = body,
    stan = !is.null(stan),
    fun = fun
  ), class = "odebox_function")
}

#' @export
print.odebox_function <- function(x, ...) {
  cat("Helper function '", x$name, "': ", x$definition, " (", x$units, ")\n", sep = "")
  if (!is.null(x$equation)) {
    cat("Equation: ", x$name, "(", paste(x$arguments, collapse = ", "), ") = ",
        paste(deparse(x$equation[[2]]), collapse = "\n"), "\n", sep = "")
  }
  cat("Stan code", if (x$stan) " (written in Stan)" else "", ":\n", sep = "")
  cat(odebox_function_lines(x), sep = "\n")
  invisible(x)
}

# Stan code lines for one helper (no indentation)
odebox_function_lines <- function(f) {
  # Translated bodies are indented relative to the function; bodies written in
  # Stan are indented unless they already are
  body <- if (!f$stan) paste0("  ", f$body) else
    ifelse(grepl("^  ", f$body), f$body, paste0("  ", f$body))
  c(paste("//", f$definition), paste0(f$signature, " {"), body, "}")
}

#' Check and order the helper functions of a model
#'
#' Takes a list of `odebox_function` objects and orders them so that each is
#' defined before the helpers that call it.
#' @noRd
odebox_prepare_functions <- function(functions) {
  if (is.null(functions) || length(functions) == 0) return(NULL)
  if (inherits(functions, "odebox_function")) functions <- list(functions)
  if (!is.list(functions) || is.function(functions)) {
    stop("`functions` must be a list of helper functions from odebox_create_function().",
         call. = FALSE)
  }
  for (i in seq_along(functions)) {
    if (!inherits(functions[[i]], "odebox_function")) {
      hint <- if (is.function(functions[[i]])) {
        paste0(" Declare it with odebox_create_function(name, definition, units, arguments, ",
               "equation), e.g. equation = ~ 0.008 * B.")
      } else ""
      stop("Element ", i, " of `functions` is not a helper function from ",
           "odebox_create_function().", hint, call. = FALSE)
    }
  }
  out <- unname(functions)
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
