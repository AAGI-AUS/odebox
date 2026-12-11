# Create a helper function for rate equations

Helper functions keep rate equations short: a canopy's leaf area, a
temperature response or a smooth switch can be written once and called
from any rate equation or other helper. They are declared like states
and parameters, and passed to
[`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md)
in a list, `functions = list(lai_function, green_function)`.

## Usage

``` r
odebox_create_function(
  name,
  definition,
  units,
  arguments,
  equation = NULL,
  types = NULL,
  returns = "real",
  stan = NULL
)
```

## Arguments

- name:

  Name of the function, used to call it in rate equations.

- definition:

  Description, written as a comment above the function in the Stan code.

- units:

  Units of the returned value.

- arguments:

  Names of the arguments, in the order the function is called with, e.g.
  `c("B", "t", "t_sen")`.

- equation:

  One-sided formula giving the returned value from the arguments, e.g.
  `~ 0.008 * B * green(t, t_sen)`. Use braces for local variables:
  `~ { sla <- 0.008; sla * B }`.

- types:

  Optional named character vector of Stan types for some arguments, e.g.
  `c(n = "int")`. Arguments not named are `real`.

- returns:

  Stan type of the returned value.

- stan:

  Optional body of the function written directly in Stan, as a character
  vector of lines including `return`, for anything the translation does
  not cover. It replaces the translation of `equation` in the Stan
  program; `equation` is then used only for the deSolve export, and can
  be left out if the model is not exported.

## Value

An `odebox_function` object, for the `functions` list of
[`odebox_create_model()`](https://jafernandez01.github.io/odebox/reference/odebox_create_model.md).

## Writing the equation

`equation` is a one-sided formula in R, translated to Stan. odebox
translates a small subset of R, the same subset that rate equations use:

- arithmetic (`+ - * / ^`, `%%`), comparisons and logical operators (`&`
  and `&&` both become Stan's `&&`);

- calls to Stan's mathematical functions, most of which share R's names
  (`exp`, `log`, `sqrt`, `abs`, `inv_logit`, `fmax`, ...), and to other
  helpers. [`ceiling()`](https://rdrr.io/r/base/Round.html) and
  [`gamma()`](https://rdrr.io/r/base/Special.html) become Stan's
  `ceil()` and `tgamma()`;

- within braces, `~ { ... }`, local variables assigned with `<-` or `=`
  before the final expression;

- `if (cond) a else b`, as the final expression or inside one.

The value of the last expression is returned. A helper sees only its
arguments: parameters, states, forcing variables and the time `t` must
be passed in as arguments. Vectorised R functions
([`ifelse()`](https://rdrr.io/r/base/ifelse.html),
[`pmax()`](https://rdrr.io/r/base/Extremes.html),
[`sum()`](https://rdrr.io/r/base/sum.html), ...), indexing and loops are
not translated; use their Stan equivalents for single numbers
(`if`/`else`, `fmax()`), or write the body in Stan with `stan`.

Whole numbers are written as real numbers (`1` becomes `1.0`), so
`1 / 2` is 0.5 in Stan as in R.

The same equation is used in R when the model is exported to deSolve
with
[`odebox_render_desolve()`](https://jafernandez01.github.io/odebox/reference/odebox_render_desolve.md),
so the two always agree. Stan functions without an R equivalent of the
same name are provided for the export (see
[`odebox_render_desolve()`](https://jafernandez01.github.io/odebox/reference/odebox_render_desolve.md)).

Printing the helper shows its Stan code.

## Examples

``` r
green_function <- odebox_create_function(
  name = "green",
  definition = "Green fraction of the canopy",
  units = "-",
  arguments = c("t", "t_sen"),
  equation = ~ inv_logit(-(t - t_sen) / 7)
)
lai_function <- odebox_create_function(
  name = "lai",
  definition = "Green leaf area index",
  units = "m2/m2",
  arguments = c("B", "t", "t_sen"),
  equation = ~ {
    lar <- 0.008
    lar * B * green(t, t_sen)
  }
)
lai_function
#> Helper function 'lai': Green leaf area index (m2/m2)
#> Equation: lai(B, t, t_sen) = {
#>     lar <- 0.008
#>     lar * B * green(t, t_sen)
#> }
#> Stan code:
#> // Green leaf area index
#> real lai(real B, real t, real t_sen) {
#>   real lar = 0.008;
#>   return lar * B * green(t, t_sen);
#> }

# A body written in Stan, with the same function in R for deSolve
step_function <- odebox_create_function(
  name = "step_up", definition = "1 above zero, 0 otherwise", units = "-",
  arguments = "x", equation = ~ if (x > 0) 1 else 0,
  stan = "return x > 0 ? 1.0 : 0.0;"
)
```
