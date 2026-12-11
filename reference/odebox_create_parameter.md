# Create an odebox ODE parameter with prior

Create an odebox ODE parameter with prior

## Usage

``` r
odebox_create_parameter(name, definition, units, prior, constraints = "")
```

## Arguments

- name:

  Name of the parameter (a valid Stan identifier)

- definition:

  Description of the parameter

- units:

  Units of the parameter

- prior:

  Stan prior string (e.g., "normal(0,1)")

- constraints:

  Stan constraints (e.g., "\<lower=0\>"). When left out (`""`), they
  follow from the prior: `"<lower=0>"` for a prior defined only for
  positive values (lognormal, gamma, exponential, Weibull, ...),
  `"<lower=0, upper=1>"` for a beta prior, `"<lower=a, upper=b>"` for
  `uniform(a, b)`, and none otherwise (e.g. a normal prior). Constraints
  you give are kept, and must stay within the values the prior allows.
