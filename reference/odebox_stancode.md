# Stan code of an odebox fit

Stan code of an odebox fit

## Usage

``` r
odebox_stancode(x, type = c("fit", "predict"))
```

## Arguments

- x:

  An `odebox_fit`

- type:

  `"fit"` for the program that was sampled, `"predict"` for the program
  used by
  [`predict.odebox_fit()`](https://jafernandez01.github.io/odebox/reference/predict.odebox_fit.md)

## Value

The code as a character vector of lines, printed with line breaks
