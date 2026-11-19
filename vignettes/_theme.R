# Figure style for the vignettes, taken from the package logo. Sourced (hidden)
# by every vignettes/*.Rmd.orig, so the plotting code shown in the vignettes
# stays plain ggplot2. The theme lives in R/odebox_theme.R, so plot() on a fit
# matches the other figures; the colours used in the vignettes are written as
# hex codes in the code itself, so each chunk runs on its own:
#   teal  #00707A  first group           coral #F07A5A  second group, fitted curve
#   ink   #2E4D50  observed data         ref   #4D4D4D  true / reference curves
#   sand  #A8998C  forcing (weather)

ggplot2::theme_set(odebox:::odebox_theme())

# bayesplot: chains in a teal ramp, on the same theme. With four chains,
# bayesplot uses slots 1, 3, 5 and 6, so even the lightest slot is a mid teal
# that stays visible as a trace line.
bayesplot::color_scheme_set(c("#5FA5A9", "#3E9197", "#00707A", "#005961", "#004A51", "#002F33"))
bayesplot::bayesplot_theme_set(odebox:::odebox_theme())
