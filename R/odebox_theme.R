# Figure style taken from the package logo: used by plot.odebox_fit() and,
# through vignettes/_theme.R, by every figure in the vignettes. Internal.
#
# Roles:
#   teal / coral  the two groups of a comparison (teal darker, so the pair
#                 stays distinct for colour-blind readers)
#   coral + peach a single fitted curve and its interval bands
#   ink           observed data points
#   sand          forcing inputs (weather): context, not the result
#   text / text2  titles, and axis text, lines, legends and captions:
#                 neutral greys, so the figures read as publication figures
#                 and the brand colours stay with the data
#   ref           reference lines (e.g. a true curve, dashed)
odebox_pal <- c(
  ink   = "#2E4D50",  # dark slate: the "odebox" lettering
  text  = "#1A1A1A",  # titles, axis titles, facet titles
  text2 = "#3D3D3D",  # axis tick labels
  axis  = "#4D4D4D",  # axis lines and ticks, legend text, subtitles, captions
  ref   = "#4D4D4D",  # reference lines
  teal  = "#00707A",  # the leaves
  coral = "#F07A5A",  # the hex border and the curve
  peach = "#FEAE97",  # the hex fill
  cream = "#F8F0E9",  # light neutral, diverging midpoint
  sand  = "#A8998C",  # the stem: forcing inputs
  grid  = "#ECE7E2"
)

odebox_theme <- function(base_size = 11) {
  pal <- odebox_pal
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = pal[["grid"]], linewidth = 0.3),
      axis.line = ggplot2::element_line(colour = pal[["axis"]], linewidth = 0.3),
      axis.ticks = ggplot2::element_line(colour = pal[["axis"]], linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = pal[["text2"]]),
      axis.title = ggplot2::element_text(colour = pal[["text"]]),
      plot.title = ggplot2::element_text(colour = pal[["text"]], face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = pal[["axis"]]),
      plot.caption = ggplot2::element_text(colour = pal[["axis"]], hjust = 0),
      plot.caption.position = "plot",
      strip.text = ggplot2::element_text(face = "bold", colour = pal[["text"]], hjust = 0),
      legend.position = "top", legend.justification = "left",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(colour = pal[["axis"]]),
      panel.spacing = ggplot2::unit(1.2, "lines")
    )
}
