# The vignettes fit Stan models, which needs CmdStan, so they are knitted
# here rather than when the package is built or checked (CRAN and the website
# builder have no CmdStan). Each vignettes/<name>.Rmd.orig is the source;
# knitting it writes vignettes/<name>.Rmd, with the results and the figures
# (vignettes/figures/) included.
#
# Rebuild after changing the package or any .Rmd.orig. Install the current
# version first, as the vignettes load the installed package; run from the
# package root:
#   devtools::install()
#   source("vignettes/precompile.R")

local({
  old <- setwd("vignettes")
  on.exit(setwd(old))
  # knitr overwrites figures with the same name. The folder is not deleted
  # first: with the package in OneDrive, syncing the deletion can remove
  # figures written just after it.

  for (orig in list.files(pattern = "\\.Rmd\\.orig$")) {
    message("Knitting ", orig)
    knitr::knit(orig, output = sub("\\.orig$", "", orig), quiet = TRUE, envir = new.env())
  }
})
