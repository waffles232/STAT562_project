# Knits main.Rmd to main.html from the terminal:
#   Rscript render_report.R
#
# rmarkdown needs pandoc. RStudio ships its own copy, but outside RStudio R
# may not find it. This script looks for a standalone pandoc first, then for
# the copy inside an RStudio or Quarto installation.

if (!rmarkdown::pandoc_available("1.12.3")) {
  candidates <- c(
    file.path(Sys.getenv("LOCALAPPDATA"), "Pandoc"),
    "C:/Program Files/Pandoc",
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/quarto/bin/tools",
    "C:/Program Files/RStudio/bin/pandoc",
    "C:/Program Files/Quarto/bin/tools"
  )
  found <- candidates[file.exists(file.path(candidates, "pandoc.exe"))]
  if (length(found)) {
    Sys.setenv(RSTUDIO_PANDOC = found[1])
    message("Using pandoc from ", found[1])
  } else {
    stop("pandoc not found. Install it from the VS Code terminal with:\n",
         "  winget install --id JohnMacFarlane.Pandoc\n",
         "then close and reopen VS Code and run this script again.")
  }
}
rmarkdown::render("main.Rmd")
