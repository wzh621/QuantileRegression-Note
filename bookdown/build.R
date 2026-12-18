# 从仓库根目录运行 Rscript bookdown/build.R，或在 bookdown 内运行 Rscript build.R。
args <- commandArgs(trailingOnly = FALSE)
entry <- sub("^--file=", "", args[grepl("^--file=", args)])
if (length(entry)) setwd(dirname(normalizePath(entry[1])))

bookdown::render_book("index.Rmd", "bookdown::gitbook")
dir.create("_book/downloads", showWarnings = FALSE)
file.copy(list.files("downloads", pattern = "[.](R|csv|tex)$", full.names = TRUE),
          "_book/downloads", overwrite = TRUE)
file.copy("styles.css", "_book/styles.css", overwrite = TRUE)
status <- system2("python3", "tools/finalize_html.py")
if (status != 0) stop("Bookdown 网页资源复制失败")
