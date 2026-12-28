# ---------------------------------------------------------------------------
# ArabidopsisBLAST · 主程序（R / Shiny 单文件入口）
# 用法：在本目录下执行
#   & "D:\Program Files\R\bin\Rscript.exe" app.R
# 或在 R 控制台：shiny::runApp("," 当前目录路径")
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg)) {
  this_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
  if (file.exists(file.path(this_dir, "R", "config.R"))) setwd(this_dir)
}

library(shiny)

source(file.path("R", "config.R"))
source(file.path("R", "blast_engine.R"))
source(file.path("R", "ui.R"))
source(file.path("R", "server.R"))

shinyApp(ui = app_ui(), server = server)