# 一键启动 ArabidopsisBLAST（双击或 Rscript run.R）
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
root <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
} else normalizePath(getwd(), winslash = "/", mustWork = FALSE)
setwd(root)
library(shiny)
shiny::runApp(root, launch.browser = TRUE, host = "127.0.0.1", port = 7788)