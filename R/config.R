# ---------------------------------------------------------------------------
# ArabidopsisBLAST · 配置文件（R 语言重写 PoplarBLAST v1.1 框架）
# ---------------------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

APP_TITLE <- "拟南芥 BLAST"
APP_VERSION <- "1.1.0"

# 目录：默认取 app.R 所在目录
APP_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)

detect_blast_bin <- function() {
  env <- Sys.getenv("BLAST_BIN", "")
  if (nzchar(env) && dir.exists(env)) return(normalizePath(env, winslash = "/"))
  exe <- Sys.which("blastn")
  if (nzchar(exe)) return(dirname(normalizePath(exe, winslash = "/")))
  exe_name <- paste0("blastn", if (.Platform$OS.type == "windows") ".exe" else "")
  # 便携打包版：BLAST+ 放在程序目录旁的 runtime/blast（或 blast）
  candidates <- c(
    file.path(APP_ROOT, "runtime", "blast"),
    file.path(dirname(APP_ROOT), "runtime", "blast"),
    file.path(APP_ROOT, "blast"),
    file.path(dirname(APP_ROOT), "blast"),
    "D:/Program Files/TBtool/TBtools/bin", "/usr/local/bin", "/usr/bin"
  )
  hit <- candidates[file.exists(file.path(candidates, exe_name))]
  if (length(hit)) return(hit[1])
  stop("未找到 NCBI BLAST+。请把 blastn 加入 PATH，或设置环境变量 BLAST_BIN 指向 BLAST+ 的 bin 目录。")
}

CFG <- list(
  root         = APP_ROOT,
  blast_bin    = detect_blast_bin(),
  db_dir       = file.path(APP_ROOT, "db"),
  builtin_dir  = file.path(APP_ROOT, "db", "ath_genome"),
  custom_dir   = file.path(APP_ROOT, "db", "custom"),
  genes_rds    = file.path(APP_ROOT, "db", "ath_genes.rds"),
  lengths_rds  = file.path(APP_ROOT, "db", "ath_lengths.rds"),
  example_rds  = file.path(APP_ROOT, "data", "example_AT1G01010.rds")
)

# 内置参考库（对应 PoplarBLAST v1.1 的内置库列表；拟南芥目前本地只有基因组）
BUILTIN_DBS <- list(
  ath_genome = list(
    key = "ath_genome",
    name = "拟南芥 TAIR10.1 · 基因组",
    title = "拟南芥 Col-0 · TAIR10.1",
    kind = "参考基因组",
    acc = "GCF_000001735.4",
    prot = FALSE,
    builtin = TRUE,
    dir = CFG$builtin_dir,
    metrics = list(
      list("组装长度", "119.1", "Mb"),
      list("染色体", "5", "条"),
      list("注释基因", "33,468", "个")
    ),
    caption = "5 条染色体（NC_003070.9–NC_003076.8），比对还包含线粒体与叶绿体序列。"
  )
)

# 全部数据库（内置 + 自建）
all_dbs <- function() {
  c(BUILTIN_DBS, list_custom_dbs())
}

get_db <- function(key) {
  dbs <- all_dbs()
  if (key %in% names(dbs)) dbs[[key]] else dbs[[1]]
}

# 比对程序匹配（与 PoplarBLAST v1.1 一致）
program_of <- function(db, protein) {
  if (isTRUE(db$prot)) {
    if (protein) "blastp" else "blastx"
  } else {
    if (protein) "tblastn" else "blastn"
  }
}

METHOD_TEXT <- c(
  blastn  = "在目标核酸序列中搜索正、负链匹配",
  tblastn = "将目标核酸按六个阅读框翻译后比对",
  blastp  = "直接搜索与查询相似的蛋白质",
  blastx  = "将查询核酸按六个阅读框翻译后搜索蛋白库"
)

# 数据库总览统计（页脚）
db_summary_text <- function() {
  n <- length(all_dbs())
  paste0(n, " 个本地库")
}

# ---------------------------------------------------------------------------
# 小工具
# ---------------------------------------------------------------------------
esc <- function(x) {
  x <- as.character(x %||% "")
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&#39;", x, fixed = TRUE)
  x
}

fmt_num <- function(n) {
  formatC(as.numeric(n), format = "d", big.mark = ",")
}

fmt_pct <- function(v) paste0(formatC(as.numeric(v), format = "f", digits = 2), "%")

safe_name <- function(s) {
  s <- as.character(s %||% "")
  s <- gsub('[<>:"/\\\\|?*\\x00-\\x1f]', "_", s, perl = TRUE)
  s <- gsub("\\s+", "_", s)
  substr(s, 1, 80)
}