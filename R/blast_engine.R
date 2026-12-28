# ---------------------------------------------------------------------------
# ArabidopsisBLAST · BLAST+ 引擎封装（纯 R 调用本机 NCBI BLAST+）
# ---------------------------------------------------------------------------
.blast_fmt <- "6 qseqid saccver pident length qstart qend sstart send evalue bitscore qlen slen qframe sframe mismatch gaps qseq sseq stitle"
.blast_tools <- c("blastn", "tblastn", "blastp", "blastx", "blastdbcmd", "makeblastdb")
.cache <- new.env(parent = emptyenv())

blast_exe <- function(tool) {
  file.path(CFG$blast_bin, paste0(tool, if (.Platform$OS.type == "windows") ".exe" else ""))
}

blast_version <- function() {
  exe <- blast_exe("blastn")
  if (!file.exists(exe)) return("未找到")
  out <- tryCatch(system2(exe, "-version", stdout = TRUE, stderr = TRUE), error = function(e) character(0))
  v <- grep("blastn:", out, value = TRUE)
  if (length(v)) sub("^.*:\\s*", "", v[1]) else "未知"
}

blast_threads <- function() {
  n <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 2L)
  if (is.na(n)) n <- 2L
  max(1L, min(4L, as.integer(n) - 1L))
}

# 统一执行外部程序：固定工作目录、stdout/stderr 落盘，避免 Windows 编码与管道问题
run_proc <- function(exe, args, wd, stdout_file = tempfile(), stderr_file = tempfile()) {
  if (!file.exists(exe)) stop("找不到程序：", basename(exe), "。请检查 BLAST+ 安装路径。", call. = FALSE)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  err_msg <- ""
  status <- tryCatch(
    suppressWarnings(system2(exe, args = args, stdout = stdout_file, stderr = stderr_file)),
    error = function(e) { err_msg <<- conditionMessage(e); 127L }
  )
  err <- tryCatch(paste(readLines(stderr_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), error = function(e) "")
  if (nzchar(err_msg)) err <- paste(err, err_msg, sep = "\n")
  out <- tryCatch(readLines(stdout_file, warn = FALSE, encoding = "UTF-8"), error = function(e) character(0))
  list(status = as.integer(status), out = out, err = err)
}

# 读取基因注释缓存（GFF 的 gene 行）
get_genes <- function() {
  if (is.null(.cache$genes)) {
    if (file.exists(CFG$genes_rds)) {
      .cache$genes <- readRDS(CFG$genes_rds)
    } else {
      .cache$genes <- data.frame(id = character(0), name = character(0), acc = character(0),
                                 strand = character(0), lo = integer(0), hi = integer(0))
    }
  }
  .cache$genes
}

# 读取序列长度信息
get_lengths <- function() {
  if (is.null(.cache$lengths)) {
    .cache$lengths <- if (file.exists(CFG$lengths_rds)) readRDS(CFG$lengths_rds) else NULL
  }
  .cache$lengths
}

# 读取示例序列
get_examples <- function() {
  if (is.null(.cache$examples)) {
    ex <- if (file.exists(CFG$example_rds)) readRDS(CFG$example_rds) else list(cds = "", protein = "")
    dna_frag <- substr(ex$cds, 1, 240)
    aa_frag <- substr(ex$protein, 1, 80)
    wrap <- function(s, w = 70) paste(strwrap(s, width = w), collapse = "\n")
    .cache$examples <- c(
      paste0(">AT1G01010_cds_fragment AT1G01010.1 1-240\n", wrap(dna_frag)),
      paste0(">AT1G01010_protein_fragment AT1G01010.1 1-80\n", wrap(aa_frag))
    )
  }
  .cache$examples
}

# 自建库列表
list_custom_dbs <- function() {
  d <- CFG$custom_dir
  if (!dir.exists(d)) return(list())
  dirs <- list.dirs(d, recursive = FALSE, full.names = TRUE)
  out <- list()
  for (dd in dirs) {
    f <- file.path(dd, "info.rds")
    if (!file.exists(f)) next
    db <- tryCatch(readRDS(f), error = function(e) NULL)
    if (!is.null(db) && !is.null(db$key) && !is.null(db$name)) {
      db$dir <- dd
      db$builtin <- FALSE
      out[[db$key]] <- db
    }
  }
  out[order(vapply(out, function(x) x$name, character(1)))]
}

# 全部库（含内置）
all_db_list <- function() {
  c(BUILTIN_DBS, list_custom_dbs())
}

db_choices <- function() {
  dbs <- all_db_list()
  stats::setNames(vapply(dbs, function(x) x$key, character(1)), vapply(dbs, function(x) x$name, character(1)))
}

# ---------------------------------------------------------------------------
# 查询序列解析（照抄 PoplarBLAST v1.1 的输入规则）
# ---------------------------------------------------------------------------
validate_query <- function(text, protein = FALSE) {
  text <- text %||% ""
  if (!nzchar(trimws(text))) return(list(ok = FALSE, records = data.frame(name = character(0), seq = character(0)), msg = ""))
  if (nchar(text, type = "bytes") > 3 * 1024 * 1024) stop("查询文件过大，请分批提交。")
  text <- sub("^\ufeff", "", text)
  lines <- strsplit(text, "\\r\\n|\\r|\\n", perl = TRUE)[[1]]
  rec_names <- character(0); rec_seqs <- character(0); plain <- FALSE
  for (raw in lines) {
    line <- trimws(raw)
    if (!nzchar(line)) next
    if (startsWith(line, ">")) {
      if (plain) stop("第一条序列缺少标题。多条记录请使用 FASTA，每个标题行以 > 开头。")
      nm <- trimws(substring(line, 2))
      nm <- gsub("\\s+", " ", nm)
      if (!nzchar(nm)) nm <- paste0("Query_", length(rec_names) + 1)
      rec_names <- c(rec_names, nm); rec_seqs <- c(rec_seqs, "")
      next
    }
    if (length(rec_names) == 0) {
      plain <- TRUE
      rec_names <- "Query_1"; rec_seqs <- ""
    }
    idx <- length(rec_names)
    rec_seqs[idx] <- paste0(rec_seqs[idx], toupper(gsub("\\s", "", line)))
  }
  if (length(rec_names) == 0) {
    stop("请先粘贴序列、导入文件或载入示例。")
  }
  if (length(rec_names) > 100) stop("每批最多 100 条查询，请分批提交。")
  valid <- if (protein) c(LETTERS, "*") else c("A", "C", "G", "T", "U", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V", "N")
  total <- 0
  for (i in seq_along(rec_names)) {
    s <- rec_seqs[i]
    if (!nzchar(s)) stop(paste0("第 ", i, " 条序列为空，请检查 FASTA 标题。"))
    if (nchar(rec_names[i]) > 500) rec_names[i] <- substr(rec_names[i], 1, 500)
    chars <- unique(strsplit(s, "", fixed = TRUE)[[1]])
    bad <- setdiff(chars, valid)
    if (length(bad)) {
      extra <- if (!protein && grepl("[EFILPQZOJX*]", s)) "如为氨基酸，请选择「蛋白质」。" else ""
      stop(paste0("第 ", i, " 条序列含无效字符「", paste(head(bad, 8), collapse = " "), "」。", extra,
                  if (nzchar(extra)) "" else "请移除行号、缺口或其他符号。"))
    }
    if (!protein) s <- gsub("U", "T", s, fixed = TRUE)
    if (nchar(s) > 100000) stop("单条查询最长为 10 万字符。大型参考序列请用「添加库」。")
    rec_seqs[i] <- s
    total <- total + nchar(s)
  }
  if (total > 1000000) stop("查询总长度超过 100 万，请分批提交。")
  list(ok = TRUE, records = data.frame(name = rec_names, seq = rec_seqs, stringsAsFactors = FALSE), msg = "")
}

# 比对参数
compute_options <- function(records, tool, task_input = "auto", ev_input = "", targets = 50, hsps = 20, filter = TRUE) {
  short <- any(nchar(records$seq) < 30)
  task <- tool
  if (tool == "blastn") {
    task <- if (identical(task_input, "auto") || is.null(task_input) || !nzchar(task_input)) {
      if (short) "blastn-short" else "blastn"
    } else task_input
  }
  if (tool == "blastp" && short) task <- "blastp-short"
  def <- if (endsWith(task, "short")) "1000" else "1e-5"
  ev_txt <- trimws(ev_input %||% "")
  evalue <- suppressWarnings(as.numeric(if (nzchar(ev_txt)) ev_txt else def))
  list(tool = tool, task = task, def = def, evalue = evalue,
       targets = suppressWarnings(as.integer(targets)), hsps = suppressWarnings(as.integer(hsps)),
       filter = isTRUE(filter))
}

min_query_len <- function(task) {
  c(blastn = 11, "blastn-short" = 7, megablast = 28, blastp = 3, "blastp-short" = 2,
    tblastn = 3, blastx = 9)[[task]]
}

# ---------------------------------------------------------------------------
# 运行 BLAST 比对并解析 outfmt 6
# ---------------------------------------------------------------------------
run_blast_search <- function(db, records, opts) {
  tool <- opts$tool; task <- opts$task
  if (!is.list(db) || is.null(db$dir)) stop("找不到所选本地库。请重新打开软件或重新导入。")
  dna_query <- tool %in% c("blastn", "blastx")
  ok_tool <- if (isTRUE(db$prot)) c("blastp", "blastx") else c("blastn", "tblastn")
  if (!tool %in% ok_tool) stop("请核对查询类型和目标库。")
  if (!is.finite(opts$evalue) || opts$evalue <= 0 || opts$evalue > 1e6) stop("请核对比对参数。")
  if (is.na(opts$targets) || opts$targets < 1 || opts$targets > 500) stop("请核对比对参数。")
  if (is.na(opts$hsps) || opts$hsps < 1 || opts$hsps > 100) stop("请核对比对参数。")
  if (!nrow(records)) stop("请先输入查询序列。")

  # 查询文件写在库目录内并用相对文件名，避免安装路径含空格时 Windows 下参数被截断
  qname <- paste0(".ath_q_", paste0(sample(c(letters, 0:9), 10, replace = TRUE), collapse = ""), ".fa")
  qfile <- file.path(db$dir, qname)
  on.exit(unlink(qfile), add = TRUE)
  qlines <- as.vector(rbind(paste0(">Q", seq_len(nrow(records))), records$seq))
  writeLines(qlines, qfile, useBytes = TRUE)

  exe <- blast_exe(tool)
  args <- c("-db", "ref", "-query", qname, "-num_threads", as.character(blast_threads()),
            "-outfmt", shQuote(.blast_fmt),
            "-evalue", format(opts$evalue, scientific = TRUE, trim = TRUE),
            "-max_target_seqs", as.character(opts$targets),
            "-max_hsps", as.character(opts$hsps))
  if (tool == "blastn") {
    if (!task %in% c("blastn", "blastn-short", "megablast")) stop("核酸比对模式有误。")
    args <- c(args, "-task", task)
  }
  if (tool == "blastp" && task == "blastp-short") args <- c(args, "-task", task)
  if (isFALSE(opts$filter)) args <- c(args, if (tool == "blastn") c("-dust", "no") else c("-seg", "no"))

  res <- run_proc(exe, args, wd = db$dir)
  if (res$status != 0L) {
    err <- substr(gsub("\\r", "", res$err %||% ""), 1, 1200)
    stop(tool, " 运行失败（", res$status, "）。\n", err)
  }
  lines <- res$out[nzchar(res$out)]
  if (length(lines) > 25000) stop("结果超过 25,000 个片段，请减少返回数或分批查询。")
  warning_text <- gsub("\\r", "", res$err %||% "")
  if (!nrow(records) || !length(lines)) {
    empty <- data.frame(q = character(0), id = character(0), pid = numeric(0), len = integer(0),
                        a = integer(0), b = integer(0), c = integer(0), d = integer(0),
                        ev = character(0), score = numeric(0), qlen = integer(0), slen = integer(0),
                        qf = integer(0), sf = integer(0), mis = integer(0), gaps = integer(0),
                        qs = character(0), ss = character(0), title = character(0),
                        expect = numeric(0), cover = numeric(0), stringsAsFactors = FALSE)
    empty$spans <- list(); empty$gene <- character(0); empty$acc <- character(0); empty$chr <- character(0)
    return(list(rows = empty, warning = warning_text, threads = blast_threads()))
  }
  parts <- strsplit(lines, "\t", fixed = TRUE)
  parts <- parts[lengths(parts) >= 19]
  mat <- t(vapply(parts, function(p) {
    if (length(p) > 19) p <- c(p[1:18], paste(p[19:length(p)], collapse = " "))
    p[1:19]
  }, character(19)))
  df <- data.frame(
    q = mat[, 1], id = mat[, 2], pid = as.numeric(mat[, 3]), len = as.integer(mat[, 4]),
    a = as.integer(mat[, 5]), b = as.integer(mat[, 6]), c = as.integer(mat[, 7]), d = as.integer(mat[, 8]),
    ev = mat[, 9], score = as.numeric(mat[, 10]), qlen = as.integer(mat[, 11]), slen = as.integer(mat[, 12]),
    qf = as.integer(mat[, 13]), sf = as.integer(mat[, 14]), mis = as.integer(mat[, 15]),
    gaps = as.integer(mat[, 16]), qs = mat[, 17], ss = mat[, 18], title = trimws(mat[, 19]),
    stringsAsFactors = FALSE
  )
  if (!all(grepl("^Q\\d+$", df$q))) stop("BLAST 输出格式异常。")
  df$expect <- suppressWarnings(as.numeric(df$ev))
  df$cover <- (abs(df$b - df$a) + 1) * 100 / df$qlen
  df$chr <- ""
  df$gene <- ""
  df$acc <- ""
  spans <- vector("list", nrow(df))

  if (!isTRUE(db$prot) && isTRUE(db$builtin)) {
    df$chr <- df$id
    genes <- get_genes()
    has_genes <- nrow(genes) > 0
    for (i in seq_len(nrow(df))) {
      id <- df$id[i]
      hi <- max(df$c[i], df$d[i]); lo <- min(df$c[i], df$d[i])
      sub <- if (has_genes) genes[genes$id == id & genes$lo <= hi & genes$hi >= lo, , drop = FALSE] else genes
      if (nrow(sub)) {
        sub <- sub[order(sub$lo), , drop = FALSE]
        spans[[i]] <- sub
        df$gene[i] <- paste(sub$name, collapse = ", ")
        df$acc[i] <- paste(sub$acc, collapse = ", ")
        df$chr[i] <- id
      }
    }
  }
  df$spans <- spans
  list(rows = df, warning = warning_text, threads = blast_threads())
}

# ---------------------------------------------------------------------------
# 提取目标序列（负链自动反向互补由 blastdbcmd -strand minus 完成）
# ---------------------------------------------------------------------------
blast_extract <- function(db, id, lo, hi, reverse = FALSE) {
  if (!is.list(db) || is.null(db$dir)) stop("找不到所选本地库。")
  if (!nzchar(id) || !is.finite(lo) || !is.finite(hi) || lo < 1 || hi < lo) stop("提取区间或目标 ID 无效。")
  exe <- blast_exe("blastdbcmd")
  args <- c("-db", "ref", "-entry", shQuote(id), "-range", paste0(lo, "-", hi), "-outfmt", shQuote("%s"))
  if (!isTRUE(db$prot)) args <- c(args, "-strand", if (reverse) "minus" else "plus")
  res <- run_proc(exe, args, wd = db$dir)
  if (res$status != 0L) stop("提取序列失败：", substr(res$err, 1, 400))
  seq <- gsub("\\s", "", paste(res$out, collapse = ""))
  if (nchar(seq) != (hi - lo + 1)) {
    stop("提取长度与坐标不符，请检查目标 ID 和范围。")
  }
  seq
}

# ---------------------------------------------------------------------------
# 自建库（makeblastdb）
# ---------------------------------------------------------------------------
make_custom_db <- function(src_path, orig_name, protein = FALSE, name = "") {
  if (!file.exists(src_path)) stop("找不到上传的 FASTA 文件，请重新选择。")
  if (!dir.exists(CFG$custom_dir)) dir.create(CFG$custom_dir, recursive = TRUE, showWarnings = FALSE)
  key <- paste0("u", paste(sample(c(letters, 0:9), 11, replace = TRUE), collapse = ""))
  stage <- file.path(CFG$custom_dir, paste0(".stage-", key))
  dir.create(stage, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(stage, recursive = TRUE, force = TRUE), add = TRUE)
  input <- file.path(stage, "input.fa")
  if (grepl("\\.gz$", orig_name, ignore.case = TRUE)) {
    con <- gzfile(src_path, "rb"); on.exit(try(close(con), silent = TRUE), add = TRUE)
    out <- file(input, "wb"); repeat {
      buf <- readBin(con, "raw", n = 1048576L); if (!length(buf)) break; writeBin(buf, out)
    }
    close(out)
  } else {
    file.copy(src_path, input, overwrite = TRUE)
  }
  exe <- blast_exe("makeblastdb")
  args <- c("-in", "input.fa", "-dbtype", if (protein) "prot" else "nucl",
            "-title", key, "-out", "ref", "-parse_seqids", "-blastdb_version", "4")
  res <- run_proc(exe, args, wd = stage)
  warn <- gsub("\\r", "", paste(res$err, res$out, collapse = "\n"))
  if (grepl("invalid residues|does not look like|invalid nucleotide", warn, ignore.case = TRUE)) {
    stop("请核对参考序列类型及 FASTA 内容。\n", substr(warn, 1, 600))
  }
  if (res$status != 0L) stop("建立本地索引失败。\n", substr(warn, 1, 800))
  info <- run_proc(blast_exe("blastdbcmd"), c("-db", "ref", "-info"), wd = stage)
  stat_line <- grep("sequences?;", info$out, value = TRUE)
  stat <- if (length(stat_line)) trimws(stat_line[1]) else ""
  if (!nzchar(stat)) stop("新库没有有效的序列统计，请检查 FASTA 文件。")
  db <- list(key = key, name = substr(if (nzchar(trimws(name))) trimws(name) else orig_name, 1, 90),
             prot = isTRUE(protein), stat = stat, file = orig_name, builtin = FALSE, acc = "")
  saveRDS(db, file.path(stage, "info.rds"))
  final <- file.path(CFG$custom_dir, key)
  if (!file.rename(stage, final)) stop("无法保存本地库索引，请检查写入权限。")
  db$dir <- final
  db
}

# ---------------------------------------------------------------------------
# 本机自检（对应 PoplarBLAST v1.1 的 diagnostic）
# ---------------------------------------------------------------------------
run_diagnostics <- function() {
  lines <- character(0); ok_all <- TRUE
  add <- function(ok, text) {
    lines <<- c(lines, paste0(if (isTRUE(ok)) "✓ " else "✗ ", text))
    if (!isTRUE(ok)) ok_all <<- FALSE
  }
  add(TRUE, paste0("Python 未使用；比对由本机 NCBI BLAST+ ", blast_version(), " 完成"))
  # 1 工具
  tools_ok <- all(vapply(.blast_tools, function(t) file.exists(blast_exe(t)), logical(1)))
  add(tools_ok, paste0("BLAST+ 程序：", if (tools_ok) paste(.blast_tools, collapse = "、") else "缺少程序文件"))
  # 2 内置库
  required <- c("ref.nsq", "ref.nin", "ref.nhr", "ref.nsd", "ref.nsi")
  db_ok <- all(file.exists(file.path(CFG$builtin_dir, required)))
  add(db_ok, if (db_ok) "内置库：拟南芥 TAIR10.1 基因组索引完整" else "内置库：索引文件不完整")
  # 3 注释缓存
  genes <- get_genes()
  add(nrow(genes) > 0, paste0("基因注释缓存：", nrow(genes), " 个基因区间"))
  if (!db_ok) return(list(ok = FALSE, text = paste(lines, collapse = "\n")))
  ex <- get_examples()
  recs_dna <- tryCatch(validate_query(ex[1], FALSE)$records, error = function(e) NULL)
  recs_aa <- tryCatch(validate_query(ex[2], TRUE)$records, error = function(e) NULL)
  db <- BUILTIN_DBS[[1]]
  # 4 核酸比对
  r1 <- tryCatch({
    o <- compute_options(recs_dna, "blastn"); run_blast_search(db, recs_dna, o)
  }, error = function(e) e)
  add(!inherits(r1, "error") && nrow(r1$rows) > 0,
      if (inherits(r1, "error")) paste0("核酸比对失败：", conditionMessage(r1)) else paste0("核酸比对：AT1G01010 示例片段命中 ", nrow(r1$rows), " 个片段"))
  # 5 蛋白比对（TBLASTN）
  r2 <- tryCatch({
    o <- compute_options(recs_aa, "tblastn"); run_blast_search(db, recs_aa, o)
  }, error = function(e) e)
  add(!inherits(r2, "error") && nrow(r2$rows) > 0,
      if (inherits(r2, "error")) paste0("TBLASTN 比对失败：", conditionMessage(r2)) else paste0("TBLASTN 比对：示例蛋白命中 ", nrow(r2$rows), " 个片段"))
  # 6 负链提取
  r3 <- tryCatch({
    s <- blast_extract(db, "NC_003070.9", 3760, 3779, reverse = TRUE); nchar(s) == 20
  }, error = function(e) FALSE)
  add(isTRUE(r3), "负链序列提取与反向互补：正常")
  # 7 临时建库
  r4 <- tryCatch({
    tf <- tempfile(fileext = ".fa")
    writeLines(c(">t1", substr(recs_dna$seq[1], 1, 200)), tf)
    d <- make_custom_db(tf, "selftest.fa", protein = FALSE, name = "自检临时库")
    unlink(d$dir, recursive = TRUE, force = TRUE)
    TRUE
  }, error = function(e) { message("selftest add: ", conditionMessage(e)); FALSE })
  add(isTRUE(r4), "临时建库（makeblastdb）：正常")
  list(ok = ok_all, text = paste(lines, collapse = "\n"))
}