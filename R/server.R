# ---------------------------------------------------------------------------
# ArabidopsisBLAST · Shiny 服务端（对应 PoplarBLAST v1.1 的 app.js + main.cjs 逻辑）
# ---------------------------------------------------------------------------
server <- function(input, output, session) {
  rv <- reactiveValues(
    mode = "dna", db_key = "ath_genome", view = "home",
    rows = NULL, active = NULL, filtered_n = 0L,
    result_version = 0L, db_version = 0L,
    page = 0L, hit_index = 0L, detail_open = FALSE,
    extracted = NULL, extract_err = "",
    dialog = NULL, diag_text = "", toast = "", toast_nonce = 0L,
    error = "", warnings = "", task_sel = "auto"
  )
  page_size <- 60L

  db <- reactive({ get_db(rv$db_key) })
  tool <- reactive({ program_of(db(), rv$mode == "protein") })
  examples <- get_examples()

  # ------------------------------ 左侧面板 ---------------------------------
  output$tool_badge <- renderUI({ tags$span(class = "badge", id = "tool", toupper(tool())) })

  output$mode_tabs <- renderUI({
    tags$div(class = "tabs", id = "modes",
      actionButton("dna", label = HTML(paste0(icon_svg("dna"), "核酸")),
                   class = paste("tab-btn", if (rv$mode == "dna") "active"),
                   `aria-pressed` = if (rv$mode == "dna") "true" else "false"),
      actionButton("protein", label = HTML(paste0(icon_svg("prot"), "蛋白质")),
                   class = paste("tab-btn", if (rv$mode == "protein") "active"),
                   `aria-pressed` = if (rv$mode == "protein") "true" else "false")
    )
  })

  output$db_wrap <- renderUI({
    rv$db_version; rv$db_key
    selectInput("db", NULL, choices = db_choices(), selected = rv$db_key, selectize = FALSE, width = "100%")
  })

  output$method_text <- renderUI({ tags$span(METHOD_TEXT[[tool()]]) })

  parsed <- reactive({
    input$query
    tryCatch(validate_query(input$query %||% "", rv$mode == "protein"),
             error = function(e) list(ok = FALSE, records = data.frame(name = character(0), seq = character(0)),
                                      msg = conditionMessage(e)))
  })

  output$count_text <- renderUI({
    p <- parsed(); txt <- input$query %||% ""
    if (!p$ok && nzchar(p$msg)) return(tags$span("检查输入"))
    n <- sum(nchar(p$records$seq))
    tags$span(paste0(nrow(p$records), " 条序列  ·  ", fmt_num(n), if (rv$mode == "protein") " aa" else " nt"))
  })

  output$type_hint <- renderUI({
    p <- parsed(); msg <- ""
    if (!p$ok && nzchar(p$msg)) msg <- p$msg
    if (p$ok && rv$mode == "protein" && any(grepl("^[ACGTUN]+$", p$records$seq) & nchar(p$records$seq) >= 10))
      msg <- "包含仅由 A、C、G、T、U、N 组成的序列，请确认是否为蛋白质。"
    if (p$ok && tool() == "tblastn" && any(nchar(p$records$seq) < 25))
      msg <- "短肽可能无法得到显著命中。可适当放宽 E 值，或改用注释蛋白库。"
    if (!nzchar(msg)) return(NULL)
    tags$p(id = "typeHint", class = "warn", msg)
  })

  opts_preview <- reactive({
    p <- parsed(); tl <- tool()
    recs <- if (p$ok) p$records else data.frame(name = "x", seq = "")
    compute_options(recs, tl, rv$task_sel, input$ev %||% "", input$targets %||% 50, input$hsps %||% 20, isTRUE(input$filter))
  })

  output$preview_text <- renderUI({
    o <- opts_preview()
    ev <- trimws(input$ev %||% "")
    tags$span(paste0(if (endsWith(o$task, "short")) "短序列 · " else "", "E ≤ ", if (nzchar(ev)) substr(ev, 1, 10) else o$def))
  })

  output$task_wrap <- renderUI({
    if (tool() != "blastn") return(NULL)
    tags$label(id = "taskWrap", class = "wide", "核酸模式",
      selectInput("task", NULL,
        choices = c("自动选择" = "auto", "标准 BLASTN" = "blastn", "短序列 BLASTN-short" = "blastn-short", "高相似度 MegaBLAST" = "megablast"),
        selected = rv$task_sel, selectize = FALSE))
  })

  observeEvent(input$task, { if (!is.null(input$task)) rv$task_sel <- input$task })

  output$error_msg <- renderUI({
    rv$error
    if (!nzchar(rv$error)) return(NULL)
    tags$div(id = "error", role = "alert", rv$error)
  })

  # 模式切换
  set_mode <- function(p) {
    if (rv$mode == p) return()
    old_ex <- examples[if (rv$mode == "protein") 2 else 1]
    cur <- input$query %||% ""
    rv$mode <- p
    if (identical(trimws(cur), trimws(old_ex))) {
      updateTextAreaInput(session, "query", value = examples[if (p == "protein") 2 else 1])
    }
    rv$error <- ""
  }
  observeEvent(input$dna, { if (rv$mode != "dna") set_mode("dna") }, ignoreInit = TRUE)
  observeEvent(input$protein, { if (rv$mode != "protein") set_mode("protein") }, ignoreInit = TRUE)

  observeEvent(input$demo, {
    updateTextAreaInput(session, "query", value = examples[if (rv$mode == "protein") 2 else 1])
    rv$error <- ""
  })
  observeEvent(input$clear, {
    updateTextAreaInput(session, "query", value = "")
    rv$error <- ""
  })

  # 数据库切换
  observeEvent(input$db, {
    if (is.null(input$db) || identical(input$db, rv$db_key)) return()
    rv$db_key <- input$db
    rv$view <- "home"; rv$rows <- NULL; rv$active <- NULL; rv$detail_open <- FALSE
    rv$error <- ""; rv$page <- 0L
  })
  output$footer_stat <- renderUI({ rv$db_version; tags$span(db_summary_text()) })

  # ------------------------------ 首页概览 ---------------------------------
  home_panel <- function() {
    d <- db(); key <- rv$db_key; prot <- rv$mode == "protein"
    art <- HTML(paste0(
      '<svg viewBox="0 0 360 160" preserveAspectRatio="xMaxYMid slice"><g stroke="#9fd3a4" opacity=".55" fill="none" stroke-width=".95">',
      paste(vapply(0:18, function(i) paste0('<path d="M', 14 + i * 10, ' 192 Q', 165 + i * 5, ' ', 142 - i * 5, ' ', 202 + i * 14, ' -24"/>'), character(1)), collapse = ""),
      '<path stroke-width="2.7" d="M-4 168Q174 154 356 -8"/>',
      paste(vapply(0:12, function(i) paste0('<path d="M', i * 23 + 25, ' ', 165 - i * 5 - i * i * .55, 'Q', i * 23 + 93, ' ', 156 - i * 3 - i * i * .65, ' 385 ', 201 - i * 10, '"/>'), character(1)), collapse = ""),
      '</g></svg>'
    ))
    hero <- tags$div(class = "hero", art,
      tags$div(class = "eyebrow", d$kind %||% paste0("自建", if (isTRUE(d$prot)) "蛋白质" else "核酸", "库")),
      tags$h1(d$title %||% d$name),
      tags$p(d$acc %||% d$file %||% "")
    )
    overview <- tags$div(class = "overview")
    if (!is.null(d$metrics)) {
      overview <- tagAppendChild(overview, tags$div(class = "metrics",
        lapply(d$metrics, function(m) tags$div(tags$p(m[[1]]), tags$strong(m[[2]]), tags$small(m[[3]])))))
    }
    lens <- get_lengths()
    if (isTRUE(d$builtin) && !is.null(lens)) {
      chr <- lens[grepl("chromosome", lens$desc, ignore.case = TRUE), , drop = FALSE]
      mx <- max(chr$length); top <- ceiling(mx / 1e7) * 1e7
      grid <- lapply(0:floor(top / 1e7), function(i) tags$div(class = "grid", style = paste0("bottom:", i * 1e7 / top * 100, "%"),
                                                              tags$span(paste0(i * 10, if (i == floor(top / 1e7)) " Mb" else ""))))
      groups <- lapply(seq_len(nrow(chr)), function(i) {
        tags$div(class = "group", title = paste0(chr$id[i], "  ", fmt_num(chr$length[i]), " bp"),
          tags$span(sub("^NC_0+", "", chr$id[i])),
          tags$i(style = paste0("height:", round(chr$length[i] / top * 100, 1), "%;background:#4f9d62"),
                 title = paste0(chr$id[i], "  ", fmt_num(chr$length[i]), " bp  ·  ", chr$desc[i])))
      })
      overview <- tagAppendChild(overview, tags$div(class = "chart",
        tags$div(class = "titleRow", tags$h3("染色体长度"), tags$div(class = "legend", tags$span(tags$i(style = "background:#4f9d62"), "chr"))),
        tags$div(class = "plot", grid, groups),
        tags$div(class = "caption", d$caption %||% "")
      ))
    } else if (!is.null(d$acc) && nzchar(d$acc %||% "")) {
      overview <- tagAppendChild(overview, tags$div(
        tags$h3("坐标与注释"),
        tags$p(style = "margin-top:10px", "本库来自内置参考注释。命中位置以编码序列碱基（bp）计。点击结果行，可查看命中详情并保存目标序列。"),
        tags$p(style = "margin-top:10px", "若要获取染色体上的位置或两侧 DNA，请将目标数据库切换到对应的基因组。")
      ))
    } else {
      overview <- tagAppendChild(overview, tags$div(
        tags$h3("本地 FASTA 索引"),
        tags$p(style = "margin:10px 0", d$stat %||% "")
      ))
    }
    hint_txt <- paste0(METHOD_TEXT[[tool()]], "。", if (isTRUE(d$builtin)) "可先点击「载入示例」，再按「开始比对」查看拟南芥示例片段。" else "请粘贴或导入要查询的序列。")
    overview <- tagAppendChild(overview, tags$div(class = "hint", icon_svg("info"),
      tags$div(tags$h3(paste0(toupper(tool()), " · ", if (prot) "蛋白质" else "核酸", "查询")), tags$p(hint_txt))))
    tagList(div(id = "home", class = "scroll", hero, overview))
  }

  # ------------------------------ 结果面板 ---------------------------------
  output$workspace_ui <- renderUI({
    rv$view; rv$db_key; rv$mode; rv$result_version
    if (rv$view == "busy") {
      return(tags$div(id = "busy",
        tags$div(class = "spinner"),
        tags$h2(paste0("正在运行 ", toupper(tool()))),
        tags$p("任务在本机运行，请稍候。"),
        tags$p("比对由本地 BLAST+ 完成。")))
    }
    if (rv$view != "results" || is.null(rv$active)) return(home_panel())
    a <- rv$active; nq <- nrow(a$queries)
    qchoices <- c(stats::setNames("all", "全部查询"),
                  stats::setNames(as.character(seq_len(nq) - 1L), paste0(seq_len(nq), " · ", a$queries$name)))
    tagList(
      div(id = "results",
        div(id = "resultHead",
          div(class = "titleRow",
            h2("比对结果 ", uiOutput("result_num", inline = TRUE)),
            div(class = "inline",
              downloadButton("export_tsv", label = HTML(paste0(icon_svg("download"), "导出 TSV")), class = "secondary"),
              actionButton("return_home", label = icon_svg("close"), class = "icon", title = "返回参考库概览", `aria-label` = "返回概览")
            )),
          tags$p(id = "desc", paste(c(a$db$name, toupper(a$task), paste0("E ≤ ", a$evalue), paste0(nq, " 条查询"), paste0(a$elapsed, " 秒")), collapse = "  ·  ")),
          uiOutput("revision_hint"),
          uiOutput("warnings_ui"),
          div(class = "tools",
            div(style = if (nq == 1) "display:none" else "width:33%",
              selectInput("qFilter", NULL, choices = qchoices, selected = "all", selectize = FALSE, width = "100%")),
            tags$input(id = "search", type = "search", class = "form-control", placeholder = "搜索染色体、ID 或基因", `aria-label` = "筛选结果"),
            selectInput("sort", NULL,
              choices = c("得分优先" = "score", "E 值优先" = "expect", "一致率优先" = "pid", "覆盖率优先" = "cover", "目标位置" = "pos"),
              selected = "score", selectize = FALSE, width = "130px")
          )
        ),
        div(class = "scroll", id = "tableArea", uiOutput("result_table")),
        div(class = "bottom", uiOutput("result_pager", inline = TRUE))
      )
    )
  })

  output$result_num <- renderUI({ rv$result_version; tags$span(id = "num", paste0(fmt_num(rv$filtered_n), " 个片段")) })

  output$revision_hint <- renderUI({
    if (is.null(rv$active)) return(NULL)
    if (identical(input$query %||% "", rv$active$input)) return(NULL)
    tags$p(class = "warn", id = "revision", style = "margin-bottom:10px", "输入已更改。当前显示上一次的结果，请重新比对以更新。")
  })

  output$warnings_ui <- renderUI({
    rv$result_version
    if (!nzchar(rv$warnings %||% "")) return(NULL)
    tags$details(id = "warnings", tags$summary("查看 BLAST 提示"), tags$pre(rv$warnings))
  })

  observeEvent(input$return_home, { rv$error <- ""; rv$view <- "home"; rv$detail_open <- FALSE })

  # 过滤、排序、分页
  observeEvent(input$search, { rv$page <- 0L })
  observeEvent(input$qFilter, { rv$page <- 0L; rv$detail_open <- FALSE })
  observeEvent(input$sort, { rv$page <- 0L; rv$detail_open <- FALSE })
  observeEvent(input$prev, { if (rv$page > 0) rv$page <- rv$page - 1L }, ignoreInit = TRUE)
  observeEvent(input[["next"]], {
    n <- nrow(filtered_rows()); pages <- max(1L, ceiling(n / page_size))
    if (rv$page < pages - 1L) rv$page <- rv$page + 1L
  }, ignoreInit = TRUE)

  filtered_rows <- reactive({
    rv$rows; rv$active; input$search; input$qFilter; input$sort
    df <- rv$rows
    if (is.null(df) || !nrow(df)) return(df)
    a <- rv$active
    df$qi <- as.integer(sub("^Q", "", df$q))
    df$name <- a$queries$name[df$qi]
    qf <- input$qFilter %||% "all"
    if (!identical(qf, "all") && nzchar(qf)) df <- df[df$qi == as.integer(qf) + 1L, , drop = FALSE]
    term <- tolower(trimws(input$search %||% ""))
    if (nzchar(term)) {
      hay <- tolower(paste(df$id, df$chr, df$gene, df$acc, df$title, df$name))
      df <- df[grepl(term, hay, fixed = TRUE), , drop = FALSE]
    }
    key <- input$sort %||% "score"
    ord <- if (key == "pos") order(df$id, pmin(df$c, df$d), df$score) else if (key == "expect") order(df$expect, -df$score) else if (key == "pid") order(-df$pid, -df$score) else if (key == "cover") order(-df$cover, -df$score) else order(-df$score)
    df <- df[ord, , drop = FALSE]
    df
  })

  observe({ rv$filtered_n <- nrow(filtered_rows()) })

  output$result_table <- renderUI({
    df <- filtered_rows(); a <- rv$active; rv$page
    if (is.null(df)) return(NULL)
    n <- nrow(df); if (rv$page >= max(1, ceiling(n / page_size))) rv$page <- 0L
    base <- rv$page * page_size
    idx <- seq_len(n)
    idx <- idx[idx > base & idx <= base + page_size]
    d <- a$db; prot <- isTRUE(d$prot); genomic <- !prot && isTRUE(d$builtin)
    multi <- nrow(a$queries) > 1
    rows_html <- lapply(idx, function(i) {
      r <- df[i, , drop = FALSE]
      label <- if (genomic && nzchar(r$chr)) r$chr else r$id
      sub <- if (multi) paste0("Q", r$qi, " · ") else ""
      if (nzchar(r$gene)) sub <- paste0(sub, r$gene)
      else if (genomic) sub <- paste0(sub, r$id)
      strand <- if (prot) "" else if (r$c > r$d) HTML('<span class="strand neg">−</span>') else HTML('<span class="strand">+</span>')
      onclick <- paste0("Shiny.setInputValue('row_click',{index:", i - 1L, ",nonce:", as.integer(Sys.time()), "+Math.random()})")
      tags$tr(`data-row` = i - 1L, tabindex = "0", title = paste0("查看 ", r$id, " 的比对详情"), onclick = onclick,
        tags$td(tags$b(label), if (nzchar(sub)) tags$small(sub)),
        tags$td(paste0(fmt_num(r$c), "–", fmt_num(r$d), " "), strand),
        tags$td(fmt_pct(r$pid)),
        tags$td(fmt_pct(r$cover), tags$div(class = "meter", tags$div(style = paste0("width:", min(100, r$cover), "%")))),
        tags$td(r$ev),
        tags$td(r$score),
        tags$td(icon_svg("right"))
      )
    })
    headers <- tags$tr(
      tags$th(if (multi) "目标 / 基因 / 查询" else "目标 / 基因"),
      tags$th(paste0("命中位置 (", if (prot) "aa" else "bp", ")")),
      tags$th(title = "相同的碱基或氨基酸占比对长度的比例", "一致率"),
      tags$th(title = "该片段覆盖的查询区间占查询全长的比例", "覆盖率"),
      tags$th("E 值"), tags$th("得分"), tags$th("")
    )
    term_active <- nzchar(trimws(input$search %||% "")) || !identical(input$qFilter %||% "all", "all")
    empty <- if (!n) {
      if (nrow(rv$rows) > 0 && term_active)
        tags$div(id = "empty", tags$h3("没有符合筛选条件的片段"), tags$p("可清除搜索词，或切换到全部查询。"))
      else
        tags$div(id = "empty", tags$h3("未找到符合条件的片段"), tags$p("请核对序列类型和参考库，或在比对参数中放宽 E 值上限。"))
    } else NULL
    tagList(tags$table(tags$thead(headers), tags$tbody(id = "rows", rows_html)), empty)
  })

  output$result_pager <- renderUI({
    df <- filtered_rows(); n <- nrow(df); base <- rv$page * page_size
    pages <- max(1L, ceiling(n / page_size))
    tags$span(
      tags$span(id = "pageInfo", if (n) paste0(fmt_num(base + 1), "–", fmt_num(min(n, base + page_size)), " / ", fmt_num(n), "　点击行查看详情") else "共 0 个片段"),
      tags$span(class = "pager",
        actionButton("prev", label = icon_svg("left"), class = "icon", `aria-label` = "上一页"),
        tags$span(id = "page", paste0(rv$page + 1L, " / ", pages)),
        actionButton("next", label = icon_svg("right"), class = "icon", `aria-label` = "下一页")
      )
    )
  })

  # ------------------------------ 运行比对 ---------------------------------
  observeEvent(input$run, {
    p <- parsed()
    if (!p$ok) { rv$error <- if (nzchar(p$msg)) p$msg else "请先粘贴序列、导入文件或载入示例。"; return() }
    records <- p$records
    tl <- tool()
    o <- compute_options(records, tl, rv$task_sel, input$ev %||% "", input$targets %||% 50, input$hsps %||% 20, isTRUE(input$filter))
    minimum <- min_query_len(o$task)
    if (any(nchar(records$seq) < minimum)) {
      rv$error <- paste0("当前模式的查询序列至少需要 ", minimum, if (rv$mode == "protein") " aa。" else " nt。"); return()
    }
    if (!is.finite(o$evalue) || o$evalue <= 0 || o$evalue > 1e6 ||
        is.na(o$targets) || o$targets < 1 || o$targets > 500 ||
        is.na(o$hsps) || o$hsps < 1 || o$hsps > 100) {
      rv$error <- "请检查参数。E 值须大于 0 且不超过 1e6，目标数为 1–500，片段数为 1–100。"; return()
    }
    rv$error <- ""
    d <- db()
    active <- list(queries = records, db = d, input = input$query %||% "", tool = o$tool, task = o$task,
                   evalue = o$evalue, def = o$def, targets = o$targets, hsps = o$hsps, filter = o$filter)
    t0 <- Sys.time()
    out <- tryCatch(run_blast_search(d, records, o), error = function(e) e)
    if (inherits(out, "error")) {
      rv$error <- conditionMessage(out); rv$view <- "home"; return()
    }
    active$elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
    active$threads <- out$threads
    rv$rows <- out$rows; rv$active <- active; rv$warnings <- out$warning
    rv$result_version <- rv$result_version + 1L
    rv$view <- "results"; rv$page <- 0L; rv$hit_index <- 0L; rv$detail_open <- FALSE
    rv$extracted <- NULL; rv$extract_err <- ""
  })

  # ------------------------------ 命中详情 ---------------------------------
  observeEvent(input$row_click, {
    idx <- suppressWarnings(as.integer(input$row_click$index))
    df <- filtered_rows()
    if (is.na(idx) || idx < 0 || idx >= nrow(df)) return()
    rv$hit_index <- idx + 1L
    rv$detail_open <- TRUE; rv$extracted <- NULL; rv$extract_err <- ""
  })
  observeEvent(input$closeDetail, { rv$detail_open <- FALSE }, ignoreInit = TRUE)
  observeEvent(input$backHit, { if (rv$hit_index > 1L) { rv$hit_index <- rv$hit_index - 1L; rv$extracted <- NULL; rv$extract_err <- "" } }, ignoreInit = TRUE)
  observeEvent(input$nextHit, {
    n <- nrow(filtered_rows())
    if (rv$hit_index < n) { rv$hit_index <- rv$hit_index + 1L; rv$extracted <- NULL; rv$extract_err <- "" }
  }, ignoreInit = TRUE)

  current_hit <- reactive({
    df <- filtered_rows(); i <- rv$hit_index
    if (is.null(df) || i < 1L || i > nrow(df)) return(NULL)
    df[i, , drop = FALSE]
  })

  alignment_text <- function(r, tl) {
    qs <- r$qs; ss <- r$ss
    stepQ <- (if (tl == "blastx") 3 else 1) * (if (r$a > r$b) -1 else 1)
    stepS <- (if (tl == "tblastn") 3 else 1) * (if (r$c > r$d) -1 else 1)
    q <- r$a; s <- r$c; n <- nchar(qs); out <- character(0)
    starts <- seq(1, n, by = 60)
    for (i in starts) {
      x <- substr(qs, i, min(i + 59, n)); y <- substr(ss, i, min(i + 59, n))
      xs <- strsplit(x, "", fixed = TRUE)[[1]]; ys <- strsplit(y, "", fixed = TRUE)[[1]]
      qnext <- q + sum(xs != "-") * stepQ
      snext <- s + sum(ys != "-") * stepS
      mid <- paste(ifelse(xs == ys, "|", ifelse(xs == "-" | ys == "-", " ", ".")), collapse = "")
      out <- c(out, paste0(
        sprintf("Query %9d  %s  %d", q, x, qnext - sign(stepQ)), "\n",
        strrep(" ", 17), mid, "\n",
        sprintf("Sbjct %9d  %s  %d", s, y, snext - sign(stepS))
      ))
      q <- qnext; s <- snext
    }
    paste(out, collapse = "\n\n")
  }

  output$detail_ui <- renderUI({
    if (!isTRUE(rv$detail_open)) return(NULL)
    r <- current_hit(); if (is.null(r)) return(NULL)
    a <- rv$active; d <- a$db; prot <- isTRUE(d$prot); genomic <- !prot && isTRUE(d$builtin)
    tl <- a$tool; df <- filtered_rows(); total <- nrow(df)
    st <- if (prot) "" else if (r$c > r$d) "负链" else "正链"
    frm <- if (tl == "tblastn") paste0(" · 目标阅读框 ", ifelse(r$sf > 0, "+", ""), r$sf)
           else if (tl == "blastx") paste0(" · 查询阅读框 ", ifelse(r$qf > 0, "+", ""), r$qf) else ""
    unit <- if (prot) "aa" else "bp"
    label <- if (genomic && nzchar(r$chr)) r$chr else r$id
    align <- alignment_text(r, tl)
    align_html <- paste(vapply(strsplit(align, "\n", fixed = TRUE)[[1]], function(l) {
      if (startsWith(l, " ")) paste0('<span class="mid">', esc(l), '</span>') else esc(l)
    }, character(1)), collapse = "\n")
    vals <- list(c("一致率", fmt_pct(r$pid)), c("查询覆盖率", fmt_pct(r$cover)),
                 c("比对长度", paste0(fmt_num(r$len), if (tl == "blastn") " bp" else " aa")),
                 c("E 值", r$ev), c("得分", r$score), c("错配", r$mis), c("缺口", r$gaps))
    spans <- r$spans[[1]]
    info_extra <- NULL
    if (genomic) {
      if (!is.null(spans) && nrow(spans) > 0) {
        info_extra <- tags$p("重叠基因", tags$br(), HTML(paste(vapply(seq_len(nrow(spans)), function(i) {
          paste0(esc(spans$name[i]), "　", esc(spans$acc[i]), "　", fmt_num(spans$lo[i]), "–", fmt_num(spans$hi[i]), " (", esc(spans$strand[i]), ")")
        }, character(1)), collapse = "<br>")))
      } else info_extra <- tags$p("该区间未与本库的基因注释重叠。")
    } else if (nzchar(r$title) && r$title != "N/A") info_extra <- tags$p(r$title)

    info <- tagList(
      tags$span(class = "badge", toupper(a$task)),
      tags$h2(paste0(label, "　", fmt_num(r$c), "–", fmt_num(r$d), " ", unit)),
      tags$p(paste0(d$name, "　·　", r$id, "　", st, frm), tags$br(),
             paste0("查询 ", r$qi, "　", r$name, "　·　", fmt_num(r$a), "–", fmt_num(r$b), " / ", fmt_num(r$qlen),
                    if (tl %in% c("blastn", "blastx")) " nt" else " aa")),
      tags$div(class = "values", lapply(vals, function(v) tags$span(v[1], tags$b(v[2])))),
      info_extra
    )

    extracted <- rv$extracted
    extract_block <- NULL
    if (!is.null(extracted)) {
      extract_block <- div(id = "extracted",
        tags$textarea(id = "raw", readonly = "readonly", spellcheck = "false", `aria-label` = "目标 FASTA 序列", extracted$fasta),
        tags$div(class = "titleRow",
          tags$span(id = "rawCount", paste0(fmt_num(nchar(extracted$seq)), " ", extracted$unit, "　", fmt_num(extracted$lo), "–", fmt_num(extracted$hi), " ", extracted$label)),
          tags$div(class = "inline",
            tags$button(type = "button", class = "link", onclick = "copyEl('raw')", icon_svg("copy"), "复制 FASTA"),
            downloadButton("save_fasta", label = HTML(paste0(icon_svg("download"), "保存 FASTA")), class = "link")
          ))
      )
    }
    around_visible <- !prot
    whole_visible <- !genomic && r$slen <= 5000000
    tags$div(class = "modal-backdrop",
      tags$div(class = "modal-box detail", role = "dialog",
        tags$div(class = "titleRow modal",
          tags$h2("命中详情"),
          tags$div(class = "inline",
            actionButton("backHit", label = icon_svg("left"), class = "icon", `aria-label` = "上一条", disabled = if (rv$hit_index <= 1L) "disabled"),
            tags$span(id = "which", paste0(rv$hit_index, " / ", total)),
            actionButton("nextHit", label = icon_svg("right"), class = "icon", `aria-label` = "下一条", disabled = if (rv$hit_index >= total) "disabled"),
            actionButton("closeDetail", label = icon_svg("close"), class = "icon", `aria-label` = "关闭")
          )),
        tags$div(class = "scroll content",
          div(id = "info", info),
          tags$div(class = "titleRow",
            tags$h3("逐位比对"),
            tags$button(type = "button", class = "link", onclick = "copyEl('align')", icon_svg("copy"), "复制比对")),
          tags$pre(id = "align", HTML(align_html)),
          tags$div(class = "titleRow",
            tags$h3(id = "rawTitle", if (prot) "目标蛋白序列" else "目标 DNA 序列"),
            tags$span(id = "strandInfo", if (prot) "按目标蛋白坐标提取" else if (r$c > r$d) "负链 · 自动反向互补" else "正链 · 按命中方向提取")),
          tags$div(class = "seqtools",
            if (around_visible) tags$label(id = "around", "两侧各延伸 ",
              numericInput("flank", NULL, value = 0, min = 0, max = 1000000, step = 1), " bp"),
            actionButton("getseq", "提取序列", class = "primary"),
            if (whole_visible) actionButton("whole", "完整序列", class = "secondary")
          ),
          if (nzchar(rv$extract_err)) tags$p(class = "warn", rv$extract_err),
          extract_block
        )
      )
    )
  })

  do_extract <- function(all = FALSE) {
    r <- current_hit(); if (is.null(r)) return()
    a <- rv$active; d <- a$db
    flank <- if (all || isTRUE(d$prot)) 0L else suppressWarnings(as.integer(input$flank %||% 0))
    if (is.na(flank) || flank < 0 || flank > 1000000) { rv$extract_err <- "两侧延伸长度须为 0–1,000,000 的整数。"; return() }
    lo <- if (all) 1L else max(1L, as.integer(min(r$c, r$d)) - flank)
    hi <- if (all) as.integer(r$slen) else min(as.integer(r$slen), as.integer(max(r$c, r$d)) + flank)
    reverse <- !all && !isTRUE(d$prot) && r$c > r$d
    seq <- tryCatch(blast_extract(d, r$id, lo, hi, reverse), error = function(e) e)
    if (inherits(seq, "error")) { rv$extract_err <- conditionMessage(seq); rv$extracted <- NULL; return() }
    unit <- if (isTRUE(d$prot)) "aa" else "bp"
    label <- if (isTRUE(d$prot)) "" else if (reverse) "(-)" else "(+)"
    if (nchar(seq) > 0) {
      st <- seq(1, nchar(seq), by = 70); en <- pmin(st + 69, nchar(seq))
      lines <- substring(seq, st, en)
    } else lines <- ""
    fasta <- paste0(">", r$id, ":", lo, "-", hi, label, " ", (d$acc %||% d$file %||% d$name), "\n", paste(lines, collapse = "\n"), "\n")
    rv$extracted <- list(seq = seq, fasta = fasta, lo = lo, hi = hi, reverse = reverse, unit = unit, label = label)
    rv$extract_err <- ""
  }
  observeEvent(input$getseq, do_extract(FALSE), ignoreInit = TRUE)
  observeEvent(input$whole, do_extract(TRUE), ignoreInit = TRUE)

  output$save_fasta <- downloadHandler(
    filename = function() {
      r <- current_hit(); ex <- rv$extracted
      if (is.null(r) || is.null(ex)) return("sequence.fna")
      paste0(safe_name(r$id), "_", ex$lo, "-", ex$hi, if (isTRUE(rv$active$db$prot)) ".faa" else ".fna")
    },
    content = function(file) {
      ex <- rv$extracted; if (is.null(ex)) return()
      con <- file(file, "wb"); on.exit(close(con))
      writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
      writeLines(ex$fasta, con, useBytes = TRUE)
    }
  )

  # ------------------------------ 导出 TSV ---------------------------------
  output$export_tsv <- downloadHandler(
    filename = function() paste0(safe_name(rv$active$db$name %||% "ArabidopsisBLAST"), "_", rv$active$task %||% "blastn", ".tsv"),
    content = function(file) {
      df <- filtered_rows(); a <- rv$active
      fields <- c("query_number", "query_title", "subject_id", "chromosome", "gene_id", "gene_accession", "transcript",
                  "pident", "query_coverage_pct", "alignment_length", "query_start", "query_end", "subject_start", "subject_end",
                  "strand", "evalue", "bit_score", "mismatches", "gaps", "query_length", "subject_length", "query_frame",
                  "subject_frame", "aligned_query", "aligned_subject", "subject_title", "database", "assembly_or_file",
                  "program", "evalue_cutoff", "max_target_seqs", "max_hsps", "complexity_filter", "BLAST_version")
      cell <- function(x) {
        x <- as.character(x %||% ""); x <- gsub("[\t\r\n]", " ", x)
        ifelse(grepl("^\\s*[=+@-].+", x), paste0("'", x), x)
      }
      con <- file(file, "wb"); on.exit(close(con))
      writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
      writeLines(paste(fields, collapse = "\t"), con, useBytes = TRUE)
      if (is.null(df) || !nrow(df)) return()
      prot <- isTRUE(a$db$prot)
      for (i in seq_len(nrow(df))) {
        r <- df[i, ]
        vals <- c(i, r$name, r$id, r$chr, r$gene, r$acc, "", r$pid, sprintf("%.3f", r$cover), r$len,
                  r$a, r$b, r$c, r$d, if (prot) "" else if (r$c > r$d) "-" else "+", r$ev, r$score, r$mis, r$gaps,
                  r$qlen, r$slen, r$qf, r$sf, r$qs, r$ss, r$title, a$db$name, a$db$acc %||% a$db$file %||% "",
                  a$task, a$evalue, a$targets, a$hsps, if (isTRUE(a$filter)) "default" else "off", gsub("\\+$", "", blast_version()))
        writeLines(paste(vapply(vals, cell, character(1)), collapse = "\t"), con, useBytes = TRUE)
      }
    }
  )

  # ------------------------------ 弹窗 -------------------------------------
  observeEvent(input$open_help, { if (is.null(rv$dialog)) rv$dialog <- "help" }, ignoreInit = TRUE)
  observeEvent(input$open_add, { if (is.null(rv$dialog)) rv$dialog <- "add" }, ignoreInit = TRUE)
  observeEvent(input$open_test, {
    if (!is.null(rv$dialog)) return()
    rv$diag_text <- tryCatch(run_diagnostics()$text, error = function(e) paste0("✗ 自检出错：", conditionMessage(e)))
    rv$dialog <- "test"
  }, ignoreInit = TRUE)
  observeEvent(input$close_dialog, { rv$dialog <- NULL }, ignoreInit = TRUE)

  observeEvent(input$build_add, {
    f <- input$add_file
    if (is.null(f) || is.null(f$datapath)) { rv$toast <- "请先选择 FASTA 文件"; rv$toast_nonce <- rv$toast_nonce + 1L; return() }
    res <- tryCatch(make_custom_db(f$datapath, f$name, protein = identical(input$dbType, "aa"), name = input$dbname %||% ""),
                    error = function(e) e)
    if (inherits(res, "error")) {
      rv$toast <- paste0("建库失败：", conditionMessage(res))
      rv$toast_nonce <- rv$toast_nonce + 1L
      return()
    }
    rv$dialog <- NULL
    rv$db_key <- res$key; rv$db_version <- rv$db_version + 1L
    rv$view <- "home"; rv$rows <- NULL; rv$active <- NULL
    rv$toast <- "已建立本地数据库"; rv$toast_nonce <- rv$toast_nonce + 1L
  })

  output$dialog_ui <- renderUI({
    dlg <- rv$dialog; if (is.null(dlg)) return(NULL)
    modal <- function(title, body, cls = "small") {
      tags$div(class = "modal-backdrop",
        tags$div(class = paste("modal-box", cls), role = "dialog",
          tags$div(class = "titleRow modal",
            tags$h2(title),
            actionButton("close_dialog", label = icon_svg("close"), class = "icon", `aria-label` = "关闭")),
          tags$div(class = "scroll content", body)))
    }
    if (dlg == "help") {
      return(modal("使用说明", tagList(
        tags$p(style = "font-size:13px", "本程序用 R（Shiny）重写 PoplarBLAST v1.1 的界面与功能框架，配色为浅绿色，图标为拟南芥莲座叶。"),
        tags$h3("按手头的序列选择"),
        tags$p("选择「核酸」或「蛋白质」并指定目标库，程序会匹配比对方式。可粘贴纯序列或多条 FASTA，每条记录的标题行以 > 开头。RNA 的 U 会转为 T，序列中的空格和换行会被忽略。每次只提交同一种类型。"),
        tags$table(class = "help-table",
          tags$thead(tags$tr(tags$th("查询"), tags$th("目标"), tags$th("程序"), tags$th("用途"))),
          tags$tbody(
            tags$tr(tags$td("核酸"), tags$td("基因组 / CDS"), tags$td("BLASTN"), tags$td("寻找相似核酸片段")),
            tags$tr(tags$td("蛋白质"), tags$td("基因组 / CDS"), tags$td("TBLASTN"), tags$td("在六框翻译结果中定位编码片段")),
            tags$tr(tags$td("蛋白质"), tags$td("蛋白质"), tags$td("BLASTP"), tags$td("查找已注释的相似蛋白")),
            tags$tr(tags$td("核酸"), tags$td("蛋白质"), tags$td("BLASTX"), tags$td("翻译查询后搜索蛋白库"))
          )),
        tags$h3("如何选择参考库"),
        tags$p("当前内置拟南芥模式参考基因组 TAIR10.1（Col-0，GCF_000001735.4），包含 5 条染色体及线粒体、叶绿体序列。本地 CDS、蛋白质或其它物种 FASTA 可通过「添加库」建立自建库；自建库仅显示 FASTA 信息，不关联内置基因注释。"),
        tags$h3("理解结果与坐标"),
        tags$p("一行代表一个局部比对片段（HSP）。同一个基因可能因内含子产生多行。E 值越小，随机观察到相似匹配的期望次数越少。得分为 bit score。查询覆盖率按单个片段计算，未合并其他片段。"),
        tags$p("所有坐标都从 1 开始，含两端。目标起点大于终点表示负链。TBLASTN 的目标坐标为核酸坐标，逐位比对显示氨基酸。BLASTX 的查询坐标为核酸坐标。负链 DNA 按命中方向提取，延伸区间自动截到序列边界。"),
        tags$h3("参数与文件"),
        tags$p("自动模式下，批次中有短于 30 nt 的核酸查询时，BLASTN 使用 blastn-short。BLASTP 遇到短于 30 aa 的查询也使用短序列模式。短模式的默认 E 值上限为 1000，其他为 1e-5，可手动设置。短序列容易多处命中，请核对一致率和覆盖率。长短差异大的查询建议分开提交。"),
        tags$p("一次最多 100 条，每条最多 10 万字符，总计最多 100 万字符。较大结果请减少每个目标的片段数或分批提交。导出 TSV 会保留当前筛选的全部页，包含坐标、注释和比对序列。关闭应用前请保存需要的结果。"),
        tags$p(paste0("比对由本地 NCBI BLAST+ ", blast_version(), " 完成。适用于 Windows 10 / 11 x64。"))
      ), cls = "wide"))
    }
    if (dlg == "add") {
      return(modal("添加本地数据库", tagList(
        tags$p("选择一个 FASTA 文件作为比对目标，支持 .fa、.fna、.faa、.fasta 及其 .gz 压缩文件。每条序列的第一个字段应为唯一 ID。"),
        tags$label("数据库名称", textInput("dbname", NULL, value = "", placeholder = "留空使用文件名")),
        tags$label("参考序列类型", selectInput("dbType", NULL, choices = c("核酸 · 基因组或 CDS" = "nt", "蛋白质 · 蛋白组" = "aa"), selectize = FALSE)),
        tags$p("索引保存在本机，建库完成后可重复使用。自行添加的库仅显示 FASTA 信息，不关联内置基因注释。"),
        fileInput("add_file", NULL, accept = c(".fa", ".fasta", ".fna", ".faa", ".fas", ".ffn", ".pep", ".gz"),
                  buttonLabel = "选择文件", placeholder = "未选择文件", width = "100%"),
        actionButton("build_add", label = HTML(paste0(icon_svg("file"), "选择文件并建库")), class = "primary big")
      )))
    }
    if (dlg == "test") {
      return(modal("本机自检", tagList(
        tags$p("使用内置示例检查内置数据库、基因注释、核酸和蛋白质比对、负链序列提取及临时建库。不会改动输入或已保存的结果。"),
        tags$pre(id = "diagnosis", rv$diag_text)
      )))
    }
    NULL
  })

  output$toast_ui <- renderUI({
    rv$toast; rv$toast_nonce
    if (!nzchar(rv$toast)) return(NULL)
    tags$div(id = "toast", rv$toast)
  })

  observeEvent(input$copied, {
    rv$toast <- "已复制到剪贴板"; rv$toast_nonce <- rv$toast_nonce + 1L
  }, ignoreInit = TRUE)
}