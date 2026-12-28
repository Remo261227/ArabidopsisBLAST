# ---------------------------------------------------------------------------
# ArabidopsisBLAST · 界面骨架（htmltools 手写，不依赖 Bootstrap 布局）
# ---------------------------------------------------------------------------
.icons <- c(
  help = "M22 12a10 10 0 1 0-20 0 10 10 0 1 0 20 0 M9 9a3 3 0 1 1 4.4 2.65Q12 12.3 12 14M12 17h.01",
  plus = "M5 12h14M12 5v14", close = "M5 5l14 14M5 19L19 5",
  right = "M9 5l7 7-7 7", left = "M15 5l-7 7 7 7",
  dna = "M5 2C5 13 19 11 19 22M19 2C19 13 5 11 5 22M6 5h12M6 19h12M9 8h6M9 16h6",
  prot = "M8 6a3 3 0 1 1-6 0 3 3 0 1 1 6 0M22 6a3 3 0 1 1-6 0 3 3 0 1 1 6 0M15 18a3 3 0 1 1-6 0 3 3 0 1 1 6 0M6.5 8.5l4 7M17.5 8.5l-4 7M8 6h8",
  file = "M3 6a2 2 0 0 1 2-2h5l2 3h7a2 2 0 0 1 2 2v9a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2zM3 10h18",
  settings = "M3 6h4m4 0h10M3 12h10m4 0h4M3 18h4m4 0h10M11 6a2 2 0 1 0-4 0 2 2 0 1 0 4 0M17 12a2 2 0 1 0-4 0 2 2 0 1 0 4 0M11 18a2 2 0 1 0-4 0 2 2 0 1 0 4 0",
  download = "M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4",
  search = "M18.5 10.5a8 8 0 1 1-16 0 8 8 0 1 1 16 0M16.3 16.3L22 22",
  lock = "M6 10h12q2 0 2 2v7q0 2-2 2H6q-2 0-2-2v-7q0-2 2-2M7 10V7a5 5 0 0 1 10 0v3M12 14v3",
  copy = "M10 9h9q2 0 2 2v8q0 2-2 2h-9q-2 0-2-2v-8q0-2 2-2M15 5V4q0-1-2-1H5q-2 0-2 2v8q0 2 2 2",
  info = "M22 12a10 10 0 1 0-20 0 10 10 0 1 0 20 0M12 11v6M12 7h.01"
)

icon_svg <- function(k) {
  d <- .icons[[k]] %||% ""
  HTML(paste0('<svg aria-hidden="true" viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="1.85" stroke-linecap="round" stroke-linejoin="round"><path d="', d, '"/></svg>'))
}

# 拟南芥图标：莲座叶（rosette），替换 PoplarBLAST 的杨树叶片
arabidopsis_logo <- function(size = 36) {
  HTML(paste0(
    '<svg viewBox="0 0 40 40" width="', size, '" height="', size, '" aria-hidden="true">',
    '<defs><radialGradient id="athBg" cx="35%" cy="28%" r="80%"><stop offset="0" stop-color="#d9f2d0"/><stop offset="1" stop-color="#8cc98d"/></radialGradient></defs>',
    '<rect width="40" height="40" rx="11" fill="url(#athBg)"/>',
    '<g transform="translate(20 21)">',
    '<g fill="#f2fbe8" stroke="#3f7d4a" stroke-width="0.85" stroke-linejoin="round">',
    paste(vapply(c(0, 45, 90, 135, 180, 225, 270, 315), function(a) {
      paste0('<path d="M0 -1.5 C-4.2 -4.2 -4.6 -10.2 0 -13.6 C4.6 -10.2 4.2 -4.2 0 -1.5 Z" transform="rotate(', a, ')"/>')
    }, character(1)), collapse = ""),
    '</g>',
    '<circle r="2.1" fill="#3f7d4a"/>',
    '<circle r="0.9" fill="#cfeaa9"/>',
    '</g></svg>'
  ))
}

mode_icon <- function(k) icon_svg(k)

app_ui <- function() {
  tagList(
    tags$head(
      tags$meta(charset = "utf-8"),
      tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
      tags$title("拟南芥 BLAST 1.1 · Arabidopsis thaliana"),
      tags$link(rel = "stylesheet", href = "style.css"),
      tags$script(src = "app.js")
    ),
    tags$header(
      tags$div(class = "brand", arabidopsis_logo(36), "拟南芥 BLAST"),
      tags$span(class = "sub", "Arabidopsis thaliana"),
      tags$div(class = "space"),
      tags$span(class = "status", tags$i(), "本地运行"),
      actionButton("open_test", label = HTML(paste0(icon_svg("settings"), "自检")), class = "plain"),
      actionButton("open_add", label = HTML(paste0(icon_svg("plus"), "添加库")), class = "plain"),
      actionButton("open_help", label = HTML(paste0(icon_svg("help"), "使用说明")), class = "plain")
    ),
    tags$main(
      tags$aside(class = "card",
        tags$div(class = "scroll form",
          tags$div(class = "titleRow", tags$h2("序列查询"), uiOutput("tool_badge", inline = TRUE)),
          uiOutput("mode_tabs"),
          tags$div(class = "block",
            tags$label(`for` = "db", "目标数据库"),
            tags$div(class = "select", uiOutput("db_wrap")),
            tags$p(id = "method", uiOutput("method_text", inline = TRUE))
          ),
          tags$div(class = "block query",
            tags$div(class = "titleRow",
              tags$label(`for` = "query", "查询序列"),
              tags$div(class = "inline",
                actionButton("demo", "载入示例", class = "link"),
                tags$button(id = "fileBtn", type = "button", class = "link", icon_svg("file"), "导入文件"),
                tags$input(id = "qfile", type = "file", accept = ".fa,.fasta,.fna,.faa,.fas,.ffn,.pep,.txt,.gz", style = "display:none")
              )
            ),
            tags$div(class = "inputBox",
              tags$textarea(id = "query", autocorrect = "off", autocapitalize = "off",
                            autocomplete = "off", spellcheck = "false",
                            placeholder = "粘贴 DNA、RNA 或 FASTA\n可一次查询多条核酸序列"),
              tags$div(class = "textFoot", uiOutput("count_text", inline = TRUE), actionButton("clear", "清空", class = "link"))
            ),
            uiOutput("type_hint")
          ),
          tags$details(id = "params",
            tags$summary(icon_svg("settings"), "比对参数", uiOutput("preview_text", inline = TRUE)),
            tags$div(class = "fields",
              uiOutput("task_wrap"),
              tags$label(class = "wide", "E 值上限", textInput("ev", NULL, value = "", placeholder = "自动")),
              tags$label("目标序列数上限", numericInput("targets", NULL, value = 50, min = 1, max = 500, step = 1)),
              tags$label("每条目标最多片段", numericInput("hsps", NULL, value = 20, min = 1, max = 100, step = 1)),
              tags$div(class = "wide", checkboxInput("filter", "使用程序默认的低复杂度过滤设置", value = TRUE))
            ),
            tags$p("上限按每条查询计算。基因组库中一条染色体算一条目标序列。E 值留空即可使用自动值。")
          )
        ),
        tags$div(class = "actions",
          uiOutput("error_msg"),
          actionButton("run", label = HTML(paste0(icon_svg("search"), "<span id='runLabel'>开始比对</span><kbd>Ctrl ↵</kbd>")), class = "primary big"),
          tags$button(id = "stop", class = "big action-button", hidden = TRUE, "取消任务")
        )
      ),
      tags$section(id = "workspace", class = "card", uiOutput("workspace_ui"))
    ),
    tags$footer(
      tags$span(paste0("v", APP_VERSION, " · Windows x64")),
      tags$span(paste0("NCBI BLAST+ ", gsub("\\+$", "", blast_version()))),
      uiOutput("footer_stat", inline = TRUE),
      tags$div(class = "space"),
      tags$span(icon_svg("lock"), "序列仅在本机处理")
    ),
    uiOutput("detail_ui"),
    uiOutput("dialog_ui"),
    uiOutput("toast_ui")
  )
}