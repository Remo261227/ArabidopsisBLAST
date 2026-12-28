# ArabidopsisBLAST

用纯 R（Shiny）按 PoplarBLAST v1.1 的功能框架重写的拟南芥本地 BLAST 桌面程序。界面结构、输入规则、结果页、命中详情、逐位比对、序列提取、导出 TSV、添加库和自检均对照 v1.1 实现；配色为浅绿色，品牌图标为拟南芥莲座叶 SVG，使用本地 TAIR10.1 基因组库与 NCBI BLAST+。

## 功能

- 核酸 / 蛋白质模式切换；自动匹配 BLASTN、TBLASTN、BLASTP、BLASTX
- 序列输入校验：支持纯序列 / 多条 FASTA、U→T、长度与字符检查、3 MB 上限、一次 100 条等
- 比对参数：E 值、目标数、每条目标 HSP 数、低复杂度过滤、核酸任务类型、短序列自动切换
- 结果表分页、排序、按查询筛选、搜索、点击行查看详情
- 命中详情：统计指标、重叠基因注释、逐位比对复制
- 目标 DNA 提取：按命中方向、两侧延伸、整段基因提取，支持复制与保存 FASTA
- 导出 TSV（34 列，带 BOM 与公式注入防护）
- 添加本地核酸 / 蛋白 FASTA 建库并立即切换
- 本机自检（BLAST+、内置库、注释缓存、BLASTN / TBLASTN、负链提取、临时建库）
- 帮助弹窗、toast 提示、Ctrl+Enter 比对、Ctrl+O 导入、F1 帮助

## 环境依赖

- R（建议 4.3 及以上）
- R 包：`shiny`、`Biostrings`、`jsonlite`、`htmltools`
- NCBI BLAST+（需包含 `blastn`、`tblastn`、`blastp`、`blastx`、`blastdbcmd`、`makeblastdb`）
- 不依赖 Python / Electron

BLAST+ 默认从 `PATH` 或 `BLAST_BIN` 环境变量指定的 `bin` 目录查找：

```powershell
$env:BLAST_BIN = "D:\Program Files\TBtool\TBtools\bin"
```

## 首次准备数据库

仓库不包含大的基因组 FASTA / BLAST 索引（`db/ath_genome/` 与 `*.rds` 已在 `.gitignore` 中排除）。准备 TAIR10.1 的基因组 FASTA 和 GFF 后运行：

```powershell
Rscript scripts/build_database.R <genome.fna> <genome.gff>
```

也可以用环境变量 `ATH_GENOME_FASTA`、`ATH_GENOME_GFF` 指定路径。脚本会：

1. 调用 `makeblastdb` 在 `db/ath_genome/ref` 建立核酸 BLAST 库；
2. 解析 GFF 的 gene 区间，生成 `db/ath_genes.rds` 和 `db/ath_lengths.rds`；
3. 从 AT1G01010 的 CDS 外显子拼出示例序列，生成 `data/example_AT1G01010.rds`。

## 启动

```powershell
Rscript run.R
```

启动后会自动打开浏览器访问 `http://127.0.0.1:7788`。也可以直接运行 `Rscript app.R`，或在 R 控制台执行 `shiny::runApp(".")`。如端口被占用，可修改 `run.R` 里的 `port`。

## 数据库说明

- 参考：*Arabidopsis thaliana* Col-0 TAIR10.1，`GCF_000001735.4`
- 5 条染色体（NC_003070.9 / NC_003071.7 / NC_003074.8 / NC_003075.7 / NC_003076.8）+ 线粒体 NC_037304.1 + 叶绿体 NC_000932.1
- 总长 119,668,634 bp；GFF 解析出 33,468 个 gene 区间
- 内置库目前只有基因组；TAIR10 的 CDS / 蛋白库可以通过界面「添加库」加入 `db/custom/`，或后续补充内置定义

## 目录结构

- `app.R` — Shiny 入口
- `run.R` — 指定端口和浏览器启动
- `R/config.R` — 路径、内置库元数据、文案与格式化工具
- `R/blast_engine.R` — BLAST+ 调用、输入校验、基因注释匹配、提取、建库、自检
- `R/ui.R` — 页面骨架、图标 SVG（拟南芥莲座叶）
- `R/server.R` — Shiny 服务端逻辑与各视图
- `scripts/build_database.R` — 从 TAIR10.1 FASTA + GFF 一键构建本地库和注释缓存
- `www/style.css` — 浅绿主题样式（主色 `#4f9d62`、底色 `#f2f9f0`）
- `www/app.js` — 输入同步、文件导入、复制、快捷键、toast
- `data/`、`db/`、`backups/` — 运行时生成的数据、索引和本地备份（不纳入 Git）

## 验证记录（2026-12-28）

- `shiny::testServer` 全流程通过：模式切换、示例比对、结果表、详情、提取、帮助、TBLASTN、TSV 导出。
- 浏览器端实测通过：示例载入（240 nt）、BLASTN 4 个命中、行点击详情、逐位比对、提取 FASTA、使用说明弹窗、自检 8 项全通过、蛋白质模式切换后 TBLASTN 28 个命中；浏览器控制台无报错。
- 修复记录：数据库选项值与显示名颠倒已改正；移除 textarea / search 的手动 `shiny-bound-input` 类，恢复 Shiny 自动绑定。

## 已知限制

- 内置库只有 TAIR10.1 基因组；CDS / 蛋白库需自建或后续补充。
- 源码运行需本机 R、shiny 和 BLAST+；Windows 用户可直接下载 Release 中的便携包 `ArabidopsisBLAST-v1.1.0-win-x64.zip`，解压后双击 `ArabidopsisBLAST.bat` 即可，无需另装 R 或 BLAST+。
- 便携包已内置裁剪版 R 4.6.1（含 shiny、Biostrings、jsonlite、htmltools 及依赖）与 NCBI BLAST+ 2.12.0（6 个程序 + 运行库），以及 TAIR10.1 基因组索引与基因注释缓存。
- 运行方式为本机 Shiny 服务，不是 Electron 桌面窗口。

## Windows 便携包

- 解压后保持目录完整，双击根目录的 `ArabidopsisBLAST.bat`，会自动启动本地服务并打开浏览器（`http://127.0.0.1:7788`）。
- 启动脚本会设置 `R_HOME`、`BLAST_BIN` 并把 `runtime\R\bin\x64`、`runtime\blast` 加入 `PATH`；`R/config.R` 也会优先探测程序目录下的 `runtime/blast`（或 `blast`）。
- 安装路径可以包含空格（已在含空格路径下实测自检 8 项全绿）。