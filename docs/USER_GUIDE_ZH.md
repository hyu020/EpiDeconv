# EpiDeconvHub 用户逐步指南（中文版）

本指南面向第一次使用 EpiDeconvHub 的用户，重点不是“让函数跑完”，而是得到可审计、不会因求解器细节而误用的甲基化细胞组成结果。示例以 Illumina 450K 脐带血 Beta 矩阵为例；成人血液、肿瘤或其他组织必须换成匹配的参考矩阵和组织参数。

## 先选择你的入口

如果你第一次接触R，请先判断自己手里的文件：

| 你手里的数据 | 从哪里开始 | 最短路径 |
|---|---|---|
| `.csv`、`.tsv`、`.txt` Beta矩阵 | 第2步 | 读表 → `read_methylation()` → 创建参考 → 反卷积 |
| `.rds` Beta矩阵 | 第2步 | `readRDS()` → `read_methylation()` |
| `.rda`/`.RData` | 第2步 | 隔离环境`load()` → 找到Beta矩阵 |
| 成对`_Red.idat`/`_Grn.idat` | 第15步 | `read_idat()` → `preprocess_idat()` → 反卷积 |
| 已经是`RGChannelSet`等对象 | 第15步 | `preprocess_idat()`或专用适配器 |
| 没有参考矩阵 | 第16步 | 只能选择有内部参考的适配器，或运行未标注的ReFACTor |

## 第一次运行前：建立项目文件夹

不要把输出散落在桌面。下面的代码只需要修改第一行：

```r
project_dir <- file.path(getwd(), "epideconv_project")

dir.create(project_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_dir, "input"), showWarnings = FALSE)
dir.create(file.path(project_dir, "reference"), showWarnings = FALSE)
dir.create(file.path(project_dir, "results"), showWarnings = FALSE)
dir.create(file.path(project_dir, "logs"), showWarnings = FALSE)
setwd(project_dir)

getwd()
list.files()
```

建议使用 `file.path("data", "input.tsv")` 建立可移植路径；相对路径从 `getwd()` 解析。

## 你需要理解的四个对象

| 对象 | 最常见变量名 | 方向 | 用途 |
|---|---|---|---|
| 原始Beta矩阵 | `beta` | CpG × 样本 | 0到1的DNA甲基化水平 |
| 标准输入 | `input` | 内含`input$beta` | `read_methylation()`验证后的对象 |
| 参考对象 | `reference` | 内含CpG × 细胞类型矩阵 | `create_reference()`生成 |
| 结果对象 | `fit` | `fit$estimates`为细胞类型 × 样本 | 保存比例、残差、收敛和诊断 |

如果后面的代码报“行名不匹配”，首先检查是不是把矩阵转置错了，而不是立刻降低质量阈值。

## 初学者运行规则

1. 一次只运行一个代码块；出现红色错误先停止，不要继续粘贴后面的代码。
2. 每生成一个对象就运行`class()`、`dim()`或`str()`检查。
3. R区分大小写：`beta`、`Beta`和`BETA`是三个对象。
4. `#`后面的文字是注释，不会执行。
5. `<-`表示“把右边结果保存到左边名字”；不要漏掉左边对象。
6. 函数帮助可用`?函数名`，参数列表可用`args()`：

```r
?deconvolve
args(deconvolve)
str(input, max.level = 1)
str(reference, max.level = 1)
```

如果报`could not find function`，先确认已经运行`library(EpiDeconvHub)`；如果报`there is no package called ...`，安装报错中点名的可选依赖。

## 第0步：明确输入和适用范围

EpiDeconvHub 接受：

- 行为 CpG 探针、列为样本的 Beta 矩阵；或
- 成对 IDAT 文件（需要 `minfi` 等可选依赖）。

它不用于亚硫酸氢盐测序、RNA 表达矩阵或临床诊断。参考矩阵必须与组织、平台和预期细胞类型相符。

## 第1步：安装包和可选依赖

开发版 0.2 分支：

```r
install.packages("remotes")
remotes::install_github(
  "hyu020/EpiDeconvHub",
  ref = "v0.5.1",
  dependencies = c("Depends", "Imports"),
  build_vignettes = FALSE
)
```

如果使用 0.5.1 源码包：

```r
install.packages("EpiDeconvHub_0.5.1.tar.gz",
                 repos = NULL, type = "source")
```

Windows 从源码安装需要与 R 版本匹配的 Rtools。先在R中检查：

```r
Sys.which("make")
if (!requireNamespace("pkgbuild", quietly = TRUE)) install.packages("pkgbuild")
pkgbuild::has_build_tools(debug = TRUE)
```

只安装你准备使用的可选后端。Bioconductor依赖和CRAN依赖的典型安装方式如下：

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# EpiDISH方法
BiocManager::install("EpiDISH")

# 可选约束/正则求解器
install.packages(c("bvls", "glmnet"))

# IDAT工作流
BiocManager::install("minfi")
```

HiTIMED、HiBED、EpiSCORE、methylCC和MethylResolver的安装来源可能不是CRAN；按其上游项目说明安装，不要假装“登记了”就代表本机能运行。

安装后记录版本并检查当前环境真正能运行的方法：

```r
library(EpiDeconvHub)

packageVersion("EpiDeconvHub")
method_support_summary()

method_table <- list_methods(refresh_availability = TRUE)
method_table[method_table$runnable %in% TRUE,
             c("method", "family", "dependency")]
```

不要把登记的方法数量当作独立且可运行的算法数量；部分名称是别名，部分方法需要额外依赖或专用输入。

## 第2步：按文件类型安全加载数据

先根据文件类型选择一种读取方式。TSV/TXT第一列是CpG ID时：

```r
beta_file <- "input/beta_matrix.tsv"
beta <- as.matrix(utils::read.delim(
  beta_file,
  row.names = 1,
  check.names = FALSE
))
storage.mode(beta) <- "double"
```

CSV第一列是CpG ID时：

```r
beta_file <- "input/beta_matrix.csv"
beta <- as.matrix(utils::read.csv(
  beta_file,
  row.names = 1,
  check.names = FALSE
))
storage.mode(beta) <- "double"
```

RDS通常最简单，但必须先查看对象类型：

```r
obj <- readRDS("input/beta_matrix.rds")
class(obj)
dim(obj)

beta <- if (is.matrix(obj)) obj else as_beta_matrix(obj)
```

不要直接把未知 `.rda` 加载到全局环境。先加载到隔离环境：

```r
data_file <- "GSE62924.rda"
e <- new.env(parent = emptyenv())
loaded <- load(data_file, envir = e)

stopifnot(all(c("data.beta", "data.pheno") %in% loaded))
beta <- e$data.beta
pheno <- e$data.pheno
```

不知道`.rda`里对象名时，不要猜：

```r
loaded
lapply(loaded, function(nm) {
  obj <- get(nm, envir = e)
  list(class = class(obj), dim = dim(obj))
})
```

如只做快速冒烟测试，可在所有检查之前同步截取样本：

```r
beta <- beta[, seq_len(min(5L, ncol(beta))), drop = FALSE]
stopifnot(all(colnames(beta) %in% rownames(pheno)))
pheno <- pheno[colnames(beta), , drop = FALSE]
```

正式分析应使用预先定义的完整队列，而不是根据结果挑选样本。

## 第3步：审计矩阵方向、样本和数值

```r
stopifnot(is.matrix(beta), is.numeric(beta))
stopifnot(!is.null(rownames(beta)), !is.null(colnames(beta)))
stopifnot(!anyDuplicated(rownames(beta)))
stopifnot(all(colnames(beta) %in% rownames(pheno)))

pheno <- pheno[colnames(beta), , drop = FALSE]
stopifnot(identical(colnames(beta), rownames(pheno)))

range(beta, na.rm = TRUE)
sum(!is.finite(beta))
colMeans(!is.finite(beta))
```

Beta 值通常应在 0 到 1 之间。若矩阵是 M 值、检测 P 值或经过其他变换的数据，不要直接当作 Beta 矩阵输入。全缺失样本必须移除或回到上游重新处理。

## 第4步：创建标准输入并确认平台

明确知道芯片平台时优先显式填写：

```r
input <- read_methylation(beta, platform = "450K", metadata = pheno)
detect_platform(beta)
```

支持的主要平台为 `450K`、`EPICv1` 和 `EPICv2`。平台识别与已知实验信息不一致时，应先查明探针ID或注释版本问题。

## 第5步：选择组织匹配的参考

脐带血示例可使用 EpiDISH 的 `centUniLIFE.m`：

```r
stopifnot(requireNamespace("EpiDISH", quietly = TRUE))

ref_env <- new.env(parent = emptyenv())
utils::data("centUniLIFE.m", package = "EpiDISH", envir = ref_env)
reference_matrix <- as.matrix(ref_env$centUniLIFE.m)

reference <- create_reference(
  reference_matrix,
  id = "EpiDISH::centUniLIFE.m",
  tissue = "blood of any age",
  platform = c("450K", "EPICv1"),
  metadata = list(source_package = "EpiDISH")
)
```

成人外周血、肿瘤或其他组织不要机械复用此参考。参考列名应是明确细胞类型，行名应是 CpG 探针ID。

## 第6步：检查输入与参考兼容性

```r
compat <- check_compatibility(
  input, reference,
  min_probes = 50L,
  min_retention = 0.5
)

compat$compatible
compat$reasons
compat$n_common
compat$retention
stopifnot(isTRUE(compat$compatible))
```

不要为了让分析继续而随意降低阈值。共同探针太少或保留率过低通常意味着平台、探针命名或参考选择错误。

## 第7步：统一处理参考位点中的缺失值

不同后端对缺失值的处理可能不同。若要公平比较多个方法，建议先在共同参考位点上采用统一完整案例集合：

```r
common <- compat$common_probes
beta_common <- input$beta[common, , drop = FALSE]
complete_probes <- common[rowSums(!is.finite(beta_common)) == 0L]

reference_cc <- create_reference(
  reference$matrix[complete_probes, , drop = FALSE],
  id = paste0(reference$id, "::complete_case"),
  tissue = reference$tissue,
  platform = reference$platform,
  metadata = reference$metadata
)

input_cc <- read_methylation(
  input$beta[complete_probes, , drop = FALSE],
  platform = input$platform,
  metadata = pheno
)
```

记录过滤前后探针数。GSE62924 前5样本实测中，1906个匹配参考位点保留了1900个。

## 第8步：让推荐器给出候选方法

```r
recommendations <- recommend_deconvolution(
  input_cc,
  tissue = "cord blood",
  tumour = FALSE,
  high_resolution = TRUE,
  reference = reference_cc,
  benchmark_model = load_frozen_recommender()
)

recommendations[, c("method", "rank", "reason", "warning", "runnable")]
```

推荐结果是带证据和兼容性约束的候选顺序，不是准确度保证。组织名称必须真实反映样本来源。

## 第9步：先小规模试跑，再运行候选方法

先用少量样本确认依赖、参考和输出格式。随后运行一组互补方法：

```r
methods <- c(
  "pgnnls", "bvls", "lasso", "elastic_net",
  "epidish_rpc", "epidish_cp", "epidish_cbs",
  "ols", "ridge"
)

available <- list_methods(refresh_availability = TRUE)
methods <- intersect(methods, available$method[available$runnable %in% TRUE])

fits <- deconvolve_many(
  input_cc,
  reference_cc,
  methods = methods,
  continue_on_error = TRUE,
  min_probes = 50L,
  min_retention = 0.5
)
```

保存完整对象，便于审计和复现：

```r
saveRDS(fits, "all_deconvolution_results.rds")
```

`houseman_cp` 只是 `epidish_cp` 的兼容别名，二者不能作为两个独立算法重复比较或计数。OLS和ridge是无约束敏感性基线，可能出现负系数；用于生物学细胞比例时，应优先采用pGNNLS、BVLS或其他非负约束方法。

## 第10步：自动选择后仍要执行硬性质量检查

```r
selection <- select_best_result(
  fits,
  recommendations = recommendations,
  tie_band = 0.05,
  min_probe_retention = 0.5
)

selection
selected_method <- selection$method[selection$selected][1L]
stopifnot(length(selected_method) == 1L, !is.na(selected_method))
fit <- fits[[selected_method]]
```

逐项检查：

```r
stopifnot(inherits(fit, "MethDeconvResult"))

converged <- vapply(fit$convergence,
                    function(x) isTRUE(x$converged), logical(1))
fraction_sums <- colSums(fit$estimates, na.rm = TRUE)

data.frame(
  sample_id = colnames(fit$estimates),
  converged = converged,
  fraction_sum = fraction_sums,
  residual_rmse = fit$residual_rmse
)

min(fit$estimates, na.rm = TRUE)
max(abs(fraction_sums - 1), na.rm = TRUE)
fit$diagnostics$warnings
```

建议将以下情况视为警报，而不是静默接受：

- `converged = FALSE`，即使已经返回数值矩阵；
- 明显负比例；
- 组成和明显偏离1；
- 参考探针保留率低；
- 极端残差或严重 OOR；
- 组织与参考不匹配。

从0.2.1开始，pGNNLS使用投影梯度平稳性判定收敛，EpiDISH在`sum_to_one = TRUE`时使用equality约束并执行数值闭合。OLS/ridge若仍含负系数，会被自动选择器标记为无效组成，而不会成为推荐主结果。不要因为输出经过了自动检查，就省略上述人工审计。

如确需把OLS/ridge投影到单纯形用于绘图或敏感性分析，必须显式声明，并保留原始系数：

```r
ridge_projected <- deconvolve(
  input_cc, reference_cc,
  method = "ridge",
  coefficient_policy = "simplex"
)

ridge_projected$raw_estimates  # 未修改的ridge系数
ridge_projected$estimates      # 显式投影后的组成
```

投影结果不能表述为原始ridge估计。

## 第11步：运行 OOR 诊断

```r
oor <- diagnose_oor(input_cc, fit, reference_cc)
oor
unique(oor$calibration_status)
unique(oor$calibration_n)
```

没有来自相同平台、参考和处理流程的在参考范围内校准分布时，`empirical_upper_p` 会是 `NA`，同时返回`calibration_status = "not_calibrated"`和`calibration_n = 0`。此时OOR分数只能用于描述性比较，不能伪装成有阈值意义的P值。有合格的独立校准分数后，按下述方式计算经验上尾P值：

```r
oor_calibrated <- diagnose_oor(
  input_cc, fit, reference_cc,
  calibration = independent_in_reference_oor_scores
)
```

校准分数不能来自同一分析队列的循环拟合。

## 第12步：用 bootstrap 评估标记集敏感性

先用较少重复估算时间：

```r
system.time({
  bootstrap_smoke <- bootstrap_deconvolution(
    input_cc, reference_cc,
    method = selected_method,
    n_boot = 20L,
    seed = 1L,
    progress = TRUE,
    min_probes = 50L
  )
})
```

确认可接受后再运行正式重复：

```r
bootstrap <- bootstrap_deconvolution(
  input_cc, reference_cc,
  method = selected_method,
  n_boot = 200L,
  seed = 20260823L,
  progress = TRUE,
  reuse_cbs_nu = TRUE,
  min_probes = 50L
)

bootstrap$n_success
bootstrap$n_success_by_sample
bootstrap$failures
bootstrap$sample_failures
bootstrap$runtime_seconds
bootstrap$reused_cbs_nu
```

0.2.1会显示完成百分比、已用时间、ETA和失败数。CBS默认复用点估计选出的`nu`，避免每次重复搜索整个参数网格；这通常能显著提速，并在`bootstrap$reused_cbs_nu`中留下审计记录。若研究目标要求每次重复重新选择`nu`，设置`reuse_cbs_nu = FALSE`，但应预期明显更长的运行时间。正式大队列仍建议先测时，并在可恢复的批处理环境运行。

这些区间衡量的是所选标记集的敏感性。默认 `calibration_factor = 1` 未经外部校准，不能自动解释为具有正确覆盖率的频率学置信区间。

## 第13步：导出结果

`fit$estimates` 是“细胞类型 × 样本”矩阵。为便于表格软件使用，通常转置为“样本 × 细胞类型”：

```r
fractions <- data.frame(
  sample_id = colnames(fit$estimates),
  t(fit$estimates),
  check.names = FALSE
)

utils::write.table(
  fractions,
  "selected_cell_fractions.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

utils::write.table(
  oor,
  "selected_method_oor.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

saveRDS(fit, "selected_deconvolution_result.rds")
saveRDS(bootstrap, "selected_method_bootstrap.rds")
```

不要只保留最终比例表；至少同时保存方法、参考ID、共同探针、收敛状态、残差、OOR、软件版本和会话信息。

## 第14步：生成 QC 报告

```r
write_qc_report(
  fit,
  reference_cc,
  "deconvolution_QC.html",
  input = input_cc,
  recommendations = recommendations
)

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
```

打开 HTML，确认方法、样本、比例、残差、OOR和推荐表均完整。QC报告是审计入口，不替代对参考适用性和外部真实性的判断。

## 第15步：从IDAT文件开始分析

每个样本必须有匹配的Red/Grn IDAT文件。先分步运行，以便审计检测P值和预处理质量：

```r
rg <- read_idat("path/to/idat_directory")
prep <- preprocess_idat(
  rg,
  method = "noob",
  detection_cutoff = 0.01,
  filter_failed = TRUE
)

head(prep$qc)
fit_idat <- deconvolve(
  prep$input, reference,
  method = "pgnnls"
)
```

确认流程后，也可使用一站式封装：

```r
idat_run <- deconvolve_idat(
  "path/to/idat_directory",
  reference,
  preprocessing = "noob",
  methods = c("pgnnls", "epidish_rpc", "epidish_cp")
)

idat_run$preprocessing$qc
idat_run$results$pgnnls$estimates
```

不要丢弃`detection_p`、`qc`、预处理方法和原始样本表。`.idat.gz`可由`read_idat()`暂存解压。原生FlowSorted/IDOL流程应使用`deconvolve_houseman_idat()`，并优先传入本地缓存的`referenceset`以避免隐式下载。

## 第16步：组织专用和无参考方法

HiTIMED、HiBED、EpiSCORE、MethylResolver和methylCC需要各自的上游包、参考资源和适用组织。ReFACTor返回未标注的潜在成分，不是带细胞名称的比例。运行前用`method_info()`和`list_methods()`确认输入类型、依赖、支持级别和许可条件。

```r
method_info("hitimed")
method_info("refactor")

# 仅示意；必须使用对应组织和上游资源
tumour_fit <- deconvolve_hitimed(beta, tumour_type = "BRCA", layer = 6L)
latent_fit <- estimate_refactor(beta, k = 5L)
```

## 第17步：结果解释边界

如果没有配对的 CBC、FACS、流式分选、已知混合物比例或其他独立真值，只能报告“流程成功”和“估计结果”，不能声称准确度已验证。小样本表型相关性尤其不应作推断性解读。

## 常见问题速查

| 现象 | 用户应采取的措施 |
|---|---|
| 方法显示不可运行 | 查看 `list_methods()` 的依赖列并安装相应可选包 |
| 共同探针太少 | 核对平台、探针ID格式和参考来源，不要盲目降低阈值 |
| pGNNLS返回矩阵但未收敛 | 查看`projected_gradient`和参考条件数；增加迭代次数前先排查共线性 |
| OLS/ridge出现负比例 | 保留原始解作敏感性分析；主结果优先选非负约束方法 |
| EpiDISH比例和不为1 | 确认安装的是0.2.1或后续版本且`sum_to_one = TRUE`；审计`raw_estimates`和`backend_constraint` |
| `houseman_cp`与`epidish_cp`完全相同 | 这是预期别名，不应作为两个算法计数 |
| OOR P值为NA | 检查`calibration_status`；提供兼容独立校准分布，否则只描述原始分数 |
| CBS bootstrap耗时很长 | 使用进度/ETA并保持`reuse_cbs_nu = TRUE`；先用20次测时 |
| 结果看似合理但没有真值 | 明确写为未验证估计，不能声称准确 |

# 附录A：全部导出函数、参数和可选项

这一部分是面向初学者的API字典。`必填`表示调用时必须提供；“默认值”是省略参数时包实际采用的值。函数还有`...`时，只会把参数传给指定后端；不要把不属于该后端的参数混进去。

## A1. 输入、探针和参考矩阵

### `read_methylation()`：建立标准输入

```r
read_methylation(
  x,
  platform = NULL,
  metadata = NULL,
  harmonize = TRUE,
  duplicate_strategy = c("mean", "median")
)
```

| 参数 | 可选项/默认值 | 菜鸟解释 |
|---|---|---|
| `x` | 必填；数值Beta矩阵或支持的Bioconductor对象 | 矩阵必须是CpG行、样本列，有限值在0到1之间 |
| `platform` | `NULL`自动推断；也可写`"450K"`、`"EPICv1"`、`"EPICv2"`、`"unknown"` | 已知芯片时建议明确填写 |
| `metadata` | `NULL`；或样本×变量的`data.frame` | 行名必须能按样本名排列 |
| `harmonize` | `TRUE`或`FALSE`；默认`TRUE` | 是否规范EPIC v2后缀并合并重复探针 |
| `duplicate_strategy` | `"mean"`或`"median"`；默认`"mean"` | 重复探针Beta值的合并方式 |

返回`MethArrayInput`。常用字段是`input$beta`、`input$platform`、`input$metadata`和`input$probe_harmonization`。

### `as_beta_matrix()`：取出Beta矩阵

```r
as_beta_matrix(x)
```

`x`是标准输入、支持的Bioconductor对象或已有矩阵。无可选参数，返回普通数值矩阵。它不会替你选择参考或反卷积。

### `detect_platform()`：根据探针ID猜芯片

```r
detect_platform(x)
```

`x`可以是矩阵或探针ID向量。无可选参数，返回`"450K"`、`"EPICv1"`、`"EPICv2"`或`"unknown"`。这是启发式判断；已知实验平台优先相信样本表和芯片记录。

### `normalize_probe_ids()`：去除EPIC v2设计后缀

```r
normalize_probe_ids(ids)
```

`ids`是字符型探针ID。函数仅去除末尾类似`_TC21`的设计后缀，不会修改任意字符串中间的内容。

### `harmonize_probes()`：合并重复探针

```r
harmonize_probes(
  beta,
  strategy = c("mean", "median", "min", "best_detection"),
  detection_p = NULL,
  normalize_ids = TRUE
)
```

| 参数 | 全部选项 | 说明 |
|---|---|---|
| `beta` | 必填，CpG×样本矩阵 | 要整理的矩阵 |
| `strategy` | `"mean"`、`"median"`、`"min"`、`"best_detection"` | 平均、中位数、最小值，或按检测P值选择最好设计 |
| `detection_p` | 默认`NULL`；与Beta同维矩阵 | `best_detection`必须提供；检测P值合并常用`min` |
| `normalize_ids` | `TRUE`/`FALSE`，默认`TRUE` | 是否先运行探针ID规范化 |

### `create_reference()`：建立参考对象

```r
create_reference(
  matrix, id, tissue,
  platform = "unknown",
  metadata = list(),
  harmonize = TRUE,
  duplicate_strategy = c("mean", "median")
)
```

| 参数 | 可选项/默认值 | 说明 |
|---|---|---|
| `matrix` | 必填，CpG×细胞类型 | 列名必须是唯一细胞名称 |
| `id` | 必填，非空字符串 | 建议包含来源和版本，例如`"EpiDISH_Blood_2026-08"` |
| `tissue` | 必填，组织描述 | 例如`"adult blood"`、`"BRCA tumour"` |
| `platform` | 默认`"unknown"`；可为一个或多个平台标签 | 声明参考兼容平台 |
| `metadata` | 默认空`list()` | DOI、论文、下载日期、文件哈希、预处理方法等来源信息 |
| `harmonize` | 默认`TRUE` | 是否规范并合并重复探针 |
| `duplicate_strategy` | `"mean"`或`"median"` | 参考重复行的合并方法 |

### `check_compatibility()`：运行前兼容性检查

```r
check_compatibility(
  input, reference,
  min_probes = 50L,
  min_retention = 0.5
)
```

| 参数 | 合法范围 | 说明 |
|---|---|---|
| `input` | 必填 | Beta矩阵或`MethArrayInput` |
| `reference` | 必填 | `MethReference` |
| `min_probes` | 正整数；默认50 | 最少共同探针数 |
| `min_retention` | 0到1；默认0.5 | 至少保留参考探针的比例 |

返回值包括`compatible`、`reasons`、`common_probes`、`n_common`、`retention`和`platform_ok`。

## A2. 方法清单和推荐器

### `list_methods()`

```r
list_methods(refresh_availability = TRUE)
```

`refresh_availability = TRUE`会实际检查可选依赖；`FALSE`只看登记信息，速度更快。重要列包括`implemented`、`support_level`、`alias_of`、`independent_backend`、`dependency_installed`和`runnable`。

### `method_support_summary()`

```r
method_support_summary(refresh_availability = TRUE)
```

参数选项与`list_methods()`相同，返回去重后的登记数、支持数、独立后端数和当前可运行数。

### `method_info()`

```r
method_info(method)
```

`method`必须是`list_methods()$method`中的单个名称。无其他选项。用它确认某个名字是独立算法、别名、仅文献登记还是外部服务。

### `load_frozen_recommender()`

```r
model <- load_frozen_recommender()
```

`type = "method"`（默认）加载原方法排名模型；`type = "configuration"` 加载
平台分层的参考×求解器模型。两者只使用开发数据；联合配置调用见下文 0.5.1 示例。

### `calibrate_recommender()`

```r
calibrate_recommender(
  metrics,
  error_metric = "rmse",
  context_columns = intersect(
    c("tissue", "platform", "resolution"), names(metrics)
  )
)
```

| 参数 | 可选项 | 说明 |
|---|---|---|
| `metrics` | 必填`data.frame` | 至少包含`method`和误差列 |
| `error_metric` | 默认`"rmse"`；可换成表内其他“越小越好”的列 | 例如`"mae"` |
| `context_columns` | 默认自动选`tissue`、`platform`、`resolution`中存在的列；也可`character()` | 定义分层应用情境 |

### `recommend_deconvolution()`

```r
recommend_deconvolution(
  input,
  tissue = "unknown",
  tumour = FALSE,
  high_resolution = FALSE,
  reference = NULL,
  benchmark_model = NULL
)
```

| 参数 | 全部选项/默认值 | 说明 |
|---|---|---|
| `input` | 必填 | 输入对象或Beta矩阵 |
| `tissue` | 默认`"unknown"`；自由文本 | 规则识别`cord/placenta/newborn`、`blood/leuk/PBMC`等关键词 |
| `tumour` | `TRUE`/`FALSE`，默认`FALSE` | 是否为肿瘤组织 |
| `high_resolution` | `TRUE`/`FALSE`，默认`FALSE` | 是否优先更细免疫亚群 |
| `reference` | 默认`NULL`；或`MethReference` | 提供后会加入参考兼容性门控 |
| `benchmark_model` | 默认`NULL`；或推荐模型 | 可传`load_frozen_recommender()`或`calibrate_recommender()`结果 |

## A3. 核心反卷积函数

### `deconvolve()`：统一主入口

```r
deconvolve(
  input,
  reference = NULL,
  method = "pgnnls",
  sum_to_one = TRUE,
  min_probes = 50L,
  min_retention = 0.5,
  engine = c("auto", "R", "cpp"),
  coefficient_policy = c("auto", "raw", "truncate", "simplex"),
  na_action = c("sample_subspace", "cohort_complete", "fail"),
  ...
)
```

`method`全部可选名称如下：

| 方法值 | 类型 | 重要说明 |
|---|---|---|
| `"pgnnls"` | 原生非负/单纯形求解器 | 推荐的快速约束基线 |
| `"pca_pgnnls"` | 参考专属 PCA 后约束投影 | 可设 `variance_explained`、`max_components` |
| `"hmd"` | 分层质量守恒求解器 | 需要明确层级，见 HMD 教程 |
| `"ols"` | 无约束最小二乘 | 可产生负数，只作敏感性分析 |
| `"ridge"` | 岭回归 | 可产生负数；`...`可设`lambda` |
| `"bvls"` | 有界最小二乘 | 需要`bvls`包 |
| `"lasso"` | 非负lasso | 需要`glmnet` |
| `"elastic_net"` | 非负弹性网 | 需要`glmnet` |
| `"epidish_rpc"` | EpiDISH RPC | 需要`EpiDISH` |
| `"epidish_cp"` | EpiDISH CP | 0.2.1支持组成闭合 |
| `"epidish_cbs"` | EpiDISH CBS | 较慢，可调`nu.v` |
| `"houseman_cp"` | `epidish_cp`别名 | 不得重复计数 |
| `"methylcc"` | methylCC适配器 | 通常建议直接调用`deconvolve_methylcc()` |
| `"refactor"` | ReFACTor潜在成分 | 必须给`k`；不是命名细胞比例 |
| `"episcore"` | EpiSCORE | 需要基因级参考 |
| `"hitimed"` | HiTIMED | 必须给`tumour_type` |
| `"hibed"` | HiBED | 脑组织专用 |
| `"methylresolver"` | MethylResolver | 肿瘤混合物适配器 |

其他主参数：

| 参数 | 全部选项/范围 | 说明 |
|---|---|---|
| `reference` | 默认`NULL`；多数方法必须为`MethReference` | 专用适配器可能使用内部或不同格式参考 |
| `sum_to_one` | `TRUE`/`FALSE`；默认`TRUE` | 是否要求组成和为1 |
| `min_probes` | 正整数；默认50 | 共同探针下限 |
| `min_retention` | 0到1；默认0.5 | 参考保留下限 |
| `engine` | `"auto"`、`"R"`、`"cpp"` | 编译版 pGNNLS 支持观测子空间；可用时 auto 优先 C++ |
| `na_action` | `"sample_subspace"`、`"cohort_complete"`、`"fail"` | 逐样本观测探针、全队列交集或拒绝缺失 |
| `coefficient_policy` | `"auto"`、`"raw"`、`"truncate"`、`"simplex"` | 自动/原始/负值截零/投影到非负且和为1；原始值保存在`raw_estimates` |

`...`的全部包内已知选项：

| 方法 | `...`参数 | 默认/范围 |
|---|---|---|
| pGNNLS | `tol`、`max_iter` | `1e-8`、`5000L`；容差必须>0，迭代数为正整数 |
| ridge | `lambda` | 默认`1e-6`，非负数 |
| BVLS | `lower`、`upper` | 默认0和1；可为标量或每个细胞一个值 |
| lasso/elastic-net | `lambda`、`nfolds` | `lambda = NULL`时交叉验证；`nfolds = 5L`且至少3 |
| EpiDISH三种方法 | `maxit`、`nu.v`、`constraint`、`backend_verbose` | 50；`c(0.25,0.5,0.75)`；`"equality"`或`"inequality"`；默认不显示后端输出 |
| HiTIMED | `tumour_type`、`layer`、`tissue_type` | 肿瘤代码；1到6；默认`"tumor"` |
| HiBED | `layer` | 1或2，默认2 |
| ReFACTor | `k`、`sparsity`、`covariates`及TCA选项 | `k`必填；默认500个CpG；协变量默认NULL |
| MethylResolver | `alpha`、`absolute`及上游选项 | `seq(0.5,0.9,0.05)`；默认FALSE |
| EpiSCORE | `array_type`、`preaggregated`、`use_weights`、`weight_threshold` | 见专用函数章节 |
| methylCC | `find_dmrs_object`、`demo`及`methylCC::estimatecc()`选项 | 版本依赖；优先直接调用专用函数 |

最重要的返回字段：`estimates`、`raw_estimates`、`method`、`reference_id`、`common_probes`、`probe_retention`、`residual_rmse`、`convergence`、`runtime_seconds`和`diagnostics`。

### `deconvolve_many()`：一次跑多个方法

```r
deconvolve_many(
  input,
  reference = NULL,
  methods = c("pgnnls", "ols", "ridge", "epidish_rpc"),
  continue_on_error = TRUE,
  method_args = list(),
  ...
)
```

| 参数 | 选项 | 说明 |
|---|---|---|
| `methods` | 一个或多个`deconvolve()`方法名 | 不要同时放`epidish_cp`和其别名`houseman_cp` |
| `continue_on_error` | `TRUE`/`FALSE`；默认`TRUE` | TRUE会把失败保存为`MethDeconvFailure`，其他方法继续 |
| `method_args` | 命名`list()` | 每种方法的专属参数 |
| `...` | 共同参数 | 传给所有方法，例如`min_probes` |

```r
fits <- deconvolve_many(
  input, reference,
  methods = c("pgnnls", "ridge", "epidish_cbs"),
  method_args = list(
    pgnnls = list(tol = 1e-8, max_iter = 10000L),
    ridge = list(lambda = 1e-4),
    epidish_cbs = list(nu.v = c(0.25, 0.5, 0.75))
  ),
  min_probes = 50L
)
```

### `select_best_result()`：带硬门控选结果

```r
select_best_result(
  results,
  recommendations = NULL,
  tie_band = 0.05,
  min_probe_retention = 0.5,
  severe_oor_methods = character()
)
```

| 参数 | 默认/范围 | 说明 |
|---|---|---|
| `results` | 必填，命名结果列表 | 通常来自`deconvolve_many()` |
| `recommendations` | `NULL`或推荐表 | 提供时结合开发误差排名 |
| `tie_band` | 非负数，默认0.05 | 开发误差接近多少算“近似并列” |
| `min_probe_retention` | 0到1，默认0.5 | 低于此值不可入选 |
| `severe_oor_methods` | 默认空字符向量 | 外部校准判为严重OOR的方法名；这些方法不可入选 |

如果没有方法通过收敛、组成合法性、兼容性、保留率和OOR门控，函数会弃权，而不是硬选一个。

### `project_simplex()`：数值投影工具

```r
project_simplex(x, z = 1)
```

`x`必须是有限数值向量；`z`是目标总和，默认1且必须>0。输出非负且和为`z`。这只是数学后处理，不会把错误参考变正确。

## A4. 诊断、不确定性和报告

### `diagnose_deconvolution()`

```r
diagnose_deconvolution(result, reference)
```

两个参数都必填，无可选项。返回参考条件数、VIF、组成和误差、负值比例、最小估计、残差、队列相对OOR Z分数及警告。

### `diagnose_oor()`

```r
diagnose_oor(input, result, reference, calibration = NULL)
```

| 参数 | 选项 | 说明 |
|---|---|---|
| `input`、`result`、`reference` | 必填 | 必须来自同一拟合流程 |
| `calibration` | 默认`NULL`；或有限数值向量 | 相同平台、预处理、参考和评分流程的独立在参考范围OOR分数 |

无校准时原始`oor_score`仍有效，但`empirical_upper_p`为NA。经验P使用有限样本修正`(1 + 大于等于观察分数的校准个数)/(n + 1)`。

### `bootstrap_deconvolution()`

```r
bootstrap_deconvolution(
  input, reference,
  method = "pgnnls",
  n_boot = 200L,
  conf = 0.95,
  seed = 1L,
  calibration_factor = 1,
  progress = interactive(),
  progress_every = NULL,
  reuse_cbs_nu = TRUE,
  ...
)
```

| 参数 | 全部选项/范围 | 说明 |
|---|---|---|
| `method` | `deconvolve()`支持的方法；默认pGNNLS | CBS通常最慢 |
| `n_boot` | 至少2；默认200 | 正式论文应预先规定重复数 |
| `conf` | 0到1之间；默认0.95 | 分位数区间水平 |
| `seed` | 单个整数；默认1 | 复现抽样 |
| `calibration_factor` | ≥1；默认1 | 外部验证支持时才可扩大区间；不能随意调 |
| `progress` | `TRUE`、`FALSE`或回调函数；默认交互环境显示 | 回调收到completed、total、percent、elapsed、ETA、failures、method |
| `progress_every` | `NULL`自动约每1%报告；或正整数 | 每多少次重复报告一次 |
| `reuse_cbs_nu` | `TRUE`/`FALSE`；默认`TRUE` | CBS是否复用点估计选择的nu |
| `...` | 所有`deconvolve()`参数 | 例如`min_probes`、`engine`、方法专属参数 |

返回`point`、`draws`、`lower`、`upper`、`n_success`、`n_success_by_sample`、`failures`、`sample_failures`、`runtime_seconds`和`reused_cbs_nu`。
`n_success`只统计所有样本均有限且收敛的重复；`n_success_by_sample`统计逐样本成功次数。
未收敛或非有限的样本重复不进入区间，其他有效样本继续保留。部分成功的重复也记录在`failures`中；
使用区间时应核对每个样本的有效重复数。

### `write_qc_report()`

```r
write_qc_report(
  result, reference, file,
  input = NULL,
  recommendations = NULL,
  title = "EpiDeconvHub quality-control report"
)
```

`result`、`reference`、`file`必填；`input`可选，提供后报告包含尺度无关OOR；`recommendations`可选；`title`可换成任意非空标题。输出是自包含HTML路径。

## A5. IDAT和原生Houseman/IDOL流程

### `read_idat()`

```r
read_idat(
  path,
  recursive = TRUE,
  decompress = TRUE,
  cache_dir = tempfile("epideconvhub_idat_"),
  extended = TRUE
)
```

| 参数 | 选项 | 说明 |
|---|---|---|
| `path` | 必填目录 | 包含唯一配对的Red/Grn IDAT |
| `recursive` | TRUE/FALSE，默认TRUE | 是否搜索子目录 |
| `decompress` | TRUE/FALSE，默认TRUE | `.idat.gz`是否解压暂存；压缩输入不能设FALSE |
| `cache_dir` | 默认临时目录；可指定持久目录 | 解压/暂存位置 |
| `extended` | TRUE/FALSE，默认TRUE | 传给`minfi::read.metharray.exp()` |

### `preprocess_idat()`

```r
preprocess_idat(
  rg,
  method = c("noob", "funnorm", "raw"),
  detection_cutoff = 0.01,
  filter_failed = TRUE
)
```

| 参数 | 全部选项 | 说明 |
|---|---|---|
| `rg` | 必填RGChannelSet | 通常来自`read_idat()` |
| `method` | `"noob"`、`"funnorm"`、`"raw"` | noob背景校正、功能归一化、原始预处理 |
| `detection_cutoff` | 0到1，默认0.01 | 检测P阈值 |
| `filter_failed` | TRUE/FALSE，默认TRUE | 是否把检测失败Beta置NA |

返回`input`、`detection_p`、`detection_p_raw`、`qc`、`processed`、`preprocessing`、`detection_cutoff`和芯片注释。

### `deconvolve_idat()`

```r
deconvolve_idat(
  path, reference,
  methods = c("pgnnls", "epidish_rpc", "epidish_cp"),
  preprocessing = c("noob", "funnorm", "raw"),
  ...
)
```

`path`和`reference`必填；`methods`接受`deconvolve_many()`方法名；`preprocessing`三选一；`...`全部传给`deconvolve_many()`。

### `deconvolve_houseman_idat()`

```r
deconvolve_houseman_idat(
  path,
  referenceset = NULL,
  allow_download = FALSE,
  composite_cell_type = "Blood",
  process_method = "preprocessNoob",
  probe_select = "IDOL",
  cell_types = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu"),
  reference_platform = "IlluminaHumanMethylationEPIC",
  cache_dir = tempfile("epideconvhub_houseman_idat_"),
  ...
)
```

| 参数 | 默认/选项 | 说明 |
|---|---|---|
| `referenceset` | 默认NULL | 推荐传本地FlowSorted参考RGChannelSet |
| `allow_download` | 默认FALSE | 仅明确允许ExperimentHub联网时设TRUE |
| `composite_cell_type` | 默认`"Blood"` | 传上游复合组织类型 |
| `process_method` | 默认`"preprocessNoob"` | 上游支持的预处理名称 |
| `probe_select` | 默认`"IDOL"` | 上游支持的探针选择模式 |
| `cell_types` | 默认六类血细胞 | 可按上游参考支持范围修改 |
| `reference_platform` | 默认EPIC完整平台名 | 必须与参考集一致 |
| `cache_dir` | 默认临时目录 | 压缩IDAT暂存目录 |
| `...` | 上游`estimateCellCounts2()`参数 | 版本依赖；先查看该函数帮助 |

## A6. 组织专用和无参考适配器

### `deconvolve_methylcc()`与`prepare_methylcc_dmrs()`

```r
deconvolve_methylcc(object, ...)
prepare_methylcc_dmrs(cache_file = NULL, overwrite = FALSE)
```

`object`必须是methylCC支持的`RGChannelSet`、`GenomicMethylSet`或`BSseq`。`...`传给`methylCC::estimatecc()`；常用`find_dmrs_object`传预计算模型，或`demo = TRUE`使用上游演示模式。`prepare_methylcc_dmrs()`的`cache_file`是可选RDS路径，`overwrite`控制是否重建。默认模型需要methylCC、minfi和FlowSorted.Blood.450k。

### `estimate_refactor()`

```r
estimate_refactor(
  input, k,
  sparsity = 500L,
  covariates = NULL,
  ...
)
```

`k`是正整数潜在来源数，必须预先决定；`sparsity`是选取信号CpG数量；`covariates`为样本×协变量矩阵；`...`传给`TCA::refactor()`。输出`scores`和`loadings`没有细胞类型标签。

### `deconvolve_hitimed()`

```r
deconvolve_hitimed(
  input, tumour_type,
  layer = 6L,
  tissue_type = "tumor"
)
```

`tumour_type`是HiTIMED支持的单个TCGA式肿瘤代码，例如`"BRCA"`；`layer`只能是1至6；`tissue_type`默认`"tumor"`，非肿瘤标签必须是上游HiTIMED认可的值。

### `deconvolve_hibed()`

```r
deconvolve_hibed(input, layer = 2L)
```

`layer`只能为1或2，默认2。仅用于HiBED适用的脑组织问题。

### `deconvolve_methylresolver()`

```r
deconvolve_methylresolver(
  input,
  reference = NULL,
  alpha = seq(0.5, 0.9, by = 0.05),
  absolute = FALSE,
  ...
)
```

`reference = NULL`使用上游内部签名，也可提供CpG×细胞类型矩阵；`alpha`是最小截尾平方网格；`absolute`决定是否返回纯度缩放的绝对比例；`...`传上游MethylResolver。适配器内部固定临时输出、串行运行和样本名审计，不要在`...`中重复覆盖核心输入名。

### `deconvolve_episcore()`

```r
deconvolve_episcore(
  input, reference,
  array_type = NULL,
  preaggregated = FALSE,
  use_weights = TRUE,
  weight_threshold = 0.4
)
```

| 参数 | 全部选项 | 说明 |
|---|---|---|
| `reference` | 必填基因×细胞矩阵，最后一列为权重 | 至少10个匹配基因 |
| `array_type` | `NULL`自动；或`"450k"`、`"850k"`、`"EPICv2"` | 未知平台时必须手工给出 |
| `preaggregated` | TRUE/FALSE，默认FALSE | TRUE表示输入已经是基因×样本，不再从CpG聚合 |
| `use_weights` | TRUE/FALSE，默认TRUE | 是否使用参考最后一列权重 |
| `weight_threshold` | 默认0.4 | 选择信息基因的权重阈值 |

### `hierarchical_deconvolution()`

```r
hierarchical_deconvolution(
  input,
  broad_reference,
  fine_reference,
  compartment = "Immune",
  method = "pgnnls",
  min_compartment = 1e-4,
  clip = TRUE,
  ...
)
```

| 参数 | 选项 | 说明 |
|---|---|---|
| `broad_reference` | 必填 | 必须包含目标大类和至少一个其他大类 |
| `fine_reference` | 必填 | 目标大类内部亚型参考 |
| `compartment` | 默认`"Immune"` | 必须精确匹配大类参考列名 |
| `method` | 默认pGNNLS；可用兼容的`deconvolve()`方法 | 两阶段使用同一方法 |
| `min_compartment` | 0到1，默认`1e-4` | 低于阈值的样本不进行第二阶段 |
| `clip` | TRUE/FALSE，默认TRUE | 是否把重建的条件Beta限制到0到1 |
| `...` | `deconvolve()`参数 | 例如`min_probes`、`engine`、`tol` |

## A7. 模拟和基准测试

### `simulate_mixtures()`

```r
simulate_mixtures(
  reference,
  proportions,
  noise_sd = 0,
  seed = 1L
)
```

`proportions`必须是细胞类型×样本矩阵，行名与参考列名完全一致，每列非负且和为1；`noise_sd`为非负高斯噪声标准差；`seed`为单个整数。返回标准输入，并在属性`truth`保存真值。

### `benchmark_deconvolution()`

```r
benchmark_deconvolution(estimate, truth)
```

`estimate`可为`MethDeconvResult`或估计矩阵；`truth`为细胞类型×样本真值矩阵。无其他选项。返回每细胞`MAE`、`RMSE`、bias、Pearson、Spearman以及总体指标。

# 附录B：一段可以直接改路径运行的完整模板

```r
library(EpiDeconvHub)

# 1. 修改三个路径
beta_file <- "input/beta_matrix.tsv"
reference_file <- "reference/reference_matrix.tsv"
output_dir <- "results/run_001"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. 读取：第一列必须是CpG ID
beta <- as.matrix(utils::read.delim(
  beta_file, row.names = 1, check.names = FALSE
))
reference_matrix <- as.matrix(utils::read.delim(
  reference_file, row.names = 1, check.names = FALSE
))
storage.mode(beta) <- "double"
storage.mode(reference_matrix) <- "double"

# 3. 基础审计
stopifnot(nrow(beta) > ncol(beta))
stopifnot(all(is.finite(beta) | is.na(beta)))
stopifnot(min(beta, na.rm = TRUE) >= 0, max(beta, na.rm = TRUE) <= 1)
stopifnot(!anyDuplicated(colnames(beta)))

# 4. 建对象；把平台和组织改成真实值
input <- read_methylation(beta, platform = "EPICv1")
reference <- create_reference(
  reference_matrix,
  id = "my_reference_v1",
  tissue = "adult blood",
  platform = c("450K", "EPICv1")
)

# 5. 兼容性
compat <- check_compatibility(input, reference)
print(compat)
stopifnot(isTRUE(compat$compatible))

# 6. 推荐与多算法运行
recommendations <- recommend_deconvolution(
  input,
  tissue = "adult blood",
  tumour = FALSE,
  high_resolution = FALSE,
  reference = reference,
  benchmark_model = load_frozen_recommender()
)
fits <- deconvolve_many(
  input, reference,
  methods = c("pgnnls", "ridge", "epidish_rpc", "epidish_cp"),
  continue_on_error = TRUE
)

# 7. 选择；可能合理弃权
selection <- select_best_result(fits, recommendations)
utils::write.table(
  selection, file.path(output_dir, "method_selection.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
if (!any(selection$selected)) {
  stop("No method passed all hard gates; inspect failures and diagnostics.")
}
selected_method <- selection$method[selection$selected][1]
fit <- fits[[selected_method]]

# 8. OOR与bootstrap
oor <- diagnose_oor(input, fit, reference)
boot <- bootstrap_deconvolution(
  input, reference,
  method = selected_method,
  n_boot = 200L,
  seed = 20260823L,
  progress = TRUE,
  reuse_cbs_nu = TRUE
)

# 9. 导出
fractions <- data.frame(
  sample_id = colnames(fit$estimates),
  t(fit$estimates),
  check.names = FALSE
)
utils::write.table(
  fractions, file.path(output_dir, "cell_fractions.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
utils::write.table(
  oor, file.path(output_dir, "oor.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
saveRDS(fits, file.path(output_dir, "all_fits.rds"))
saveRDS(boot, file.path(output_dir, "bootstrap.rds"))
write_qc_report(
  fit, reference,
  file.path(output_dir, "QC_report.html"),
  input = input,
  recommendations = recommendations
)
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)
```


# HMD：分层质量守恒反卷积完整教程（0.3.1）

HMD 先确定父级质量，再对全部子类同时求解非负全局二次规划，使每个父级的
子类总量严格等于其固定质量。默认 child_cone 使用子类 NNLS、总量归一及父级聚合；
centroid 是父级中心约束拟合备选。探针权重只用于 Stage 2。默认 lambda=0，
实际数值正则化下限为 1e-10；QP 退化时用求解同一问题的投影梯度回退。

原始模型贡献、阈值门控后的报告贡献和物理校准定量值分别保存。
参考内闭合分配不能自动解释为物理细胞计数比例。旧 hierarchical_deconvolution()
仍使用条件 Beta 流程，与 HMD 是不同实现。

## H1. 用包内小例子完整运行

示例包含 120 个合成 CpG、6 个虚拟子类、3 个父级和 8 个已知混合物。
它用于学习软件，不是真实生物学参考或物理校准材料。

```r
library(EpiDeconvHub)
read_example <- function(name) {
  as.matrix(read.delim(
    system.file("extdata", name, package = "EpiDeconvHub"),
    row.names = 1, check.names = FALSE
  ))
}
X <- read_example("hmd_example_reference.tsv")
beta <- read_example("hmd_example_beta.tsv")
truth <- read_example("hmd_example_truth.tsv")
mapping <- read.delim(system.file(
  "extdata", "hmd_example_groups.tsv", package = "EpiDeconvHub"
))
groups <- setNames(mapping$parent, mapping$child)
reference <- create_reference(X, "hmd_synthetic_v1", "synthetic")
reference <- create_hierarchical_reference(reference, groups)
input <- read_methylation(beta, platform = "unknown")
fit <- deconvolve(input, reference, method = "hmd")
fit
fit$numerical_diagnostics
```

groups 必须是“子类名字→父级名字”的字符向量，不能只按列顺序填无名向量。
父级和子类可以同名；结果长表通过 node_level 区分。

```r
fit$parent_estimates
fit$reported_contributions
fit$unresolved_mass
head(fit$node_results)
stopifnot(max(fit$numerical_diagnostics$mass_error) <= 1e-8)
```

estimates 是未经门控的模型贡献；parent_estimates 是固定父级质量。
没有报告校准时，reported_contributions 为未报告贡献，全部质量进入父级 unresolved_mass，
原始 estimates 仍完整返回。没有匹配的物理校准时 quantitative_estimates 为 NA。
这些缺失或未报告值不能当成细胞真正不存在。

## H2. 用训练/校准材料建立报告阈值

```r
calibration <- calibrate_hmd_reporting(
  input, reference, truth, probability = .95, specimen = "synthetic"
)
fit_reported <- deconvolve_hmd(
  input, reference, reporting_calibration = calibration, specimen = "synthetic"
)
calibration$thresholds
fit_reported$reported_contributions
fit_reported$unresolved_mass
```

上面为了演示接口复用了小例子；正式研究须将训练/校准材料与测试材料分开。
truth 中的精确零定义该节点的零真值材料；用其模型分配的指定分位数建立阈值，
quantile 使用 type=1；某子类没有可用零真值材料时阈值为 Inf。
此阈值仅属于给定设计下的报告规则，不是物理 LoD/LoQ。

校准匹配参考矩阵及版本、层级、平台、预处理、标本、分母、父级策略、lambda 与权重。
可以在 reference$metadata$preprocessing 写入预处理标签。
不同样本权重矩阵不能无说明迁移到不同队列；不匹配时明确报错。

## H3. 使用真实十二亚型血液参考

EpiDISH 提供 Salas 数据构建的十二亚型参考：EPIC 使用 cent12CT.m，
450K 使用 cent12CT450k.m。直接从上游安装包读取，保留其来源及引用。
HMD 本身只需要 nnls 和 quadprog；此资源流程才需要可选 EpiDISH。
先把自己的 Beta 矩阵保存为相对路径 data/blood_beta.tsv，再运行以下代码。

```r
if (!requireNamespace("EpiDISH", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("EpiDISH")
}
resource <- new.env(parent = baseenv())
data("cent12CT.m", package = "EpiDISH", envir = resource)
X_blood <- resource$cent12CT.m
groups_blood <- c(
  CD4Tnv = "T", Baso = "Granulocyte", CD4Tmem = "T", Bmem = "B",
  Bnv = "B", Treg = "T", CD8Tmem = "T", CD8Tnv = "T",
  Eos = "Granulocyte", NK = "NK", Neu = "Granulocyte", Mono = "Monocyte_DC"
)
reference_blood <- create_hierarchical_reference(
  create_reference(X_blood, "EpiDISH_cent12CT", "adult blood",
                   platform = "EPICv1",
                   metadata = list(source = "EpiDISH::cent12CT.m")),
  groups_blood
)
beta_blood <- as.matrix(read.delim(
  file.path("data", "blood_beta.tsv"), row.names = 1, check.names = FALSE
))
input_blood <- read_methylation(beta_blood, platform = "EPICv1")
check_compatibility(input_blood, reference_blood)
fit_blood <- deconvolve(input_blood, reference_blood, method = "hmd", specimen = "whole_blood")
```

450K 请改用 cent12CT450k.m 并将平台设为 450K。EPIC v2 ID 规范化解决探针命名，
不能独自证明参考转移有效，须结合实际验证声明兼容性。
PBMC、全血、buffy coat 的分母不能混用。十二个互斥身份参考不等于二十八个可独立定量的细胞状态。
来源：[EpiDISH](https://bioconductor.org/packages/EpiDISH/)，
[高分辨率血液参考研究](https://doi.org/10.1186/s13073-023-01211-5)。

## H4. 全部 HMD 参数与合法选项

| 参数 | 默认值/全部选项 | 说明 |
|---|---|---|
| `input` | `required` | CpG×样本 Beta 矩阵或 MethArrayInput。 |
| `reference` | `required` | MethReference，推荐使用分层参考对象。 |
| `groups` | `NULL` | 具名子类→父级映射；NULL 使用 reference$groups。 |
| `parent_strategy` | `"child_cone"; "centroid"` | 子类 NNLS 归一后聚合，或父级中心约束拟合。 |
| `parent_estimates` | `NULL` | 可选父级×样本矩阵，名称完整；保留小于或等于 1 的输入总量。 |
| `weights` | `NULL` | 非负探针权重向量或探针×样本矩阵；仅用于 Stage 2。 |
| `lambda` | `0` | 缩放后 Gram 矩阵的非负正则化系数，数值下限 1e-10。 |
| `reporting_calibration` | `NULL; FALSE; calibration object` | NULL 继承参考校准；FALSE 禁用报告校准；也可显式传入校准对象。 |
| `capability` | `NULL` | 物理校准能力表，按节点、参考、标本、平台、分母精确匹配。 |
| `specimen` | `"unspecified"` | 单个标本标签；须与校准一致。 |
| `denominator` | `"within_reference"` | 单个分母标签；明确参考内组成、DNA 贡献或细胞计数的含义。 |
| `min_probes` | `50` | 每个样本至少具有的完整探针数，正整数。 |
| `min_retention` | `0.5` | 保留参考探针的最低比例，范围 0 到 1。 |
| `tol` | `1e-8` | 正的质量/非负可行性容差；KKT 判据使用 1e-6。 |
| `max_iter` | `20000` | 投影梯度回退的最大迭代次数，正整数。 |
| `solver` | `"auto"; "projected_gradient"` | QP 优先且必要时回退，或直接用投影梯度求解同一约束问题。 |
| `ood_cutoff` | `Inf` | 外部校准的残差 RMSE 阈值；Inf 不执行 OOD 拒绝。 |
| `progress` | `FALSE; TRUE` | TRUE 显示样本进度。 |

create_hierarchical_reference(reference, groups, reporting_calibration=NULL, metadata=list())：
reference、groups 必填；校准可选；metadata 为补充元数据列表。
返回继承 MethReference 的 MethHierarchicalReference。

calibrate_hmd_reporting(input, reference, truth, groups=NULL, probability=.95,
specimen="unspecified", denominator="within_reference", ...)：前三项必填，truth 是
具名子类×样本的已知非负贡献真值；probability 严格位于 0 和 1 之间。
... 可传上表求解控制参数；不能传 reporting_calibration、capability、ood_cutoff。
返回 thresholds、n_null、probability、n_calibration、context、fit_settings、scope。

统一 deconvolve() 的 engine 对 HMD 只支持 auto/R；不支持 cpp。
coefficient_policy 只支持 auto/raw；截断或 simplex 事后处理会破坏固定父级约束。
需要总量小于 1 的建模结果时，明确传入具名 parent_estimates，不静默重新归一。

## H5. 物理校准、状态与未解析质量

capability 为数据框，必需字段是 node、reference_id、specimen、platform、denominator、
status、physical_validated、lod、loq。physical_validated 为逻辑值，lod/loq 为数值。
按照分析上下文精确匹配；父子同名时再加 node_level（fine/parent）。同一上下文、节点、
层级出现重复行会被拒绝。

子类物理定量要求 status=QUANTITATIVE_FINE、实际物理验证成立且
0≤lod≤loq≤1。低于 LoQ 的物理报告值为 NA，原始模型分配保留；
BELOW_LOD、BELOW_LOQ 是标志位。父级定量要求 QUANTITATIVE_PARENT、匹配验证及有效的
`0 <= lod <= loq <= 1`。低于父级LoQ时保留原始模型质量，定量值为NA并记录BELOW_LOQ；
低于父级LoD时另记录BELOW_LOD。
这张表用于描述已经提供的证据，填写 TRUE 不会产生新的实验证据。

本接口使用 QUANTITATIVE_FINE、QUANTITATIVE_PARENT、FINE_FINGERPRINT_SCORE、
UNRESOLVED_PARENT_FALLBACK、FULL_ABSTAIN_OOD。完整词典中的
FUNCTIONAL_STATE_SCORE 留给独立定义的状态测量；HMD 不从混合系数推出 RNA 功能状态。
默认 ood_cutoff=Inf 不执行校准 OOD 拒绝；只有明确提供适用的外部校准阈值才按此规则拒绝报告。

reported_contributions 与 unresolved_mass 属于训练阈值账本；
quantitative_estimates 与 quantitative_unresolved_mass 属于物理定量账本，两者不能混用。
父级未解析质量仍留在原父级，不重新分给通过阈值的子类。

## H6. 与其他算法比较、bootstrap 和结果导出

```r
fits <- deconvolve_many(
  input, reference, methods = c("hmd", "pgnnls"),
  method_args = list(hmd = list(lambda = .001))
)
select_best_result(fits)
boot <- bootstrap_deconvolution(
  input, reference, method = "hmd", n_boot = 5, seed = 7, progress = FALSE
)
boot$interval_target
```

方法登记只把 HMD 计为一个独立后端。推荐需要显式层级，不预设 HMD 排第一。
比较时统一参考、节点、分母和目标；选择器使用未门控 estimates，
不能用少报告制造低误差。部分质量或含拒绝报告的结果须另做目标匹配比较。
bootstrap 默认每次重估两个阶段；显式固定外部父级时是条件敏感性。
重抽样内不利用测试真值重训阈值。区间针对未经门控的模型贡献，不能自动声称达到标称覆盖率。

```r
dir.create("results", showWarnings = FALSE)
write.csv(fit$estimates, file.path("results", "hmd_model_contributions.csv"))
write.csv(fit_reported$reported_contributions, file.path("results", "hmd_reported_contributions.csv"))
write.csv(fit_reported$unresolved_mass, file.path("results", "hmd_unresolved_mass.csv"))
write.csv(fit$quantitative_estimates, file.path("results", "hmd_physical_quantities.csv"))
write.csv(fit$node_results, file.path("results", "hmd_nodes.csv"), row.names = FALSE)
write_qc_report(fit, reference, file.path("results", "hmd_report.html"), input = input)
```

常见问题：映射错误先查名称；覆盖不足先查平台与实际探针交集；
数值失败看 numerical_diagnostics 中对应样本；小父级不自动停算。
子类共线时可继续解释父级与不确定性；没有物理定量值时仍可分析有根据的模型贡献趋势。
全部未报告时先检查 reporting_status 与阈值，原始 estimates 不会被删除。
数值可行、统计误分配、报告灵敏度和物理定量能力应分别判断，质量守恒不等于零假阳性。

## 0.5.1 平台匹配与完整调用示例

### 缺失探针与固定配置的逐样本不变性

十种共同输入求解器（`pgnnls`、`pca_pgnnls`、`ols`、`ridge`、`bvls`、
`lasso`、`elastic_net`、`epidish_rpc`、`epidish_cp`、`epidish_cbs`）默认使用
`na_action = "sample_subspace"`，在各样本自己的有限观测探针上拟合。默认最低
要求为 `min_probes = 50`、`min_retention = 0.5`。相同缺失掩码共享计算；失败
样本保留缺失估计与原因。`cohort_complete` 使用全队列交集，`fail` 拒绝缺失。
专用 IDAT、组织与分层接口遵循各自的输入要求。

`pca_pgnnls` 只从参考学习投影，默认 `variance_explained = 0.99`，可另设
`max_components`。`diagnose_missingness(input, reference, cii_warn_threshold = 4)`
返回 `sample_summary`、`cii_matrix` 和标记。FIR 表示几何信息保留，CII 表示
逐细胞逆信息膨胀；标准误解释适用于满秩、内点、同方差线性模型，对约束或
鲁棒估计需结合实测表现判断。

### 可直接运行的联合选择与集成

```r
library(EpiDeconvHub)
read_example <- function(name) as.matrix(read.delim(
  system.file("extdata", name, package = "EpiDeconvHub"),
  row.names = 1, check.names = FALSE
))
ref <- create_reference(read_example("example_reference.tsv"), "example", "synthetic")
inp <- read_methylation(read_example("example_beta.tsv"), platform = "unknown")
refs <- list(example = ref)
rec <- recommend_configuration(inp, refs, methods = c("pgnnls", "pca_pgnnls"),
                               tissue = "synthetic", min_probes = 10)
sel <- select_best_configuration(inp, refs, rec, min_probes = 10)
sel$ranking
if (!sel$abstained) {
  ens <- ensemble_admissible_configurations(sel, weighting = "diagnostic_weighted")
  partial <- ensemble_admissible_configurations(sel,
    user_target_cells = rownames(sel$selected_result$estimates)[1:2])
  partial$estimates
}
model <- load_frozen_recommender("configuration")
model$development_datasets
```

新加载选项提供论文中的平台分层配置模型，只使用 GSE167998、GSE182379、
GSE77797、GSE127824、GSE180970 五个开发队列。可复算的汇总表位于安装包的
`extdata/configuration_development_metrics.tsv`。对匹配的血液参考，将模型作为
`benchmark_model` 传入推荐函数，并采用模型表中的参考 ID。外部验证标签不参与
先验；无参数的加载函数仍返回原方法排名模型。参考矩阵和可选算法另行提供。

`recommend_configuration()` 可设 `methods`、`tissue`、`tumour`、
`high_resolution`、`benchmark_model`、`min_probes`、`min_retention`、
`max_condition_number = 2000` 和 `match_platform = TRUE`。已知平台使用匹配先验，
必要时为 EPICv2 明确标记 EPICv1 代理；无匹配先验时依据诊断排序。未知平台或
显式设置 `match_platform = FALSE` 时可使用合并先验。

`select_best_configuration()` 第三个参数接收候选表；不传时根据组织、分辨率、
模型和平台匹配选项自动构建。控制项包括按参考 ID 命名的独立校准分数列表
`calibration_oor`、`oor_alpha = .01`、`max_oor_reject_fraction = .25`、
`cii_gate = 6`、`tie_band = .05` 和 `min_probe_retention = .5`；其他参数传给
`deconvolve()`。输出 `ranking`、`selected_config`、`selected_result`、
`all_results` 和 `abstained`。读取最佳拟合前先检查 `abstained`。当前联合选择
要求被评估队列的组成估计均为有限值；有失败数组时先核查其原因，再对质量合格
样本运行选择，原始逐样本拟合与失败记录可以保留。

设置 `ensemble = TRUE` 可一并返回 `ensemble_result`，并透传 `user_target_cells`。
集成支持 `weighting = "equal"` 或 `"diagnostic_weighted"`，以及
`reference_scope = "top_compatible"` 或 `"all_eligible"`。默认权重正比于保留率
乘 FIR，反比于残差 RMSE 乘 CII 平方根，并设置数值下限。`ensemble_weights`
与 `constituent_configs` 标明实际贡献。显式提供 `target_cells` 或
`user_target_cells` 时保留绝对子集质量；同时传入时二者必须一致。别名映射保留
用户要求的输出标签，跨参考聚合前仍应核对谱系覆盖。选择与集成使用队列诊断
汇总，增删样本可改变排名或权重；逐样本不变性适用于固定参考和求解器的拟合。

### 单样本插补与残差比较

`impute_single_sample_reference_knn(input, reference, k = 5L)` 返回
`MethArrayInput`，仅用当前样本的观测值及参考探针相关性填补对齐缺失项；无
正相关邻居时用参考均值，保留原观测值，无观测样本仍保留缺失。这是受 OSMI
思路启发的比较实现，不调用外部 OSMI 软件包。

`diagnose_oor_comparators(input, result, reference, calibration = NULL)` 在相同
有限探针上输出 `observed_probes`、`oor_score`、`cetygo_rmse`、
`one_minus_partial_r2`。数值校准向量只校准 OOR；命名列表可分别提供三种分数的
独立校准分布。经验上尾 P 值为 `(1 + sum(calibration >= score)) / (n + 1)`。
这些函数实现重构误差定义，不调用 CETYGO 或 deconvR 软件包。

### 保形区间与 EWAS 稳定性

`calibrate_intervals_conformal(boot_cal, truth_cal, conf = .95, cluster_id = NULL,
boot_test = NULL)` 需要独立且有实验真值的校准单位。`truth_cal` 为细胞×样本矩阵，
供者 ID 与列对应，同一供者全部访视应置于同一校准或评估划分。返回
`cell_factors`、`global_factor`、`n_calibration_units`，以及可选的
`calibrated_test`。95% 水平下少于 19 个独立单位会产生无穷因子；闭合组成的
测试区间随后截到 [0, 1]。逐细胞因子针对边际覆盖；全局因子汇总联合分数，
不会自动应用于 `calibrated_test`。

`evaluate_ewas_missingness_stability(methylation, exposure, base_covariates,
baseline_cell_covariates, alternative_cell_covariates, fdr_level = .05,
familywise_level = .05)` 比较固定结局下不同细胞校正的发现。结局为探针×样本，
协变量为样本×列，备选协变量为命名列表。必须显式对齐样本；闭合组成少放一列
以避免秩亏。仅所有样本均有限的结局探针进入共同检验范围。结果包括协变量最大
漂移、FDR 翻转计数与比例、发现数、Bonferroni Jaccard 和 P 值最大变化；属性中
保存 P 值及探针 ID。翻转比例以全部检验探针为分母，若需发现并集比例应另算。
零翻转描述所提供协变量之间的比较，本身不验证上游拟合的不变性。
