# EpiDeconvHub 用户逐步指南（中文版）

本指南面向第一次使用 EpiDeconvHub 的用户，重点不是“让函数跑完”，而是得到可审计、不会因求解器细节而误用的甲基化细胞组成结果。示例以 Illumina 450K 脐带血 Beta 矩阵为例；成人血液、肿瘤或其他组织必须换成匹配的参考矩阵和组织参数。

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
  ref = "main",
  dependencies = TRUE,
  build_vignettes = FALSE
)
```

如果使用本地 0.2.1 源码包：

```r
install.packages("EpiDeconvHub_0.2.1.tar.gz",
                 repos = NULL, type = "source")
```

Windows 从源码安装需要与 R 版本匹配的 Rtools。EpiDISH 方法及其参考数据需要另装 `EpiDISH`；BVLS、lasso 和 elastic-net 等也依赖相应建议包。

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

## 第2步：安全加载 `.rda` 数据

不要直接把未知 `.rda` 加载到全局环境。先加载到隔离环境：

```r
data_file <- "GSE62924.rda"
e <- new.env(parent = emptyenv())
loaded <- load(data_file, envir = e)

stopifnot(all(c("data.beta", "data.pheno") %in% loaded))
beta <- e$data.beta
pheno <- e$data.pheno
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
bootstrap$failures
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
| EpiDISH比例和不为1 | 确认安装的是0.2.1且`sum_to_one = TRUE`；审计`raw_estimates`和`backend_constraint` |
| `houseman_cp`与`epidish_cp`完全相同 | 这是预期别名，不应作为两个算法计数 |
| OOR P值为NA | 检查`calibration_status`；提供兼容独立校准分布，否则只描述原始分数 |
| CBS bootstrap耗时很长 | 使用进度/ETA并保持`reuse_cbs_nu = TRUE`；先用20次测时 |
| 结果看似合理但没有真值 | 明确写为未验证估计，不能声称准确 |
