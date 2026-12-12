# 开滦 MASLD–CKD 分析源码

**v2.0.0 · 2026-12-12**　[模型查阅手册](MODEL_GUIDE.md)　[版本记录](CHANGELOG.md)

研究采用连续时间齐性多状态 Markov 模型。查阅手册按问题链接主模型、敏感性分析、删失处理、预测实现和 msm 1.9 源码。03 研究糖代谢状态及结局之间的转移，04 研究肝状态动态变化，04B 研究每次体检的二分类肝状态。

## 开滦

[设置](Kailuan/KAILUAN_SETTINGS.R) · [数据导入](Kailuan/code/kailuan_import.R) · [02 基线](Kailuan/code/02_report.Rmd) · [03 转移](Kailuan/code/03_report.Rmd) · [04 动态](Kailuan/code/04_report.Rmd) · [04B 二分类](Kailuan/code/04B_report.Rmd) · [汇总导出](Kailuan/code/export_all_transitions.R)

超声 SLD 是主暴露，严格 MASLD 为敏感性分析。使用获授权的访视 CSV，在设置中指定 `DATA_FILE`。新工作目录为 `Kailuan/process_v2/`，报告位于与 `Kailuan/` 并列的 `result_v2/`。完整导出见相应情景下的 `tables/full_transition_results.csv`。原始停止码和警告见 `tables/` 下的拟合记录，模型返回并不保证已达到极大似然。

在仓库根目录运行以下命令可检查依赖、解析报告并运行模拟数据测试。测试独立于正式模型。

```sh
Rscript --vanilla Kailuan/code/run_analysis.R --check
Rscript --vanilla Kailuan/tests/test_landmark.R
Rscript --vanilla Kailuan/tests/test_bootstrap_optimizer.R
```

Windows 现场使用 R 4.5.3、msm 1.9 和 Pandoc。请在独立目录使用当前整套源码，按 [安装文件清单](Kailuan/runtime/manifest.csv) 和 [离线包清单](Kailuan/offline_packages/manifest.csv) 配齐缺少的文件，再运行 `VERIFY_FIRST.cmd` 和 `START_ANALYSIS.cmd`。也可运行 `START_ANALYSIS.cmd --rehearse` 做隔离小样本演练。已安装[所需包](Kailuan/offline_packages/direct_packages.txt)和 Pandoc 的其他平台可用 `Rscript --vanilla Kailuan/code/run_analysis.R`。

本库仅包含程序、说明和依赖清单。原始数据、模型缓存、报告、安装器和离线包不随源码发布。
