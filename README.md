# 开滦 MASLD–CKD 多状态模型分析代码

本仓库收录开滦队列 MASLD 与 CKD 研究的 R 分析源码（2026-12-10）。主分析以超声检出的 SLD 为暴露，严格 MASLD 定义用于敏感性分析。连续时间多状态 Markov 模型用于估计糖代谢状态、肾脏结局及死亡之间的转移。

## 分析入口

| 文件 | 内容 |
| --- | --- |
| [Kailuan/code/kailuan_import.R](Kailuan/code/kailuan_import.R) | 读取访视数据并构建分析字段 |
| [Kailuan/code/02_report.Rmd](Kailuan/code/02_report.Rmd) | 基线特征和纳排流程 |
| [Kailuan/code/03_report.Rmd](Kailuan/code/03_report.Rmd) | 研究内容一的多状态模型、时间结构比较及敏感性分析 |
| [Kailuan/code/04_report.Rmd](Kailuan/code/04_report.Rmd) | 研究内容二的动态 SLD 暴露模型 |
| [Kailuan/code/04B_report.Rmd](Kailuan/code/04B_report.Rmd) | 研究内容二的单次 SLD 二分类暴露模型 |
| [Kailuan/code/export_all_transitions.R](Kailuan/code/export_all_transitions.R) | 汇总已通过数值验收的转移结果 |

## 运行环境

项目使用 `msm` 1.9。主要 R 包见 [依赖清单](Kailuan/offline_packages/direct_packages.txt)，生成 HTML 报告还需要 Pandoc。Windows 启动脚本使用 R 4.5.3，所需离线安装文件见 [R 与 Pandoc 清单](Kailuan/runtime/manifest.csv) 和 [Windows R 包清单](Kailuan/offline_packages/manifest.csv)。

完整分析需要经授权的开滦访视数据。在 [KAILUAN_SETTINGS.R](Kailuan/KAILUAN_SETTINGS.R) 中将 `DATA_FILE` 改为获准使用的分析 CSV 的绝对路径。准备好离线依赖后，可用 `Kailuan/START_ANALYSIS.cmd` 启动 Windows 分析。在 macOS 或 Linux 上，依赖安装后可用 `Rscript --vanilla Kailuan/code/run_analysis.R --check` 检查代码和配置。

## msm 1.9

- [CRAN 下载和文档](https://cran.r-project.org/package=msm)
- [作者的 GitHub 仓库](https://github.com/chjackson/msm)
- [1.9 版更新说明](https://github.com/chjackson/msm/blob/master/NEWS.md#version-19-2026-10-27)
- [作者的多状态模型入门教程](https://chjackson.github.io/msm/msmcourse/)
