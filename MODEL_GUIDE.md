# 开滦模型查阅手册 · v2.0.0

点击表内标签可打开对应行。离线检索用方括号，如 `[MAIN04]`。报告脚本负责选人、选模型和组织输出，`model_core.R` 中的 `msm::msm()` 给出实际拟合参数。底层链接固定在 CRAN 镜像的 [msm 1.9](https://github.com/cran/msm/tree/1.9)。

| 老师问什么 | 开滦 |
|---|---|
| 状态、允许的转移与吸收态 | [Q](Kailuan/code/functions.R#L485) |
| 03 入组、时间原点和结局优先级 | [TIME03](Kailuan/code/functions.R#L821) |
| 肾状态未知的兼容集 | [CENSOR](Kailuan/code/functions.R#L679) |
| 04 入组与暴露更新 | [TIME04](Kailuan/code/functions.R#L2229) · [DYNAMIC](Kailuan/code/functions.R#L2239) |
| 04B 入组与暴露更新 | [TIME04B](Kailuan/code/functions.R#L2346) · [BINARY](Kailuan/code/functions.R#L2355) |
| 03 主分析及实际 msm 调用 | [MAIN03](Kailuan/code/03_report.Rmd#L419) · [M03](Kailuan/code/model_core.R#L311) |
| 04 主分析及实际 msm 调用 | [MAIN04](Kailuan/code/04_report.Rmd#L525) · [M04](Kailuan/code/model_core.R#L409) |
| 04B 主分析及实际 msm 调用 | [MAIN04B](Kailuan/code/04B_report.Rmd#L590) · [M04](Kailuan/code/model_core.R#L409) |
| 各报告的敏感性模型 | [SENS03](Kailuan/code/03_report.Rmd#L858) · [SENS04](Kailuan/code/04_report.Rmd#L626) · [SENS04B](Kailuan/code/04B_report.Rmd#L687) |
| 调整与亚组 | [ADJUST](Kailuan/code/functions.R#L1193) · [SUBGROUP](Kailuan/code/functions.R#L2046) |
| 标准化预测与个体重抽样 | [PREDICT](Kailuan/code/functions.R#L1274) · [BOOT](Kailuan/code/functions.R#L2379) |
| 拟合记录、优化器、缺失协方差 | [STATUS](Kailuan/code/model_core.R#L1) · [OPT](Kailuan/code/model_core.R#L18) · [INFERENCE](Kailuan/code/model_core.R#L633) |
| 登记死亡及在访限制 | [在访窗口](Kailuan/code/functions.R#L454) · [DEATH](Kailuan/code/functions.R#L462) |
| S1 能否直接进 S3 | [执行](Kailuan/code/q13_stage.R#L22) · [Q13](Kailuan/code/model_core.R#L585) |
| 预测用谁、何时更新暴露 | [目标人群](Kailuan/code/functions.R#L1398) · [情景](Kailuan/code/functions.R#L1411) |

## 死亡如何与 CKD 竞争

开滦用连续时间多状态 Markov 模型一起估计两类结局。S1 正常血糖、S2 IFG、S3 T2DM 均可进入 S4 CKD 或 S5 死亡。S1 与 S2 可双向转移，S2 可进入 S3。S1→S3 由 q13 设置决定。S3 无血糖回退路径。

S4 与 S5 没有出边。先观察到 CKD 就结束该人的分析，不估计 4→5。先死亡就无法再进入 CKD。给定起点和协变量路径，时点 t 位于 S4 的概率就是模型下截至 t 先发生 CKD 的累计概率，已计入死亡竞争。表中某条路径的 HR 比较瞬时转移强度，不能当成累计风险比或 Fine–Gray 亚分布 HR。一次体检同时首次记录 T2DM 与 CKD 时记 S4，不能由这次记录确定两者的先后。

## CKD 的区间与精确日期

| 记录 | state | obstype | 对似然的贡献 |
|---|---|---|---|
| 体检已知状态 | 1 至 4 | 1 | 观察时点的状态概率，允许中间经过未观察到的状态 |
| 血糖已知，肾状态未知 | 91、92、93 | 1 | 分别兼容 {1,4}、{2,4}、{3,4}，对兼容路径求和 |
| 登记死亡 | 5 | 3 | 已知死亡时刻，死亡前一瞬的状态未知，对可能的来源求和 |

假设 2020 年明确无 CKD，2021 年肾指标缺失，2022 年首次符合终点。转移时刻落在 **(2020 年检查日，2022 年检查日]**。中间一次血糖可提供信息，不能把肾状态认定为阴性。这个区间对应研究定义的结局，无法确定生物学起病日。主定义为一次 eGFR <60 或尿蛋白 ≥2+。确认型分析要求相邻可判定的两次异常相隔至少 90 天，满足后回记第一次异常，并按该定义重建人群。

`obstype=2` 表示确知转移时刻，且已知此前一直停留的状态，本项目未使用。开滦死亡须晚于末次有效检查，距该检查不超过 2×365.25 天，且不晚于 2023-12-31。超窗时随访截至末次有效检查。若区间起点状态为 i 且区间内协变量恒定，体检贡献为 Pᵢⱼ(Δ)，死亡贡献为 Σⱼ₌₁³ Pᵢⱼ(Δ) qⱼ₅，其中 P(Δ)=exp(QΔ)。死亡日期提供精确时间信息，不能换成这段时间内的死亡累计概率。

## 时间、暴露与预测

- **03** 以首个合格基线为原点，要求成年、无基线 CKD、血糖及肝状态可判定，且有后续有效观察，开滦还允许符合窗口的死亡。时间为日期差除以 365.25，单位为年。03 估计无临床协变量的 Q。
- **04** 用前后两次肝状态构成持续无、新发、缓解、持续有四组，从首次符合条件的风险区间开始。**04B** 用风险区间起点当次的有无肝病，后续可随访视更新。两者保留 03 的时间坐标，实际入组时点可以不同。入组前的间隔不贡献这两个模型的风险时间。
- **齐性** 指固定协变量后，基础强度不随入组后的年数改变。每条允许路径的强度为 qᵢⱼ₀ exp(βᵢⱼᵀx)。04 与 04B 的暴露、年龄和男性指示变量逐转移估计。年龄按拟合时的尺度换算，年龄 HR 对应 1 SD。扩展调整加入 SBP，或加入 BMI、SBP、TG 和 HDL-C，额外变量的效应跨转移共享。
- **50 岁如何预测**。从当前 S1、S2 或 S3 出发，给定性别、年龄及暴露情景。年龄按 50+t 更新，主预测每年更新，季度网格作敏感性。动态情景中新发在复评后转为持续有，缓解转为持续无，默认 1 年复评，另用观察到的首个间隔。各时段转移矩阵按时间顺序相乘。报告以每人首个合格风险区间组成共同目标人群，分别设定起始状态再取平均。报告值用于人群标准化比较，未验证为个人风险计算器。50 岁同时是年龄亚组界值，与时间尺度无关。
- **敏感性**。按表中 SENS 标签查看每项实际入模参数。包括确认型 CKD、排除进入内容二后一年内首次观察 CKD、暴露滞后一次、固定基线年龄和扩展调整。开滦另有 5.6 及严格 MASLD。各项可能改变纳入人群。

## 开滦非默认设置

1. [配置](Kailuan/KAILUAN_SETTINGS.R)默认在 03 比较 q13=0 和自由估计。自由模型 AIC 至少低 2 且 q13 >10⁻⁶/年时开放该路径，供后续报告共用。自由模型运行报错时沿用零模型，零模型出错时停止比较。结果见 `process_v2/q13/q13_check.csv`。这是路径结构选择，需结合两个模型的原始警告解读。q13 为零时，仍可通过 S2 到达 S3。
2. `Q13_OVERRIDE` 可以显式指定结构。默认 `IFG56_EXPLORATORY` 为空。主结构开放 q13 时可手动追加 `ifg56_q13_shared`（q13 保留，肝状态对该路径的系数固定为零）或 `ifg56_q13_zero`（整条路径固定为零）。前一种情形的相应 HR=1 来自约束。两者均不替换常规 5.6 结果。
3. [EM 初值](Kailuan/code/em_initial.R)只作初始化。开滦设 `center=FALSE`、`stepmax=1`、`iterlim=10000`、`gradtol=steptol=1e-8`。优化器封装调用 msm 的 nlm 实现，约每 300 秒有改善时保存参数，意外中断后可从已保存参数继续。已返回的模型不会因停止码再启动一次优化。
4. [进程内梯度配置](Kailuan/code/score_adapter.R)只影响分析 R 进程，未修改安装包。开滦默认在支持的五状态模型上使用 [FRECHET](Kailuan/code/fast_score.R#L3)，为同一区间的多条路径共享矩阵运算。不支持的结构回到原生梯度。`USE_NUMERICAL_GRADIENT` 默认关闭，只控制拟合时的求导方式。似然由 msm 计算。
5. `optimizer_code`、`msm_found_se`、`msm_warnings` 记录原始返回情况。`completed` 表示执行完成。无可用协方差时保留可提取的点估计，依赖该协方差的区间和检验记缺失。Bootstrap 按人整段重抽、重新拟合，报告实际可用次数。两个可用统计量仅满足本程序计算区间的最低要求，不能说明区间精度充分。

## msm 1.9 源码对照

| 要核对的实现 | 对应代码 |
|---|---|
| 观察类型、死亡及状态集合 | [obstype](https://github.com/cran/msm/blob/1.9/R/msm.R#L181-L210) · [精确死亡](https://github.com/cran/msm/blob/1.9/R/msm.R#L469-L486) · [censor.states](https://github.com/cran/msm/blob/1.9/R/msm.R#L524-L534) |
| 时间更新及约束 | [协变量](https://github.com/cran/msm/blob/1.9/R/msm.R#L1688-L1732) · [参数约束](https://github.com/cran/msm/blob/1.9/R/msm.R#L1896-L1978) |
| 似然、梯度及兼容路径 | [R 调用 C](https://github.com/cran/msm/blob/1.9/R/msm.R#L2301-L2397) · [状态集合递推](https://github.com/cran/msm/blob/1.9/src/lik.c#L773-L830) · [体检与死亡分支](https://github.com/cran/msm/blob/1.9/src/lik.c#L844-L865) |
| 矩阵指数及死亡密度 | [P 与 pdeath](https://github.com/cran/msm/blob/1.9/src/pijt.c#L422-L463) · [矩阵导数](https://github.com/cran/msm/blob/1.9/src/pijt.c#L503-L577) |
| 停止码及推断 | [nlm 警告](https://github.com/cran/msm/blob/1.9/R/optim.R#L122-L145) · [Hessian、协方差和 foundse](https://github.com/cran/msm/blob/1.9/R/msm.R#L1111-L1138) |
| 如何得到结果 | [Q](https://github.com/cran/msm/blob/1.9/R/outputs.R#L93-L181) · [P](https://github.com/cran/msm/blob/1.9/R/outputs.R#L970-L1046) · [HR](https://github.com/cran/msm/blob/1.9/R/outputs.R#L1807-L1846) |
