# 第二波疫情控制动力学项目

[English README](README.md)

本仓库是一个研究分场所 closure 与分年龄 screening 如何改变疫情动力学，包括
完全重开后的累计负担和可选后续 closure buffer 的可复现科研项目。当前实现将
年龄结构接触数据、非马尔可夫 SIR 动力学、多阶段终态预测和 closure/screening 约束优化
组合在同一工作流中，并用一个独立的单组 SIR 基准实验隔离展示撤销防控后的反弹机制。

## 当前状态

项目目前包含：

- 年龄接触、年龄人口、感染致死率（IFR）以及 2019 年期望寿命/YLL 权重的可复现下载、预处理和验证流程；
- 位于 `src/` 中的疫情模型、终态预测、closure、screening、预接种和优化代码；
- 两个并列的公共模型：负责分场所 closure 的 `AgeRegionClosureModel` 和负责分年龄
  screening 的 `AgeRegionScreeningModel`；每个模型都显式组装接触、自身的控制
  mixin、预接种和疫情动力学；
- 用于可复用软件和重点科学契约的 pytest 测试；
- 位于 `exploration_pipeline/prototypes/` 的独立 closure 与 screening 探索及验证研究；
- 位于 `experiments/` 的七个美国网格正式实验族：
  `second_wave_dynamics/` 中的 303-cell free-second/matched-first 研究，以及
  `free_screening_dynamics/` 中并列的 303-cell free-screening 研究、
  `first_opt_dynamics/` 与 `second_opt_dynamics/` 中的两项 30,603-coordinate
  closure 研究，以及 `first_opt_screening_dynamics/` 与
  `second_opt_screening_dynamics/` 中对应的两项 fixed-total screening 研究，
  以及 `free_npi_on_screening_continuations/` 中每档 303-cell、基于 free 研究
  matched-total NPI-on 策略的疫苗与过渡期 screening 续接实验；
- 一个 `single_group_rebound_dynamics/` 单组机制实验，覆盖 101 个 R0 与 101 个直接
  R0 降幅，网格与指定撤控情景分别运行并生成独立产物；
- 一个无优化的美国八年龄组 `age_contact_scale_rebound/` 反弹实验：用统一
  标量缩放整张接触矩阵形成 101×101 网格，并单独比较 `R0=2` 下有限日期解除 NPI
  与无 NPI 的时间轨迹；另在 BSCC 上以时间演化独立验证两阶段终态，产物归属
  `dynamics_v1/`；
- 一个针对美国年龄结构的 screening 案例实验，取 `R0=3`、人口加权 screening
  总量 25%，用终态预测与时间演化互相核对，并比较 fixed-total first-opt、
  best-found second-opt 和其他可行策略的时间轨迹；
- 一个本地 `screening_boundary_grid/` 实验，使用 `v6` 参数与 `R0=3`，在 24 个
  screening 边界切面上分别保存 101×101 个点的 NPI-on 和 NPI-off 终态，不进行优化；
- 一个本地[两年龄组 v6 筛查耦合实验](docs/ReproducibleWorkflow.md#two-age-group-screening-coupling)，
  可取 `R0=3` 或 `R0=4`，分别对 0–39 岁与 40 岁及以上、0–29 岁与 30 岁及以上两种分组，
  在五档或六档可选的组间接触强度下遍历两个筛查率的完整网格，并预览累计感染和死亡结果。
  预览命令可用 `--tight-vertical` 收紧上下留白。
  使用 `--combined` 可在同一张图中按耦合系数对齐两种结果。
  [正式五档耦合对照图](figures/plots/two_group_screening_coupling_age30_r0_4/cumulative_infections_and_deaths.png)
  使用 30 岁分界、`R0=4` 和耦合系数 `1 0.5 0.2 0.1 0`。
  该组合的合并绘图命令默认写入正式目录。
- 一个本地 `screening_penalty_case_study/` 实验，使用 `v6` 与 `R0=3`，在五档
  NPI-off 损失上限下比较 screening 总量、公平性、老年优先以及同类第一终态目标
  最小策略与无惩罚基准，
  并保存按自然 removal 计算的死亡/YLL 时间轨迹；
- 一个仅计算终态的 `screening_penalty_r0_sweep/` 实验，使用 `v6`，在
  `R0=1.0, 1.1, ..., 11.0` 共 101 个点重复三类健康目标、四类惩罚和五档损失
  上限；它具有受保护的 BSCC SLURM DAG，不计算时间轨迹；
- 只读正式分析入口，分别绘制 fixed-total continuation heatmap、free closure/free
  screening 随 R0 变化的终态对比、v6 累计感染惩罚项比较、终态惩罚 R0 sweep
  诊断，以及单组与八年龄组 contact-scale 终态/反弹图；
- 位于 `references/`、带来源校验信息的核心文献库，每篇论文都有一份面向本项目的详细总结。

八个年龄结构美国优化实验族都由声明式 JSON 配置；刻意保持简单的单组实验把小型固定
契约直接写在 `model.py` 中；另一个八年龄组 contact-scale 基准实验使用已验证的美国
接触数据而不进行优化。两个 screening 案例实验和边界网格实验则是独立入口。
边界网格、惩罚项案例与终态 R0 sweep 都复用现有 `v6` 科学配置。所有正式实验都把结果与 provenance 写入根级
`outputs/` 和 `logs/`。四项 fixed-total 研究和终态惩罚 R0 sweep 都有明确的
BSCC SLURM 依赖链，free NPI-on 续接实验与八年龄组时间演化网格也有独立的 BSCC 依赖链；
`second_wave_dynamics/v1` 与三档 `free_screening_dynamics/{v5,v6,v7}` 则是独立的
本地入口。各 fixed/free screening 网格实验族都有 `v5`、`v6`、`v7`，分别代表单位
强度下有效传播力降低 90%、80%、70%；终态惩罚 sweep 固定使用 `v6`。正式分析是读取
已保存结果的单向下游阶段；大型网格图需先核验
receipt，小型案例绘图则检查输入表内容。所有正式实验都没有实验专用
Snakemake 规则，根目录 `Snakefile` 仍只负责
数据流程。退役材料可以
保存在本地、由 Git 忽略的 `archive/` 中，但活动代码、
当前文档和新的 clone 都不依赖它。历史进展报告及其保留图片或分析产物是冻结
记录。项目不存在独立的 smoke-test 工作流层。

## 科学范围

两个公共非马尔可夫模型使用相同的地区四场所接触、人口、传播尺度 `k`、生存率和
预接种契约。`AgeRegionClosureModel` 按

\[
M(c)=\sum_s(1-c_s)M^{(s)}
\]

组合 home、school、work 和 other 年龄接触矩阵。Closure 研究保持 home 开放，只
优化 `[0, 1]` 内的 school、work 和 other。Closure 总量是人口加权、归一化的
非 home 接触削减量，不是三个控制值的简单相加。固定总量 cell 精确满足该资源
等式；free 搜索完整物理盒约束。第一个 closure 阶段保留有效的实时
感染年龄历史；所有从终态之后开始的阶段均使用 zero memory。

独立的 `second_wave_dynamics/v1` 研究选择美国 M49 代码 840，使用 Prem reciprocal 接触矩阵、WPP 2019
数据集中的 2015 年人口、Levin IFR 和 WHO 2019 期望寿命/YLL 权重。实验对
`R0 = 1.0, 1.1, ..., 11.0` 共 101 个值以及累计感染、死亡、YLL 三个目标，先在
free closure 下最小化完全重开后的第二终态绝对累计负担，再在 second-opt 选定的
同一加权 closure 总量下最小化第一终态负担，并交叉计算两种策略在两个终态的结果。
如果 matched-total first-opt 策略的第二目标优于初始 free 结果且超过该目标的容差，
则保持已选 closure 总量不变，在同一资源平面上用多起点 SLSQP 精修 second-opt，
之后再执行最终 QC。

并列的本地 free-screening 实验族使用相同的美国输入、R0 网格和三个目标。活动的
`v5`、`v6`、`v7` 各含 303 个 cell，在第一阶段施加四维 screening，在第二阶段开始前完全撤销 screening，
并最小化绝对累计 second-final；随后在 second-opt 选定的人口加权 screening 总量下
最小化 first-final，并记录两种策略在两个终态的结果。声明的单位强度未检出生存
曲线为 `q(tau) = exp[-(tau / scale)^3]`，其中 `tau` 以天为单位。Shape 固定为 3，
`v5`、`v6`、`v7` 的 scale 分别为 `2.6153859309891234`、`3.477820939284191`、
`4.198179362913628` 天，对应模型离散有效传播力降低 90%、80%、70%。Summary 保存
三个结局的归一化量与美国绝对总量，长表保存八年龄组分布。此前的正式 screening
配置、结果、日志和图片均已归档，不再是活动输入或可复现 selector；活动版本不复用
任何归档 cell。

BSCC 的 v6 易感分布实验在整数 $R_0=2,\ldots,11$ 下使用同一批固定种子抽出的
1,000 个初始超临界年龄分布，分别按累计感染和死亡目标运行 free second-opt。
累计感染计入初始移出人口，死亡按各年龄组的 IFR 加权计入相应初始负担。
通过验收的 20,000 个策略用于绘制最终负担的小提琴图预览。
参见 [v6 易感分布实验](docs/ReproducibleWorkflow.md#v6-susceptible-ensemble)。
独立的临界阈值复核检查原始结果中重启差距最大的 127 项，并比较复核前后的最终负担分布。
后续复核降低了重启差距的入选阈值，用同一标准检查新增的 28 项，并合并通过验收的更新。
补充材料的小提琴图展示合并复核后的最终分布，位于 `figures/plots/screening_v6_susceptible_ensemble/`。

独立的 [v6 易感下界实验](docs/ReproducibleWorkflow.md#v6-susceptible-lower-bound-ensemble)
按目标和整数 $R_0$，用已绘制的 v6 second-opt 策略撤控后终态的年龄别易感比例作为下界。
每组抽取 1,000 个初始超临界分布，在 `figures/tmp/` 下生成双面板最终负担预览图。
[下界实验复核](docs/ReproducibleWorkflow.md#v6-susceptible-lower-bound-review)
针对原始重启差距超过阈值的 317 项，用严格重算核验最终负担是否降低。
验收后的最终分布纳入了全部 317 项改进，并在
`figures/plots/screening_v6_susceptible_ensemble/` 中单独绘制为补充材料图。

独立的 `second_opt_dynamics/v1` 将同样的 101 个 R0、三个目标与
`0.00, 0.01, ..., 1.00` 共 101 个精确加权 closure 总量交叉，形成 30,603 个坐标。
每个坐标在该精确总量下用最多 32 个确定性可行 SLSQP 起点最小化完全重开后的
累计 second-final，记录 school/work/other second-opt 分配、全部目标在 first-final
与累计 second-final 的总量，以及两个阶段的八年龄组分布。Second-final 是包含第一
阶段负担的绝对累计量，而不是重开阶段增量。Restart 未一致时明确保留 warning 与
严格验证的 best-found 可行策略，不把它称为已认证的全局最优；若所有本地 run 都
报告未收敛但保留严格可行起点，也采用同样的 warning 口径。

另一项 `first_opt_dynamics/v2` 研究将同样的 101 个 R0 值和三个目标与
`0.00, 0.01, ..., 1.00` 共 101 个加权 closure 总量交叉，形成 30,603 个坐标。
每个坐标先在精确总量约束下最小化 first-final，并记录 first-final 与不施加后续
干预的开放 second-final。从该 fixed 终态出发，再分别搜索：（1）efficacy 为 `0.9`、
满足 `Rt <= 0.999999` 的最小人口加权 susceptible-targeted coverage equivalent，
记录年龄分配和开放 second-final；（2）撤销后 third-final 绝对累计负担最低的
best-found 临时 buffer closure。在 third-final 主目标距该 best-found 值不超过
1 个相应自然绝对单位的候选中，二级搜索选择加权 buffer 总量最小者。最终
selection agreement 要求主搜索和谷底内最小总量二级搜索都一致；任一未一致时保留
warning 与 best-found 策略，不能无条件称为全局最优。后续终态均包含此前累计感染。

Fixed first-opt 最多使用 32 个确定性可行起点，覆盖均匀点、平面与立方体交集的全部
顶点、相邻多边形边中点，以及这些基础点的非重复邻近起点；restart agreement 仍是
硬错误门。Buffer 最小总量二级搜索单独限制为 16 个起点，vaccination 继续使用独立
的 12 起点配置。

两项活动的 fixed-total screening 实验族在相同的四个 `[0, 1]` 策略强度与三档
校准 Weibull 曲线下，覆盖完整的 101 个 R0 × 101 个 screening 总量 × 三目标网格，
每档各 30,603 个坐标。
`second_opt_screening_dynamics/{v5,v6,v7}` 在每个精确人口加权总量下最小化累计
second-final；`first_opt_screening_dynamics/{v5,v6,v7}` 先求精确总量 first-opt，再计算
minimum vaccination 与临时 buffer screening，以及撤销 buffer 后的累计 third-final。
它们分别使用与 closure 对应研究相同结构的四节点和六节点 BSCC DAG；只有通过聚合
验证的结果子树才同步到相同本地路径。
如果 90% 疫苗有效率在所有年龄组都达到 susceptible-targeted coverage 上界后仍不能
满足 `Rt <= 0.999999`，continuation 会保留该上界及其 second-final，作为经过严格
重放的不可行性证书。此类单元是明确的 QC warning，既不是 minimum-vaccination
估计，也不是缺失结果。
以前的 fixed-total screening 版本已归档；`v5`–`v7` 使用彼此独立的新结果树，不会
复用归档 shard。

另设 `free_npi_on_screening_continuations/{v5,v6,v7}`，从已验证的 free-screening
研究逐 cell 读取 matched-total NPI-on first-opt 策略及其八年龄组第一终态，计算
防止反弹所需的最小疫苗覆盖量与年龄分配，并计算备选过渡期 screening 的分配、总量
和撤销后的累计第三终态。仅当已验证 fixed-total 续接 cell 的 screening 总量、
四组强度和八组第一终态均在声明容差内相符时才复用，其他 cell 重新求解。
新结果、验证 receipt 与新图均使用独立路径，不修改上述 free/fixed-total 结果
和原 v6 NPI-off 图。

接触矩阵、人口结构和 WHO 寿命表使用美国数据。Levin 等的年龄 IFR 元回归是声明的
跨人群风险曲线，并非美国专属 IFR 拟合；死亡和 YLL 仍按选定的美国年龄人口与
期望寿命进行汇总。

每个具体模型都组装四个窄职责 mixin。Closure 模型使用年龄—地区输入、closure
控制、预接种和疫情动力学；`AgeRegionScreeningModel` 只把 closure mixin 替换为
screening。两者的控制接口刻意互斥：closure 模型不公开 screening setter，screening
模型也不公开 closure setter。预接种沿用 susceptible-targeted coverage equivalent 口径：逐年龄组满足
`S_after = S_before - efficacy * coverage_equivalent`，且
`0 <= coverage_equivalent <= min(1, S_before / efficacy)`。它单独记录获得保护的人群，
并向终态预测提供仍参与疫情动力学的人口总量；改变模型状态的预接种操作明确只
允许执行一次。具体模型负责初始化顺序和唯一的跨能力协调，不使用通用配置
字典总线或字符串模型访问器。

Screening 是 `AgeRegionScreeningModel` 的控制能力。疫情状态、接触和预接种分配固定
使用按 `0-9`、`10-19`、……、`60-69`、`70+` 排列的八个模型年龄组，而 screening
是对应 `0-19`、`20-39`、`40-59`、`60+` 的四维独立策略。固定的策略组到模型年龄组
映射为 `[0, 0, 1, 1, 2, 2, 3, 3]`；每个
screening 强度都必须位于 `[0, 1]`，预接种仍是八维年龄分配。若 `q_i(tau)` 表示展开
后模型年龄组 `i` 的感染者在单位 screening 下，到感染年龄 `tau` 时仍未被发现或未被
有效隔离的概率，则策略组强度产生生存因子 `q_i(tau) ** nu_{b(i)}`。构造模型
时必须提供 `srv_screening_unit`；它可以是一条共享曲线，也可以是四条策略组曲线，
后者按同一映射展开至八个模型年龄组。该因子乘到基线移除生存率和传染性核上，
因此 screening 改变有效传染性，但不改变接触矩阵或传播矩阵。`screening_rates` 可选，
默认是四个零。`screening_total` 是四个强度展开到八组后按八组人口权重计算的均值，
不是四个策略变量的简单平均。实时模型只能在第一个模拟步之前设置或清除 screening；
从终态开始的独立阶段使用无状态方法 `effective_infectiousness_for_screening`，并显式
采用 zero infection-age memory。

开放基线不是第三套模型：closure 模型以 zero closure 表示开放状态，screening 模型
以 zero screening 表示开放状态；在其余共享输入一致时，两者代表同一套无控制
动力学。`src.prevaccination` 还公开六个直接的计算和问题构造函数，供可复用的
预接种研究使用。年龄定向 distancing 和退役通用模型不属于公共 import 表面；当前
活动的 screening 正式工作流复用通用数值求解器和四控制 fixed-total 起点
生成器，不恢复已经退役的通用策略框架。

感染时间与移除时间两个内部时钟都使用 shape `2.826`、scale `5.665` 天的 Weibull 生存曲线，时间步长为 0.01 天，网格截至第 30 天。在模型的 append-zero 约定下，两条相同曲线产生相同的离散 Weibull generation-time 分布。Generation-time 拟合来自 [Ferretti 等，*Science* 368, eabb6936（2020）](https://doi.org/10.1126/science.abb6936)；将该分布同时赋给两个内部时钟是本项目配置的模型构造。

无状态终态层支持由终态分隔的 closure 与重新开放阶段。其公共 API 只保留显式
状态/阶段对象、单阶段和多阶段预测、模型转换、终态转换及诊断。正常科学路径
使用 NumPy；为了兼容，延迟加载的 Torch 可微分支仍然保留。

## 活动数据产品

| 数据产品 | 来源 | 活动输出 |
|---|---|---|
| 年龄接触与人口 | Prem 等（2017）分场所接触矩阵和 WPP 2019 中参考年份为 2015 的分年龄人口 | `data_assets/processed/age_region_mixing_inputs/` |
| 感染致死率 | Levin 等（2020）全文 XML 与其年龄元回归 | `data_assets/processed/infection_fatality_rate/` |
| 期望寿命与 YLL | WHO 2019、台湾内政部、香港政府统计处、WPP 人口及处理后的 IFR | `data_assets/processed/life_expectancy/` |

活动的年龄—地区数据目录包含 150 个完成对齐的地区。唯一活动契约是
v3/schema 3.0：八个年龄组、四类接触场所，以及 published-derived 和
population-reciprocal 两种接触矩阵版本。Loader 不再接受旧 schema-v2 目录，
数据工作流也不再生成独立 smoke 产品。raw 和 processed 数据均为生成产物，
由 Git 忽略，不应手工修改。

在线下载被有意排除在默认 Snakemake DAG 之外。下载程序发布带哈希和 provenance 的固定原始快照；预处理只消费这些快照，不会静默覆盖已有数据。

## 文献基础

[`references/README.md`](references/README.md) 汇总了 14 篇与本项目直接相关的
核心论文，覆盖流感多层干预、1918 年干预启停与再次流行、年龄/场所接触结构、
干预定向、季节性以及策略优化。该证据库有意宽于当前 closure/screening 探索和
可复用预接种能力。每篇
论文各占一个 `年份 - 作者 - 标题` 文件夹，其中包含与文件夹同名的正文 PDF、
按出版方原名保存的可获取补充材料、`source_metadata.json` 和详细中文
`summary.md`。

当前研究方向使用这些证据解释分场所 closure、接触重分配、干预解除、第二波负担以及跨目标和模型不确定性的敏感性。该集合是面向本项目的精选文献库，不宣称是系统综述。

## 项目结构

下图只展示 Git 可见的项目骨架。被 `.gitignore` 整体忽略的目录，包括本地环境与缓存、`archive/`、`data_assets/`、`manuscript/` 和生成的 `figures/tmp/`，均不列入其中。运行产物目录通过 `.gitkeep` 保留其职责边界，因此仍显示在结构中。`figures/plots/` 中的正式图纳入 Git。`figures/` 顶层的制图素材、新的进展报告和下载的文献保存在本地。文献索引、摘要和来源记录纳入 Git。`analysis_pipeline/outputs/` 中用于筛查过渡和顺序接种正式图的四组数据也纳入 Git。其余生成数据继续忽略，可单独打包到 Release。

所有目录及其用途的完整清单维护在
[`docs/RepositoryStructure.md`](docs/RepositoryStructure.md)。

```text
Containment-of-Second-Wave-Dynamics/
├── analysis_pipeline/
│   ├── scripts/               正式结果分析与确定性绘图代码
│   ├── script_tmp/            临时 screening 诊断绘图代码
│   ├── outputs/               必要时生成的衍生画图数据
│   └── logs/                  分析日志与绘图缓存
├── config/                    项目、正式实验与预处理配置
│   ├── experiments/           正式实验 JSON 配置
│   └── preprocessing/         年龄接触/人口、IFR、期望寿命/YLL 配置
├── data_pipeline/
│   ├── acquisition/           显式执行的外部数据下载入口
│   ├── preprocessing/         确定性数据构建程序
│   ├── validation/            独立数据产品验证器
│   └── logs/                  数据流程日志
├── docs/                      架构、复现、历史和文档维护规则
├── environment_setup/         固定的本地与服务器分析环境清单
├── experiments/
│   ├── age_contact_scale_rebound/ 八年龄组统一接触缩放反弹基准实验
│   ├── closure_equal_settings/  等权 closure 的 Slurm 依赖链和同步客户端
│   ├── closure_penalty/     接触量加权 closure 惩罚优化与完整场所网格
│   ├── sequential_closure_transition/   顺序接种与接触量加权过渡关闭
│   ├── first_opt_dynamics/    30,603-coordinate 分阶段 runner 与 SLURM launcher
│   ├── first_opt_screening_dynamics/ fixed-total screening continuation runner 与 SLURM launcher
│   ├── free_npi_on_screening_continuations/ free NPI-on 疫苗与过渡期 screening 续接
│   ├── free_screening_dynamics/ 独立 303-cell 本地 screening runner
│   ├── free_screening_susceptible_ensemble/ v6 易感分布实验、复核与 Slurm 启动脚本
│   ├── two_group_screening_coupling/ 两年龄组接触耦合模型与网格实验
│   ├── screening_profiles.py 多套筛查实验共用的参数定义
│   ├── second_opt_dynamics/   30,603-coordinate second-final runner 与 SLURM launcher
│   ├── second_opt_screening_dynamics/ fixed-total second-final screening runner 与 SLURM launcher
│   ├── second_wave_dynamics/  独立 303-cell 本地 runner 与 validator
│   ├── screening_boundary_grid/ v6 R0=3 的 24 个边界切面终态数据
│   ├── screening_case_study/  R0=3 固定总量 screening 预测与时间轨迹
│   ├── screening_penalty_case_study/ v6 R0=3 损失约束下的策略比较
│   ├── screening_penalty_r0_sweep/ v6 终态惩罚比较的 101 点 R0 sweep
│   └── single_group_rebound_dynamics/ 10,201 点 SIR 撤控基准实验
├── exploration_pipeline/
│   ├── prototypes/            探索和诊断研究程序
│   ├── logs/                  探索流程执行日志
│   └── outputs/               探索流程结果
├── figures/                   精选图片与冻结报告图片
│   └── plots/                 按研究主题分类的论文展示图
│       ├── framework_illustration/ screening 案例图及紧凑版 v6 对比图
│       ├── npi_off_closure_c/  自由 closure 累计感染图
│       ├── npi_off_closure_d/  自由 closure 死亡图
│       ├── npi_off_screening_v5_c/ v5 累计感染紧凑图
│       ├── npi_off_screening_v5_d/ v5 死亡紧凑图
│       ├── npi_off_screening_v6_c/ v6 自由筛查图和固定强度权衡图
│       ├── npi_off_screening_v6_d/ v6 死亡对比图和权衡图
│       ├── npi_off_screening_v7_c/ v7 累计感染紧凑图
│       ├── npi_off_screening_v7_d/ v7 死亡紧凑图
│       ├── penalty_v6_c/      v6 累计感染惩罚项图，含 R0=3 和 R0=9 的切片和容差总览
│       ├── penalty_v6_d/      对应的 v6 死亡目标惩罚项图
│       ├── resurgence_illustration/ 单组及八年龄组反弹图
│       ├── vaccination_and_transitional_npi_closure_c/ 固定总量 closure 累计感染热图
│       ├── vaccination_and_transitional_npi_closure_d/ 固定总量 closure 死亡热图
│       ├── vaccination_and_transitional_npi_screening_v5_c/ v5 累计感染热图
│       ├── vaccination_and_transitional_npi_screening_v6_c/ v6 累计感染图
│       ├── vaccination_and_transitional_npi_screening_v6_d/ v6 死亡热图
│       ├── vaccination_and_transitional_npi_screening_v6_y/ v6 YLL 热图
│       └── vaccination_and_transitional_npi_screening_v7_c/ v7 累计感染热图
├── logs/                      正式实验命令与调度日志
├── outputs/                   正式实验结果与 provenance
├── references/                文献索引、来源记录及详细总结
├── reports/                   进展报告目录
├── src/                       可复用科学实现
│   ├── age_region_closure/    closure 映射与阶段序列预测
│   ├── data_loaders/          科学数据契约加载器
│   ├── epidemiology/          无状态流行病学计算
│   ├── final_state/           多阶段终态预测
│   ├── models/                并列的年龄—地区 closure 与 screening 模型
│   ├── optimizers/            重复搜索及 closure/screening 可行起点
│   ├── prevaccination/         预接种状态变换与分配问题
│   └── support/               延迟加载的张量兼容辅助代码
├── tests/                     pytest 用例、日志、缓存和临时文件
├── workflow/                  Snakemake 规则与执行 profile
├── .gitignore                 本地及生成产物的忽略契约
├── AGENTS.md                  Codex 必须遵守的项目操作规则
├── README.md                  英文项目入口
├── README.zh-CN.md            中文项目入口
├── Snakefile                  活动的数据专用工作流入口
├── sync_to_server.ps1         受保护的 BSCC 单向代码部署入口
└── pytest.ini                 测试及测试产物配置
```

`archive/` 是本地、由 Git 忽略的恢复区，不是 import 来源或活动工作流层。

绘图脚本按需创建 `figures/tmp/`。已归档的绘图命令记录原输出路径，回放前先将对应
代码恢复到原路径。正式绘图和自动化校验仍使用当前入口。

本地 `archive/2026-12-18-unplotted-experiments/` 保存与 `figures/plots/` 依赖链无关的
独立实验，归档按原路径保存并记录校验和。正式图只要用到某个实验的部分结果，就保留
整个实验、上游生成代码及其全部结果。

正式实验分别使用与 `second_wave_dynamics/v1`、`free_screening_dynamics/{v5,v6,v7}`、
`free_npi_on_screening_continuations/{v5,v6,v7}`、
`first_opt_dynamics/v2`、`second_opt_dynamics/v1`、
`first_opt_screening_dynamics/{v5,v6,v7}`、
`second_opt_screening_dynamics/{v5,v6,v7}`、`screening_boundary_grid/v6_r0_3`、
`screening_penalty_case_study/v6_r0_3` 和 `screening_penalty_r0_sweep/v6`
对应的 `logs/` 与 `outputs/` 路径。旧
screening 树位于本地 Git 忽略的归档区，不与活动版本并列。仓库根目录不得建立通用 `scripts/` 或
`smoke_tests/`；活动探索产物仍保留在探索 pipeline 的自有目录中。

## 环境

分析环境由以下文件固定：

- `environment_setup/environment.yml`：本地工作区；
- `environment_setup/environment.server.yml`：兼容的服务器环境。

两者当前均使用 Python 3.13.14 和相同的分析依赖，包括 PyTorch 2.6.0 CPU wheel。CPU 版本是当前本地—服务器兼容环境的明确选择。Snakemake 与分析环境隔离；当前工作流环境使用 Snakemake 9.22.0。

在项目根目录重建本地分析环境：

```powershell
conda env create --prefix ./.conda-env --file environment_setup/environment.yml
```

服务器兼容环境使用相同的项目内 prefix，并把环境文件替换为 `environment.server.yml`。单独重建 Snakemake 环境：

```powershell
conda create --prefix ./.snakemake-env -c conda-forge -c bioconda snakemake=9.22.0
```

项目内 Conda prefix 与绝对路径相关。移动或重新克隆仓库后，应重建环境，不能假定复制过去的 prefix 仍然有效。

## 服务器代码同步

本地工作树是部署到授权 BSCC 项目根目录的代码真源。使用下面两个命令预览或执行受保护的单向部署：

```powershell
.\sync_to_server.ps1 -DryRun
.\sync_to_server.ps1
```

该入口复用现有 WSL `papp_cloud` 登录；只要本账号还有活动 SLURM 任务就拒绝改动代码；每个远端目标都先解析并验证；删除语义只用于明确列出的代码、输入、测试、文档和精选资源子树。服务器 Conda/Snakemake 环境、缓存、临时文件、日志和生成结果绝不会从 Windows 镜像覆盖。每次项目 `sbatch` 提交前都必须立即执行同一部署检查；周期性代码同步目前暂停，但一次性的提交前检查仍为强制步骤。

## 复现数据工作流

raw 数据不存在时，显式执行下载：

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_infection_fatality_rate
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_life_expectancy
.\.conda-env\python.exe data_pipeline\acquisition\download_references.py
```

验证文献库的命名、PDF 文件头、字节数与 SHA-256：

```powershell
.\.conda-env\python.exe data_pipeline\validation\validate_references.py
```

预览配置后的 DAG：

```powershell
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
```

构建并验证全部已配置的数据产品：

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local
```

只构建三条预处理链：

```powershell
.\.snakemake-env\Scripts\snakemake.exe --workflow-profile workflow/profiles/local preprocessing
```

默认 DAG 覆盖年龄—地区目录、IFR 曲线和期望寿命/YLL 权重。数据规则日志写入 `data_pipeline/logs/`。

## 测试

```powershell
.\.conda-env\python.exe -m pytest -q
```

pytest 日志、临时文件和缓存都写在 `tests/` 下。快速软件检查属于 pytest；
小规模科学运行应使用明确命名的 prototype 参数，或显式选择正式实验的
objective/R0，而不是另建 smoke-test 框架。

## 正式实验与探索

`exploration_pipeline/prototypes/` 保存活动的 closure 与 screening 探索及诊断研究，结果与
执行日志分别写入 `exploration_pipeline/outputs/` 和
`exploration_pipeline/logs/`。可复用逻辑应提升到 `src/`，正式编排与探索保持
分离。

当前保留的 prototype 清单见
[`exploration_pipeline/README.md`](exploration_pipeline/README.md)，包括中国
closure 切片、美国直接 closure 优化、固定预算感染/死亡比较、固定总量
landscape，以及校准后的 free-screening 有效性扫描。每个程序显式运行并管理
自己的探索产物；它们都不是正式实验。

Screening 扫描针对单位强度下有效传播力分别降低 `90%`、`80%`、`70%`、`60%`
和 `50%` 的五档曲线，各使用 20 个包含端点 `1` 与 `11` 的等间距 R0 值。Weibull
shape 为 `3` 时，对应校准 scale 约为 `2.615386`、`3.477821`、`4.198179`、
`4.894063` 和 `5.628904` 天。100 个“有效性档位/R0”任务的运行命令为：

```powershell
.\.conda-env\python.exe -B exploration_pipeline\prototypes\20260909_us_free_screening_effectiveness_sweep.py --workers 8
```

每个任务只构建一次上下文，并依次计算累计感染、死亡和 YLL 三个目标。最终 300 行
summary 对比 free second-opt 与相同人口加权 screening 总量下的 first-opt，并记录
两种方案的 first-final 与 second-final。Checkpoint、`summary.csv`、校准表、验证
receipt、metadata 和五张三面板预览 PNG 都保存在
`exploration_pipeline/outputs/free_screening_effectiveness_sweep/`，日志写入对应的
`exploration_pipeline/logs/` 子树。全部 100 个兼容 checkpoint 已存在后，可加
`--plot-only` 只做重新验证和绘图。这项探索只包含 screening，不改变正式输出或
根目录 `figures/`。

分别运行轻量单组网格与撤控情景，再验证这两项独立产物：

```powershell
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_grid
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.run_withdrawal_example
.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation
```

该实验完整计算 `R0 = 1.0, 1.1, ..., 11.0` 与直接 R0 降幅
`0.00, 0.01, ..., 1.00` 的 101×101 网格，把 first-final、撤控后的累计
second-final、第二阶段增量及每 10 万人值写入
`outputs/single_group_rebound_dynamics/final_state_grid.csv`，并生成独立的
schema 3.0 metadata 与 validation receipt。`R0=2`、降幅 40% 的独立情景每 0.5 天采样，
写入同一输出目录下的 `withdrawal_example.csv`，也有独立的 metadata 与 validation。
该 schema 4.0 CSV 使用 `time_days` 与 `phase_time_days`，是包含
`scenario=controlled_then_reopened` 与 `scenario=no_control` 的长表；两种情景使用
相同的 `R0=2` 和初始感染比例 `0.002`。模型仍是感染期服从指数分布的单组 SIR：
平均感染期为 `5.665 * Gamma(1 + 1/2.826) = 5.046195405173067` 天，仅与年龄结构
模型的 Weibull 移除分布匹配均值。每日移除率为 `gamma=1/mean`，无防控时的每日
传播率为 `beta=R0/mean`。干预情景在第 300 天精确撤控，从当时实际状态继续演化，
直到感染者比例达到 `1e-10`；无防控对照使用相同终止阈值。第 300 天的累计总量是
第一阶段终点，持续防控下的渐近终态仅作为参照。Metadata 记录以天为单位的事件
时刻、平均感染期、移除率和校准来源。只验证重新运行的示例时可使用
`.\.conda-env\python.exe -m experiments.single_group_rebound_dynamics.validation --artifact example`。
两项运行分别记录到
`logs/single_group_rebound_dynamics/grid.log` 和
`logs/single_group_rebound_dynamics/withdrawal_example.log`。再次运行会覆盖当前产物，
不再创建版本子目录。

另一个八年龄组统一接触缩放反弹实验在本地分别运行网格和时间序列，再验证：

```powershell
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage grid
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -m experiments.age_contact_scale_rebound.validation
```

它使用已验证的美国 reciprocal 年龄接触矩阵，以单个标量作用于全部矩阵元素：
`C_on = s C_base`，其中 `s=0.00, 0.01, ..., 1.00`；解除 NPI 后恢复
`C_off = C_base`。101 个 scale 与 `R0=1.0, 1.1, ..., 11.0` 的 101 个值交叉，
分别记录八组及人口加权的累计 NPI-on 与 NPI-off 终态，存入
`outputs/age_contact_scale_rebound/final_state_grid.csv`。网格的 NPI-off 终态是
NPI-on 渐近终态之后以无穷小重新输入为条件的分支，并非零感染状态自行反弹。
独立的 `R0=2, s=0.6` 情景在仍有感染时固定于第 210 天解除 NPI，
与相同初始条件的全程无 NPI 对照比较；时间单位为天，并保留年龄结构与 Weibull 移除分布。
每项 CSV 各有 metadata 和 validation receipt，日志归属
`logs/age_contact_scale_rebound/`。该实验不优化年龄分配，也不更改单组结果。
轨迹保留当时实际的感染年龄历史，解除时不重新播种，因此它的实际终点无需与网格中
“终态接终态、条件重新输入”的预测值完全相同。

仅替换示例结果及其 300 DPI、800×600 像素图像：

```powershell
.\.conda-env\python.exe -B -m experiments.age_contact_scale_rebound.run --stage example
.\.conda-env\python.exe -B -m experiments.age_contact_scale_rebound.validation --stage example
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_rebound --figure example --dpi 300
```

独立的 `dynamics_v1` 网格通过时间演化计算相同的 10,201 个坐标，不使用预测终态
初始化第二阶段或判断停止。每阶段要求连续两个互不重叠的 50 天窗口满足：
各年龄组感染比例不超过 `1e-8`、累计感染增量不超过 `1e-7`，且离散动力学的有效再生数
不超过 1；同时要求各年龄组后续剩余感染的保守上界不超过 `1e-7`，避免接近临界点的
长尾仅因近期增长缓慢就被判为终态。第二阶段从模拟得到的第一终态出发，各组以剩余易感比例的 `1e-8`
作为重新输入种子。结果和日志分别属于
`outputs/age_contact_scale_rebound/dynamics_v1/` 及对应的 `logs/` 路径，原预测产物保留。
受保护的服务器计算、验证、汇总依赖链和本地同步步骤见
[可复现工作流](docs/ReproducibleWorkflow.md)。只读绘图入口为
`.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_age_contact_scale_dynamics`，
两张 `_dynamics.png` 图片保持原网格图及切片图尺寸。

独立的 303-cell second-opt 正式实验默认使用 8 个本地 worker，运行命令为：

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.run
```

每个 objective/R0 cell 写入一个可恢复 JSON。完整运行在
`outputs/second_wave_dynamics/v1/` 生成 303 行 `summary.csv`、9,696 行
`age_distributions.csv`、`run_metadata.json` 和所有 cell JSON；执行日志位于
`logs/second_wave_dynamics/v1/run.log`。Summary 记录两套 closure 策略、共同的
加权总量以及两个终态总量；长表记录两个策略、两个阶段和八个年龄组的累计感染、
预期死亡与预期 YLL 分布。本实验不生成图片。

完整输出的独立验证命令为：

```powershell
.\.conda-env\python.exe -m experiments.second_wave_dynamics.validation
```

验证器检查 cell、汇总表、年龄分布、资源等式、跨策略比较、哈希和 provenance，
包括按照声明的美国输入严格复算两套已保存策略并逐项比较聚合表内容，然后写入
`validation.json`。搜索一致性按 1 个绝对感染、预期死亡或 YLL 判断，并转换到内部
人均尺度；仍有 QC 警告的完整运行或验证会明确标为 `complete_with_warnings` 或
`valid_with_warnings`。该研究仍保持独立，不会被下面两个 fixed-total 研究替代。

三档并列的 303-cell free-screening 正式实验在本地运行：

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.run --config config/experiments/free_screening_dynamics_v7.json
```

每个 cell 在 `[0, 1]^4` 中针对 second-final 优化 screening，第二阶段开始前撤销
screening，再在相同人口加权 screening 总量下计算 first-opt；单位强度未检出
生存曲线为 `q(tau) = exp[-(tau / scale)^3]`。`v5`、`v6`、`v7` 使用上述三组
shape-3 校准值。每档完整运行在相应的
`outputs/free_screening_dynamics/{v5,v6,v7}/` 写出 303 行 `summary.csv`、9,696 行
`age_distributions.csv`、可恢复 cell JSON 和 `run_metadata.json`；日志位于
对应的 `logs/free_screening_dynamics/{v5,v6,v7}/`。两种策略都记录 first/second-final 的归一化与
绝对感染、死亡、YLL 总量和八年龄组分布，不生成图片。

独立验证命令为：

```powershell
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v5.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v6.json
.\.conda-env\python.exe -m experiments.free_screening_dynamics.validation --config config/experiments/free_screening_dynamics_v7.json
```

该 screening 实验族目前仅在本地运行，没有实验专用 Snakemake 规则或 SLURM
launcher；每档使用独立的新结果树，归档版本不再被活动配置或绘图接口接受。

独立的 `free_npi_on_screening_continuations` 实验直接续接上述 free 研究中已保存的
matched-total NPI-on 策略，不重新优化初始 screening。每档 `v5`、`v6`、`v7`
均覆盖三个目标和 101 个 R0 点，共 303 个 cell：记录最小疫苗覆盖量、八年龄组疫苗
分配（若不可达则明确记录不可行证据），以及四年龄组过渡期 screening 分配、总量、
第二/第三终态。仅当已验证 fixed-total cell 的总量、四组策略和八年龄组第一终态
均与源 cell 一致时才复用旧续接结果，否则重新计算。新结果与日志分别只写入
`outputs/free_npi_on_screening_continuations/{v5,v6,v7}/` 和对应 `logs/`，
不覆盖原 free/fixed-total 数据。局部核对 `v6`、`R0=3` 的命令为：

```powershell
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage reuse
.\.conda-env\python.exe -B -m experiments.free_npi_on_screening_continuations.run --version v6 --stage compute --r0-index 20 --workers 3
```

提交前，已验证的本地 free-screening 源结果须存在于服务器对应的 `outputs/`
路径；代码同步本身不会传输实验结果。完整运行使用独立的 BSCC 调度依赖链，
并依次完成 cell 验证、聚合和聚合验证；
详见 [`experiments/README.md`](experiments/README.md) 和
[`docs/ReproducibleWorkflow.md`](docs/ReproducibleWorkflow.md)。独立目录内保存
303 行 `summary.csv`、年龄分布长表、cell JSON、metadata 和 `validation.json`。

独立的 `v6`、`R0=3` screening 边界网格实验及保存结果的验证命令为：

```powershell
.\.conda-env\python.exe -m experiments.screening_boundary_grid.run --workers 8
.\.conda-env\python.exe -m experiments.screening_boundary_grid.validation
```

四个 screening 年龄组为 `0-19`、`20-39`、`40-59`、`60+`。任选两个年龄组，
共六种组合，分别固定为 `(0,0)`、`(0,1)`、`(1,0)`、`(1,1)`，形成 24 个切面；
其余两个组分别遍历 `0.00, 0.01, ..., 1.00`，每个切面 10,201 个点，共保存
244,824 个策略点，保留切面公共边界的重复点。实验读取
`config/experiments/free_screening_dynamics_v6.json`，直接预测终态，不进行优化。
NPI-on 是持续 screening 下的第一终态；NPI-off 是完全撤销 screening 后、按无穷小
重新引入极限的大暴发分支计算的累计第二终态。

`outputs/screening_boundary_grid/v6_r0_3/` 保存 24 个 case NPZ、`cases.csv`、
`run_metadata.json` 和 `validation.json`，日志归属
`logs/screening_boundary_grid/v6_r0_3/`。每个 NPZ 中，`screening_rates` 形状为
`(101,101,4)`，八年龄组 `cumulative_fraction` 为 `(101,101,2,8)`，
`normalized_totals`/`absolute_totals` 为 `(101,101,2,3)`，后两维依次是两个阶段和
感染/死亡/YLL 三项结局，另保存坐标轴标签与年龄分布。用 `--grid-count 3` 可运行
小型科学网格，结果和日志使用独立的 `v6_r0_3_grid_3/` 子目录。该本地入口不新增
Snakemake 或 SLURM 阶段，完整数据契约见 [`experiments/README.md`](experiments/README.md)。

运行本地 `v6`、`R0=3` screening 惩罚项比较实验并验证数据：

```powershell
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.run --workers 8
.\.conda-env\python.exe -m experiments.screening_penalty_case_study.validation
```

`config/experiments/screening_penalty_case_study_v6_r0_3.json` 引用现有 `v6`
科学配置。对感染、死亡和 YLL 三个 NPI-off 主目标，各比较一个无惩罚 best-found
基准与四类惩罚最小策略，损失上限为 0.1%、0.5%、1%、2%、5%，原实验加上
`first_final/` 扩展共 63 条策略记录。惩罚分别衡量人口加权 screening 总量、人均
分配不公平程度、偏离老年优先的程度，以及与第二终态约束同类的第一终态目标；
损失上限只约束当前主目标的 NPI-off 结局，其他结局的增幅可能超过该上限。
每个策略同时记录全部三个疫情结局与惩罚项变化。NPI-on/off 时间过程分别模拟，
死亡和 YLL 的时间轨迹用不含 screening 的自然 removal 分布计算，终态仍直接
对最终累计感染加权。NPI-off 从严格第一终态以相同极小感染重新引入，并通过缩小
seed 检查近似误差。时间轨迹保留现有离散时间模型与解析终态预测的差异；损失上限
约束严格 final-state 预测，实际轨迹对照和预测偏差另外记录，不修改轨迹端点。
最终选择会共享所有目标和惩罚项搜索得到的候选，再按各主目标的损失上限与惩罚值
复核，避免遗漏由其他搜索找到的更好可行策略。

结果归属 `outputs/screening_penalty_case_study/v6_r0_3/`，日志归属
`logs/screening_penalty_case_study/v6_r0_3/`，保存基于 `selected_policies.json`
最终选择的策略与惩罚比较表、记录各阶段峰值和
终值的 96 行 `trajectory_comparison.csv`、终态数组、
去重后的轨迹 NPZ、搜索记录、provenance 和验证 receipt。`--stage optimize` 与
`--stage trajectories` 支持分阶段执行，默认 `--stage all`。本次本地实验只生成
数据，不新增绘图、Snakemake target 或 SLURM 阶段；详细契约见
[`experiments/README.md`](experiments/README.md)。

新增 15 条第一终态目标最小策略及其时间轨迹，使用独立入口：

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final --workers 3
```

该入口保留原有 48 条策略及三个无惩罚基准，结果和独立验证写入
`outputs/screening_penalty_case_study/v6_r0_3/first_final/`，日志使用对应子目录。
约束仍是 `second_final <= (1+loss_cap) * original_baseline_second_final`。
第四项惩罚按对应基准的**第一终态**归一化，减少幅度也比较该第一终态健康指标。
第一、第二终态的目标种类始终一致，不替换原基准、科学配置或主验证 receipt。

扩展数据保留自己的 `invalid` 完整验证 receipt：15 个严格终态约束及全部主/检查
轨迹分别通过可行性与收敛检查，但死亡、YLL 目标在 0.1% 上限处的两条策略有
5 项种子敏感性错误，最大相对差异为 0.0262%。定点命令
`.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.first_final_seed_check`
在 `first_final/seed_checks/` 对比已保存的 `1e-10` 与新增 `1e-12` 曲线。
独立范围的诊断 receipt 不替换扩展数据的失败 receipt 或统一 `1e-8` 主曲线。
绘图仅接受明确列出的已知错误，并核对已记录的补充种子诊断。
补充 receipt 为 `valid`，`1e-10`/`1e-12` 最大相对差异为 `8.50205e-6`；原实验
与扩展实验的完整数据 receipt 均仍为 `invalid`。新增极小种子曲线依原绝对停止
阈值在第 20 天终止，不能把它当作独立长时间或更高精度的极小种子极限验证。

所有主时间轨迹均已生成并收敛。主验证 receipt 仍为 `invalid`，保留累计感染主目标下、
损失上限 0.5% 的最小总量策略原先截断的较小 seed 记录和死亡/YLL 的 seed 敏感性错误。
补充的 `1e-10`、`1e-12` 轨迹均已收敛并通过独立范围的验证；但原 `1e-8` 与完整
`1e-10` 的死亡/YLL 差异仍超限，因此不能说主数据完整验证通过，也不替换统一
`1e-8` seed 的主曲线。
定点诊断命令为
`.\.conda-env\python.exe -B -m experiments.screening_penalty_case_study.seed_extension`，
仅将该异常策略以 `1e-10` 和 `1e-12` seed 重放，结果和独立范围的 receipt 写入
`outputs/screening_penalty_case_study/v6_r0_3/extensions/`。

可先运行终态 `v6` 惩罚 sweep 的一个有界 R0 cell：

```powershell
.\.conda-env\python.exe -B -m experiments.screening_penalty_r0_sweep.run --stage optimize --workers 3 --r0-index 0
```

`config/experiments/screening_penalty_r0_sweep_v6.json` 把同一套严格解析终态比较扩展到
`R0=1.0` 至 `11.0`、步长 `0.1`。101 个可恢复 cell 各保存 63 条策略：三个
按目标区分的无惩罚 NPI-off 基准，以及每个目标在 0.1%、0.5%、1%、2%、5%
第二终态损失上限下的四类惩罚策略。两个终态的死亡和 YLL 都由八年龄组累计感染
分布及人口、IFR、每次感染 YLL 权重直接计算；该 sweep 不生成时间演化。

每个 cell 只保存一个去重后的优化终点候选池，上限为 10,000 条 rate；内部
DE/SLSQP 评估只记录次数，不逐点序列化，同时保留 best-second 与 best-feasible
终点供严格重放。provenance 同时覆盖 sweep 配置和它引用的基础 v6 配置。

生产运行通过下列命令一次提交固定的 34-chunk 依赖图：

```bash
bash experiments/screening_penalty_r0_sweep/slurm/submit.sh 34
```

依赖顺序为 compute array、严格 cell validation、aggregate、严格 aggregate
validation。`outputs/screening_penalty_r0_sweep/v6/` 下完整且有效的结果包含 101 个
原子 cell、`summary.csv.gz` 的 6,363 行、`penalty_comparison.csv.gz` 的 25,452
行、`age_distributions.csv.gz` 的 101,808 行，以及 `final_states.npz`、provenance
和两级 validation receipt。调度日志和提交 receipt 位于
`logs/screening_penalty_r0_sweep/v6/`。只有全部 array element 和三个串行任务均为
`COMPLETED`、exit code 为 `0:0`，且两级 validation 均为零 error，才能同步最终
数据。完整执行和同步规则见 [`experiments/README.md`](experiments/README.md) 与
[`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md)。

两项 fixed-total screening 研究使用相同的 101 个 R0、101 个精确人口加权 screening
总量、三个目标、四个 `[0, 1]` 控制和 Weibull 检出曲线。可用与 closure 研究相同的
选择参数运行单个本地坐标：

```powershell
.\.conda-env\python.exe -m experiments.second_opt_screening_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
.\.conda-env\python.exe -m experiments.first_opt_screening_dynamics.run --stage fixed --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

每档 `second_opt_screening_dynamics/{v5,v6,v7}` 的四节点 DAG 依次执行计算、cell
验证、聚合和聚合验证，生成 30,603 行 summary 与 489,648 行 pathway/phase/age 长表。
每档 `first_opt_screening_dynamics/{v5,v6,v7}` 的六节点 DAG 依次执行 fixed、fixed 验证、
continuation、continuation 验证、聚合和聚合验证，生成 30,603 行 summary 与
1,224,120 行 pathway/phase/age 长表。两者都在各自 `outputs/` 和 `logs/` 树中保存
压缩 shard、metadata、验证 receipt 与调度日志；仅将完整且已验证的结果同步到相同
本地路径。两项 screening 研究都把 restart disagreement 明确保留为 best-found
搜索警告。First-opt continuation 中经过严格验证的疫苗不可行性证书同样作为 warning
保留；其他策略不可行、证书不完整、坐标缺失、严格复算失败或 provenance/content
不兼容仍会使硬验证门失败。
以前的结果和日志树已归档，不能作为 `v5`、`v6` 或 `v7` 的可恢复 shard。

强制的一次性部署预检通过后，在 BSCC 上为三档各提交一条 first-opt DAG（4 个
chunk）和一条 second-opt DAG（1 个 chunk）。六条 DAG 共占 48 个提交槽，最多同时
使用 15 个整节点、1,440 个 CPU 核，符合已核对的 `MaxSubmit=50` 和 `GrpCPU=1920`
限制。Launcher 默认 `v5`，且仅接受 `v5`、`v6`、`v7`。端到端完成必须逐版本通过
远端硬验证、同步到相同本地路径、本地核验 receipt，最后生成 12 张广域正式
screening 总图。下述聚焦 v6 的图片是独立的本地分析步骤。

另有一个本地小型 screening 展示实验，固定 `R0=3`。先运行实验，再只读取结果画三张图：

```powershell
.\.conda-env\python.exe -m experiments.screening_case_study.run
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_case_study
```

实验复用美国年龄接触数据和 `v6` screening 曲线（单位强度下有效传染性降低 80%）。
在精确的 25% 人口加权 screening 总量下，它选择一个反弹案例，比较预测的
first/second-final 与完整时间演化，并记录 first-opt、best-found second-opt 和其他可行
screening 策略的轨迹。当前代表性策略的 second/first-final 比值为 1.5508，
最大的总量预测—模拟差为人口的 0.000954。First-opt 通过搜索一致性检查，
second-opt 未通过，因此不能宣称后者为已证实的全局最优。时间演化固定在第 150 天
解除 screening，保留易感者和感染龄历史，不添加感染种子；解除前已被筛查隔离的感染
队列保留解除时已经产生的筛查作用。预测的 first-final 是持续筛查至渐近终态的结果，
而 `simulated_first_at_lift` 是第 150 天的累计值。时间轨迹以 `point_kind`
区分真实模拟点与终态平台的展示延伸。`outputs/screening_case_study/` 保存 `policies.csv`、
`age_final_states.csv`、`trajectories.csv` 和 `metadata.json`；日志位于
`logs/screening_case_study/run.log`。绘图命令不重新运行模型，只从上述结果读取数据，
生成 `figures/plots/framework_illustration/screening_case_study_{prediction,first_opt,second_opt}.png`。
若要单独对比案例的两种筛查方案，可运行
`.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_case_study_allocations`。
它只新增 `figures/plots/framework_illustration/screening_case_study_allocations.png`，
不改动原来三张图；左右排列的两幅横向柱状子图共用一张 2.16 × 1.28 英寸的画布，
四组柱长等于各组筛查强度乘以人口占比，两种方案的人口加权筛查总量均为 25%。

`second_opt_dynamics/v1` 是该 second-final 问题的精确总量版本，覆盖完整 101×101
网格。单个本地坐标可这样运行：

```powershell
.\.conda-env\python.exe -m experiments.second_opt_dynamics.run --stage second_opt --workers 1 --objective cumulative_infections --r0-index 0 --total-index 0
```

Cell 以每个最多 64 个结果的可恢复 gzip shard 写入
`outputs/second_opt_dynamics/v1/second_opt/shards/`。独立严格 cell 验证通过后再聚合；
完整契约包括 30,603 行 `summary.csv.gz`、489,648 行
`age_distributions.csv.gz`（两个阶段×八个年龄组）、`run_metadata.json`、
`second_opt_validation.json` 与最终 `validation.json`。Receipt 和调度日志位于
`logs/second_opt_dynamics/v1/`；实验不画图。

BSCC DAG 为 20 元素计算 array → 严格 cell 验证 → 聚合 → 聚合验证。每个计算元素
独占一个 `v6_384` 节点（96 CPU 核、`--mem=375G`）；20 个同时运行时使用账户声明的
1,920 核额度。仅当所有任务成功且聚合验证无硬错误后，才把验证结果拉取到相同的
本地输出路径。

`first_opt_dynamics/v2` 使用相同的美国输入、R0 网格和三个目标，再与从 0 到 1 的
101 个精确加权 closure 总量交叉。30,603 个坐标分为两个可恢复阶段：`fixed`
阶段执行精确总量 first-opt，记录 first-final 和开放 second-final；`continuation`
阶段读取已经硬验证的 fixed 结果，分别搜索 coverage-equivalent 预接种问题和带
最小总量二级选择规则的临时 buffer closure。

两个阶段都写入确定性的压缩 shard，每个 shard 最多包含 64 个 cell，避免为每个
坐标建立一个文件。阶段硬验证通过后，聚合程序在
`outputs/first_opt_dynamics/v2/` 写出 `summary.csv.gz`、
`age_distributions.csv.gz`、`run_metadata.json` 和 `validation.json`；调度与 receipt
日志写入 `logs/first_opt_dynamics/v2/`。预接种聚合量命名为
`total_coverage_equivalent` 和 `equivalent_dose_count`；后者只是本模型口径下的
等效剂量数，不是真实接种人数。代码 digest 同时绑定实际共享 model 依赖以及
Python、NumPy、SciPy 版本。实验本身不画图。

BSCC 上声明的 first-opt 调度 DAG 为：20 元素 `fixed` 计算 array → fixed 硬验证 → 20 元素
`continuation` 计算 array → continuation 硬验证 → 聚合 → 聚合验证。每个计算 array
元素占用一个 `v6_384` 整节点（96 CPU 核、`--mem=375G`）。代码和配置只通过
`sync_to_server.ps1` 部署；只有全部必要任务成功且聚合验证通过，才把已验证结果
回传到相同的本地输出路径。强制操作规范见
[`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md)。下游绘图命令
不会运行优化器或调度阶段。

两套 fixed-total 聚合结果均通过验证后，可从仓库根目录绘制每个目标对应的八类
101×101 heatmap：

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py
```

该命令根据 receipt 同时校验 `outputs/first_opt_dynamics/v2/summary.csv.gz` 和
`outputs/second_opt_dynamics/v1/summary.csv.gz`，并要求两者使用完全相同的
`(R0, target closure total)` 网格，然后覆盖 `figures/` 中原有的三张分目标
300-dpi PNG。图中分别展示 first-opt 与 second-opt 在不追加 vaccination 或 buffer
时的 first-final 和累计 second-final，以及 minimum-vaccination second-final、buffer
撤销后的 third-final、minimum vaccination 和 buffer closure total。灰点保留通过
验证的 best-found 值，同时标出 second-opt 或 buffer 的重复搜索尚未一致的单元。

用以下命令绘制固定总量 closure 的疫苗和过渡 NPI 专题图。

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_closure_vaccination_transition_panels
```

命令读取已验收的 `outputs/first_opt_dynamics/v2/` 聚合数据，分别在
`figures/plots/vaccination_and_transitional_npi_closure_c/` 和
`figures/plots/vaccination_and_transitional_npi_closure_d/` 中各写六张 720 dpi
PNG。累计感染按人口百分比显示，死亡按每 10 万人显示。初始和过渡 closure 偏好图
使用学校、工作和其他场所的 `100 * (sum(q_s * c_s) - mean(c_s))`，单位为百分点。
其中 `q_s` 是该场所占基线非家庭接触量的份额，`c_s` 是关闭比例。正值表示策略
整体偏向关闭基线接触量较大的场所。过渡图还展示总关闭强度，疫苗分配使用按年龄计算的
接触偏好。加上 `--setting-preference-only` 可单独重画两个目标的
初始和过渡 closure 分配图。输入和图像哈希以及保留的过渡策略搜索警告记录在
`analysis_pipeline/logs/vaccination_transition_panels/`。

已归档的累计感染版 closure 过渡策略修订复核了固定总量 first-opt 的整个 101 × 101 网格，
优先计算已确认漏解的 266 个点。独立验收结果生成了未经平滑的过渡强度、
分配和最终感染三张预览热图，原路径为
`figures/tmp/vaccination_and_transitional_npi_closure_c_buffer_refinement/`。
参见 [closure 过渡策略修订](docs/ReproducibleWorkflow.md#cumulative-infection-closure-transition-refinement)。

场所等权 closure 敏感性研究对学校、工作场所和其他场所使用相同权重。累计感染和
死亡目标的 20,402 个固定总量格点及其疫苗和过渡 closure 路径在 BSCC 计算，自由
closure 的 202 个格点在本地计算。四套预览图展示带正负号的场所偏好，写入
`figures/tmp/closure_equal_settings/`。参见 [场所等权 closure 敏感性研究](docs/ReproducibleWorkflow.md#equal-setting-closure-sensitivity-study)。

接触量加权 closure 惩罚实验使用正式 closure 图的接触量权重，在撤控后累计感染或
死亡可增加 1%、2% 和 5% 的约束下比较三个惩罚目标。BSCC 计算 $R_0=3,9$ 时学校、
工作场所和其他场所的完整网格，以及 101 个 $R_0$ 的惩罚优化。绘图默认写入
`figures/plots/penalty_closure_c/` 和 `figures/plots/penalty_closure_d/`，每个目标八张，
其中 $R_0=3$ 和 $R_0=9$ 各有一张边界切片图。
参见 [接触量加权 closure 惩罚实验](docs/ReproducibleWorkflow.md#contact-weighted-closure-penalty-study)。

顺序 closure 实验采用 $R_0=2$ 下已验收的接触量加权 first-opt closure。BSCC
分别针对累计感染和死亡比较直接撤除、仅接种以及接种后实施过渡关闭。常规和四面板
横排绘图均默认写入 `figures/plots/sequential_closure_transition_r0_2/`，
每个目标共五张。用 `--include-budget-slices` 选取包含预算切片的临时预览。
参见 [顺序接种与接触量加权过渡关闭](docs/ReproducibleWorkflow.md#sequential-vaccination-and-contact-weighted-closure)。

用同样的八面板结构绘制 fixed-total screening：

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_first_opt_dynamics_heatmaps.py --intervention screening_v7
```

相同版本的 first-opt 与 second-opt 聚合通过硬验证并同步到本机后，每条命令读取
对应版本，并写出三张平行的
`first_opt_screening_dynamics_v{5,6,7}_*_heatmaps.png`。在两个 minimum-vaccination
面板中，经过认证的疫苗不可行单元会被遮罩并用叉号标出；其满覆盖上界证据仍保留在
聚合数据中。三档合计生成 9 张 fixed-total 图。

按同一布局绘制另外四套 profile/目标结果：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --dpi 720
```

该命令向 `figures/plots/vaccination_and_transitional_npi_screening_{v5_c,v7_c,v6_d,v6_y}/`
各写六张热图（共24张），不画时间演化图或 slice 图。四套图与 v6_c 使用相同的纯黑或纯白区域标注，
优先将 III、II、I 放在左上、右上、右下附近。完整标注及其留白位于对应区域内部，
并与 5.1 pt 的实施时和撤销后阈值公式保持间距。每套都使用对应 profile 和优化
目标的已验证结果：`c` 为累计感染，`d` 为死亡，`y` 为 YLL。累计感染使用人口百分比，
死亡和 YLL 使用每10万人单位；同一套中的结局图共用色标范围。每套同时要求对应目标的
已验证 transition-refinement 伴随修订。保存的基础结果和数值搜索警告均保留，不把
仅适用于 v6 累计感染的旧伴随修订用于这些新套图。
原 v6_c 图片保留，绘图及输入哈希记录在 `analysis_pipeline/logs/vaccination_transition_panels/`。

针对 `v6` 的累计感染结果，另从经过验证的 first-opt 聚合数据与相应的美国接触
数据绘制六张独立 PNG（共九个 heatmap 面板）：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --dpi 720
```

图片存入 `figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_*.png`。依次使用面板标题
`On-intervention final size` / `Post-withdrawal final size`、`On-intervention allocation`、
`Post-vaccination final size`、`Minimum vaccine requirement` / `Vaccine allocation`、
`Post-transition final size`，以及 `Transitional NPI intensity` /
`Transitional-NPI allocation`。最后两张图对应代码中仍称为 buffer screening 的策略。横轴只标
$R_0$；它仍是实施 NPI 时未经 screening 的基线，不是筛查作用后的再生数；
纵轴标为 `Screening intensity (%)`，刻度显示不重复附带百分号的 0–100 数值，
表示四个年龄组 screening 强度的人口加权平均值。图形物理长宽均缩为此前的三分之一，
720 DPI 保持原有像素尺寸。每个面板都标出细的、无白色描边的点划线，颜色按各面板底色
选取以保持对比；该线表示保存的
first-opt 策略在 NPI 刚实施时的 $R_0^{\mathrm{on}}=1$。另一条细的、间隔较大的虚线也
按各面板底色选取对比色，且不加白色描边，
表示第一个 NPI 阶段到达终态后刚解除 NPI、但尚未接种疫苗或实施 buffer
screening 时的 $R_{\mathrm{eff}}^{\mathrm{post}}=1$；包括成对终态图中的两幅热图在内，
所有面板都显示该线。图上不另加总说明标题；等值线旁的标注使用 5.1 pt 的完整阈值公式，而非单独的数字。
每个热图标出弱抑制区 I（$R_0^{\mathrm{on}}>1$、$R_{\mathrm{eff}}^{\mathrm{post}}\leq1$）、
中等抑制区 II（两者均大于 1）和强抑制区 III（$R_0^{\mathrm{on}}<1$、$R_{\mathrm{eff}}^{\mathrm{post}}>1$）。
按图中实际再生数字段核验完整文字范围及留白。III、II、I 分别放在左上、右上、右下附近，
按局部底色选用纯黑或纯白文字。分配热图的色标标为
`Contact preference (pp)`，定义为
`100 * (sum(人口占比 * 接触率 * 分配强度) / sum(人口占比 * 接触率) - sum(人口占比 * 分配强度))`。
所有人群均参与计算：筛查采用四个策略年龄组及其人口加权平均接触率，疫苗采用八个模型年龄组；
将筛查强度展开到八年龄组后计算会得到相同结果。正值表示相对偏向高接触组，负值表示相对偏向低接触组，
均匀分配时为零。在强度允许范围内，强度等比缩放会使指标等比变化，而各组增加同样强度时指标不变。
分配热图使用以零为中心、范围为 -15 至 15 pp 的 `RdBu_r` 发散色标；偏好曲线采用相同的有符号范围并标出零线。两条阈值线均保持较细，横纵轴标签和色标标签与刻度的间距也缩小。重复搜索尚未一致的 buffer 策略仍属 best-found 结果；
具体数值一致性警告留在配套图注或正文，不写入简短的面板标题。
该绘图不重新优化，也不改变 v5/v7 或 deaths/YLL 图。

同一正式目录下的 `screening_v6_cumulative_final_state_r0_slices.png` 展示 $R_0=2,4,6,8,10$ 的过渡后终态切片，以及 $R_0=4$ 时初始压制后与过渡筛查后的八年龄组易感比例。
图中标出实施起点和初始撤销时的两类阈值。年龄分布面板使用两阈值之间已保存的百分比网格强度，并纳入已验证的过渡策略修正。三个面板排满 5736 × 1512 像素、720 DPI 的画布，曲线图例位于首个面板旁，共用的筛查强度色条竖排在右侧。
其余六张筛查和场所关闭切片图采用相同的三面板布局，分别使用各自已验证的终态负担和年龄组终态，并保留原有的 4392 × 1158 像素、720 DPI 画布。

同一份已验证的 v6 累计感染结果还可以在 $R_0^{\mathrm{base}}=3$ 处绘制两张
三面板资源分配切片图和一张 NPI-on 分配图：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --dpi 720
```

图片分别为 `figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_vaccination_slice.png` 和
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_transitional_npi_slice.png`。
两图均为 3.5:3 横向画布（约 1.87 × 1.6 英寸）。上方用双纵轴展示资源总量与
`Contact preference (pp)` 随初始人口加权 screening 强度的变化，下方并排两个
较矮的面板展示初始强度为 25% 和 50% 时保存的策略在各年龄组的人口加权分配。
下方面板共用的横轴分别标为 `Vaccine allocation (%)` 和 `Screening allocation (%)`，
标签靠近刻度。疫苗图采用蓝色与赭黄色，过渡性 NPI 图采用绿色与品红色。
上方面板标出 NPI 刚实施时的
$R_0^{\mathrm{on}}=1$ 和第一阶段终态完全解除 NPI 后的
$R_{\mathrm{eff}}^{\mathrm{post}}=1$，阈值文字为 5.5 pt，定义与原 heatmap 相同。
下方每根柱子为该年龄组的疫苗 coverage equivalent 或 transitional NPI screening
intensity 乘以该组人口占比，单位是总人口的百分比。八根疫苗柱之和等于上方对应的
minimum vaccine requirement；四根 transitional NPI 柱之和等于上方对应的
transitional NPI 总量。后者仅是保存的 best-found 候选：这条 101 点切片中有
80 点（包括 25% 与 50%）未通过重复搜索一致性检查，不能视为已认证的全局最优。
绘图只读取已验证的结果，不重新运行实验或优化。

同一命令还生成
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/screening_v6_cumulative_r0_3_npi_on_allocations.png`，
以 1.6 × 1.6 英寸的并排双面板展示初始 screening 总量为 25% 和 50% 时的
first-opt NPI-on 策略。四个年龄组的柱长均为该组保存的 screening 强度乘以
人口占比，以总人口百分比表示，因此两组柱长分别合计 25% 和 50%。
共用横轴标为 `Screening allocation (%)`；该图不画资源曲线或再生数阈值线。

用以下命令比较全部 101 个 R0 下的 free closure 与 free screening：

```powershell
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v5
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v6
.\.conda-env\python.exe analysis_pipeline\scripts\plot_free_intervention_final_states.py --screening-version v7
```

每条命令都要求对应的 303 行 free-screening 汇总已验证，再联合校验
`second_wave_dynamics/v1`，并写出对应的 2×3 总图
`figures/free_closure_screening_v{5,6,7}_final_states_vs_r0.png`。两行区分 free closure 与
free screening，三列区分累计感染、死亡和 YLL 目标；每个面板都展示 free
second-opt 以及与其干预总量相同的 first-opt 所对应的 first-final 和累计
second-final。图线直接连接原始 R0 样本，不做平滑；面板注释给出 101 个策略中通过
重复搜索一致性检查的数量，所有曲线均按验证接受的 best-found 结果绘制。三档生成
3 张 free 对比图，与 fixed-total 的 9 张合计 12 张广域正式 screening 总图；
另有上述 6 张聚焦 v6 累计感染的图片。

上述独立续接结果完成聚合验证并同步到本地后，用下面的只读命令生成一张新增的
v6 累计感染图：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_free_npi_on_screening_continuations --version v6 --objective cumulative_infections
```

验证通过后，图片将写入 `figures/plots/free_npi_on_screening_continuations/`，在原 v6 free-screening
终态图的四条曲线基础上加入 NPI-on 策略对应的疫苗后与过渡期 NPI 后终态，不覆盖
`npi_off_screening_v6_c_final_states.png`，也不重新运行模型。坐标轴边框线宽为
0.65 pt，刻度字号为 5.8 pt。验证重画时可用 `--output-directory` 指定
`figures/tmp/` 下的新目录。绘图入口还可选择其他已验证的版本和目标。

若只展示 v6 free screening 的累计感染结果，可从已保存的 101 个
$R_0^{\mathrm{base}}=1$–$11$ 点单独绘制四张图：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c --dpi 720
```

该只读绘图程序读取已验证的 `outputs/free_screening_dynamics/v6/` 汇总和相应的
美国接触数据，在 `figures/plots/npi_off_screening_v6_c/` 下生成
`npi_off_screening_v6_c_final_states.png`、
`npi_off_screening_v6_c_screening_total.png`、
`npi_off_screening_v6_c_contact_preference.png` 和
`npi_off_screening_v6_c_r0_4_8_allocations.png`。四张图均为 3.96 × 2.508 英寸
（720 DPI 时 2851 × 1805 像素）。第一张比较 free NPI-off
second-opt 与相同 screening 总量下 NPI-on first-opt 的 first-final、second-final；
第二张展示两策略共用的 screening 总量，纵轴标为 `Screening intensity (%)`；第三张比较两策略的
`Contact preference (pp)`，按四个策略年龄组计算接触加权平均强度与人口加权平均强度之差。
第四张采用 2 × 2 的四面板布局：上排为 NPI-on optimized，下排为 NPI-off optimized；
左、右列分别对应 $R_0^{\mathrm{base}}=4$ 和 $8$。每个面板分别画出四个年龄组的横向条形，
不作堆叠；各条长度为 screening 强度乘以该年龄组人口占比，再乘以 100（占总人口的百分比）。
第一张图的两条 first-final 序列以不同的无连线空心 marker 展示 29 个代表性 R0 点，
两条 second-final 序列则分别用蓝色虚线和橙色实线连接全部 101 个点。总量图用绿色空心三角，
偏好图用蓝色空心圆与橙色空心菱形；这两张策略图不展示退化边界
$R_0^{\mathrm{base}}=1$，而是从 $1.1$ 到 $11$ 连线绘出保存的全部 100 个原始点，
仅在 29 个位置叠加空心 marker：$1.1$、$1.2$–$1.8$ 每隔 $0.2$、
$2.0$–$10.8$ 每隔 $0.4$，以及 $11.0$。连线未平滑，原始结果仍保留完整的
101 个点；这一步不重新进行优化或动力学模拟。
这条累计感染的 101 点切片中，matched-total NPI-on first-opt 的重复搜索一致性为
100/101，而 free NPI-off second-opt 仅为 1/101。图中是通过结果验证的
best-found 策略，不能将 NPI-off 曲线视为已经认证的全局最优结果。

从 `second_wave_dynamics/v1` 绘制对应的自由 closure 图：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective cumulative_infections
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_closure --objective deaths
```

两个目标各有四张紧凑图，分别放在 `figures/plots/npi_off_closure_c/` 和
`figures/plots/npi_off_closure_d/`。默认 300 DPI 下，终态图为 648 × 480 像素，
其余三张为 648 × 384 像素。偏好图使用与固定总量 closure 相同的场所等权基准，
用两条曲线比较按干预期和撤除后终态优化的策略。分配示例展示学校、工作和其他场所
对基线非家庭接触削减百分比的贡献。加上 `--setting-preference-only` 可单独重画偏好图。
用同一个模块加 `--stacked-allocations` 可单独绘制策略的分配对比。默认使用累计感染目标，
加上 `--objective deaths` 绘制死亡目标的对比。
并排两图分别展示撤除后优化策略和同强度的干预期优化策略，覆盖 $R_0=1.1$ 至 $11$。
每根堆叠柱显示学校、工作和其他场所按接触量加权的贡献。
每个目录还包含 $R_0=2,5,8$ 的三张固定强度 closure 权衡图，采用 v6 死亡目标筛查
图的常规版式。图中各场所分配的加权关闭强度等于已保存的撤除后优化策略所用强度。
参见 [固定强度 closure 权衡实验](docs/ReproducibleWorkflow.md#fixed-intensity-closure-trade-off)。

若要把四张累计感染筛查图以紧凑尺寸放进案例图文件夹，可运行：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_npi_off_screening_v6_c_compact --dpi 300
```

紧凑绘图程序默认读取已验证的 v6 结果，在
`figures/plots/framework_illustration/` 中重画四张
`npi_off_screening_v6_c_*_compact.png`。加 `--allocation-only` 可单独
重画 $R_0=4,8$ 的紧凑分配图。

给紧凑绘图程序传入 `--case v5_c`、`v5_d`、`v6_d`、`v7_c` 或 `v7_d`，
即可用对应的已验证结果在 `figures/plots/npi_off_screening_<case>/`
中绘制接触偏好和终态两张图。原绘图程序的 `--objective deaths` 也可
绘制 `v6_d` 的紧凑图。在 300 DPI 下，接触偏好图为 648 × 384 像素，
终态图为 648 × 480 像素，策略图例位于坐标轴上方。死亡终态以每 10 万人
累计死亡数表示。

若要临时比较 v6 累计感染结果随 $R_0^{\mathrm{base}}$ 的变化，可直接读取已验证的
free-screening 和 fixed-total first-opt 汇总，不重新运行实验：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_screening_v6_r0_diagnostics --dpi 360
```

命令生成 `figures/tmp/screening_v6_npi_off_optimized_final_size_vs_r0.png`，
展示 free NPI-off 优化策略的 NPI-off 终态；另生成
`figures/tmp/screening_v6_first_opt_final_size_ranges_vs_r0.png`，展示每个
基线 R0 下，在已保存的全部 101 个初始 screening 强度中，完全解除 NPI 后的
累计第二终态、解除过渡性 NPI 后的累计第三终态各自的最小值、平均值和最大值。
`figures/tmp/screening_v6_combined_final_sizes_vs_r0.png` 将三类终态放在同一坐标轴上，
两条 fixed-total 平均值曲线以浅色带表示跨 screening 强度的最小—最大范围。
若想看完整分布而非仅看范围，在上述命令后加 `--density-only`，生成
`figures/tmp/screening_v6_final_size_density_vs_r0.png`。图中每个基线 R0
对应的 final-size 纵向区间宽 2 个百分点，颜色表示 101 个等间距 screening
总量中落入该区间的比例。两幅图共用平方根颜色尺度，并叠加 free NPI-off
优化策略在完全解除后的终态曲线。颜色表示所采样参数的占比，不等同于
疫情结果的概率分布。
纵轴均为占总人口的百分比；策略仍是通过验证的 best-found 结果，不能据此断言
全局最优。代码按原 heatmap 绘图代码的位置放在 `analysis_pipeline/scripts/`，
这三张临时图放在 `figures/tmp/`。

已归档的筛查诊断图包括年龄分配的接触定向偏差，以及原终态图各面板相对第一幅的差值。
只读绘图脚本原位于 `analysis_pipeline/script_tmp/`，图片原写入 `figures/tmp/`。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_contact_correlations
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_final_state_differences
```

已归档的指数强度对比使用保存的 v6 筛查策略。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_preference_exponential --dpi 300
```

该临时诊断将原始年龄组强度 `x`（范围 `[0,1]`）替换为 `exp(x)`，比较
相同总强度下的 on-intervention 策略、post-withdrawal 策略及 1%、2%、5%
loss cap 下最小总强度策略。图片原写入
`figures/tmp/contact_preference_exponential_comparison.png`，派生曲线写入
`analysis_pipeline/outputs/contact_preference_exponential/curves.csv`，回执原位于
`analysis_pipeline/logs/contact_preference_exponential/validation.json`。
指数指标是缩放后的对比量，不是原强度的百分点差；不重新优化，也不替换正式图。

已归档的线性强度对比衡量扣除人口平均强度前的第一项。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_contact_weighted_intensity --dpi 300
```

该诊断读取相同的已保存策略，对全部四个筛查年龄组计算接触加权强度
`A = 100 * sum(rho*c*p)/sum(rho*c)`。它等于人口平均强度（%）加原接触偏好（pp），
表示绝对强度。图片原路径为
`figures/tmp/contact_weighted_intensity_comparison.png`，归档的派生曲线和验证记录保留原路径
`analysis_pipeline/outputs/contact_weighted_intensity/` 和
`analysis_pipeline/logs/contact_weighted_intensity/`；正式指标、正式图片和源结果保持不变。

已归档的并排预览在保存的 NPI-on 分配热图和相同总量的 NPI-on/off 曲线中展示这项指标。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_npi_contact_weighted_comparisons
```

两张归档对比图的原路径为 `figures/tmp/npi_contact_weighted_comparisons/`，左侧为原接触偏好，
右侧为接触加权强度。派生 CSV 和记录使用对应的 analysis 输出/日志目录。
命令保留已有临时输出，不重新优化，也不替换正式图。

进一步补算 v5_c 孤立点及 v6_d 初始策略和后续依赖路径：

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_policy_dependency_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_policy_dependency_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_policy_dependency_refinement --workers 16
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_policy_dependency_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --case v5_c --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --case v6_d --dpi 720
```

范围为 v5_c 的 `(R0=5.7,强度=.21)`、`(9.5,.32)` 及一圈邻域共18点，
另加 v6_d 的 `R0=1..3,强度=.65..1` 和一圈邻域共814点。对死亡风险权重做正比例
缩放，提高搜索精度，不改变目标或固定筛查预算。每个被采用的初始策略变化都重新计算
撤控、最小疫苗及过渡 NPI 路径。先试算12点并独立重放、换种子审计，再执行完整本地
搜索。不可变搜索及审查记录位于 exploration 的 `screening_policy_dependency_refinement/v3/`；
v1/v2 拒绝的试算证据保留。验收后的最新层使用正式
`policy_dependency_refinement_<objective>_v1/` 伴随修订，叠加在前一过渡修订之上。
绘图同时替换受影响的八年龄组疫苗配置，避免新结果和旧配置混用。仅替换 v5_c 两张、
v6_d 六张图；原汇总及其余图保留。不平滑，不宣称全局最优；单元整体耗时和未单独测量
的分阶段耗时分开记录。

在本地补算前一层 v5_c、v7_c、v6_d 和 v6_y 的过渡阈值区域：

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --pilot --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --pilot-check --workers 8
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_objective_refinement --workers 12
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --promote --workers 8
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_objective_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_vaccination_transition_panels --transition-only --dpi 720
```

先试算32点，再覆盖8,510个精确范围内的点：原 `1 < R_eff^post <= 1.6` 带内6,543点，
加一圈八邻域边界。其中7,467点需要超临界搜索，1,043点作为边界对照。先检查低强度与
阈值两侧候选，再做四起点局部精修；每套使用自己的感染/死亡/YLL目标，保持初始策略和
疫苗结果不变。完整运行复用匹配的试算检查点。所有范围内单元都经过独立的直接终态重放，
只有对应目标真实下降才写入伴随修订。搜索单元及回执使用 exploration 输出/日志下的
`screening_transition_objective_refinement/v1/`；正式伴随修订位于
`outputs/first_opt_screening_dynamics/<version>/transition_refinement_<objective>_v1/`。
选择性绘图仅更新八张过渡图，其余十六张同组图与 v6_c 保留。原汇总不改动；保留数值搜索
警告和有限搜索的边界，不平滑，也不宣称全局最优或相同效果下资源量最小。

若要在本地诊断初始撤销阈值附近的过渡筛查漏解，可运行：

```powershell
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --pilot --workers 4
.\.conda-env\python.exe -B -m exploration_pipeline.prototypes.screening_transition_threshold_refinement --workers 8
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_transition_refinement --dpi 300
```

该补搜固定已保存的 v6 初始策略，仅处理 `1 < R_eff^post <= 1.6` 范围内
以累计感染为目标的 1,766 个网格点。先沿不同分配方向搜索低强度区间和阈值
候选，再进行多起点局部优化，并始终保留原策略作为比较基准。可续跑单元和
表格位于 `exploration_pipeline/outputs/screening_transition_threshold_refinement/v1/`，
运行回执位于对应的 `exploration_pipeline/logs/` 路径。对照图和切片图分别为
`figures/tmp/screening_transition_refinement_comparison.png` 和
`figures/tmp/screening_transition_refinement_slices.png`。范围外的数值保持原样；
该搜索不证明全局最优，也不保证在效果相同的策略中筛查总量最低。

保留的正式过渡结果在该范围内存在漏解：独立补搜找到了更低的可行最终负担，
阈值附近原先明显的谷和尖峰大幅减弱，但仍有浅小波动。原正式曲面继续保留
作为对照基准。通过验证的补搜结果同时作为正式数据的伴随修订，用于正式的
累计感染过渡策略图片：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.screening_transition_refinement --check-only
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_cumulative_panels --transition-only --dpi 720
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_v6_r0_3_allocation_slices --transition-only --dpi 720
```

入库命令验证并复制已经完成的结果，不重新运行模型或搜索。伴随修订位于
`outputs/first_opt_screening_dynamics/v6/transition_refinement_v1/`，
回执位于对应的根目录 `logs/` 路径；原 v6 汇总、分片及溯源文件保持不变。
仅覆盖指定阈值范围内以累计感染为目标的过渡单元，初始策略、疫苗、其他优化目标
及范围外单元继续采用原值。死亡及 YLL 只是对新的累计感染最优策略重新计算，
并非重新优化这两个目标。两条绘图命令仅覆盖过渡后终态热图、过渡强度与接触偏好
组合图以及 `R0=3` 过渡分配切片，分别保持 1512×1200、2880×1200 和
1344×1152 像素；手工合成图及正文中的图片副本属于独立资产。

一项已归档的独立本地小规模测试探索了有限疫苗与过渡筛查的联合设计。源码、数据和回执均已归档。

```powershell
# 归档命令。核对回放前先将源码和数据恢复到原路径。
# .\.conda-env\python.exe -B -m exploration_pipeline.prototypes.joint_vaccination_transition_pilot --workers 4
# .\.conda-env\python.exe -B -m exploration_pipeline.prototypes.joint_vaccination_transition_pilot --check-only
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_joint_vaccination_transition_pilot --dpi 300
```

该测试固定 `R0=3`，初始筛查强度从 10% 到 50%、疫苗覆盖当量预算 `B` 从
0% 到 60%，均以 10 个百分点为步长，共 35 个格点。初始 v6 策略保持不变；
联合目标为过渡筛查最终撤销后的累计感染，疫苗保护在后续各阶段持续保留，
疫苗使用量不超过 `B`。供应充足时直接采用验证过的最小接种方案和零过渡干预，
达到初始累计感染这一负担下界；供应不足时进行联合搜索，并与分别设计的方案比较。
这些对照均采用有限搜索预算，优于顺序设计的结果不代表已经证明其相对于全局最优
顺序设计的优势。

归档的科学结果和耗时、校验记录保留了原路径
`exploration_pipeline/{outputs,logs}/joint_vaccination_transition_pilot/v1/`。
六面板临时图片为 `figures/tmp/joint_vaccination_transition_pilot.png`，
绘图回执位于 `analysis_pipeline/logs/joint_vaccination_transition_pilot/`。
这是本地探索测试，不属于正式实验，也不证明全局最优或同等效果下的最低资源需求；
不提交服务器作业，不替换正式结果或正式图片。搜索、对照和绘图契约详见
exploration 与 analysis 的 README。

已归档的死亡目标诊断从保存的 v6 结果绘制死亡优化初始 NPI 后的疫苗需求及分配。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_deaths_vaccination --dpi 720
```

该命令生成 `figures/tmp/screening_v6_deaths_vaccination_and_targeting.png`
（2880×1200 像素），绘图回执写入
`analysis_pipeline/logs/screening_v6_deaths_vaccination/`。死亡目标用于选择
前期 NPI；疫苗优化仍以阻止反弹所需的最小接种覆盖率当量为目标。
累计感染参考图和正式源结果均不改变。

已归档的 v6 累计感染 second-opt 诊断展示撤除后优化策略的两个终态及筛查分配。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_v6_post_withdrawal_panels --dpi 720
```

该命令沿用正式累计感染面板的布局和字体，生成
`figures/tmp/screening_v6_cumulative_second_opt_final_states.png`
（2880×1200 像素）及
`figures/tmp/screening_v6_cumulative_post_withdrawal_contact_targeting.png`
（1512×1200 像素）。成对终态面板展示同一个撤除后优化策略在干预期间和
撤除后的终态。接触偏好为接触加权筛查分配减去人口加权筛查分配，单位为
百分点。绘图回执位于
`analysis_pipeline/logs/screening_v6_post_withdrawal_panels/render_metadata.json`。
斜线及脚注明确标出撤除后的临界带 `abs(R_eff_post - 1) <= 1e-6`，避免把
接近 1 的数值噪声画成等值线。
保留源结果的 `valid_with_warnings` 状态；绘图不重新运行优化或动力学，
也不覆盖正式结果或正式图片。

归档中包含从已验证的 `v6`、`R0=3` 边界网格绘制的六张临时图。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_boundary_grid_heatmaps --dpi 240
```

该命令读取保存的 24 个 NPZ，核对 validation receipt 与文件 hash，然后生成
`figures/tmp/screening_boundary_grid_v6_r0_3_{cumulative_infections,deaths,yll}_{npi_on,npi_off}.png`。
每张图包含 24 个 heatmap：六行对应固定的年龄组组合，四列依次对应
`(0%,0%)`、`(0%,100%)`、`(100%,0%)`、`(100%,100%)`。其余两个年龄组的
screening 强度分别沿横轴和纵轴从 0% 遍历到 100%。每项指标的全部面板及两个阶段
共用同一色标范围；累计感染以总人口百分比表示，死亡和 YLL 以每 10 万人口表示。
NPI-off 仍表示累计第二终态。绘图不重新运行模型；日志与绘图缓存归属
`analysis_pipeline/logs/screening_boundary_grid_heatmaps/`。

已归档的 `v6`、`R0=3` 惩罚项比较使用保存的实验结果。

```powershell
# 归档命令。回放前先将对应脚本恢复到原路径。 .\.conda-env\python.exe -m analysis_pipeline.script_tmp.plot_screening_penalty_case_study --dpi 240
```

共 14 张 PNG，文件为 `figures/tmp/screening_penalty_v6_r0_3_*.png`，展示 screening
强度、资源份额、四项惩罚的减少、NPI-on/off 终态变化、六张累计时间曲线和三张 NPI-off
阶段增量曲线。各比较合并原有 48 条与 `first_final/` 中 15 条记录，在全部五个损失上限
展示对应主目标的无惩罚基准与四类策略。NPI-off 统一使用
原始 `1e-8` 主种子；时间曲线采用独立阶段时钟，以及自然 removal 计算的死亡/YLL。绘图会核对源文件
hash，并标注原完整验收的已知例外及新增两条策略的种子敏感性例外；补充种子检查
通过不替代任一原验收状态。日志、缓存和
manifest 位于 `analysis_pipeline/logs/screening_penalty_case_study/`。

终态 R0 sweep 已通过零错误 aggregate validation，生产结果也已同步到本地。可绘制
十三张临时比较图：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.script_tmp.plot_screening_penalty_r0_sweep --dpi 240
```

该只读 plotter 读取 `summary.csv.gz`、`penalty_comparison.csv.gz`、
`run_metadata.json` 和 `validation.json`，核对完整的 101 点 R0 身份网格与已记录
hash 后写入 `figures/tmp/`。累计感染、死亡、YLL 各生成一张随 R0 变化的 trade-off
图、一张解析 first/second-final 水平图、一张四年龄组 allocation 图和一张 2×4
惩罚项对比图。每张惩罚项对比图的上排展示无惩罚与对应惩罚优化策略的惩罚项原值，
下排展示 `100 * (无惩罚值 - 惩罚策略值) / 无惩罚值`。另有一张 3×4 图汇总三个
健康目标的上述降幅。图中比较无惩罚基准与全部四类策略，只展示 1%、2%、5%
上限；数据表仍保留全部五档上限。生产数据渲染 manifest 写入
`analysis_pipeline/logs/screening_penalty_r0_sweep/render_metadata.json`。该命令不
重新运行优化或时间演化。

绘制五张正式 `v6` 累计感染图：

```powershell
.\.conda-env\python.exe -B -m analysis_pipeline.scripts.plot_screening_penalty_v6_c --dpi 720
```

加 `--objective deaths` 可在 `figures/plots/penalty_v6_d/` 中绘制死亡目标的
惩罚曲线、分配示例和 $R_0=3$ 切片。两个目标都可用
`--boundary-slices --r0 9` 绘制固定 40–59 岁与 60+ 岁的四个 $R_0=9$ 切片。
`--all-boundary-slices` 配合 `--r0 3` 或 `--r0 9` 为六种固定年龄组配对各画一张图。
图中的四个面板对应 `(0%, 0%)`、`(0%, 100%)`、`(100%, 0%)` 和 `(100%, 100%)`，
另外两个年龄组沿横纵轴变化。新增图的文件名标明固定年龄组，$R_0=9$ 图的文件名含 `_r0_9_`。
用 `--tolerance-overview --r0 3` 或 `--tolerance-overview --r0 9`，
配合 `--objective cumulative_infections` 或 `--objective deaths`，可从本地已验收的
扫描结果重画四张容差总览。绘图入口按原始清单校验保存的历史配置快照，并检查
已验收文件和符合容差的策略数量。隔离重画时，用 `--output-directory` 指定
`figures/tmp/` 下的新目录。若要单独指定元数据目录，可用 `--log-directory` 选择
`analysis_pipeline/logs/` 下的路径。
[复现流程](docs/ReproducibleWorkflow.md)

该命令只读取已保存的边界网格和终态 R0 sweep 结果，在
`figures/plots/penalty_v6_c/` 下写出
`screening_penalty_v6_c_boundary_slices.png`、
`screening_penalty_v6_c_final_states.png`、
`screening_penalty_v6_c_reductions.png`、
`screening_penalty_v6_c_allocation_examples.png` 和
`screening_penalty_v6_c_high_contact_preference.png`。第一张保留边界网格第 21--24 个面板
（内部 case ID 为 20--23），对应 40--59 岁与 60+ screening 的四种 0%/100%
固定组合；其共用色标竖直置于右侧，标签为 `Post-withdrawal cumulative infections (%)`。
五张论文图的物理宽度均为 7.2 英寸；按上述文件顺序，高度依次为 2.1、2.5、2.5、
1.8、2.5 英寸，即 720 DPI 下分别为 5184×1512、5184×1800、5184×1800、5184×1296、5184×1800 像素。
五图均不含图级大标题、副标题、底部解释文字或
`(a)`--`(d)` 面板字母；必要的 panel 内容标题、坐标轴、图例和 loss-cap 标注仍保留。
第二张读取已验证的
`outputs/screening_penalty_r0_sweep/v6/summary.csv.gz`，三个面板按 penalty objective
划分，分别为 screening 分配不均等性、总体 screening 强度和 on-intervention 累计感染。
每个面板内比较 1%、2%、5% post-withdrawal loss cap 与无惩罚基准，横轴使用校准后的
无 screening 基准再生数 $R_0$，展示从 1 至 11 的全部 101 个点。主图纵轴为
post-withdrawal 累计感染，范围固定为 0%--100%，每 25 个百分点一个刻度，
共用图例标识 loss cap 与基准。每个 inset 标为 `Post-withdrawal infections (pp)`，
其值为同一保存策略的 `100 * (post-withdrawal final size - on-intervention final size)`。
第三张读取
sweep 的 `penalty_comparison.csv.gz`，从 penalty-reduction 汇总图中保留累计感染目标
一行且不绘制老年优先列。三个面板标题依次为 `Screening allocation inequality`、
`Overall screening intensity` 和 `On-intervention cumulative infections`；其中第二项是
四个年龄组 screening 强度按人口占比加权的均值。该图及对应的死亡降幅图
`screening_penalty_v6_d_reductions.png` 都在
$R_0^{\mathrm{base}}=1.1$ 到 $11$ 之间每隔 0.3 标记一个已保存的结果，每条曲线共 34 个点。
源数据保留全部 101 个点。彩色曲线对应 1%、2%、5% NPI-off 损失上限，黑色虚线是
最优参考分配的 0% 基准。累计感染图的共用图例位于第一面板右下方，死亡图的共用图例位于第三面板右上方。降幅定义为
`100 * (参考值 - 惩罚策略值) / 参考值`，纵轴为 `Reduction relative to reference (%)`。
终态、降幅和分配示例三张图使用相同的三个目标标题，基准均标为
`Optimal allocation (reference)`。
第四张使用扫参结果中 $R_0^{\mathrm{base}}=3$ 的分配，四个等宽外层 panel 依次为
`Optimal allocation (reference)`、`Screening allocation inequality`、
`Overall screening intensity` 和 `On-intervention cumulative infections`。
参考 panel 是一个全高的年龄组柱状图；后三个惩罚 panel
各自纵向排列 1%、2%、5% loss cap 的三个小柱状图。三个三图栈均略高于参考图，
以压缩上下页边距。每个柱状图均展示四个年龄组的 screening 强度，共用纵轴标为
`Age-specific screening (%)`。论文图整体宽高比为 4:1，不含柱顶数值；
每个外层 panel 的全部柱子统一使用一种颜色，四列之间用不同
颜色区分。
第五张也按这三个 penalty objective 分面板，比较各 loss cap 与无惩罚基准的
`Contact preference (pp)` 随 $R_0=1.1$--$11$ 的变化；退化的 $R_0=1$ 分配
保留在原数据中，但不在此图绘制。它使用保存的四组 screening 分配与匹配的 reciprocal 接触数据，
计算上述有正负值的接触偏好指标，不重新优化任何 penalty。
绘图程序要求 R0 sweep 与边界网格的零错误完整 receipt，并核对各输入身份与 hash。
manifest 将 sweep 单独记录为 `r0_sweep_source`，并在 `selection` 下分别保存边界、
终态、惩罚降幅、分配示例和 contact-preference 选择，写入
`analysis_pipeline/logs/penalty_v6_c/render_metadata.json`。

已归档的临时易感比例诊断原使用
`analysis_pipeline.script_tmp.plot_penalty_v6_c_susceptible_tolerances --dpi 480`。
它读取相同四个 $R_0=3$ 边界切面的全部40,804个网格点，保留撤控后累计感染量
相对保存的 penalty 参考值增加不超过1%、2%、5%的全部点，将撤控前 on-intervention
终态的总人口易感比例切面和全部合格点的八年龄组易感曲线画到
`figures/tmp/screening_penalty_v6_c_tolerance_susceptible_{slices,by_age}.png`。
表格和 receipt 使用 analysis 下的
`penalty_v6_c/slice_susceptible_tolerances_20261110/v1` 归属路径。
范围仅为四个已保存切面，不进行四维扫描或重新模拟动力学。

另行授权的全空间扫描入口为
`experiments.screening_boundary_grid.full_space`：使用相同 v6/R0=3 模型，
遍历四个年龄组全部 `101**4 = 104,060,401` 个1%步长配置，一次筛选三档相对损失上限。
结果与日志独立放在 `screening_boundary_grid/v6_r0_3_full_space_v1/`。
完整 held 依赖链为预检、并行扫描、硬校验、汇总、汇总校验；根据已观察到的
1920核用户限额，最多使用20个各96核的计算任务。
`full_space_client` 串行使用现有客户端，可在有界本地后台进程中跟进已接受的任务链，
校验并同步完整结果后，将年龄易感比例密度及总易感比例经验分布画到
`figures/tmp/screening_full_space_v6_r0_3_susceptible_{by_age,cdf}.png`。
密度按1个百分点分箱，纳入全部合格配置，不平滑或抽样；完整操作见复现说明。
本地绘图选项 `--distribution-view` 新增按年龄分组的小提琴图及总体易感比例填色密度图，
展示精确中位数和四分位数。两图纳入所有合格配置，分别按0.1及0.025个百分点经验分箱，
不做核平滑；新增临时图片的后缀为 `susceptible_age_distributions.png` 和
`susceptible_total_distribution.png`。
`--overall-view` 另外生成 `susceptible_overall.png`，用小提琴图比较三种容差下按人口权重
加权的整体易感比例，并标出精确中位数、四分位数和完整范围。
`experiments.screening_boundary_grid.matched_on_reference` 固定已有撤控后参考策略的精确
人口加权总强度，求解一个使 on-intervention 累计感染量最小的策略。
绘图选项 `--matched-on-reference` 在新增年龄图与整体图中同时显示两条参考，整体图明确标出断轴。
新策略需通过独立起点核对与严格重算；有限搜索一致性不代表数学上的全局最优证明。
`experiments.screening_boundary_grid.on_strength_grid` 还可取已验收的1%/2%/5%
撤控后损失容差集合的并集，在其总强度范围内等距选取包含两端点的10个强度，分别求
精确同总强度的 on-intervention 最优策略。结果和日志单独归属
`screening_boundary_grid/v6_r0_3_on_strength_grid_v1/`。已归档的绘图脚本
`analysis_pipeline.script_tmp.plot_on_strength_grid` 将8个年龄组及人口加权总体的撤控前
易感比例画到 `figures/tmp/screening_on_strength_grid_v6_r0_3_susceptible.png`。
同一绘图入口的 `--as-reference` 选项将这10个策略叠加到已验收的年龄与总体分布图中，
以紫色深浅表示强度，并保留原有撤控后参考。新增图像为 `figures/tmp/` 下的
`screening_full_space_v6_r0_3_susceptible_{age,overall}_with_strength_references.png`。

[固定强度筛查实验](docs/ReproducibleWorkflow.md#fixed-intensity-screening-tradeoff)
使用 v6 模型，在 $R_0=2,5,8$ 下评估针对累计感染和死亡的年龄分配。每组人口加权的
整体筛查强度取自各自已验收的撤控后参考策略。三张累计感染图位于
`figures/plots/npi_off_screening_v6_c/`，三张死亡图位于
`figures/plots/npi_off_screening_v6_d/`。各图比较干预期负担与撤控后新增负担，
颜色表示撤控时的有效再生数。六张默认正式图均使用与整体筛查强度图一致的
3.96 × 2.508 英寸画布，在 720 DPI 下为 2851 × 1805 像素。用 `--compact`
可另绘 300 DPI 的紧凑版。三张死亡图均为 648 × 480 像素，$R_0=2,5,8$ 的累计
感染图均为 1166 × 864 像素，高度与框架接触偏好图和终态图的高度之和一致。
紧凑图的文件名
以 `_compact.png` 结尾，
累计感染图写入 `figures/plots/framework_illustration/`，死亡图写入
`figures/plots/npi_off_screening_v6_d/`。

正式惩罚项绘图入口的 `--susceptible-by-age` 选项使用已验收的基准 $R_0=3$
全空间结果，绘制三种容差下各年龄组撤控前的易感比例分布，省略参考线。
输出为 `figures/plots/penalty_v6_c/screening_penalty_v6_c_susceptible_by_age.png`。
`--contact-preference-by-tolerance` 选项使用已保存的筛查分配和接触矩阵，
绘制同三组容差集合的 contact preference 分布。
输出为 `figures/plots/penalty_v6_c/screening_penalty_v6_c_contact_preference_by_tolerance.png`。
`--screening-intensity-by-tolerance` 选项绘制这三组策略按人口加权的整体筛查强度分布。
输出为 `figures/plots/penalty_v6_c/screening_penalty_v6_c_screening_intensity_by_tolerance.png`。
`--tolerance-distributions` 选项将三个分布合成一张图，并在各子图标出作为容差基准的撤控后最优策略。
图幅与终态图一致，为 7.2 × 2.5 英寸。输出为
`figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_distributions.png`。
`--final-size-by-tolerance` 选项在相同纵轴范围内比较同一批策略的干预期间和撤控后累计感染终态分布。
输出为 `figures/plots/penalty_v6_c/screening_penalty_v6_c_final_size_by_tolerance.png`。
`--tolerance-overview` 将年龄易感分布放在右侧。左侧上排依次为筛查分配不均等、
总体筛查强度、干预期间累计感染终态，下排依次为接触偏好、撤控后新增感染、
撤控后累计感染终态。各项指标按容差分组绘制小提琴图。
每个子图均标出已保存的最优策略。图幅与终态图一致，为 7.2 × 2.5 英寸。
输出为 `figures/plots/penalty_v6_c/screening_penalty_v6_c_tolerance_overview.png`。

分别绘制经过验证的单组终态网格与撤控情景：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_final_state_grid
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_withdrawal_example
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_single_group_r0_2_final_size_slice
```

两个绘图程序只读取各自的结果 CSV、metadata 和 validation receipt，不导入实验源代码；
分别写出 `figures/plots/resurgence_illustration/single_group_final_state_grid.png` 和
`figures/plots/resurgence_illustration/single_group_withdrawal_example.png`。后者在 0--600 天时间窗内叠加展示
干预后重开与无防控对照轨迹，横轴标为 `Time (days)`，干预区间标为
`NPI implementation`，保留 legend，去除标题、点注释与说明脚注。
R0=2 的两条终态切片曲线写入
`figures/plots/resurgence_illustration/single_group_r0_2_final_size_slice.png`。
三张画布在 300 DPI 下分别为 6.72×2.8 英寸（2016×840 像素）、
8/3×2.0 英寸（800×600 像素）和 3.0×2.3 英寸（900×690 像素）；此处后两张
按上文的撤控图、R0=2 切片图顺序列出。切片图和撤控图的累计感染纵轴标签均为单行。

只读取已验证结果、绘制对应的八年龄组统一接触缩放图：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_age_contact_scale_rebound
```

该入口在 `figures/plots/resurgence_illustration/` 分别新增 NPI-on/NPI-off
终态网格、`R0=2` contact-scale 切片以及有限日期解除 NPI/无 NPI 对照三张
`age_contact_scale_*.png`，不覆盖原单组图。

这些八年龄组图中，撤控曲线为红色，NPI 实施曲线为蓝色。撤控示例用较小字号的单行文字
标识已保存的 on-intervention 与 post-withdrawal 终态预测水平；两张 `R0=2` 切片分别用
灰色水平参考线标出各自的 uncontrolled 终态，并在图例中标为 `Uncontrolled`。
这些标注不显示数值。时间演化绘图先核对已保存的科学清单校验和、
绑定哈希的 CSV/元数据及零错误验收记录，再检查完整汇总。后续代码变化时，历史结果
仍保留其原记录中的源码身份。

使用同一份已验证的时间序列绘制中英文论文引入示意图：

```powershell
.\.conda-env\python.exe -m analysis_pipeline.scripts.plot_control_withdrawal_schematic
```

该图结合防控—撤控机制、已保存的累计感染曲线和三条条件退出策略，输出英文
`figures/control_withdrawal_schematic.{png,svg,pdf}` 和中文
`figures/control_withdrawal_schematic_zh.{png,svg,pdf}`；SVG 保留可编辑文字，PDF
保留矢量图形。示意图将已保存的天数除以 metadata 中记录的平均感染期，以保持归一化
时间轴；第一阶段终点为第 300 天，约等于 59.45 个平均感染期。策略分支是条件情景，
不是疫苗到达模型。

## 运行产物归属

| 领域 | 日志 | 输出 |
|---|---|---|
| 数据流程 | `data_pipeline/logs/` | `data_assets/` 中的科学数据 |
| 测试 | `tests/logs/` | `tests/` 下的 pytest 缓存和临时文件 |
| 探索流程 | `exploration_pipeline/logs/` | `exploration_pipeline/outputs/` |
| 正式分析 | `analysis_pipeline/logs/` | 可选衍生数据位于 `analysis_pipeline/outputs/`；最终精选图片位于 `figures/` |
| 正式实验 | 七个活动实验族在 `logs/` 下的版本化子树 | `outputs/` 下对应的版本化子树 |

活动绘图命令直接读取已经适合绘图的正式汇总表，因此不重复生成衍生表。保留的
进展报告图片和衍生分析产物仍是冻结历史记录。

全文共用的模型参数图和可编辑参数表位于
[`figures/plots/shared_model_parameters/`](figures/plots/shared_model_parameters/)。

## 文档地图

- [`docs/RepositoryStructure.md`](docs/RepositoryStructure.md)：Git 可见目录树、各文件夹职责、根级入口和产物流向的规范清单。
- [`docs/ProjectArchitecture.md`](docs/ProjectArchitecture.md)：当前详细架构、科学契约、数据流和 pipeline 职责。
- [`docs/ReproducibleWorkflow.md`](docs/ReproducibleWorkflow.md)：可执行命令和产物约定。
- [`docs/ServerSubmissionPolicy.md`](docs/ServerSubmissionPolicy.md)：强制执行的 BSCC 提交前检查、任务依赖、提交交接、监控、同步与计时核算规则。
- [`docs/ProjectHistory.md`](docs/ProjectHistory.md)：重要项目决策和已完成重构的时间记录。
- [`docs/DocumentationMaintenance.md`](docs/DocumentationMaintenance.md)：项目变化时必须同步更新哪些文档的规则。
- [`docs/LegacyFuncMigration.md`](docs/LegacyFuncMigration.md)：旧混合工具 API 到当前模块的映射。

`README.md` 和 `README.zh-CN.md` 只描述当前项目，不用于堆积历史。详细架构文档同样描述当前状态。历史决策写入 `docs/ProjectHistory.md`；已淘汰实现保存在由 Git 忽略的本地 `archive/` 中。

## 疫苗与过渡性筛查联合优化网格

独立的 `joint_vaccination_transition/v1` 实验对 v5/v6/v7、R0=2、5、8、11
及感染、死亡、YLL 三种目标，扫描各101个初始筛查强度和疫苗预算，共367,236个格点。
实验使用各目标对应的已有初始策略，在撤销过程中保留疫苗保护，并比较联合与顺序设计。
[实验指南](experiments/joint_vaccination_transition/README.md)说明五阶段服务器任务链、
仅同步结果的流程及临时图片目录 `figures/tmp/joint_vaccination_transition_v1/`。

隔离恢复配置为 `config/experiments/joint_vaccination_transition_v1_recovery1.json`，
对应的 `outputs/` 与 `logs/` 根目录均以 `v1_recovery1/` 结尾；原始 `v1` 文件保持不变。
恢复流程检查并复用有效数据行及检查点前缀，保留原始哈希和来源记录，仅补算缺失工作，
并在同步或绘图前重新通过完整校验链。

已明确诊断的纯校验修正使用独立的 `r1` 校验修订，保留生成清单、初始状态、
逐行结果和失败校验记录，并单独记录校验代码指纹；只重新执行逐行校验、汇总和
汇总校验。修订产物位于
`outputs/joint_vaccination_transition/v1_recovery1/validation_revisions/r1/`。
具体命令见实验指南；普通计算和预检不能使用校验代码例外。

当前 joint 的独立授权是 `v4_targeted`：从已验收 v2 种子重新计算缺失的
0/3/6 三个组合，并在33个成功 v3 组合（31个原分片加 c1 的9/15）中改进选定区域。
原 `v3_refinement` 尝试仍为 `user_abandoned`；全部成功及部分结果、检查点、
claim、回执、取消证据、日志和已有图片原样保留，不恢复旧作业，也不改写旧状态。
原 v3 从未取得完整36组合验收。

冻结的纯元数据计划为
`config/experiments/joint_vaccination_transition_v4_targeted.plan_v2.json`。
按已保存的策略跳变不小于0.2、正交一格邻域及分片12/16的明确区域，选出20,506个
数值格点；缺失三个组合按已存疫苗阈值预计包含12,964个数值格点，预检将对已验收
v2核实重算掩码。这些只是范围计数，不是耗时预测，也不说明每个选中点都有错误。
新增结果和日志仅使用现有根目录下的 `joint_vaccination_transition/v4_targeted`。
优化保持原科学目标并保留原候选，不平滑、不按图片观感选解。完整格点及汇总验收后，
才同步完整结果并生成新的临时图。新链已完成调度接受核查并释放：
`38517402 → 38517403[0-12]%13 → 38517404 → 38517405 → 38517406`，
共17个调度任务覆盖36个科学组合。全部17任务核对后，于2026-11-02 20:15:31 UTC
（北京时间11月3日04:15:31）释放预检。数值计算和完整科学验收尚未完成，当前没有
实测完成时间预测，不得再次提交或释放。服务器上正在运行的 sequential `v2_restart` 及其冻结输入保持不变。

经授权，`sync_to_server.ps1 -AdditiveManifest <request.json>` 可在 sequential 运行时，
核对其冻结输入后只添加哈希绑定的 v4 新文件，并在结束后再次核对；已有文件不覆盖。
普通整树同步仍保留活动队列保护。该新增路径的精确边界见服务器提交政策。

另按用户明确请求，已完成31个由 `sacct` 确认 `COMPLETED/0:0` 的原分片的复制、
核验和部分预览绘图，排除0/3/6/9/15；覆盖316,231格点，包括7个感染、12个死亡和
12个YLL组合。仅将白名单中的逐行结果、回执、来源记录及SLURM日志复制到新建的
`outputs/joint_vaccination_transition/v3_partial_preview_p1/` 和对应 `logs/` 子目录，
在 `figures/tmp/joint_vaccination_transition_v3_partial_p1/` 生成31张3024×1920像素
六面板预览。回执哈希、来源绑定及各选中分片已记录审计的覆盖和残差均经核验。
92份保全基线文件（80张旧图和12份结果/来源记录）保持不变。图片明确标注部分预览及
原来的“完整验收待完成”标签继续保留；该已放弃任务从未通过全网格验收。这份固定的31张图快照不增加已完成的c1替代片9/15。
另按请求，已完成相同31个组合的“先接种疫苗、再施加过渡期NPI”顺序策略预览，
在 `figures/tmp/joint_vaccination_transition_sequential_p1/` 生成31张3024×1920像素
六面板图，读取每格保留的v2顺序策略基准，不重新优化。六面板分别显示顺序策略负担、
相对联合策略的额外负担、顺序NPI强度、疫苗/NPI接触偏好和实际疫苗用量。
图中注明部分覆盖及继承的v2顺序基准，最低疫苗量线仅作共享参考。316,231格点的固定
疫苗检查全部通过，目标色标与p1联合图一致且无需扩展；3,230个p1输入文件、3份来源
记录及111张原有图片的哈希均未变。完整v3仍未验收，其联合策略审计不能用于证明
这些顺序策略的优化充分性。

## 先接种疫苗的顺序策略重启

当前授权的续算在独立 `v2_restart_repair0_12_r1` 目录修复第0、12组。
每组保留已验收的 B 疫苗分配，补做两轮包含原搜索端点的有限 C 局部优化
（`local_maxiter=800`），再独立复核整个 C 网格。最终按各自manifest合并33组原结果、
已完成的第24组修复及本次两组修复。新链共6个任务，两个计算作业并行；连同已通过的
前置作业，最终要求42个独立物理任务成功。详见[两组修复契约](docs/SequentialRepairPair.md)。
原失败、已取消的后处理作业、已有结果、固定代码及图片全部保留。
完整绘图要求真实的混合来源科学验收和调度状态通过；代码或软件测试本身不证明已提交
或已完成。本次用户要求的检查已通过全部42个物理任务的完成条件，包括第0/12组
及三个串行门。交付现已完成：3,889个验收文件已在本地，汇总逐行复核及绘图源检查
通过，36张未经平滑的3024×1920图片均已核对哈希和尺寸。验收状态为
`valid_with_warnings`，错误数为0。自动监控保持暂停。

完整6任务链已核验接受并释放：
`38551099 -> (38551100 [C0], 38551101 [C12]) -> 38551102 -> 38551103 -> 38551104`。
[完整释放回执](logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/submissions/submission_20261104T015732Z_131090.json)
保存真实提交记录。
[已完成的交付及成本记录](logs/sequential_vaccination_transition/v2_restart_repair0_12_r1/delivery_summary.json)
绑定传输、本地续办、最终汇总及36张图的闭合回执。正式36组汇总位于
`outputs/sequential_vaccination_transition/v2_restart_repair0_12_r1/summary.csv.gz`，
图片位于 `figures/tmp/sequential_vaccination_transition_v2_restart/`。
仅有的三份非空应用stderr属于保留的原始失败作业，已在本地续办前读完并说明；
旧部分预览继续单独保留。本次已完成运行不得重复准备manifest、提交/释放、打包/下载、
本地续办或绘图，自动监控继续暂停。

第16组斑块专项修复现按用户要求暂缓。最终同步和绘图继续使用原来已验收的
`v2_restart` 第16组（`v6`、R0=5、死亡目标），已有结果和图片保留原样。
只有用户以后明确要求，才恢复该专项修复。

保留的独立实现 `v2_restart_repair16_spots_r1` 仅处理第16组
（`v6`、R0=5、死亡目标）NPI图中的可见斑块，不改变第0/12组修复链。
它重算检测核心外扩一格后的精确区域：初始筛查索引44–66、疫苗预算索引13–36，
共552格。已验收B逐字节保持不变；宽邻域策略仅作为起点，两轮更强全局搜索、一轮
同步传播和全新的全局独立审计都只按死亡目标排序。只有fresh strict scaled死亡得分
改善超过 `1e-10` 才替换，否则保留原解；禁止平滑和按图形挑解。详见
[斑块修复契约](docs/SequentialRepair16Spots.md)。该独立结果只有经过后续明确的混合来源
验收，才能进入最终汇总。
完整释放链为
`38552244 -> 38552245[0-11] -> 38552246 -> 38552247[0-11] -> 38552248 -> 38552249[0-11] -> 38552250`。
全部40个物理任务、资源和依赖均已通过准入；单独的
[释放记录](logs/sequential_vaccination_transition/v2_restart_repair16_spots_r1/submissions/release_existing_38552244.json)
记录了Slurm数组父记录尚未展开时的 `%a` 保留值及一次性释放。释放后的预检因运行器
把绝对config/manifest参数与相对路径字面量比较而在科学计算前失败，39个依赖任务均未
启动即被取消，因此尚无斑块修复结果。失败链继续保留在已暂缓修复的handoff中。

当前 `sequential_vaccination_transition/v2_restart` 使用完整、已验收的v2来源网格：
36个profile/R0/objective组合，每组101×101，共367,236个格点。B仅按无NPI目标
改进疫苗分配并通过独立审计，随后C固定B的疫苗分配，只优化过渡期NPI。两轮传播、
一轮打磨和最多一次有条件救援保留未经平滑的策略及全部警告。严格重放、完整审计
起点、零数值失败以及不超过 `1e-6` 的scaled audit gap仍为硬门槛；有限搜索不证明
全局最优。

独立入口 `simple_run.py` 与配置
`config/experiments/sequential_vaccination_transition_v2_restart.json` 使用以下
原始调度依赖链，共40个任务；它不再作为本次两组修复的最终验收路径：

```text
preflight[1] -> compute[36] -> validate-cells[1] -> aggregate[1] -> validate-aggregate[1]
```

结果和日志分别归属
`{outputs,logs}/sequential_vaccination_transition/v2_restart/`。远程验收、同步后的
本地哈希及完整覆盖核验通过后，结果绘图器才会在
`figures/tmp/sequential_vaccination_transition_v2_restart/` 生成36张六面板PNG。
面板依次展示最终负担、相对原顺序策略的带符号改善、NPI强度、疫苗接触偏好、NPI
接触偏好及实际疫苗用量。相同目标使用统一色标，策略不做平滑。

按用户明确请求，可先复制逐一确认 `COMPLETED/0:0` 的组合，其他作业继续运行。
独立客户端 `partial_sync.py` 检查所选结果哈希、B/C审计记录、固定疫苗及完整坐标，
将快照存入 `{outputs,logs}/sequential_vaccination_transition/v2_restart_partial_p1/`。
专用绘图器在 `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p1/`
生成未经平滑、明确标注“部分预览”的图片。快照保留警告，不能代替完整运行验收或
最终36张图；详细搜索历史仍保存在服务器。

后续 `v2_restart_partial_p2` 快照对当前混合来源采用同一有限预览规则：33个原始
成功块加已验收的第24块修复结果。`partial_mixed_sync.py` 绑定两份manifest、两份
完整发布回执和已捕获的调度证据，并在本地核验34个完整101×101网格。p2专用绘图器
最初在 `figures/tmp/sequential_vaccination_transition_v2_restart_partial_p2/` 生成34张未经
平滑的图。第12组作业38551101成功后，其102个紧凑结果文件经独立哈希和10,201格点
检查，在同一目录增量加入一张 `v6`、R0=2累计感染图，形成明确标注的35/36预览。
这个保留的预览仍不包含第0组，也不替代上述已验收的完整36组结果和图；
详细修复历史仍保留在服务器。

选定的 `v6`、R0=2 p2展示图位于
`figures/plots/sequential_vaccination_transition_v6_r0_2/`。累计感染和死亡两张热图仅保留
原第1/4/5个子图，即最终负担、疫苗配置接触偏好和NPI配置接触偏好。配置偏好色标及Vmin
虚线保持原样；死亡负担色标改为0–350人/10万人，匹配本组最大值344.67，
不再沿用p2全部参数共用的1155.95上限。
两张受回执约束的 p2 源图及其绘图脚本保留在原路径，供来源校验。
另在初始筛查15%、疫苗预算10%的网格点，分别采用两种目标原有策略运行时间实例。
第300–400天在原NPI下接种；第400天完成后立即切换过渡NPI，同时一次引入
每10万人10人的感染，按各年龄组剩余易感人口比例分配。感染从易感者转入感染年龄为0
的队列，总人口、原感染历史和疫苗保护保持不变。两种方案都在第800天撤控，
第1000天结束观察；这些指定时点不要求达到终态。不增加接种后等待阶段，撤控时
不再引入感染，疫苗按90%有效率即时生效。参见
[复现说明](docs/ReproducibleWorkflow.md#selected-v6r02-sequential-presentation)。

同目录另有四张新增对照图，后缀为 `_rebound_comparison.png` 和
`_time_evolution_comparison.png`，原四张图保留。对照热图左侧将直接撤控和仅疫苗上下排列，
右侧将疫苗加过渡NPI及原有两项分配偏好三个面板放大后排成一行，第一张标明三张图共用的疫苗预算纵轴。
各色标标签之后留出更宽空白，使其明确归属于本面板，
上下页边距紧贴文字保留少量空白。
前两项结果来自已验收的零预算B和各网格点B结果。
时间对照分别在300天直接撤控，或300–400天接种后在400天撤控，并与原顺序方案比较；
三方案均在400天引入每10万人10人感染，观察至1000天。时间图的图例按两行三列展开，
横跨主图及右侧bar图上方；两种对照均用灰色，直接撤控为常规细点线，仅疫苗为虚线，
图例虚线保留完整等长线段。横向像素数严格匹配原图：
热图2845、累计感染时间图3907、死亡时间图3964。正式及分析数据和日志使用
`sequential_vaccination_transition/v6_r0_2_rebound_comparisons/v1/` 所属目录。

对照绘图脚本的 `--budget-slices-only` 选项读取已验收的网格，在同目录
新增两张 `_rebound_comparison_budget_slices.png`。两个对照在左侧上下排列。
中间为跨两行的组合措施终态热图。右侧的 $B=0,10,20$ 切片居中放在两张并排
的分配热图上方。整图在 240 DPI 下为 2845 × 953 像素，宽度与原对照图一致。
各切片使用已保存的 101 个网格点。图例以空心圆 $U_{\mathrm{crit}}(B)$
表示固定预算 $B$ 刚好达到仅接种
疫苗即可撤控的阈值时，对应的初始筛查强度。$B=0$ 的空心圆位于起始零需求
线段的右端。

本次用户授权重启替代尚未提交的顺序v1调度流程；其来源配方、数值核心和历史标定
证据继续保留，原packed48及资源发布程序已退休。现有joint结果和预览保持不变。
作业ID和完成状态以实际调度回执为准，不能由实现或测试通过推断。参见
[顺序实验指南](experiments/sequential_vaccination_transition/README.md)与
[服务器提交策略](docs/ServerSubmissionPolicy.md)。

## 疫苗与过渡NPI的时间演化实例

两种干预实例采用 `experiments.screening_transition_examples` 中已验收的
`run_day200` 疫苗数据和 `run_withdraw550_day700` NPI数据：`v6`、R0=3、初始人口加权
筛查强度25%。疫苗和NPI配置均直接采用原图策略，不重新
优化。疫苗路径从第200天开始，保留原NPI、分60天接种，第260天撤除NPI；无疫苗路径
从第200天切换为transitional NPI，在用户选定的第550天撤除。感染年龄历史连续保留，
不清零、不添加新感染种子；策略切换时，对现有感染队列替换有效感染时间分布。
疫苗CSV、八年龄组NPZ曲线及基线元数据和校验位于
`outputs/screening_transition_examples/v6_r0_3_initial25_day200_60d_r3/`，执行记录位于对应的
根目录 `logs/` 下。只读结果绘图命令
`analysis_pipeline.scripts.plot_screening_transition_cumulative_windows` 在
`figures/plots/vaccination_and_transitional_npi_screening_v6_c/` 增加两张图，
图片哈希记录于 `analysis_pipeline/logs/screening_transition_examples/`。
此前30天接种、终态分阶段的实例仍保留在 `v6_r0_3_initial25/`。
`experiments.screening_transition_examples.check_withdraw500` 单独核验第500天提前
撤除过渡NPI，其保留的比较结果位于
`outputs/screening_transition_examples/v6_r0_3_initial25_withdraw500_check/`，
并保留第700天撤除的基线。当前NPI数据位于
`outputs/screening_transition_examples/v6_r0_3_initial25_withdraw550_day700/`。
当前时间图使用线性时间轴展示累计感染曲线：疫苗图到第400天，过渡NPI图到第700天，
直接撤除图到第500天。三图上方为时间曲线，下方为独立的年龄配置柱状子图，
分别展示疫苗、过渡筛查和初始筛查；统一采用同目录单幅图的1344×1152像素、720 dpi规格。
柱高为原策略记录的比例乘100%，不重新归一化为总和100%。
这些是展示/计算窗口端点，不标作渐近终态。疫苗仍按配置的90%有效率即时增加保护，
尚未加入疫苗延迟生效。
当前绘图文件夹保留原有9张策略图，以及3张已加粗并显示阶段图例的累计感染时间曲线。
仅6张过时的时间演化版本及其路径/哈希清单保存在累计曲线分析日志的
`retired_figures/` 中；非时间演化图仍保留在原位置。
直接撤除对照由 `experiments.screening_transition_examples.run_direct_withdraw200_day700`
先计算：相同初始NPI到第200天，随后不接种疫苗、不实施过渡NPI，演化到第700天。
验收后的CSV/NPZ数据位于
`outputs/screening_transition_examples/v6_r0_3_initial25_direct_withdraw200_day700/`。
`analysis_pipeline.scripts.plot_screening_direct_withdrawal` 检查这些已保存的数据后，
在同一绘图目录新增第三张时间曲线。直接撤除图及其绘图CSV截到第500天，
已验收的第700天完整模拟数据仍保留。
参见[复现命令](docs/ReproducibleWorkflow.md#vaccination-and-transitional-npi-time-examples)。
