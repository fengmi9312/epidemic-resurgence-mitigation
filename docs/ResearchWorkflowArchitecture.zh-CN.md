# 科研工作流架构

本项目采用“领域自行管理运行产物”的结构。科学模型和可复用计算位于 `src/`，配置位于 `config/`，Snakemake 入口位于根目录 `Snakefile` 和 `workflow/rules/`。

## 当前目录职责

```text
config/
  experiments/          正式实验配置
  preprocessing/        数据预处理配置
data_assets/           原始和预处理科学数据
data_pipeline/
  acquisition/         数据获取
  preprocessing/       数据预处理
  validation/          数据产品验证
  logs/                数据流程日志
tests/
  logs/                pytest 文件日志
exploration_pipeline/
  prototypes/          探索和诊断程序
  logs/                探索流程执行日志
  outputs/             探索流程结果
analysis_pipeline/
  scripts/             正式结果分析与确定性绘图代码
  logs/                分析日志与绘图缓存
  outputs/             必要时生成的衍生画图数据
experiments/
  first_opt_dynamics/   fixed-first continuation 实验与 SLURM launcher
  first_opt_screening_dynamics/ fixed-first screening continuation 实验与 SLURM launcher
  free_screening_dynamics/ 独立 303-cell 本地 screening 实验
  second_opt_dynamics/  fixed-total second-final 实验与 SLURM launcher
  second_opt_screening_dynamics/ fixed-total screening second-final 实验与 SLURM launcher
  second_wave_dynamics/ 独立 303-cell 本地实验
  single_group_rebound_dynamics/ 无优化器的 10,201 点单组 SIR 撤控基准实验
logs/                   正式实验与调度日志根目录
outputs/                正式实验结果与 provenance 根目录
figures/                最终精选图片与冻结报告图片
src/                   可复用科学代码
workflow/              Snakemake 规则和 profile
docs/                  架构与复现文档
```

六个年龄结构正式实验族包括两个独立的本地研究 `second_wave_dynamics/v1` 和
`free_screening_dynamics/{v5,v6,v7}`，以及分阶段生产的 `first_opt_dynamics/v2`、
`second_opt_dynamics/v1`、`first_opt_screening_dynamics/{v5,v6,v7}` 和
`second_opt_screening_dynamics/{v5,v6,v7}`；第七个正式实验族
`single_group_rebound_dynamics` 是一个采用代码内固定参数、并将网格与撤控情景
拆成独立 runner 的本地单组机制基准；它只保留一个无版本号的当前结果/日志树。
各年龄结构实验版本仍拥有对应的根级结果/日志树。当前已有一个
只读的正式结果分析入口，把两套已验证的 fixed-total 聚合结果组合成
first-opt/second-opt 对比与 continuation 图；探索产物仍归探索 pipeline 所有。项目不维护
独立的 smoke-test 包、配置层、工作流目标或输出树。

## 管理约定

- 数据：代码放在 `data_pipeline/`，数据产品放在 `data_assets/`，日志放在
  `data_pipeline/logs/`。年龄—地区 loader 只接受完整的 v3/schema-3.0 八年龄组
  产品，不再有独立 smoke 产品或旧 schema-v2 工作流分支。
- 软件测试：pytest 用例和日志分别位于 `tests/` 与 `tests/logs/`。
- 探索流程：程序位于 `exploration_pipeline/prototypes/`，结果和日志分别位于 `exploration_pipeline/outputs/` 与 `exploration_pipeline/logs/`。
- 分析流程：正式结果分析代码位于 `analysis_pipeline/scripts/`；活动 fixed-total
  对比 heatmap 入口直接读取两份已验证汇总。必要的衍生画图数据和日志保留在该 pipeline，
  最终图片放入 `figures/`。
- 正式实验：六个年龄结构美国研究都把编排放入 `experiments/`、声明参数放入
  `config/experiments/`，并分别拥有根级 `outputs/` 与 `logs/` 子树；四个完整
  fixed-total 研究拥有活动的调度 launcher，可复用逻辑仍位于 `src/`。
- Provenance：`run_metadata.json` 与其描述的结果放在同一输出树中，不建立根级 provenance 目录。

## 验证层次

快速、确定的软件正确性检查属于 pytest。小规模科学运行使用普通、明确命名的
prototype 参数，或显式选择正式实验的 objective/R0，不构造独立测试层。交互式
closure 探索属于 `exploration_pipeline/`，系统性正式计算属于 `experiments/`；
正式结果分析作为独立的只读阶段位于 `analysis_pipeline/`。

## 模型、Closure、Screening 策略与终态计算

公共模型 API 包含两个并列的具体类：`AgeRegionClosureModel` 和
`AgeRegionScreeningModel`。两者选择同一类年龄接触地区，并共享四场所接触、人口、
传播尺度 `k`、生存率、预接种和动力学契约。每个模型组装四个聚焦 mixin：接触、
一个控制、预接种和动力学。控制接口互斥：只有 closure 模型按固定顺序 `home`、
`school`、`work`、`other` 公开四个场所控制，只有 screening 模型公开四个策略年龄段的
筛查强度。模型状态固定使用八个年龄组；screening 的策略组为 `0-19`、`20-39`、
`40-59`、`60+`，并通过 `[0, 0, 1, 1, 2, 2, 3, 3]` 固定展开到按 `0-9`、
`10-19`、……、`60-69`、`70+` 排列的八组。预接种不采用
这四个策略组，仍是八维模型年龄分配。具体类负责初始化与跨能力协调；不使用通用配置总线、helper/accessor mixin
或字符串参数访问器。Closure 模型构造

\[
M(c)=\sum_s(1-c_s)M^{(s)}.
\]

两个模型都公开可复用的预接种能力；它只允许一次改变模型状态，并采用 susceptible-targeted coverage
equivalent：`S_after = S_before - efficacy * coverage_equivalent`，各年龄组上界为
`min(1, S_before / efficacy)`。它记录 coverage equivalent、效力和受保护人群，并通过
`epidemic_total` 让终态转换自动使用仍参与疫情动力学的人口。
`src.prevaccination` 还提供六个直接计算函数以及 fixed-supply/Rt-target 问题构造
函数。问题构造器要求归一化人口权重，独立总量函数也接受人口计数，不可达的 Rt
  目标会在优化前报错。两个 fixed-first continuation 正式研究使用该能力；
  两个 303-cell 研究不使用。

保留的 closure 探索保持 home 开放，只优化 `[0, 1]` 内的 school、work 和 other。
Closure 总量是人口加权、归一化的非 home 接触删除量，不是三个控制值的
简单相加。固定总量问题施加精确等式；free 和 buffer 问题搜索完整物理
盒约束。

构造 `AgeRegionScreeningModel` 时必须提供 `srv_screening_unit`；它可以是一条共享时间
曲线或四条策略组曲线，四条曲线按上述映射展开至八个模型年龄组。`screening_rates`
是可选的四维向量，默认为零，且每个强度必须位于 `[0, 1]`。该模型的 screening
作用于有效传染期。单位强度下，展开后的 `q_i(tau)` 表示模型年龄组 `i` 的感染者到
感染年龄 `tau` 时仍未被发现或未被有效隔离的概率；策略组强度产生
`q_i(tau) ** nu_{b(i)}`。该因子乘到模型的未筛查移除生存率和传染性核上，因此
screening 改变有效传染性，但不改变接触矩阵或传播矩阵。实时模型只能在
`current_step == 0` 时设置或清除 screening；终态分隔的 screening 阶段使用无状态
`effective_infectiousness_for_screening` 和显式 zero-memory 项。`screening_total` 是四个
策略强度展开到八组后按归一化八组人口权重计算的均值，不是四个变量的简单平均。
三个活动 screening 实验族都使用这套四维模型和 shape 为 3 的单位强度生存曲线
`q(tau) = exp[-(tau / scale)^3]`（`tau` 以天为单位）。三套对齐版本为：`v5`
对应有效传播力降低 90%、scale `2.6153859309891234` 天；`v6` 对应降低 80%、
scale `3.477820939284191` 天；`v7` 对应降低 70%、scale
`4.198179362913628` 天。它们都是聚焦实验，不会恢复已退役的通用 screening
问题框架。更早的正式 screening 配置与产物已归档，不再是当前输入或可复现选择器。

数值实现直接对应各自的小规模策略几何。`src/optimizers/search.py` 负责重复差分进化、
SLSQP、确定性种子、严格重算和重复一致性；`src/optimizers/closure.py` 从可选
incumbent、均匀点、精确平面—立方体交点、相邻多边形边中点及其可行邻点生成
确定性且不重复的固定总量起点；`src/optimizers/screening.py` 校验四个正的策略组
权重，并从可选 incumbent、均匀策略、全部超平面—四维立方体顶点和确定性凸组合
生成固定总量起点。Free 搜索没有 slack 变量；fixed 搜索只增加
`weights @ policy == total` 这一条等式。

Closure 模型的 zero-control 状态和 screening 模型的 zero-rate 状态分别是各自的
开放基线；共享输入相同时，两者描述相同的无控制动力学，不再设第三个开放模型 API。
年龄定向 distancing 以及过时的通用模型和 loader 均不属于活动源码、测试、配置或
工作流。Screening 和预接种是两个并列模型中的明确聚焦能力；其归档前身不是活动
依赖。保留的历史报告产物是冻结记录，不是活动工作流输入。

终态预测通过显式 `EpidemicState` 和逐阶段 `FinalStateParameters` 分离人口
状态与传播环境。每个阶段接收完整参数对象；活动 closure 映射只替换传播矩阵，
保留有效传染性，并仅在第一个受控阶段保留活跃感染记忆。重开阶段从
`AgeRegionClosureModel` 的 zero-closure 状态重建开放参数，并将跨终态阶段的
感染记忆设为零。Closure 问题负责构造科学参数，数值优化后端不包含疾病或
策略语义。

## 正式实验状态

六个年龄结构研究共享声明的美国输入和可复用代码，但坐标、编排和产物树彼此独立。
额外的无版本号 `single_group_rebound_dynamics` 实验只隔离 SIR 撤控机制，因此不使用
年龄结构输入或优化器。`run_grid` 独立写出 10,201 点终态网格及其 metadata/validation
receipt，`run_withdrawal_example` 独立写出 `R0=2`、`u=0.4` 的时间序列及其 receipt，
两者日志分离，但都直接写入该实验的当前结果/日志根目录。该情景在固定 `t=60` 从
真实状态撤控：累计感染比例为 `0.321164844`，感染比例为 `1.904984e-5`，重开时
`Rt=1.357670`。这个值是撤控时累计量（第一阶段端点），不是严格渐近 first-final；
若继续维持防控，其渐近 first-final 为 `0.321248518`。重开后感染比例在
`t=84.456478` 达峰值 `0.0259691`，累计感染随后趋近 second-final `0.644321895`，
撤控后新增 `0.323157051`（32.3157 个百分点）。同一 CSV 是以 `scenario` 为键的
长表，其中 `controlled_then_reopened` 有 1,562 行，`no_control` 有 435 行。无防控
对照保持相同 `R0=2` 与初始感染、全程 `u=0`，感染比例在 `t=6.053266` 达峰值
`0.1544274`，并在 `t=43.327271` 到达累计终态 `0.797495443`；它比干预后重开情景
高 `0.153173548`。两个独立分析入口仅读取对应结果文件，撤控情景图从这一份长表
叠加两条累计感染曲线。

### Free-second/matched-first 研究

独立的本地研究使用美国 M49 代码 840、Prem reciprocal 接触矩阵、WPP 2019
数据集中的 2015 年人口、Levin IFR 和 WHO 2019 期望寿命/YLL 权重。实验对
`R0 = 1.0, 1.1, ..., 11.0` 共 101 个值以及累计感染、死亡和 YLL 三个目标形成
303 个 cell。每个 cell 先以三次 DE 加 SLSQP 严格精修求 free second-opt，再在
其 closure 总量下用最多八个可行起点的等式约束 SLSQP 求 first-opt，并严格复算
两套策略在第一终态和重开后第二终态的结果。

如果 matched first-opt 的第二目标优于初始 free 结果且超过配置容差，说明初始搜索
遗漏了该总量平面上的更好方向。此时保持加权 closure 总量不变，把 matched 策略
作为第一个可行起点，在同一平面上用最多八个等式约束 SLSQP 起点最小化
second-final。初始搜索与精修的诊断合并后再执行最终 QC；该条件兜底只精修分配，
不会重跑 DE，也不会重新选择总量。

每个目标的一致性阈值都是一个美国总量的自然绝对单位，即 1 个感染、1 个预期
死亡或 1 个 YLL；运行时按美国总人口转换成优化器使用的归一化尺度。初始 free
方法记录为 `repeated_de_then_slsqp`；触发兜底时记录为
`repeated_de_then_slsqp_with_fixed_total_crosscheck`，DE 重复次数单独记录。搜索
不一致或某阶段所有数值 run 都报告错误时进入 cell QC。303 个 cell 齐全且全部
通过 QC 才记为 `complete`，否则记为 `complete_with_warnings`。

`experiments.second_wave_dynamics.run` 管理进程并行、可恢复的原子 cell JSON、
303 行 summary、9,696 行年龄分布表、日志以及代码/配置/输入/运行环境 provenance。
`experiments.second_wave_dynamics.validation` 重新加载声明输入、严格复算每个已保存
策略并比较重新生成的聚合表内容，最终写入 `valid` 或
`valid_with_warnings`。结果和日志分别位于 `outputs/second_wave_dynamics/v1/` 与
`logs/second_wave_dynamics/v1/`。

### Free-screening second-opt 研究

独立的本地 `free_screening_dynamics/{v5,v6,v7}` 由对应的版本化配置声明。它们使用与本地 free-closure
研究相同的美国 reciprocal 接触、WPP 2019 数据集中的 2015 年人口、Levin IFR、
WHO 2019 期望寿命/YLL 权重、101 个 R0 和三个目标，每档形成 303 个 cell，并分别
使用上文声明的 90%、80% 和 70% 校准曲线。

每个 cell 在四个 `[0, 1]` screening 强度（`0-19`、`20-39`、`40-59`、`60+`）上
最小化绝对累计 second-final。第一阶段施加 screening，第二阶段开始前完全撤销，
阶段参数显式采用 zero infection-age memory。独立的 matched-total 搜索在 second-opt
选定的人口加权 screening 总量下最小化 first-final，并在两个终态上复算两种策略。
Matched 策略也用于同总量交叉检查；必要时在不重新选择总量的前提下触发 fixed-total
second-opt 精修。

`experiments.free_screening_dynamics.run` 负责本地进程并行、可恢复原子 cell JSON、
303 行 summary、9,696 行两策略/两阶段/八年龄组长表、日志和 provenance，并保存
感染、死亡、YLL 的归一化与美国绝对量。
`experiments.free_screening_dynamics.validation` 严格复算声明策略并检查完整聚合内容，
然后写出验证 receipt。结果和日志分别位于 `outputs/free_screening_dynamics/{v5,v6,v7}/`
与对应 `logs/` 树。实验本身不画图，仅在本地运行，没有 Snakemake target 或
SLURM launcher。每档使用独立结果树；归档版本不是活动选择器。

### Fixed-total second-opt screening 研究

`second_opt_screening_dynamics/{v5,v6,v7}` 的每档都将三个目标、同样的 101 个 R0 与 101 个精确
人口加权 screening 总量交叉，形成 30,603 个坐标。每个 cell 在四个 `[0, 1]`
策略组强度和选定总量约束下，最小化 screening 完全撤销后的累计 second-final；
第一终态、重开第二终态和八年龄组分布保存为可恢复 gzip shard。

硬 cell 验证通过后才聚合为 30,603 行 summary 和 489,648 行 pathway/phase/age 长表。
其调度驻留图为可配置整节点计算 array（默认 20 元素）→ cell 验证 → 聚合 → 聚合验证。结果和
日志分别位于 `outputs/second_opt_screening_dynamics/{v5,v6,v7}/` 与对应 `logs/`
树。每档四节点 DAG 以硬验证保护；完全验证的输出子树才同步到相同本地路径。
归档产物不能作为活动版本的续跑输入。

### Fixed-total first-opt screening continuation 研究

`first_opt_screening_dynamics/{v5,v6,v7}` 的每档都将同样的三个目标、101 个 R0 与 101 个精确
screening 总量交叉，形成 30,603 个坐标。`fixed` 阶段在每个总量下最小化
first-final。依赖它的 continuation 阶段从该终态分别搜索 efficacy 为 `0.9`、满足
`Rt <= 0.999999` 的最小 susceptible-targeted vaccination coverage equivalent，
以及在完全撤销后评估 third-final 之前施加的临时 screening buffer。

Fixed 和 continuation 硬验证通过后才聚合为 30,603 行 summary 和 1,224,120 行
pathway/phase/age 长表。其调度驻留图使用数量相同的可配置 fixed 与 continuation
array（默认各 20 元素）→ 对应硬验证 → 聚合 → 聚合验证。结果和日志分别位于
`outputs/first_opt_screening_dynamics/{v5,v6,v7}/` 与对应 `logs/` 树。每档六节点
DAG 以硬验证保护；完全验证的输出子树才同步到相同本地路径。归档聚合和图片不是活动输入。

协调运行会一次提交全部六个版本化 DAG。每档 first-opt 的 chunk count 为 4，
每档 second-opt 为 1，总计占用 48 个提交槽，并发上限为 15 个整节点 / 1,440
CPU 核，符合已检查的 `MaxSubmit=50` 与 `GrpCPU=1920`；提交前仍须重新检查配额和
活动分区。自动完成的含义是：全部硬门通过、各版本结果树同步到本地相同路径、六份
本地验证 receipt 被接受，并完成 v5--v7 绘图；仅提交作业不算完成。

### Fixed-total second-opt 研究

`second_opt_dynamics/v1` 将三个目标、同样的 101 个 R0 与 101 个精确加权 closure
总量交叉，形成 30,603 个坐标。每个 cell 在
`resource_weights @ closure == target_total` 下最小化完全重开后的累计 second-final。
两个端点总量直接计算唯一策略；内部总量用最多 32 个确定性可行 SLSQP 起点并严格
重算。结果记录 school/work/other 分配、first-final 与累计 second-final 的全部目标
总量和八年龄组分布。

Cell 以每个最多 64 个坐标的可恢复 gzip shard 保存。严格 replay 验证通过后，才聚合
为 30,603 行 summary 与 489,648 行阶段/年龄长表。Restart 未一致时保留 warning 与
best-found 可行策略；可行性、科学内容、身份或 provenance 硬错误会阻断依赖链。
结果和日志分别位于 `outputs/second_opt_dynamics/v1/` 与
`logs/second_opt_dynamics/v1/`。

其 BSCC 图为 20 元素整节点计算 array → cell 验证 → 聚合 → 聚合验证。每个
`v6_384` 元素使用 96 核，20 个并行元素正好使用声明的 1,920 核账户额度。仅当所有
任务成功且最终验证无硬错误后，才把结果回传到相同本地路径。

### Fixed-total first-opt continuation 研究

`first_opt_dynamics/v2` 将三个目标、同样的 101 个 R0 值以及
`0.00, 0.01, ..., 1.00` 共 101 个精确加权 closure 总量交叉，形成 30,603 个
坐标。`fixed` 阶段用最多 32 个起点覆盖完整的三控制可行多边形基础点及其指定
邻域，在每个总量下最小化 first-final；restart disagreement 仍是硬错误。它记录
first-final 与开放 second-final。依赖它的 `continuation` 阶段从 fixed 终态分别搜索 efficacy 为 `0.9`、
满足 `Rt <= 0.999999` 的最小人口加权 susceptible-targeted coverage equivalent，
以及撤销后 third-final 最低的 best-found 临时 buffer closure。预接种记录分年龄
coverage equivalent 和 second-final；buffer 记录 closure 分配、受控 second-final
和重开 third-final。在主目标距 best-found 值不超过 1 个相应自然绝对单位的谷底内，
二级搜索再寻找加权 buffer 总量最小的策略。最终 selection agreement 同时要求主
搜索与谷底内二级搜索一致；任一未一致时保留 warning 和 best-found 策略，不构成
全局最优证明。
Buffer 最小总量二级搜索单独限制为 16 个起点，vaccination 保持独立的 12 起点配置。

两个阶段都序列化为每个最多 64 个 cell 的确定性 gzip shard。每个计算阶段之后
必须通过硬验证才可进入下一阶段或聚合，并分别写出 `fixed_validation.json` 和
`continuation_validation.json`。聚合契约为 `outputs/first_opt_dynamics/v2/` 下的
30,603 行 `summary.csv.gz`、1,224,120 行 `age_distributions.csv.gz`、
`run_metadata.json` 和 `validation.json`；receipt 和调度日志位于
`logs/first_opt_dynamics/v2/`。后续终态都是绝对累计量，本实验不画图。

聚合中的预接种量命名为 `total_coverage_equivalent` 和
`equivalent_dose_count`；后者只是本模型中的等效剂量数，不是真实接种人数。
Shard 兼容性使用同时绑定实际共享 model 依赖与 Python、NumPy、SciPy 版本的代码
digest。

BSCC 调度图为：20 元素 fixed 计算 array → fixed 硬验证 → 20 元素 continuation
计算 array → continuation 硬验证 → 聚合 → 聚合验证。每个计算元素占用一个
`v6_384` 节点、96 核和 `--mem=375G`。代码树通过 `sync_to_server.ps1` 部署；只有
全部任务成功且聚合验证通过的结果子树才回传至相同本地路径。

根目录 `Snakefile` 仍只负责数据产品。正式结果 heatmap 入口是独立只读命令，
不是 Snakemake target。快速软件验证仍属于 pytest；小规模科学运行通过明确的
objective/R0/total 选择参数完成，不新增 smoke 层。

## 探索、分析与测试契约

活动探索程序只研究 closure，位于 `exploration_pipeline/prototypes/`；其结果
与日志分别写入 `exploration_pipeline/outputs/` 和
`exploration_pipeline/logs/`。可复用逻辑应进入 `src/`；只有明确晋级时，才
同时增加正式参数、编排、验证和 provenance。

当前正式结果分析入口是
`analysis_pipeline/scripts/plot_first_opt_dynamics_heatmaps.py`。它验证并只读
`outputs/first_opt_dynamics/v2/summary.csv.gz` 与
`outputs/second_opt_dynamics/v1/summary.csv.gz`，要求两者的 fixed-total 网格完全
一致，不修改正式结果也不重新运行优化器，然后把累计感染、死亡和 YLL 三组八面板
heatmap 合成图写入 `figures/`。两份正式汇总表已经适合绘图，因此该命令不重复生成
分析表；其他分析仅在确有需要时将衍生数据与 manifest 写入
`analysis_pipeline/outputs/`，日志写入 `analysis_pipeline/logs/`。最终精选图片仍位于
`figures/`。历史进展报告及其图片或衍生分析产物保持冻结，不由活动工作流重新生成。

两个 screening 分析入口同样只读。Fixed-total 命令只接受 `screening_v5`、
`screening_v6` 或 `screening_v7`；每个选择器先验证同版本的 first-opt/second-opt
聚合对，再生成累计感染、死亡、YLL 三张八面板 heatmap。Free-screening 命令只接受
`--screening-version v5`、`v6` 或 `v7`，每档生成一张四面板 R0 对比图。因此活动
screening 合同合计生成 9 张 fixed-total 图和 3 张 free-screening 图，共 12 张；
归档版本既不是可复现选择器，也不是这些命令的输入。

pytest 用例位于 `tests/`，负责快速、确定的软件验证。模型测试验证两个并列公共模型、
控制接口互斥、closure 参数映射、screening 生存率与输入校验、未筛查动力学的精确恢复、closure/screening
机制分离、预接种状态变换和 `epidemic_total` 守恒；通用终态层验证显式状态/阶段
对象和跨终态重开时的 zero-memory 契约；优化器测试单独覆盖严格重算、确定性
种子、重复搜索、三控制 closure 与四控制 screening 的固定总量可行性和预接种
问题构造。正式实验测试使用小型替代数据覆盖七个实验族的全部活动版本契约、美国目标权重、年龄
分布公式、两套 free-second/matched-first
顺序、fixed/continuation 语义、压缩 shard、硬验证和聚合序列化；完整科学输出由
各自实验 validator 验证。延迟加载的 Torch 分支仍
作为兼容路径保留，但不是另一套正式工作流。
