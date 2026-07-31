# 第二波疫情控制动力学项目

[English README](README.md)

本仓库是一个研究第一波非药物干预（NPI）、重新开放、筛查、疫苗接种和缓冲干预如何影响后续疫情负担的可复现科研项目。当前实现将年龄结构接触数据、非马尔可夫 SIR 动力学、多阶段终态预测和约束策略优化组合在同一工作流中。

## 当前状态

项目目前包含：

- 年龄接触、年龄人口、感染致死率（IFR）以及 2019 年期望寿命/YLL 权重的可复现下载、预处理和验证流程；
- 位于 `src/` 中的疫情模型、终态预测、干预和优化代码；
- 开放基线模型之外恰好两类活动 NPI：特定地区的分场所年龄接触 closure，以及分年龄组 screening；
- 用于可复用软件和重点科学契约的 pytest 测试；
- 位于 `notebooks/validation/` 的探索与验证研究；
- 为未来正式实验预留、按领域管理的日志和输出目录。

正式实验尚未从 notebook 提升到 `experiments/`。项目不再设活动的根级 `scripts/` 层，也不存在独立的 smoke-test 包或工作流层。

## 科学范围

开放基线是非马尔可夫 `nm_sir` 模型。当前保留的受控模型为：

- `nm_sir_age_region_closure`：选择一个地区，对 home、school、work 和 other 四个年龄接触矩阵施加控制；
- `nm_sir_age_region_screening`：在复用同一年龄接触数据契约的同时，施加分年龄组筛查和有效隔离。

无状态终态层支持由终态分隔的多阶段干预，包括受控第一波、疫苗或缓冲阶段以及完全重新开放。当前分析比较感染人数、死亡人数和寿命损失年（YLL），优化问题与数值求解后端保持分离。

## 活动数据产品

| 数据产品 | 来源 | 活动输出 |
|---|---|---|
| 年龄接触与人口 | Prem 等（2017）分场所接触矩阵和 WPP 2019 分年龄人口 | `data_assets/processed/age_region_mixing_inputs/` |
| 感染致死率 | Levin 等（2020）全文 XML 与其年龄元回归 | `data_assets/processed/infection_fatality_rate/` |
| 期望寿命与 YLL | WHO 2019、台湾内政部、香港政府统计处、WPP 人口及处理后的 IFR | `data_assets/processed/life_expectancy/` |

活动的年龄—地区数据目录包含 150 个完成对齐的地区。当前 v3 契约把原始年龄组聚合成八组，同时保留四类接触场所，以及 published-derived 和 population-reciprocal 两种接触矩阵版本。raw 和 processed 数据均为生成产物，由 Git 忽略，不应手工修改。

在线下载被有意排除在默认 Snakemake DAG 之外。下载程序发布带哈希和 provenance 的固定原始快照；预处理只消费这些快照，不会静默覆盖已有数据。

## 项目结构

```text
Containment-of-Second-Wave-Dynamics/
├── config/                    项目及预处理配置
│   └── preprocessing/         年龄接触/人口、IFR、期望寿命/YLL 配置
├── data_assets/               Git 忽略的 raw 与 processed 科学数据
├── data_pipeline/
│   ├── acquisition/           显式执行的外部数据下载入口
│   ├── preprocessing/         确定性数据构建程序
│   ├── validation/            独立数据产品验证器
│   └── logs/                  数据流程日志
├── docs/                      架构、复现、历史和文档维护规则
├── environment_setup/         固定的本地与服务器分析环境清单
├── experiments/
│   ├── logs/                  正式实验及调度日志
│   └── outputs/               正式实验结果与运行 provenance
├── figures/                   预留的精选图件目录，目前为空
├── manuscript/                论文正文与补充材料
├── notebooks/
│   ├── validation/            探索和诊断研究程序
│   ├── logs/                  notebook 执行日志
│   └── outputs/               notebook 自有结果
├── reports/                   人工编写的进展报告
├── src/
│   ├── age_region_closure/    closure 计算与优化问题构造
│   ├── data_loaders/          科学数据契约加载器
│   ├── epidemiology/          无状态流行病学计算
│   ├── final_state/           多阶段终态预测
│   ├── models/                开放、closure 和 screening 状态模型
│   ├── optimizers/            优化问题契约与数值后端
│   ├── prevaccination/        预接种计算与优化问题
│   ├── screening/             screening 计算与优化问题
│   └── support/               通用数值与辅助代码
├── tests/                     pytest 用例、日志、缓存和临时文件
├── workflow/                  Snakemake 规则与执行 profile
├── AGENTS.md                  Codex 必须遵守的项目操作规则
├── Snakefile                  活动数据产品工作流入口
└── pytest.ini                 测试及测试产物配置
```

历史实现和历史数据快照保存在本地 `archive/` 下。该目录被 Git 忽略，不是 import 来源，也不是活动工作流层。原来的通用 `scripts/` 目录已归档到 `archive/scripts_20260801/`。

仓库根目录不得重新建立共享的 `logs/`、`outputs/`、`scripts/` 或 `smoke_tests/`。运行产物必须归属于产生它的领域。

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

## 复现数据工作流

raw 数据不存在时，显式执行下载：

```powershell
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_age_region_inputs
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_infection_fatality_rate
.\.conda-env\python.exe -m data_pipeline.acquisition.acquire_life_expectancy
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

pytest 日志、临时文件和缓存都写在 `tests/` 下。快速软件检查属于 pytest；小规模科学运行应使用明确命名的普通 notebook 或实验参数，而不是另建 smoke-test 框架。

## Notebooks 与正式实验

`notebooks/validation/` 保存活动的探索和诊断研究。结果与执行日志必须分别写入 `notebooks/outputs/` 和 `notebooks/logs/`。可复用逻辑应提升到 `src/`，参数进入 `config/`，可复现调度进入 Snakemake。

正式研究属于 `experiments/`；其结果、解析后的参数、运行元数据和调度日志分别进入 `experiments/outputs/` 与 `experiments/logs/`。项目目前还没有正式实验入口。

## 运行产物归属

| 领域 | 日志 | 输出 |
|---|---|---|
| 数据流程 | `data_pipeline/logs/` | `data_assets/` 中的科学数据 |
| 测试 | `tests/logs/` | `tests/` 下的 pytest 缓存和临时文件 |
| Notebook | `notebooks/logs/` | `notebooks/outputs/` |
| 正式实验 | `experiments/logs/` | `experiments/outputs/` |

## 文档地图

- [`docs/ProjectArchitecture.md`](docs/ProjectArchitecture.md)：当前详细架构、科学契约、数据流和 notebook 职责。
- [`docs/ReproducibleWorkflow.md`](docs/ReproducibleWorkflow.md)：可执行命令和产物约定。
- [`docs/ProjectHistory.md`](docs/ProjectHistory.md)：重要项目决策和已完成重构的时间记录。
- [`docs/DocumentationMaintenance.md`](docs/DocumentationMaintenance.md)：项目变化时必须同步更新哪些文档的规则。
- [`docs/LegacyFuncMigration.md`](docs/LegacyFuncMigration.md)：旧混合工具 API 到当前模块的映射。

`README.md` 和 `README.zh-CN.md` 只描述当前项目，不用于堆积历史。详细架构文档同样描述当前状态。历史决策写入 `docs/ProjectHistory.md`；已淘汰实现保存在由 Git 忽略的本地 `archive/` 中。
