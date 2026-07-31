# 科研工作流架构

本项目采用“领域自行管理运行产物”的结构。科学模型和可复用计算位于 `src/`，配置位于 `config/`，Snakemake 入口位于根目录 `Snakefile` 和 `workflow/rules/`。

## 当前目录职责

```text
data_assets/           原始和预处理科学数据
data_pipeline/
  acquisition/         数据获取
  preprocessing/       数据预处理
  validation/          数据产品验证
  logs/                数据流程日志
tests/
  logs/                pytest 文件日志
notebooks/
  validation/          探索和诊断程序
  logs/                Notebook 执行日志
  outputs/             Notebook 结果
experiments/
  logs/                实验和调度日志
  outputs/             正式实验结果及运行 provenance
src/                   可复用科学代码
workflow/              Snakemake 规则和 profile
docs/                  架构与复现文档
```

项目根目录不再设置 `logs/` 或 `outputs/`。项目也不维护独立的 smoke-test 包、配置层、工作流目标或输出树。

## 管理约定

- 数据：代码放在 `data_pipeline/`，数据产品放在 `data_assets/`，日志放在 `data_pipeline/logs/`。
- 软件测试：pytest 用例和日志分别位于 `tests/` 与 `tests/logs/`。
- Notebook：探索程序位于 `notebooks/validation/`，结果和日志分别位于 `notebooks/outputs/` 与 `notebooks/logs/`。
- 正式实验：入口位于 `experiments/`，结果和日志分别位于 `experiments/outputs/` 与 `experiments/logs/`；可复用逻辑仍应放入 `src/`。
- Provenance：`run_metadata.json` 与其描述的结果放在同一输出树中，不建立根级 provenance 目录。

## 验证层次

快速、确定的软件正确性检查属于 pytest。小规模科学运行使用普通、明确命名的实验参数集，不构造独立的测试层。系统性敏感性分析和正式计算属于 experiments，交互式探索属于 notebooks。

## NPI 与终态计算

公共模型 API 在基础 `nm_sir` 之外仅保留 `nm_sir_age_region_closure` 和 `nm_sir_age_region_screening` 两种 NPI。终态预测继续通过显式 `EpidemicState` 和逐阶段 `FinalStateParameters` 分离人口状态与传播环境；重开阶段从开放基线重建参数，并将跨终态阶段的感染记忆设为零。
