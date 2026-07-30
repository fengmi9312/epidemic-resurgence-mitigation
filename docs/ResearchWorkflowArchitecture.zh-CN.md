# 科研流水线框架结构

这个项目正在整理成一个可复现的第二波动力学科研流水线。

核心原则是：模型逻辑是需要长期保存和谨慎维护的科学代码；模型之外的研究过程要用正规的配置、Snakemake 规则、日志、输出和 provenance 记录来管理。

## 当前结构

```text
config/
  project.yaml
  paths.yaml
  resources.yaml
  experiments/        每个实验的 smoke、preflight 和 main 配置
  smoke_tests/        基础设施 smoke test 配置
  schemas/

workflow/
  rules/
    data.smk
    experiments.smk
    smoke_tests.smk
    figures.smk
    qc.smk
    reports.smk
    provenance.smk

src/second_wave_dynamics/
  models/             需要保留和维护的模型逻辑
  data_pipeline/      数据采集、清洗、加载代码
  experiments/        各运行阶段共享的科学实验模块
  runtime/            共享执行、结果写入、元数据工具

tests/                pytest 软件测试

validation/
  smoke_tests/        基础设施工作流测试
  studies/            等待重新归类的旧诊断脚本

notebooks/            Jupyter 探索笔记本
outputs/              工作流生成产物
logs/                 工作流和运行日志
docs/                 架构和复现文档
manuscript/           写作材料
```

## 需要管理的系统

- 环境管理：`environment_setup/environment.yml`、`.conda-env`、`.snakemake-env`。
- 配置和参数管理：`config/*.yaml`、`config/experiments/*.yaml`、`config/smoke_tests/*.yaml`。
- 工作流管理：`Snakefile` 和 `workflow/rules/*.smk`。
- 模型管理：`src/second_wave_dynamics/models/` 中的核心模型逻辑。
- 软件测试管理：`tests/` 中的 pytest 测试，用于函数级和接口级正确性检查。
- 数据管理：`data_assets/` 保存本地数据资产，`outputs/data/` 保存派生数据，`workflow/rules/data.smk` 管理数据步骤。
- 实验管理：科学实验放在 `src/second_wave_dynamics/experiments/`；同一份 `config/experiments/*.yaml` 同时声明 smoke、preflight 和 main 参数。
- smoke test 管理：实验级 smoke 直接调用正式实验模块；通用调度检查放在 `validation/smoke_tests/`，由 `config/smoke_tests/*.yaml` 配置。
- 验证管理：确定性的数学性质写入 pytest；系统收敛和稳健性扫描写成 Snakemake 实验参数集；交互检查放入 notebook。`validation/studies/` 仅保留尚未迁移的旧脚本。
- 探索管理：Jupyter 放在 `notebooks/`；一旦探索逻辑需要复现，就移回 `src/`，参数放入 `config/`，再用 Snakemake 调度。
- 日志管理：运行日志放在 `logs/`；其中 `logs/data_pipeline/` 专门记录数据采集、清洗和派生数据构建步骤的日志。
- 输出管理：生成产物放在 `outputs/`。
- provenance 管理：项目级记录放在 `outputs/provenance/`，单次运行记录放在每个结果目录的 `run_metadata.json`。
- 文档和写作管理：架构文档放在 `docs/`，论文写作材料放在 `manuscript/`。

## 正式实验规范

正式实验应该同时具备：

- `src/second_wave_dynamics/experiments/` 中的实验模块；
- `config/experiments/` 中的参数配置；
- `workflow/rules/experiments.smk` 中的 Snakemake 目标；
- 参数写在配置文件中，而不是硬编码在模块里；
- 同一个实验配置包含 smoke、preflight 和 main 三类运行参数；
- preflight 和 main 输出路径为 `outputs/experiments/<experiment>/<stage>/<parameter_set>/<version>/shard_<index>/`；
- 每个分片目录包含 `result.xlsx`、`params.yaml`、`run_metadata.json`。

实验级 smoke 调用同一个实验模块和 runner，但输出到 `outputs/smoke_tests/experiments/`。不应为 smoke 复制一套科学计算代码。

## Smoke Test 规范

基础设施 smoke test 用来确认通用工作流能导入代码、运行小目标、写出结果和记录元数据，输出到 `outputs/smoke_tests/infrastructure/`。实验级 smoke 使用正式实验模块，输出到 `outputs/smoke_tests/experiments/`。当前的 `frametest` 只检查基础设施，不是科学实验。

## Test 规范

`tests/` 下的 pytest 测试用于检查软件行为。它们应该快速、确定、独立于大型外部数据。模型测试应该使用小型合成数组来检查状态推进、预测、控制策略和策略分发是否正确。

## Notebook 规范

Jupyter notebook 用于探索、检查和临时分析。它不应该成为可复现结果的唯一来源。一旦 notebook 里的逻辑需要成为科研记录，就应该把可复用代码移到 `src/`，把参数移到 `config/`，然后通过 Snakemake 调度。
