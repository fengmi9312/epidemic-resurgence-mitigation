# 第二波动力学分析项目

这个仓库正在整理成一个可复现的科研流水线。目前已经实现数据预处理、
公共函数测试和模型测试；正式的 smoke test 与 experiments 仍是后续阶段。

需要长期维护的科学代码位于 `src/models/`、`src/epidemiology/` 和
`src/data_loaders/`。任务调度和参数由 Snakemake 与配置文件管理。

当前框架见 [`docs/ProjectArchitecture.md`](docs/ProjectArchitecture.md)，
旧版公共函数迁移记录见
[`docs/LegacyFuncMigration.md`](docs/LegacyFuncMigration.md)。
