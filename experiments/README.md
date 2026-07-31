# Experiments

Formal scientific experiments own their runtime artifacts:

- results and per-run provenance: `experiments/outputs/`
- scheduler, command, stdout, and stderr logs: `experiments/logs/`

Experiments do not write to repository-root `logs/` or `outputs/` directories.
There is no separate smoke-test stage; use focused pytest checks or an explicit
small experiment configuration when fast validation is needed.
