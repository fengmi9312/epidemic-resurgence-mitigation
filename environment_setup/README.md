# Repository Migration and Environment Rebuild Guide

This guide is the handoff for Codex after this repository is moved, copied,
renamed, or cloned into a different directory. Its purpose is to recover the
working environment without modifying scientific code, reacquiring data, or
discarding existing work.

## What Codex must do first

1. Read the repository-root `AGENTS.md` and obey its filesystem restrictions.
2. Confirm that the current working directory is the new repository root. It
   must contain `AGENTS.md`, `src/`, `tests/`, and `Snakefile`. Check
   `data_assets/` separately because its scientific contents are ignored by
   Git and may be absent from a fresh clone.
3. Run `git status --short` and treat every existing modification, deletion,
   and untracked file as user work. Do not reset, checkout, clean, or otherwise
   discard it.
4. Inspect the local assets before downloading or recomputing anything.
5. Inspect existing environments before deciding whether they need rebuilding.

The repository currently uses two separate project-local environments:

- `.conda-env/`: Python, modelling, testing, notebooks, and data processing;
- `.snakemake-env/`: the outer Snakemake workflow controller.

Conda prefix environments contain absolute installation paths. A directory
move can therefore invalidate either environment even if its files were copied
successfully. Package caches are different: `.conda-pkgs/` and `.pip-cache/`
may be retained and reused to reduce downloads.

## Files that Git does not restore

Several important local directories are ignored by Git. A fresh `git clone`
does not contain their scientific contents. Before running acquisition or
preprocessing, check whether the migration separately copied the required
contents of:

```text
data_assets/
outputs/
archive/
logs/
manuscript/
```

In particular, current age-structured work relies on processed data under:

```text
data_assets/processed/age_region_mixing_inputs/
```

and exploratory notebooks may rely on archived arrays under:

```text
outputs/notebook_outputs/
```

If these assets are present, a repository move alone is not a reason to
download raw data, rerun preprocessing, or regenerate outputs. Historical
metadata may legitimately mention the old repository path; do not rewrite
historical outputs just to replace that path.

## Inspect an existing main environment

From the new repository root, first check whether the copied environment can
start and whether its prefix points to the new location:

```powershell
Test-Path .\.conda-env\python.exe
.\.conda-env\python.exe -c "import sys; print(sys.executable); print(sys.prefix)"
```

The reported executable and prefix must be inside the new repository root. A
startup failure, an old prefix, broken entry-point scripts, or imports that
refer to the old path means the copied environment must not be trusted.

Do not delete or overwrite an existing environment without first reporting
what was found and obtaining the user's approval. When a clean rebuild is
authorized, remove only the confirmed stale project-local environment, never
an external or global Conda environment.

## Rebuild the main Python environment

The authoritative specification is `environment_setup/environment.yml`. It
currently pins Python and the scientific Python packages, including the CUDA
build of PyTorch.

All package caches, environment registration, and temporary build files must
remain inside this repository to satisfy `AGENTS.md`:

```powershell
New-Item -ItemType Directory -Force .conda-pkgs, .pip-cache, .pip-cache\tmp | Out-Null
$env:CONDA_PKGS_DIRS = (Resolve-Path .conda-pkgs).Path
$env:PIP_CACHE_DIR = (Resolve-Path .pip-cache).Path
$env:TEMP = (Resolve-Path .pip-cache\tmp).Path
$env:TMP = $env:TEMP
$env:CONDA_REGISTER_ENVS = "false"
conda env create --prefix .\.conda-env --file .\environment_setup\environment.yml
```

If `conda` is not available in the current PowerShell session, locate the
user-installed Miniconda or Anaconda executable without installing another
distribution automatically. Use that executable for the same command.

Do not silently change package versions to make creation succeed. In
particular, `environment.yml` currently requests the CUDA 13.0 PyTorch build.
If the destination computer cannot support it, report the hardware/driver
mismatch and ask the user before changing the environment definition.

## Rebuild the Snakemake controller environment

Snakemake is deliberately isolated from the modelling environment. The version
used before migration was 9.22.0. With the same repository-local Conda cache
setting active, rebuild it with:

```powershell
conda create --prefix .\.snakemake-env -c conda-forge -c bioconda snakemake=9.22.0 -y
```

Do not install Snakemake into `.conda-env` merely to avoid creating the second
environment; project documentation and commands intentionally use
`.snakemake-env` as the workflow controller.

## Reconnect VS Code and Jupyter

After rebuilding, VS Code and old Jupyter kernel registrations may still point
to the previous absolute path.

1. In **Python: Select Interpreter**, select:

   ```text
   <new repository>\.conda-env\python.exe
   ```

2. In every notebook, use **Select Kernel** and choose the same environment.
3. Restart the notebook kernel. Do not select a separately registered stale
   kernel merely because its display name looks familiar.

The repository's `.vscode/settings.json` configures pytest and Conda as the
environment manager, but it intentionally does not hard-code an interpreter
path.

## Minimum verification after rebuilding

Run the following checks from the new repository root, in this order:

```powershell
.\.conda-env\python.exe -c "import sys, numpy, pandas, scipy, torch, pytest, ipykernel; print(sys.executable); print(sys.prefix)"
.\.conda-env\python.exe -m pytest tests -q
.\.snakemake-env\Scripts\snakemake.exe --version
.\.snakemake-env\Scripts\snakemake.exe --dry-run --workflow-profile workflow/profiles/local
```

Expected conditions:

- `sys.executable` and `sys.prefix` are under the new repository path;
- the Python imports succeed;
- pytest completes without import or path errors;
- Snakemake reports version `9.22.0`;
- the Snakemake dry run can parse the workflow and configuration.

If the complete test suite is temporarily blocked by a missing ignored data
asset, do not reinterpret that as an environment failure. Identify the exact
missing asset, report it, and restore it from the migrated copy before deciding
whether acquisition or preprocessing is necessary.

## What does not need to be rerun after a normal move

A path-only migration does not change model inputs or generated numerical
results. Therefore, unless files are missing or integrity checks fail, do not
automatically rerun:

- data acquisition;
- data preprocessing;
- notebook grids;
- smoke tests that regenerate outputs;
- formal experiments.

Environment reconstruction and the verification commands above are sufficient
for a normal same-machine move. A move to another computer additionally
requires checking Python availability, the NVIDIA driver/CUDA compatibility,
and whether the ignored local scientific assets were transferred.

## Recovery completion report

When the recovery is complete, Codex should report:

- the new repository root;
- whether ignored data/output assets were present;
- whether `.conda-env` and `.snakemake-env` were reused or rebuilt;
- the Python executable and `sys.prefix` used;
- the Snakemake version;
- pytest and Snakemake dry-run results;
- any remaining hardware, data, or path risk.

Do not claim recovery is complete until these checks have actually passed or
the remaining failure has been clearly reported.
