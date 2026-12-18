[CmdletBinding()]
param(
    [switch]$DryRun,
    [string]$AdditiveManifest,
    [string]$ResumeEqualClosure
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$remoteUser = "t6s009077"
$remoteTarget = "t6s009077@bscc-t6"
$remoteRoot = "/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
$pappCloud = "/usr/local/bin/papp_cloud"
$projectRoot = [System.IO.Path]::GetFullPath($PSScriptRoot).TrimEnd("\")

# A narrow, manifest-bound additive deployment never overwrites running code.
# The ordinary whole-tree synchronization below keeps its unchanged queue guard.
if ($AdditiveManifest) {
    $arguments = @("-B", (Join-Path $projectRoot "environment_setup/deploy_additive.py"), "--manifest", $AdditiveManifest)
    if ($DryRun) { $arguments += "--dry-run" }
    if ($ResumeEqualClosure) { $arguments += @("--resume-equal-closure", $ResumeEqualClosure) }
    & (Join-Path $projectRoot ".conda-env/python.exe") @arguments
    if ($LASTEXITCODE -ne 0) { throw "Additive deployment failed with exit code $LASTEXITCODE" }
    return
}
if ($ResumeEqualClosure) { throw "-ResumeEqualClosure requires -AdditiveManifest" }

function Convert-ToWslPath([string]$windowsPath) {
    $fullPath = [System.IO.Path]::GetFullPath($windowsPath)
    if ($fullPath -notmatch "^[A-Za-z]:\\") {
        throw "The sync source must be on a Windows drive: $fullPath"
    }

    $drive = $fullPath.Substring(0, 1).ToLowerInvariant()
    $relative = $fullPath.Substring(3).Replace("\", "/")
    return "/mnt/$drive/$relative"
}

function Invoke-PappCloud([string[]]$Arguments) {
    $output = & wsl.exe -- $pappCloud @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "papp_cloud failed with exit code ${LASTEXITCODE}: $($Arguments -join ' ')"
    }
    return @($output)
}

function Assert-LocalSource([string]$relativePath) {
    $source = [System.IO.Path]::GetFullPath((Join-Path $projectRoot $relativePath))
    $boundary = "$projectRoot\"
    if ($source -ne $projectRoot -and -not $source.StartsWith($boundary, [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "Local source escapes the repository: $source"
    }
    if (-not (Test-Path -LiteralPath $source)) {
        throw "Local source is missing: $source"
    }
    return $source
}

function Resolve-RemotePath([string]$remotePath) {
    $lines = Invoke-PappCloud @("ssh", $remoteTarget, "--", "realpath", "-m", $remotePath)
    $resolved = [string]($lines | Select-Object -Last 1)
    $resolved = $resolved.Trim()
    if ($resolved -ne $remoteRoot -and -not $resolved.StartsWith("$remoteRoot/", [System.StringComparison]::Ordinal)) {
        throw "Remote path escapes the authorized root: $remotePath -> $resolved"
    }
    return $resolved
}

function Ensure-RemoteDirectory([string]$remotePath) {
    $resolved = Resolve-RemotePath $remotePath
    if (-not $DryRun) {
        Invoke-PappCloud @("ssh", $remoteTarget, "--", "mkdir", "-p", "--", $resolved) | Out-Null
    }
    return $resolved
}

function Invoke-Rsync([string[]]$Arguments, [string]$label) {
    Write-Host "[$label] dry-run"
    $preview = Invoke-PappCloud (@("rsync", "--dry-run", "-z") + $Arguments)
    $preview | ForEach-Object { Write-Host $_ }
    if ($DryRun) {
        return
    }

    $changes = @($preview | Where-Object { -not [string]::IsNullOrWhiteSpace($_) -and $_ -ne "sending incremental file list" -and $_ -ne "./" })
    if ($changes.Count -eq 0) {
        Write-Host "[$label] already synchronized"
        return
    }

    Write-Host "[$label] sync"
    Invoke-PappCloud (@("rsync", "-z") + $Arguments) | ForEach-Object { Write-Host $_ }

    Write-Host "[$label] verify"
    $verification = Invoke-PappCloud (@("rsync", "--dry-run", "-z") + $Arguments)
    $verification | ForEach-Object { Write-Host $_ }
    $remaining = @($verification | Where-Object { -not [string]::IsNullOrWhiteSpace($_) -and $_ -ne "sending incremental file list" -and $_ -ne "./" })
    if ($remaining.Count -gt 0) {
        throw "[$label] post-transfer verification still reports differences"
    }
}

function Sync-Directory([string]$relativePath) {
    $source = Assert-LocalSource $relativePath
    if (-not (Get-Item -LiteralPath $source).PSIsContainer) {
        throw "Expected a directory: $source"
    }

    $remotePath = "$remoteRoot/$($relativePath.Replace('\', '/'))"
    $resolvedRemote = Ensure-RemoteDirectory $remotePath
    $wslSource = "$(Convert-ToWslPath $source)/"
    Invoke-Rsync @("--delete", "--exclude", "__pycache__", $wslSource, "$remoteTarget`:$resolvedRemote/") $relativePath
}

function Sync-Files([string[]]$relativePaths, [string]$remoteDirectory) {
    $sources = foreach ($relativePath in $relativePaths) {
        $source = Assert-LocalSource $relativePath
        if ((Get-Item -LiteralPath $source).PSIsContainer) {
            throw "Expected a file: $source"
        }
        Convert-ToWslPath $source
    }

    $resolvedRemoteDirectory = Ensure-RemoteDirectory "$remoteRoot/$remoteDirectory"
    foreach ($relativePath in $relativePaths) {
        $remoteFile = "$resolvedRemoteDirectory/$([System.IO.Path]::GetFileName($relativePath))"
        Resolve-RemotePath $remoteFile | Out-Null
    }
    $label = if ([string]::IsNullOrEmpty($remoteDirectory)) { "root files" } else { "$remoteDirectory files" }
    Invoke-Rsync (@($sources) + "$remoteTarget`:$resolvedRemoteDirectory/") $label
}

Write-Host "Checking the remote root and SLURM queue..."
$resolvedRoot = Resolve-RemotePath $remoteRoot
if ($resolvedRoot -ne $remoteRoot) {
    throw "The authorized remote root resolved unexpectedly: $resolvedRoot"
}

$queueLines = Invoke-PappCloud @("ssh", $remoteTarget, "--", "squeue", "-h", "-u", $remoteUser, "-o", "%i")
$activeJobs = @($queueLines | Where-Object { $_ -match "^\s*[0-9]+" })
if ($activeJobs.Count -gt 0) {
    throw "Code sync is deferred while SLURM jobs are active: $($activeJobs -join ', ')"
}

$directorySources = @(
    "config",
    "data_assets",
    "docs",
    "environment_setup",
    "experiments",
    "figures",
    "references",
    "reports",
    "src",
    "workflow",
    "data_pipeline/acquisition",
    "data_pipeline/preprocessing",
    "data_pipeline/validation",
    "analysis_pipeline/scripts",
    "exploration_pipeline/prototypes",
    "tests/age_region_closure",
    "tests/data_loaders",
    "tests/data_pipeline",
    "tests/epidemiology",
    "tests/experiments",
    "tests/exploration_pipeline",
    "tests/models",
    "tests/prevaccination",
    "tests/support"
)

$rootFiles = @(
    ".gitignore",
    "AGENTS.md",
    "pytest.ini",
    "README.md",
    "README.zh-CN.md",
    "Snakefile",
    "sync_to_server.ps1"
)

$dataPipelineFiles = @(
    "data_pipeline/README.md",
    "data_pipeline/file_ops.py"
)

$testFiles = @(
    "tests/README.md",
    "tests/conftest.py",
    "tests/test_final_state_diagnostics.py",
    "tests/test_lightweight_search.py",
    "tests/test_repository_layout.py",
    "tests/test_workflow.py"
)

$artifactDirectories = @(
    "logs",
    "logs/first_opt_screening_dynamics/v5/slurm",
    "logs/first_opt_screening_dynamics/v6/slurm",
    "logs/first_opt_screening_dynamics/v7/slurm",
    "logs/second_opt_screening_dynamics/v5/slurm",
    "logs/second_opt_screening_dynamics/v6/slurm",
    "logs/second_opt_screening_dynamics/v7/slurm",
    "logs/second_opt_dynamics/v1/slurm",
    "outputs",
    "data_pipeline/logs",
    "tests/logs",
    "analysis_pipeline/logs",
    "analysis_pipeline/outputs",
    "exploration_pipeline/logs",
    "exploration_pipeline/outputs"
)

foreach ($relativePath in $directorySources) {
    Sync-Directory $relativePath
}
Sync-Files $rootFiles ""
Sync-Files $dataPipelineFiles "data_pipeline"
Sync-Files @("analysis_pipeline/README.md") "analysis_pipeline"
Sync-Files @("exploration_pipeline/README.md") "exploration_pipeline"
Sync-Files $testFiles "tests"
foreach ($relativePath in $artifactDirectories) {
    Ensure-RemoteDirectory "$remoteRoot/$relativePath" | Out-Null
}

if ($DryRun) {
    Write-Host "Dry-run complete; no remote files were changed."
} else {
    Write-Host "Code, inputs, documentation, tests, and curated project assets are synchronized. Runtime outputs and server environments were preserved."
}
