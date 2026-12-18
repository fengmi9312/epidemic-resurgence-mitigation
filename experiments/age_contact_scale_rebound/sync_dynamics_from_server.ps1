[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)][string]$PreflightJobId,
    [Parameter(Mandatory = $true)][string]$ComputeJobId,
    [Parameter(Mandatory = $true)][string]$CellsValidationJobId,
    [Parameter(Mandatory = $true)][string]$AggregateJobId,
    [Parameter(Mandatory = $true)][string]$AggregateValidationJobId,
    [int]$ChunkCount = 8,
    [string]$StderrExplanation = '',
    [switch]$DryRun
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$remoteTarget = 't6s009077@bscc-t6'
$remoteRoot = '/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics'
$projectRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..\..')).TrimEnd('\')
$relativeOutput = 'outputs/age_contact_scale_rebound/dynamics_v1'
$relativeLogs = 'logs/age_contact_scale_rebound/dynamics_v1'
$python = Join-Path $projectRoot '.conda-env\python.exe'

function Invoke-Papp([string[]]$Arguments) {
    $result = & wsl.exe -- /usr/local/bin/papp_cloud @Arguments
    if ($LASTEXITCODE -ne 0) { throw "papp_cloud failed with exit code $LASTEXITCODE" }
    return @($result)
}

function Assert-LocalPath([string]$path) {
    $resolved = [IO.Path]::GetFullPath($path).TrimEnd('\')
    if ($resolved -ne $projectRoot -and -not $resolved.StartsWith("$projectRoot\", [StringComparison]::OrdinalIgnoreCase)) {
        throw "Local path escapes repository: $resolved"
    }
    $cursor = $resolved
    while ($true) {
        if (Test-Path -LiteralPath $cursor) {
            if (((Get-Item -LiteralPath $cursor -Force).Attributes -band [IO.FileAttributes]::ReparsePoint) -ne 0) {
                throw "Refusing local reparse point: $cursor"
            }
        }
        if ($cursor -eq $projectRoot) { break }
        $cursor = [IO.Directory]::GetParent($cursor).FullName.TrimEnd('\')
    }
    return $resolved
}

function Resolve-RemotePath([string]$path) {
    $resolved = [string]((Invoke-Papp @('ssh', $remoteTarget, '--', 'realpath', '-m', $path)) | Select-Object -Last 1)
    $resolved = $resolved.Trim()
    if ($resolved -ne $remoteRoot -and -not $resolved.StartsWith("$remoteRoot/", [StringComparison]::Ordinal)) {
        throw "Remote path escapes authorized root: $resolved"
    }
    return $resolved
}

function Read-RemoteJson([string]$path) {
    $resolved = Resolve-RemotePath $path
    return ((Invoke-Papp @('ssh', $remoteTarget, '--', 'cat', '--', $resolved)) -join "`n") | ConvertFrom-Json
}

$jobIds = @($PreflightJobId, $ComputeJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)
foreach ($jobId in $jobIds) {
    if ($jobId -notmatch '^[0-9]+$') { throw 'Every SLURM job ID must be numeric' }
}
if ($ChunkCount -lt 1 -or $ChunkCount -gt 32) { throw 'Invalid compute chunk count' }
if ((Resolve-RemotePath $remoteRoot) -ne $remoteRoot) { throw 'Remote root changed' }
$accounting = Invoke-Papp @('ssh', $remoteTarget, '--', 'sacct', '-X', '-n', '-P', '-j', ($jobIds -join ','), '-o', 'JobID,JobIDRaw,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NNodes')
$records = @{}
foreach ($line in $accounting) {
    $fields = ([string]$line).Trim().Split('|')
    if ($fields.Count -ge 10 -and $fields[0]) { $records[$fields[0]] = $fields }
}
$requiredIds = @($PreflightJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)
$requiredIds += @(0..($ChunkCount - 1) | ForEach-Object { "${ComputeJobId}_$_" })
$arrayRows = @($records.Keys | Where-Object { $_ -match "^${ComputeJobId}_[0-9]+$" })
if ($arrayRows.Count -ne $ChunkCount) { throw 'Scheduler array-element count is incomplete' }
foreach ($jobId in $requiredIds) {
    if (-not $records.ContainsKey($jobId) -or $records[$jobId][2] -ne 'COMPLETED' -or $records[$jobId][3] -ne '0:0') {
        throw "Required job is not COMPLETED 0:0: $jobId"
    }
}
if ($records.ContainsKey($ComputeJobId) -and ($records[$ComputeJobId][2] -ne 'COMPLETED' -or $records[$ComputeJobId][3] -ne '0:0')) {
    throw 'Compute array parent is not successful'
}
$remoteValidation = Read-RemoteJson "$remoteRoot/$relativeOutput/validation.json"
if ($remoteValidation.status -ne 'valid' -or $remoteValidation.error_count -ne 0 -or $remoteValidation.rows -ne 10201) {
    throw 'Remote final hard validation has not passed'
}
$preflight = Read-RemoteJson "$remoteRoot/$relativeOutput/preflight.json"
$cellsValidation = Read-RemoteJson "$remoteRoot/$relativeOutput/cells_validation.json"
foreach ($gate in @($preflight, $cellsValidation)) {
    if ($gate.status -ne 'valid' -or $gate.error_count -ne 0 -or $gate.manifest_sha256 -ne $remoteValidation.manifest_sha256) {
        throw 'An upstream hard validation gate is invalid or has different provenance'
    }
}
if ($cellsValidation.cell_count -ne 10201) { throw 'Cell validation is incomplete' }
$remoteSlurmLogs = Resolve-RemotePath "$remoteRoot/$relativeLogs/slurm"
$nonemptyFiles = Invoke-Papp @('ssh', $remoteTarget, '--', 'find', $remoteSlurmLogs, '-maxdepth', '1', '-type', 'f', '-size', '+0c')
$nonemptyStderr = @($nonemptyFiles | Where-Object {
    $name = ([string]$_).Trim()
    $name.EndsWith('.err') -and @($jobIds | Where-Object { $name -match "_$([regex]::Escape($_))_" }).Count -gt 0
})
if ($nonemptyStderr.Count -gt 0 -and [string]::IsNullOrWhiteSpace($StderrExplanation)) {
    throw "Nonempty stderr requires inspection and an explicit explanation: $($nonemptyStderr -join ', ')"
}
if (-not (Test-Path -LiteralPath $python -PathType Leaf)) { throw 'Local project Python is unavailable' }
Push-Location $projectRoot
try {
    $manifestText = & $python -B -c 'import json; from experiments.age_contact_scale_rebound.dynamics_run import build_manifest; print(json.dumps(build_manifest()))'
    if ($LASTEXITCODE -ne 0) { throw 'Cannot establish local scientific provenance' }
    $localManifest = ($manifestText -join "`n") | ConvertFrom-Json
    if ($remoteValidation.manifest_sha256 -ne $localManifest.sha256) {
        throw 'Remote provenance differs from current local source/configuration/inputs'
    }
    $syncStarted = [Diagnostics.Stopwatch]::StartNew()
    foreach ($relative in @($relativeOutput, $relativeLogs)) {
        $remotePath = Resolve-RemotePath "$remoteRoot/$relative"
        $localPath = Assert-LocalPath (Join-Path $projectRoot $relative)
        if (-not $DryRun) { New-Item -ItemType Directory -Path $localPath -Force | Out-Null }
        $localWsl = '/mnt/' + $localPath.Substring(0, 1).ToLowerInvariant() + '/' + $localPath.Substring(3).Replace('\', '/') + '/'
        $transferArgs = @('--exclude', '/runtime/', '--exclude', '/sync/', "$remoteTarget`:$remotePath/", $localWsl)
        Write-Host "[$relative] transfer preview"
        Invoke-Papp (@('rsync', '--dry-run', '-z') + $transferArgs) | ForEach-Object { Write-Host $_ }
        if (-not $DryRun) {
            Assert-LocalPath $localPath | Out-Null
            Invoke-Papp (@('rsync', '-z') + $transferArgs) | ForEach-Object { Write-Host $_ }
        }
    }
    if ($DryRun) { Write-Host 'Dry run complete; no local files changed.'; return }
    & $python -B -m experiments.age_contact_scale_rebound.dynamics_run --stage validate-aggregate --check-only
    if ($LASTEXITCODE -ne 0) { throw 'Synchronized local hard validation failed' }
    $syncRoot = Assert-LocalPath (Join-Path $projectRoot "$relativeLogs/sync")
    New-Item -ItemType Directory -Path $syncRoot -Force | Out-Null
    $stamp = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssZ')
    $accountingPath = Assert-LocalPath (Join-Path $syncRoot "sacct_$stamp.txt")
    $accounting | Set-Content -LiteralPath $accountingPath -Encoding utf8
    $receiptPath = Assert-LocalPath (Join-Path $syncRoot "sync_$stamp.json")
    [ordered]@{
        status = 'complete'; synchronized_at_utc = (Get-Date).ToUniversalTime().ToString('o')
        job_ids = $jobIds; chunk_count = $ChunkCount; manifest_sha256 = $localManifest.sha256
        output_root = $relativeOutput; scheduler_accounting = $accountingPath
        synchronization_seconds = $syncStarted.Elapsed.TotalSeconds
        nonempty_stderr = $nonemptyStderr; stderr_explanation = $StderrExplanation
    } | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $receiptPath -Encoding utf8
    Write-Host "Verified local dynamics results: $receiptPath"
}
finally { Pop-Location }
