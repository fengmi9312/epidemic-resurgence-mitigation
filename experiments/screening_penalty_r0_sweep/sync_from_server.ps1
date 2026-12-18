[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)][string]$ComputeJobId,
    [Parameter(Mandatory = $true)][string]$CellsValidationJobId,
    [Parameter(Mandatory = $true)][string]$AggregateJobId,
    [Parameter(Mandatory = $true)][string]$AggregateValidationJobId,
    [int]$ChunkCount = 34,
    [switch]$DryRun
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$remoteTarget = "t6s009077@bscc-t6"
$remoteRoot = "/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
$remoteOutput = "$remoteRoot/outputs/screening_penalty_r0_sweep/v6"
$remoteLogs = "$remoteRoot/logs/screening_penalty_r0_sweep/v6"
$pappCloud = "/usr/local/bin/papp_cloud"
$projectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\..")).TrimEnd("\")
$localOutput = [System.IO.Path]::GetFullPath((Join-Path $projectRoot "outputs\screening_penalty_r0_sweep\v6"))
$localLogs = [System.IO.Path]::GetFullPath((Join-Path $projectRoot "logs\screening_penalty_r0_sweep\v6"))

function Invoke-PappCloud([string[]]$Arguments) {
    $output = & wsl.exe -- $pappCloud @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "papp_cloud failed with exit code ${LASTEXITCODE}: $($Arguments -join ' ')"
    }
    return @($output)
}

function Convert-ToWslPath([string]$windowsPath) {
    $fullPath = [System.IO.Path]::GetFullPath($windowsPath)
    if ($fullPath -notmatch "^[A-Za-z]:\\") {
        throw "Local synchronization path must be on a Windows drive: $fullPath"
    }
    $drive = $fullPath.Substring(0, 1).ToLowerInvariant()
    return "/mnt/$drive/$($fullPath.Substring(3).Replace('\', '/'))"
}

function Assert-LocalTarget([string]$path, [string]$expectedRelative) {
    $resolved = [System.IO.Path]::GetFullPath($path)
    $expected = [System.IO.Path]::GetFullPath((Join-Path $projectRoot $expectedRelative))
    if ($resolved -ne $expected -or -not $resolved.StartsWith("$projectRoot\", [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "Local synchronization target is not the declared project path: $resolved"
    }
    Assert-NoLocalReparsePoint $resolved
    return $resolved
}

function Assert-NoLocalReparsePoint([string]$path) {
    $current = [System.IO.Path]::GetFullPath($path).TrimEnd("\")
    while ($true) {
        if ($current -ne $projectRoot -and -not $current.StartsWith("$projectRoot\", [System.StringComparison]::OrdinalIgnoreCase)) {
            throw "Local synchronization path escapes the repository: $current"
        }
        if (Test-Path -LiteralPath $current) {
            $item = Get-Item -LiteralPath $current -Force
            if (($item.Attributes -band [System.IO.FileAttributes]::ReparsePoint) -ne 0) {
                throw "Local synchronization path traverses a reparse point: $current"
            }
        }
        if ($current -eq $projectRoot) {
            break
        }
        $parent = [System.IO.Directory]::GetParent($current)
        if ($null -eq $parent) {
            throw "Unable to validate local synchronization ancestors: $path"
        }
        $current = $parent.FullName.TrimEnd("\")
    }
}

function Resolve-RemotePath([string]$path) {
    $resolved = [string]((Invoke-PappCloud @("ssh", $remoteTarget, "--", "realpath", "-m", $path)) | Select-Object -Last 1)
    $resolved = $resolved.Trim()
    if ($resolved -ne $remoteRoot -and -not $resolved.StartsWith("$remoteRoot/", [System.StringComparison]::Ordinal)) {
        throw "Remote path escapes the authorized project root: $path -> $resolved"
    }
    return $resolved
}

function Assert-JobId([string]$value, [string]$name) {
    if ($value -notmatch "^[0-9]+$") {
        throw "$name must be a numeric SLURM job ID"
    }
}

function Assert-SchedulerCompletion {
    Assert-JobId $ComputeJobId "ComputeJobId"
    Assert-JobId $CellsValidationJobId "CellsValidationJobId"
    Assert-JobId $AggregateJobId "AggregateJobId"
    Assert-JobId $AggregateValidationJobId "AggregateValidationJobId"
    if ($ChunkCount -lt 1 -or $ChunkCount -gt 47) {
        throw "ChunkCount must be between 1 and 47"
    }
    $ids = "$ComputeJobId,$CellsValidationJobId,$AggregateJobId,$AggregateValidationJobId"
    $lines = Invoke-PappCloud @("ssh", $remoteTarget, "--", "sacct", "-X", "-n", "-P", "-j", $ids, "-o", "JobID,JobIDRaw,State,ExitCode")
    $rows = foreach ($line in $lines) {
        $fields = ([string]$line).Trim().Split("|")
        if ($fields.Count -ge 4 -and $fields[0] -and $fields[1]) {
            [pscustomobject]@{ JobId = $fields[0]; RawJobId = $fields[1]; State = $fields[2]; ExitCode = $fields[3] }
        }
    }
    $computePattern = "^$([regex]::Escape($ComputeJobId))_[0-9]+$"
    $computeElements = @($rows | Where-Object { $_.JobId -match $computePattern })
    $expectedComputeElements = @(0..($ChunkCount - 1) | ForEach-Object { "${ComputeJobId}_$_" })
    $actualComputeElements = @($computeElements | ForEach-Object { $_.JobId } | Sort-Object -Unique)
    $actualComputeRawIds = @($computeElements | ForEach-Object { $_.RawJobId } | Sort-Object -Unique)
    $missingComputeElements = @($expectedComputeElements | Where-Object { $_ -notin $actualComputeElements })
    $unexpectedComputeElements = @($actualComputeElements | Where-Object { $_ -notin $expectedComputeElements })
    if ($computeElements.Count -ne $ChunkCount -or $actualComputeRawIds.Count -ne $ChunkCount -or $missingComputeElements.Count -or $unexpectedComputeElements.Count) {
        throw "Scheduler accounting does not contain exactly the $ChunkCount expected compute array elements"
    }
    $required = @($computeElements)
    foreach ($jobId in @($CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)) {
        $match = @($rows | Where-Object { $_.JobId -eq $jobId })
        if ($match.Count -ne 1) {
            throw "Scheduler accounting is missing required serial job $jobId"
        }
        $required += $match
    }
    $failed = @($required | Where-Object { $_.State -ne "COMPLETED" -or $_.ExitCode -ne "0:0" })
    if ($failed.Count) {
        throw "Required SLURM work is not complete: $(($failed | ForEach-Object { "$($_.JobId)[$($_.RawJobId)]=$($_.State)/$($_.ExitCode)" }) -join ', ')"
    }
}

function Read-RemoteJson([string]$path) {
    $resolved = Resolve-RemotePath $path
    $text = (Invoke-PappCloud @("ssh", $remoteTarget, "--", "cat", "--", $resolved)) -join "`n"
    return $text | ConvertFrom-Json
}

function Invoke-Pull([string]$remotePath, [string]$localPath, [string]$label) {
    $resolvedRemote = Resolve-RemotePath $remotePath
    $resolvedLocal = Assert-LocalTarget $localPath $(if ($label -eq "outputs") { "outputs\screening_penalty_r0_sweep\v6" } else { "logs\screening_penalty_r0_sweep\v6" })
    if (-not $DryRun) {
        New-Item -ItemType Directory -Path $resolvedLocal -Force | Out-Null
        Assert-NoLocalReparsePoint $resolvedLocal
    }
    $destination = "$(Convert-ToWslPath $resolvedLocal)/"
    $source = "$remoteTarget`:$resolvedRemote/"
    $preserveLocal = if ($label -eq "logs") { @("--exclude", "/sync/") } else { @() }
    Write-Host "[$label] dry-run"
    Invoke-PappCloud (@("rsync", "--dry-run", "--delete", "-z") + $preserveLocal + @($source, $destination)) | ForEach-Object { Write-Host $_ }
    if ($DryRun) {
        return
    }
    Write-Host "[$label] pull"
    Invoke-PappCloud (@("rsync", "--delete", "-z") + $preserveLocal + @($source, $destination)) | ForEach-Object { Write-Host $_ }
    $remaining = @(Invoke-PappCloud (@("rsync", "--dry-run", "--delete", "-z") + $preserveLocal + @($source, $destination)) | Where-Object {
        $line = ([string]$_).Trim()
        -not [string]::IsNullOrWhiteSpace($line) -and
            $line -notin @("receiving incremental file list", "sending incremental file list", "./") -and
            -not ($line.EndsWith("/") -and -not $line.StartsWith("deleting "))
    })
    if ($remaining.Count) {
        throw "[$label] post-transfer dry-run still reports differences"
    }
}

Assert-SchedulerCompletion
$resolvedRoot = Resolve-RemotePath $remoteRoot
if ($resolvedRoot -ne $remoteRoot) {
    throw "Authorized remote root resolved unexpectedly: $resolvedRoot"
}
$remoteReceipt = Read-RemoteJson "$remoteOutput/validation.json"
if ($remoteReceipt.status -notin @("valid", "valid_with_warnings") -or [int]$remoteReceipt.error_count -ne 0 -or [int]$remoteReceipt.cell_count -ne 101 -or [int]$remoteReceipt.policy_count -ne 6363 -or [int]$remoteReceipt.summary_rows -ne 6363 -or [int]$remoteReceipt.penalty_comparison_rows -ne 25452 -or [int]$remoteReceipt.age_distribution_rows -ne 101808) {
    throw "Remote aggregate validation has not opened the synchronization gate"
}

$python = [System.IO.Path]::GetFullPath((Join-Path $projectRoot ".conda-env\python.exe"))
if (-not (Test-Path -LiteralPath $python -PathType Leaf)) {
    throw "Project-local Python is unavailable: $python"
}
$localProvenanceText = & $python -B -c "import json; from experiments.screening_penalty_r0_sweep.configuration import DEFAULT_CONFIG, code_sha256, input_manifest_sha256, load_settings, sha256_file; settings=load_settings(DEFAULT_CONFIG); print(json.dumps({'config_sha256': sha256_file(DEFAULT_CONFIG), 'code_sha256': code_sha256(DEFAULT_CONFIG), 'input_manifest_sha256': input_manifest_sha256(settings)}, sort_keys=True))"
if ($LASTEXITCODE -ne 0) {
    throw "Unable to calculate the current local experiment provenance"
}
$localProvenance = ($localProvenanceText -join "`n") | ConvertFrom-Json
if ($remoteReceipt.config_sha256 -ne $localProvenance.config_sha256 -or $remoteReceipt.code_sha256 -ne $localProvenance.code_sha256 -or $remoteReceipt.input_manifest_sha256 -ne $localProvenance.input_manifest_sha256) {
    throw "Remote results do not match the current local configuration/code/input provenance; refusing delete-enabled synchronization"
}

Invoke-Pull $remoteOutput $localOutput "outputs"
Invoke-Pull $remoteLogs $localLogs "logs"
if ($DryRun) {
    Write-Host "Dry-run complete; no local files were changed."
    exit 0
}

& $python -B -m experiments.screening_penalty_r0_sweep.validation --stage aggregate --check-only
if ($LASTEXITCODE -ne 0) {
    throw "Local check-only aggregate validation failed after synchronization"
}

$syncRoot = [System.IO.Path]::GetFullPath((Join-Path $localLogs "sync"))
Assert-NoLocalReparsePoint $syncRoot
New-Item -ItemType Directory -Path $syncRoot -Force | Out-Null
Assert-NoLocalReparsePoint $syncRoot
$stamp = (Get-Date).ToUniversalTime().ToString("yyyyMMddTHHmmssZ")
$receiptPath = Join-Path $syncRoot "sync_$stamp.json"
$receipt = [ordered]@{
    schema_version = "1.0"
    study = "screening_penalty_r0_sweep"
    version = "v6"
    status = "complete"
    compute_job_id = $ComputeJobId
    cells_validation_job_id = $CellsValidationJobId
    aggregate_job_id = $AggregateJobId
    aggregate_validation_job_id = $AggregateValidationJobId
    chunk_count = $ChunkCount
    remote_validation_status = $remoteReceipt.status
    remote_validation_sha256 = (& $python -B -c "import sys; from experiments.free_screening_dynamics.configuration import sha256_file; print(sha256_file(sys.argv[1]))" (Join-Path $localOutput "validation.json"))
    synchronized_at_utc = (Get-Date).ToUniversalTime().ToString("o")
    output_root = "outputs/screening_penalty_r0_sweep/v6"
    log_root = "logs/screening_penalty_r0_sweep/v6"
}
$receipt | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $receiptPath -Encoding utf8
Write-Host "Validated output and logs synchronized; receipt: $receiptPath"
