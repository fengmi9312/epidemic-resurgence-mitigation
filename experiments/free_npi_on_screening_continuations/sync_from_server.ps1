[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)][ValidateSet("v5", "v6", "v7")][string]$Version,
    [Parameter(Mandatory = $true)][string]$ReuseJobId,
    [Parameter(Mandatory = $true)][string]$ComputeJobId,
    [Parameter(Mandatory = $true)][string]$CellsValidationJobId,
    [Parameter(Mandatory = $true)][string]$AggregateJobId,
    [Parameter(Mandatory = $true)][string]$AggregateValidationJobId,
    [int]$ChunkCount = 4,
    [switch]$DryRun
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"
$remoteTarget = "t6s009077@bscc-t6"
$remoteRoot = "/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics"
$remoteOutput = "$remoteRoot/outputs/free_npi_on_screening_continuations/$Version"
$remoteLogs = "$remoteRoot/logs/free_npi_on_screening_continuations/$Version"
$pappCloud = "/usr/local/bin/papp_cloud"
$projectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\..")).TrimEnd("\")
$localOutput = [System.IO.Path]::GetFullPath((Join-Path $projectRoot "outputs\free_npi_on_screening_continuations\$Version"))
$localLogs = [System.IO.Path]::GetFullPath((Join-Path $projectRoot "logs\free_npi_on_screening_continuations\$Version"))

function Invoke-Papp([string[]]$Arguments) {
    $value = & wsl.exe -- $pappCloud @Arguments
    if ($LASTEXITCODE -ne 0) { throw "papp_cloud failed with exit code $LASTEXITCODE" }
    return @($value)
}

function Assert-LocalPath([string]$Path, [string]$Expected) {
    $full = [System.IO.Path]::GetFullPath($Path)
    if ($full -ne [System.IO.Path]::GetFullPath($Expected) -or -not $full.StartsWith("$projectRoot\", [System.StringComparison]::OrdinalIgnoreCase)) { throw "Local path is outside the requested output subtree: $full" }
    $current = $full
    while ($true) {
        if (Test-Path -LiteralPath $current) {
            $item = Get-Item -LiteralPath $current -Force
            if (($item.Attributes -band [System.IO.FileAttributes]::ReparsePoint) -ne 0) { throw "Local path traverses a reparse point: $current" }
        }
        if ($current -eq $projectRoot) { break }
        $parent = [System.IO.Directory]::GetParent($current)
        if ($null -eq $parent -or -not $parent.FullName.StartsWith($projectRoot, [System.StringComparison]::OrdinalIgnoreCase)) { throw "Local path escapes project" }
        $current = $parent.FullName.TrimEnd("\")
    }
    return $full
}

function Resolve-Remote([string]$Path) {
    $resolved = [string]((Invoke-Papp @("ssh", $remoteTarget, "--", "realpath", "-m", $Path)) | Select-Object -Last 1)
    $resolved = $resolved.Trim()
    if ($resolved -ne $remoteRoot -and -not $resolved.StartsWith("$remoteRoot/", [System.StringComparison]::Ordinal)) { throw "Remote path escapes the authorized project: $Path -> $resolved" }
    return $resolved
}

function To-WslPath([string]$Path) {
    $full = [System.IO.Path]::GetFullPath($Path)
    if ($full -notmatch "^[A-Za-z]:\\") { throw "Expected a Windows drive path: $full" }
    return "/mnt/$($full.Substring(0,1).ToLowerInvariant())/$($full.Substring(3).Replace('\','/'))"
}

function Assert-CompletedJobs {
    foreach ($id in @($ReuseJobId, $ComputeJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)) {
        if ($id -notmatch "^[0-9]+$") { throw "Job IDs must be numeric" }
    }
    if ($ChunkCount -lt 1 -or $ChunkCount -gt 20) { throw "ChunkCount must be from 1 to 20" }
    $ids = "$ReuseJobId,$ComputeJobId,$CellsValidationJobId,$AggregateJobId,$AggregateValidationJobId"
    $lines = Invoke-Papp @("ssh", $remoteTarget, "--", "sacct", "-X", "-n", "-P", "-j", $ids, "-o", "JobID,JobIDRaw,State,ExitCode")
    $rows = foreach ($line in $lines) {
        $fields = ([string]$line).Trim().Split("|")
        if ($fields.Count -ge 4 -and $fields[0]) { [pscustomobject]@{ Id = $fields[0]; Raw = $fields[1]; State = $fields[2]; Exit = $fields[3] } }
    }
    $expectedArray = @(0..($ChunkCount - 1) | ForEach-Object { "${ComputeJobId}_$_" })
    $actualArray = @($rows | Where-Object { $_.Id -match "^$([regex]::Escape($ComputeJobId))_[0-9]+$" } | ForEach-Object { $_.Id } | Sort-Object -Unique)
    if ($actualArray.Count -ne $ChunkCount -or @($expectedArray | Where-Object { $_ -notin $actualArray }).Count) { throw "Compute array is incomplete" }
    $requiredIds = @($ReuseJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId) + $expectedArray
    foreach ($id in $requiredIds) {
        $match = @($rows | Where-Object { $_.Id -eq $id })
        if ($match.Count -ne 1 -or $match[0].State -ne "COMPLETED" -or $match[0].Exit -ne "0:0") { throw "Required job is not complete: $id" }
    }
}

function Pull-Tree([string]$RemotePath, [string]$LocalPath, [string]$Expected) {
    $remote = Resolve-Remote $RemotePath
    $local = Assert-LocalPath $LocalPath $Expected
    $source = "$remoteTarget`:$remote/"
    $destination = "$(To-WslPath $local)/"
    Invoke-Papp @("rsync", "--dry-run", "--checksum", "-z", $source, $destination) | ForEach-Object { Write-Host $_ }
    if ($DryRun) { return }
    New-Item -ItemType Directory -Path $local -Force | Out-Null
    Assert-LocalPath $local $Expected | Out-Null
    Invoke-Papp @("rsync", "--checksum", "-z", $source, $destination) | ForEach-Object { Write-Host $_ }
}

Assert-CompletedJobs
if ((Resolve-Remote $remoteRoot) -ne $remoteRoot) { throw "Remote project root resolves unexpectedly" }
$remoteReceiptText = (Invoke-Papp @("ssh", $remoteTarget, "--", "cat", "--", (Resolve-Remote "$remoteOutput/validation.json"))) -join "`n"
$remoteReceipt = $remoteReceiptText | ConvertFrom-Json
if ($remoteReceipt.status -notin @("valid", "valid_with_warnings") -or [int]$remoteReceipt.error_count -ne 0 -or [int]$remoteReceipt.cell_count -ne 303 -or [int]$remoteReceipt.artifacts.summary.rows -ne 303 -or [int]$remoteReceipt.artifacts.age_distributions.rows -ne 12120) { throw "Remote final validation gate has not passed" }
$python = [System.IO.Path]::GetFullPath((Join-Path $projectRoot ".conda-env\python.exe"))
if (-not (Test-Path -LiteralPath $python -PathType Leaf)) { throw "Project-local Python is unavailable" }
$localProvenanceText = & $python -B -c "import json,sys; from experiments.free_npi_on_screening_continuations.configuration import load_settings; s=load_settings(sys.argv[1]); print(json.dumps({'config_sha256':s.config_sha256,'code_sha256':s.code_sha256,'source_summary_sha256':s.source_summary_sha256}))" $Version
if ($LASTEXITCODE -ne 0) { throw "Local provenance calculation failed" }
$localProvenance = ($localProvenanceText -join "`n") | ConvertFrom-Json
if ($remoteReceipt.config_sha256 -ne $localProvenance.config_sha256 -or $remoteReceipt.code_sha256 -ne $localProvenance.code_sha256 -or $remoteReceipt.source.summary_sha256 -ne $localProvenance.source_summary_sha256) { throw "Remote results differ from current local code, config, or source" }
Pull-Tree $remoteOutput $localOutput $localOutput
Pull-Tree $remoteLogs $localLogs $localLogs
if ($DryRun) { return }
& $python -B -m experiments.free_npi_on_screening_continuations.postprocess --version $Version --stage validate-aggregate --check-only
if ($LASTEXITCODE -ne 0) { throw "Local aggregate validation failed after synchronization" }
Write-Host "Validated synchronization complete: $Version"
