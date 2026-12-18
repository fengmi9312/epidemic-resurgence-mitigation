[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)][string]$PreflightJobId,
    [Parameter(Mandatory = $true)][string]$ComputeJobId,
    [Parameter(Mandatory = $true)][string]$CellsValidationJobId,
    [Parameter(Mandatory = $true)][string]$AggregateJobId,
    [Parameter(Mandatory = $true)][string]$AggregateValidationJobId,
    [string]$Config = 'config/experiments/joint_vaccination_transition_v3_refinement.json',
    [int]$ChunkCount = 36,
    [ValidateRange(1, 96)][int]$LocalWorkers = 8,
    [string]$StderrExplanation = '',
    [switch]$DryRun
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$remoteTarget = 't6s009077@bscc-t6'
$remoteRoot = '/public5/home/t6s009077/Containment-of-Second-Wave-Dynamics'
$projectRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..\..')).TrimEnd('\')
$python = Join-Path $projectRoot '.conda-env\python.exe'

function Invoke-Papp([string[]]$Arguments) {
    $result = & wsl.exe --exec /usr/local/bin/papp_cloud @Arguments
    if ($LASTEXITCODE -ne 0) { throw "papp_cloud failed with exit code $LASTEXITCODE" }
    return @($result)
}

function Assert-LocalPath([string]$Path) {
    $resolved = [IO.Path]::GetFullPath($Path).TrimEnd('\')
    if ($resolved -ne $projectRoot -and -not $resolved.StartsWith("$projectRoot\", [StringComparison]::OrdinalIgnoreCase)) { throw "Local path escapes repository: $resolved" }
    $cursor = $resolved
    while ($true) {
        if ((Test-Path -LiteralPath $cursor) -and (((Get-Item -LiteralPath $cursor -Force).Attributes -band [IO.FileAttributes]::ReparsePoint) -ne 0)) { throw "Refusing local reparse point: $cursor" }
        if ($cursor -eq $projectRoot) { break }
        $cursor = [IO.Directory]::GetParent($cursor).FullName.TrimEnd('\')
    }
    return $resolved
}

function Resolve-RemotePath([string]$Path) {
    $resolved = [string]((Invoke-Papp @('ssh', $remoteTarget, '--', 'realpath', '-m', $Path)) | Select-Object -Last 1)
    $resolved = $resolved.Trim()
    if ($resolved -ne $remoteRoot -and -not $resolved.StartsWith("$remoteRoot/", [StringComparison]::Ordinal)) { throw "Remote path escapes authorized root: $resolved" }
    return $resolved
}

function Read-RemoteJson([string]$Path) {
    $resolved = Resolve-RemotePath $Path
    return ((Invoke-Papp @('ssh', $remoteTarget, '--', 'cat', '--', $resolved)) -join "`n") | ConvertFrom-Json
}

function Remote-Hash([string]$Path) {
    $resolved = Resolve-RemotePath $Path
    $digest = ((Invoke-Papp @('ssh', $remoteTarget, '--', 'sha256sum', '--', $resolved)) -join "`n").Split(' ')[0]
    if ($digest -notmatch '^[0-9a-f]{64}$') { throw "Invalid remote digest: $resolved" }
    return $digest
}

function Assert-RefinementAudit($Gate, [string]$Version, [double]$Tolerance) {
    if ([double]::IsNaN($Tolerance) -or [double]::IsInfinity($Tolerance) -or $Tolerance -le 0) { throw 'Invalid frozen audit tolerance' }
    $numericKeys = @('max_neighbor_scaled_gap')
    if ($Version -eq 'v3_refinement') { $numericKeys += @('max_local_scaled_gap', 'local_audit_coverage_count', 'local_audit_expected_count', 'local_audit_comparison_count', 'local_audit_skipped_sufficient_count', 'local_audit_evaluation_failure_count', 'local_audit_unsuccessful_count') }
    foreach ($key in $numericKeys) {
        if ($null -eq $Gate.$key -or $Gate.$key -is [bool] -or $Gate.$key -isnot [ValueType]) { throw "Missing or nonnumeric audit field: $key" }
    }
    $gap = [double]$Gate.max_neighbor_scaled_gap
    if ([double]::IsNaN($gap) -or [double]::IsInfinity($gap) -or $gap -lt 0 -or $gap -gt $Tolerance) { throw 'Independent neighbor audit failed' }
    if ($Version -ne 'v3_refinement') { return }
    $localGap = [double]$Gate.max_local_scaled_gap
    if ([double]::IsNaN($localGap) -or [double]::IsInfinity($localGap) -or $localGap -lt 0 -or $localGap -gt $Tolerance) { throw 'Independent local-search audit failed' }
    foreach ($key in @('local_audit_coverage_count', 'local_audit_expected_count', 'local_audit_comparison_count', 'local_audit_skipped_sufficient_count', 'local_audit_evaluation_failure_count', 'local_audit_unsuccessful_count')) {
        $value = [double]$Gate.$key
        if ([double]::IsNaN($value) -or [double]::IsInfinity($value) -or $value -lt 0 -or [Math]::Floor($value) -ne $value) { throw "Invalid local-search audit count: $key" }
    }
    if ($Gate.local_audit_coverage_count -ne $Gate.local_audit_expected_count -or
        ($Gate.local_audit_coverage_count + $Gate.local_audit_skipped_sufficient_count) -ne 367236 -or
        $Gate.local_audit_comparison_count -lt $Gate.local_audit_coverage_count -or
        $Gate.local_audit_evaluation_failure_count -ne 0) { throw 'Independent local-search audit does not cover every shortage cell without evaluation failures' }
}

$jobIds = @($PreflightJobId, $ComputeJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)
foreach ($jobId in $jobIds) { if ($jobId -notmatch '^[0-9]+$') { throw 'Every SLURM job ID must be numeric' } }
if (@($jobIds | Select-Object -Unique).Count -ne 5 -or $ChunkCount -ne 36) { throw 'Five distinct job IDs and 36 compute chunks are required' }
Assert-LocalPath $projectRoot | Out-Null
$configRelative = $Config.Replace('\', '/')
if ($configRelative -notmatch '^config/experiments/[A-Za-z0-9_.-]+\.json$') { throw 'Config must be a repository config/experiments JSON path' }
$configPath = Assert-LocalPath (Join-Path $projectRoot $configRelative)
$settings = Get-Content -LiteralPath $configPath -Raw | ConvertFrom-Json
$version = [string]$settings.version
$relativeOutput = [string]$settings.artifacts.output_root
$relativeLogs = [string]$settings.artifacts.log_root
if ($version -notin @('v2_refinement', 'v3_refinement') -or $relativeOutput -ne "outputs/joint_vaccination_transition/$version" -or $relativeLogs -ne "logs/joint_vaccination_transition/$version") { throw 'Refinement must use matching isolated versioned output and log roots' }
if ((Resolve-RemotePath $remoteRoot) -ne $remoteRoot) { throw 'Remote root changed' }
$claim = Read-RemoteJson "$remoteRoot/$relativeLogs/submission_claim.json"
if (-not ([string]$claim.receipt).StartsWith("$remoteRoot/$relativeLogs/submissions/", [StringComparison]::Ordinal)) { throw 'Submission receipt is outside the selected run' }
$submission = Read-RemoteJson $claim.receipt
if ($submission.status -ne 'submitted' -or $submission.version -ne $version -or $submission.jobs.Count -ne 5 -or $submission.output_root -ne $relativeOutput -or $submission.log_root -ne $relativeLogs -or $submission.config -ne $configRelative -or $submission.manifest_sha256 -ne $claim.manifest_sha256) { throw 'The selected run lacks its complete accepted submission receipt' }
$stages = @('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
for ($i = 0; $i -lt 5; $i++) {
    $job = $submission.jobs[$i]
    $dependency = if ($i -eq 0) { $null } else { $jobIds[$i - 1] }
    if ($job.stage -ne $stages[$i] -or $job.id -ne $jobIds[$i] -or $job.depends_on -ne $dependency) { throw 'Stage job IDs do not match the accepted dependency chain' }
}
$accounting = Invoke-Papp @('ssh', $remoteTarget, '--', 'sacct', '-X', '-n', '-P', '-j', ($jobIds -join ','), '-o', 'JobID,JobIDRaw,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NNodes')
$records = @{}
foreach ($line in $accounting) {
    $fields = ([string]$line).Trim().Split('|')
    if ($fields.Count -ge 10 -and $fields[0]) { $records[$fields[0]] = $fields }
}
$requiredIds = @($PreflightJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId) + @(0..35 | ForEach-Object { "${ComputeJobId}_$_" })
if (@($records.Keys | Where-Object { $_ -match "^${ComputeJobId}_[0-9]+$" }).Count -ne 36) { throw 'Scheduler array-element count is incomplete' }
foreach ($jobId in $requiredIds) {
    if (-not $records.ContainsKey($jobId) -or $records[$jobId][2] -ne 'COMPLETED' -or $records[$jobId][3] -ne '0:0') { throw "Required job is not COMPLETED 0:0: $jobId" }
}
if ($records.ContainsKey($ComputeJobId) -and ($records[$ComputeJobId][2] -ne 'COMPLETED' -or $records[$ComputeJobId][3] -ne '0:0')) { throw 'Compute array parent is not successful' }

$remoteManifest = Read-RemoteJson "$remoteRoot/$relativeOutput/input_manifest.json"
$manifestHash = Remote-Hash "$remoteRoot/$relativeOutput/input_manifest.json"
if ($manifestHash -ne $submission.manifest_sha256 -or $remoteManifest.version -ne $version) { throw 'Input manifest differs from accepted submission' }
$seedKeys = @($remoteManifest.seed_binding.PSObject.Properties.Name)
if ($seedKeys.Count -eq 0) { throw 'Input manifest lacks seed provenance' }
$seedBinding = @{}
foreach ($key in $seedKeys) {
    $seedBinding[$key] = $remoteManifest.seed_binding.$key
    if ($key -notmatch '^(seed|lineage)_[a-z_]+_sha256$' -or $seedBinding[$key] -notmatch '^[0-9a-f]{64}$') { throw "Invalid seed provenance: $key" }
}
$preflight = Read-RemoteJson "$remoteRoot/$relativeOutput/preflight.json"
$adoption = Read-RemoteJson "$remoteRoot/$relativeOutput/adoption.json"
$cellsValidation = Read-RemoteJson "$remoteRoot/$relativeOutput/cells_validation.json"
$remoteValidation = Read-RemoteJson "$remoteRoot/$relativeOutput/validation.json"
foreach ($gate in @($preflight, $adoption, $cellsValidation, $remoteValidation)) {
    if ($gate.status -notin @('valid', 'valid_with_warnings') -or $gate.error_count -ne 0 -or $gate.manifest_sha256 -ne $manifestHash) { throw 'Required hard gate is invalid or has different provenance' }
    foreach ($key in $seedKeys) { if ($gate.$key -ne $seedBinding[$key]) { throw "Hard gate seed provenance mismatch: $key" } }
    if ($gate.row_count -ne 3636 -or $gate.cell_count -ne 367236) { throw 'Validated row/cell counts do not cover the production grid' }
}
if ($preflight.adoption_sha256 -ne (Remote-Hash "$remoteRoot/$relativeOutput/adoption.json") -or $preflight.prepared_sha256 -ne (Remote-Hash "$remoteRoot/$relativeOutput/prepared.json.gz")) { throw 'Preflight adoption/prepared hashes differ' }
if ($remoteValidation.summary_rows -ne 367236) { throw 'Validated aggregate summary is incomplete' }
if ($remoteValidation.cells_validation_sha256 -ne (Remote-Hash "$remoteRoot/$relativeOutput/cells_validation.json")) { throw 'Aggregate receipt does not bind the full cell-validation gate' }
foreach ($gate in @($cellsValidation, $remoteValidation)) { Assert-RefinementAudit $gate $version ([double]$settings.refinement.acceptance_scaled_tolerance) }
if ($version -eq 'v3_refinement') {
    foreach ($key in @('max_local_scaled_gap', 'local_audit_coverage_count', 'local_audit_expected_count', 'local_audit_comparison_count', 'local_audit_skipped_sufficient_count', 'local_audit_evaluation_failure_count', 'local_audit_unsuccessful_count')) {
        if ($cellsValidation.$key -ne $remoteValidation.$key) { throw "Local-search audit differs between cell and aggregate gates: $key" }
    }
}

$stderrPaths = @()
foreach ($job in $submission.jobs) {
    if ($job.stage -eq 'compute') {
        $stderrPaths += @(0..35 | ForEach-Object { ([string]$job.stderr).Replace('%A', [string]$job.id).Replace('%a', [string]$_) })
    } else { $stderrPaths += ([string]$job.stderr).Replace('%A', [string]$job.id) }
}
# Serial stages use an explicit _serial suffix, independent of Slurm's %a rules.
foreach ($path in $stderrPaths) {
    if (-not $path.StartsWith("$remoteRoot/$relativeLogs/slurm/", [StringComparison]::Ordinal)) { throw 'stderr path escapes the selected run' }
    Resolve-RemotePath $path | Out-Null
}
$sizes = Invoke-Papp (@('ssh', $remoteTarget, '--', 'stat', '--format=%s:%n', '--') + $stderrPaths)
if ($sizes.Count -ne 40) { throw 'Missing required stderr files' }
$nonemptyStderr = @($sizes | Where-Object { $_ -notmatch '^0:' })
if ($nonemptyStderr.Count -gt 0 -and [string]::IsNullOrWhiteSpace($StderrExplanation)) { throw "Nonempty stderr requires inspection and an explicit explanation: $($nonemptyStderr -join ', ')" }
if (-not (Test-Path -LiteralPath $python -PathType Leaf)) { throw 'Local project Python is unavailable' }

Push-Location $projectRoot
try {
    $manifestText = & $python -B -c 'import json,sys; from experiments.joint_vaccination_transition.refinement_configuration import build_manifest; print(json.dumps(build_manifest(sys.argv[1],write=False)))' $configPath
    if ($LASTEXITCODE -ne 0) { throw 'Cannot establish local scientific provenance' }
    $localManifest = ($manifestText -join "`n") | ConvertFrom-Json
    if ($manifestHash -ne $localManifest.sha256) { throw 'Remote provenance differs from local source/configuration/inputs' }
    if (@($localManifest.manifest.seed_binding.PSObject.Properties.Name).Count -ne $seedKeys.Count) { throw 'Seed provenance key inventory differs from local configuration' }
    foreach ($key in $seedKeys) { if ($localManifest.manifest.seed_binding.$key -ne $seedBinding[$key]) { throw "Seed provenance differs from local configuration: $key" } }
    # The existing client accepts one exclusion; reject a remote sync tree to protect local receipts.
    $remoteSyncPath = Resolve-RemotePath "$remoteRoot/$relativeLogs/sync"
    Invoke-Papp @('ssh', $remoteTarget, '--', 'test', '!', '-e', $remoteSyncPath) | Out-Null
    $transfers = foreach ($relative in @($relativeOutput, $relativeLogs)) {
        $remotePath = Resolve-RemotePath "$remoteRoot/$relative"
        $localPath = Assert-LocalPath (Join-Path $projectRoot $relative)
        $localWsl = '/mnt/' + $localPath.Substring(0, 1).ToLowerInvariant() + '/' + $localPath.Substring(3).Replace('\', '/') + '/'
        $exclude = if ($relative -eq $relativeOutput) { '/checkpoints/' } else { '/runtime/' }
        [pscustomobject]@{ Relative = $relative; LocalPath = $localPath; Arguments = @('--exclude', $exclude, "$remoteTarget`:$remotePath/", $localWsl) }
    }
    $followupWatch = [Diagnostics.Stopwatch]::StartNew()
    $previewWatch = [Diagnostics.Stopwatch]::StartNew()
    foreach ($transfer in $transfers) {
        Write-Host "[$($transfer.Relative)] transfer preview"
        Invoke-Papp (@('rsync', '--dry-run', '-z') + $transfer.Arguments) | ForEach-Object { Write-Host $_ }
    }
    $previewWatch.Stop()
    if ($DryRun) { Write-Host 'Dry run complete; no local files changed.'; return }
    $syncWatch = [Diagnostics.Stopwatch]::StartNew()
    foreach ($transfer in $transfers) {
        Assert-LocalPath $transfer.LocalPath | Out-Null
        New-Item -ItemType Directory -Path $transfer.LocalPath -Force | Out-Null
        Invoke-Papp (@('rsync', '-z') + $transfer.Arguments) | ForEach-Object { Write-Host $_ }
    }
    $syncWatch.Stop()
    $validationWatch = [Diagnostics.Stopwatch]::StartNew()
    $manifestPath = Assert-LocalPath (Join-Path $projectRoot "$relativeOutput/input_manifest.json")
    if ((Get-FileHash -LiteralPath $manifestPath -Algorithm SHA256).Hash.ToLowerInvariant() -ne $manifestHash) { throw 'Transferred provenance differs from accepted submission' }
    $previousPin = $env:JOINT_REFINEMENT_MANIFEST_SHA256
    try {
        $env:JOINT_REFINEMENT_MANIFEST_SHA256 = $manifestHash
        & $python -B -m experiments.joint_vaccination_transition.refinement_run --config $configPath --stage validate-aggregate --check-only --workers $LocalWorkers
        if ($LASTEXITCODE -ne 0) { throw 'Synchronized local hard validation failed' }
    } finally { $env:JOINT_REFINEMENT_MANIFEST_SHA256 = $previousPin }
    if ((Get-FileHash -LiteralPath $manifestPath -Algorithm SHA256).Hash.ToLowerInvariant() -ne $manifestHash) { throw 'Accepted provenance changed during local validation' }
    $validationWatch.Stop()
    $syncRoot = Assert-LocalPath (Join-Path $projectRoot "$relativeLogs/sync")
    New-Item -ItemType Directory -Path $syncRoot -Force | Out-Null
    $stamp = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssZ')
    $accountingPath = Assert-LocalPath (Join-Path $syncRoot "sacct_$stamp.txt")
    $accounting | Set-Content -LiteralPath $accountingPath -Encoding utf8
    $receiptPath = Assert-LocalPath (Join-Path $syncRoot "sync_$stamp.json")
    [ordered]@{
        status = 'complete'; synchronized_at_utc = (Get-Date).ToUniversalTime().ToString('o')
        job_ids = $jobIds; chunk_count = 36; manifest_sha256 = $manifestHash; seed_binding = $seedBinding
        config = $configRelative; version = $version; row_count = 3636; cell_count = 367236; summary_rows = 367236
        output_root = $relativeOutput; scheduler_accounting = $accountingPath
        transfer_preview_seconds = $previewWatch.Elapsed.TotalSeconds; synchronization_seconds = $syncWatch.Elapsed.TotalSeconds
        local_validation_seconds = $validationWatch.Elapsed.TotalSeconds; total_followup_seconds = $followupWatch.Elapsed.TotalSeconds
        required_stderr_count = 40; nonempty_stderr = $nonemptyStderr; stderr_explanation = $StderrExplanation
    } | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $receiptPath -Encoding utf8
    Write-Host "Verified local refined joint-vaccination/transition results: $receiptPath"
} finally { Pop-Location }
