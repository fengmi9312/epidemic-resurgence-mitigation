[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)][string]$PreflightJobId,
    [Parameter(Mandatory = $true)][string]$ComputeJobId,
    [Parameter(Mandatory = $true)][string]$CellsValidationJobId,
    [Parameter(Mandatory = $true)][string]$AggregateJobId,
    [Parameter(Mandatory = $true)][string]$AggregateValidationJobId,
    [string]$Config = 'config/experiments/joint_vaccination_transition_v1.json',
    [ValidateSet('', 'r1')][string]$ValidationRevision = '',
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
    if ($resolved -ne $projectRoot -and -not $resolved.StartsWith("$projectRoot\", [StringComparison]::OrdinalIgnoreCase)) {
        throw "Local path escapes repository: $resolved"
    }
    $cursor = $resolved
    while ($true) {
        if ((Test-Path -LiteralPath $cursor) -and (((Get-Item -LiteralPath $cursor -Force).Attributes -band [IO.FileAttributes]::ReparsePoint) -ne 0)) {
            throw "Refusing local reparse point: $cursor"
        }
        if ($cursor -eq $projectRoot) { break }
        $cursor = [IO.Directory]::GetParent($cursor).FullName.TrimEnd('\')
    }
    return $resolved
}

function Resolve-RemotePath([string]$Path) {
    $resolved = [string]((Invoke-Papp @('ssh', $remoteTarget, '--', 'realpath', '-m', $Path)) | Select-Object -Last 1)
    $resolved = $resolved.Trim()
    if ($resolved -ne $remoteRoot -and -not $resolved.StartsWith("$remoteRoot/", [StringComparison]::Ordinal)) {
        throw "Remote path escapes authorized root: $resolved"
    }
    return $resolved
}

function Read-RemoteJson([string]$Path) {
    $resolved = Resolve-RemotePath $Path
    return ((Invoke-Papp @('ssh', $remoteTarget, '--', 'cat', '--', $resolved)) -join "`n") | ConvertFrom-Json
}

$jobIds = @($PreflightJobId, $ComputeJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)
foreach ($jobId in $jobIds) {
    if ($jobId -notmatch '^[0-9]+$') { throw 'Every SLURM job ID must be numeric' }
}
if (@($jobIds | Select-Object -Unique).Count -ne 5) { throw 'Five distinct stage job IDs are required' }
if ($ChunkCount -ne 36) { throw 'This production grid requires 36 compute chunks' }
Assert-LocalPath $projectRoot | Out-Null
$configRelative = $Config.Replace('\', '/')
if ($configRelative -notmatch '^config/experiments/[A-Za-z0-9_.-]+\.json$') { throw 'Config must be a repository config/experiments JSON path' }
$configPath = Assert-LocalPath (Join-Path $projectRoot $configRelative)
$settings = Get-Content -LiteralPath $configPath -Raw | ConvertFrom-Json
$relativeOutput = [string]$settings.artifacts.output_root
$relativeLogs = [string]$settings.artifacts.log_root
if ($relativeOutput -notmatch '^outputs/joint_vaccination_transition/(v1(?:_recovery[1-9][0-9]*)?)$') { throw 'Output root is not owned by this experiment' }
$runName = $Matches[1]
if ($relativeLogs -ne "logs/joint_vaccination_transition/$runName") { throw 'Output and log run roots differ' }
$isRecovery = $null -ne $settings.PSObject.Properties['recovery']
if ($isRecovery -ne ($runName -ne 'v1')) { throw 'Recovery must use isolated output and log roots' }
if ((Resolve-RemotePath $remoteRoot) -ne $remoteRoot) { throw 'Remote root changed' }
$claim = Read-RemoteJson "$remoteRoot/$relativeLogs/submission_claim.json"
$submission = Read-RemoteJson $claim.receipt
$stages = @('preflight', 'compute', 'validate-cells', 'aggregate', 'validate-aggregate')
if ($submission.status -ne 'submitted' -or $submission.jobs.Count -ne 5 -or $submission.output_root -ne $relativeOutput -or $submission.log_root -ne $relativeLogs -or $submission.manifest_sha256 -ne $claim.manifest_sha256) {
    throw 'The selected run lacks its complete accepted submission receipt'
}
if ($isRecovery -and $submission.config -ne $configRelative) { throw 'Recovery submission configuration differs from the selected configuration' }
$generationStageCount = if ($ValidationRevision) { 2 } else { 5 }
for ($i = 0; $i -lt $generationStageCount; $i++) {
    $job = $submission.jobs[$i]
    if ($job.stage -ne $stages[$i] -or $job.id -ne $jobIds[$i] -or ($i -gt 0 -and $job.depends_on -ne $jobIds[$i - 1])) { throw 'Stage job IDs do not match the accepted dependency chain' }
}
$gateRelative = $relativeOutput
$retryBinding = @{}
if ($ValidationRevision) {
    $gateRelative = "$relativeOutput/validation_revisions/$ValidationRevision"
    $retryLogs = "$relativeLogs/validation_revisions/$ValidationRevision"
    $retryClaim = Read-RemoteJson "$remoteRoot/$retryLogs/submission_claim.json"
    $retry = Read-RemoteJson $retryClaim.receipt
    $generationReceiptHash = ((Invoke-Papp @('ssh', $remoteTarget, '--', 'sha256sum', '--', (Resolve-RemotePath $claim.receipt))) -join "`n").Split(' ')[0]
    if ($retry.status -ne 'submitted' -or $retry.jobs.Count -ne 3 -or $retry.config -ne $configRelative -or $retry.output_root -ne $relativeOutput -or $retry.log_root -ne $relativeLogs -or $retry.manifest_sha256 -ne $submission.manifest_sha256 -or $retryClaim.manifest_sha256 -ne $submission.manifest_sha256 -or $retry.generation_submission_receipt -ne $claim.receipt -or $retry.generation_submission_sha256 -ne $generationReceiptHash -or $retry.inherited_jobs.preflight -ne $PreflightJobId -or $retry.inherited_jobs.compute -ne $ComputeJobId) {
        throw 'Validation retry lacks its accepted generation-linked submission receipt'
    }
    for ($i = 0; $i -lt 3; $i++) {
        $job = $retry.jobs[$i]
        $expectedDependency = if ($i -eq 0) { $null } else { $jobIds[$i + 1] }
        if ($job.stage -ne $stages[$i + 2] -or $job.id -ne $jobIds[$i + 2] -or $job.depends_on -ne $expectedDependency) { throw 'Validation retry IDs or dependencies differ from the accepted chain' }
    }
    $revisionPath = Resolve-RemotePath "$remoteRoot/$gateRelative/revision.json"
    $revision = Read-RemoteJson $revisionPath
    $revisionHash = ((Invoke-Papp @('ssh', $remoteTarget, '--', 'sha256sum', '--', $revisionPath)) -join "`n").Split(' ')[0]
    if ($revision.revision -ne $ValidationRevision -or $revision.generation_manifest_sha256 -ne $submission.manifest_sha256 -or $revisionHash -notmatch '^[0-9a-f]{64}$' -or $retry.validation_revision -ne $ValidationRevision -or $retryClaim.validation_revision -ne $ValidationRevision -or $retry.validation_revision_sha256 -ne $revisionHash -or $retryClaim.validation_revision_sha256 -ne $revisionHash) { throw 'Validation revision provenance differs from accepted retry' }
    $retryBinding = @{ validation_revision = $ValidationRevision; validation_revision_sha256 = $revisionHash }
    $generationManifest = Read-RemoteJson "$remoteRoot/$relativeOutput/input_manifest.json"
}
$accounting = Invoke-Papp @('ssh', $remoteTarget, '--', 'sacct', '-X', '-n', '-P', '-j', ($jobIds -join ','), '-o', 'JobID,JobIDRaw,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,NNodes')
$records = @{}
foreach ($line in $accounting) {
    $fields = ([string]$line).Trim().Split('|')
    if ($fields.Count -ge 10 -and $fields[0]) { $records[$fields[0]] = $fields }
}
$requiredIds = @($PreflightJobId, $CellsValidationJobId, $AggregateJobId, $AggregateValidationJobId)
$requiredIds += @(0..35 | ForEach-Object { "${ComputeJobId}_$_" })
$arrayRows = @($records.Keys | Where-Object { $_ -match "^${ComputeJobId}_[0-9]+$" })
if ($arrayRows.Count -ne 36) { throw 'Scheduler array-element count is incomplete' }
foreach ($jobId in $requiredIds) {
    if (-not $records.ContainsKey($jobId) -or $records[$jobId][2] -ne 'COMPLETED' -or $records[$jobId][3] -ne '0:0') {
        throw "Required job is not COMPLETED 0:0: $jobId"
    }
}
# Slurm may expose only array elements in allocation-level accounting.
if ($records.ContainsKey($ComputeJobId) -and ($records[$ComputeJobId][2] -ne 'COMPLETED' -or $records[$ComputeJobId][3] -ne '0:0')) {
    throw 'Compute array parent is not successful'
}
$remoteValidation = Read-RemoteJson "$remoteRoot/$gateRelative/validation.json"
if ($remoteValidation.manifest_sha256 -ne $submission.manifest_sha256) { throw 'Validation does not belong to the submitted manifest' }
$preflight = Read-RemoteJson "$remoteRoot/$relativeOutput/preflight.json"
$cellsValidation = Read-RemoteJson "$remoteRoot/$gateRelative/cells_validation.json"
if ($ValidationRevision) {
    $aggregateMetadata = Read-RemoteJson "$remoteRoot/$gateRelative/run_metadata.json"
    foreach ($gate in @($cellsValidation, $aggregateMetadata, $remoteValidation)) {
        foreach ($key in $retryBinding.Keys) {
            if ($gate.$key -ne $retryBinding[$key] -or $gate.manifest_sha256 -ne $submission.manifest_sha256) { throw 'Revised gate belongs to another generation or validation revision' }
        }
    }
}
foreach ($gate in @($preflight, $cellsValidation, $remoteValidation)) {
    if ($gate.status -notin @('valid', 'valid_with_warnings') -or $gate.error_count -ne 0 -or $gate.manifest_sha256 -ne $remoteValidation.manifest_sha256) {
        throw 'A required hard validation gate is invalid or has different provenance'
    }
}
$recoveryBinding = @{}
if ($isRecovery) {
    $adoptionPath = Resolve-RemotePath "$remoteRoot/$relativeOutput/recovery_adoption.json"
    $adoption = Read-RemoteJson $adoptionPath
    $adoptionHash = ((Invoke-Papp @('ssh', $remoteTarget, '--', 'sha256sum', '--', $adoptionPath)) -join "`n").Split(' ')[0]
    if ($adoption.status -ne 'valid' -or $adoption.error_count -ne 0 -or $adoption.manifest_sha256 -ne $remoteValidation.manifest_sha256 -or $adoption.original_manifest_sha256 -ne $settings.recovery.original_manifest_sha256 -or $adoptionHash -notmatch '^[0-9a-f]{64}$') { throw 'Recovery adoption gate is invalid' }
    $recoveryBinding = @{ recovery_adoption_sha256 = $adoptionHash; original_manifest_sha256 = $adoption.original_manifest_sha256; original_source_fingerprint = $adoption.original_source_fingerprint }
    foreach ($gate in @($preflight, $cellsValidation, $remoteValidation)) {
        foreach ($key in $recoveryBinding.Keys) {
            if ($gate.$key -ne $recoveryBinding[$key]) { throw "Hard gate recovery binding mismatch: $key" }
        }
    }
}
foreach ($gate in @($cellsValidation, $remoteValidation)) {
    if ($gate.row_count -ne 3636 -or $gate.cell_count -ne 367236) { throw 'Validated row/cell counts do not cover the production grid' }
}
if ($remoteValidation.summary_rows -ne 367236) { throw 'Validated aggregate summary is incomplete' }
$schedulerLogRoots = @("$relativeLogs/slurm")
if ($ValidationRevision) { $schedulerLogRoots += "$retryLogs/slurm" }
$nonemptyFiles = foreach ($relative in $schedulerLogRoots) {
    $remoteSlurmLogs = Resolve-RemotePath "$remoteRoot/$relative"
    Invoke-Papp @('ssh', $remoteTarget, '--', 'find', $remoteSlurmLogs, '-maxdepth', '1', '-type', 'f', '-size', '+0c')
}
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
    if ($ValidationRevision) {
        $payload = @{ manifest = $generationManifest; revision = $revision } | ConvertTo-Json -Depth 100
        $payload | & $python -B -c 'import json,sys; from experiments.joint_vaccination_transition.configuration import load_settings; from experiments.joint_vaccination_transition.validation_revision import verify_validation_revision_payload; p=json.load(sys.stdin); verify_validation_revision_payload(load_settings(sys.argv[1]),p["manifest"],p["revision"])' $configPath
        if ($LASTEXITCODE -ne 0) { throw 'Local code/inputs do not match the generation and validation revision' }
        $localManifest = [pscustomobject]@{ sha256 = $revision.generation_manifest_sha256 }
    } else {
        $manifestText = & $python -B -c 'import json,sys; from experiments.joint_vaccination_transition.run import build_manifest; print(json.dumps(build_manifest(sys.argv[1],write=False)))' $configPath
        if ($LASTEXITCODE -ne 0) { throw 'Cannot establish local scientific provenance' }
        $localManifest = ($manifestText -join "`n") | ConvertFrom-Json
    }
    if ($remoteValidation.manifest_sha256 -ne $localManifest.sha256) {
        throw 'Remote provenance differs from current local source/configuration/inputs'
    }
    $transfers = foreach ($relative in @($relativeOutput, $relativeLogs)) {
        $remotePath = Resolve-RemotePath "$remoteRoot/$relative"
        $localPath = Assert-LocalPath (Join-Path $projectRoot $relative)
        $localWsl = '/mnt/' + $localPath.Substring(0, 1).ToLowerInvariant() + '/' + $localPath.Substring(3).Replace('\', '/') + '/'
        [pscustomobject]@{ Relative = $relative; LocalPath = $localPath; Arguments = @('--exclude', '/runtime/', '--exclude', '/sync/', '--exclude', '/validation_revisions/*/runtime/', '--exclude', '/validation_revisions/*/sync/', "$remoteTarget`:$remotePath/", $localWsl) }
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
    $pinnedLocalFiles = @{}
    $pinnedLocalFiles[(Assert-LocalPath (Join-Path $projectRoot "$relativeOutput/input_manifest.json"))] = $localManifest.sha256
    if ($ValidationRevision) { $pinnedLocalFiles[(Assert-LocalPath (Join-Path $projectRoot "$gateRelative/revision.json"))] = $retryBinding.validation_revision_sha256 }
    foreach ($path in $pinnedLocalFiles.Keys) {
        if ((Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant() -ne $pinnedLocalFiles[$path]) { throw 'Transferred provenance differs from accepted submission pins' }
    }
    $validationArguments = @('--config', $configPath, '--stage', 'validate-aggregate', '--check-only', '--workers', $LocalWorkers)
    if ($ValidationRevision) { $validationArguments += @('--validation-revision', $ValidationRevision) }
    $previousGenerationPin = $env:JOINT_TRANSITION_MANIFEST_SHA256
    $previousRevisionPin = $env:JOINT_TRANSITION_VALIDATION_REVISION_SHA256
    try {
        $env:JOINT_TRANSITION_MANIFEST_SHA256 = $localManifest.sha256
        if ($ValidationRevision) { $env:JOINT_TRANSITION_VALIDATION_REVISION_SHA256 = $retryBinding.validation_revision_sha256 }
        & $python -B -m experiments.joint_vaccination_transition.run @validationArguments
        if ($LASTEXITCODE -ne 0) { throw 'Synchronized local hard validation failed' }
    }
    finally {
        $env:JOINT_TRANSITION_MANIFEST_SHA256 = $previousGenerationPin
        $env:JOINT_TRANSITION_VALIDATION_REVISION_SHA256 = $previousRevisionPin
    }
    foreach ($path in $pinnedLocalFiles.Keys) {
        if ((Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant() -ne $pinnedLocalFiles[$path]) { throw 'Accepted provenance changed during local validation' }
    }
    $validationWatch.Stop()
    $syncRelative = if ($ValidationRevision) { "$retryLogs/sync" } else { "$relativeLogs/sync" }
    $syncRoot = Assert-LocalPath (Join-Path $projectRoot $syncRelative)
    New-Item -ItemType Directory -Path $syncRoot -Force | Out-Null
    $stamp = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssZ')
    $accountingPath = Assert-LocalPath (Join-Path $syncRoot "sacct_$stamp.txt")
    $accounting | Set-Content -LiteralPath $accountingPath -Encoding utf8
    $receiptPath = Assert-LocalPath (Join-Path $syncRoot "sync_$stamp.json")
    [ordered]@{
        status = 'complete'; synchronized_at_utc = (Get-Date).ToUniversalTime().ToString('o')
        job_ids = $jobIds; chunk_count = 36; manifest_sha256 = $localManifest.sha256
        config = $configRelative; recovery_binding = $recoveryBinding
        validation_revision_binding = $retryBinding
        row_count = 3636; cell_count = 367236; summary_rows = 367236
        output_root = $relativeOutput; scheduler_accounting = $accountingPath
        transfer_preview_seconds = $previewWatch.Elapsed.TotalSeconds
        synchronization_seconds = $syncWatch.Elapsed.TotalSeconds
        local_validation_seconds = $validationWatch.Elapsed.TotalSeconds
        total_followup_seconds = $followupWatch.Elapsed.TotalSeconds
        nonempty_stderr = $nonemptyStderr; stderr_explanation = $StderrExplanation
    } | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $receiptPath -Encoding utf8
    Write-Host "Verified local joint-vaccination/transition results: $receiptPath"
}
finally { Pop-Location }
