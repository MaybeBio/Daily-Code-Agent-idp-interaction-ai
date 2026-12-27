<#
.SYNOPSIS
    Run the checks CI runs, and report each one's exit code.

.DESCRIPTION
    Every check here is also a step in .github/workflows/ci.yml. Running them
    one at a time by hand is how a failing gate gets read as a passing one:
    the output of a Rust tool is coloured, so a line reading `error[E0433]`
    does not begin with the word `error` at all, and a grep for `^error`
    counts zero while the command exits 101. A grep count is not a pass. The
    exit code is. This script reads nothing but exit codes and prints them.

    What it covers:

      root       fmt, clippy, test, doc   (crates/)
      app        fmt, clippy, test, doc   (app/)
      datasets   fmt, clippy, test, doc   (datasets/)
      training   fmt, clippy, test, doc   (training/)
      deny       cargo deny check licenses bans sources advisories

    `app/` was left out of this script when it was written, on the grounds
    that the desktop app needs trunk, the wasm32-unknown-unknown target and a
    Mol* fetch. That is true of *bundling* it, and not of these four checks:
    `cargo fmt`, `clippy`, `test` and `doc` on that workspace need none of it.
    Leaving it out hid a rustdoc error -- public documentation linking to a
    private module -- that no check anywhere was running, because the Desktop
    app CI job builds and does not `cargo doc`. So it is in.

    What it does not cover, and CI does:

      * Bundling the desktop app and building the wasm UI. Those do need
        trunk, the wasm32 target and the Mol* fetch, and they are left to the
        "Desktop app" job rather than half-run here.
      * The MSRV build, the container image, the Python bindings and the
        release signing. Those are separate CI jobs on their own runners.

    So a clean run here means the Rust workspaces are clean, not that CI will
    be green.

    `cargo doc` caches: after a run that failed, a second run can print
    nothing while still reporting the failure, which reads as success to the
    eye. Another reason to go by the exit code.

    Do not redirect this script's output (`2>$null`, `*>file`, `| tee`).
    Cargo writes its progress to stderr and PowerShell turns a native
    program's stderr into NativeCommandError records, so the run reports
    failure even where cargo exited 0.

.PARAMETER RootOnly
    Run only the root workspace's four checks and cargo deny. Faster, and
    enough while working in crates/ alone -- but app/, datasets/ and training/
    have each broken on a doc link that the root workspace never sees, so run
    the whole thing before pushing.

.PARAMETER SkipDoc
    Leave out the rustdoc checks. They are the slowest of the four and the
    only ones that catch a broken intra-doc link, so this is for a fast loop,
    not for a final check.

.EXAMPLE
    ./scripts/gate.ps1

.EXAMPLE
    ./scripts/gate.ps1 -RootOnly -SkipDoc
#>
[CmdletBinding()]
param(
    [switch] $RootOnly,
    [switch] $SkipDoc
)

# Not 'Stop': a failing check is the thing this script is here to report, not
# an error that should abort it. Every failure is collected and printed at the
# end, so one broken workspace does not hide another.
$ErrorActionPreference = 'Continue'

$repo = Split-Path $PSScriptRoot -Parent
$results = [System.Collections.Generic.List[object]]::new()

function Invoke-Gate {
    param(
        [string] $Name,
        [string] $Directory,
        [string[]] $Arguments,
        [hashtable] $Environment = @{}
    )

    Write-Host ''
    Write-Host "=== $Name : cargo $($Arguments -join ' ')" -ForegroundColor Cyan

    $saved = @{}
    foreach ($key in $Environment.Keys) {
        $saved[$key] = [Environment]::GetEnvironmentVariable($key)
        Set-Item -Path "env:$key" -Value $Environment[$key]
    }

    Push-Location (Join-Path $repo $Directory)
    try {
        $started = Get-Date
        & cargo @Arguments
        $code = $LASTEXITCODE
        $elapsed = (Get-Date) - $started
    } finally {
        Pop-Location
        foreach ($key in $saved.Keys) {
            if ($null -eq $saved[$key]) {
                Remove-Item -Path "env:$key" -ErrorAction SilentlyContinue
            } else {
                Set-Item -Path "env:$key" -Value $saved[$key]
            }
        }
    }

    $results.Add([pscustomobject]@{
        Check   = $Name
        Command = "cargo $($Arguments -join ' ')"
        Exit    = $code
        Seconds = [math]::Round($elapsed.TotalSeconds, 1)
    })
    return $code
}

$workspaces = if ($RootOnly) { @(@{ Name = 'root'; Dir = '.' }) } else {
    @(
        @{ Name = 'root';     Dir = '.' },
        @{ Name = 'app';      Dir = 'app' },
        @{ Name = 'datasets'; Dir = 'datasets' },
        @{ Name = 'training'; Dir = 'training' }
    )
}

foreach ($workspace in $workspaces) {
    $null = Invoke-Gate "$($workspace.Name) fmt" $workspace.Dir @('fmt', '--all', '--check')
    $null = Invoke-Gate "$($workspace.Name) clippy" $workspace.Dir `
        @('clippy', '--workspace', '--all-targets', '--locked', '--', '-D', 'warnings')
    $null = Invoke-Gate "$($workspace.Name) test" $workspace.Dir @('test', '--workspace', '--locked')
    if (-not $SkipDoc) {
        $null = Invoke-Gate "$($workspace.Name) doc" $workspace.Dir `
            @('doc', '--workspace', '--no-deps', '--locked') @{ RUSTDOCFLAGS = '-D warnings' }
    }
}

# A check that could not run is not a check that passed. If cargo-deny is not
# installed, say so and fail, rather than quietly leaving the licence, bans,
# sources and advisory checks out of the total.
if (Get-Command cargo-deny -ErrorAction SilentlyContinue) {
    $null = Invoke-Gate 'deny' '.' @('deny', 'check', 'licenses', 'bans', 'sources', 'advisories')
} else {
    Write-Host ''
    Write-Host '=== deny : cargo-deny is not installed' -ForegroundColor Yellow
    Write-Host '    cargo install --locked cargo-deny' -ForegroundColor DarkGray
    $results.Add([pscustomobject]@{
        Check = 'deny'; Command = 'cargo deny (not installed)'; Exit = 127; Seconds = 0
    })
}

Write-Host ''
Write-Host '=== Exit codes' -ForegroundColor Cyan
foreach ($result in $results) {
    $colour = if ($result.Exit -eq 0) { 'Green' } else { 'Red' }
    Write-Host ("  {0,-18} {1,4}  {2,6}s  {3}" -f
        $result.Check, $result.Exit, $result.Seconds, $result.Command) -ForegroundColor $colour
}

$failed = @($results | Where-Object { $_.Exit -ne 0 })
Write-Host ''
if ($failed.Count -eq 0) {
    $skipped = @()
    if ($RootOnly) { $skipped += 'app, datasets and training' }
    if ($SkipDoc) { $skipped += 'the rustdoc checks' }
    $skipped += 'bundling the app, the wasm UI, MSRV, the container, the Python bindings and signing'
    Write-Host "All $($results.Count) checks exited 0. Not covered here: $($skipped -join '; ')." `
        -ForegroundColor Green
    exit 0
}

Write-Host "$($failed.Count) of $($results.Count) checks did not exit 0:" -ForegroundColor Red
foreach ($result in $failed) {
    Write-Host "  $($result.Check) exited $($result.Exit)" -ForegroundColor Red
}
exit 1
