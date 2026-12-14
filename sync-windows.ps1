# Run from PowerShell with Git for Windows installed. Only updates the public library.
param([string]$Destination = 'D:\Omics-Codons')

$ErrorActionPreference = 'Stop'
$Remote = 'https://github.com/Minkakaku/Omics-Codons.git'
if (-not (Get-Command git -CommandType Application -ErrorAction SilentlyContinue)) {
    throw 'Install Git for Windows and reopen PowerShell.'
}

if (-not (Test-Path -LiteralPath $Destination) -or
    ((Test-Path -LiteralPath $Destination -PathType Container) -and
     -not (Get-ChildItem -LiteralPath $Destination -Force | Select-Object -First 1))) {
    git clone --branch main -- $Remote $Destination
    if ($LASTEXITCODE -ne 0) { throw 'Clone failed.' }
} else {
    if (-not (Test-Path -LiteralPath (Join-Path $Destination '.git') -PathType Container)) {
        throw "Existing folder is not a Git clone. Left unchanged: $Destination"
    }
    $origin = git -C $Destination config --get remote.origin.url
    if ($LASTEXITCODE -ne 0 -or $origin -notin @($Remote, $Remote.Substring(0, $Remote.Length - 4), 'git@github.com:Minkakaku/Omics-Codons.git')) {
        throw 'Unexpected origin. Left unchanged.'
    }
    $branch = git -C $Destination branch --show-current
    if ($LASTEXITCODE -ne 0 -or $branch -cne 'main') { throw 'Switch to main before updating.' }
    $changes = git -C $Destination status --porcelain --untracked-files=normal
    if ($LASTEXITCODE -ne 0 -or $changes) { throw 'Check local changes before updating.' }
    git -C $Destination fetch origin main
    if ($LASTEXITCODE -ne 0) { throw 'Fetch failed.' }
    git -C $Destination merge-base --is-ancestor HEAD FETCH_HEAD
    if ($LASTEXITCODE -ne 0) { throw 'Local commits detected. Left unchanged.' }
    git -C $Destination merge --ff-only FETCH_HEAD
    if ($LASTEXITCODE -ne 0) { throw 'Fast-forward failed.' }
}

git -C $Destination log -1 --format="%h %s"
if ($LASTEXITCODE -ne 0) { throw 'Cannot read the local commit.' }
Write-Host "Synced $Destination"
