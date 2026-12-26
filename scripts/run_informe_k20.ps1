# B15: one benchmark run of the agent arms at k = 20 (evals/history.md, "B15 pre-registration: the agent arms of colitis at k = 20").
# Headless, with the Claude Code subscription login, one run at a time (never two claude -p at once):
#   scripts/run_informe_k20.ps1 -Run 2026-12-24_k20team1 -Mode team
#   scripts/run_informe_k20.ps1 -Run 2026-12-24_k20single -Mode single
# ATLAS_RUN_DIR isolates the run in runs/<Run> (the MCP servers of .mcp.json and the scripts read it), so the published run, runs/.current and the published report are not touched.
param(
  [Parameter(Mandatory = $true)][ValidatePattern('^\d{4}-\d{2}-\d{2}_[A-Za-z0-9]+$')][string]$Run,
  [ValidateSet('team', 'single')][string]$Mode = 'team',
  [string]$Model = 'claude-opus-5-5',          # the pre-registered orchestrator; amendment 1 of the pre-registration changes it for the four runs
  [double]$MaxBudgetUsd = 0                    # --max-budget-usd of the call; 0 = the cap of the B18 v2 pre-registration (team 15, single 10)
)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)
$env:Path = [Environment]::GetEnvironmentVariable("Path", "User") + ";" + [Environment]::GetEnvironmentVariable("Path", "Machine") + ";" + $env:Path
if (-not (Get-Command uv -ErrorAction SilentlyContinue)) { throw "uv not found on PATH" }
$claude = (Get-Command claude -ErrorAction SilentlyContinue).Source
if (-not $claude) {
  $claude = Get-ChildItem "$env:LOCALAPPDATA\Claude-Data\*\claude-code\*\*\claude.exe" -ErrorAction SilentlyContinue |
            Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
}
if (-not $claude) { throw "Claude Code CLI not found" }
$runDir = Join-Path "runs" $Run
if (Test-Path $runDir) { throw "$runDir already exists: a run folder is never reused" }
New-Item -ItemType Directory -Path $runDir | Out-Null
$env:ATLAS_RUN_DIR = $Run
$env:ATLAS_TARGET_RULE = "front_page"     # verify.py final does not apply the decision rule of decision.py to the 20 targets of the front page
# integrate.py rewrites the analysis_ranking records of the shared graph (same ids, new date), so the graph file would no longer have the audited SHA-256: the isolation by ATLAS_RUN_DIR
# covers the run folder and the MCP servers, not that file. The launcher puts the exact bytes back when the run ends.
$graph = Join-Path (Get-Location) "data/graph/kg.sqlite"
$graphBefore = (Get-FileHash $graph -Algorithm SHA256).Hash
$graphCopy = "$graph.before_$Run"
Copy-Item $graph $graphCopy
$tools = "mcp__expression-mcp,mcp__kg-mcp,mcp__external-mcp,mcp__cell-mcp,mcp__pathway-mcp,Bash(uv run python scripts/*),PowerShell(uv run python scripts/*),Read,Write,Edit"
# Amendment 1 of the Block 18 v2 pre-registration (evals/history.md): the orchestrator wants to check that its run folder is isolated and was refused the shell commands that read
# ATLAS_RUN_DIR / CCRCC_RUN_DIR, runs/.current and git (two runs stopped for it before any specialist output). Read-only checks are now allowed; nothing else changes.
$checks = "Bash(echo *),Bash(cat runs/*),Bash(ls *),Bash(head *),Bash(git status*),Bash(git branch*),Bash(date*),PowerShell(Write-Output *),PowerShell(Get-Content runs/*),PowerShell(Get-ChildItem *),PowerShell(Select-Object *)"
$tools = "$tools,$checks"
if ($Mode -eq "team") { $cmd = "/informe_k20"; $allowed = "$tools,Agent,Task"; $cap = 15 } else { $cmd = "/informe_single_k20"; $allowed = $tools; $cap = 10 }
if ($MaxBudgetUsd -gt 0) { $cap = $MaxBudgetUsd }
& $claude -p $cmd --model $Model --mcp-config .mcp.json --allowedTools $allowed --max-budget-usd $cap --output-format json | Out-File -Encoding utf8 (Join-Path $runDir "session.json")
$code = $LASTEXITCODE
Copy-Item -Force $graphCopy $graph
Remove-Item $graphCopy
if ((Get-FileHash $graph -Algorithm SHA256).Hash -ne $graphBefore) { throw "the graph file was not restored" }
"graph restored: $graphBefore"
"exit=$code"
