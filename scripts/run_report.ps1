# Run the orchestrated multi-agent analysis headless with Claude Code (Pro subscription login, no API key).
# The project MCP servers and the tools the agents need are passed explicitly, so no settings file is required.
# Default model is claude-sonnet-5-5 (historical claude-opus-5-5 was blocked on turn 1 by [bio] safeguards since 2026-12-24;
# see docs/model-tiers.md). For budgeted full/k=20 runs, prefer scripts/run_report_k20.ps1 -Mode full.
param(
  [string]$Model = "claude-sonnet-5-5"
)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)
# Reload PATH from the registry so tools installed after this shell started (e.g. uv via winget) are found;
# the MCP servers in .mcp.json and the orchestrator's scripts are launched with `uv`.
$env:Path = [Environment]::GetEnvironmentVariable("Path", "User") + ";" + [Environment]::GetEnvironmentVariable("Path", "Machine") + ";" + $env:Path
if (-not (Get-Command uv -ErrorAction SilentlyContinue)) { throw "uv not found on PATH" }
$claude = (Get-Command claude -ErrorAction SilentlyContinue).Source
if (-not $claude) {
  $claude = Get-ChildItem "$env:LOCALAPPDATA\Claude-Data\*\claude-code\*\*\claude.exe" -ErrorAction SilentlyContinue |
            Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
}
if (-not $claude) { throw "Claude Code CLI not found" }
# On Windows Claude Code runs shell commands through the PowerShell tool, so allow both shells.
$allowed = "mcp__omics-mcp,mcp__kg-mcp,mcp__external-mcp,mcp__cell-mcp,mcp__pathway-mcp,Bash(uv run python scripts/*),PowerShell(uv run python scripts/*),Bash(uv run python -m ucatlas.*),PowerShell(uv run python -m ucatlas.*),Read,Write,Edit,Agent,Task"
& $claude -p "/report" --model $Model --mcp-config .mcp.json --allowedTools $allowed --output-format json | Out-File -Encoding utf8 (Join-Path (Split-Path -Parent $PSScriptRoot) "runs/last_informe_session.json")  # UTF-8, not the UTF-16 of ">"
"exit=$LASTEXITCODE"
