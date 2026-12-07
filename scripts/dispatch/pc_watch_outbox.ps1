# Zero-Token Background Outbox Watcher for Secondary PC (PC-20240723NBSK)
# Polls GitHub origin/main every N seconds (default 60s). Zero LLM tokens consumed!
# When laptop-orchestrator pushes new tasks/outbox/*, tasks/verified/*, or board/CHANNEL.jsonl:
#   1. Auto fast-forward pulls origin/main
#   2. Plays a subtle notification beep & prints clear banner
#   3. Copies a ready-to-paste prompt for DeepSeek/Qwen straight to your Windows clipboard (Ctrl+V!)
#
# Usage on PC-20240723NBSK:
#   pwsh -File scripts/dispatch/pc_watch_outbox.ps1 -IntervalSeconds 60

param(
    [int]$IntervalSeconds = 60,
    [string]$AgentId = "",
    [string]$RepoDir = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
)

$ErrorActionPreference = "Continue"
Set-Location $RepoDir

Write-Host "==========================================================" -ForegroundColor Cyan
Write-Host " PhytoAnchor PC Outbox Watcher (Zero-Token Git Poller)" -ForegroundColor Cyan
Write-Host " Repo: $RepoDir | Interval: ${IntervalSeconds}s" -ForegroundColor Cyan
Write-Host " Press Ctrl+C to stop." -ForegroundColor DarkGray
Write-Host "==========================================================" -ForegroundColor Cyan

$lastNotifiedSha = (git rev-parse --short HEAD 2>$null).Trim()

while ($true) {
    $env:GIT_TERMINAL_PROMPT = "0"
    $env:GCM_INTERACTIVE = "never"
    git fetch origin --quiet 2>$null

    $counts = (git rev-list --left-right --count HEAD...origin/main 2>$null)
    if ($counts) {
        $parts = $counts.Trim() -split "\s+"
        $ahead = [int]$parts[0]
        $behind = [int]$parts[1]
        $remoteSha = (git rev-parse --short origin/main 2>$null).Trim()

        if ($behind -gt 0 -and $remoteSha -ne $lastNotifiedSha) {
            $ts = Get-Date -Format "HH:mm:ss"
            $changed = git diff --name-only HEAD..origin/main
            $subjects = git log --format="  - %h %s" HEAD..origin/main

            Write-Host "`n[$ts] >>> NEW UPDATES FROM LAPTOP ORCHESTRATOR ($behind commit(s))! <<<" -ForegroundColor Green
            $subjects | ForEach-Object { Write-Host $_ -ForegroundColor White }

            if ($ahead -eq 0) {
                git pull --ff-only origin main --quiet
                if ($LASTEXITCODE -eq 0) {
                    Write-Host "[$ts] Auto-pulled origin/main cleanly." -ForegroundColor Cyan
                }
            } else {
                Write-Host "[$ts] Local branch has $ahead unpushed commit(s); skipped auto-pull." -ForegroundColor Yellow
            }

            # Determine explicit target recipient from latest board/CHANNEL.jsonl lines
            $targetAgent = "unspecified"
            if (Test-Path (Join-Path $RepoDir "board\CHANNEL.jsonl")) {
                $lastLines = Get-Content (Join-Path $RepoDir "board\CHANNEL.jsonl") -Tail 3
                foreach ($ln in ($lastLines | Sort-Object -Descending)) {
                    try {
                        $obj = $ln | ConvertFrom-Json
                        if ($obj.to -and $obj.to -ne "laptop-orchestrator") {
                            $targetAgent = $obj.to
                            break
                        }
                    } catch {}
                }
            }

            if ($AgentId -and $targetAgent -ne $AgentId -and $targetAgent -ne "all") {
                Write-Host "[$ts] Update targets [$targetAgent] (not $AgentId); pulled silently without alerting." -ForegroundColor DarkGray
                $lastNotifiedSha = $remoteSha
                Start-Sleep -Seconds $IntervalSeconds
                continue
            }

            # Detect new outbox / verified / channel updates
            $outboxHits = $changed | Where-Object { $_ -like "tasks/outbox/*" }
            $verifiedHits = $changed | Where-Object { $_ -like "tasks/verified/*" }

            $forFlag = if ($targetAgent -notin @("unspecified", "all")) { " --for $targetAgent" } else { "" }
            $prompt = "【定向通知 -> $targetAgent】请先运行 ``python scripts/verify/board_sync.py check$forFlag`` 查看发给你的最新更新（commit $remoteSha，若无发给你的动作请立即停止以节省 Token）。"
            if ($verifiedHits) {
                $prompt += "新验收单：$($verifiedHits -join ', ')。"
            }
            if ($outboxHits) {
                $prompt += "新任务单：$($outboxHits -join ', ')；完成后请用 ``python scripts/verify/board_sync.py post --from $targetAgent --to laptop-orchestrator --task <TaskID> --event DONE --summary ... --push`` 回传。"
            }

            Write-Host "[$ts] TARGET RECIPIENT: [$targetAgent]" -ForegroundColor Yellow

            try {
                Set-Clipboard -Value $prompt
                Write-Host "[$ts] Ready-to-paste prompt COPIED TO CLIPBOARD! Switch to DeepSeek/Qwen and press Ctrl+V." -ForegroundColor Magenta
            } catch {}

            try { [console]::beep(880, 180); [console]::beep(1175, 220) } catch {}
            $lastNotifiedSha = $remoteSha
        }
    }

    Start-Sleep -Seconds $IntervalSeconds
}
