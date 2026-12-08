#!/usr/bin/env python3
"""
PhytoAnchor Dual-Machine Communication & Self-Check CLI (Zero Dependencies)

Works identically on laptop-4g54j6lm (Orchestrator) and pc-20240723nbsk (Execution Node).

Subcommands:
  1) check [--pull] [--limit 5] [--json]
     - Fetches origin/main, checks if local HEAD is behind/ahead.
     - Audits recent remote commits for ownership rules & large/secret file hygiene.
     - Scans tasks/outbox, tasks/inbox, tasks/verified to surface:
         * Unverified inbox deliveries awaiting orchestrator audit
         * Pending outbox tasks awaiting PC execution
     - Displays the latest messages from board/CHANNEL.jsonl.

  2) post --from <sender> --to <recipient> --task <task_id> --event <EVENT> --summary "<text>" [--action "<text>"] [--files f1,f2] [--push]
     - Appends one structured JSONL line to board/CHANNEL.jsonl (and optionally commits & pushes).
"""

import argparse
import datetime
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CHANNEL_PATH = ROOT / "board" / "CHANNEL.jsonl"
PROTECTED_PATHS = ("PROJECT_STATE.md", "data/canonical/", "docs/")
SECRET_PATTERNS = (".env", "id_ed25519", ".pem", ".key")
VALID_EVENTS = {"INIT", "DISPATCH", "PROGRESS", "QUESTION", "BLOCKED", "UNBLOCK", "DONE", "VERIFIED"}
KNOWN_AGENTS = ("laptop-orchestrator", "pc-deepseek", "pc-zcode", "pc-qwen", "all")


def run_git(args: list[str], check: bool = True) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["GIT_TERMINAL_PROMPT"] = "0"
    env["GCM_INTERACTIVE"] = "never"
    return subprocess.run(
        ["git", *args],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=check,
    )


def load_channel(limit: int = 8) -> list[dict]:
    if not CHANNEL_PATH.exists():
        return []
    msgs = []
    for line in CHANNEL_PATH.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            msgs.append(json.loads(line))
        except Exception:
            pass
    return msgs[-limit:] if limit > 0 else msgs


def extract_outbox_target(path: Path) -> str:
    """Read authoritative Target-Agent header first, falling back to heuristic scan."""
    head = "\n".join(path.read_text(encoding="utf-8", errors="replace").splitlines()[:15])
    m = re.search(r"\*\*Target-Agent\*\*\s*[:：]\s*`?([A-Za-z0-9_-]+)`?", head)
    if m and m.group(1) in KNOWN_AGENTS:
        return m.group(1)
    low = head.lower()
    for ag in ("pc-deepseek", "pc-zcode", "pc-qwen", "laptop-orchestrator"):
        if ag in low:
            return ag
    if "zcode" in low or "glm" in low or "红队" in head:
        return "pc-zcode"
    if "deepseek" in low:
        return "pc-deepseek"
    if "qwen" in low:
        return "pc-qwen"
    return "unspecified"


def scan_board_state(for_agent: str = "") -> dict:
    outbox_paths = sorted((ROOT / "tasks" / "outbox").glob("*.md"))
    outbox = [p.name for p in outbox_paths]
    outbox_targets = {p.name: extract_outbox_target(p) for p in outbox_paths}
    inbox = sorted(p.name for p in (ROOT / "tasks" / "inbox").iterdir() if p.is_dir())
    verified = sorted(p.name for p in (ROOT / "tasks" / "verified").glob("*.md"))

    # Match inbox dir prefixes (e.g. T03_pxn -> T03_partA, T06_norm -> T06)
    verified_text = " ".join(verified).lower()
    unverified_inbox = []
    for name in inbox:
        prefix = name.split("_")[0].lower()
        key2 = "_".join(name.split("_")[:2]).lower()
        # Special handling for T03 split into partA / partB
        if name == "T03_pxn_verification" and "t03_parta" in verified_text:
            continue
        if name == "T03_norm_sandbox" and "t03_partb" in verified_text:
            continue
        if prefix in verified_text and (key2 in verified_text or prefix not in ("t03",)):
            continue
        unverified_inbox.append(name)

    # Check outbox tasks that have neither an inbox folder nor a verified receipt yet
    inbox_text = " ".join(inbox).lower()
    pending_outbox = []
    for name in outbox:
        prefix = name.split("_")[0].lower()
        if prefix not in inbox_text and prefix not in verified_text:
            if not for_agent or outbox_targets.get(name) in (for_agent, "unspecified"):
                pending_outbox.append(f"{name} -> [{outbox_targets.get(name)}]")

    return {
        "outbox_files": outbox,
        "outbox_targets": outbox_targets,
        "inbox_dirs": inbox,
        "verified_files": verified,
        "unverified_inbox": unverified_inbox,
        "pending_outbox": pending_outbox,
    }


def audit_commits(rev_range: str) -> list[dict]:
    if not rev_range:
        return []
    r = run_git(["log", "--format=%H|%an|%ad|%s", "--date=iso", rev_range], check=False)
    commits = []
    for line in r.stdout.splitlines():
        if not line.strip():
            continue
        parts = line.split("|", 3)
        if len(parts) < 4:
            continue
        sha, author, date, subj = parts
        files_r = run_git(["diff-tree", "--no-commit-id", "--name-only", "-r", sha], check=False)
        files = [f.strip() for f in files_r.stdout.splitlines() if f.strip()]
        warnings = []
        is_pc = "pc-" in author.lower() or "deepseek" in author.lower() or "qwen" in author.lower() or "zcode" in author.lower()
        for f in files:
            if is_pc and any(f == p or f.startswith(p) for p in PROTECTED_PATHS):
                warnings.append(f"ownership_violation:{f}")
            if any(pat in Path(f).name for pat in SECRET_PATTERNS) and Path(f).name != ".env.example":
                warnings.append(f"secret_risk:{f}")
        commits.append({
            "sha": sha[:7],
            "author": author,
            "date": date,
            "subject": subj,
            "n_files": len(files),
            "warnings": warnings,
        })
    return commits


def cmd_check(args) -> int:
    fetch = run_git(["fetch", "origin"], check=False)
    fetch_ok = fetch.returncode == 0

    head_sha = run_git(["rev-parse", "--short", "HEAD"], check=False).stdout.strip()
    origin_sha = run_git(["rev-parse", "--short", "origin/main"], check=False).stdout.strip()

    counts = run_git(["rev-list", "--left-right", "--count", "HEAD...origin/main"], check=False).stdout.strip().split()
    ahead = int(counts[0]) if len(counts) == 2 else 0
    behind = int(counts[1]) if len(counts) == 2 else 0

    new_remote_commits = audit_commits("HEAD..origin/main") if behind > 0 else []
    pulled = False
    pull_error = ""
    if args.pull and behind > 0 and ahead == 0:
        pr = run_git(["pull", "--ff-only", "origin", "main"], check=False)
        if pr.returncode == 0:
            pulled = True
            head_sha = run_git(["rev-parse", "--short", "HEAD"], check=False).stdout.strip()
            behind = 0
        else:
            pull_error = pr.stderr.strip()

    for_agent = (args.for_agent or "").strip()
    recent_commits = audit_commits(f"-n{args.limit}") if not new_remote_commits else new_remote_commits
    board = scan_board_state(for_agent=for_agent)
    all_messages = load_channel(limit=0)
    if for_agent:
        messages = [m for m in all_messages if m.get("to") in (for_agent, "all")][-args.messages:]
    else:
        messages = all_messages[-args.messages:]

    # Determine targeted actionability for --for <agent>
    has_action = False
    if for_agent == "laptop-orchestrator":
        has_action = bool(board["unverified_inbox"]) or any(
            m.get("to") == for_agent and m.get("event") in ("DONE", "BLOCKED", "QUESTION")
            for m in messages[-3:]
        )
    elif for_agent:
        has_action = bool(board["pending_outbox"]) or any(
            m.get("to") == for_agent and m.get("event") in ("DISPATCH", "UNBLOCK", "QUESTION")
            for m in messages[-3:]
        )

    result = {
        "checked_at": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "for_agent": for_agent or "ALL",
        "action_required": has_action if for_agent else None,
        "fetch_ok": fetch_ok,
        "head": head_sha,
        "origin_main": origin_sha,
        "ahead": ahead,
        "behind": behind,
        "pulled": pulled,
        "pull_error": pull_error,
        "new_remote_commits": new_remote_commits,
        "recent_commits": recent_commits,
        "board": board,
        "latest_messages": messages,
    }

    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        status_tag = "UP_TO_DATE"
        if pulled:
            status_tag = f"PULLED_{len(new_remote_commits)}_NEW_COMMITS"
        elif behind > 0:
            status_tag = f"BEHIND_BY_{behind}"
        elif ahead > 0:
            status_tag = f"AHEAD_BY_{ahead}"

        scope_str = f" | FILTER={for_agent}" if for_agent else ""
        print(f"=== PhytoAnchor Board Sync [{status_tag}{scope_str}] ===")
        print(f"Time: {result['checked_at']} | HEAD={head_sha} | origin/main={origin_sha} (ahead={ahead}, behind={behind})")
        if for_agent:
            verdict = "ACTION_REQUIRED" if has_action else "NONE (skip unrelated files to save tokens)"
            print(f"ACTION_FOR_{for_agent}: {verdict}")
        if pull_error:
            print(f"[WARN] Auto-pull failed: {pull_error}")

        if new_remote_commits:
            print(f"\n[NEW REMOTE COMMITS ({len(new_remote_commits)})]")
            for c in new_remote_commits:
                w = f"  !! WARNINGS: {c['warnings']}" if c["warnings"] else "  [OK]"
                print(f"  - {c['sha']} | {c['author']} | {c['subject']} ({c['n_files']} files){w}")

        print("\n[BOARD QUEUE]")
        print(f"  Unverified inbox (awaiting laptop audit) : {board['unverified_inbox'] or 'None'}")
        print(f"  Pending outbox (awaiting PC execution)   : {board['pending_outbox'] or 'None'}")
        print(f"  Verified receipts                        : {board['verified_files'] or 'None'}")

        print(f"\n[CHANNEL.jsonl — Latest {len(messages)} Messages]")
        for m in messages:
            print(f"  [{m.get('ts','')}] {m.get('from','?')} -> {m.get('to','?')} | {m.get('task_id','?')} | {m.get('event','?')}: {m.get('summary','')}")
            if m.get("action_needed"):
                print(f"     Action: {m['action_needed']}")

    if args.exit_on_change and (len(new_remote_commits) > 0 or bool(board["unverified_inbox"])):
        return 10
    return 0


def cmd_post(args) -> int:
    if args.event not in VALID_EVENTS:
        print(f"[ERROR] Invalid event '{args.event}'. Must be one of {sorted(VALID_EVENTS)}", file=sys.stderr)
        return 2
    CHANNEL_PATH.parent.mkdir(parents=True, exist_ok=True)
    msg = {
        "ts": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "from": args.sender,
        "to": args.recipient,
        "task_id": args.task,
        "event": args.event,
        "summary": args.summary,
        "files": [x.strip() for x in args.files.split(",") if x.strip()] if args.files else [],
        "action_needed": args.action or "",
    }
    with open(CHANNEL_PATH, "a", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(msg, ensure_ascii=False) + "\n")
    print(f"[POSTED] {msg['from']} -> {msg['to']} | {msg['task_id']} | {msg['event']}")

    if args.push:
        run_git(["add", "board/CHANNEL.jsonl"])
        run_git(["commit", "-m", f"chore(board): [to:{msg['to']}] [{msg['from']}] {msg['task_id']} {msg['event']} - {msg['summary'][:50]}"])
        pr = run_git(["push", "origin", "main"], check=False)
        if pr.returncode != 0:
            print(f"[WARN] Push rejected (remote ahead?). Run git pull --rebase && git push.\n{pr.stderr}", file=sys.stderr)
            return 1
        print("[PUSHED] board/CHANNEL.jsonl synced to origin/main.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="PhytoAnchor Dual-Machine Sync & Messaging CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_chk = sub.add_parser("check", help="Fetch origin, audit commits, inspect board & messages")
    p_chk.add_argument("--pull", action="store_true", help="Fast-forward pull if behind and clean")
    p_chk.add_argument("--for", dest="for_agent", default="", help="Filter tasks & messages for specific agent (e.g., pc-deepseek, pc-zcode, laptop-orchestrator)")
    p_chk.add_argument("--limit", type=int, default=5, help="Number of recent commits to display")
    p_chk.add_argument("--messages", type=int, default=6, help="Number of latest channel messages to show")
    p_chk.add_argument("--json", action="store_true", help="Output JSON")
    p_chk.add_argument("--exit-on-change", action="store_true", help="Exit 10 if new commits or unverified inbox exist")

    p_post = sub.add_parser("post", help="Append structured message to board/CHANNEL.jsonl")
    p_post.add_argument("--from", dest="sender", required=True, help="e.g., laptop-orchestrator | pc-deepseek | pc-qwen")
    p_post.add_argument("--to", dest="recipient", required=True, help="e.g., pc-deepseek | laptop-orchestrator | all")
    p_post.add_argument("--task", required=True, help="Task ID, e.g., T06")
    p_post.add_argument("--event", required=True, choices=sorted(VALID_EVENTS))
    p_post.add_argument("--summary", required=True)
    p_post.add_argument("--action", default="", help="Concrete next action requested")
    p_post.add_argument("--files", default="", help="Comma-separated key file paths")
    p_post.add_argument("--push", action="store_true", help="Commit and push board/CHANNEL.jsonl immediately")

    args = ap.parse_args()
    if args.cmd == "check":
        return cmd_check(args)
    return cmd_post(args)


if __name__ == "__main__":
    sys.exit(main())
