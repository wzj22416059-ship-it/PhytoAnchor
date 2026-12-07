#!/usr/bin/env python3
"""
T02: Batch LLM Metadata Extractor for Tomato Bulk RNA-seq (3,206 clean samples)
Rescues missing Task 3 perturbation, developmental stage, and library protocol hints from GEO free-text
(`title`, `source`, `chars`) with strict verbatim evidence grounding.

Features:
  - Pure Python stdlib (zero pip dependencies; works on laptop and secondary PC).
  - Supports OpenAI-compatible APIs: deepseek, glm, qwen, kimi (loads API keys from env or .env).
  - Automatic JSONL checkpoint/resume (`tasks/inbox/T02_tomato_meta/extracted_<provider>.jsonl`).
  - Built-in `--export-packets` mode to generate Form-2 Harness task packets if running offline/without API key.
  - `--limit N` smoke-test mode before running full 3,206 samples.

Usage:
  # 1. Smoke test 30 samples via DeepSeek API:
  python scripts/dispatch/run_T02_extract_tomato_meta.py --provider deepseek --limit 30

  # 2. Full run (resumes automatically if interrupted):
  python scripts/dispatch/run_T02_extract_tomato_meta.py --provider deepseek --batch-size 15 --workers 4

  # 3. Export chunked JSON packets for Form-2 Harness (no API key needed):
  python scripts/dispatch/run_T02_extract_tomato_meta.py --export-packets --batch-size 100
"""

import argparse
import csv
import json
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IN_CSV = ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
OUT_DIR = ROOT / "tasks" / "inbox" / "T02_tomato_meta"
OUTBOX_DIR = ROOT / "tasks" / "outbox" / "T02_packets"

PROVIDERS = {
    "deepseek": {
        "env_key": "DEEPSEEK_API_KEY",
        "base_url": "https://api.deepseek.com/v1/chat/completions",
        "default_model": "deepseek-chat",
    },
    "glm": {
        "env_key": "GLM_API_KEY",
        "base_url": "https://open.bigmodel.cn/api/paas/v4/chat/completions",
        "default_model": "glm-4-flash",
    },
    "qwen": {
        "env_key": "QWEN_API_KEY",
        "base_url": "https://dashscope.aliyuncs.com/compatible-mode/v1/chat/completions",
        "default_model": "qwen-plus",
    },
    "kimi": {
        "env_key": "KIMI_API_KEY",
        "base_url": "https://api.moonshot.cn/v1/chat/completions",
        "default_model": "moonshot-v1-8k",
    },
}

PERTURBATION_ENUM = [
    "control_untreated",
    "heat",
    "cold",
    "drought_osmotic",
    "salt",
    "pathogen_biotic",
    "hormone_chemical",
    "light_photoperiod",
    "nutrient_mineral",
    "mechanical_wounding_graft",
    "fruit_load_pruning_cultivation",
    "genetic_perturbation_only",
    "other_perturbation",
    "not_stated",
]

STAGE_ENUM = [
    "seed_germination",
    "seedling_cotyledon",
    "vegetative_young",
    "vegetative_mature",
    "flowering_anthesis",
    "fruit_immature_green",
    "fruit_mature_green",
    "fruit_breaker_turning",
    "fruit_pink_orange",
    "fruit_red_ripe",
    "fruit_overripe_postharvest",
    "senescence",
    "not_stated",
]

SYSTEM_PROMPT = f"""You are a rigorous plant transcriptomics metadata curation engine for PhytoAnchor (Solanum lycopersicum).
Given a JSON array of GEO bulk RNA-seq sample records (each with gsm, gse, title, source, tissue_v2, chars), extract structured biological metadata ONLY from the provided text. NEVER invent or guess information not explicitly present.

Return a single JSON object: {{"records": [ ... ]}} where each element corresponds 1-to-1 to an input sample with exact keys:
- "gsm": exact input GSM ID
- "perturbation_category": MUST be one of {json.dumps(PERTURBATION_ENUM)}
- "perturbation_detail": short normalized phrase (e.g., "heat stress 42C 6h", "Fusarium oxysporum 48hpi", "mock water", "heavy fruit load", or "")
- "is_control_or_mock": boolean (true if explicitly WT untreated/CK/mock/0h baseline; false otherwise)
- "developmental_stage": MUST be one of {json.dumps(STAGE_ENUM)}
- "stage_detail": exact age/DPA/DAF/weeks string if stated (e.g., "35 DPA", "5 weeks old", "21 DAF", or "")
- "library_protocol_hint": one of ["polyA", "rRNA_depleted", "total_RNA_unspecified", "not_stated"]
- "confidence": "high" | "medium" | "low"
- "evidence_quote": REQUIRED exact verbatim substring copied from the sample's title/source/chars justifying perturbation or stage (or "" if both are not_stated). Do NOT paraphrase evidence_quote!
"""


def load_dotenv(path: Path) -> None:
    if not path.exists():
        return
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k = k.strip()
        v = v.strip().strip('"').strip("'")
        if k and k not in os.environ and v and not v.startswith("your_"):
            os.environ[k] = v


def load_clean_tomato_samples(only_missing: bool = False) -> list[dict]:
    samples = []
    with open(IN_CSV, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r.get("qc_status") == "EXCLUDE":
                continue
            if only_missing and r.get("treatment") != "not_stated" and r.get("stage") != "not_stated":
                continue
            samples.append({
                "gsm": r["gsm"],
                "gse": r["gse"],
                "title": r["title"],
                "source": r["source"],
                "tissue_v2": r["tissue_v2"],
                "chars": r["chars"],
            })
    # Sort by gse then gsm so samples from the same study sit in the same batch for consistent context
    samples.sort(key=lambda x: (x["gse"], x["gsm"]))
    return samples


def load_done_gsms(jsonl_path: Path) -> set[str]:
    done = set()
    if not jsonl_path.exists():
        return done
    with open(jsonl_path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
                if obj.get("gsm"):
                    done.add(obj["gsm"])
            except Exception:
                pass
    return done


def call_chat_api(base_url: str, api_key: str, model: str, batch: list[dict], retries: int = 3) -> list[dict]:
    payload = {
        "model": model,
        "temperature": 0,
        "response_format": {"type": "json_object"},
        "messages": [
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": json.dumps(batch, ensure_ascii=False)},
        ],
    }
    body = json.dumps(payload).encode("utf-8")
    headers = {
        "Content-Type": "application/json",
        "Authorization": f"Bearer {api_key}",
    }
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(base_url, data=body, headers=headers, method="POST")
            with urllib.request.urlopen(req, timeout=120) as resp:
                raw = json.loads(resp.read().decode("utf-8"))
            content = raw["choices"][0]["message"]["content"]
            parsed = json.loads(content)
            recs = parsed.get("records", [])
            if not isinstance(recs, list):
                raise ValueError("Missing 'records' list in model JSON output")
            return recs
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Batch failed after {retries} retries: {last_err}")


def export_packets(samples: list[dict], batch_size: int) -> None:
    OUTBOX_DIR.mkdir(parents=True, exist_ok=True)
    n_packets = 0
    for i in range(0, len(samples), batch_size):
        chunk = samples[i : i + batch_size]
        p = OUTBOX_DIR / f"T02_packet_{n_packets+1:03d}.json"
        p.write_text(json.dumps({"instructions": SYSTEM_PROMPT, "samples": chunk}, ensure_ascii=False, indent=2), encoding="utf-8")
        n_packets += 1
    print(f"Exported {n_packets} packets ({len(samples)} samples) to {OUTBOX_DIR}")


def main():
    ap = argparse.ArgumentParser(description="T02 Tomato Metadata Batch LLM Extractor")
    ap.add_argument("--provider", choices=list(PROVIDERS.keys()), default="deepseek")
    ap.add_argument("--model", default="", help="Override default model name")
    ap.add_argument("--batch-size", type=int, default=15, help="Samples per API call (default 15)")
    ap.add_argument("--workers", type=int, default=3, help="Concurrent API workers (default 3)")
    ap.add_argument("--limit", type=int, default=0, help="Max samples to process (0 = all)")
    ap.add_argument("--only-missing", action="store_true", help="Only process rows missing treatment or stage")
    ap.add_argument("--export-packets", action="store_true", help="Export JSON packets for offline Form-2 Harness")
    args = ap.parse_args()

    load_dotenv(ROOT / ".env")
    samples = load_clean_tomato_samples(only_missing=args.only_missing)
    if args.limit > 0:
        samples = samples[: args.limit]

    if args.export_packets:
        export_packets(samples, args.batch_size)
        return

    cfg = PROVIDERS[args.provider]
    api_key = os.environ.get(cfg["env_key"], "").strip()
    if not api_key:
        print(f"[ERROR] Missing environment variable {cfg['env_key']}. Set it in .env or shell, or use --export-packets.", file=sys.stderr)
        sys.exit(2)

    model = args.model or cfg["default_model"]
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_jsonl = OUT_DIR / f"extracted_{args.provider}.jsonl"

    done_gsms = load_done_gsms(out_jsonl)
    todo = [s for s in samples if s["gsm"] not in done_gsms]
    print(f"[T02] Provider={args.provider} Model={model} | Total={len(samples)} Done={len(done_gsms)} Todo={len(todo)}")
    if not todo:
        print("All requested samples already extracted!")
        return

    batches = [todo[i : i + args.batch_size] for i in range(0, len(todo), args.batch_size)]
    written = 0
    failed_batches = 0

    with open(out_jsonl, "a", encoding="utf-8") as fout:
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {
                ex.submit(call_chat_api, cfg["base_url"], api_key, model, b): idx
                for idx, b in enumerate(batches)
            }
            for fut in as_completed(futs):
                idx = futs[fut]
                try:
                    recs = fut.result()
                    for r in recs:
                        r["_provider"] = args.provider
                        r["_model"] = model
                        fout.write(json.dumps(r, ensure_ascii=False) + "\n")
                        written += 1
                    fout.flush()
                    if (idx + 1) % 5 == 0 or written == len(todo):
                        print(f"  Progress: {written}/{len(todo)} records written...")
                except Exception as e:
                    failed_batches += 1
                    print(f"  [WARN] Batch {idx} failed: {e}", file=sys.stderr)

    print(f"[T02] Finished: wrote={written}, failed_batches={failed_batches}, output={out_jsonl}")
    print("Next step: run `python scripts/verify/verify_T02_meta.py` to audit verbatim evidence grounding!")


if __name__ == "__main__":
    main()
