"""Bootstrap: restore repo from GitHub tarball if needed, then run T07a phases."""
import io, os, subprocess, sys, tarfile, urllib.request
from pathlib import Path

def ensure_repo():
    base = Path("/tmp/work")
    base.mkdir(exist_ok=True)
    hits = [d for d in base.iterdir() if "PhytoAnchor" in d.name and (d / "PROJECT_STATE.md").exists()]
    if hits:
        return hits[0]
    req = urllib.request.Request(
        "https://api.github.com/repos/wzj22416059-ship-it/PhytoAnchor/tarball/main",
        headers={"User-Agent": "t07a", "Authorization": "Bearer " + os.environ["GH_TOKEN"]})
    data = urllib.request.urlopen(req, timeout=120).read()
    tarfile.open(fileobj=io.BytesIO(data), mode="r:gz").extractall(base)
    return [d for d in base.iterdir() if "PhytoAnchor" in d.name][0]

if __name__ == "__main__":
    root = ensure_repo()
    os.chdir(root)
    print("repo at", root, flush=True)
    phases = sys.argv[1:] or ["fetch", "build"]
    for ph in phases:
        script = {"fetch": "scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py",
                  "build": "scripts/sandbox/real_geo/build_and_run_real_bench.py"}[ph]
        print(f"=== phase {ph} ===", flush=True)
        rc = subprocess.call([sys.executable, script])
        print(f"phase {ph} rc={rc}", flush=True)
        if rc != 0:
            sys.exit(rc)
