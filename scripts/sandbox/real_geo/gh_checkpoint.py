"""GitHub checkpoint helper for T07a sandbox runs (token via env GH_TOKEN)."""
import base64, json, os, urllib.request

API = "https://api.github.com/repos/wzj22416059-ship-it/PhytoAnchor"

def _gh(url, method="GET", payload=None):
    req = urllib.request.Request(url, method=method,
        data=json.dumps(payload).encode() if payload is not None else None,
        headers={"User-Agent": "t07a", "Accept": "application/vnd.github+json",
                 "Authorization": "Bearer " + os.environ["GH_TOKEN"],
                 "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode())

def push_files(files: dict, message: str) -> str:
    """files: {repo_path: bytes}. Additive commit on top of current main."""
    ref = _gh(API + "/git/ref/heads/main")
    base_sha = ref["object"]["sha"]
    base_commit = _gh(API + "/git/commits/" + base_sha)
    tree_items = []
    for path, content in files.items():
        blob = _gh(API + "/git/blobs", "POST",
                   {"content": base64.b64encode(content).decode(), "encoding": "base64"})
        tree_items.append({"path": path, "mode": "100644", "type": "blob", "sha": blob["sha"]})
    tree = _gh(API + "/git/trees", "POST",
               {"base_tree": base_commit["tree"]["sha"], "tree": tree_items})
    commit = _gh(API + "/git/commits", "POST",
                 {"message": message, "tree": tree["sha"], "parents": [base_sha]})
    _gh(API + "/git/refs/heads/main", "PATCH", {"sha": commit["sha"], "force": False})
    return commit["sha"]
