import ast
import collections
import sys
from pathlib import Path

root = Path(".")
mods = collections.defaultdict(set)
files = sorted(root.glob("scripts/**/*.py"))
parse_errors = []
for path in files:
    try:
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
    except Exception as exc:  # noqa: BLE001
        parse_errors.append((str(path), str(exc)))
        continue
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                mods[alias.name.split(".")[0]].add(str(path))
        elif isinstance(node, ast.ImportFrom):
            if node.level == 0 and node.module:
                mods[node.module.split(".")[0]].add(str(path))
stdlib = set(sys.stdlib_module_names)
third = {name: sorted(paths) for name, paths in mods.items()
         if name not in stdlib and name not in {"scripts", "tests", "__future__"}}
print("py_files", len(files))
print("parse_errors", parse_errors)
for name, paths in sorted(third.items(), key=lambda item: (-len(item[1]), item[0])):
    print(f"{name}\t{len(paths)}\t{'; '.join(paths)}")
