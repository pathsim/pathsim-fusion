"""Run the Python code blocks of each content page, in order, in one namespace per page.

python docs/site/check_snippets.py [page.md ...]
"""

import re
import sys
import time
import traceback
from pathlib import Path

root = Path(__file__).parent / "src" / "content"
pages = [Path(p) for p in sys.argv[1:]] or sorted(root.rglob("*.md"))
failed = 0
for page in pages:
    blocks = re.findall(
        r"^```python[^\n]*\n(.*?)^```", page.read_text(), flags=re.DOTALL | re.MULTILINE
    )
    if not blocks:
        continue
    namespace = {"__name__": "__main__"}
    start = time.perf_counter()
    try:
        for block in blocks:
            exec(compile(block, str(page), "exec"), namespace)  # noqa: S102
    except Exception:  # noqa: BLE001
        failed += 1
        print(f"FAILED {page}")
        traceback.print_exc()
        continue
    print(
        f"ok     {page.name} ({len(blocks)} blocks, {time.perf_counter() - start:.1f} s)"
    )
sys.exit(1 if failed else 0)
