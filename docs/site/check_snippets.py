"""Run the Python code blocks of each page, in order, in one namespace per page."""
import re, sys, time, traceback
from pathlib import Path

root = Path(__file__).parent
pages = [Path(p) for p in sys.argv[1:]] or sorted(root.rglob("*.md"))
failed = 0
for page in pages:
    if "_build" in page.parts:
        continue
    blocks = re.findall(r"^```python\n(.*?)^```", page.read_text(), flags=re.S | re.M)
    if not blocks:
        continue
    namespace = {"__name__": "__main__"}
    start = time.perf_counter()
    try:
        for block in blocks:
            exec(compile(block, str(page), "exec"), namespace)
    except Exception:
        failed += 1
        print(f"FAILED {page}")
        traceback.print_exc()
        continue
    print(f"ok     {page} ({len(blocks)} blocks, {time.perf_counter() - start:.1f} s)")
sys.exit(1 if failed else 0)
