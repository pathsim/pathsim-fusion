#!/usr/bin/env bash
# Print the pages of src/pages/print/ to PDF, into dist/downloads/.
# Run after `npm run build`, from docs/site:   bash scripts/pdf.sh
# Needs Chrome or Chromium; set CHROME to its path if it is not found.
set -euo pipefail
cd "$(dirname "$0")/.."

CHROME="${CHROME:-$(command -v google-chrome || command -v chromium || command -v chromium-browser || true)}"
[ -n "$CHROME" ] || { echo "No Chrome found. Set CHROME=/path/to/chrome" >&2; exit 1; }
PORT="${PORT:-4398}"
BASE="$(node -e "import('./astro.config.mjs').then(m => console.log((m.default.base ?? '').replace(/\/\$/, '')))")"

# serve dist/ under the base path with a plain file server
ROOT="$(mktemp -d)"
if [ -n "$BASE" ]; then mkdir -p "$ROOT$(dirname "$BASE")" && ln -s "$PWD/dist" "$ROOT$BASE"; else ROOT="$PWD/dist"; fi
python3 -m http.server "$PORT" --directory "$ROOT" > /dev/null 2>&1 &
SERVER=$!
trap 'kill $SERVER 2>/dev/null || true' EXIT
for _ in $(seq 40); do curl -sf "http://localhost:$PORT$BASE/" > /dev/null && break; sleep 0.25; done

mkdir -p dist/downloads
print() {  # print <page under print/> <file name>
  curl -sf "http://localhost:$PORT$BASE/print/$1/" > /dev/null || { echo "No page print/$1" >&2; exit 1; }
  "$CHROME" --headless --no-sandbox --disable-gpu --no-pdf-header-footer \
    --virtual-time-budget=20000 --run-all-compositor-stages-before-draw \
    --print-to-pdf="dist/downloads/$2" "http://localhost:$PORT$BASE/print/$1/" 2> /dev/null
  [ -s "dist/downloads/$2" ] || { echo "Printing $1 failed" >&2; exit 1; }
  echo "dist/downloads/$2  $(du -h "dist/downloads/$2" | cut -f1)"
}
print components pathsim-fusion-component-reference.pdf
print state-of-the-art pathsim-fusion-state-of-the-art.pdf
