#!/bin/sh
# Build the Rust referee and embed its bytes for offline file:// play.
set -eu

project_dir=$(CDPATH='' cd -- "$(dirname -- "$0")/.." && pwd)
case "$#:${1:-}" in
    2:--embed) module_path=$2 ;;
    0:)
        if [ -z "${CARGO_TARGET_DIR:-}" ]; then
            build_dir=$(mktemp -d)
            trap 'rm -rf "$build_dir"' EXIT
            export CARGO_TARGET_DIR="$build_dir"
        fi
        cd "$project_dir"
        toolchain_dir=$("${RUSTC:-rustc}" --print sysroot)
        cargo rustc --locked --release --lib --target wasm32-unknown-unknown \
            --crate-type cdylib -- -C opt-level=z -C panic=abort -C strip=symbols \
            --remap-path-prefix="$project_dir"=. --remap-path-prefix="$toolchain_dir"=/rust-toolchain
        module_path="$CARGO_TARGET_DIR/wasm32-unknown-unknown/release/nexus.wasm"
        ;;
    *) echo 'usage: scripts/build-wasm.sh [--embed path/to/nexus.wasm]' >&2; exit 2 ;;
esac

python3 - "$module_path" "$project_dir/web/index.html" <<'PY'
import base64
import re
import sys
from pathlib import Path

module, page = map(Path, sys.argv[1:])
payload = module.read_bytes()
if not payload.startswith(b'\0asm\x01\0\0\0'):
    sys.exit('Expected a WebAssembly 1 module')
raw = base64.b64encode(payload).decode('ascii')
encoded = '\n'.join(raw[i:i + 120] for i in range(0, len(raw), 120))
marker = '<script id="engine-bytes" type="application/octet-stream">'
template = page.read_text(encoding='utf-8')
updated, count = re.subn(re.escape(marker) + r'[^<]*</script>',
                         marker + '\n' + encoded + '\n</script>', template)
if count != 1:
    sys.exit('Expected one engine-bytes script element')
if updated != template:
    page.write_text(updated, encoding='utf-8')
print(f'Embedded {len(payload):,} bytes into web/index.html')
PY
