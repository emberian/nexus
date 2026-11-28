#!/bin/sh
# Build the Rust referee and embed its bytes for offline file:// play.
set -eu

project_dir=$(CDPATH='' cd -- "$(dirname -- "$0")/.." && pwd)
sysroot=$(rustc --print sysroot 2>/dev/null || true)
case "$#:${1:-}" in
    2:--embed) module_path=$2 ;;
    0:)
        if [ -z "${CARGO_TARGET_DIR:-}" ]; then
            build_dir=$(mktemp -d)
            trap 'rm -rf "$build_dir"' EXIT
            export CARGO_TARGET_DIR="$build_dir"
        fi
        cd "$project_dir"
        remap="--remap-path-prefix=$project_dir=."
        if [ -n "${CARGO_HOME:-}" ]; then
            remap="$remap --remap-path-prefix=$CARGO_HOME=/cargo"
        fi
        if [ -n "$sysroot" ]; then
            remap="$remap --remap-path-prefix=$sysroot=/sysroot"
        fi
        if [ -n "${HOME:-}" ]; then
            remap="$remap --remap-path-prefix=$HOME=/home"
        fi
        RUSTFLAGS="${RUSTFLAGS:-} $remap" cargo rustc --locked --release --lib \
            --target wasm32-unknown-unknown --crate-type cdylib \
            -- -C opt-level=z -C panic=abort -C strip=symbols
        module_path="$CARGO_TARGET_DIR/wasm32-unknown-unknown/release/nexus.wasm"
        ;;
    *) echo 'usage: scripts/build-wasm.sh [--embed path/to/nexus.wasm]' >&2; exit 2 ;;
esac

SYSROOT_PREFIX="$sysroot" python3 - "$module_path" "$project_dir/web/index.html" <<'PY'
import base64
import os
import re
import sys
from pathlib import Path

module, page = map(Path, sys.argv[1:])
payload = module.read_bytes()
if not payload.startswith(b'\0asm\x01\0\0\0'):
    sys.exit('Expected a WebAssembly 1 module')

# Precompiled sysroot rlibs record the local toolchain prefix at install time;
# replace any matching host prefix with an equal-length generic path so no
# local home directory appears in static panic Location slices.
for env_key, label in [('SYSROOT_PREFIX', '/sysroot'), ('RUSTUP_HOME', '/rustup'), ('HOME', '/home')]:
    val = os.environ.get(env_key, '')
    if val and len(val.encode('utf-8')) >= len(label):
        src = val.encode('utf-8')
        pad = label.encode('utf-8') + b'/' * (len(src) - len(label))
        payload = payload.replace(src, pad)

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
