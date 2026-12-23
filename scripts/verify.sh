#!/usr/bin/env bash
# Headless verification for the simcore workspace.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"

cargo test --workspace
python3 scripts/license_audit.py
bash scripts/cpp_smoke.sh

if ! rustup target list --installed | grep -q '^wasm32-unknown-unknown$'; then
    rustup target add wasm32-unknown-unknown
fi
cargo check -p simcore-wasm --target wasm32-unknown-unknown

cargo run -p simcore-cli --quiet -- oracles
cargo run -p simcore-cli --quiet -- run examples/studies/crank_slider.json >/tmp/simcore-crank.json
cargo run -p simcore-cli --quiet -- run examples/studies/turning_6061.json >/tmp/simcore-turning.json
cargo run -p simcore-cli --quiet -- run examples/studies/pa_cf_shell_core_t10.json >/tmp/simcore-shell-core.json
printf '%s\n' \
    '{"jsonrpc":"2.0","id":1,"method":"version"}' \
    '{"jsonrpc":"2.0","id":2,"method":"shutdown"}' \
    | cargo run -p simcore-cli --quiet -- stdio

if command -v go >/dev/null 2>&1; then
    cargo build -p simcore-cli --quiet
    (cd examples/go_stdio && go run . ../../target/debug/simcore)
fi

echo "verify ok"
