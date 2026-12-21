#!/bin/sh
# Run pi-claude-bridge on the newest Claude Agent SDK and list Opus 5.6, which pi-ai 1.10.0 lacks.
# Runs on every apply because pi package updates undo it; each step is a no-op once applied.
# shortcut: patches the installed bridge, delete once pi-claude-bridge ships SDK >= 0.3.354 and pi-ai lists opus-5-6.
set -eu
sdk_version=0.3.354
npm_dir="$HOME/.pi/agent/npm"
bridge="$npm_dir/node_modules/pi-claude-bridge"
models_ts="$bridge/src/models.ts"

# Machines without pi or the bridge (HPC login nodes) have nothing to patch.
[ -d "$bridge" ] || exit 0
command -v node >/dev/null 2>&1 || exit 0

# 1. Force the SDK version through npm overrides; reinstall only when it differs.
installed=$(node -p "require('$npm_dir/node_modules/@anthropic-ai/claude-agent-sdk/package.json').version" 2>/dev/null || echo none)
if [ "$installed" != "$sdk_version" ]; then
	node - "$npm_dir/package.json" "$sdk_version" <<'EOF'
const fs = require("fs");
const [file, version] = process.argv.slice(2);
const pkg = JSON.parse(fs.readFileSync(file, "utf8"));
pkg.overrides = { ...pkg.overrides, "@anthropic-ai/claude-agent-sdk": version };
fs.writeFileSync(file, JSON.stringify(pkg, null, 2) + "\n");
EOF
	# Same flags pi uses: --legacy-peer-deps keeps pi's own packages from being installed as peers.
	(cd "$npm_dir" && npm install --legacy-peer-deps --no-audit --no-fund --loglevel=error)
fi

# 2. Register Opus 5.6 (copied from Opus 5.5) and request its 1M context.
if ! grep -q '"claude-opus-5-6"' "$models_ts"; then
	node - "$models_ts" <<'EOF'
const fs = require("fs");
const file = process.argv[2];
let src = fs.readFileSync(file, "utf8");
const gated = '\t"claude-mythos-5-1": { from: "claude-fable-5-1", name: "Claude Mythos 5.1" },\n';
const oneM = '\t"claude-opus-5-5",\n\t"claude-opus-5",\n';
if (!src.includes(gated) || !src.includes(oneM)) {
	console.error("pi-claude-bridge models.ts changed upstream; Opus 5.6 patch not applied");
	process.exit(1);
}
src = src
	.replace(gated, gated + '\t"claude-opus-5-6": { from: "claude-opus-5-5", name: "Claude Opus 5.6" },\n')
	.replace(oneM, '\t"claude-opus-5-6",\n' + oneM);
fs.writeFileSync(file, src);
EOF
fi
