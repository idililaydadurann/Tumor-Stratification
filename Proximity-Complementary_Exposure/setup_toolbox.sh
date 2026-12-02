#!/usr/bin/env bash
set -euo pipefail

COMMIT=b662ce66f5e0825eadca02aeed8844a39de43b16
HERE="$(cd "$(dirname "$0")" && pwd)"

rm -rf "$HERE/toolbox"
git clone --quiet https://github.com/emreg00/toolbox "$HERE/toolbox"
git -C "$HERE/toolbox" checkout --quiet "$COMMIT"
rm -rf "$HERE/toolbox/.git"
