#!/usr/bin/env bash

#   Upstream: https://github.com/sunfanyunn/InfoGraph
set -euo pipefail

COMMIT=7143502d0000c0869e6bc21270e7974944bc1aaa
HERE="$(cd "$(dirname "$0")" && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

git clone --quiet https://github.com/sunfanyunn/InfoGraph "$TMP/InfoGraph"
git -C "$TMP/InfoGraph" checkout --quiet "$COMMIT"

SRC="$TMP/InfoGraph/unsupervised"
cp "$SRC/gin.py" "$SRC/losses.py" "$SRC/model.py" "$HERE/"
rm -rf "$HERE/cortex_DIM"
cp -r "$SRC/cortex_DIM" "$HERE/"
sed -i.bak 's/\.cuda()//g' "$HERE/losses.py" && rm "$HERE/losses.py.bak"

