#!/usr/bin/env bash
# Runs every plugin's test suite. Usage: ./run_tests.sh  (pip install -r plugins/ps-consequence/requirements.txt first)
set -e
cd "$(dirname "$0")"
for p in plugins/*/; do echo "== $p"; (cd "$p/engine" && python -m pytest -q -p no:cacheprovider ../tests); done
