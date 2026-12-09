#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 scripts/download.py
Rscript --vanilla scripts/analyze.R
