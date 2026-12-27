#!/usr/bin/env bash
set -euo pipefail
python src/run_pipeline.py --email "${NCBI_EMAIL:?Set NCBI_EMAIL first}"
