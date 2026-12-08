#!/usr/bin/env bash
# Usage: science/run.sh setup | data | list | <experiment id, e.g. e1> | all
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(dirname "$HERE")"
VENV="${SPORA_VENV:-$REPO/.venv}"
export SPORA_ROOT="${SPORA_ROOT:-$REPO}"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
PY="$VENV/bin/python"

need_env() {
  [ -x "$PY" ] || { echo "No environment at $VENV. Run: science/run.sh setup" >&2; exit 1; }
  SSL_CERT_FILE="$("$PY" -m certifi)"
  export SSL_CERT_FILE
}

run_experiment() {
  local files=("$HERE"/experiments/"$1"_*.py)
  [ -f "${files[0]}" ] || { echo "Unknown experiment: $1. Try: science/run.sh list" >&2; exit 1; }
  [ -f "$SPORA_ROOT/data/science/samples.parquet" ] || { echo "No data yet. Run: science/run.sh data" >&2; exit 1; }
  "$PY" "${files[0]}"
}

case "${1:-}" in
  setup)
    if command -v uv >/dev/null; then
      uv venv --allow-existing --python 3.13 "$VENV"
      uv pip install --python "$PY" -r "$HERE/requirements.txt"
    else
      python3 -m venv "$VENV"
      "$PY" -m pip install -r "$HERE/requirements.txt"
    fi
    ;;
  data)
    need_env
    "$PY" "$HERE/data/download.py"
    "$PY" "$HERE/data/build_table.py"
    "$PY" "$HERE/data/build_lineages.py"
    "$PY" "$HERE/data/fetch_hourly.py"
    ;;
  list)
    ls "$HERE"/experiments/e[0-9]*_*.py 2>/dev/null | xargs -n1 basename | sed 's/\.py$//'
    ;;
  all)
    need_env
    for f in "$HERE"/experiments/e[0-9]*_*.py; do
      id="$(basename "$f")"
      run_experiment "${id%%_*}"
    done
    ;;
  e[0-9]*)
    need_env
    run_experiment "$1"
    ;;
  *)
    sed -n '2p' "$0" >&2
    exit 1
    ;;
esac
