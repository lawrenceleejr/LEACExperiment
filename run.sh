#!/usr/bin/env bash
# Entry point: ./run.sh test | ./run.sh studies [names...] | ./run.sh all
# Runs inside Docker (rebuilding only when build inputs change) or on the host
# when Docker is unavailable or FORCE_HOST=1.
set -euo pipefail

cd "$(dirname "$0")"

IMAGE="${IMAGE:-ghcr.io/lawrenceleejr/leacexperiment:latest}"
HASH_INPUTS=(Dockerfile requirements.txt pyproject.toml leac)
HASH_FILE=".docker-build-hash"
HOST_CHECK() { command -v python3 >/dev/null && python3 -c "import numpy, scipy, matplotlib, pytest" 2>/dev/null; }
run_workload() {
  local cmd="${1:-all}"; shift || true
  case "$cmd" in
    test)    python3 -m pytest -q "$@" ;;
    studies) python3 scripts/run_studies.py "$@" ;;
    all)     python3 -m pytest -q && python3 scripts/run_studies.py ;;
    *)       echo "usage: ./run.sh [test|studies [names...]|all]" >&2; exit 2 ;;
  esac
}

log() { printf '\033[1;34m[run]\033[0m %s\n' "$*" >&2; }

compute_hash() {
  local existing=()
  for p in "${HASH_INPUTS[@]}"; do [[ -e "$p" ]] && existing+=("$p"); done
  [[ ${#existing[@]} -eq 0 ]] && { printf 'no-inputs'; return; }
  find "${existing[@]}" -type f -not -path '*/__pycache__/*' -exec sha256sum {} + 2>/dev/null \
    | sort | sha256sum | awk '{print $1}'
}

need_rebuild() {
  local current="$1"
  [[ "${FORCE_REBUILD:-0}" == "1" ]] && return 0
  docker image inspect "$IMAGE" >/dev/null 2>&1 || return 0
  [[ -f "$HASH_FILE" ]] || return 0
  [[ "$(cat "$HASH_FILE")" != "$current" ]]
}

run_in_docker() {
  local current; current="$(compute_hash)"
  if need_rebuild "$current"; then
    log "building $IMAGE (source changed)"
    DOCKER_BUILDKIT=1 docker build -t "$IMAGE" .
    printf '%s' "$current" > "$HASH_FILE"
  else
    log "reusing $IMAGE (no source change)"
  fi
  docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" -w /work "$IMAGE" "$@"
}

run_on_host() {
  log "running on host"
  if ! HOST_CHECK; then
    log "ERROR: host dependencies missing; pip install -r requirements.txt or run with Docker."
    exit 1
  fi
  run_workload "$@"
}

main() {
  if [[ "${IN_CONTAINER:-0}" == "1" ]]; then run_workload "$@"; return; fi
  if [[ "${FORCE_HOST:-0}" == "1" ]] || ! command -v docker >/dev/null 2>&1; then
    run_on_host "$@"
  else
    run_in_docker "$@"
  fi
}

main "$@"
