#!/usr/bin/env bash
# The one metered DRAGEN invocation, shared by every DRAGEN process.
#
# Usage: dragen_run.sh OPEN_FILES LICENCE_ATTEMPTS LICENCE_RETRY_WAIT DRAGEN_ARG...
#
# Runs dragen with the given arguments, then --intermediate-results-dir in a scratch
# directory, from the current directory (the task directory). Each attempt's output
# goes to dragen_attempt_<n>.out. A licence-server refusal is retried only when it
# came before the run was licensed and left no usage record; the script exits with
# DRAGEN's own status.
set -Ceuo pipefail

# A blank or missing number would shift DRAGEN's own arguments into its place, and
# --metering-preview with them, so the three are checked before anything runs
is_whole_number() {
    case "$1" in
        ''|*[!0-9]*) return 1 ;;
    esac
}
if [ "$#" -lt 3 ] || ! is_whole_number "$1" || ! is_whole_number "$2" || ! is_whole_number "$3"; then
    echo "ERROR: dragen_run.sh needs three whole numbers (open files, licence attempts, licence retry wait) before the DRAGEN arguments, but got '${1:-}' '${2:-}' '${3:-}'. DRAGEN was not run." >&2
    exit 2
fi

open_files=$1
licence_attempts=$2
licence_retry_wait=$3
shift 3

if ! command -v dragen >/dev/null 2>&1; then
    echo "ERROR: no dragen executable on PATH (PATH=$PATH). Set --dragen_home to the DRAGEN install directory." >&2
    exit 1
fi

current_open_files=$(ulimit -n)
case "$current_open_files" in
    ''|*[!0-9]*) ;;
    *) if [ "$current_open_files" -lt "$open_files" ]; then ulimit -n "$open_files"; fi ;;
esac

scratch=$(mktemp -d "${TMPDIR:-/tmp}/dragen-XXXXXXXX")
trap 'rm -rf "$scratch"' EXIT

# Retry only a refusal that came before the run was licensed and left no usage
# record. Any doubt (no output file, a success line, a usage file) means no retry.
licence_refused_unmetered() {
    grep -q 'LM server returned HTTP error' "$1" || return 1
    if grep -q 'License Authentication Success' "$1"; then return 1; fi
    for usage in Software_run_*_usage.txt; do
        if [ -e "$usage" ]; then return 1; fi
    done
    return 0
}

attempt=1
while true; do
    # Read DRAGEN's own status: under -e a failed pipeline would end the script
    # first, and under pipefail the pipeline's status could be tee's
    set +e
    dragen \
        "$@" \
        --intermediate-results-dir "$scratch" \
        2>&1 | tee "dragen_attempt_${attempt}.out"
    status=${PIPESTATUS[0]}
    set -e
    if [ "$status" -eq 0 ]; then
        break
    fi
    if [ "$attempt" -ge "$licence_attempts" ] || ! licence_refused_unmetered "dragen_attempt_${attempt}.out"; then
        exit "$status"
    fi
    echo "WARNING: the licence server refused DRAGEN on attempt $attempt of ${licence_attempts} before the run was licensed, and nothing was metered; trying again in ${licence_retry_wait} s" >&2
    sleep "$licence_retry_wait"
    attempt=$((attempt + 1))
done
