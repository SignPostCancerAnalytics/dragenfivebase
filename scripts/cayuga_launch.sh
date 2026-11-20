#!/usr/bin/env bash
#
# Start dragenfivebase on cayuga in the background, with the cayuga profile.
#
# Run it from a login shell, so that `module load java/jdk22` has already happened.
# Nextflow's own output goes to LAUNCH_DIR/nextflow.out; the output of earlier launches
# is kept as nextflow.out.1, nextflow.out.2 and so on. Extra arguments go to
# `nextflow run` unchanged, for example --dragen_metering_preview.
#
# A relaunch in the same LAUNCH_DIR resumes the session this launcher started there for
# the same repository, samplesheet and outdir, so libraries that already finished are
# taken from the cache. A bare -resume would pick whatever ran last in LAUNCH_DIR.
#
# Usage: scripts/cayuga_launch.sh LAUNCH_DIR SAMPLESHEET OUTDIR [nextflow args...]

set -euo pipefail

readonly NEXTFLOW_VERSION='26.04.1'
readonly START_CHECK_SECONDS=15

usage() {
    echo "Usage: $(basename "$0") LAUNCH_DIR SAMPLESHEET OUTDIR [nextflow args...]" >&2
    exit 1
}

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

if [ "$#" -lt 3 ]; then
    usage
fi

# A forgotten OUTDIR would otherwise turn the first option into the outdir
for positional in "$1" "$2" "$3"; do
    case "$positional" in
        '' | -*)
            echo "ERROR: '$positional' looks like an option, but LAUNCH_DIR, SAMPLESHEET and OUTDIR come first." >&2
            usage
            ;;
    esac
done

if [ ! -f "$2" ]; then
    echo "ERROR: SAMPLESHEET '$2' is not a file." >&2
    usage
fi

for extra in "${@:4}"; do
    case "$extra" in
        -resume*) fail "the launcher chooses the session to resume itself; leave out '$extra'." ;;
    esac
done

if ! command -v java >/dev/null 2>&1; then
    fail "java is not on PATH. Run this from a login shell, after 'module load java/jdk22'."
fi

if ! command -v realpath >/dev/null 2>&1; then
    fail "realpath is not on PATH."
fi

# Relative paths are taken from where the script was started, not from LAUNCH_DIR.
# Every path, the checkout's included, goes through realpath, so that out/, ./out, a
# path given from another directory and a path through a symlink the admins set up
# (such as /athena/elementolab for /athena/cayuga_0014) all name the same run when
# compared with the history.
physical_dir() {
    mkdir -p "$1"
    realpath "$1"
}

launch_dir=$(physical_dir "$1")
samplesheet=$(realpath "$2")
outdir=$(physical_dir "$3")
shift 3

repo_root=$(realpath "$(dirname "${BASH_SOURCE[0]}")/..")

# The user's shell pins an older Nextflow, below this pipeline's floor
export NXF_VER="$NEXTFLOW_VERSION"
export PATH="$HOME/.local/bin:$PATH"

cd "$launch_dir"

# A second launch must not take over a live run: its pid file and output are the only
# handles on it
if [ -f .nextflow.pid ]; then
    running_pid=$(cat .nextflow.pid)
    if [ -n "$running_pid" ] && kill -0 "$running_pid" 2>/dev/null; then
        fail "a Nextflow run (pid $running_pid) is still running in $launch_dir. Wait until it has ended before you launch again."
    fi
fi

# Explain a launch directory whose history has no session for these inputs, listing
# the sessions this launcher did start there
refuse_unknown_session() {
    local found
    found=$(awk -F '\t' '$7 ~ /^nextflow -bg run .* -profile cayuga --input .* --outdir / { print $7 }' .nextflow/history \
        | sed 's/^nextflow -bg run \(.*\) -profile cayuga --input \(.*\) --outdir \([^ ]*\).*$/    samplesheet \2, outdir \3 (repository \1)/' \
        | sort -u)
    {
        echo "ERROR: $launch_dir has Nextflow history but no session started by this launcher for"
        echo "    samplesheet $samplesheet, outdir $outdir (repository $repo_root)"
        echo "Resuming any other session would not see earlier results and could meter every library again."
        echo "Sessions this launcher started in $launch_dir:"
        echo "${found:-    none}"
        echo "To continue one of them, pass its samplesheet and outdir. Only start over in another LAUNCH_DIR if you mean to:"
        echo "a new LAUNCH_DIR has no cache: every library is metered again, including the ones that already finished here."
    } >&2
    exit 1
}

# History lines are tab-separated; field 6 is the session ID and field 7 the command line
launch_command="nextflow -bg run $repo_root -profile cayuga --input $samplesheet --outdir $outdir"
if [ -f .nextflow/history ]; then
    session_id=$(LAUNCH_COMMAND="$launch_command" awk -F '\t' '
        BEGIN { own = ENVIRON["LAUNCH_COMMAND"] }
        $7 == own || index($7, own " ") == 1 { session = $6 }
        END { print session }
    ' .nextflow/history)
    if [ -z "$session_id" ]; then
        refuse_unknown_session
    fi
    set -- -resume "$session_id" "$@"
fi

if [ -e nextflow.out ]; then
    previous=1
    while [ -e "nextflow.out.$previous" ]; do
        previous=$((previous + 1))
    done
    mv nextflow.out "nextflow.out.$previous"
fi
rm -f .nextflow.pid

if ! nextflow -bg run "$repo_root" \
    -profile cayuga \
    --input "$samplesheet" \
    --outdir "$outdir" \
    "$@" > nextflow.out 2>&1; then
    fail "Nextflow did not start. Read $launch_dir/nextflow.out"
fi

# Start-up checks fail within seconds; a run that is already gone did not start
sleep "$START_CHECK_SECONDS"
started_pid=$(cat .nextflow.pid 2>/dev/null || true)
if [ -z "$started_pid" ] || ! kill -0 "$started_pid" 2>/dev/null; then
    fail "Nextflow had already exited $START_CHECK_SECONDS seconds after the launch. Read $launch_dir/nextflow.out"
fi

echo "Started dragenfivebase in $launch_dir (pid $started_pid); follow it with: tail -f $launch_dir/nextflow.out"
