#!/usr/bin/env bash
#
# tests/check-local.sh: the checks to run before every push.
#
# Runs the steps of tests/ci.sh on this machine and in a Linux container:
#
#   native:  lint, release, asan, python 3.14
#   macOS:   compile Kalign and the tests for x86_64 (build only)
#   linux:   asan (with leak detection), release, python 3.11 (needs podman)
#
# Usage:
#   tests/check-local.sh           # everything
#   tests/check-local.sh --quick   # native steps only; never "Safe to push"
#
# A step that did not run is NOT VERIFIED. The checks run on the working tree,
# but a push sends commits only. The exit status is 0 only if every step ran and
# passed and nothing is left to commit. Logs are in build-ci/logs/.
#
# KALIGN_CI_BUILD  where everything is built (default: build-ci/)
# KALIGN_CI_JOBS   parallel jobs per side, native and Linux (default: half the cores)
#
# Must run with the bash 3.2 of macOS.

set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"

quick=0
for arg in "$@"; do
    case "$arg" in
        --quick) quick=1 ;;
        -h | --help)
            awk 'NR > 2 { if (!/^#/) exit; sub(/^# ?/, ""); print }' "$0"
            exit 0
            ;;
        *)
            echo "unknown option: $arg (try --help)" >&2
            exit 2
            ;;
    esac
done

build=${KALIGN_CI_BUILD:-$root/build-ci}
mkdir -p "$build"
build=$(cd "$build" && pwd)
logs="$build/logs"
rm -rf "$logs"
mkdir -p "$logs"
export KALIGN_CI_BUILD="$build"
cores=$(getconf _NPROCESSORS_ONLN)
export KALIGN_CI_JOBS=${KALIGN_CI_JOBS:-$(((cores + 1) / 2))}

steps="lint release asan python-3.14"
if [ "$(uname -s)" = Darwin ]; then
    steps="$steps x86_64-compile"
fi
steps="$steps linux-asan linux-release linux-python-3.11"

# run <name> <command...>: log the output and record PASS or FAIL.
run() {
    local name=$1 start=$SECONDS result=PASS
    shift
    "$@" > "$logs/$name.log" 2>&1 < /dev/null || result=FAIL
    echo "$result $((SECONDS - start))s" > "$logs/$name.status"
    echo "  $result  $name ($((SECONDS - start)) s)"
}

not_run() {
    local reason=$1 name
    shift
    for name in "$@"; do
        echo "NOT VERIFIED ($reason)" > "$logs/$name.status"
        echo "  NOT VERIFIED  $name ($reason)"
    done
}

x86_compile() {
    local dir="$build/x86_64"
    rm -rf "$dir"
    cmake -S "$root" -B "$dir" -DCMAKE_BUILD_TYPE=Release -DCMAKE_OSX_ARCHITECTURES=x86_64 &&
        cmake --build "$dir" --parallel "$KALIGN_CI_JOBS"
}

native_side() {
    run lint tests/ci.sh lint
    run release tests/ci.sh release
    run asan tests/ci.sh asan
    run python-3.14 tests/ci.sh python 3.14
    if [ "$(uname -s)" = Darwin ]; then
        run x86_64-compile x86_compile
    fi
}

# What git would commit: tracked and new files that are not ignored.
pack_tree() {
    git ls-files -z --cached --others --exclude-standard |
        while IFS= read -r -d '' file; do
            if [ -e "$file" ]; then printf '%s\0' "$file"; fi
        done |
        COPYFILE_DISABLE=1 tar -c -f "$build/tree.tar" --null -T -
}

# in_linux <ci.sh arguments>: the tree is copied in, nothing is mounted from here.
in_linux() {
    podman run --rm -i --memory=4g -e KALIGN_CI_JOBS="$KALIGN_CI_JOBS" \
        -v kalign-check-uv:/root/.cache/uv "$image" \
        bash -c 'mkdir /src && tar -x -f - -C /src && cd /src && tests/ci.sh "$@" && echo KALIGN-CHECK-PASSED' ci "$@" \
        < "$build/tree.tar"
}

# Like run(), but a step passes only if the container also says so: podman can
# exit with 0 after a failure, for example when its disk is full.
run_linux() {
    local name=$1 start=$SECONDS result=PASS
    shift
    in_linux "$@" > "$logs/$name.log" 2>&1 || result=FAIL
    grep -q '^KALIGN-CHECK-PASSED$' "$logs/$name.log" || result=FAIL
    echo "$result $((SECONDS - start))s" > "$logs/$name.status"
    echo "  $result  $name ($((SECONDS - start)) s)"
}

linux_side() {
    local linux_steps="linux-asan linux-release linux-python-3.11"
    if [ "$quick" = 1 ]; then
        not_run "--quick" $linux_steps
        return
    fi
    if ! command -v podman > /dev/null 2>&1; then
        not_run "podman is not installed" $linux_steps
        return
    fi
    if ! podman info > /dev/null 2>&1; then
        not_run "podman does not answer; try: podman machine start" $linux_steps
        return
    fi
    # Built once; a change of the Containerfile gives a new tag.
    image="kalign-check:$(cksum < tests/Containerfile.check | cut -d' ' -f1)"
    if ! podman image exists "$image"; then
        if ! podman build -t "$image" - < tests/Containerfile.check > "$logs/linux-image.log" 2>&1; then
            cat "$logs/linux-image.log"
            not_run "the container image did not build" $linux_steps
            return
        fi
    fi
    if ! pack_tree; then
        not_run "could not copy the working tree" $linux_steps
        return
    fi
    run_linux linux-asan asan
    run_linux linux-release release
    run_linux linux-python-3.11 python 3.11
}

start=$SECONDS
echo "Running the checks; logs in $logs"
trap 'trap - INT TERM; kill 0' INT TERM
native_side &
native_pid=$!
linux_side &
linux_pid=$!
wait "$native_pid" || true
wait "$linux_pid" || true

for name in $steps; do
    if [ -f "$logs/$name.status" ] && grep -q '^FAIL' "$logs/$name.status"; then
        printf '\n======== log of the failed step: %s ========\n' "$name"
        cat "$logs/$name.log"
    fi
done

printf '\nSummary (%s s)\n' "$((SECONDS - start))"
bad=0
for name in $steps; do
    status="NOT VERIFIED (no result)"
    if [ -f "$logs/$name.status" ]; then status=$(cat "$logs/$name.status"); fi
    printf '  %-20s %s\n' "$name" "$status"
    case "$status" in
        PASS*) ;;
        *) bad=1 ;;
    esac
done
echo

if [ "$bad" != 0 ]; then
    echo "Do NOT push: not every step ran and passed."
    exit 1
fi
changes=$(git status --porcelain)
if [ -n "$changes" ]; then
    echo "$changes"
    echo "All steps ran and passed, but the changes above are not committed."
    echo "Do NOT push: commit them and run this script again."
    exit 1
fi
echo "All steps ran and passed. Safe to push."
echo "(The x86-64 CPU model job runs on GitHub only.)"
