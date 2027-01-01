#!/usr/bin/env bash
#
# The one definition of Kalign's checks. .github/workflows/ci.yml and
# tests/check-local.sh both call this script.
#
# Usage: tests/ci.sh lint | release | asan | python <version>
#
# KALIGN_CI_BUILD  where everything is built (default: build-ci/ in the repository)
# KALIGN_CI_JOBS   parallel jobs (default: all cores)

set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"

build=${KALIGN_CI_BUILD:-$root/build-ci}
mkdir -p "$build"
build=$(cd "$build" && pwd)
jobs=${KALIGN_CI_JOBS:-$(getconf _NPROCESSORS_ONLN)}

usage() {
    echo "usage: tests/ci.sh lint | release | asan | python <version>" >&2
    exit 2
}

# A fresh build each time, as on GitHub.
c_build() {
    local dir=$1 type=$2
    rm -rf "$dir"
    cmake -S "$root" -B "$dir" -DCMAKE_BUILD_TYPE="$type"
    cmake --build "$dir" --parallel "$jobs"
}

# A Python environment with the development tools at the versions in uv.lock.
python_env() {
    venv=$1
    shift
    UV_PROJECT_ENVIRONMENT="$venv" uv sync --locked --only-group dev "$@"
}

lint() {
    python_env "$build/venv-lint"
    "$venv/bin/black" --check --diff python-kalign
    "$venv/bin/isort" --check-only --diff python-kalign
    "$venv/bin/flake8" python-kalign --count --select=E9,F63,F7,F82 --show-source --statistics
}

release() {
    c_build "$build/release" Release
    ctest --test-dir "$build/release" -j "$jobs" --output-on-failure --no-tests=error
}

asan() {
    if [ "$(uname -s)" = Linux ]; then
        export ASAN_OPTIONS=detect_leaks=1
        echo "leak detection is on"
    else
        unset ASAN_OPTIONS
        echo "NOTE: macOS has no leak detection; leaks are only found on Linux"
    fi
    c_build "$build/asan" ASAN
    ctest --test-dir "$build/asan" -j "$jobs" -LE slow --output-on-failure --no-tests=error
}

# Build the source package and a wheel, install that wheel and run pytest on it.
python_package() {
    local version=$1 dist="$build/dist-$1" allowed found extra
    python_env "$build/venv-$version" --python "$version"
    export PATH="$venv/bin:$PATH"

    rm -rf "$dist"
    CMAKE_BUILD_PARALLEL_LEVEL="$jobs" "$venv/bin/python" -m build --installer uv --outdir "$dist"
    "$venv/bin/twine" check "$dist"/*

    # Only what building and testing the package needs (pyproject.toml, sdist.exclude);
    # research material must never reach PyPI.
    allowed=".gitignore AUTHORS CITATION.cff CMakeLists.txt COPYING ChangeLog PKG-INFO README-python.md README.md lib pyproject.toml python-kalign src tests"
    found=$(tar tzf "$dist"/*.tar.gz | cut -d/ -f2 | grep -v '^$' | LC_ALL=C sort -u)
    extra=$(LC_ALL=C comm -13 <(tr ' ' '\n' <<< "$allowed" | LC_ALL=C sort) <(echo "$found"))
    if [ -n "$extra" ]; then
        echo "unexpected top-level paths in the source package:"
        echo "$extra"
        exit 1
    fi

    # By file name, so that no published package can be installed instead.
    uv pip install --python "$venv/bin/python" --reinstall --no-deps "$dist"/*.whl

    if [ "$(command -v kalign-py)" != "$venv/bin/kalign-py" ]; then
        echo "the installed kalign-py command was not found"
        exit 1
    fi

    "$venv/bin/python" -m pytest tests/python -v -rs --color=no -p no:cacheprovider 2>&1 |
        tee "$build/pytest-$version.log"

    # All ecosystem packages are installed, so a skipped test there is an error.
    test -f tests/python/test_ecosystem_real.py
    if grep -E 'SKIPPED.*test_ecosystem_real|test_ecosystem_real.*SKIPPED' "$build/pytest-$version.log"; then
        echo "tests in test_ecosystem_real.py were skipped"
        exit 1
    fi
}

case "${1:-}" in
    lint) lint ;;
    release) release ;;
    asan) asan ;;
    python)
        [ $# -eq 2 ] || usage
        python_package "$2"
        ;;
    *) usage ;;
esac
