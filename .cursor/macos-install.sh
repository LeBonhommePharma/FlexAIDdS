#!/bin/bash
# Repo-specific FlexAIDdS setup for macOS Cloud Agents.
# Runs under /bin/bash 3.2; do not use bash 4+ syntax.
set -euo pipefail

export PATH="/opt/homebrew/bin:/opt/homebrew/sbin:${PATH}"
export HOMEBREW_PREFIX="/opt/homebrew"

if [ "$(uname -s)" != "Darwin" ]; then
  echo "macos-install.sh must run on macOS (Darwin)." >&2
  exit 1
fi

REPO_ROOT=""
if [ -d "/agent/repos/FlexAIDdS" ]; then
  REPO_ROOT="/agent/repos/FlexAIDdS"
elif [ -f "./CMakeLists.txt" ] && [ -f "./python/pyproject.toml" ]; then
  REPO_ROOT="$(pwd)"
else
  echo "FlexAIDdS checkout not found at /agent/repos/FlexAIDdS or cwd." >&2
  exit 1
fi
cd "${REPO_ROOT}"

# Python venv + package extras used by pytest (numpy/scipy come from pyproject).
# uv venv does not install pip unless --seed is passed; recreate if pip is missing.
venv_has_pip() {
  [ -x ".venv/bin/python" ] && .venv/bin/python -m pip --version >/dev/null 2>&1
}

if ! venv_has_pip; then
  rm -rf .venv
  if command -v uv >/dev/null 2>&1; then
    uv venv --seed .venv
  else
    python3 -m venv .venv
  fi
fi

if ! venv_has_pip; then
  echo "Python virtualenv is missing pip after creation." >&2
  exit 1
fi

# shellcheck disable=SC1091
. .venv/bin/activate
export PATH="${REPO_ROOT}/.venv/bin:${PATH}"

python -m pip install --upgrade pip
python -m pip install "pybind11[global]" pandas matplotlib

# Fetch the same Eigen pin CMake uses. setup.py will not see brew Eigen
# (intentionally not installed) and otherwise skips flexaidds._core.
EIGEN_INCLUDE_DIR="$(bash scripts/ci/eigen_pin.sh fetch /tmp/flexaidds-eigen)"
export EIGEN_INCLUDE_DIR
if [ ! -f "${EIGEN_INCLUDE_DIR}/Eigen/Dense" ]; then
  echo "Pinned Eigen headers missing at ${EIGEN_INCLUDE_DIR}." >&2
  exit 1
fi

python -m pip install -e "./python[dev,yaml]"
python - <<'PY'
import flexaidds as fd
if not getattr(fd, "HAS_CORE_BINDINGS", False):
    raise SystemExit("flexaidds._core did not build; native Python bindings are required")
print("flexaidds", fd.__version__, "HAS_CORE_BINDINGS=True")
PY

# Metal shaders need the Xcode metal compiler. Download the component only
# when it is missing; do not switch or reinstall Xcode here.
if ! xcrun -f metal >/dev/null 2>&1; then
  echo "Metal compiler missing; downloading MetalToolchain component."
  xcodebuild -downloadComponent MetalToolchain
fi
if ! xcrun -f metal >/dev/null 2>&1; then
  echo "xcrun -f metal failed after MetalToolchain download." >&2
  exit 1
fi
if ! xcrun -f metallib >/dev/null 2>&1; then
  echo "xcrun -f metallib failed; Metal library linker is required." >&2
  exit 1
fi

LIBOMP_PREFIX="$(brew --prefix libomp)"
PYBIND11_CMAKE_DIR="$(python -m pybind11 --cmakedir)"

# Configure-only check: proves CMake, Apple Clang, libomp, Metal, Eigen fetch,
# GoogleTest fetch, and pybind11 can configure. Full compile/ctest is left to
# the agent so the environment build stays within the install budget.
cmake -S . -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$(brew --prefix)" \
  -DOpenMP_ROOT="${LIBOMP_PREFIX}" \
  -DPython3_EXECUTABLE="${REPO_ROOT}/.venv/bin/python" \
  -Dpybind11_DIR="${PYBIND11_CMAKE_DIR}" \
  -DFLEXAIDS_USE_CUDA=OFF \
  -DFLEXAIDS_USE_METAL=ON \
  -DFLEXAIDS_USE_OPENMP=ON \
  -DBUILD_PYTHON_BINDINGS=ON \
  -DBUILD_TESTING=ON \
  -DFLEXAIDS_STRICT_SOURCE_VALIDATION=ON \
  -DCMAKE_LIBRARY_OUTPUT_DIRECTORY="${REPO_ROOT}/python/flexaidds"

if grep -E '^FLEXAIDS_USE_METAL:BOOL=OFF' build/CMakeCache.txt >/dev/null 2>&1; then
  echo "CMake resolved FLEXAIDS_USE_METAL=OFF despite -DFLEXAIDS_USE_METAL=ON." >&2
  exit 1
fi

echo "macOS install complete."
echo "Verify a build with:"
echo "  cmake --build build --parallel"
echo "  cmake --build build --parallel --target _core"
echo "  ctest --test-dir build --output-on-failure"
echo "  .venv/bin/python -m pytest python/tests -q"
