#!/bin/bash
# Homebrew / system packages for FlexAIDdS on macOS Cloud Agents.
# Runs under /bin/bash 3.2; do not use bash 4+ syntax.
set -euo pipefail

export PATH="/opt/homebrew/bin:/opt/homebrew/sbin:${PATH}"
export HOMEBREW_PREFIX="/opt/homebrew"
export HOMEBREW_NO_AUTO_UPDATE=1
export HOMEBREW_NO_INSTALL_CLEANUP=1

if [ "$(uname -s)" != "Darwin" ]; then
  echo "macos-base-install.sh must run on macOS (Darwin)." >&2
  exit 1
fi

# Keep brew work out of the repository checkout.
cd /tmp

if ! command -v brew >/dev/null 2>&1; then
  echo "Homebrew is required and should already be on the macOS Cloud Agent image." >&2
  exit 1
fi

# cmake >= 3.28, Ninja, and libomp match .github/workflows/ci.yml macos_cpu_tests
# and metal-self-hosted.yml. Do not brew-install eigen: cmake/FlexAIDEigen.cmake
# pins Eigen 5.0.1 and CMake fetches that tarball, hash-verified.
# Xcode (Apple Clang, Metal, Accelerate) is provided by the macOS image.
brew install cmake ninja libomp

if ! command -v cmake >/dev/null 2>&1; then
  echo "cmake is not on PATH after brew install." >&2
  exit 1
fi
if ! command -v ninja >/dev/null 2>&1; then
  echo "ninja is not on PATH after brew install." >&2
  exit 1
fi

python3 - <<'PY'
import subprocess
import sys

out = subprocess.check_output(["cmake", "--version"], universal_newlines=True)
ver = out.splitlines()[0].split()[-1]
parts = ver.split(".")
major = int(parts[0])
minor = int(parts[1]) if len(parts) > 1 else 0
if (major, minor) < (3, 28):
    sys.stderr.write("CMake >= 3.28 is required, found %s\n" % ver)
    sys.exit(1)
print("cmake %s" % ver)
PY

LIBOMP_PREFIX="$(brew --prefix libomp)"
if [ ! -f "${LIBOMP_PREFIX}/include/omp.h" ] || [ ! -f "${LIBOMP_PREFIX}/lib/libomp.dylib" ]; then
  echo "libomp is missing omp.h or libomp.dylib under ${LIBOMP_PREFIX}." >&2
  exit 1
fi

echo "Homebrew prefix: $(brew --prefix)"
echo "libomp prefix: ${LIBOMP_PREFIX}"
ninja --version
xcrun -f clang++
clang++ --version | head -n 1
