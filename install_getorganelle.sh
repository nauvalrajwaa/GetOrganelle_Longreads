#!/usr/bin/env bash
set -euo pipefail

# Usage: ./install_getorganelle.sh [download_dir]
# Default download_dir: ~/Downloads

DOWNLOAD_DIR="${1:-$HOME/Downloads}"
REPO_VER="1.7.4.1"
DEP_VER="v1.7.0"

mkdir -p "$DOWNLOAD_DIR"
cd "$DOWNLOAD_DIR"

echo "Downloading GetOrganelle ${REPO_VER}..."
curl -L "https://github.com/Kinggerm/GetOrganelle/archive/${REPO_VER}.tar.gz" | tar zx
if [ -d "GetOrganelle-${REPO_VER}" ]; then
  mv "GetOrganelle-${REPO_VER}" GetOrganelle
fi

cd GetOrganelle

# Choose dependency archive by OS
OS_NAME=$(uname)
if [ "$OS_NAME" = "Linux" ]; then
  DEP_ARCH="v1.7.0-linux.tar.gz"
elif [ "$OS_NAME" = "Darwin" ]; then
  DEP_ARCH="v1.7.0-macOS.tar.gz"
else
  echo "Unsupported OS: $OS_NAME" >&2
  exit 1
fi

echo "Downloading GetOrganelleDep ${DEP_VER} (${DEP_ARCH}) into $(pwd)..."
curl -L "https://github.com/Kinggerm/GetOrganelleDep/releases/download/${DEP_VER}/${DEP_ARCH}" | tar zx

cd ..

# Install pip if missing
if ! command -v pip >/dev/null 2>&1; then
  echo "pip not found — installing pip..."
  curl https://bootstrap.pypa.io/get-pip.py -o /tmp/get-pip.py
  python3 /tmp/get-pip.py
fi

# Install the package
echo "Installing GetOrganelle via pip (local path)..."
# Use --user by default if not running as root
PIP_OPTS=""
if [ "$EUID" -ne 0 ]; then
  PIP_OPTS="--user"
fi
pip install $PIP_OPTS ./GetOrganelle

# Optional Python libraries
echo "Installing optional Python libraries (psutil, matplotlib)..."
pip install $PIP_OPTS psutil matplotlib || true

echo "Installation finished. Note: external binaries (minimap2, samtools, blastn/makeblastdb, spades/flye/canu/raven) must be installed or provided via --which- flags when running scripts."
