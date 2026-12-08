#!/usr/bin/env bash

# Install HLA-Pipeline and its macOS runtime dependencies.
# This script supports both Intel and Apple Silicon Macs through Homebrew.

set -euo pipefail

if [[ "$(uname -s)" != "Darwin" ]]; then
    echo "This installer is for macOS only." >&2
    exit 1
fi

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="${PROJECT_DIR}/.venv"
PYTHON_FORMULA="${HLA_PYTHON_FORMULA:-python@3.13}"

fail() {
    echo "Error: $*" >&2
    exit 1
}

if ! xcode-select -p >/dev/null 2>&1; then
    cat >&2 <<'EOF'
Xcode Command Line Tools are required. Run this command, complete Apple's installer,
then run this script again:

    xcode-select --install
EOF
    exit 1
fi

if ! command -v brew >/dev/null 2>&1; then
    echo "Homebrew was not found; installing it now..."
    NONINTERACTIVE=1 /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
fi

# Make brew available in this process on both supported macOS architectures.
if [[ -x /opt/homebrew/bin/brew ]]; then
    eval "$(/opt/homebrew/bin/brew shellenv)"
elif [[ -x /usr/local/bin/brew ]]; then
    eval "$(/usr/local/bin/brew shellenv)"
else
    fail "Homebrew installation completed, but brew could not be located."
fi

if ! brew info --formula "${PYTHON_FORMULA}" >/dev/null 2>&1; then
    fail "Homebrew formula ${PYTHON_FORMULA} is unavailable. Set HLA_PYTHON_FORMULA to a supported formula and retry."
fi

echo "Installing build tools and Python/Tk support..."
brew install automake libtool "${PYTHON_FORMULA}"

PYTHON_MINOR="${PYTHON_FORMULA#python@}"
PYTHON_BIN="$(brew --prefix "${PYTHON_FORMULA}")/bin/python${PYTHON_MINOR}"
[[ -x "${PYTHON_BIN}" ]] || fail "Could not find ${PYTHON_BIN}."

# Homebrew distributes tkinter separately from versioned Python formulas. Install
# the matching formula when available, with an unversioned fallback for older brew.
TK_FORMULA="python-tk@${PYTHON_MINOR}"
if brew info --formula "${TK_FORMULA}" >/dev/null 2>&1; then
    brew install "${TK_FORMULA}"
elif brew info --formula python-tk >/dev/null 2>&1; then
    brew install python-tk
else
    fail "No Homebrew tkinter formula is available for Python ${PYTHON_MINOR}."
fi

echo "Creating virtual environment in ${VENV_DIR}..."
if [[ ! -x "${VENV_DIR}/bin/python" ]]; then
    "${PYTHON_BIN}" -m venv "${VENV_DIR}"
fi

"${VENV_DIR}/bin/python" -m pip install --upgrade pip setuptools wheel
"${VENV_DIR}/bin/python" -m pip install "${PROJECT_DIR}"

echo "Verifying Python, tkinter, and project dependencies..."
"${VENV_DIR}/bin/python" - <<'PY'
import tkinter
import pandas
import numpy
import matplotlib
import seaborn
import palmotif
import platformdirs

print(f"Python {__import__('sys').version.split()[0]}")
print(f"Tk {tkinter.Tcl().eval('info patchlevel')}")
print("Project dependencies imported successfully.")
PY

# Make the installed commands available in future terminal sessions without
# requiring users to remember to activate the virtual environment.
LOCAL_BIN="${HOME}/.local/bin"
mkdir -p "${LOCAL_BIN}"
ln -sf "${VENV_DIR}/bin/hla-pipeline" "${LOCAL_BIN}/hla-pipeline"
ln -sf "${VENV_DIR}/bin/hla-pipeline-gui" "${LOCAL_BIN}/hla-pipeline-gui"

PATH_LINE='export PATH="$HOME/.local/bin:$PATH"'
for shell_profile in "${HOME}/.zprofile" "${HOME}/.bash_profile"; do
    touch "${shell_profile}"
    if ! grep -Fqx "${PATH_LINE}" "${shell_profile}"; then
        printf '\n%s\n' "${PATH_LINE}" >> "${shell_profile}"
    fi
done

export PATH="${LOCAL_BIN}:${PATH}"
echo
echo "HLA-Pipeline installation completed."
echo "Run: hla-pipeline-gui"
echo "Or activate the project environment with: source ${VENV_DIR}/bin/activate"
