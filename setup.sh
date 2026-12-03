#!/usr/bin/env bash
# One-off setup inside WSL (Ubuntu). Heavy files go to $FW_WORK (default ~/fw_work), not this folder.
set -euo pipefail
WORK="${FW_WORK:-$HOME/fw_work}"
sudo apt-get update -qq
sudo apt-get install -y -qq build-essential cmake git libhdf5-dev python3-venv
mkdir -p "$WORK"
[ -d "$WORK/.venv" ] || python3 -m venv "$WORK/.venv"
"$WORK/.venv/bin/pip" install -q --upgrade pip
"$WORK/.venv/bin/pip" install -q numpy scipy h5py
"$WORK/.venv/bin/python" "$(dirname "$0")/setup_fw.py"
echo
echo "Done. Each new terminal:  source $WORK/.venv/bin/activate"
