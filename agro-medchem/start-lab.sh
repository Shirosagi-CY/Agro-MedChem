#!/bin/sh
set -eu
root="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
exec "${AGRO_LAB_PYTHON:-python3}" -B -X utf8 "$root/scripts/lab/setup_runtime.py" --launch "$@"
