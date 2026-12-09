#!/usr/bin/env bash
# Use the offline mpmath environment. The Python entry also runs directly with mpmath installed.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
exec uv run --no-project --offline --with mpmath python -B "$here/replay.py" "$@"
