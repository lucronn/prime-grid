#!/bin/zsh
set -eu
stage=${0:A:h}
export PYTHONPATH="$stage/vendor"
exec /opt/homebrew/bin/python3.13 -B "$stage/prmers_handoff.py" "$@"
