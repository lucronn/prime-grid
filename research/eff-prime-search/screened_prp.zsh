#!/bin/zsh
set -eu
umask 077
stage=${0:A:h}
export PYTHONPATH="$stage/../mfakto-78:$stage/../prmers-handoff/vendor"
exec /opt/homebrew/bin/python3.13 -B "$stage/screened_prp_worker.py" "$stage"
