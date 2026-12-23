#!/bin/zsh
emulate -LR zsh
set -euo pipefail
umask 077
state_dir="$HOME/Library/Application Support/eff-prime-search"
export PYTHONPATH="$state_dir/mfakto-78"
exec /usr/bin/python3 -B -u "${0:A:h}/tf_chain.py" "$state_dir" "$@"
