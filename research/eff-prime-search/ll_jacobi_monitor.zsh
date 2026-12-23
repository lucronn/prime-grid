#!/bin/zsh
set -eu
handoff="$HOME/Library/Application Support/eff-prime-search/prmers-handoff"
if (( $# == 0 )) && [[ ! -f "$handoff/production/matched.json" ]]; then
    exit 0
fi
export PYTHONPATH="$handoff/vendor:$handoff:$HOME/Projects/eff-prime-search"
exec /opt/homebrew/bin/python3.13 -B "${0:A:h}/ll_jacobi_monitor.py" "$@"
