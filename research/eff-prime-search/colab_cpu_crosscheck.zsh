#!/bin/zsh
set -eu
crosscheck_dir="$(/usr/bin/dirname "$0")"
exec /opt/homebrew/bin/python3 -B "$crosscheck_dir/colab_cpu_crosscheck.py"
