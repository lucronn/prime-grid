#!/bin/zsh
set -eu
umask 077
project_dir="${0:A:h}"
exec "$HOME/.local/share/uv/tools/google-colab-cli/bin/python" -B "$project_dir/colab_tf_band.py" "$@"
