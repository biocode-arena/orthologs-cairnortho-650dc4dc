#!/bin/bash
set -euo pipefail
if [[ $# != 3 ]]; then
    echo 'usage: run.sh proteomes.tar out.tsv threads' >&2
    exit 2
fi
tool_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
if [[ ! -x "$tool_dir/cairn" ]]; then
    "$tool_dir/build.sh"
fi
prediction=$(mktemp -- "$2.XXXXXX")
trap 'rm -f -- "$prediction"' EXIT
python3 "$tool_dir/read_proteomes.py" "$1" | "$tool_dir/cairn" "$prediction" "$3"
mv -f -- "$prediction" "$2"
