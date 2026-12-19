#!/bin/sh
set -eu
cd -- "$(dirname -- "$0")"
target=$(mktemp ./cairn.XXXXXX)
trap 'rm -f "$target"' EXIT
"${CXX:-g++}" -O3 -std=c++17 -pthread -Wall -Wextra main.cpp -o "$target"
chmod 755 "$target"
mv -f "$target" cairn
