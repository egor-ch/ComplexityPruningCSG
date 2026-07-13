#!/usr/bin/env bash

print_help() {
    cat << EOF
Format markdown files using 'mdformat'.

Usage: ./$(basename "$0") [<options>] [<file> ...]
Options:
  --help                  Print this help.
  -i                      Edit files in place.
EOF
}

# shellcheck source=tools/ci/colors.sh
source "$(dirname "$0")/colors.sh"

for arg; do case $arg in
    -h|--help)          print_help; exit 0;;
    -i)                 fix_inplace=1;;
    -*)                 wlt_fatal_err "Unknown option '$arg'.";;
    *)                  files+=("$arg");;
esac; done

for file in "${files[@]}"; do
    cp "$file" "$file~"
    mdformat "$file~"
    if [[ $fix_inplace ]]; then
        mv "$file~" "$file"
    else
        cat "$file~"
        rm "$file~"
    fi
done
