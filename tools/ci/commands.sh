#!/bin/bash
#
# Define commands for running programs within `bash -e` shell.
#
# Usage: source commands.sh
#

source "tools/ci/colors.sh"

declare -i wlt_failures=0

_wlt_line() {
    printf '=%.0s' $(seq -7 ${#1})
    printf '\n'
}

wlt_info() {
    _wlt_line "$1"
    echo -e "=== ${BLUE}$1${NC} ==="
    _wlt_line "$1"
}


wlt_run() {
    local commands=$*
    [[ -z "$commands" ]] && mapfile -t commands
    for cmd in "${commands[@]}"; do
        [[ $cmd ]] || continue
        echo -e "${YELLOW}$cmd${NC}"
        if eval "(set -o pipefail; $cmd)"; then
            echo -e "${GREEN}\xe2\x9c\x93 passed:${NC} $cmd"
        else
            echo -e "${RED}\xe2\x9c\x97 failed (code=$?):${NC} $cmd"
            ((++wlt_failures))
        fi
    done
}

wlt_summary() {
    echo "Number of failures: $wlt_failures"
    exit $wlt_failures
}
