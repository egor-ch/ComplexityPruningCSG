#!/bin/bash
#
# Define color switches and control functions.
#
# Usage: source colors.sh
#

declare -xr RED='\033[1;31m'        # for errors, warnings
declare -xr GREEN='\033[1;32m'      # for success
declare -xr YELLOW='\033[1;33m'     # for commands, branches
declare -xr BLUE='\033[1;34m'       # for file names, headers
declare -xr MAGENTA='\033[1;35m'
declare -xr CYAN='\033[1;36m'
declare -xr WHITE='\033[1;97m'      # for information
declare -xr NC='\033[0m'
declare -xr PROJECT='PAWEMM'

declare -i wlt_error=1
declare -i wlt_verbose=0
declare wlt_target_branch

wlt_fatal_err() {
    local msg="$1"
    echo -e "${RED}Fatal Error:${WHITE} $msg${NC}" >&2
    exit 1
}

wlt_print_err() {
    local msg="$1"
    echo -e " -- ${RED}Error $wlt_error:${WHITE} $msg${NC}" >&2
    ((++wlt_error))
}

wlt_warning() {
    local msg="$1"
    echo -e " -- ${RED}Warning:${WHITE} $msg${NC}" >&2
}

wlt_check() {
    local object="$1"
    local action=${2:-"Checking"}
    if [[ $wlt_verbose -gt 0 ]]; then
        echo -e " -- $action ${BLUE}$object${NC}."
    fi
}

wlt_modified_files() {
    local -n _files=$1
    local git_diff_options=(
        "--diff-filter=AM"
        "--name-only"
        "$wlt_target_branch"
    )
    mapfile -t _files < <(git diff "${git_diff_options[@]}")
}

wlt_all_git_files() {
    local -n _all_files=$1
    force_project_root
    mapfile -t _all_files < <(git ls-files)
}

#
# Parse only lines with the following format: "Error: message".
#
wlt_parse_stdin() {
    while read -r line; do
        if [[ $line == "Error: "* ]]; then
            wlt_print_err "${line#Error: }"
        else
            echo "$line"
        fi
    done
}

wlt_exit() {
    local errors=$((wlt_error-1))
    echo " -- Number of errors: $errors"
    exit $errors
}

git_parent_branch() {
    git --no-pager log --simplify-by-decoration --decorate-refs=refs/heads --format="format:%D" \
        -n2 | tail -1 | awk '{ print $NF }'
}

force_project_root() {
    [[ -f LICENSE ]] || wlt_fatal_err "Run from the project root."
}

force_bash_version() {
    local version=$1
    if [[ ${BASH_VERSINFO[0]} -lt $version ]]; then
        wlt_fatal_err "You need at least bash-$version.0 to run this script."
    fi
}

force_bash_version 4

# shellcheck disable=SC2034
wlt_target_branch=${TARGET_BRANCH:-$(git_parent_branch)}
