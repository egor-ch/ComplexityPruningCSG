#!/usr/bin/env bash

print_help() {
    cat << EOF
Check whether all given commits meet the convention.

Usage: ./$(basename "$0") [<options>]
Options:
  --help                  Print this help.
  --target=<git-ref>      Specify the target branch (the parent branch by default).
  --verbose=<level>       Possible levels: 0 (errors), 1 (commits), 2 (commit details).

Environment variables:
  TARGET_BRANCH           Alias for --target option.
EOF
}

# shellcheck source=tools/ci/colors.sh
source "$(dirname "$0")/colors.sh"

for arg; do case $arg in
    -h|--help)          print_help; exit 0;;
    --target=*)         wlt_target_branch=${arg#*=};;
    --verbose=*)        wlt_verbose=${arg#*=};;
    *)                  wlt_fatal_err "Unknown parameter/option '$arg'.";;
esac; done

err() {
    local abbrev_commit_hash=$1
    local msg=$2
    wlt_print_err "($abbrev_commit_hash) $msg"
}

list_git_files() {
    local abbrev_commit_hash=$1
    git diff-tree --pretty --color=always --name-status "$abbrev_commit_hash" -r
}

dir=$(dirname "$0")

for commit in $(git rev-list "$wlt_target_branch..HEAD"); do
    abbrev=$(git --no-pager show --no-patch --format='%h' "$commit")
    wlt_check "$(git --no-pager show --no-patch --format='%h (%cr) %s' "$commit")"
    [[ $wlt_verbose -gt 1 ]] && git --no-pager show --no-patch "$commit"
    wlt_parse_stdin < <(git show --no-patch --format=%B "$commit" \
        | "$dir/validate_commit_message.py" | sed "s/^\(Error: \)/\1($abbrev) /")
    if [[ -z "$(git show --no-patch --format=%GK "$commit")" ]]; then
        err "$abbrev" "The commit is not signed."
    fi

    read -r commit_type commit_scope < <(git show --no-patch --format=%s "$commit" \
        | cut -d: -f1 | awk -F '[()]' '{print $1,$2}')

    if [[ $commit_type =~ (feat|test) ]]; then
        if ! git diff-tree --no-commit-id --name-only "$commit" | grep -q 'test'; then
            err "$abbrev" "The feature/test commit does not change test files."
            list_git_files "$commit"
        fi
        if [[ -z $commit_scope ]]; then
            err "$abbrev" "Scope is missing. Use format: $commit_type(<scope>): ..."
        fi
        if ! git diff-tree --no-commit-id --name-only "$commit" -r | grep -q "$commit_scope"; then
            err "$abbrev" "Scope is not associated with filenames and directories."
            list_git_files "$commit"
        fi
    fi
    if [[ $commit_type == CI ]]; then
        if ! git diff-tree --no-commit-id --name-only "$commit" -r | grep -Eq '^(\.|tools/ci)'; then
            err "$abbrev" "The CI commit does not change CI files."
        fi
    fi
done

wlt_exit
