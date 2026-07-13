#!/usr/bin/env bash

print_help() {
    cat << EOF
Perform static checks for given files or modified in the current branch.

Usage: ./$(basename "$0") [<options>] [<file> ...]
General options:
  --all                   Check all files in the repository, not just modified ones.
  --help                  Print this help.
  --target=<git-ref>      Specify the target branch (the parent branch by default).
  --verbose=<level>       Possible levels: 0 (errors), 1 (files), 2 (info).
  --fix                   Fix found issues if possible.

Check options:
  --ascii                 File contains only ASCII symbols.
  --name                  File name satisfies the convention.
  --line-breaks           All line breaks are UNIX.
  --usage                 File is used in the project.
  --include-guards        Include guards satisfies the convention in header files.
  --newline               File ends with a newline character.

Environment variables:
  TARGET_BRANCH           Alias for --target option.
EOF
}

# shellcheck source=tools/ci/colors.sh
source "$(dirname "$0")/colors.sh"

declare -a files
declare -a checkers

for arg; do case $arg in
    -a|--all)           all=1;;
    -h|--help)          print_help; exit 0;;
    --target=*)         wlt_target_branch=${arg#*=};;
    --verbose=*)        wlt_verbose=${arg#*=};;
    -f|--fix)           fix=1;;
    --*)                checkers+=("${arg#--}");;
    -*)                 wlt_fatal_err "Unknown option '$arg'.";;
    *)                  files+=("$arg");;
esac; done

err() {
    local file=$1
    local msg=$2
    wlt_print_err "($file) $msg"
}

should_run() {
    local checker=$1
    if [[ ${#checkers} -eq 0 ]] || [[ " ${checkers[*]} " == *" $checker "* ]]; then
        [[ $wlt_verbose -gt 1 ]] && echo " -- Perform $checker check."
        return 0
    else
        return 1
    fi
}

check_filename() {
    should_run "name" || return
    local file=$1
    local name
    local ext=${file##*.}
    name=$(basename "$file")
    file=$(realpath --relative-to="$PWD" "$file")
    case "$file" in
        *README.md|LICENSE|*CMakeLists.txt|style*|.*)
            ;;
        test/unit/*/*.[ch]pp)
            if ! [[ "$name" =~ ^([a-z0-9]+[_-]?)+_test\.[a-z]+$ ]]; then
                err "$file" "'snake_case_test.$ext' is expected."
            fi
            ;;
        *_test.[ch]pp)
            err "$file" "Wrong directory for a unit test file."
            ;;
        test/bench/*/*.[ch]pp)
            if ! [[ "$name" =~ ^([a-z0-9]+[_-]?)+_bench\.[a-z]+$ ]]; then
                err "$file" "'snake_case_bench.$ext' is expected."
            fi
            ;;
        *_bench.[ch]pp)
            err "$file" "Wrong directory for a benchmark file."
            ;;
        *.h) # Special files used as #define MACROS "_file.h"
            if ! [[ "$name" =~ ^_([a-z0-9]+[_-]?)+\.[a-z]+$ ]]; then
                err "$file" "'_snake_case.$ext' is expected."
            fi
            ;;
        *.[ch]pp|*.sh|*.py|*.yml|*.json|*.xml|*.imp)
            if ! [[ "$name" =~ ^([a-z0-9]+[_-]?)+\.[a-z]+$ ]]; then
                err "$file" "'snake_case.$ext' is expected."
            fi
            ;;
        cmake/*.cmake)
            if ! [[ "$name" =~ ^([A-Z][a-z]+)+\.[a-z]+$ ]]; then
                err "$file" "'CamelCase.$ext' is expected."
            fi
            ;;
        *.cmake)
            err "$file" "Wrong directory for a cmake module."
            ;;
        tools/ci/Dockerfile.*)
            if ! [[ "$ext" =~ ^([a-z0-9]+-?)+$ ]]; then
                err "$file" "'$name.snake_case' is expected."
            fi
            ;;
        *)
            err "$file" "Wrong filename/extension."
            ;;
    esac
}

pre_file_usage() {
    [[ $wlt_verbose -gt 1 ]] && echo "The file is used in"
}

post_file_usage() {
    local file=$1
    local code=$2
    [[ $code -gt 0 ]] && err "$file" "File is not used."
}

check_file_usage() {
    should_run "usage" || return
    local file=$1
    local name module
    name=$(basename "$file")
    case "$name" in
        *.cpp) # filename is included in CMakeLists.txt files
            pre_file_usage "$file"
            git grep -l "$name" | grep 'CMakeLists.txt' | grep ${quiet:+"-q"} ^
            post_file_usage "$file" $?
            ;;
        *.cmake) # filename is included in CMakeLists.txt files
            pre_file_usage "$file"
            module=$(basename "$name" .cmake | sed 's/^Find//')
            if [[ $name == "Find"* ]]; then
                name="find_package($module)"
            elif [[ $name == "Run"* ]]; then
                name="$module"
            else
                name="include($module)"
            fi
            git grep -l "$name" | grep 'CMakeLists.txt' | grep ${quiet:+"-q"} ^
            post_file_usage "$file" $?
            ;;
        _*.h) # filename is included in *.cpp/*.hpp files
            pre_file_usage "$file"
            git grep -l "#define.*$name" | grep '\.[ch]pp$' | grep ${quiet:+"-q"} ^
            post_file_usage "$file" $?
            ;;
        *.hpp) # filename is included in *.cpp/*.hpp files
            pre_file_usage "$file"
            git grep -l "#include.*$name" | grep '\.[ch]pp$' | grep ${quiet:+"-q"} ^
            post_file_usage "$file" $?
            ;;
        *.sh) # filename is used in *.sh files or .gitlab-ci.yml
            pre_file_usage "$file"
            git grep -l "$name" | grep -e '\.sh$' -e '.gitlab-ci.yml' | grep ${quiet:+"-q"} ^
            post_file_usage "$file" $?
            ;;
    esac
}

check_ascii() {
    should_run "ascii" || return
    local file=$1
    if grep -P --color='always' -n "[[:^ascii:]]" "$file" | grep ^; then
        err "$file" "File contains non-ASCII symbols."
    fi
}

check_line_breaks() {
    should_run "line-breaks" || return
    local file=$1
    if dos2unix -ic "$file" | grep -q ^; then
        err "$file" "File contains non-UNIX line breaks."
    fi
    [[ $wlt_verbose -gt 1 ]] && dos2unix -ih "$file"
}

check_include_guards() {
    should_run "include-guards" || return
    local file=$1
    local first_macros_line guard path expected
    [[ "$file" == *.hpp ]] || return
    IFS=" " read -ra first_macros_line < <(grep '^#' "$file" | head -1)
    guard=${first_macros_line[1]}
    file="$(realpath --relative-to="$PWD" "$file")"
    path="${file^^}"
    expected="${PROJECT}_${path//[\/\.]/_}"
    if [[ "$guard" != "$expected" ]]; then
        err "$file" "Include guard has a wrong pattern."
        echo -e "${WHITE}Expected:$GREEN $expected$NC"
        echo -e "${WHITE}Detected:$RED $guard$NC"
        echo -e "${WHITE}Line:$NC ${first_macros_line[*]}"
        if [[ $fix ]]; then
            printf 'Trying to fix...'
            sed -i "s/$guard/$expected/" "$file"
            echo 'done.'
            ((wlt_error--))
        fi
    fi
}

check_newline() {
    should_run "newline" || return
    local file=$1
    if ! tail -c1 "$file" | read -r _; then
        err "$file" "File does not end with a newline."
        if [[ $fix ]]; then
            printf 'Trying to fix...'
            echo >> "$file"
            echo 'done.'
            ((wlt_error--))
        fi
    fi
}

list_files() {
    if [[ $all ]]; then
        wlt_all_git_files "$1"
    else
        wlt_modified_files "$1"
    fi
}

[[ ${#files} -gt 0 ]] || list_files files
[[ $wlt_verbose -gt 1 ]] || quiet=1

force_project_root

for file in "${files[@]}"; do
    wlt_check "$file"
    check_filename "$file"
    check_file_usage "$file"
    check_ascii "$file"
    check_line_breaks "$file"
    check_include_guards "$file"
    check_newline "$file"
done

wlt_exit
