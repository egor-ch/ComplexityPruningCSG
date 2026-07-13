#!/usr/bin/env bash

print_help() {
    cat << EOF
Run linters/formatters for the list of files specified or modified in the current branch.

Usage: ./$(basename "$0") [<options>] [<file> ...]
Options:
  --<language>[-<linter>] Enable specific linters (all by default).
  --all                   Lint all files in the repository, not just modified ones.
  --binary=<cmd>          Force a single linter mode and replace the default command.
  --build=<path>          Directory where 'compile_commands.json' is placed ('build' by default).
  --commands              Print commands instead of running them.
  --help                  Print this help.
  --fix                   Ask linters to change the code in place.
  --no-clangd             Use slow clang-tidy instead of fast clangd-tidy.
  --options=<opts>        Force a single linter mode and replace the default options.
  --target=<git-ref>      Target branch (the parent branch by default).
  --verbose=<level>       Possible levels: 0 (output of linters), 1 (files).

Supported languages: ${all_languages// /, }
EOF
}

# shellcheck source=tools/ci/colors.sh
source "$(dirname "$0")/colors.sh"

declare -a files
declare -a linters
declare -a files_checked
declare -A all_linters
all_linters[cmake]="format lint"
all_linters[cpp]="format tidy iwyu check"
all_linters[md]="format"
all_linters[python]="lint flake8 yapf"
all_linters[shell]="check"
all_linters[yaml]="lint"
declare -r all_languages="${!all_linters[*]}"
set -o pipefail

build="build"
error_code=3
fix_option="-i"

check_linter() {
    local linter=$1
    local language=${linter%%-*}
    local type=${linter#*-}
    if [[ ! " $all_languages " == *" $language "* ]]; then
        local message=(
            "Unsupported language $MAGENTA$language$WHITE."
            "\nAvailable options: $MAGENTA$all_languages"
        )
        wlt_fatal_err "${message[*]}"
    fi
    if [[ ! " ${all_linters[$language]} " == *" $type "* ]]; then
        local message=(
            "Unsupported linter type $MAGENTA$type$WHITE for language $MAGENTA$language$WHITE."
            "\nAvailable options: $MAGENTA${all_linters[$language]}"
        )
        wlt_fatal_err "${message[*]}"
    fi
    linters+=("$linter")
}

for arg; do case $arg in
    -a|--all)           all=1;;
    --binary=*)         binary="${arg#*=}"; single_linter_mode=1;;
    -b=*|--build=*)     build=${arg#*=};;
    -c|--commands)      print_commands_instead=1;;
    -h|--help)          print_help; exit 0;;
    -f|--fix)           fix_inplace=1; no_clangd=1;;
    --no-clangd)        no_clangd=1;;
    --options=*)        options=${arg#*=}; single_linter_mode=1;;
    --target=*)         wlt_target_branch=${arg#*=};;
    --verbose=*)        wlt_verbose=${arg#*=};;
    --*)                check_linter "${arg#--}";;
    -*)                 wlt_fatal_err "Unknown option '$arg'.";;
    *)                  files+=("$arg");;
esac; done

check_single_linter_mode() {
    local linter=$1
    if [[ $single_linter_mode ]]; then
        if [[ "$prev_linter" && "$linter" != "$prev_linter" ]]; then
            wlt_fatal_err "Several linters are used within the single linter mode."
        fi
        prev_linter=$linter
    fi
}

run_command() {
    local cmd=$1
    local program="${cmd%% *}"
    cmd=$(xargs <<< "$cmd")
    if [[ $print_commands_instead ]]; then
        echo "$cmd"
    else
        command -v "$program" > /dev/null || wlt_fatal_err "$BLUE$program$WHITE is not found."
        echo -e "${YELLOW}$cmd${NC}"
        eval "$cmd" || ((++wlt_error))
    fi
}

is_linter_used() {
    local linter=$1
    local language=${linter%-*}
    [[ " ${linters[*]} " == *" $linter "* ]] || [[ " ${linters[*]} " == *" $language "* ]]
}

run_linter() {
    local linter=$1
    local binary=${binary:-$2}
    local file=$3
    local options=${options:-$4}
    local fix_option=${fix_option:-$5}
    local file_slug
    file_slug=$(printf "%s" "$file" | tr -sc "[:alnum:]" _)
    if is_linter_used "$linter"; then
        check_single_linter_mode "$linter"
        if [[ " ${files_checked[*]} " != *" $file_slug "* ]]; then
            [[ $fixer && $fix_inplace ]] && local action='Fixing'
            wlt_check "$file" "$action"
        fi
        files_checked+=("$file_slug")
        if [[ $fixer ]]; then
            if [[ $fix_inplace ]]; then
                options+=" $fix_option"
            else
                options+=" | colordiff $file /dev/stdin"
            fi
        fi
        run_command "$binary $file $options"
    fi
    unset fixer
}

run_linter_for_all() {
    local linter=$1
    local language=${linter%-*}
    local binary=${binary:-$2}
    local options=${options:-$3}
    if is_linter_used "$linter"; then
        check_single_linter_mode "$linter"
        run_command "$binary $options"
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
[[ ${#linters} -gt 0 ]] || linters=(cmake cpp md python shell yaml)

[[ ${#files} -gt 0 ]] || wlt_fatal_err "No changes to the $YELLOW$wlt_target_branch$WHITE branch"

#
# 1. Run linters for individual files
#
for file in "${files[@]}"; do
    case "$file" in
        *CMakeLists.txt|*.cmake)
            run_linter cmake-lint "cmake-lint" "$file" "--suppress-decorations"
            fixer=1; run_linter cmake-format "cmake-format" "$file"
            ;;
        *.cpp|*.hpp)
            fixer=1; run_linter cpp-format clang-format "$file"

            is_linter_used cpp-tidy || is_linter_used cpp-iwyu || continue
            compile_commands="$build/compile_commands.json"
            if [[ ! -f "$compile_commands" ]]; then
                wlt_fatal_err "File $BLUE$compile_commands$WHITE is missing!"
            fi

            tidy_options=("-p $build")
            if is_linter_used cpp-tidy; then
                for executable in "clangd-tidy" "clang-tidy"; do
                    [[ "$executable" == "clangd-tidy" && $no_clangd ]] && continue
                    if command -v "$executable" > /dev/null; then
                        break
                    else
                        wlt_warning "$BLUE$executable$WHITE is not found."
                    fi
                done
            fi
            if [[ "$executable" == "clang-tidy" ]]; then
                tidy_options+=("--quiet" "--use-color")
                [[ $fix_inplace ]] && tidy_options+=("--fix")
            else
                tidy_options+=("--color=always")
            fi
            run_linter cpp-tidy "$executable" "$file" "${tidy_options[*]}"

            cxx="$(awk '/command/{print $2; exit}' "$compile_commands" | sed 's/"//')"

            iwyu_mapping_file="$(readlink -f "$(dirname "$0")/iwyu_mapping.imp")"
            iwyu_options=(
                "-Xiwyu --cxx17ns"
                "-Xiwyu --error=$error_code"
                "-Xiwyu --mapping_file=$iwyu_mapping_file"
                # We allow a long line to avoid truncating the list of symbols in IWYU comments
                "-Xiwyu --max_line_length=200" # instead of "$column_width"
            )
            if [[ "$cxx" == *clang* ]]; then
                iwyu_mapping_file="$(dirname "$cxx")/../include/c++/v1/libcxx.imp"
                iwyu_options+=("-Xiwyu --mapping_file=$iwyu_mapping_file")
            fi
            # For libc++, we have to provide the path to the standard library manually
            # if [[ -f "$compile_commands" ]]; then
            #     std_include="$($(grep command "$compile_commands" \
            #         | head -1 | awk '{sub(/-o .*/,x)} {$1="";$2=substr($2,2)} 1') -E -Wp,-v \
            #         -xc++ /dev/null 2>&1 | grep '^ /.*/c++' | head -1)"
            #     iwyu_options+=("-isystem $std_include")
            # fi
            if [[ "$file" == *.cpp ]]; then
                iwyu_options=("-p $build --" "${iwyu_options[@]}")
                executable="iwyu_tool.py"
            else
                # Header files cannot be treated separately by `iwyu_tool.py`.
                # Therefore, we have to extract the compiler options manually.
                if [[ "$file" != src/* ]]; then
                    # NB: headers are different for different cmake targets.
                    twodirs=$(awk -F/ '{ print $1"\/"$2 }' <<< "$file")
                fi
                compiler_options="$(awk '/directory.*'"$twodirs"'/{ f=1 } /command/ && f \
                    {sub(/-o .*/,x); $1=$2=""; print; exit }' "$compile_commands")"
                iwyu_options+=("$compiler_options 2>&1")
                executable="include-what-you-use -x c++"
            fi
            if [[ $fix_inplace ]]; then
                iwyu_options+=("| fix_includes.py --comments")
            else
                iwyu_options+=("| $(dirname "$0")/colorize_iwyu.sh")
            fi
            run_linter cpp-iwyu "$executable" "$file" "${iwyu_options[*]}"
            ;;
        *.py)
            run_linter python-lint "pylint" "$file" "--output-format=colorized"
            run_linter python-flake8 "flake8" "$file"
            fixer=1; run_linter python-yapf "yapf" "$file"
            ;;
        *.sh)
            run_linter shell-check "shellcheck" "$file" "-x --color"
            ;;
        *.yml)
            run_linter yaml-lint "yamllint" "$file" "-f colored --strict"
            ;;
        *.md)
            fixer=1; run_linter md-format "$(dirname "$0")/md_format.sh" "$file"
            ;;
    esac
done

#
# 2. Run linters for all files
#
cpp_check_options=(
    "--project=$build/compile_commands.json"
    "--enable=warning,style,performance,portability"
    "--check-level=exhaustive"
    "--inline-suppr"
    "--inconclusive"
    "--error-exitcode=$error_code"
    "--quiet"
    "--suppress=syntaxError"
    "--suppress-xml=$(dirname "$0")/cppcheck-suppressions.xml"
    "--library=$(dirname "$0")/cppcheck-library.xml"
)
run_linter_for_all cpp-check "cppcheck" "${cpp_check_options[*]}"

[[ $print_commands_instead ]] || wlt_exit
