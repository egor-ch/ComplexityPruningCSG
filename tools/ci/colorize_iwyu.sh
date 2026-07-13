#!/usr/bin/env bash
#
# Colorize output of include-what-you-use.
#
# Usage: iwyu_tool.py 2>&1 | ./colorize_iwyu.sh
#

# shellcheck source=tools/ci/colors.sh
source "$(dirname "$0")/colors.sh"

awk '
/^---$/ { printf "'"$NC"'" }
{ print }
/should add these lines/ { printf "'"$GREEN"'" }
/should remove these lines/ { printf "'"$RED"'" }
/^$/ { printf "'"$NC"'" }
/The full include-list for/ { printf "'"$CYAN"'" }
'
