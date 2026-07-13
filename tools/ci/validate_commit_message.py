#!/usr/bin/env python3
"""Validates a commit message.

Some ideas are borrowed from the Angular.JS project:
https://github.com/angular/angular/blob/master/tools/validate-commit-message/validate-commit-message.js

Usage: git show -s --format=%B | ./validate_commit_message.py
"""

from __future__ import print_function

import os
import sys
import re
import argparse
import yaml


def error(msg):
    """Prints an error message."""
    print('Error:', msg)


def check_header(line, convention):
    """Checks a commit header."""
    if len(line) > convention['max_length_header']:
        error('The maximum length of header ({}) is exceeded.'.format(
            convention['max_length_header']))

    pattern = r'^(\w+)(?:\((\w+)\))?\: (.+)$'
    match = re.match(pattern, line)
    if not match:
        error('The commit title does not match the format `<type>[(<scope>)]: <description>`.')
    else:
        commit_type, scope, description = match.groups()
        if commit_type not in convention['types']:
            error('Type `{}` is not allowed.\nList of available types: {}.'.format(
                commit_type, ', '.join(convention['types'])))
        if 'scopes' in convention:
            if scope not in convention['scopes']:
                error('Scope `{}` is not allowed.\nList of available scopes: {}.'.format(
                    scope, ', '.join(convention['scopes'])))
        if description.endswith('.'):
            error('The short description ends with a period.')


def check_body(lines, convention):
    """Checks a commit body."""
    for line in lines:
        if len(line) > convention['max_length']:
            error('The maximum length of line ({}) is exceeded.'.format(convention['max_length']))


def main():
    """Parses a commit message."""
    default_convention = os.path.join(__location__, 'commit_convention.yml')
    parser = argparse.ArgumentParser(description='Validate commit messages')
    parser.add_argument('-c',
                        '--convention',
                        default=default_convention,
                        help='Commit specification in the YAML format')
    args = parser.parse_args()

    # Initialization
    lines = sys.stdin.read().splitlines()
    with open(args.convention, encoding="utf-8") as stream:
        convention = yaml.safe_load(stream)

    # Check whether the commit message satisfies the convention
    check_header(lines[0], convention)
    if lines[1]:
        error('The second line is not empty.')
    if len(lines) > 1:
        check_body(lines[2:], convention)


__location__ = os.path.realpath(os.path.join(os.getcwd(), os.path.dirname(__file__)))

if __name__ == "__main__":
    main()
