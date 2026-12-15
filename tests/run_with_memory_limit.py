#!/usr/bin/env python3
"""Exec a command after applying a Unix address-space limit."""

import argparse
import os
import resource
import sys


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--memory-mib", type=int, required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command
    if command and command[0] == "--":
        command = command[1:]
    if args.memory_mib <= 0 or not command:
        parser.error("a positive memory limit and a command are required")
    limit = args.memory_mib * 1024 * 1024
    _, inherited_hard = resource.getrlimit(resource.RLIMIT_AS)
    if inherited_hard != resource.RLIM_INFINITY:
        limit = min(limit, inherited_hard)
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    os.execvpe(command[0], command, os.environ.copy())


if __name__ == "__main__":
    main()
