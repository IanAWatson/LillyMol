#!/usr/bin/env bash
# Use the checkout helper beside this wrapper, preserving paths with spaces.
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd) || exit 1
exec "${PYTHON:-python3}" "${script_dir}/deprotect.py" "$@"
