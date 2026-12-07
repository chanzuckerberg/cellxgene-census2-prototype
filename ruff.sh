#!/bin/sh
# Run ruff in the version range that `required-version` in ruff.toml names.
# Usage: ./ruff.sh check --fix .
# See AGENTS.md, "Python style".
root=$(dirname "$0")
range=$(sed -n 's/^required-version = "\(.*\)"$/\1/p' "$root/ruff.toml")
if [ -z "$range" ]; then
    echo "ruff.sh: found no required-version in $root/ruff.toml" >&2
    exit 1
fi
exec pipx run "ruff$range" "$@"
