#!/usr/bin/env bash
# Exit non-zero and print JSON when a repo invariant is broken.
cd "$(git rev-parse --show-toplevel)" || exit 1
bad=$(find bin -maxdepth 1 -type f ! -perm -u+x -printf '%f\n')
if [ -n "$bad" ]; then
  printf '{"check":"bin_executable","ok":false,"not_executable":["%s"]}\n' "$(echo "$bad" | paste -sd'|' | sed 's/|/","/g')"
  exit 1
fi
printf '{"check":"bin_executable","ok":true}\n'
