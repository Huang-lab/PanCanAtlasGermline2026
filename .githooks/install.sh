#!/usr/bin/env bash
# Enable the tracked hooks of this repository (.githooks/) in this clone: git config core.hooksPath .githooks
# Run it once per clone. Git does not copy hooks with a clone, so without this the guard against case identifiers does not run on commit.
set -eu
root="$(git rev-parse --show-toplevel)"
cd "$root"
current="$(git config --local --get core.hooksPath || true)"
if [ -n "$current" ] && [ "$current" != ".githooks" ]; then
  echo "core.hooksPath is already set to '$current'; not changing it. Point it at .githooks yourself, or unset it first." >&2
  exit 1
fi
chmod +x .githooks/pre-commit
git config core.hooksPath .githooks
echo "core.hooksPath is now .githooks: every commit runs scripts/check_no_case_identifiers.py on the staged files."
if [ -x .git/hooks/pre-commit ]; then
  echo "note: .git/hooks/pre-commit is not used any more; it ran the same check."
fi
