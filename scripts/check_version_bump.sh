#!/usr/bin/env bash
# Issue 31: a change that alters a pinned profile hash must raise N in
# SPEC_VERSION (cast:1-dev.N) by exactly 1 against the base branch, and a change
# to N must come with new hashes. Two PRs that both move dev.N to dev.N+1 then
# cannot both merge with green CI: the second one is compared with the new base.
#
# Usage: scripts/check_version_bump.sh <base ref>   (CI: origin/main)
# Compares the working tree with the tip of <base ref>.
set -euo pipefail
base=${1:?usage: scripts/check_version_bump.sh <base ref>}
pinned=(tests/determinism.rs tests/feedback_m1.rs benches/profile.rs)
pattern='^pub const SPEC_VERSION: &str = "(.*)";$'

base_v=$(git show "$base:src/lib.rs" | sed -nE "s/$pattern/\1/p")
head_v=$(sed -nE "s/$pattern/\1/p" src/lib.rs)
[ -n "$base_v" ] && [ -n "$head_v" ] || { echo "SPEC_VERSION not found in src/lib.rs" >&2; exit 1; }

# Lines with a 64-hex value (a SHA-256) added or removed in the pinned files.
changed=$(git diff "$base" -- "${pinned[@]}" | grep -E '^[+-][^+-].*[0-9a-f]{64}' || true)

dev_n() { [[ $1 =~ ^cast:1-dev\.([0-9]+)$ ]] && echo "${BASH_REMATCH[1]}"; }

if [ "$base_v" = "$head_v" ]; then
    if [ -n "$changed" ]; then
        echo "Pinned profile hashes changed, but SPEC_VERSION is still $head_v." >&2
        echo "A change that alters profiles must raise N (docs/SPEC.md section 1):" >&2
        echo "$changed" | head -n 6 >&2
        exit 1
    fi
    echo "SPEC_VERSION $head_v unchanged; no pinned hash changed."
    exit 0
fi

head_n=$(dev_n "$head_v") || {
    echo "SPEC_VERSION $head_v is not of the form cast:1-dev.N. A release version" >&2
    echo "needs a manual check: update this script with the release." >&2
    exit 1
}
if [ "$base_v" = "cast:1" ] && [ "$head_n" = 1 ]; then
    base_n=0 # the move from cast:1 to cast:1-dev.1 (issue 31)
else
    base_n=$(dev_n "$base_v") || { echo "base SPEC_VERSION $base_v is not cast:1-dev.N" >&2; exit 1; }
fi
if [ "$head_n" -ne $((base_n + 1)) ]; then
    echo "SPEC_VERSION moves from $base_v to $head_v; N must go up by exactly 1." >&2
    exit 1
fi
if [ -z "$changed" ]; then
    echo "SPEC_VERSION moves to $head_v, but no pinned hash changed; record the new hashes." >&2
    exit 1
fi
echo "SPEC_VERSION $base_v -> $head_v with new pinned hashes."
