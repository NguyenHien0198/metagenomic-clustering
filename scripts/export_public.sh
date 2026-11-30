#!/usr/bin/env bash
# Build the public copy of this repository: full git history, but without paper/ (manuscript drafts stay private
# until publication). The copy is written to ../metagenomic-clustering-public and is what gets pushed to GitHub.
# Deterministic: re-running on the same history gives the same commit hashes, so pushes are fast-forwards.
# Needs uv (runs git-filter-repo via uvx).
# Run: bash scripts/export_public.sh            then: cd ../metagenomic-clustering-public && git push origin main --tags
set -euo pipefail
SRC="$(cd "$(dirname "$0")/.." && pwd)"
DST="$SRC/../metagenomic-clustering-public"
REMOTE="$(git -C "$DST" remote get-url origin 2>/dev/null || true)"
rm -rf "$DST"
git clone --quiet --no-local "$SRC" "$DST"
cd "$DST"
# Optional private text replacements and a list of strings that must not remain (both kept in paper/).
REPL="$SRC/paper/public_redactions.txt"; CHECK="$SRC/paper/public_check_patterns.txt"
MSG="$SRC/paper/public_messages.txt"
uvx git-filter-repo --force --quiet --invert-paths --path paper/ --replace-text "$REPL" --replace-message "$MSG"
git branch -M main
[ -n "$REMOTE" ] && git remote add origin "$REMOTE"
echo "public copy: $DST ($(git rev-list --count HEAD) commits, $(git ls-files | wc -l) files)"
git ls-files | grep -c '^paper/' && { echo "ERROR: paper/ still present"; exit 1; } || echo "check: no paper/ files"
if [ -f "$CHECK" ]; then
  n=$(git log --all -p | grep -c -i -F -f "$CHECK" || true)   # no grep -q: early exit + pipefail hides hits
  [ "$n" -eq 0 ] || { echo "ERROR: $n listed strings remain in history"; exit 1; }
  echo "check: no listed strings in history"
fi
