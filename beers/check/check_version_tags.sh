#!/bin/sh
# Checks the version tooling against release tags in throwaway git
# repositories: the version beers/cmake/beers-version.cmake writes and the
# verdict of beers/tools/check-version-tag.sh, for final tags, -rc tags and
# malformed tags.
#
#   check_version_tags.sh <cmake> <beers-version.cmake> <check-version-tag.sh>
#
# Everything happens in a fresh temporary directory with its own HOME and no
# system git configuration; the repositories have no remote, so neither the
# real repository's tags nor the network are involved.
set -eu
[ $# -eq 3 ] || { echo "usage: $0 <cmake> <beers-version.cmake> <check-version-tag.sh>" >&2; exit 2; }
cmake=$1
# Absolute paths: the check script runs from inside the throwaway repository.
abs() { (cd "$(dirname "$1")" && printf '%s/%s\n' "$(pwd)" "$(basename "$1")"); }
version_script=$(abs "$2")
check_script=$(abs "$3")

tmp=$(mktemp -d "${TMPDIR:-/tmp}/beers-version-tags.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE GIT_OBJECT_DIRECTORY GIT_CEILING_DIRECTORIES
export HOME="$tmp/home" GIT_CONFIG_NOSYSTEM=1
export GIT_AUTHOR_NAME=test GIT_AUTHOR_EMAIL=test@example.invalid
export GIT_COMMITTER_NAME=test GIT_COMMITTER_EMAIL=test@example.invalid
mkdir -p "$HOME"

repo="$tmp/repo"
mkdir -p "$repo/beers"
git -C "$repo" init -q
git -C "$repo" config tag.gpgSign false
git -C "$repo" config commit.gpgSign false

failures=0
fail() { echo "FAIL: $*" >&2; failures=$((failures + 1)); }

commit() {  # commit <VERSION content> <message>
  printf '%s\n' "$1" >"$repo/beers/VERSION"
  echo "$2" >>"$repo/README"
  git -C "$repo" add beers/VERSION README
  git -C "$repo" commit -q -m "$2"
}
sha() { git -C "$repo" rev-parse --short=10 HEAD; }

expect_version() {  # expect_version <expected> <case>
  rm -f "$tmp/version.h"
  if ! "$cmake" -DSOURCE_DIR="$repo" -DOUTPUT="$tmp/version.h" \
       -P "$version_script" >"$tmp/cmake.log" 2>&1; then
    fail "$2: beers-version.cmake failed: $(cat "$tmp/cmake.log")"
    return
  fi
  got=$(sed -n 's/^#define BEERS_VERSION "\(.*\)"$/\1/p' "$tmp/version.h")
  if [ "$got" = "$1" ]; then
    echo "ok   version  $2: $got"
  else
    fail "$2: version '$got', expected '$1'"
  fi
}

expect_check() {  # expect_check pass|fail <case>
  if (cd "$repo" && sh "$check_script") >"$tmp/check.log" 2>&1; then
    verdict=pass
  else
    verdict=fail
  fi
  if [ "$verdict" = "$1" ]; then
    echo "ok   check    $2: $verdict ($(tr '\n' ' ' <"$tmp/check.log"))"
  else
    fail "$2: check-version-tag.sh says $verdict, expected $1: $(cat "$tmp/check.log")"
  fi
}

# No tag reachable.
commit 0.1.0 c1
expect_version "0.1.0-dev+g$(sha)" "no tag"
expect_check pass "no tag"

# A final tag.
git -C "$repo" tag beers-v0.1.0
expect_version 0.1.0 "beers-v0.1.0 on HEAD"
expect_check pass "beers-v0.1.0 on HEAD"

# Release candidates of 0.2.0 on one commit: the highest N, compared as a
# number (rc10 over rc2).
commit 0.2.0 c2
c2=$(git -C "$repo" rev-parse HEAD)
expect_version "0.1.0-1-g$(sha)" "one commit after beers-v0.1.0"
git -C "$repo" tag beers-v0.2.0-rc1
expect_version 0.2.0-rc1 "beers-v0.2.0-rc1 on HEAD"
expect_check pass "beers-v0.2.0-rc1 on HEAD"
git -C "$repo" tag beers-v0.2.0-rc2
expect_version 0.2.0-rc2 "rc1 and rc2 on HEAD"
git -C "$repo" tag beers-v0.2.0-rc10
expect_version 0.2.0-rc10 "rc1, rc2 and rc10 on HEAD"
expect_check pass "rc1, rc2 and rc10 on HEAD"

# Tracked changes mark the build dirty.
echo dirty >>"$repo/README"
expect_version 0.2.0-rc10-dirty "rc10 on HEAD, dirty"
git -C "$repo" checkout -q -- README

# A commit after the -rc tags.
commit 0.2.0 c3
c3sha=$(sha)
expect_version "0.2.0-rc10-1-g$c3sha" "one commit after beers-v0.2.0-rc10"
expect_check pass "one commit after the -rc tags"

# The final tag (annotated) on the -rc commit wins, there and after it.
git -C "$repo" tag -a -m "Beers 0.2.0" beers-v0.2.0 "$c2"
expect_version "0.2.0-1-g$c3sha" "one commit after beers-v0.2.0 and its -rc tags"
git -C "$repo" checkout -q "$c2"
expect_version 0.2.0 "beers-v0.2.0 and its -rc tags on HEAD"
expect_check pass "beers-v0.2.0 and its -rc tags on HEAD"
git -C "$repo" checkout -q -

# An -rc tag whose X.Y.Z disagrees with beers/VERSION.
commit 0.2.0 c4
git -C "$repo" tag beers-v0.3.0-rc1
expect_version 0.3.0-rc1 "beers-v0.3.0-rc1 on HEAD"
expect_check fail "beers-v0.3.0-rc1 on HEAD, beers/VERSION 0.2.0"
git -C "$repo" tag -d beers-v0.3.0-rc1 >/dev/null

# Malformed suffixes: not a version, and an error for the check.
commit 0.2.0 c5
for bad in rc rcx beta1 rc0 rc01; do
  git -C "$repo" tag "beers-v0.2.0-$bad"
  expect_version "0.2.0-dev+g$(sha)" "only beers-v0.2.0-$bad on HEAD"
  expect_check fail "beers-v0.2.0-$bad on HEAD"
  git -C "$repo" tag -d "beers-v0.2.0-$bad" >/dev/null
done

# A malformed tag beside a valid one: the valid one names the commit, the
# check still refuses the malformed one.
git -C "$repo" tag beers-v0.2.0-beta1
git -C "$repo" tag beers-v0.2.0-rc3
expect_version 0.2.0-rc3 "beers-v0.2.0-rc3 and beers-v0.2.0-beta1 on HEAD"
expect_check fail "beers-v0.2.0-rc3 and beers-v0.2.0-beta1 on HEAD"

if [ "$failures" -ne 0 ]; then
  echo "$failures case(s) failed" >&2
  exit 1
fi
echo "all version tag cases passed"
