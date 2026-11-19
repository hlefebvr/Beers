#!/bin/sh
# Fails when HEAD carries a beers-vX.Y.Z tag whose version is not the one in
# beers/VERSION (the fallback version of builds outside git).  Run by CI; it
# reads the tags of the remote, so a shallow clone without tags works too.
set -eu
root=$(git rev-parse --show-toplevel)
expected=$(head -n 1 "$root/beers/VERSION" | tr -d '[:space:]')
head_sha=$(git rev-parse HEAD)
tags=$(
  { git tag --points-at HEAD 'beers-v*' 2>/dev/null || true
    git ls-remote --tags origin 'refs/tags/beers-v*' 2>/dev/null |
      awk -v h="$head_sha" '$1 == h { sub("^refs/tags/", "", $2);
                                      sub("\\^\\{\\}$", "", $2); print $2 }'
  } | sort -u)
status=0
for tag in $tags; do
  if [ "${tag#beers-v}" != "$expected" ]; then
    echo "error: HEAD is tagged $tag but beers/VERSION says $expected" >&2
    status=1
  else
    echo "HEAD is tagged $tag, matching beers/VERSION"
  fi
done
[ -n "$tags" ] || echo "HEAD carries no beers-v* tag; nothing to check"
exit $status
