#!/bin/sh
# Fails when HEAD carries a beers-vX.Y.Z or beers-vX.Y.Z-rcN tag whose X.Y.Z
# is not the one in beers/VERSION (the fallback version of builds outside
# git), or a beers-v* tag of neither form.  N is a positive integer without
# leading zeros.  Run by CI; it reads the tags of the remote, so a shallow
# clone without tags works too.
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
  # X.Y.Z of beers-vX.Y.Z or beers-vX.Y.Z-rcN; empty for any other form.
  version=$(printf '%s\n' "$tag" |
    sed -n -E 's/^beers-v([0-9]+\.[0-9]+\.[0-9]+)(-rc[1-9][0-9]*)?$/\1/p')
  if [ -z "$version" ]; then
    echo "error: HEAD is tagged $tag, which is neither beers-vX.Y.Z nor beers-vX.Y.Z-rcN" >&2
    status=1
  elif [ "$version" != "$expected" ]; then
    echo "error: HEAD is tagged $tag but beers/VERSION says $expected" >&2
    status=1
  else
    echo "HEAD is tagged $tag, matching beers/VERSION"
  fi
done
[ -n "$tags" ] || echo "HEAD carries no beers-v* tag; nothing to check"
exit $status
