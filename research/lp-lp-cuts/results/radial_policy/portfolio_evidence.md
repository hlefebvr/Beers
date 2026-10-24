# Policy portfolio screen: negative result

Both complete five-case screens retain the previous individual lower bound;
zero improved trial bounds were accepted. The K2 screen and optional-local
K3 screen both passed exact replay. The latter replay checked10053 exact
branch certificates but zero complete improved trials. Partial Cartesian
coverage never contributes a lower-bound claim. U was search guidance only.

JSON evidence is gzip-compressed without timestamps; portfolio_manifest.json
records raw and compressed hashes. To replay, decompress a .json.gz to a
temporary .json and pass it to scripts/replay_radial_policy_portfolio.py
with the same instances-or-high14 directory. No LPs are used in replay.
These are measured negative research prototypes, not native runtime gains.
