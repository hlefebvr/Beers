# External Dependencies

This directory contains the code of third-party dependencies, by the component that uses it.

- `libhighs`: main library
- tests: `catch`, the unit-test framework of `check/` and `beers/check/`

## `libhighs`

| name | enabled_if | provider | version | license | info |
| --- | --- | --- | --- | --- | --- |
| pdqsort |  | pdqsort | git:b1ef26a | Zlib | Pattern-defeating quicksort |
| zstr | `ZLIB_FOUND` | zstr | 1.0.6 | MIT | Streaming support used with compressed model IO |
| zlib | `ZLIB_FOUND` | ZLIB | `ZLIB_VERSION` | Zlib | Compressed input support |

A new dependency gets a row in the table of its component, its notice in
`THIRD_PARTY_NOTICES.md`, and its build wiring in `beers/CMakeLists.txt` and
the top-level `CMakeLists.txt`.
