# External Dependencies

This directory contains the code of third-party dependencies, by the component that uses it.

- `app`: command-line executable
- `libhighs`: main library
- tests: `catch`, the unit-test framework of `check/` and `beers/check/`

## `app`

| name | enabled_if | provider | version | license | info |
| --- | --- | --- | --- | --- | --- |
| cli11 |  | CLI11 | 2.5.0 | BSD-3-Clause | Command-line parser |

## `libhighs`

| name | enabled_if | provider | version | license | info |
| --- | --- | --- | --- | --- | --- |
| pdqsort |  | pdqsort | git:b1ef26a | Zlib | Pattern-defeating quicksort |
| zstr | `ZLIB_FOUND` | zstr | 1.0.6 | MIT | Streaming support used with compressed model IO |
| zlib | `ZLIB_FOUND` | ZLIB | `ZLIB_VERSION` | Zlib | Compressed input support |

A new dependency gets a row in the table of its component, its notice in
`THIRD_PARTY_NOTICES.md`, and its build wiring in `app/CMakeLists.txt` or
`highs/CMakeLists.txt` and `CMakeLists.txt`.
