# Third-Party Notices for DingoLift 0.1.0rc1

DingoLift is a GPL-3.0 derivative of upstream `agshumate/Liftoff` v1.6.3 (commit `35a4e5536414c4ac3b49873f427388d54bc24fd7`), originally authored by Alaina Shumate and Steven L. Salzberg at Johns Hopkins University and licensed under the GNU General Public License v3.0 (`LICENSE`). All derivative Python and Rust source code in DingoLift remains licensed under `GPL-3.0-only`.

## Bundled Rust crates (`dingolift._rust_core`, `crates/dingolift-core`)

The compiled `abi3-py311` Rust extension statically links 29 external Cargo crates (exact versions pinned in `Cargo.lock`). Every crate carries a permissive license compatible with GPL-3.0-only, and zero `libhts` or other external C/C++ shared libraries are linked.

| Crate | Version | SPDX License |
| :--- | :--- | :--- |
| `adler2` | `2.0.1` | `0BSD OR MIT OR Apache-2.0` |
| `cfg-if` | `1.0.5` | `MIT OR Apache-2.0` |
| `crc32fast` | `1.5.6` | `MIT OR Apache-2.0` |
| `crossbeam-deque` | `0.8.8` | `MIT OR Apache-2.0` |
| `crossbeam-epoch` | `0.9.21` | `MIT OR Apache-2.0` |
| `crossbeam-utils` | `0.8.23` | `MIT OR Apache-2.0` |
| `either` | `1.19.0` | `MIT OR Apache-2.0` |
| `flate2` | `1.1.11` | `MIT OR Apache-2.0` |
| `heck` | `0.5.0` | `MIT OR Apache-2.0` |
| `libc` | `0.2.191` | `MIT OR Apache-2.0` |
| `memchr` | `2.8.3` | `Unlicense OR MIT` |
| `memmap2` | `0.9.12` | `MIT OR Apache-2.0` |
| `miniz_oxide` | `0.9.1` | `MIT OR Zlib OR Apache-2.0` |
| `once_cell` | `1.21.4` | `MIT OR Apache-2.0` |
| `portable-atomic` | `1.15.0` | `Apache-2.0 OR MIT` |
| `proc-macro2` | `1.0.107` | `MIT OR Apache-2.0` |
| `pyo3` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-build-config` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-ffi` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-macros` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-macros-backend` | `0.30.1` | `MIT OR Apache-2.0` |
| `quote` | `1.0.47` | `MIT OR Apache-2.0` |
| `rayon` | `1.12.0` | `MIT OR Apache-2.0` |
| `rayon-core` | `1.13.0` | `MIT OR Apache-2.0` |
| `rustc-hash` | `2.1.3` | `Apache-2.0 OR MIT` |
| `simd-adler32` | `0.3.10` | `MIT` |
| `syn` | `3.0.10` | `MIT OR Apache-2.0` |
| `target-lexicon` | `0.13.6` | `Apache-2.0 WITH LLVM-exception` |
| `unicode-ident` | `1.0.27` | `(MIT OR Apache-2.0) AND Unicode-3.0` |

## External runtime tools

DingoLift invokes `minimap2` (MIT license, Heng Li) or `whippetmap` as an external subprocess when `--reuse-alignment` is not supplied. Neither tool is statically or dynamically linked into DingoLift wheels.
