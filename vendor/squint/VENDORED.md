# squint, vendored

From https://github.com/veg/squint at commit `c605371f24559606108771f1b9eb9187204f2065` (MIT, Copyright (c) 2026 Sergei L. Kosakovsky Pond; `LICENSE`).
`README.md` is the original's. Copied: `src/` (without `main.rs`), `LICENSE`, `README.md` and the four sequence files its tests read.
Not copied: the web page and built WebAssembly (`docs/`), the benchmarks and paper scripts.

Changes made here, and no others:

1. `Cargo.toml`: no `cdylib`, no `[[bin]]`, no release profile (Cargo ignores a dependency's); features `hdb` and `wasm-api`;
   its description says it is vendored, and `publish = false`.
2. `src/cli.rs` is the original `src/main.rs` as a module (`cli::run(args)`); `src/lib.rs` declares it.
3. `src/storage.rs`: SQLite (the `.hdb` archive) is compiled only with the feature `hdb`; without it the three `.hdb` functions
   return an error that says so.
4. `src/lib.rs`: the tests that write `.hdb` files are compiled only with that feature.
5. `src/lib.rs`: the JavaScript class `WasmSquint` is compiled only with the feature `wasm-api`, so that HelixLoom's web
   build does not export it.
6. `src/multiseq.rs`: the two `let center = ...` of the banded merges multiply in `u64`. Upstream multiplies two column counts
   in `usize`, which is 32 bits in a browser: 30 sequences of 5,000 letters overflowed it, which ends the page. It cannot show
   in `cargo test` on a 64-bit computer; it was checked by running the WebAssembly before and after (16 December 2026).

To take a newer version: copy the files again, make the same six changes, and run `cargo test -p squint` from HelixLoom's
folder. The `.hdb` tests need the feature, which Cargo does not take for a dependency, so run them on the crate by itself
with HelixLoom's lock file beside it
for the run (it is not kept), from HelixLoom's folder:

```bash
cp Cargo.lock vendor/squint/Cargo.lock
```

```bash
CARGO_TARGET_DIR=target/squint cargo test --release --manifest-path vendor/squint/Cargo.toml --features hdb
```

```bash
rm vendor/squint/Cargo.lock
```

With the optimiser off, two of squint's own tests fail on their time limits.
