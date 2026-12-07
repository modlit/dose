# dose

Dose-response curve fitting: four- and five-parameter logistic models fitted by least squares, with standard errors, confidence intervals and tests for whether curves differ.

This is the engine behind [dose](https://modlit.io/dose/), which runs in the browser as WebAssembly, with nothing to install. The write-up is at [modlit.io/projects/dose](https://modlit.io/projects/dose/): *Glyphosate took twice the dose of bentazone to stunt white mustard*.

Checked against [drc](https://github.com/DoseResponse/drc).

## How it's checked

Reproduces the R package drc's published ryegrass fit to every printed digit, in about 115 KB. The scripts in `reference/` reproduce the comparison.

## Build

You need Rust (via [rustup](https://rustup.rs)) and the WebAssembly target:

```
rustup target add wasm32-unknown-unknown
cargo test --release
cargo build --release --target wasm32-unknown-unknown
```

The engine is then `target/wasm32-unknown-unknown/release/dose.wasm`, the file the page loads.

## Use it in your own code

Not published yet: the packages below build and pass their tests, but are not on crates.io or npm.

- **Rust:** the crate `modlit-dose` (library name `dose`) gives the model and the fitting as plain Rust: `dose::fit`, `dose::curve`, `dose::Spec`, and the t and F distributions. The WebAssembly interface is compiled only for `wasm32`.
- **JavaScript:** `npm/` is the package `@modlit/dose`, the engine plus a small wrapper with no dependencies, for browsers and Node 18+. See [npm/README.md](npm/README.md). To build and test it: `cd npm && npm run build && npm test`.

## Licence

MIT, see [LICENSE](LICENSE).
