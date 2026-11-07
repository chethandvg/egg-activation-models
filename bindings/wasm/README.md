# Egg activation models: WebAssembly bindings

WebAssembly build of [egg-activation-models](https://github.com/chethandvg/egg-activation-models) for browsers and Node. Function names match the Rust crate. WebAssembly has its own maths library, so results that use exp, log or sin can differ from the native build in the last bit; CI checks every result against the shared golden vectors within their tolerances.

```bash
npm install
npm run build   # pkg/web for browsers, pkg/node for Node
npm test
```

Building needs Rust with the `wasm32-unknown-unknown` target and the `wasm-bindgen` CLI at the version pinned in `Cargo.toml`.

A parameter argument `p` is `undefined` or `null` (the human preset), a preset name (`"human"`, `"mouse"`) or a plain object of fields that override the human preset, such as `preset("mouse")` with changes. Traces come back as `Float64Array`; counts and column numbers must be whole numbers. See the [main README](https://github.com/chethandvg/egg-activation-models#use) for every function.
