# Egg activation models: WebAssembly bindings

WebAssembly build of [egg-activation-models](https://github.com/chethandvg/egg-activation-models) for browsers and Node. Function names match the Rust crate. WebAssembly has its own maths library, so results that use exp, log or sin can differ from the native build in the last bit; CI checks every result against the shared golden vectors within their tolerances.

```bash
npm install @chethandvg/egg-activation-models
```

In Node the package is ready as soon as it is loaded, with `require` or with `import`:

```js
const lib = require("@chethandvg/egg-activation-models");
console.log(lib.version()); // "0.1.1"
```

The `/web` build is for browsers. It is an ES module that fetches its `.wasm` file from beside itself, so wait for its default export once before calling anything. The bare name below needs a bundler or an import map; a page can also import the file by its path, `pkg/web/egg_activation_models_wasm.js`. A bundler that builds for browsers gets this build for the package's bare name too.

```js
import init, * as lib from "@chethandvg/egg-activation-models/web";

await init();
console.log(lib.version()); // "0.1.1"
```

If your bundler does not copy the `.wasm` file for you, import it by its path, `@chethandvg/egg-activation-models/pkg/web/egg_activation_models_wasm_bg.wasm`, and hand its address to the default export: `await init({ module_or_path: url })`.

Both builds come with TypeScript declarations.

A parameter argument `p` is `undefined` or `null` (the human preset), a preset name (`"human"`, `"mouse"`) or a plain object of fields that override the human preset, such as `preset("mouse")` with changes. Traces come back as `Float64Array`; counts and column numbers must be whole numbers. See the [main README](https://github.com/chethandvg/egg-activation-models#use) for every function.

## Building from source

These steps are for a clone of the repository, in `bindings/wasm`; the installed package holds only the two builds.

```bash
npm install
npm run build   # pkg/web for browsers, pkg/node for Node
npm test
```

Building needs Rust with the `wasm32-unknown-unknown` target and the `wasm-bindgen` CLI at the version pinned in `Cargo.toml`.
