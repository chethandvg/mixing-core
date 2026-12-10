# Mixing core: WebAssembly bindings

WebAssembly build of [mixing-core](https://github.com/chethandvg/mixing-core) for browsers and Node. Function names match the Rust crate. WebAssembly has its own maths library, so results that use exp, log or sin can differ from the native build in the last bit; CI checks every result against the shared golden vectors within their tolerances.

```bash
npm install @chethandvg/mixing-core
```

In Node the package is ready as soon as it is loaded, with `require` or with `import`:

```js
const lib = require("@chethandvg/mixing-core");
console.log(lib.version()); // "0.1.0"
```

The `/web` build is for browsers. It is an ES module that fetches its `.wasm` file from beside itself, so wait for its default export once before calling anything. The bare name below needs a bundler or an import map; a page can also import the file by its path, `pkg/web/mixing_core_wasm.js`. A bundler that builds for browsers gets this build for the package's bare name too.

```js
import init, * as lib from "@chethandvg/mixing-core/web";

await init();
console.log(lib.version()); // "0.1.0"
```

If your bundler does not copy the `.wasm` file for you, import it by its path, `@chethandvg/mixing-core/pkg/web/mixing_core_wasm_bg.wasm`, and hand its address to the default export: `await init({ module_or_path: url })`.

Both builds come with TypeScript declarations.

## Building from source

These steps are for a clone of the repository, in `bindings/wasm`; the installed package holds only the two builds.

```bash
npm install
npm run build   # pkg/web for browsers, pkg/node for Node
npm test
```

Building needs Rust with the `wasm32-unknown-unknown` target and the `wasm-bindgen` CLI at the version pinned in `Cargo.toml`.
