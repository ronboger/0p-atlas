# Regional alignment worker

The browser fetches the SIMD WebAssembly module on the first regional alignment.
The worker calculates features with full-chain context, then aligns the selected
query rows to the whole hit. The inspector sends the new residue mapping to
the existing fixed-pair endpoint for the 3D transform. Regional results are
temporary and leave the stored alignment unchanged.

Rebuild from [zerop](https://github.com/ronboger/zerop/tree/df3f4d7f761d06ee7f72639d5add8f77b775f7ea)
at the linked revision with WASI SDK 35. Point ZEROP and WASI_SDK to those directories.

```sh
python3 scripts/region/build.py --cpp "$ZEROP/cpp" --cxx "$WASI_SDK/bin/clang++" --out static/region.wasm
node tests/browser/realign.mjs
```

See LICENSE and THIRD_PARTY_LICENSES.md for upstream notices.
