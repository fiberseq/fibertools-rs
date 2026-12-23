# Generated m6A model code

These files are made from the `.onnx` files in the folder above. They are committed so that builds do not need to compile `burn-import`.

To update them after changing a model, add `burn-import` (same version as `burn`, with the `onnx` feature) as a build dependency of a scratch crate, and use this `build.rs`:

```rust
use burn_import::onnx::{ModelGen, RecordType};

fn main() {
    for model in ["two_zero", "two_two", "three_two", "revio"] {
        ModelGen::new()
            .input(&format!("{model}.onnx"))
            .out_dir("m6a_burn/")
            .record_type(RecordType::Bincode)
            .embed_states(true)
            .run_from_script();
    }
}
```

Copy the `.rs` and `.bin` files here from the build's `out/m6a_burn` folder, and change each `include_bytes!` path to just the file name.
