# Egg activation models: Python bindings

Python bindings for [egg-activation-models](https://github.com/chethandvg/egg-activation-models), built from the Rust core with PyO3 and maturin. Function names and results are identical to the Rust crate; the shared golden vectors check it in CI.

```bash
pip install egg-activation-models
```

Wheels are published for Linux (x86-64 and arm64, glibc 2.17 or later), macOS (Intel and Apple silicon) and Windows (x86-64), for CPython 3.10 or later. On any other platform or interpreter (PyPy, free-threaded CPython) pip builds the source package, which needs a Rust toolchain; those builds are not tested.

```python
import egg_activation_models as egg

t, ca, onsets = egg.calcium_trace("human", 1.0)
activity, progress = egg.camkii_decoder(t, ca, "human")
egg.activation_events(t, progress, "human")[0]  # ('Cortical granule exocytosis / zona block', 443.0)
```

A parameter argument `p` is a preset name (`"human"`, `"mouse"`), a dict of fields that override the human preset (`egg.preset("mouse")` with changes) or `None`. Arrays come back as lists. See the [main README](https://github.com/chethandvg/egg-activation-models#use) for every function.
