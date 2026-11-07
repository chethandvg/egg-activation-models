// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Golden-vector tests. The Python and WebAssembly bindings check the same
//! `vectors/*.json` cases, so all three implementations give the same answers.

use egg_activation_models as egg;
use golden_vectors::{Outcome, f64_arg, str_arg};
use serde::Serialize;
use serde_json::Value;

/// A parameter argument (null, a preset name or an object), read as the bindings read it.
fn params(v: &Value) -> egg::Result<egg::EggActivationParams> {
    egg::EggActivationParams::from_json(&v.to_string())
}

fn floats(v: &Value) -> Vec<f64> {
    let numbers = v.as_array().expect("an array of numbers");
    numbers
        .iter()
        .map(|x| x.as_f64().expect("a number"))
        .collect()
}

/// A count or column number, given as a number as in JavaScript.
fn whole<T: TryFrom<u64>>(args: &[Value], i: usize) -> egg::Result<T> {
    egg::whole("argument", f64_arg(args, i))
}

fn json<T: Serialize>(r: egg::Result<T>) -> Outcome {
    r.map(|v| serde_json::to_value(v).expect("results serialise"))
        .into()
}

/// Maps each vector's `fn` name to this crate's implementation.
fn dispatch(name: &str, args: &[Value]) -> Outcome {
    let p = |i: usize| params(&args[i]);
    let xs = |i: usize| floats(&args[i]);
    match name {
        "preset" => json(egg::EggActivationParams::preset(str_arg(args, 0))),
        "sperm_params" => json(Ok(egg::SpermParams::default())),
        "spike_times" => json(p(0).and_then(|p| egg::spike_times(&p))),
        "calcium_trace" => json(p(0).and_then(|p| egg::calcium_trace(&p, f64_arg(args, 1)))),
        "zinc_sparks" => json(p(0).and_then(|p| egg::zinc_sparks(&p, &xs(1)))),
        "camkii_decoder" => json(p(2).and_then(|p| egg::camkii_decoder(&xs(0), &xs(1), &p))),
        "activation_events" => json(p(2).and_then(|p| egg::activation_events(&xs(0), &xs(1), &p))),
        "decoding_vs_interval" => {
            json(p(1).and_then(|p| egg::decoding_vs_interval(&xs(0), &p, whole(args, 2)?)))
        }
        "load_trace_csv" => json((|| {
            let (time_col, value_col) = (whole(args, 1)?, whole(args, 2)?);
            egg::load_trace_csv(str_arg(args, 0), time_col, value_col, f64_arg(args, 3))
        })()),
        _ => Outcome::unknown(name, args),
    }
}

#[test]
fn golden_vectors() {
    golden_vectors::check_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/vectors"), dispatch);
}
