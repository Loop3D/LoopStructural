//! Tests of the native model evaluation on hand-built models.

use loop_model_core::fault::profile::{Profile, Profile1};
use loop_model_core::fault::{
    BlockSettings, Extension, Fault, FaultChain, GridField, Region, Side,
};
use loop_model_core::model::{Bounds, Feature, Group, Model, Unit};
use std::sync::Arc;

const N: usize = 11;

/// A grid on [-5, 5]^3 with node values `f(x, y, z)`.
fn grid(f: impl Fn(f64, f64, f64) -> f64) -> GridField {
    let mut values = Vec::new();
    for k in 0..N {
        for j in 0..N {
            for i in 0..N {
                values.push(f(i as f64 - 5.0, j as f64 - 5.0, k as f64 - 5.0));
            }
        }
    }
    GridField {
        origin: [-5.0; 3],
        nsteps: [N; 3],
        step_vector: [1.0; 3],
        local_origin: None,
        local_rotation: None,
        values,
    }
}

fn fault(x0: f64, displacement: f64, steps: usize) -> Fault {
    Fault {
        frame: [grid(|x, _, _| x - x0), grid(|_, y, _| y), grid(|_, _, z| z)],
        cutters: vec![],
        regions: [vec![], vec![], vec![]],
        profile: Profile {
            scale: 1.0,
            gx: Profile1::Ones,
            gy: Profile1::Ones,
            gz: Profile1::Ones,
        },
        displacement,
        steps,
    }
}

fn chain(faults: Vec<Fault>) -> FaultChain {
    FaultChain {
        faults: faults.into_iter().map(Arc::new).collect(),
        block: BlockSettings {
            side_epsilon: 1e-9,
            extension: Extension::Smooth,
            exact: 0.25,
            limit: 0.5,
            step: 1e-3,
        },
    }
}

fn feature(field: GridField, order: Vec<usize>, regions: Vec<Region>) -> Arc<Feature> {
    Arc::new(Feature {
        name: "f".into(),
        field,
        order,
        regions,
    })
}

fn model(chain: FaultChain, features: Vec<Option<Arc<Feature>>>, groups: Vec<Group>) -> Model {
    Model {
        chain,
        features,
        groups: Arc::new(groups),
        bounds: Bounds {
            origin: [-5.0; 3],
            maximum: [5.0; 3],
        },
    }
}

fn unit(min: f64, max: f64, id: i64) -> Unit {
    Unit { min, max, id }
}

/// Points with all coordinates inside the grid, and a few outside it.
fn points(n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|i| {
            let t = i as f64 / n as f64;
            [
                -5.5 + 11.0 * t,
                -4.0 + 8.0 * ((7 * i) % n) as f64 / n as f64,
                -4.0 + 8.0 * ((13 * i) % n) as f64 / n as f64,
            ]
        })
        .collect()
}

fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[test]
fn no_fault_values_equal_field_values() {
    let field = grid(|x, y, z| x + 2.0 * y - z);
    let m = model(
        chain(vec![]),
        vec![Some(feature(field.clone(), vec![], vec![]))],
        vec![],
    );
    let pts = points(100);
    let v = m.feature_values(0, &pts, 1).unwrap();
    let e: Vec<f64> = pts.iter().map(|&p| field.value(p)).collect();
    assert!(same(&v, &e));
}

#[test]
fn faulted_values_equal_restored_field_values() {
    let field = grid(|x, y, z| x + 2.0 * y - z);
    let c = chain(vec![fault(0.0, 0.7, 4)]);
    let m = model(
        c.clone(),
        vec![Some(feature(field.clone(), vec![0], vec![]))],
        vec![],
    );
    let pts = points(100);
    let v = m.feature_values(0, &pts, 1).unwrap();
    let sides = [Side::Free];
    let restored = [false];
    let e: Vec<f64> = pts
        .iter()
        .map(|&p| field.value(c.restore(&[0], p, false, &sides, &restored)))
        .collect();
    assert!(same(&v, &e));
    assert!(e.iter().any(|x| x.is_finite()));
}

#[test]
fn unconformity_region_masks_values() {
    let region = Region::Unconformity {
        field: grid(|x, _, _| x),
        faults: vec![],
        value: 0.5,
        sign: true,
    };
    let m = model(
        chain(vec![]),
        vec![Some(feature(grid(|_, y, _| y), vec![], vec![region]))],
        vec![],
    );
    let v = m
        .feature_values(0, &[[0.0, 1.0, 0.0], [1.0, 1.0, 0.0]], 1)
        .unwrap();
    assert!((v[0] - 1.0).abs() < 1e-12);
    assert!(v[1].is_nan());
}

#[test]
fn model_ids_later_group_wins_and_nan_gives_minus_one() {
    let features = vec![
        Some(feature(grid(|x, _, _| x), vec![], vec![])),
        Some(feature(grid(|_, y, _| y), vec![], vec![])),
    ];
    let groups = vec![
        Group {
            feature: Some(0),
            units: vec![unit(-2.0, 2.0, 1)],
        },
        Group {
            feature: None,
            units: vec![unit(-100.0, 100.0, 9)],
        },
        Group {
            feature: Some(1),
            units: vec![unit(0.0, 2.0, 2)],
        },
    ];
    let m = model(chain(vec![]), features, groups);
    let pts = [
        [1.0, 1.0, 0.0],  // both groups contain it: the later one wins
        [1.0, -1.0, 0.0], // only group 0
        [4.0, -1.0, 0.0], // none
        [f64::NAN, 1.0, 0.0],
    ];
    assert_eq!(m.model_ids(&pts, 1).unwrap(), vec![2, 1, -1, -1]);
}

#[test]
fn unfaulted_gradient_equals_field_gradient() {
    let field = grid(|x, y, z| x + 2.0 * y + 3.0 * z);
    let m = model(
        chain(vec![]),
        vec![Some(feature(field, vec![], vec![]))],
        vec![Group {
            feature: Some(0),
            units: vec![unit(-100.0, 100.0, 1)],
        }],
    );
    let pts = [[0.3, 0.2, 0.1], [-1.5, 2.5, 3.5]];
    let (g, count) = m.feature_gradients(0, &pts, 1.0, 1).unwrap();
    assert_eq!(count, 0);
    for row in g {
        for (a, b) in row.iter().zip([1.0, 2.0, 3.0]) {
            assert!((a - b).abs() < 1e-9, "{row:?}");
        }
    }
    let mg = m.model_gradients(&pts, 1.0, 1).unwrap();
    for row in mg {
        for (a, b) in row.iter().zip([1.0, 2.0, 3.0]) {
            assert!((a - b).abs() < 1e-9, "{row:?}");
        }
    }
}

#[test]
fn thread_count_does_not_change_results() {
    let m = model(
        chain(vec![fault(0.0, 0.7, 4)]),
        vec![Some(feature(
            grid(|x, y, z| x + 2.0 * y - z),
            vec![0],
            vec![],
        ))],
        vec![Group {
            feature: Some(0),
            units: vec![unit(-3.0, 3.0, 4)],
        }],
    );
    let pts = points(2000);
    let a = m.feature_values(0, &pts, 0).unwrap();
    let b = m.feature_values(0, &pts, 1).unwrap();
    assert!(same(&a, &b));
    assert_eq!(m.model_ids(&pts, 0).unwrap(), m.model_ids(&pts, 1).unwrap());
}

#[test]
fn bad_feature_index_gives_error() {
    let m = model(
        chain(vec![]),
        vec![None, Some(feature(grid(|x, _, _| x), vec![], vec![]))],
        vec![],
    );
    let pts = [[0.0; 3]];
    assert!(m.feature_values(5, &pts, 1).is_err());
    assert!(m.feature_values(0, &pts, 1).is_err());
    assert!(m.feature_gradients(5, &pts, 1.0, 1).is_err());
    assert!(m.feature_gradients(0, &pts, 1.0, 1).is_err());
    assert!(m.feature_values(1, &pts, 1).is_ok());
}
