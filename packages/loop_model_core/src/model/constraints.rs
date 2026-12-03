//! Rows that depend on other fields: orthogonal rows and splay rows.

use crate::fault::{GridField, Side};
use crate::model::Model;
use crate::model::build::{Equality, Grid, Orthogonal, Reference};

/// Rotate a world vector into the local frame of the grid (`R v`).
fn to_local_vector(grid: &Grid, v: [f64; 3]) -> [f64; 3] {
    match grid.local_rotation {
        Some(r) => std::array::from_fn(|i| (0..3).map(|j| r[i][j] * v[j]).sum()),
        None => v,
    }
}

/// Rotate a local vector into the world frame (`R^T v`).
fn to_world_vector(grid: &Grid, v: [f64; 3]) -> [f64; 3] {
    match grid.local_rotation {
        Some(r) => std::array::from_fn(|i| (0..3).map(|j| r[j][i] * v[j]).sum()),
        None => v,
    }
}

/// Move a local point to the world frame.
fn to_world(grid: &Grid, p: [f64; 3]) -> [f64; 3] {
    let w = to_world_vector(grid, p);
    match grid.local_origin {
        Some(o) => std::array::from_fn(|i| w[i] + o[i]),
        None => w,
    }
}

/// Make the tangent rows of an `Orthogonal` entry from the gradient of its reference field.
///
/// The result has 7 values for each kept point: x y z vx vy vz w, in the local frame, with
/// a unit vector. Points where the gradient is not finite or is zero are left out. If the
/// reference is not in the model, the result is empty.
pub fn orthogonal_rows(model: &Model, grid: &Grid, spec: &Orthogonal) -> Vec<f64> {
    let chain = &model.chain;
    let (field, order): (&GridField, &[usize]) = match spec.reference {
        Reference::Feature(i) => match model.features.get(i) {
            Some(Some(f)) => (&f.field, &f.order),
            _ => return vec![],
        },
        Reference::FaultMember { fault, coordinate } => match chain.faults.get(fault) {
            Some(f) if coordinate < 3 => (&f.frame[coordinate], &f.cutters),
            _ => return vec![],
        },
    };
    let n = chain.faults.len();
    let sides = vec![Side::Free; n];
    let restored = vec![false; n];
    let jumping: Vec<bool> = (0..n).map(|i| order.contains(&i)).collect();
    let local: Vec<[f64; 3]> = spec
        .points
        .chunks_exact(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    let world: Vec<[f64; 3]> = local.iter().map(|&p| to_world(grid, p)).collect();
    let (grads, _) = crate::fault::gradient::feature_gradient_threads(
        chain, field, &world, order, &sides, &restored, &jumping, spec.scale, 0,
    );
    let mut rows = Vec::with_capacity(local.len() * 7);
    for (p, g) in local.iter().zip(grads) {
        let norm = g.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !norm.is_finite() || norm == 0.0 {
            continue;
        }
        let v = to_local_vector(grid, g.map(|x| x / norm));
        rows.extend_from_slice(p);
        rows.extend_from_slice(&v);
        rows.push(spec.weight);
    }
    rows
}

/// Make the value rows of an `Equality` entry from the host fault field.
///
/// The result has 5 values for each selected grid node: x y z v w, in the local frame
/// (nodes in x-fastest order). A node is selected when it is on the low side of the host
/// extent at the splay surface. If the side cannot be found, the result is empty.
pub fn splay_rows(model: &Model, grid: &Grid, spec: &Equality) -> Vec<f64> {
    let chain = &model.chain;
    if spec.host >= chain.faults.len() {
        return vec![];
    }
    let n = chain.faults.len();
    let sides = vec![Side::Free; n];
    let restored = vec![false; n];
    let value = |c: usize, p: [f64; 3]| chain.frame_value(spec.host, c, p, &sides, &restored);
    let ext: Vec<f64> = spec.surface_points.iter().map(|&p| value(2, p)).collect();
    // The surface point nearest to the host surface; NaN is skipped.
    let mut best: Option<(f64, f64)> = None;
    for (&p, &e) in spec.surface_points.iter().zip(&ext) {
        let s = value(0, p).abs();
        if !s.is_nan() && best.is_none_or(|(b, _)| s < b) {
            best = Some((s, e));
        }
    }
    let mut finite: Vec<f64> = ext.into_iter().filter(|e| !e.is_nan()).collect();
    let Some((_, iv)) = best else {
        return vec![];
    };
    if finite.is_empty() {
        return vec![];
    }
    finite.sort_by(f64::total_cmp);
    let m = finite.len();
    let med = if m % 2 == 1 {
        finite[m / 2]
    } else {
        (finite[m / 2 - 1] + finite[m / 2]) / 2.0
    };
    if med == iv {
        return vec![];
    }
    let mut rows = Vec::new();
    for k in 0..grid.nsteps[2] {
        for j in 0..grid.nsteps[1] {
            for i in 0..grid.nsteps[0] {
                let l = [i, j, k].map(|a| a as f64);
                let node: [f64; 3] =
                    std::array::from_fn(|a| grid.origin[a] + l[a] * grid.step_vector[a]);
                let w = to_world(grid, node);
                let e = value(2, w);
                let selected = if med > iv { e < iv } else { e > iv };
                if !selected {
                    continue;
                }
                let v = value(0, w);
                if v.is_finite() {
                    rows.extend_from_slice(&node);
                    rows.push(v * spec.scale);
                    rows.push(spec.weight);
                }
            }
        }
    }
    rows
}
