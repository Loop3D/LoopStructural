//! Rows that depend on other fields: orthogonal rows and splay rows.

use crate::fault::gradient::{PreparedGradient, finish_gradient, prepare_gradient};
use crate::fault::{GridField, Side};
use crate::model::Model;
use crate::model::build::{Equality, Grid, Orthogonal, Reference};
use std::sync::Arc;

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

/// The tangent rows of an `Orthogonal` entry.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OrthogonalRows {
    /// 7 values for each kept point: x y z vx vy vz w, in the local frame, with a unit vector.
    pub rows: Vec<f64>,
    /// The number of points left out because the gradient is not finite or is zero.
    pub excluded: usize,
}

/// The value rows of an `Equality` (splay) entry.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SplayRows {
    /// 5 values for each selected grid node: x y z v w, in the local frame (x-fastest order).
    pub rows: Vec<f64>,
    /// The number of selected nodes left out because the reference value is not finite.
    pub excluded: usize,
    /// True when the splay region cannot be identified: the median equals the reference
    /// extent, the reference extent is NaN, or the side is unknown. Then `rows` is empty.
    pub no_overlap: bool,
}

/// Make the tangent rows of an `Orthogonal` entry from the gradient of its reference field.
///
/// Points where the gradient is not finite or is zero are left out and counted in
/// `excluded`. If the reference is not in the model, the result is empty.
pub fn orthogonal_rows(model: &Model, grid: &Grid, spec: &Orthogonal) -> OrthogonalRows {
    orthogonal_rows_with(model, grid, spec, None)
}

/// As `orthogonal_rows`; `own` is the field and the cutters of a frame member that is built
/// but not yet installed in the chain (a reference to the own fault).
pub fn orthogonal_rows_with(
    model: &Model,
    grid: &Grid,
    spec: &Orthogonal,
    own: Option<(&GridField, &[usize])>,
) -> OrthogonalRows {
    orthogonal_rows_cached(model, grid, spec, own, &mut GradientCache::default())
}

/// The restored tetrahedra of the last orthogonal entry. The restore does not read the field,
/// so the entries of the 3 members of a fault with the same points and order share it.
#[derive(Default)]
pub struct GradientCache {
    entry: Option<CacheEntry>,
}

struct CacheEntry {
    world: Vec<[f64; 3]>,
    order: Vec<usize>,
    scale: f64,
    /// The faults of the chain (held, so no address is reused): a changed chain is a miss.
    faults: Vec<Arc<crate::fault::Fault>>,
    prepared: PreparedGradient,
}

/// As `orthogonal_rows_with`, reusing the restore of `cache` for equal points and order.
pub fn orthogonal_rows_cached(
    model: &Model,
    grid: &Grid,
    spec: &Orthogonal,
    own: Option<(&GridField, &[usize])>,
    cache: &mut GradientCache,
) -> OrthogonalRows {
    let chain = &model.chain;
    let (field, order): (&GridField, &[usize]) = match (own, spec.reference) {
        (Some(o), _) => o,
        (None, r) => match r {
            Reference::Feature(i) => match model.features.get(i) {
                Some(Some(f)) => (&f.field, &f.order),
                _ => return OrthogonalRows::default(),
            },
            Reference::FaultMember { fault, coordinate } => match chain.faults.get(fault) {
                Some(f) if coordinate < 3 => (&f.frame[coordinate], &f.cutters),
                _ => return OrthogonalRows::default(),
            },
        },
    };
    let n = chain.faults.len();
    let sides = vec![Side::Free; n];
    let restored = vec![false; n];
    let jumping: Vec<bool> = (0..n).map(|i| order.contains(&i)).collect();
    let local: Vec<[f64; 3]> = spec.points.as_chunks::<3>().0.to_vec();
    let world: Vec<[f64; 3]> = local.iter().map(|&p| to_world(grid, p)).collect();
    // As Python `evaluate_gradient`: a field without faults has the gradient of its grid;
    // a faulted field has the gradient of a tetrahedron of the restored points.
    let grads: Vec<[f64; 3]> = if order.is_empty() {
        world.iter().map(|&p| field.gradient(p)).collect()
    } else {
        let faults = chain.faults.clone();
        let hit = cache.entry.as_ref().is_some_and(|e| {
            e.world == world
                && e.order == order
                && e.scale == spec.scale
                && e.faults.len() == faults.len()
                && e.faults.iter().zip(&faults).all(|(a, b)| Arc::ptr_eq(a, b))
        });
        if !hit {
            let prepared = prepare_gradient(
                chain, &world, order, &sides, &restored, &jumping, spec.scale, 0,
            );
            cache.entry = Some(CacheEntry {
                world: world.clone(),
                order: order.to_vec(),
                scale: spec.scale,
                faults,
                prepared,
            });
        }
        let prepared = cache.entry.as_ref().map(|e| &e.prepared);
        prepared.map_or_else(Vec::new, |p| finish_gradient(field, p, 0))
    };
    let mut rows = Vec::with_capacity(local.len() * 7);
    let mut excluded = 0;
    for (p, g) in local.iter().zip(grads) {
        let norm = g.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !norm.is_finite() || norm == 0.0 {
            excluded += 1;
            continue;
        }
        let v = to_local_vector(grid, g.map(|x| x / norm));
        rows.extend_from_slice(p);
        rows.extend_from_slice(&v);
        rows.push(spec.weight);
    }
    OrthogonalRows { rows, excluded }
}

/// Make the value rows of an `Equality` entry from the host fault field.
///
/// A node is selected when it is on the low side of the host extent at the splay surface.
/// If the side cannot be found, `no_overlap` is true and the rows are empty. Selected nodes
/// with a reference value that is not finite are left out and counted in `excluded`.
pub fn splay_rows(model: &Model, grid: &Grid, spec: &Equality) -> SplayRows {
    let none = SplayRows {
        no_overlap: true,
        ..Default::default()
    };
    let chain = &model.chain;
    if spec.host >= chain.faults.len() {
        return none;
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
        return none;
    };
    if finite.is_empty() || iv.is_nan() {
        return none;
    }
    finite.sort_by(f64::total_cmp);
    let m = finite.len();
    let med = if m % 2 == 1 {
        finite[m / 2]
    } else {
        (finite[m / 2 - 1] + finite[m / 2]) / 2.0
    };
    if med == iv {
        return none;
    }
    let mut rows = Vec::new();
    let mut excluded = 0;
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
                } else {
                    excluded += 1;
                }
            }
        }
    }
    SplayRows {
        rows,
        excluded,
        no_overlap: false,
    }
}
