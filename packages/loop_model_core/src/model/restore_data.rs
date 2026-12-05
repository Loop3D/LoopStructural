//! Restore of the constraint data through the faults.

use crate::fault::{FaultChain, Side};
use crate::model::PAR_MIN_POINTS;
use crate::model::build::{Data, Grid, Table};

/// Corners of a regular tetrahedron with centre `p` and edge scale `scale`.
pub fn regular_tetrahedron(p: [f64; 3], scale: f64) -> [[f64; 3]; 4] {
    let a = (8.0f64 / 9.0).sqrt();
    let b = (2.0f64 / 9.0).sqrt();
    let c = (2.0f64 / 3.0).sqrt();
    let unit = [
        [a, 0.0, -1.0 / 3.0],
        [-b, c, -1.0 / 3.0],
        [-b, -c, -1.0 / 3.0],
        [0.0, 0.0, 1.0],
    ];
    unit.map(|u| std::array::from_fn(|k| p[k] + u[k] * scale))
}

/// Gradient of the linear function with `values` at the 4 `corners`.
pub fn gradient_from_tetrahedron(corners: &[[f64; 3]; 4], values: [f64; 4]) -> [f64; 3] {
    // Solve m g = dv, with the edge vectors from corner 0 as the rows of m (Cramer's rule).
    let m: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|k| corners[i + 1][k] - corners[0][k]));
    let dv: [f64; 3] = std::array::from_fn(|i| values[i + 1] - values[0]);
    let det = |m: &[[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&m);
    std::array::from_fn(|k| {
        let mut mk = m;
        for i in 0..3 {
            mk[i][k] = dv[i];
        }
        det(&mk) / d
    })
}

/// World point from a local point: `R^T q + origin`.
fn to_world(grid: &Grid, q: [f64; 3]) -> [f64; 3] {
    let w = to_world_vector(grid, q);
    match grid.local_origin {
        Some(o) => std::array::from_fn(|i| w[i] + o[i]),
        None => w,
    }
}

/// World vector from a local vector: `R^T v`.
fn to_world_vector(grid: &Grid, v: [f64; 3]) -> [f64; 3] {
    match grid.local_rotation {
        Some(r) => std::array::from_fn(|i| (0..3).map(|j| r[j][i] * v[j]).sum()),
        None => v,
    }
}

/// Local vector from a world vector: `R v`.
fn to_local_vector(grid: &Grid, v: [f64; 3]) -> [f64; 3] {
    match grid.local_rotation {
        Some(r) => std::array::from_fn(|i| (0..3).map(|j| r[i][j] * v[j]).sum()),
        None => v,
    }
}

/// Local point from a world point: `R (p - origin)`.
fn to_local(grid: &Grid, p: [f64; 3]) -> [f64; 3] {
    let q = match grid.local_origin {
        Some(o) => std::array::from_fn(|i| p[i] - o[i]),
        None => p,
    };
    to_local_vector(grid, q)
}

/// Restore the rows of one table. `vector_order` is `Some` for a table with a vector in columns 3..6.
fn restore_table(
    chain: &FaultChain,
    grid: &Grid,
    order: &[usize],
    vector_order: Option<&[usize]>,
    table: &Table,
    threads: usize,
) -> Table {
    let cols = table.cols;
    // A vector table needs the 3 point and 3 vector columns.
    if vector_order.is_some() && cols < 6 {
        return table.clone();
    }
    let sides = vec![Side::Free; chain.faults.len()];
    let restored = vec![false; chain.faults.len()];
    let row = |src: &[f64], dst: &mut [f64]| {
        dst.copy_from_slice(src);
        let p = to_world(grid, [src[0], src[1], src[2]]);
        if let Some(vo) = vector_order {
            let mut v = to_world_vector(grid, [src[3], src[4], src[5]]);
            let mut q = p;
            let mut done = restored.clone();
            for &f in vo {
                let mut t = regular_tetrahedron(q, 1.0);
                let c: [f64; 4] =
                    std::array::from_fn(|i| (0..3).map(|k| (t[i][k] - q[k]) * v[k]).sum());
                for corner in t.iter_mut() {
                    *corner = chain.apply(f, *corner, false, &sides, &done);
                }
                v = gradient_from_tetrahedron(&t, c);
                q = chain.apply(f, q, false, &sides, &done);
                done[f] = true;
            }
            dst[3..6].copy_from_slice(&to_local_vector(grid, v));
        }
        let p = chain.restore(order, p, false, &sides, &restored);
        dst[0..3].copy_from_slice(&to_local(grid, p));
    };
    let mut out = table.values.clone();
    if cols >= 3 {
        #[cfg(feature = "parallel")]
        if out.len() / cols >= PAR_MIN_POINTS {
            use rayon::prelude::*;
            crate::fault::pool::pool(threads).install(|| {
                out.par_chunks_mut(cols)
                    .zip(table.values.par_chunks(cols))
                    .for_each(|(d, s)| row(s, d));
            });
            return Table { cols, values: out };
        }
        let _ = (threads, PAR_MIN_POINTS);
        for (d, s) in out.chunks_mut(cols).zip(table.values.chunks(cols)) {
            row(s, d);
        }
    }
    Table { cols, values: out }
}

/// Restore the points and rotate the vectors of `data` through the faults (world frame).
pub fn restore_data(
    chain: &FaultChain,
    grid: &Grid,
    order: &[usize],
    vector_order: &[usize],
    data: &Data,
    threads: usize,
) -> Data {
    let plain = |t: &Table| restore_table(chain, grid, order, None, t, threads);
    let vect = |t: &Table| restore_table(chain, grid, order, Some(vector_order), t, threads);
    Data {
        value: plain(&data.value),
        gradient: vect(&data.gradient),
        normal: vect(&data.normal),
        tangent: vect(&data.tangent),
        interface: plain(&data.interface),
        inequality: plain(&data.inequality),
        inequality_pairs: plain(&data.inequality_pairs),
    }
}
