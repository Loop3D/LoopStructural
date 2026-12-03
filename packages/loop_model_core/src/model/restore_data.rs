//! Restore of the constraint data through the faults.

use crate::fault::FaultChain;
use crate::model::build::{Data, Grid};

/// Corners of a regular tetrahedron with centre `p` and edge scale `scale`.
pub fn regular_tetrahedron(_p: [f64; 3], _scale: f64) -> [[f64; 3]; 4] {
    unimplemented!()
}

/// Gradient of the linear function with `values` at the 4 `corners`.
pub fn gradient_from_tetrahedron(_corners: &[[f64; 3]; 4], _values: [f64; 4]) -> [f64; 3] {
    unimplemented!()
}

/// Restore the points and rotate the vectors of `data` through the faults (world frame).
pub fn restore_data(
    _chain: &FaultChain,
    _grid: &Grid,
    _order: &[usize],
    _vector_order: &[usize],
    _data: &Data,
    _threads: usize,
) -> Data {
    unimplemented!()
}
