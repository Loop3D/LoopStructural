//! Rows that depend on other fields: orthogonal rows and splay rows.

use crate::model::Model;
use crate::model::build::{Equality, Grid, Orthogonal};

/// Make the tangent rows of an `Orthogonal` entry from the gradient of its reference field.
pub fn orthogonal_rows(_model: &Model, _grid: &Grid, _spec: &Orthogonal) -> Vec<f64> {
    unimplemented!()
}

/// Make the value rows of an `Equality` entry from the host fault field.
pub fn splay_rows(_model: &Model, _grid: &Grid, _spec: &Equality) -> Vec<f64> {
    unimplemented!()
}
