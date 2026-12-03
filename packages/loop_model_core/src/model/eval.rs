//! Native model evaluation. The bodies are stubs until the evaluation task.

use super::{Feature, Model};
use crate::fault::Side;

impl Model {
    /// Value of feature `f` at `p`: NaN outside its regions.
    pub fn feature_value(
        &self,
        _f: &Feature,
        _p: [f64; 3],
        _sides: &[Side],
        _restored: &[bool],
    ) -> f64 {
        f64::NAN
    }

    /// Values of feature `feature` at `points`.
    pub fn feature_values(
        &self,
        _feature: usize,
        _points: &[[f64; 3]],
        _threads: usize,
    ) -> Result<Vec<f64>, String> {
        Err("not implemented".into())
    }

    /// Gradients and the count of points that straddle a fault (as 007).
    pub fn feature_gradients(
        &self,
        _feature: usize,
        _points: &[[f64; 3]],
        _scale: f64,
        _threads: usize,
    ) -> Result<(Vec<[f64; 3]>, usize), String> {
        Err("not implemented".into())
    }

    /// Unit id of each point, -1 if none.
    pub fn model_ids(&self, _points: &[[f64; 3]], _threads: usize) -> Result<Vec<i64>, String> {
        Err("not implemented".into())
    }

    /// Gradient of the model at each point.
    pub fn model_gradients(
        &self,
        _points: &[[f64; 3]],
        _scale: f64,
        _threads: usize,
    ) -> Result<Vec<[f64; 3]>, String> {
        Err("not implemented".into())
    }
}
