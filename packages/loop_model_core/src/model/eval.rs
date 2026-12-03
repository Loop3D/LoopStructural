//! Native model evaluation: values, gradients and unit ids of a model snapshot.

use super::{Feature, Model, PAR_MIN_POINTS};
use crate::fault::Side;

impl Model {
    /// Value of feature `f` at `p`: NaN outside its regions.
    pub fn feature_value(
        &self,
        f: &Feature,
        p: [f64; 3],
        sides: &[Side],
        restored: &[bool],
    ) -> f64 {
        if !self.in_regions(f, p, sides, restored) {
            return f64::NAN;
        }
        let q = self.chain.restore(&f.order, p, false, sides, restored);
        f.field.value(q)
    }

    /// True if all regions of `f` contain the unrestored point `p`.
    fn in_regions(&self, f: &Feature, p: [f64; 3], sides: &[Side], restored: &[bool]) -> bool {
        f.regions
            .iter()
            .all(|r| r.contains(&self.chain, p, sides, restored))
    }

    /// The feature at `index`, or an error text for an index that is out of range or empty.
    fn get_feature(&self, index: usize) -> Result<&Feature, String> {
        match self.features.get(index) {
            Some(Some(f)) => Ok(f),
            Some(None) => Err(format!("feature {index} is not supported")),
            None => Err(format!("feature index {index} is out of range")),
        }
    }

    /// The side and restored flags for a call with no block and no restored fault.
    fn free_state(&self) -> (Vec<Side>, Vec<bool>) {
        let n = self.chain.faults.len();
        (vec![Side::Free; n], vec![false; n])
    }

    /// Map `f` over `points`. Use the thread pool for a large batch with the feature `parallel`.
    fn map_points<T: Send>(
        points: &[[f64; 3]],
        threads: usize,
        f: impl Fn([f64; 3]) -> T + Sync + Send,
    ) -> Vec<T> {
        #[cfg(feature = "parallel")]
        if points.len() >= PAR_MIN_POINTS {
            use rayon::prelude::*;
            return crate::fault::pool::pool(threads)
                .install(|| points.par_iter().map(|&p| f(p)).collect());
        }
        let _ = (threads, PAR_MIN_POINTS);
        points.iter().map(|&p| f(p)).collect()
    }

    /// Values of feature `feature` at `points`.
    pub fn feature_values(
        &self,
        feature: usize,
        points: &[[f64; 3]],
        threads: usize,
    ) -> Result<Vec<f64>, String> {
        let f = self.get_feature(feature)?;
        let (sides, restored) = self.free_state();
        Ok(Self::map_points(points, threads, |p| {
            self.feature_value(f, p, &sides, &restored)
        }))
    }

    /// Gradients and the count of points that straddle a fault (as 007).
    pub fn feature_gradients(
        &self,
        feature: usize,
        points: &[[f64; 3]],
        scale: f64,
        threads: usize,
    ) -> Result<(Vec<[f64; 3]>, usize), String> {
        let f = self.get_feature(feature)?;
        let (sides, restored) = self.free_state();
        let (mut grads, count) = if f.order.is_empty() {
            (
                Self::map_points(points, threads, |p| f.field.gradient(p)),
                0,
            )
        } else {
            let jumping: Vec<bool> = (0..self.chain.faults.len())
                .map(|i| f.order.contains(&i))
                .collect();
            crate::fault::gradient::feature_gradient_threads(
                &self.chain,
                &f.field,
                points,
                &f.order,
                &sides,
                &restored,
                &jumping,
                scale,
                threads,
            )
        };
        for (g, &p) in grads.iter_mut().zip(points) {
            if !self.in_regions(f, p, &sides, &restored) {
                *g = [f64::NAN; 3];
            }
        }
        Ok((grads, count))
    }

    /// Unit id of each point, -1 if none.
    pub fn model_ids(&self, points: &[[f64; 3]], threads: usize) -> Result<Vec<i64>, String> {
        let mut ids = vec![-1i64; points.len()];
        for g in self.groups.iter() {
            let Some(fi) = g.feature else { continue };
            let v = self.feature_values(fi, points, threads)?;
            for (id, &x) in ids.iter_mut().zip(&v) {
                for u in &g.units {
                    if u.min < x && x < u.max {
                        *id = u.id;
                    }
                }
            }
        }
        Ok(ids)
    }

    /// Gradient of the model at each point.
    pub fn model_gradients(
        &self,
        points: &[[f64; 3]],
        scale: f64,
        threads: usize,
    ) -> Result<Vec<[f64; 3]>, String> {
        let mut out = vec![[0.0; 3]; points.len()];
        for g in self.groups.iter() {
            let Some(fi) = g.feature else { continue };
            let (grads, _) = self.feature_gradients(fi, points, scale, threads)?;
            for (o, gr) in out.iter_mut().zip(&grads) {
                if !gr.iter().any(|v| v.is_nan()) {
                    *o = *gr;
                }
            }
        }
        Ok(out)
    }
}
