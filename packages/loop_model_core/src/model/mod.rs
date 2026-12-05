//! Native model snapshot: the data that the native evaluation reads.

pub mod build;
pub mod constraints;
pub mod eval;
pub mod restore_data;

use crate::fault::{FaultChain, GridField, Region};
use std::sync::Arc;

/// One snapshot of a model. It is read only after it is made.
#[derive(Debug, Clone)]
pub struct Model {
    /// All supported faults of the model; a fault index is its index here.
    pub chain: FaultChain,
    /// One entry for each model feature index; None: not supported (Python evaluates it).
    pub features: Vec<Option<Arc<Feature>>>,
    /// Stratigraphic groups in the order of evaluation (`reversed(get_groups())`).
    pub groups: Arc<Vec<Group>>,
    /// The bounding box of the model, world coordinates.
    pub bounds: Bounds,
}

/// A feature with a field on a structured grid.
#[derive(Debug, Clone)]
pub struct Feature {
    /// The name, for error messages only.
    pub name: String,
    /// The solved field.
    pub field: GridField,
    /// The faults that act on the feature, in restore order (youngest first).
    pub order: Vec<usize>,
    /// The feature has a value only where all regions contain the point.
    pub regions: Vec<Region>,
}

/// A stratigraphic group: the units that one feature defines.
#[derive(Debug, Clone)]
pub struct Group {
    /// Feature index, or None if the model has no feature with the group name.
    pub feature: Option<usize>,
    /// The units of the group.
    pub units: Vec<Unit>,
}

/// A unit: the interval of the feature value that has the unit id.
#[derive(Debug, Clone, Copy)]
pub struct Unit {
    /// The lower limit of the feature value.
    pub min: f64,
    /// The upper limit of the feature value.
    pub max: f64,
    /// The unit id.
    pub id: i64,
}

/// The bounding box of the model.
#[derive(Debug, Clone, Copy)]
pub struct Bounds {
    /// The minimum corner, world coordinates.
    pub origin: [f64; 3],
    /// The maximum corner, world coordinates.
    pub maximum: [f64; 3],
}

/// Below this count of points the batch functions do not use the thread pool.
pub const PAR_MIN_POINTS: usize = 512;
