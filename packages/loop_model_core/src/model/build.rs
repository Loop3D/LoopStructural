//! Native build of model features: the job types and the build entry point.

use crate::fault::{Profile, Region};
use crate::model::Model;
use loop_interpolation_core::{BorderRegularisationWeights, RegularisationWeights, Settings};

/// What a job builds.
#[derive(Debug, Clone, PartialEq)]
pub enum Target {
    /// A model feature (`Model.features` index).
    Feature(usize),
    /// One frame coordinate (0, 1 or 2) of a fault (chain index).
    FaultMember { fault: usize, coordinate: usize },
}

/// A table of constraint rows: `cols` values for each row, row-major.
#[derive(Debug, Clone, Default)]
pub struct Table {
    pub cols: usize,
    pub values: Vec<f64>,
}

/// The constraint data of one feature, in the local frame of its grid, not restored.
#[derive(Debug, Clone, Default)]
pub struct Data {
    /// x y z v w
    pub value: Table,
    /// x y z vx vy vz w
    pub gradient: Table,
    /// x y z vx vy vz w
    pub normal: Table,
    /// x y z vx vy vz w
    pub tangent: Table,
    /// x y z id w
    pub interface: Table,
    /// x y z lower upper
    pub inequality: Table,
    /// x y z id
    pub inequality_pairs: Table,
}

/// Rows of one family and their core weights (from `_native.problem_inputs`).
#[derive(Debug, Clone, Default)]
pub struct Rows {
    pub rows: Vec<usize>,
    pub weights: Vec<f64>,
}

/// Pair-bound rows: row indices into `inequality_pairs`.
#[derive(Debug, Clone, Default)]
pub struct Pairs {
    pub a: Vec<usize>,
    pub b: Vec<usize>,
    pub lower: Vec<f64>,
    pub upper: Vec<f64>,
    pub weights: Vec<f64>,
}

/// The solver inputs of one feature.
#[derive(Debug, Clone)]
pub struct Inputs {
    pub value: Rows,
    pub gradient: Rows,
    pub normal: Rows,
    pub tangent: Rows,
    /// Interface rows and the one weight; None: no interface rows.
    pub interface: Option<(Vec<usize>, f64)>,
    pub value_bound: Rows,
    pub pair_bound: Pairs,
    pub regularisation: RegularisationWeights,
    pub border: BorderRegularisationWeights,
    /// Node directions (3 values for each node, local frame) and weight.
    pub directional: Vec<(Vec<f64>, f64)>,
    pub ridge_factor: Option<f64>,
    pub settings: Settings,
}

/// The grid of a job. The local frame is the frame of the grid field (007).
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    pub origin: [f64; 3],
    pub nsteps: [usize; 3],
    pub step_vector: [f64; 3],
    pub local_origin: Option<[f64; 3]>,
    pub local_rotation: Option<[[f64; 3]; 3]>,
}

/// A field that a job reads: a fault member or a model feature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Reference {
    Feature(usize),
    FaultMember { fault: usize, coordinate: usize },
}

/// Tangent rows orthogonal to the gradient of another field (frames).
#[derive(Debug, Clone)]
pub struct Orthogonal {
    pub reference: Reference,
    /// Sample points (element barycentres, local frame), 3 values each.
    pub points: Vec<f64>,
    pub weight: f64,
    /// Element scale of the gradient.
    pub scale: f64,
}

/// Splay rows: values of the host fault at grid nodes (default splay region).
#[derive(Debug, Clone)]
pub struct Equality {
    pub host: usize,
    pub scale: f64,
    pub weight: f64,
    /// World points of the value-0 rows of coordinate 0 of the splay fault.
    pub surface_points: Vec<[f64; 3]>,
}

/// One feature to build.
#[derive(Debug, Clone)]
pub struct Job {
    pub target: Target,
    pub name: String,
    pub grid: Grid,
    /// Faults that restore the points, in restore order.
    pub order: Vec<usize>,
    /// Faults that rotate the vectors, one by one.
    pub vector_order: Vec<usize>,
    pub data: Data,
    pub inputs: Inputs,
    pub orthogonal: Vec<Orthogonal>,
    pub equality: Vec<Equality>,
    /// Start from the previous field when the grid did not change.
    pub warm_start: bool,
    /// For `Target::Feature`: the feature without its field.
    pub feature: Option<FeatureShell>,
}

/// The parts of a `Feature` that are not the field.
#[derive(Debug, Clone)]
pub struct FeatureShell {
    pub order: Vec<usize>,
    pub regions: Vec<Region>,
}

/// The parts of a fault that are not the frame.
#[derive(Debug, Clone)]
pub struct FaultShell {
    pub index: usize,
    pub cutters: Vec<usize>,
    pub regions: [Vec<Region>; 3],
    pub profile: Profile,
    pub displacement: f64,
    pub steps: usize,
}

/// The result of one job.
#[derive(Debug, Clone)]
pub struct BuildReport {
    pub target: Target,
    pub name: String,
    pub converged: bool,
    pub iterations: usize,
    pub residual: f64,
    pub warm_start: bool,
    pub seconds: f64,
    pub warnings: Vec<String>,
    /// Rows left out: ("orthogonal", n) or ("equality", n).
    pub excluded: Vec<(String, usize)>,
    /// The restored data, same tables and rows as `Job.data`.
    pub data: Data,
    /// The node values that the snapshot holds for this target.
    pub values: Vec<f64>,
}

/// An error of a build. The snapshot does not change.
#[derive(Debug, Clone)]
pub enum NativeBuildError {
    /// A dependency cycle; the job names.
    Cycle(Vec<String>),
    /// A bad job; the job name and the reason.
    Invalid { job: String, reason: String },
    /// A solver error (`CoreError` as text) for the named job.
    Solve { job: String, reason: String },
}

impl Model {
    /// Build the jobs in dependency order. Return a new snapshot and one report for each job.
    pub fn build_features(
        &self,
        _jobs: Vec<Job>,
        _faults: Vec<FaultShell>,
        _threads: usize,
    ) -> Result<(Model, Vec<BuildReport>), NativeBuildError> {
        Err(NativeBuildError::Invalid {
            job: String::new(),
            reason: "not implemented".to_string(),
        })
    }
}
