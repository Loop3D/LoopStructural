//! Native build of model features: the job types and the build entry point.

use crate::fault::{Fault, GridField, Profile, Region};
use crate::model::constraints::{GradientCache, orthogonal_rows_cached, splay_rows};
use crate::model::restore_data::restore_data;
use crate::model::{Feature, Model};
use loop_interpolation_core::{
    BorderRegularisationWeights, Problem, RegularisationWeights, Settings,
};
use std::collections::{BTreeSet, HashMap};
use std::sync::Arc;
use std::time::Instant;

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

/// Take `n` columns from column `start` of the given rows of a table.
fn gather(t: &Table, rows: &[usize], start: usize, n: usize) -> Result<Vec<f64>, String> {
    let mut out = Vec::with_capacity(rows.len() * n);
    for &r in rows {
        let a = r * t.cols + start;
        match t.values.get(a..a + n) {
            Some(v) if start + n <= t.cols => out.extend_from_slice(v),
            _ => return Err(format!("row {r} is not in a table of {} columns", t.cols)),
        }
    }
    Ok(out)
}

/// The grid of a field as a `Grid`, to compare with the grid of a job.
fn same_grid(f: &GridField, g: &Grid) -> bool {
    f.origin == g.origin
        && f.nsteps == g.nsteps
        && f.step_vector == g.step_vector
        && f.local_origin == g.local_origin
        && f.local_rotation == g.local_rotation
}

/// The jobs that job `j` reads (indices into `jobs`).
fn dependencies(jobs: &[Job], j: usize) -> BTreeSet<usize> {
    let job = &jobs[j];
    let mut wanted = Vec::new();
    for &f in job.order.iter().chain(&job.vector_order) {
        wanted.extend((0..3).map(|c| Target::FaultMember {
            fault: f,
            coordinate: c,
        }));
    }
    for e in &job.equality {
        wanted.extend((0..3).map(|c| Target::FaultMember {
            fault: e.host,
            coordinate: c,
        }));
    }
    let own = match job.target {
        Target::FaultMember { fault, .. } => Some(fault),
        _ => None,
    };
    for o in &job.orthogonal {
        match o.reference {
            Reference::Feature(i) => wanted.push(Target::Feature(i)),
            // Another fault is read from the work copy, which has it only when all 3
            // members are built. The own fault is not installed yet: wait for the member only.
            Reference::FaultMember { fault, .. } if Some(fault) != own => {
                wanted.extend((0..3).map(|c| Target::FaultMember {
                    fault,
                    coordinate: c,
                }));
            }
            Reference::FaultMember { fault, coordinate } => {
                wanted.push(Target::FaultMember { fault, coordinate })
            }
        }
    }
    (0..jobs.len())
        .filter(|&k| wanted.contains(&jobs[k].target))
        .collect()
}

impl Model {
    /// Check the jobs and the fault shells against this model (D6 step 1).
    fn check_jobs(&self, jobs: &[Job], faults: &[FaultShell]) -> Result<(), NativeBuildError> {
        let invalid = |job: &str, reason: String| NativeBuildError::Invalid {
            job: job.to_string(),
            reason,
        };
        let n_old = self.chain.faults.len();
        let new: BTreeSet<usize> = faults
            .iter()
            .map(|s| s.index)
            .filter(|&i| i >= n_old)
            .collect();
        let mut indices: Vec<usize> = faults.iter().map(|s| s.index).collect();
        indices.sort_unstable();
        indices.dedup();
        if indices.len() != faults.len() || !new.iter().copied().eq(n_old..n_old + new.len()) {
            return Err(invalid("", "the fault shell indices are not valid".into()));
        }
        let fault_ok = |f: usize| f < n_old || new.contains(&f);
        // New features extend the feature list contiguously.
        let nf_old = self.features.len();
        let new_features: BTreeSet<usize> = jobs
            .iter()
            .filter_map(|j| match j.target {
                Target::Feature(i) if i >= nf_old => Some(i),
                _ => None,
            })
            .collect();
        if !new_features
            .iter()
            .copied()
            .eq(nf_old..nf_old + new_features.len())
        {
            return Err(invalid(
                "",
                "the new feature indices are not contiguous".into(),
            ));
        }
        let nf_all = nf_old + new_features.len();
        for (a, job) in jobs.iter().enumerate() {
            if jobs[..a].iter().any(|o| o.target == job.target) {
                return Err(invalid(&job.name, "the target is built twice".into()));
            }
            match job.target {
                Target::Feature(_) if job.feature.is_none() => {
                    return Err(invalid(&job.name, "a feature job needs a feature".into()));
                }
                Target::FaultMember { fault, coordinate }
                    if coordinate > 2 || !faults.iter().any(|s| s.index == fault) =>
                {
                    return Err(invalid(&job.name, "the fault member has no shell".into()));
                }
                _ => {}
            }
            let bad_fault = job
                .order
                .iter()
                .chain(&job.vector_order)
                .chain(job.equality.iter().map(|e| &e.host))
                .find(|&&f| !fault_ok(f));
            if let Some(f) = bad_fault {
                return Err(invalid(&job.name, format!("fault {f} does not exist")));
            }
            for o in &job.orthogonal {
                let ok = match o.reference {
                    Reference::Feature(i) => i < nf_all,
                    Reference::FaultMember { fault, coordinate } => {
                        fault_ok(fault) && coordinate < 3
                    }
                };
                if !ok {
                    return Err(invalid(&job.name, "the reference does not exist".into()));
                }
            }
        }
        for s in faults {
            let n = jobs
                .iter()
                .filter(
                    |j| matches!(j.target, Target::FaultMember { fault, .. } if fault == s.index),
                )
                .count();
            if n != 3 {
                return Err(invalid(
                    "",
                    format!("fault {} needs 3 jobs, has {n}", s.index),
                ));
            }
        }
        Ok(())
    }

    /// The job indices in dependency order (D6 step 2).
    fn job_order(jobs: &[Job]) -> Result<Vec<usize>, NativeBuildError> {
        let deps: Vec<BTreeSet<usize>> = (0..jobs.len()).map(|j| dependencies(jobs, j)).collect();
        let mut done = vec![false; jobs.len()];
        let mut order = Vec::with_capacity(jobs.len());
        while order.len() < jobs.len() {
            let ready = (0..jobs.len()).find(|&j| !done[j] && deps[j].iter().all(|&d| done[d]));
            let Some(j) = ready else {
                let names = (0..jobs.len())
                    .filter(|&j| !done[j])
                    .map(|j| jobs[j].name.clone())
                    .collect();
                return Err(NativeBuildError::Cycle(names));
            };
            done[j] = true;
            order.push(j);
        }
        Ok(order)
    }

    /// Build the jobs in dependency order. Return a new snapshot and one report for each job.
    ///
    /// `self` does not change. A job that fails gives an error and no snapshot.
    pub fn build_features(
        &self,
        jobs: Vec<Job>,
        faults: Vec<FaultShell>,
        threads: usize,
    ) -> Result<(Model, Vec<BuildReport>), NativeBuildError> {
        self.check_jobs(&jobs, &faults)?;
        let mut work = self.clone();
        let nf = jobs
            .iter()
            .filter_map(|j| match j.target {
                Target::Feature(i) => Some(i + 1),
                _ => None,
            })
            .max()
            .unwrap_or(0);
        if nf > work.features.len() {
            work.features.resize(nf, None);
        }
        let mut reports = Vec::with_capacity(jobs.len());
        // The frame members of the faults that are in progress.
        let mut frames: HashMap<usize, [Option<GridField>; 3]> = HashMap::new();
        let mut gradient_cache = GradientCache::default();
        for j in Self::job_order(&jobs)? {
            let job = &jobs[j];
            let solve_err = |reason: String| NativeBuildError::Solve {
                job: job.name.clone(),
                reason,
            };
            let invalid = |reason: String| NativeBuildError::Invalid {
                job: job.name.clone(),
                reason,
            };
            let start = Instant::now();
            let data = restore_data(
                &work.chain,
                &job.grid,
                &job.order,
                &job.vector_order,
                &job.data,
                threads,
            );
            let g = &job.grid;
            let mut problem = Problem::new(g.origin, g.nsteps, g.step_vector)
                .map_err(|e| solve_err(e.to_string()))?;
            let inp = &job.inputs;
            problem.set_regularisation(inp.regularisation);
            problem.set_border_regularisation(inp.border);
            if let Some(r) = inp.ridge_factor {
                problem
                    .set_ridge_factor(r)
                    .map_err(|e| solve_err(e.to_string()))?;
            }
            for (d, w) in &inp.directional {
                problem
                    .add_directional_regularisation(d, *w)
                    .map_err(|e| solve_err(e.to_string()))?;
            }
            let mut warnings = Vec::new();
            let mut excluded = Vec::new();
            let rows =
                |t: &Table, r: &[usize], s: usize, n: usize| gather(t, r, s, n).map_err(&invalid);
            let add = |r: Result<(), loop_interpolation_core::CoreError>| {
                r.map_err(|e| solve_err(e.to_string()))
            };
            let v = &inp.value;
            if !v.rows.is_empty() {
                add(problem.add_value(
                    &rows(&data.value, &v.rows, 0, 3)?,
                    &rows(&data.value, &v.rows, 3, 1)?,
                    &v.weights,
                ))?;
            }
            for k in 0..3 {
                let (t, r) = [
                    (&data.gradient, &inp.gradient),
                    (&data.normal, &inp.normal),
                    (&data.tangent, &inp.tangent),
                ][k];
                if r.rows.is_empty() {
                    continue;
                }
                let (p, v) = (rows(t, &r.rows, 0, 3)?, rows(t, &r.rows, 3, 3)?);
                add(match k {
                    0 => problem.add_gradient(&p, &v, &r.weights),
                    1 => problem.add_normal(&p, &v, &r.weights),
                    _ => problem.add_tangent(&p, &v, &r.weights),
                })?;
            }
            if let Some((r, w)) = inp.interface.as_ref().filter(|(r, _)| !r.is_empty()) {
                add(problem.add_interface(
                    &rows(&data.interface, r, 0, 3)?,
                    &rows(&data.interface, r, 3, 1)?,
                    *w,
                ))?;
            }
            let b = &inp.value_bound;
            if !b.rows.is_empty() {
                add(problem.add_value_bound(
                    &rows(&data.inequality, &b.rows, 0, 3)?,
                    &rows(&data.inequality, &b.rows, 3, 1)?,
                    &rows(&data.inequality, &b.rows, 4, 1)?,
                    &b.weights,
                ))?;
            }
            let p = &inp.pair_bound;
            if !p.a.is_empty() {
                add(problem.add_pair_bound(
                    &rows(&data.inequality_pairs, &p.a, 0, 3)?,
                    &rows(&data.inequality_pairs, &p.b, 0, 3)?,
                    &p.lower,
                    &p.upper,
                    &p.weights,
                ))?;
            }
            // Rows that read other fields of the work copy.
            for o in &job.orthogonal {
                // A reference to a member of the own fault reads the built member from `frames`.
                let own = match (job.target.clone(), o.reference) {
                    (
                        Target::FaultMember { fault: f, .. },
                        Reference::FaultMember {
                            fault,
                            coordinate: c,
                        },
                    ) if f == fault => {
                        let cutters = faults
                            .iter()
                            .find(|s| s.index == fault)
                            .map(|s| s.cutters.as_slice());
                        frames
                            .get(&fault)
                            .and_then(|m| m.get(c))
                            .and_then(|m| m.as_ref())
                            .zip(cutters)
                    }
                    _ => None,
                };
                let r = orthogonal_rows_cached(&work, g, o, own, &mut gradient_cache);
                if r.excluded > 0 {
                    excluded.push(("orthogonal".to_string(), r.excluded));
                }
                if !r.rows.is_empty() {
                    let t = Table {
                        cols: 7,
                        values: r.rows,
                    };
                    let all: Vec<usize> = (0..t.values.len() / 7).collect();
                    add(problem.add_tangent(
                        &rows(&t, &all, 0, 3)?,
                        &rows(&t, &all, 3, 3)?,
                        &rows(&t, &all, 6, 1)?,
                    ))?;
                }
            }
            for e in &job.equality {
                let r = splay_rows(&work, g, e);
                if r.no_overlap {
                    warnings.push(format!(
                        "Not adding splay, cannot identify splay overlap region for {}",
                        job.name
                    ));
                }
                if r.excluded > 0 {
                    excluded.push(("equality".to_string(), r.excluded));
                }
                if !r.rows.is_empty() {
                    let t = Table {
                        cols: 5,
                        values: r.rows,
                    };
                    let all: Vec<usize> = (0..t.values.len() / 5).collect();
                    add(problem.add_value(
                        &rows(&t, &all, 0, 3)?,
                        &rows(&t, &all, 3, 1)?,
                        &rows(&t, &all, 4, 1)?,
                    ))?;
                }
            }
            // The previous field of the target, from the snapshot before this call.
            let previous: Option<&GridField> = match job.target {
                Target::Feature(i) => self
                    .features
                    .get(i)
                    .and_then(|f| f.as_ref())
                    .map(|f| &f.field),
                Target::FaultMember { fault, coordinate } => {
                    self.chain.faults.get(fault).map(|f| &f.frame[coordinate])
                }
            }
            .filter(|f| same_grid(f, g));
            let finite = previous.filter(|f| f.values.iter().all(|v| v.is_finite()));
            let warm = job.warm_start && finite.is_some();
            if let (true, Some(f)) = (warm, finite) {
                problem
                    .set_start(&f.values)
                    .map_err(|e| solve_err(e.to_string()))?;
            }
            let (field, rep) = problem
                .solve(inp.settings.clone())
                .map_err(|e| solve_err(e.to_string()))?;
            let mut values = field.values_f64();
            if !rep.converged {
                warnings.push(format!(
                    "The native solver did not converge: {} iterations, residual {}.",
                    rep.iterations, rep.residual
                ));
                if let Some(f) = previous.filter(|f| f.values.iter().any(|v| v.is_finite())) {
                    values = f.values.clone();
                }
            }
            let grid_field = GridField {
                origin: g.origin,
                nsteps: g.nsteps,
                step_vector: g.step_vector,
                local_origin: g.local_origin,
                local_rotation: g.local_rotation,
                values: values.clone(),
            };
            match job.target {
                Target::Feature(i) => {
                    let shell = job
                        .feature
                        .as_ref()
                        .ok_or_else(|| invalid("no feature".into()))?;
                    let regions: Vec<Region> = shell
                        .regions
                        .iter()
                        .cloned()
                        .map(|mut r| {
                            // A region of the feature itself reads the new field.
                            if let Region::Unconformity { field, .. } = &mut r
                                && field.values.is_empty()
                            {
                                *field = grid_field.clone();
                            }
                            r
                        })
                        .collect();
                    work.features[i] = Some(Arc::new(Feature {
                        name: job.name.clone(),
                        field: grid_field,
                        order: shell.order.clone(),
                        regions,
                    }));
                }
                Target::FaultMember { fault, coordinate } => {
                    let slot = frames.entry(fault).or_default();
                    slot[coordinate] = Some(grid_field);
                    if slot.iter().all(Option::is_some) {
                        let [a, b, c] = frames.remove(&fault).unwrap_or_default();
                        let s = faults
                            .iter()
                            .find(|s| s.index == fault)
                            .ok_or_else(|| invalid("no fault shell".into()))?;
                        let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                            return Err(invalid("a frame member is missing".into()));
                        };
                        let new = Arc::new(Fault {
                            frame: [a, b, c],
                            cutters: s.cutters.clone(),
                            regions: s.regions.clone(),
                            profile: s.profile.clone(),
                            displacement: s.displacement,
                            steps: s.steps,
                        });
                        // A fault with a higher index may be done first: fill the gap
                        // with this fault; the later fault replaces it.
                        while work.chain.faults.len() <= fault {
                            work.chain.faults.push(new.clone());
                        }
                        work.chain.faults[fault] = new;
                    }
                }
            }
            reports.push(BuildReport {
                target: job.target.clone(),
                name: job.name.clone(),
                converged: rep.converged,
                iterations: rep.iterations,
                residual: rep.residual,
                warm_start: warm,
                seconds: start.elapsed().as_secs_f64(),
                warnings,
                excluded,
                data,
                values,
            });
        }
        Ok((work, reports))
    }
}
