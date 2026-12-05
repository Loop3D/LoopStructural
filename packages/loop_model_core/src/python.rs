//! Python bindings (PyO3) for the fault kernel. Compiled only with the feature `python`.
//!
//! The module `loop_model_core` has three classes: `FaultChain`, `GridField` and `NativeModel`.

use numpy::{PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::fault::{
    BlockSettings, Extension, Fault, FaultChain, GridField, Profile, Profile1, Region, Side,
};
use crate::model::build::{
    BuildReport, Data, Equality, FaultShell, FeatureShell, Grid, Inputs, Job, NativeBuildError,
    Orthogonal, Pairs, Reference, Rows, Table, Target,
};
use crate::model::{Bounds, Feature, Group, Model, Unit};
use loop_interpolation_core::{
    BorderRegularisationWeights, Precision, RegularisationWeights, Settings,
};
use std::sync::Arc;

// Fault kernel
// ---------------------------------------------------------------------------

/// Make a `ValueError`.
fn bad(ctx: &str, msg: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(format!("{ctx}: {msg}"))
}

/// Cast a value to a dict, or raise `ValueError`.
fn as_dict<'a, 'py>(ctx: &str, v: &'a Bound<'py, PyAny>) -> PyResult<&'a Bound<'py, PyDict>> {
    v.cast::<PyDict>().map_err(|_| bad(ctx, "must be a dict"))
}

/// Get a key of a dict, or raise `ValueError`. A key that is not in `allowed` also raises.
fn fields<'py>(
    ctx: &str,
    d: &Bound<'py, PyDict>,
    allowed: &[&str],
) -> PyResult<Vec<Option<Bound<'py, PyAny>>>> {
    for k in d.keys() {
        let key: String = k.extract().map_err(|_| bad(ctx, "keys must be text"))?;
        if !allowed.contains(&key.as_str()) {
            return Err(bad(ctx, format!("unknown key '{key}'")));
        }
    }
    allowed.iter().map(|k| d.get_item(*k)).collect()
}

/// Get a required value from the result of `fields`.
fn need<'py>(ctx: &str, key: &str, v: &Option<Bound<'py, PyAny>>) -> PyResult<Bound<'py, PyAny>> {
    v.clone()
        .ok_or_else(|| bad(ctx, format!("missing key '{key}'")))
}

/// Read a float, a list of floats or a numpy array of floats.
fn floats(ctx: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    if let Ok(a) = v.extract::<PyReadonlyArray1<'_, f64>>() {
        return Ok(a.as_array().to_vec());
    }
    v.extract::<Vec<f64>>()
        .map_err(|_| bad(ctx, format!("'{key}' must be an array of numbers")))
}

/// Read a fixed number of floats.
fn fixed<const N: usize>(ctx: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<[f64; N]> {
    <[f64; N]>::try_from(floats(ctx, key, v)?)
        .map_err(|_| bad(ctx, format!("'{key}' must have {N} numbers")))
}

fn float(ctx: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<f64> {
    v.extract::<f64>()
        .map_err(|_| bad(ctx, format!("'{key}' must be a number")))
}

fn index(ctx: &str, key: &str, v: &Bound<'_, PyAny>, nfaults: usize) -> PyResult<usize> {
    match v.extract::<usize>() {
        Ok(i) if i < nfaults => Ok(i),
        _ => Err(bad(
            ctx,
            format!("'{key}' must be an integer below {nfaults}"),
        )),
    }
}

fn indices(ctx: &str, key: &str, v: &Bound<'_, PyAny>, nfaults: usize) -> PyResult<Vec<usize>> {
    let items: Vec<Bound<'_, PyAny>> = v
        .extract()
        .map_err(|_| bad(ctx, format!("'{key}' must be a list of integers")))?;
    items.iter().map(|i| index(ctx, key, i, nfaults)).collect()
}

/// Read a grid dict.
fn parse_grid(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<GridField> {
    parse_grid_with(ctx, v, true)
}

/// Read a grid dict. Without `values`, the key `values` is not allowed and the field has none.
fn parse_grid_with(ctx: &str, v: &Bound<'_, PyAny>, with_values: bool) -> PyResult<GridField> {
    let keys = [
        "origin",
        "nsteps",
        "step_vector",
        "local_origin",
        "local_rotation",
        "values",
    ];
    let d = fields(
        ctx,
        as_dict(ctx, v)?,
        &keys[..if with_values { 6 } else { 5 }],
    )?;
    let k = |i: usize, key: &str| need(ctx, key, &d[i]);
    let origin = fixed::<3>(ctx, "origin", &k(0, "origin")?)?;
    let nsteps: Vec<usize> = k(1, "nsteps")?
        .extract()
        .map_err(|_| bad(ctx, "'nsteps' must have 3 positive integers"))?;
    let nsteps = <[usize; 3]>::try_from(nsteps)
        .ok()
        .filter(|n| n.iter().all(|&c| c >= 2))
        .ok_or_else(|| bad(ctx, "'nsteps' must have 3 integers of 2 or more"))?;
    let step_vector = fixed::<3>(ctx, "step_vector", &k(2, "step_vector")?)?;
    let local_origin = match &d[3] {
        Some(v) if !v.is_none() => Some(fixed::<3>(ctx, "local_origin", v)?),
        _ => None,
    };
    let local_rotation = match &d[4] {
        Some(v) if !v.is_none() => {
            let flat: Vec<f64> = if let Ok(a) = v.extract::<PyReadonlyArray2<'_, f64>>() {
                a.as_array().iter().copied().collect()
            } else {
                let rows: Vec<Vec<f64>> = v
                    .extract()
                    .map_err(|_| bad(ctx, "'local_rotation' must be a 3x3 matrix"))?;
                rows.concat()
            };
            if flat.len() != 9 {
                return Err(bad(ctx, "'local_rotation' must be a 3x3 matrix"));
            }
            Some(std::array::from_fn(|i| {
                std::array::from_fn(|j| flat[3 * i + j])
            }))
        }
        _ => None,
    };
    let values = if with_values {
        floats(ctx, "values", &k(5, "values")?)?
    } else {
        Vec::new()
    };
    if with_values && values.len() != nsteps.iter().product::<usize>() {
        return Err(bad(
            ctx,
            format!(
                "'values' has {} numbers; 'nsteps' needs {}",
                values.len(),
                nsteps.iter().product::<usize>()
            ),
        ));
    }
    Ok(GridField {
        origin,
        nsteps,
        step_vector,
        local_origin,
        local_rotation,
        values,
    })
}

/// Read a profile part.
fn parse_part(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<Profile1> {
    let dict = as_dict(ctx, v)?;
    let kind: String = need(ctx, "kind", &dict.get_item("kind")?)?
        .extract()
        .map_err(|_| bad(ctx, "'kind' must be text"))?;
    let allowed: &[&str] = match kind.as_str() {
        "ones" | "zeros" | "smooth_peak" => &["kind"],
        "cubic" => &["kind", "w", "lim", "min", "max", "value_points"],
        "composite" => &["kind", "positive", "negative"],
        other => return Err(bad(ctx, format!("unknown profile kind '{other}'"))),
    };
    let d = fields(ctx, dict, allowed)?;
    let k = |i: usize| need(ctx, allowed[i], &d[i]);
    Ok(match kind.as_str() {
        "ones" => Profile1::Ones,
        "zeros" => Profile1::Zeros,
        "smooth_peak" => Profile1::SmoothPeak,
        "cubic" => {
            let points: Vec<[f64; 2]> = k(5)?
                .extract()
                .map_err(|_| bad(ctx, "'value_points' must be a list of [x, y]"))?;
            Profile1::Cubic {
                w: fixed::<4>(ctx, "w", &k(1)?)?,
                lim: fixed::<2>(ctx, "lim", &k(2)?)?,
                min: float(ctx, "min", &k(3)?)?,
                max: float(ctx, "max", &k(4)?)?,
                value_points: points.iter().map(|p| (p[0], p[1])).collect(),
            }
        }
        _ => Profile1::Composite {
            positive: Box::new(parse_part(ctx, &k(1)?)?),
            negative: Box::new(parse_part(ctx, &k(2)?)?),
        },
    })
}

/// Read a region dict.
fn parse_region(ctx: &str, v: &Bound<'_, PyAny>, nfaults: usize, own: bool) -> PyResult<Region> {
    let dict = as_dict(ctx, v)?;
    let kind: String = need(ctx, "kind", &dict.get_item("kind")?)?
        .extract()
        .map_err(|_| bad(ctx, "'kind' must be text"))?;
    match kind.as_str() {
        "positive" | "negative" => {
            let d = fields(ctx, dict, &["kind", "fault", "vector", "point"])?;
            let opt = |i: usize, key: &str| match &d[i] {
                Some(v) if !v.is_none() => fixed::<3>(ctx, key, v).map(Some),
                _ => Ok(None),
            };
            Ok(Region::Sign {
                positive: kind == "positive",
                fault: index(ctx, "fault", &need(ctx, "fault", &d[1])?, nfaults)?,
                vector: opt(2, "vector")?,
                point: opt(3, "point")?,
            })
        }
        "unconformity" => {
            let d = fields(ctx, dict, &["kind", "field", "faults", "value", "sign"])?;
            Ok(Region::Unconformity {
                // A grid without 'values' is the own field of the feature: build.rs fills it.
                field: {
                    let g = need(ctx, "field", &d[1])?;
                    let has = as_dict(ctx, &g)?.contains("values")?;
                    if !has && !own {
                        return Err(bad(ctx, "the unconformity grid needs 'values'"));
                    }
                    parse_grid_with(ctx, &g, has)?
                },
                faults: indices(ctx, "faults", &need(ctx, "faults", &d[2])?, nfaults)?,
                value: float(ctx, "value", &need(ctx, "value", &d[3])?)?,
                sign: need(ctx, "sign", &d[4])?
                    .extract()
                    .map_err(|_| bad(ctx, "'sign' must be a bool"))?,
            })
        }
        other => Err(bad(ctx, format!("unknown region kind '{other}'"))),
    }
}

/// Read a fault dict. The frame is read as a list of 3 grids.
fn parse_fault(i: usize, v: &Bound<'_, PyAny>, nfaults: usize) -> PyResult<Fault> {
    let (shell, ctx, frame) = parse_shell(i, v, nfaults)?;
    let frame: Vec<Bound<'_, PyAny>> = frame
        .extract()
        .map_err(|_| bad(&ctx, "'frame' must be a list of 3 grids"))?;
    if frame.len() != 3 {
        return Err(bad(&ctx, "'frame' must be a list of 3 grids"));
    }
    let grid = |j: usize| parse_grid(&format!("{ctx} key 'frame'[{j}]"), &frame[j]);
    Ok(Fault {
        frame: [grid(0)?, grid(1)?, grid(2)?],
        cutters: shell.cutters,
        regions: shell.regions,
        profile: shell.profile,
        displacement: shell.displacement,
        steps: shell.steps,
    })
}

/// Read the parts of a fault dict that are not the frame. Return the shell (with index `i`),
/// the text for errors and the value of the key `frame`.
fn parse_shell<'py>(
    i: usize,
    v: &Bound<'py, PyAny>,
    nfaults: usize,
) -> PyResult<(FaultShell, String, Bound<'py, PyAny>)> {
    let probe = format!("faults[{i}]");
    let d = fields(
        &probe,
        as_dict(&probe, v)?,
        &[
            "name",
            "displacement",
            "steps",
            "frame",
            "cutters",
            "regions",
            "profile",
        ],
    )?;
    // The name is only for error messages.
    let name: String = match &d[0] {
        Some(n) => n
            .extract()
            .map_err(|_| bad(&probe, "'name' must be text"))?,
        None => String::new(),
    };
    let ctx = format!("fault {i} '{name}'");
    let k = |j: usize, key: &str| need(&ctx, key, &d[j]);
    let rctx = format!("{ctx} key 'regions'");
    let lists: Vec<Vec<Bound<'_, PyAny>>> = k(5, "regions")?
        .extract()
        .map_err(|_| bad(&rctx, "must be a list of 3 lists"))?;
    if lists.len() != 3 {
        return Err(bad(&rctx, "must be a list of 3 lists"));
    }
    let region = |j: usize| -> PyResult<Vec<Region>> {
        lists[j]
            .iter()
            .map(|r| parse_region(&rctx, r, nfaults, false))
            .collect()
    };
    let pctx = format!("{ctx} key 'profile'");
    let pd = fields(
        &pctx,
        as_dict(&pctx, &k(6, "profile")?)?,
        &["scale", "gx", "gy", "gz"],
    )?;
    let part = |j: usize, key: &str| parse_part(&pctx, &need(&pctx, key, &pd[j])?);
    let steps = k(2, "steps")?
        .extract::<usize>()
        .ok()
        .filter(|&s| s > 0)
        .ok_or_else(|| bad(&ctx, "'steps' must be a positive integer"))?;
    let shell = FaultShell {
        index: i,
        cutters: indices(&ctx, "cutters", &k(4, "cutters")?, nfaults)?,
        regions: [region(0)?, region(1)?, region(2)?],
        profile: Profile {
            scale: float(&pctx, "scale", &need(&pctx, "scale", &pd[0])?)?,
            gx: part(1, "gx")?,
            gy: part(2, "gy")?,
            gz: part(3, "gz")?,
        },
        displacement: float(&ctx, "displacement", &k(1, "displacement")?)?,
        steps,
    };
    let frame = k(3, "frame")?;
    Ok((shell, ctx, frame))
}

/// Read the spec of a fault chain.
fn parse_chain(spec: &Bound<'_, PyAny>) -> PyResult<FaultChain> {
    let d = fields(
        "spec",
        as_dict("spec", spec)?,
        &["version", "block", "faults"],
    )?;
    let version = need("spec", "version", &d[0])?
        .extract::<i64>()
        .map_err(|_| bad("spec", "'version' must be an integer"))?;
    if version != 1 {
        return Err(bad("spec", format!("unsupported version {version}; use 1")));
    }
    let bctx = "spec key 'block'";
    let b = fields(
        bctx,
        as_dict(bctx, &need("spec", "block", &d[1])?)?,
        &["side_epsilon", "extension", "exact", "limit", "step"],
    )?;
    let num = |i: usize, key: &str| float(bctx, key, &need(bctx, key, &b[i])?);
    let extension = match need(bctx, "extension", &b[1])?
        .extract::<String>()
        .as_deref()
    {
        Ok("smooth") => Extension::Smooth,
        Ok("mirror") => Extension::Mirror,
        _ => return Err(bad(bctx, "'extension' must be \"smooth\" or \"mirror\"")),
    };
    let block = BlockSettings {
        side_epsilon: num(0, "side_epsilon")?,
        extension,
        exact: num(2, "exact")?,
        limit: num(3, "limit")?,
        step: num(4, "step")?,
    };
    let items: Vec<Bound<'_, PyAny>> = need("spec", "faults", &d[2])?
        .extract()
        .map_err(|_| bad("spec", "'faults' must be a list"))?;
    let faults = items
        .iter()
        .enumerate()
        .map(|(i, f)| parse_fault(i, f, items.len()).map(std::sync::Arc::new))
        .collect::<PyResult<Vec<_>>>()?;
    Ok(FaultChain { faults, block })
}

/// Copy an (N, 3) float64 array.
fn read_points(points: &PyReadonlyArray2<'_, f64>) -> PyResult<Vec<[f64; 3]>> {
    if points.shape()[1] != 3 {
        return Err(PyValueError::new_err("'points' must have shape (N, 3)"));
    }
    Ok(points
        .as_array()
        .rows()
        .into_iter()
        .map(|r| [r[0], r[1], r[2]])
        .collect())
}

/// Run `work` without the GIL. A panic becomes `RuntimeError`, with no partial result.
fn guarded<T: Send>(py: Python<'_>, work: impl FnOnce() -> T + Send) -> PyResult<T> {
    py.detach(|| std::panic::catch_unwind(std::panic::AssertUnwindSafe(work)))
        .map_err(|e| {
            let msg = e
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| e.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown error".into());
            PyRuntimeError::new_err(format!("fault kernel error: {msg}"))
        })
}

fn rows_array<'py>(py: Python<'py>, rows: Vec<[f64; 3]>) -> PyResult<Bound<'py, PyAny>> {
    let n = rows.len();
    let flat: Vec<f64> = rows.into_iter().flatten().collect();
    Ok(PyArray1::from_vec(py, flat).reshape([n, 3])?.into_any())
}

/// One value for each fault.
fn per_fault<T: Copy>(name: &str, a: &[T], n: usize) -> PyResult<()> {
    if a.len() == n {
        Ok(())
    } else {
        Err(PyValueError::new_err(format!(
            "'{name}' needs {n} values (one for each fault), got {}",
            a.len()
        )))
    }
}

fn read_sides(sides: &PyReadonlyArray1<'_, i8>, n: usize) -> PyResult<Vec<Side>> {
    side_codes(&sides.as_array().to_vec(), n)
}

/// Read the side codes 2, 0, 1 and -1, one for each fault.
fn side_codes(s: &[i8], n: usize) -> PyResult<Vec<Side>> {
    per_fault("sides", s, n)?;
    s.iter()
        .map(|&v| match v {
            2 => Ok(Side::Free),
            0 => Ok(Side::Absent),
            1 => Ok(Side::Hanging),
            -1 => Ok(Side::Foot),
            other => Err(PyValueError::new_err(format!(
                "'sides' has value {other}; use 2, 0, 1 or -1"
            ))),
        })
        .collect()
}

fn read_restored(restored: &PyReadonlyArray1<'_, bool>, n: usize) -> PyResult<Vec<bool>> {
    let r = restored.as_array().to_vec();
    per_fault("restored", &r, n)?;
    Ok(r)
}

/// Fault indexes in the order of use. Each index must be less than `n`.
fn read_order(order: &PyReadonlyArray1<'_, i64>, n: usize) -> PyResult<Vec<usize>> {
    order
        .as_array()
        .iter()
        .map(|&i| {
            usize::try_from(i).ok().filter(|&i| i < n).ok_or_else(|| {
                PyValueError::new_err(format!("'order' has index {i}; the spec has {n} faults"))
            })
        })
        .collect()
}

/// A set of faults. It is read only after it is made.
#[pyclass(name = "FaultChain", frozen)]
struct PyFaultChain {
    inner: FaultChain,
}

#[pymethods]
impl PyFaultChain {
    /// Make a chain from a spec dict. A bad spec raises `ValueError`.
    #[new]
    fn new(spec: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(Self {
            inner: parse_chain(spec)?,
        })
    }

    /// Move the points through the faults in `order`. Return an (N, 3) array.
    #[allow(clippy::too_many_arguments)] // the Python signature is fixed by the plan
    fn restore<'py>(
        &self,
        py: Python<'py>,
        points: PyReadonlyArray2<'py, f64>,
        order: PyReadonlyArray1<'py, i64>,
        reverse: bool,
        sides: PyReadonlyArray1<'py, i8>,
        restored: PyReadonlyArray1<'py, bool>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyAny>> {
        let n = self.inner.faults.len();
        let pts = read_points(&points)?;
        let sides = read_sides(&sides, n)?;
        let restored = read_restored(&restored, n)?;
        let order = read_order(&order, n)?;
        let out = guarded(py, || {
            self.inner
                .restore_batch(&order, &pts, reverse, &sides, &restored, threads)
        })?;
        rows_array(py, out)
    }

    /// Return one frame coordinate of a fault at the points. Return an (N,) array.
    #[allow(clippy::too_many_arguments)] // the Python signature is fixed by the plan
    fn frame_value<'py>(
        &self,
        py: Python<'py>,
        fault: usize,
        coordinate: usize,
        points: PyReadonlyArray2<'py, f64>,
        sides: PyReadonlyArray1<'py, i8>,
        restored: PyReadonlyArray1<'py, bool>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let n = self.inner.faults.len();
        if fault >= n {
            return Err(PyValueError::new_err(format!(
                "'fault' is {fault}; the spec has {n} faults"
            )));
        }
        if coordinate >= 3 {
            return Err(PyValueError::new_err("'coordinate' must be 0, 1 or 2"));
        }
        let pts = read_points(&points)?;
        let sides = read_sides(&sides, n)?;
        let restored = read_restored(&restored, n)?;
        let out = guarded(py, || {
            self.inner
                .frame_value_batch(fault, coordinate, &pts, &sides, &restored, threads)
        })?;
        Ok(PyArray1::from_vec(py, out))
    }

    /// Return the gradient of the feature at the points and the count of points that
    /// straddle a fault. Return a tuple of an (N, 3) array and an int.
    #[allow(clippy::too_many_arguments)] // the Python signature is fixed by the plan
    fn feature_gradient<'py>(
        &self,
        py: Python<'py>,
        field: &Bound<'py, PyGridField>,
        points: PyReadonlyArray2<'py, f64>,
        order: PyReadonlyArray1<'py, i64>,
        sides: PyReadonlyArray1<'py, i8>,
        restored: PyReadonlyArray1<'py, bool>,
        jumping: PyReadonlyArray1<'py, bool>,
        scale: f64,
        threads: usize,
    ) -> PyResult<(Bound<'py, PyAny>, usize)> {
        let n = self.inner.faults.len();
        if !(scale.is_finite() && scale > 0.0) {
            return Err(PyValueError::new_err("'scale' must be finite and > 0"));
        }
        let pts = read_points(&points)?;
        let order = read_order(&order, n)?;
        let sides = read_sides(&sides, n)?;
        let restored = read_restored(&restored, n)?;
        let jumping = jumping.as_array().to_vec();
        per_fault("jumping", &jumping, n)?;
        let field = field.get();
        let (out, count) = guarded(py, || {
            crate::fault::gradient::feature_gradient_threads(
                &self.inner,
                &field.inner,
                &pts,
                &order,
                &sides,
                &restored,
                &jumping,
                scale,
                threads,
            )
        })?;
        Ok((rows_array(py, out)?, count))
    }
}

/// A scalar field on a regular grid. It is read only after it is made.
#[pyclass(name = "GridField", frozen)]
struct PyGridField {
    inner: GridField,
}

impl PyGridField {
    /// Apply `f` to each point. Use the pool with the feature `parallel`.
    fn map<T: Send>(
        &self,
        points: &[[f64; 3]],
        threads: usize,
        f: impl Fn(&GridField, [f64; 3]) -> T + Sync,
    ) -> Vec<T> {
        #[cfg(feature = "parallel")]
        {
            use rayon::prelude::*;
            crate::fault::pool::pool(threads)
                .install(|| points.par_iter().map(|&p| f(&self.inner, p)).collect())
        }
        #[cfg(not(feature = "parallel"))]
        {
            let _ = threads;
            points.iter().map(|&p| f(&self.inner, p)).collect()
        }
    }
}

#[pymethods]
impl PyGridField {
    /// Make a field from a grid dict. A bad spec raises `ValueError`.
    #[new]
    fn new(spec: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(Self {
            inner: parse_grid("spec", spec)?,
        })
    }

    /// Return the field values at the points. Return an (N,) array.
    fn values<'py>(
        &self,
        py: Python<'py>,
        points: PyReadonlyArray2<'py, f64>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = read_points(&points)?;
        let out = guarded(py, || self.map(&pts, threads, |g, p| g.value(p)))?;
        Ok(PyArray1::from_vec(py, out))
    }

    /// Return the field gradients at the points. Return an (N, 3) array.
    fn gradients<'py>(
        &self,
        py: Python<'py>,
        points: PyReadonlyArray2<'py, f64>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyAny>> {
        let pts = read_points(&points)?;
        let out = guarded(py, || self.map(&pts, threads, |g, p| g.gradient(p)))?;
        rows_array(py, out)
    }
}

/// Read a feature dict.
fn parse_feature(i: usize, v: &Bound<'_, PyAny>, nfaults: usize) -> PyResult<Feature> {
    let probe = format!("features[{i}]");
    let d = fields(
        &probe,
        as_dict(&probe, v)?,
        &["name", "field", "faults", "regions"],
    )?;
    let name: String = match &d[0] {
        Some(n) => n
            .extract()
            .map_err(|_| bad(&probe, "'name' must be text"))?,
        None => String::new(),
    };
    let ctx = format!("feature {i} '{name}'");
    let regions: Vec<Bound<'_, PyAny>> = need(&ctx, "regions", &d[3])?
        .extract()
        .map_err(|_| bad(&ctx, "'regions' must be a list"))?;
    Ok(Feature {
        name,
        field: parse_grid(&format!("{ctx} key 'field'"), &need(&ctx, "field", &d[1])?)?,
        order: indices(&ctx, "faults", &need(&ctx, "faults", &d[2])?, nfaults)?,
        regions: regions
            .iter()
            .map(|r| parse_region(&format!("{ctx} key 'regions'"), r, nfaults, false))
            .collect::<PyResult<_>>()?,
    })
}

/// Read the groups list.
fn parse_groups(v: &Bound<'_, PyAny>, nfeatures: usize) -> PyResult<Vec<Group>> {
    let items: Vec<Bound<'_, PyAny>> = v
        .extract()
        .map_err(|_| bad("spec", "'groups' must be a list"))?;
    items
        .iter()
        .enumerate()
        .map(|(i, g)| {
            let ctx = format!("groups[{i}]");
            let d = fields(&ctx, as_dict(&ctx, g)?, &["feature", "units"])?;
            let feature = match &d[0] {
                Some(f) if !f.is_none() => Some(index(&ctx, "feature", f, nfeatures)?),
                Some(_) => None,
                None => return Err(bad(&ctx, "missing key 'feature'")),
            };
            let rows: Vec<Vec<f64>> = need(&ctx, "units", &d[1])?
                .extract()
                .map_err(|_| bad(&ctx, "'units' must be a list of [min, max, id]"))?;
            let units = rows
                .iter()
                .map(|r| match r[..] {
                    [min, max, id] if id.fract() == 0.0 => Ok(Unit {
                        min,
                        max,
                        id: id as i64,
                    }),
                    _ => Err(bad(&ctx, "'units' must be a list of [min, max, id]")),
                })
                .collect::<PyResult<_>>()?;
            Ok(Group { feature, units })
        })
        .collect()
}

/// Read a bounds dict.
fn parse_bounds(v: &Bound<'_, PyAny>) -> PyResult<Bounds> {
    let ctx = "key 'bounds'";
    let d = fields(ctx, as_dict(ctx, v)?, &["origin", "maximum"])?;
    Ok(Bounds {
        origin: fixed::<3>(ctx, "origin", &need(ctx, "origin", &d[0])?)?,
        maximum: fixed::<3>(ctx, "maximum", &need(ctx, "maximum", &d[1])?)?,
    })
}

/// The entries of a changes dict by index, and the new count.
type Changes<'py> = (Vec<(usize, Bound<'py, PyAny>)>, usize);

/// Read the integer keys of a dict in increasing order. With `old` entries, a key
/// is a replace (below the count) or the next index (append); the new count is returned.
fn change_keys<'py>(ctx: &str, v: &Bound<'py, PyAny>, old: usize) -> PyResult<Changes<'py>> {
    let mut items: Vec<(usize, Bound<'py, PyAny>)> = as_dict(ctx, v)?
        .iter()
        .map(|(k, x)| {
            k.extract::<usize>()
                .map(|k| (k, x))
                .map_err(|_| bad(ctx, "keys must be integers"))
        })
        .collect::<PyResult<_>>()?;
    items.sort_by_key(|(k, _)| *k);
    let mut count = old;
    for (k, _) in &items {
        if *k == count {
            count += 1;
        } else if *k > count {
            return Err(bad(ctx, format!("index {k} is not the next index {count}")));
        }
    }
    Ok((items, count))
}

/// Replace or append the entries of `items` in `list`.
fn apply_changes<T: Clone>(list: &mut Vec<T>, items: Vec<(usize, T)>) {
    for (k, x) in items {
        if k < list.len() {
            list[k] = x;
        } else {
            list.push(x);
        }
    }
}

/// Read the spec of a model.
fn parse_model(spec: &Bound<'_, PyAny>) -> PyResult<Model> {
    let d = fields(
        "spec",
        as_dict("spec", spec)?,
        &["version", "block", "bounds", "faults", "features", "groups"],
    )?;
    let version = need("spec", "version", &d[0])?
        .extract::<i64>()
        .map_err(|_| bad("spec", "'version' must be an integer"))?;
    if version != 1 {
        return Err(bad("spec", format!("unsupported version {version}; use 1")));
    }
    let chain_spec = PyDict::new(spec.py());
    chain_spec.set_item("version", 1)?;
    chain_spec.set_item("block", need("spec", "block", &d[1])?)?;
    chain_spec.set_item("faults", need("spec", "faults", &d[3])?)?;
    let chain = parse_chain(chain_spec.as_any())?;
    let nfaults = chain.faults.len();
    let items: Vec<Bound<'_, PyAny>> = need("spec", "features", &d[4])?
        .extract()
        .map_err(|_| bad("spec", "'features' must be a list"))?;
    let features = items
        .iter()
        .enumerate()
        .map(|(i, f)| {
            if f.is_none() {
                Ok(None)
            } else {
                parse_feature(i, f, nfaults).map(|f| Some(Arc::new(f)))
            }
        })
        .collect::<PyResult<Vec<_>>>()?;
    Ok(Model {
        groups: Arc::new(parse_groups(
            &need("spec", "groups", &d[5])?,
            features.len(),
        )?),
        bounds: parse_bounds(&need("spec", "bounds", &d[2])?)?,
        chain,
        features,
    })
}

/// Make a new model from `old` and a changes dict.
fn update_model(old: &Model, changes: &Bound<'_, PyAny>) -> PyResult<Model> {
    let d = fields(
        "changes",
        as_dict("changes", changes)?,
        &["faults", "features", "groups", "bounds"],
    )?;
    let mut model = old.clone();
    let present = |i: usize| d[i].as_ref().filter(|v| !v.is_none());
    let fault_items = match present(0) {
        Some(v) => change_keys("changes key 'faults'", v, old.chain.faults.len())?,
        None => (Vec::new(), old.chain.faults.len()),
    };
    let feature_items = match present(1) {
        Some(v) => change_keys("changes key 'features'", v, old.features.len())?,
        None => (Vec::new(), old.features.len()),
    };
    let (nfaults, nfeatures) = (fault_items.1, feature_items.1);
    let faults = fault_items
        .0
        .iter()
        .map(|(k, f)| parse_fault(*k, f, nfaults).map(|f| (*k, Arc::new(f))))
        .collect::<PyResult<Vec<_>>>()?;
    apply_changes(&mut model.chain.faults, faults);
    let features = feature_items
        .0
        .iter()
        .map(|(k, f)| {
            let f = if f.is_none() {
                None
            } else {
                Some(Arc::new(parse_feature(*k, f, nfaults)?))
            };
            Ok((*k, f))
        })
        .collect::<PyResult<Vec<_>>>()?;
    apply_changes(&mut model.features, features);
    match present(2) {
        Some(v) => model.groups = Arc::new(parse_groups(v, nfeatures)?),
        None => {
            // Kept groups must name a feature that still exists.
            if model
                .groups
                .iter()
                .any(|g| g.feature.is_some_and(|f| f >= nfeatures))
            {
                return Err(bad(
                    "changes",
                    "a group names a feature that does not exist",
                ));
            }
        }
    }
    if let Some(v) = present(3) {
        model.bounds = parse_bounds(v)?;
    }
    Ok(model)
}

// Native build
// ---------------------------------------------------------------------------

/// Read a 2-D float64 table with `cols` columns.
fn table(ctx: &str, key: &str, v: &Bound<'_, PyAny>, cols: usize) -> PyResult<Table> {
    let a = v.extract::<PyReadonlyArray2<'_, f64>>().map_err(|_| {
        bad(
            ctx,
            format!("'{key}' must be a float64 array with 2 dimensions"),
        )
    })?;
    if a.shape()[1] != cols {
        return Err(bad(ctx, format!("'{key}' must have {cols} columns")));
    }
    Ok(Table {
        cols,
        values: a.as_array().iter().copied().collect(),
    })
}

/// Read a list or an int64 array of row indices.
fn row_list(ctx: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<Vec<usize>> {
    if let Ok(a) = v.extract::<PyReadonlyArray1<'_, i64>>() {
        return a
            .as_array()
            .iter()
            .map(|&i| usize::try_from(i).ok())
            .collect::<Option<_>>()
            .ok_or_else(|| bad(ctx, format!("'{key}' must have no negative index")));
    }
    v.extract::<Vec<usize>>()
        .map_err(|_| bad(ctx, format!("'{key}' must be a list of row indices")))
}

/// Read `{"rows": ..., "weights": ...}`.
fn parse_rows(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<Rows> {
    let d = fields(ctx, as_dict(ctx, v)?, &["rows", "weights"])?;
    Ok(Rows {
        rows: row_list(ctx, "rows", &need(ctx, "rows", &d[0])?)?,
        weights: floats(ctx, "weights", &need(ctx, "weights", &d[1])?)?,
    })
}

/// Read the solver settings dict. A key that is not known raises `ValueError`.
fn parse_settings(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<Settings> {
    let mut s = Settings::default();
    for (k, x) in as_dict(ctx, v)?.iter() {
        let key: String = k.extract().map_err(|_| bad(ctx, "keys must be text"))?;
        let uint = || {
            x.extract::<u64>()
                .map_err(|_| bad(ctx, format!("'{key}' must be a non-negative integer")))
        };
        match key.as_str() {
            "precision" => {
                s.precision = match x.extract::<String>().as_deref() {
                    Ok("f64") => Precision::F64,
                    Ok("f32") => Precision::F32,
                    _ => return Err(bad(ctx, "'precision' must be \"f64\" or \"f32\"")),
                }
            }
            "tol" => s.tol = float(ctx, &key, &x)?,
            "max_iter" => s.max_iter = uint()? as usize,
            "budget_bytes" => s.budget_bytes = if x.is_none() { None } else { Some(uint()?) },
            "rho" => s.rho = float(ctx, &key, &x)?,
            "inner_max_iter" => s.inner_max_iter = uint()? as usize,
            "inner_tol" => s.inner_tol = float(ctx, &key, &x)?,
            "admm_abs_tol" => s.admm_abs_tol = float(ctx, &key, &x)?,
            "admm_rel_tol" => s.admm_rel_tol = float(ctx, &key, &x)?,
            other => return Err(bad(ctx, format!("unknown setting '{other}'"))),
        }
    }
    Ok(s)
}

/// Read the solver inputs of a job (the result of `problem_inputs`).
fn parse_inputs(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<Inputs> {
    let ctx = &format!("{ctx} key 'inputs'");
    let d = fields(
        ctx,
        as_dict(ctx, v)?,
        &[
            "value",
            "gradient",
            "normal",
            "tangent",
            "interface",
            "value_bound",
            "pair_bound",
            "regularisation",
            "border",
            "directional",
            "ridge_factor",
            "settings",
        ],
    )?;
    let k = |i: usize, key: &str| need(ctx, key, &d[i]);
    let rows = |i: usize, key: &str| parse_rows(&format!("{ctx} key '{key}'"), &k(i, key)?);
    let interface = match &d[4] {
        Some(v) if !v.is_none() => {
            let c = &format!("{ctx} key 'interface'");
            let f = fields(c, as_dict(c, v)?, &["rows", "weight"])?;
            Some((
                row_list(c, "rows", &need(c, "rows", &f[0])?)?,
                float(c, "weight", &need(c, "weight", &f[1])?)?,
            ))
        }
        Some(_) => None,
        None => return Err(bad(ctx, "missing key 'interface'")),
    };
    let pc = &format!("{ctx} key 'pair_bound'");
    let pd = fields(
        pc,
        as_dict(pc, &k(6, "pair_bound")?)?,
        &["a", "b", "lower", "upper", "weights"],
    )?;
    let pf = |i: usize, key: &str| floats(pc, key, &need(pc, key, &pd[i])?);
    let pair_bound = Pairs {
        a: row_list(pc, "a", &need(pc, "a", &pd[0])?)?,
        b: row_list(pc, "b", &need(pc, "b", &pd[1])?)?,
        lower: pf(2, "lower")?,
        upper: pf(3, "upper")?,
        weights: pf(4, "weights")?,
    };
    let rc = &format!("{ctx} key 'regularisation'");
    let r = fields(
        rc,
        as_dict(rc, &k(7, "regularisation")?)?,
        &["dxx", "dyy", "dzz", "dxy", "dxz", "dyz"],
    )?;
    let rf = |i: usize, key: &str| float(rc, key, &need(rc, key, &r[i])?);
    let regularisation = RegularisationWeights {
        dxx: rf(0, "dxx")?,
        dyy: rf(1, "dyy")?,
        dzz: rf(2, "dzz")?,
        dxy: rf(3, "dxy")?,
        dxz: rf(4, "dxz")?,
        dyz: rf(5, "dyz")?,
    };
    let bc = &format!("{ctx} key 'border'");
    let b = fields(bc, as_dict(bc, &k(8, "border")?)?, &["dx", "dy", "dz"])?;
    let bf = |i: usize, key: &str| float(bc, key, &need(bc, key, &b[i])?);
    let border = BorderRegularisationWeights {
        dx: bf(0, "dx")?,
        dy: bf(1, "dy")?,
        dz: bf(2, "dz")?,
    };
    let dc = &format!("{ctx} key 'directional'");
    let items: Vec<Bound<'_, PyAny>> = k(9, "directional")?
        .extract()
        .map_err(|_| bad(dc, "must be a list"))?;
    let directional = items
        .iter()
        .map(|x| {
            let f = fields(dc, as_dict(dc, x)?, &["vectors", "weight"])?;
            Ok((
                floats(dc, "vectors", &need(dc, "vectors", &f[0])?)?,
                float(dc, "weight", &need(dc, "weight", &f[1])?)?,
            ))
        })
        .collect::<PyResult<_>>()?;
    let ridge_factor = match &d[10] {
        Some(v) if !v.is_none() => Some(float(ctx, "ridge_factor", v)?),
        Some(_) => None,
        None => return Err(bad(ctx, "missing key 'ridge_factor'")),
    };
    Ok(Inputs {
        value: rows(0, "value")?,
        gradient: rows(1, "gradient")?,
        normal: rows(2, "normal")?,
        tangent: rows(3, "tangent")?,
        interface,
        value_bound: rows(5, "value_bound")?,
        pair_bound,
        regularisation,
        border,
        directional,
        ridge_factor,
        settings: parse_settings(&format!("{ctx} key 'settings'"), &k(11, "settings")?)?,
    })
}

/// Read the 7 data tables of a job.
fn parse_data(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<Data> {
    let ctx = &format!("{ctx} key 'data'");
    let keys = [
        "value",
        "gradient",
        "normal",
        "tangent",
        "interface",
        "inequality",
        "inequality_pairs",
    ];
    let cols = [5, 7, 7, 7, 5, 5, 4];
    let d = fields(ctx, as_dict(ctx, v)?, &keys)?;
    let t = |i: usize| table(ctx, keys[i], &need(ctx, keys[i], &d[i])?, cols[i]);
    Ok(Data {
        value: t(0)?,
        gradient: t(1)?,
        normal: t(2)?,
        tangent: t(3)?,
        interface: t(4)?,
        inequality: t(5)?,
        inequality_pairs: t(6)?,
    })
}

/// Read an index of a feature or a fault.
fn plain_index(ctx: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<usize> {
    v.extract::<usize>()
        .map_err(|_| bad(ctx, format!("'{key}' must be a non-negative integer")))
}

/// Read a job target or a reference: `{"feature": i}` or `{"fault": k, "coordinate": c}`.
fn parse_target(ctx: &str, v: &Bound<'_, PyAny>) -> PyResult<Reference> {
    let d = fields(ctx, as_dict(ctx, v)?, &["feature", "fault", "coordinate"])?;
    match (&d[0], &d[1], &d[2]) {
        (Some(f), None, None) => Ok(Reference::Feature(plain_index(ctx, "feature", f)?)),
        (None, Some(f), Some(c)) => Ok(Reference::FaultMember {
            fault: plain_index(ctx, "fault", f)?,
            coordinate: plain_index(ctx, "coordinate", c)?,
        }),
        _ => Err(bad(ctx, "use 'feature', or 'fault' and 'coordinate'")),
    }
}

/// Read a (N, 3) array of points as a flat list of floats.
fn flat_points(ctx: &str, key: &str, v: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    Ok(table(ctx, key, v, 3)?.values)
}

/// Read one job dict.
fn parse_job(i: usize, v: &Bound<'_, PyAny>, nfaults: usize) -> PyResult<Job> {
    let probe = format!("jobs[{i}]");
    let d = fields(
        &probe,
        as_dict(&probe, v)?,
        &[
            "target",
            "name",
            "grid",
            "faults",
            "vector_faults",
            "data",
            "inputs",
            "orthogonal",
            "equality",
            "warm_start",
            "feature",
        ],
    )?;
    let name: String = need(&probe, "name", &d[1])?
        .extract()
        .map_err(|_| bad(&probe, "'name' must be text"))?;
    let ctx = format!("job {i} '{name}'");
    let k = |j: usize, key: &str| need(&ctx, key, &d[j]);
    let target = match parse_target(&format!("{ctx} key 'target'"), &k(0, "target")?)? {
        Reference::Feature(i) => Target::Feature(i),
        Reference::FaultMember { fault, coordinate } => Target::FaultMember { fault, coordinate },
    };
    let gf = parse_grid_with(&format!("{ctx} key 'grid'"), &k(2, "grid")?, false)?;
    let grid = Grid {
        origin: gf.origin,
        nsteps: gf.nsteps,
        step_vector: gf.step_vector,
        local_origin: gf.local_origin,
        local_rotation: gf.local_rotation,
    };
    let list = |j: usize, key: &str| -> PyResult<Vec<Bound<'_, PyAny>>> {
        k(j, key)?
            .extract()
            .map_err(|_| bad(&ctx, format!("'{key}' must be a list")))
    };
    let oc = format!("{ctx} key 'orthogonal'");
    let orthogonal = list(7, "orthogonal")?
        .iter()
        .map(|o| {
            let f = fields(
                &oc,
                as_dict(&oc, o)?,
                &["reference", "points", "weight", "scale"],
            )?;
            Ok(Orthogonal {
                reference: parse_target(&oc, &need(&oc, "reference", &f[0])?)?,
                points: flat_points(&oc, "points", &need(&oc, "points", &f[1])?)?,
                weight: float(&oc, "weight", &need(&oc, "weight", &f[2])?)?,
                scale: float(&oc, "scale", &need(&oc, "scale", &f[3])?)?,
            })
        })
        .collect::<PyResult<_>>()?;
    let ec = format!("{ctx} key 'equality'");
    let equality = list(8, "equality")?
        .iter()
        .map(|e| {
            let f = fields(
                &ec,
                as_dict(&ec, e)?,
                &["host", "scale", "weight", "surface_points"],
            )?;
            let pts = flat_points(&ec, "surface_points", &need(&ec, "surface_points", &f[3])?)?;
            Ok(Equality {
                host: plain_index(&ec, "host", &need(&ec, "host", &f[0])?)?,
                scale: float(&ec, "scale", &need(&ec, "scale", &f[1])?)?,
                weight: float(&ec, "weight", &need(&ec, "weight", &f[2])?)?,
                surface_points: pts.as_chunks::<3>().0.to_vec(),
            })
        })
        .collect::<PyResult<_>>()?;
    let feature = match &d[10] {
        Some(f) if !f.is_none() => {
            let c = format!("{ctx} key 'feature'");
            let f = fields(&c, as_dict(&c, f)?, &["faults", "regions"])?;
            let regions: Vec<Bound<'_, PyAny>> = need(&c, "regions", &f[1])?
                .extract()
                .map_err(|_| bad(&c, "'regions' must be a list"))?;
            Some(FeatureShell {
                order: indices(&c, "faults", &need(&c, "faults", &f[0])?, nfaults)?,
                regions: regions
                    .iter()
                    .map(|r| parse_region(&c, r, nfaults, true))
                    .collect::<PyResult<_>>()?,
            })
        }
        _ => None,
    };
    Ok(Job {
        target,
        name,
        grid,
        order: indices(&ctx, "faults", &k(3, "faults")?, nfaults)?,
        vector_order: indices(&ctx, "vector_faults", &k(4, "vector_faults")?, nfaults)?,
        data: parse_data(&ctx, &k(5, "data")?)?,
        inputs: parse_inputs(&ctx, &k(6, "inputs")?)?,
        orthogonal,
        equality,
        warm_start: k(9, "warm_start")?
            .extract()
            .map_err(|_| bad(&ctx, "'warm_start' must be a bool"))?,
        feature,
    })
}

/// Make a float64 (n, cols) array from a table.
fn table_array<'py>(py: Python<'py>, t: Table, cols: usize) -> PyResult<Bound<'py, PyAny>> {
    let n = t.values.len().checked_div(cols).unwrap_or(0);
    Ok(PyArray1::from_vec(py, t.values)
        .reshape([n, cols])?
        .into_any())
}

/// Make the report dict of one job.
fn report_dict<'py>(py: Python<'py>, r: BuildReport) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    let target = PyDict::new(py);
    match r.target {
        Target::Feature(i) => target.set_item("feature", i)?,
        Target::FaultMember { fault, coordinate } => {
            target.set_item("fault", fault)?;
            target.set_item("coordinate", coordinate)?;
        }
    }
    d.set_item("target", target)?;
    d.set_item("name", r.name)?;
    d.set_item("converged", r.converged)?;
    d.set_item("iterations", r.iterations)?;
    d.set_item("residual", r.residual)?;
    d.set_item("warm_start", r.warm_start)?;
    d.set_item("seconds", r.seconds)?;
    d.set_item("warnings", r.warnings)?;
    let excluded = PyDict::new(py);
    for (name, n) in r.excluded {
        excluded.set_item(name, n)?;
    }
    d.set_item("excluded", excluded)?;
    let data = PyDict::new(py);
    let x = r.data;
    for (key, t) in [
        ("value", x.value),
        ("gradient", x.gradient),
        ("normal", x.normal),
        ("tangent", x.tangent),
        ("interface", x.interface),
        ("inequality", x.inequality),
        ("inequality_pairs", x.inequality_pairs),
    ] {
        let cols = t.cols;
        data.set_item(key, table_array(py, t, cols)?)?;
    }
    d.set_item("data", data)?;
    d.set_item("values", PyArray1::from_vec(py, r.values))?;
    Ok(d)
}

/// Make the Python error of a failed build. The text names the job.
fn build_error(e: NativeBuildError) -> PyErr {
    match e {
        NativeBuildError::Cycle(names) => PyValueError::new_err(format!(
            "dependency cycle between jobs: {}",
            names.join(", ")
        )),
        NativeBuildError::Invalid { job, reason } => {
            PyValueError::new_err(format!("job '{job}': {reason}"))
        }
        NativeBuildError::Solve { job, reason } => {
            PyRuntimeError::new_err(format!("job '{job}': {reason}"))
        }
    }
}

/// Apply `f` to each point. Use the pool with the feature `parallel` for a large batch.
fn par_map<T: Send>(
    points: &[[f64; 3]],
    threads: usize,
    f: impl Fn([f64; 3]) -> T + Sync + Send,
) -> Vec<T> {
    #[cfg(feature = "parallel")]
    if points.len() >= crate::model::PAR_MIN_POINTS {
        use rayon::prelude::*;
        return crate::fault::pool::pool(threads)
            .install(|| points.par_iter().map(|&p| f(p)).collect());
    }
    let _ = threads;
    points.iter().map(|&p| f(p)).collect()
}

/// A snapshot of a model for native evaluation. It is read only after it is made.
#[pyclass(name = "NativeModel", frozen)]
struct PyNativeModel {
    inner: Model,
}

impl PyNativeModel {
    /// The feature at `index`, or an error text.
    fn feature_of(&self, index: usize) -> Result<&Feature, String> {
        match self.inner.features.get(index) {
            Some(Some(f)) => Ok(f),
            Some(None) => Err(format!("feature {index} is not supported")),
            None => Err(format!("feature index {index} is out of range")),
        }
    }

    /// The sides and the restored flags of a call. `None`: free and not restored.
    fn state(
        &self,
        sides: Option<Vec<i8>>,
        restored: Option<Vec<bool>>,
    ) -> PyResult<Option<(Vec<Side>, Vec<bool>)>> {
        if sides.is_none() && restored.is_none() {
            return Ok(None);
        }
        let n = self.inner.chain.faults.len();
        let sides = match sides {
            Some(s) => side_codes(&s, n)?,
            None => vec![Side::Free; n],
        };
        let restored = restored.unwrap_or_else(|| vec![false; n]);
        per_fault("restored", &restored, n)?;
        Ok(Some((sides, restored)))
    }
}

#[pymethods]
impl PyNativeModel {
    /// Make a model from a spec dict. A bad spec raises `ValueError`.
    #[new]
    fn new(spec: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(Self {
            inner: parse_model(spec)?,
        })
    }

    /// Return a new model with the changes. This model does not change.
    fn updated(&self, changes: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(Self {
            inner: update_model(&self.inner, changes)?,
        })
    }

    /// The count of faults.
    #[getter]
    fn fault_count(&self) -> usize {
        self.inner.chain.faults.len()
    }

    /// The count of feature entries.
    #[getter]
    fn feature_count(&self) -> usize {
        self.inner.features.len()
    }

    /// Return the values of a feature at the points. Return an (N,) array.
    ///
    /// `sides` (codes 2, 0, 1, -1) and `restored` have one value for each fault.
    /// `None` means free and not restored.
    #[pyo3(signature = (feature, points, threads, sides=None, restored=None))]
    fn feature_values<'py>(
        &self,
        py: Python<'py>,
        feature: usize,
        points: PyReadonlyArray2<'py, f64>,
        threads: usize,
        sides: Option<Vec<i8>>,
        restored: Option<Vec<bool>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let pts = read_points(&points)?;
        let state = self.state(sides, restored)?;
        let out = guarded(py, || match &state {
            None => self.inner.feature_values(feature, &pts, threads),
            Some((sides, restored)) => {
                let f = self.feature_of(feature)?;
                Ok(par_map(&pts, threads, |p| {
                    self.inner.feature_value(f, p, sides, restored)
                }))
            }
        })?
        .map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_vec(py, out))
    }

    /// Return the gradients of a feature at the points and the count of points that
    /// straddle a fault. Return a tuple of an (N, 3) array and an int.
    ///
    /// `sides` and `restored` are as in `feature_values`.
    #[pyo3(signature = (feature, points, scale, threads, sides=None, restored=None))]
    fn feature_gradients<'py>(
        &self,
        feature: usize,
        points: PyReadonlyArray2<'py, f64>,
        scale: f64,
        threads: usize,
        sides: Option<Vec<i8>>,
        restored: Option<Vec<bool>>,
    ) -> PyResult<(Bound<'py, PyAny>, usize)> {
        let py = points.py();
        if !(scale.is_finite() && scale > 0.0) {
            return Err(PyValueError::new_err("'scale' must be finite and > 0"));
        }
        let pts = read_points(&points)?;
        let state = self.state(sides, restored)?;
        let (out, count) = guarded(py, || match &state {
            None => self.inner.feature_gradients(feature, &pts, scale, threads),
            Some((sides, restored)) => {
                let f = self.feature_of(feature)?;
                let jumping: Vec<bool> = (0..self.inner.chain.faults.len())
                    // A fault that the block names or the call restored has no jump.
                    .map(|i| f.order.contains(&i) && !restored[i] && sides[i] == Side::Free)
                    .collect();
                // Python takes the analytic gradient when the call restored every fault.
                let (mut grads, count) = if f.order.iter().all(|&i| restored[i]) {
                    let moved = self
                        .inner
                        .chain
                        .restore_batch(&f.order, &pts, false, sides, restored, threads);
                    (par_map(&moved, threads, |p| f.field.gradient(p)), 0)
                } else {
                    crate::fault::gradient::feature_gradient_threads(
                        &self.inner.chain,
                        &f.field,
                        &pts,
                        &f.order,
                        sides,
                        restored,
                        &jumping,
                        scale,
                        threads,
                    )
                };
                for (g, &p) in grads.iter_mut().zip(&pts) {
                    let inside = f
                        .regions
                        .iter()
                        .all(|r| r.contains(&self.inner.chain, p, sides, restored));
                    if !inside {
                        *g = [f64::NAN; 3];
                    }
                }
                Ok((grads, count))
            }
        })?
        .map_err(PyValueError::new_err)?;
        Ok((rows_array(py, out)?, count))
    }

    /// Move the points through the faults in `order`. Return an (N, 3) array.
    ///
    /// `sides` and `restored` have one value for each fault.
    fn restore<'py>(
        &self,
        order: Vec<i64>,
        points: PyReadonlyArray2<'py, f64>,
        reverse: bool,
        sides: Vec<i8>,
        restored: Vec<bool>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyAny>> {
        let py = points.py();
        let n = self.inner.chain.faults.len();
        let pts = read_points(&points)?;
        let sides = side_codes(&sides, n)?;
        per_fault("restored", &restored, n)?;
        let order = order
            .iter()
            .map(|&i| {
                usize::try_from(i).ok().filter(|&i| i < n).ok_or_else(|| {
                    PyValueError::new_err(format!(
                        "'order' has index {i}; the model has {n} faults"
                    ))
                })
            })
            .collect::<PyResult<Vec<_>>>()?;
        let out = guarded(py, || {
            self.inner
                .chain
                .restore_batch(&order, &pts, reverse, &sides, &restored, threads)
        })?;
        rows_array(py, out)
    }

    /// Build the jobs in dependency order. Return a new model and one report dict for each
    /// job. This model does not change. A bad job raises `ValueError`; a solver error
    /// raises `RuntimeError`.
    ///
    /// A fault dict is a 007 fault dict with `"frame": None`. Its model index is the key
    /// `index`; without the key, the position in the sorted fault targets of the jobs.
    fn build_features<'py>(
        &self,
        py: Python<'py>,
        jobs: Vec<Bound<'py, PyAny>>,
        faults: Vec<Bound<'py, PyAny>>,
        threads: usize,
    ) -> PyResult<(Self, Bound<'py, PyList>)> {
        // The fault indices of the jobs, for shells with no `index` key.
        let mut targets: Vec<usize> = jobs
            .iter()
            .filter_map(|j| {
                let t = j.cast::<PyDict>().ok()?.get_item("target").ok()??;
                t.cast::<PyDict>()
                    .ok()?
                    .get_item("fault")
                    .ok()??
                    .extract()
                    .ok()
            })
            .collect();
        targets.sort_unstable();
        targets.dedup();
        let mut indexes = Vec::with_capacity(faults.len());
        let mut plain = Vec::with_capacity(faults.len());
        for (i, f) in faults.iter().enumerate() {
            // Take the key out of a copy: the fault parser has a closed key set.
            let copy = as_dict("faults", f)?.copy()?;
            let index = match copy.get_item("index")? {
                Some(v) => {
                    copy.del_item("index")?;
                    plain_index(&format!("faults[{i}]"), "index", &v)?
                }
                None => *targets.get(i).ok_or_else(|| {
                    bad(&format!("faults[{i}]"), "has no fault target in the jobs")
                })?,
            };
            indexes.push(index);
            plain.push(copy);
        }
        let nfaults = self
            .inner
            .chain
            .faults
            .len()
            .max(indexes.iter().map(|i| i + 1).max().unwrap_or(0));
        let mut shells = Vec::with_capacity(faults.len());
        for (i, f) in plain.iter().enumerate() {
            let (mut shell, ctx, frame) = parse_shell(i, f, nfaults)?;
            if !frame.is_none() {
                return Err(bad(&ctx, "'frame' must be None"));
            }
            shell.index = indexes[i];
            shells.push(shell);
        }
        let jobs = jobs
            .iter()
            .enumerate()
            .map(|(i, j)| parse_job(i, j, nfaults))
            .collect::<PyResult<Vec<_>>>()?;
        let (model, reports) = guarded(py, || self.inner.build_features(jobs, shells, threads))?
            .map_err(build_error)?;
        let list = PyList::empty(py);
        for r in reports {
            list.append(report_dict(py, r)?)?;
        }
        Ok((Self { inner: model }, list))
    }

    /// Return the unit id at each point, -1 if none. Return an (N,) int64 array.
    fn model_ids<'py>(
        &self,
        py: Python<'py>,
        points: PyReadonlyArray2<'py, f64>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyArray1<i64>>> {
        let pts = read_points(&points)?;
        let out =
            guarded(py, || self.inner.model_ids(&pts, threads))?.map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_vec(py, out))
    }

    /// Return the gradient of the model at the points. Return an (N, 3) array.
    fn model_gradients<'py>(
        &self,
        py: Python<'py>,
        points: PyReadonlyArray2<'py, f64>,
        scale: f64,
        threads: usize,
    ) -> PyResult<Bound<'py, PyAny>> {
        if !(scale.is_finite() && scale > 0.0) {
            return Err(PyValueError::new_err("'scale' must be finite and > 0"));
        }
        let pts = read_points(&points)?;
        let out = guarded(py, || self.inner.model_gradients(&pts, scale, threads))?
            .map_err(PyValueError::new_err)?;
        rows_array(py, out)
    }
}

#[pymodule]
fn loop_model_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyFaultChain>()?;
    m.add_class::<PyGridField>()?;
    m.add_class::<PyNativeModel>()?;
    m.add("NATIVE_MODEL_VERSION", 2)?;
    m.add("FAULT_KERNEL_VERSION", 1)?;
    Ok(())
}
