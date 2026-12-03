//! Native model evaluation for LoopStructural: fault restoration, field values and gradients.

pub mod fault;
pub mod model;

#[cfg(feature = "python")]
mod python;
