//! the termination a case file asks for.
//!
//! the case schema accepts `time.residual_target` on its own as a
//! termination criterion, and the format docs promise an early stop
//! once the residual drops below it. the 1d solver has honoured that
//! since it shipped; the 2d and 3d lanes had only ever stopped on the
//! stop time and the step cap.
//!
//! the rules here are the ones the 1d solver already follows:
//!
//! - the stop time ends the march when the march reaches it.
//! - the step cap ends the march when the march reaches it.
//! - the residual target ends the march early, and on its own when the
//!   case set no stop time. a `final_time` of zero means the case did
//!   not set one, which is why the schema accepts a residual target
//!   without a stop time.
//!
//! the residual is the largest absolute change the step made to the
//! conserved field, per field, in the same units the 1d solver uses.

use nufor_config::CaseConfig;
use nufor_core::convergence::{Convergence2d, Convergence3d};
use nufor_core::{ConservedState2d, ConservedState3d};

/// the stop conditions a case file asks for, and the residual its march
/// measured against them.
pub struct Termination2d {
    /// the residual tracker.
    conv: Convergence2d,
    /// the stop time, when the case set one.
    stop_time: Option<f64>,
    /// the step cap.
    max_steps: usize,
}

impl Termination2d {
    /// the limits a case file asks for.
    pub fn from_case(cfg: &CaseConfig, max_steps: usize) -> Self {
        Self {
            conv: Convergence2d::new(cfg.time.residual_target),
            stop_time: stop_time(cfg),
            max_steps,
        }
    }

    /// whether the case asked for a residual.
    pub fn wanted(&self) -> bool {
        self.conv.wanted()
    }

    /// whether the march should take another step.
    pub fn keep_going(&self, t: f64, steps: usize) -> bool {
        self.conv
            .keep_going(t, self.stop_time, steps, self.max_steps)
    }

    /// keep the field the step is about to start from.
    pub fn snapshot(&mut self, state: &ConservedState2d) {
        self.conv.snapshot(state);
    }

    /// measure the change the step made, and report whether it met the
    /// target.
    pub fn measure(&mut self, state: &ConservedState2d) {
        self.conv.measure(state);
    }

    /// whether the last step met the target.
    pub fn converged(&self) -> bool {
        self.conv.converged()
    }

    /// the residual of the last step.
    pub fn residual(&self) -> f64 {
        self.conv.last_residual()
    }
}

/// the stop conditions a case file asks for, and the residual its march
/// measured against them.
pub struct Termination3d {
    /// the residual tracker.
    conv: Convergence3d,
    /// the stop time, when the case set one.
    stop_time: Option<f64>,
    /// the step cap.
    max_steps: usize,
}

impl Termination3d {
    /// the limits a case file asks for.
    pub fn from_case(cfg: &CaseConfig, max_steps: usize) -> Self {
        Self {
            conv: Convergence3d::new(cfg.time.residual_target),
            stop_time: stop_time(cfg),
            max_steps,
        }
    }

    /// whether the case asked for a residual.
    pub fn wanted(&self) -> bool {
        self.conv.wanted()
    }

    /// whether the march should take another step.
    pub fn keep_going(&self, t: f64, steps: usize) -> bool {
        self.conv
            .keep_going(t, self.stop_time, steps, self.max_steps)
    }

    /// keep the field the step is about to start from.
    pub fn snapshot(&mut self, state: &ConservedState3d) {
        self.conv.snapshot(state);
    }

    /// measure the change the step made, and report whether it met the
    /// target.
    pub fn measure(&mut self, state: &ConservedState3d) {
        self.conv.measure(state);
    }

    /// whether the last step met the target.
    pub fn converged(&self) -> bool {
        self.conv.converged()
    }

    /// the residual of the last step.
    pub fn residual(&self) -> f64 {
        self.conv.last_residual()
    }
}

/// the stop time a case set, when it set one.
///
/// a `final_time` of zero is the schema's default for "no stop time":
/// the validator accepts a case that carries only a step cap or only a
/// residual target, and such a case has to run on that criterion alone.
pub fn stop_time(cfg: &CaseConfig) -> Option<f64> {
    (cfg.time.final_time > 0.0).then_some(cfg.time.final_time)
}
