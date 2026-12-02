//! the residual-target termination a case file asks for.
//!
//! the case schema accepts `time.residual_target` on its own as a
//! termination criterion, and the format docs promise an early stop
//! once the residual drops below it. the 1d solver has honoured that
//! since it shipped; the 2d and 3d lanes had only ever stopped on the
//! stop time and the step cap.
//!
//! the residual itself is the largest absolute change the step made to
//! the conserved field, per field, in the same units the 1d solver
//! uses: the 1d march reports the biggest change one step made to any
//! cell's density, momentum or energy, and a case declares convergence
//! by setting a target below that number.
//!
//! the trackers here hold the one piece of state a march needs to
//! answer that promise: the residual of the last step, and whether it
//! met the target.

use crate::state2d::ConservedState2d;
use crate::state3d::ConservedState3d;

/// tracks the residual a march measures and decides when the case's
/// `time.residual_target` has been met.
#[derive(Debug, Clone)]
pub struct Convergence {
    /// the target the case set, when it set one.
    target: Option<f64>,
    /// the residual of the last step.
    pub last_residual: f64,
    /// whether the last residual met the target.
    pub converged: bool,
}

impl Convergence {
    /// a tracker for the case's target.
    pub fn new(target: Option<f64>) -> Self {
        Self {
            target,
            last_residual: f64::INFINITY,
            converged: false,
        }
    }

    /// whether the case asked for a residual at all.
    ///
    /// a march that gets a false here never has to measure one, so it
    /// pays nothing for the feature.
    pub fn wanted(&self) -> bool {
        self.target.is_some()
    }

    /// whether the march should take another step.
    ///
    /// the stop time and the step cap end the march when they are
    /// reached, and the residual target ends it early. a limit the
    /// case did not set does not apply: a `final_time` of zero leaves
    /// the stop time open, so a case can run on the residual alone.
    pub fn keep_going(&self, t: f64, t_end: Option<f64>, steps: usize, max_steps: usize) -> bool {
        if steps >= max_steps {
            return false;
        }
        if let Some(end) = t_end {
            if t >= end {
                return false;
            }
        }
        match self.target {
            Some(target) => self.last_residual > target,
            None => true,
        }
    }

    /// record the residual a step produced, and report whether it met
    /// the target.
    pub fn record(&mut self, residual: f64) -> bool {
        self.last_residual = residual;
        self.converged = self.target.is_some_and(|target| residual <= target);
        self.converged
    }
}

/// watches a 2d march for the case's residual target.
///
/// the tracker keeps the field the last step started from, so the
/// residual is the change that step made. it only keeps a copy when
/// the case asked for a residual, so a march that does not use the
/// feature pays nothing for it.
#[derive(Debug, Clone)]
pub struct Convergence2d {
    /// the target, the last residual and the convergence verdict.
    conv: Convergence,
    /// the field the last step started from.
    before: Option<ConservedState2d>,
}

impl Convergence2d {
    /// a watcher for the case's target.
    pub fn new(target: Option<f64>) -> Self {
        Self {
            conv: Convergence::new(target),
            before: None,
        }
    }

    /// whether the case asked for a residual.
    pub fn wanted(&self) -> bool {
        self.conv.wanted()
    }

    /// whether the march should take another step.
    pub fn keep_going(&self, t: f64, t_end: Option<f64>, steps: usize, max_steps: usize) -> bool {
        self.conv.keep_going(t, t_end, steps, max_steps)
    }

    /// keep the field the step is about to start from.
    pub fn snapshot(&mut self, state: &ConservedState2d) {
        if self.conv.wanted() {
            self.before = Some(state.clone());
        }
    }

    /// measure the change the step made, and report whether it met the
    /// target.
    pub fn measure(&mut self, state: &ConservedState2d) -> bool {
        if !self.conv.wanted() {
            return false;
        }
        let residual = match &self.before {
            Some(before) => crate::state2d::state_change2d(before, state),
            None => f64::INFINITY,
        };
        self.conv.record(residual)
    }

    /// the residual of the last step.
    pub fn last_residual(&self) -> f64 {
        self.conv.last_residual
    }

    /// whether the last step met the target.
    pub fn converged(&self) -> bool {
        self.conv.converged
    }
}

/// watches a 3d march for the case's residual target.
#[derive(Debug, Clone)]
pub struct Convergence3d {
    /// the target, the last residual and the convergence verdict.
    conv: Convergence,
    /// the field the last step started from.
    before: Option<ConservedState3d>,
}

impl Convergence3d {
    /// a watcher for the case's target.
    pub fn new(target: Option<f64>) -> Self {
        Self {
            conv: Convergence::new(target),
            before: None,
        }
    }

    /// whether the case asked for a residual.
    pub fn wanted(&self) -> bool {
        self.conv.wanted()
    }

    /// whether the march should take another step.
    pub fn keep_going(&self, t: f64, t_end: Option<f64>, steps: usize, max_steps: usize) -> bool {
        self.conv.keep_going(t, t_end, steps, max_steps)
    }

    /// keep the field the step is about to start from.
    pub fn snapshot(&mut self, state: &ConservedState3d) {
        if self.conv.wanted() {
            self.before = Some(state.clone());
        }
    }

    /// measure the change the step made, and report whether it met the
    /// target.
    pub fn measure(&mut self, state: &ConservedState3d) -> bool {
        if !self.conv.wanted() {
            return false;
        }
        let residual = match &self.before {
            Some(before) => crate::state3d::state_change3d(before, state),
            None => f64::INFINITY,
        };
        self.conv.record(residual)
    }

    /// the residual of the last step.
    pub fn last_residual(&self) -> f64 {
        self.conv.last_residual
    }

    /// whether the last step met the target.
    pub fn converged(&self) -> bool {
        self.conv.converged
    }
}
