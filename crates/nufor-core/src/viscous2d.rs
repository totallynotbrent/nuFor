//! 2d viscous navier-stokes terms layered on the euler update.
//!
//! the viscous flux is the diffusive counterpart of the euler flux: shear
//! stresses from velocity gradients and heat conduction from temperature
//! gradients. mu is the dynamic viscosity, pr the prandtl number linking
//! conduction to viscosity, and gamma sets the specific-heat factor in the
//! conductivity. a sutherland helper provides the temperature-dependent law.

use crate::eos2d::eos_pressure2d;
use crate::error::Error;
use crate::grid2d::Grid2d;
use crate::solver2d::Boundaries2d;
use crate::state2d::{cons_to_prim2d, ConservedState2d};
use crate::thermo::ThermoModel;

/// sutherland's law: viscosity rising with temperature, referenced at (mu0, t0).
pub fn sutherland_mu(mu0: f64, t: f64, t0: f64, s: f64) -> f64 {
    mu0 * (t / t0).powf(1.5) * (t0 + s) / (t + s)
}

/// the conduction coefficient the conductor pairs with the viscosity:
/// cp/pr for the dimensional equilibrium-air closure, the r-free form
/// for the perfect-gas closure. the wall-flux estimator reads it from
/// here so a reported flux cannot use a different one than the march.
pub(crate) fn conduction_coeff(
    closure: Option<crate::thermo::ThermoModel>,
    gamma: f64,
    pr: f64,
) -> f64 {
    match closure {
        Some(crate::thermo::ThermoModel::EqAir { r_gas }) => gamma * r_gas / ((gamma - 1.0) * pr),
        _ => gamma / ((gamma - 1.0) * pr),
    }
}

/// mirror the interior field with one ghost layer so centred differences work.
pub(crate) fn pad2d(f: &[f64], nx: usize, ny: usize) -> Vec<f64> {
    let w = nx + 2;
    let mut out = vec![0.0; w * (ny + 2)];
    for j in 0..ny {
        for i in 0..nx {
            out[(j + 1) * w + (i + 1)] = f[j * nx + i];
        }
    }
    for j in 0..ny {
        out[(j + 1) * w] = out[(j + 1) * w + 1];
        out[(j + 1) * w + nx + 1] = out[(j + 1) * w + nx];
    }
    for i in 0..w {
        out[i] = out[i + w];
        out[(ny + 1) * w + i] = out[ny * w + i];
    }
    out
}

/// the velocity pad: at a no-slip wall the ghost mirrors with a sign flip
/// (u_ghost = -u_cell), the reflection that makes the centred gradient at
/// the wall cell see the true wall shear; open sides copy; a profile inflow
/// side carries the profile's value at the ghost center so the centred
/// gradient sees the true incoming shear. `component` is 0 for u, 1 for v.
pub(crate) fn pad2d_vel(
    f: &[f64],
    nx: usize,
    ny: usize,
    bc: &Boundaries2d,
    centers_y: &[f64],
    component: usize,
) -> Vec<f64> {
    let w = nx + 2;
    let mut out = pad2d(f, nx, ny);
    let flip_s = matches!(bc.south, crate::solver2d::Bc2d::NoSlipWall);
    let flip_n = matches!(bc.north, crate::solver2d::Bc2d::NoSlipWall);
    if flip_s {
        for i in 0..w {
            out[i] = -out[i + w];
        }
    }
    if flip_n {
        for i in 0..w {
            out[(ny + 1) * w + i] = -out[ny * w + i];
        }
    }
    // a profile inflow prescribes the ghost velocity at the side; rho and p
    // ghosts already copy (the profile holds freestream density/pressure).
    for (side, ghost_col) in [(&bc.west, 0usize), (&bc.east, nx + 1)] {
        if let crate::solver2d::Bc2d::ProfileInflow { profile, .. } = side {
            for j in 0..ny {
                let (pu, pv) = profile.at(centers_y[j]);
                out[(j + 1) * w + ghost_col] = if component == 0 { pu } else { pv };
            }
        }
    }
    out
}

/// face-averaged primitives and their gradients on the face between two cells.
pub(crate) struct FaceGrad {
    pub(crate) u: f64,
    pub(crate) v: f64,
    gux: f64,
    guy: f64,
    gvx: f64,
    gvy: f64,
    gtx: f64,
    gty: f64,
}

/// average the cell-centred gradients of a and b onto their shared face.
fn face_grad(ga: &Grads, gb: &Grads, ua: f64, ub: f64, va: f64, vb: f64) -> FaceGrad {
    FaceGrad {
        u: 0.5 * (ua + ub),
        v: 0.5 * (va + vb),
        gux: 0.5 * (ga.ux + gb.ux),
        guy: 0.5 * (ga.uy + gb.uy),
        gvx: 0.5 * (ga.vx + gb.vx),
        gvy: 0.5 * (ga.vy + gb.vy),
        gtx: 0.5 * (ga.tx + gb.tx),
        gty: 0.5 * (ga.ty + gb.ty),
    }
}

/// the face state on true positions: values and gradients are linearly
/// interpolated from the two cell centers to the actual face position; on
/// uniform spacing the face sits midway, so this is the plain average.
/// `pos` carries the two cell centers and the face position.
pub(crate) fn face_grad_interp(
    ga: &Grads,
    gb: &Grads,
    ua: f64,
    ub: f64,
    va: f64,
    vb: f64,
    pos: (f64, f64, f64),
) -> FaceGrad {
    let (ca, cb, face) = pos;
    if (cb - ca).abs() < 1e-14 {
        return face_grad(ga, gb, ua, ub, va, vb);
    }
    let w = (face - ca) / (cb - ca);
    let mix = |a: f64, b: f64| a + w * (b - a);
    FaceGrad {
        u: mix(ua, ub),
        v: mix(va, vb),
        gux: mix(ga.ux, gb.ux),
        guy: mix(ga.uy, gb.uy),
        gvx: mix(ga.vx, gb.vx),
        gvy: mix(ga.vy, gb.vy),
        gtx: mix(ga.tx, gb.tx),
        gty: mix(ga.ty, gb.ty),
    }
}

/// cell-centred velocity and temperature gradients (central differencing).
#[derive(Clone, Copy)]
pub(crate) struct Grads {
    ux: f64,
    uy: f64,
    vx: f64,
    vy: f64,
    tx: f64,
    ty: f64,
}

/// stresses and heat flux from face gradients; kappa is the conductivity/mu.
fn viscous_flux(f: &FaceGrad, mu: f64, kappa: f64, gamma: f64) -> (f64, f64, f64, f64, f64) {
    let div = f.gux + f.gvy;
    let txx = f.gux * 2.0 - div * 2.0 / 3.0;
    let tyy = f.gvy * 2.0 - div * 2.0 / 3.0;
    let txy = f.guy + f.gvx;
    // heat conduction enters the energy flux as +k grad(T) (so a hot peak cools).
    let qx = f.gtx;
    let qy = f.gty;
    let _ = gamma;
    (
        mu * txx,
        mu * txy,
        mu * tyy,
        mu * kappa * qx,
        mu * kappa * qy,
    )
}

/// the viscosity/heat coefficients a face flux needs: kappa for the
/// molecular part, kappa_t for the eddy part (zero in the laminar limit).
#[derive(Clone, Copy)]
pub(crate) struct ViscCoeffs {
    pub(crate) kappa: f64,
    pub(crate) kappa_t: f64,
    pub(crate) gamma: f64,
}

/// the face flux with molecular and eddy viscosities contributing separately:
/// stresses use mu_lam + mu_t (face-averaged), while the heat flux splits so
/// each viscosity is paired with its own prandtl number (kappa for molecular,
/// kappa_t for turbulent; a zero kappa_t is the laminar limit).
pub(crate) fn face_flux_split(
    gf: &FaceGrad,
    mu_lam: f64,
    mu_t: &[f64],
    a: usize,
    b: usize,
    c: &ViscCoeffs,
) -> (f64, f64, f64, f64, f64) {
    if mu_t.is_empty() {
        return viscous_flux(gf, mu_lam, c.kappa, c.gamma);
    }
    let mu_f = mu_lam + 0.5 * (mu_t[a] + mu_t[b]);
    let (txx, txy, tyy, _qx, _qy) = viscous_flux(gf, mu_f, c.kappa, c.gamma);
    // the turbulent contribution replaces the molecular kappa pairing for the
    // eddy part: q = mu_lam*kappa*grad(T) + mu_t_face*kappa_t*grad(T).
    let mu_t_f = 0.5 * (mu_t[a] + mu_t[b]);
    let qx_total = (mu_lam * c.kappa + mu_t_f * c.kappa_t) * gf.gtx;
    let qy_total = (mu_lam * c.kappa + mu_t_f * c.kappa_t) * gf.gty;
    (txx, txy, tyy, qx_total, qy_total)
}

pub(crate) fn cell_grads(
    pu: &[f64],
    pv: &[f64],
    pt: &[f64],
    nx: usize,
    ny: usize,
    dx2: f64,
    dy2: f64,
) -> Vec<Grads> {
    let w = nx + 2;
    let mut out = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        for i in 0..nx {
            let (ip, jp) = (i + 1, j + 1);
            // x derivative uses the padded columns i and i+2 about cell column ip.
            let ux = (pu[jp * w + (i + 2)] - pu[jp * w + i]) / dx2;
            let vx = (pv[jp * w + (i + 2)] - pv[jp * w + i]) / dx2;
            let tx = (pt[jp * w + (i + 2)] - pt[jp * w + i]) / dx2;
            // y derivative uses the padded rows j and j+2 about cell row jp.
            let uy = (pu[(j + 2) * w + ip] - pu[j * w + ip]) / dy2;
            let vy = (pv[(j + 2) * w + ip] - pv[j * w + ip]) / dy2;
            let ty = (pt[(j + 2) * w + ip] - pt[j * w + ip]) / dy2;
            out.push(Grads {
                ux,
                uy,
                vx,
                vy,
                tx,
                ty,
            });
        }
    }
    out
}

/// cell gradients on true positions: each cell takes the exact 3-point
/// lagrange derivative at its center over its two neighbors (ghost centers
/// reflected across the domain faces), quadratic-exact on any spacing and
/// the central difference when the axis is uniform.
pub(crate) fn cell_grads_metric(
    pu: &[f64],
    pv: &[f64],
    pt: &[f64],
    nx: usize,
    ny: usize,
    m: &MeshMetrics,
) -> Vec<Grads> {
    let w = nx + 2;
    let mut out = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        for i in 0..nx {
            let (ip, jp) = (i + 1, j + 1);
            let (xa, xb, xc) = m.x_nodes(i, nx);
            let (ya, yb, yc) = m.y_nodes(j, ny);
            let ux = quad_deriv_at(
                pu[jp * w + i],
                pu[jp * w + ip],
                pu[jp * w + (i + 2)],
                xa,
                xb,
                xc,
                xb,
            );
            let vx = quad_deriv_at(
                pv[jp * w + i],
                pv[jp * w + ip],
                pv[jp * w + (i + 2)],
                xa,
                xb,
                xc,
                xb,
            );
            let tx = quad_deriv_at(
                pt[jp * w + i],
                pt[jp * w + ip],
                pt[jp * w + (i + 2)],
                xa,
                xb,
                xc,
                xb,
            );
            let uy = quad_deriv_at(
                pu[j * w + ip],
                pu[jp * w + ip],
                pu[(j + 2) * w + ip],
                ya,
                yb,
                yc,
                yb,
            );
            let vy = quad_deriv_at(
                pv[j * w + ip],
                pv[jp * w + ip],
                pv[(j + 2) * w + ip],
                ya,
                yb,
                yc,
                yb,
            );
            let ty = quad_deriv_at(
                pt[j * w + ip],
                pt[jp * w + ip],
                pt[(j + 2) * w + ip],
                ya,
                yb,
                yc,
                yb,
            );
            out.push(Grads {
                ux,
                uy,
                vx,
                vy,
                tx,
                ty,
            });
        }
    }
    out
}

/// the per-axis coordinates the stretched stencils need: interior centers
/// plus the ghost centers reflected beyond the domain faces.
pub(crate) struct MeshMetrics {
    pub(crate) x_c: Vec<f64>,
    pub(crate) y_c: Vec<f64>,
    x_ghost: [f64; 2],
    y_ghost: [f64; 2],
}

impl MeshMetrics {
    /// build from a grid; only used when an axis is non-uniform.
    pub(crate) fn new(g: &Grid2d) -> Self {
        let x_c: Vec<f64> = (0..g.nx).map(|i| g.centers_x[i]).collect();
        let y_c: Vec<f64> = (0..g.ny).map(|j| g.centers_y[j * g.nx]).collect();
        let x_ghost = [
            2.0 * g.faces_x[0] - g.centers_x[0],
            2.0 * g.faces_x[g.nx] - g.centers_x[g.nx - 1],
        ];
        let y_ghost = [
            2.0 * g.faces_y[0] - g.centers_y[0],
            2.0 * g.faces_y[g.ny] - g.centers_y[(g.ny - 1) * g.nx],
        ];
        MeshMetrics {
            x_c,
            y_c,
            x_ghost,
            y_ghost,
        }
    }

    /// the three node positions for the x derivative of cell i.
    fn x_nodes(&self, i: usize, nx: usize) -> (f64, f64, f64) {
        let c = self.x_c[i];
        let l = if i == 0 {
            self.x_ghost[0]
        } else {
            self.x_c[i - 1]
        };
        let r = if i == nx - 1 {
            self.x_ghost[1]
        } else {
            self.x_c[i + 1]
        };
        (l, c, r)
    }

    /// the three node positions for the y derivative of cell j.
    fn y_nodes(&self, j: usize, ny: usize) -> (f64, f64, f64) {
        let c = self.y_c[j];
        let l = if j == 0 {
            self.y_ghost[0]
        } else {
            self.y_c[j - 1]
        };
        let r = if j == ny - 1 {
            self.y_ghost[1]
        } else {
            self.y_c[j + 1]
        };
        (l, c, r)
    }
}

/// add one viscous (diffusive) half-step to the state using central gradients.
pub fn add_viscous(
    state: &mut ConservedState2d,
    g: &Grid2d,
    gamma: f64,
    mu: f64,
    pr: f64,
    dt: f64,
) -> Result<(), Error> {
    add_viscous_cells(
        state,
        g,
        gamma,
        mu,
        pr,
        None,
        crate::solver2d::TimeControl::Global(dt),
    )
}

/// the boundary-aware laminar form: no-slip wall faces carry the one-sided
/// wall shear so a boundary layer actually develops against a solid wall.
pub fn add_viscous_bc(
    state: &mut ConservedState2d,
    g: &Grid2d,
    gamma: f64,
    mu: f64,
    pr: f64,
    bc: &Boundaries2d,
    dt: f64,
) -> Result<(), Error> {
    let turb = TurbCtx {
        mu_t: &[],
        pr_t: pr,
        bc,
    };
    add_viscous_cells(
        state,
        g,
        gamma,
        mu,
        pr,
        Some(turb),
        crate::solver2d::TimeControl::Global(dt),
    )
}

/// the derivative at y_eval of the quadratic through (y0, v0), (y1, v1),
/// (y2, v2): the exact 3-point lagrange derivative on true positions.
fn quad_deriv_at(v0: f64, v1: f64, v2: f64, y0: f64, y1: f64, y2: f64, y_eval: f64) -> f64 {
    let w0 = (2.0 * y_eval - y1 - y2) / ((y0 - y1) * (y0 - y2));
    let w1 = (2.0 * y_eval - y0 - y2) / ((y1 - y0) * (y1 - y2));
    let w2 = (2.0 * y_eval - y0 - y1) / ((y2 - y0) * (y2 - y1));
    v0 * w0 + v1 * w1 + v2 * w2
}

/// the wall-shear derivative on true positions: the quadratic through the
/// wall value and the first two cell centers, evaluated at the wall.
pub(crate) fn wall_shear_deriv(u0: f64, u1: f64, y_wall: f64, c0: f64, c1: f64) -> f64 {
    quad_deriv_at(0.0, u0, u1, y_wall, c0, c1, y_wall)
}

/// the wall-shear flux on one no-slip face, exact for any profile that is
/// quadratic near the wall (so both the linear sublayer and the laminar
/// parabola): the one-sided lagrange derivative through the wall value and
/// the first two cell centers; on a uniform grid it reduces to
/// du/dy|_wall = (9 u_0 - u_1) / (3 dy).
pub(crate) fn wall_shear_flux(
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    mu_f: f64,
    dy: f64,
) -> (f64, f64) {
    let k = 1.0 / (3.0 * dy);
    (mu_f * (9.0 * u0 - u1) * k, mu_f * (9.0 * v0 - v1) * k)
}

/// the no-slip isothermal wall flux on one BODY x-face (face f between
/// cells (f-1, j) and (f, j), exactly one of them solid). the slot
/// mapping mirrors the domain walls per orientation: the wall-normal
/// velocity derivative lands in txx (no-penetration), the tangential
/// derivative in txy (the wall shear), and the energy entry carries the
/// shear work plus the isothermal conduction. left_solid (fluid on the
/// high side) stores the positive entries the low-face update
/// subtracts; right_solid mirrors the north-wall negation.
#[allow(clippy::too_many_arguments)]
pub(crate) fn body_wall_x(
    left_solid: bool,
    f: usize,
    j: usize,
    u: &[f64],
    v: &[f64],
    t: &[f64],
    nx: usize,
    g: &Grid2d,
    mu_cell: &dyn Fn(usize) -> f64,
    mu_t: &[f64],
    coeffs: &ViscCoeffs,
    wall_temperature: f64,
) -> (f64, f64, f64) {
    let idx = |i: usize, jj: usize| jj * nx + i;
    let (a, b, ok) = if left_solid {
        (idx(f, j), idx(f + 1, j), f + 1 < nx)
    } else {
        (idx(f - 1, j), idx(f - 2, j), f >= 2)
    };
    if !ok {
        return (0.0, 0.0, 0.0);
    }
    let face_x = g.faces_x[f];
    let (c0, c1) = (g.centers_x[a], g.centers_x[b]);
    let mu_f = if mu_t.is_empty() {
        mu_cell(a)
    } else {
        mu_cell(a) + mu_t[a]
    };
    // one-sided wall derivatives: normal velocity u in txx, tangential v
    // in txy, both through the quadratic pinned to zero at the wall.
    let dudx = quad_deriv_at(0.0, u[a], u[b], face_x, c0, c1, face_x);
    let dvdx = quad_deriv_at(0.0, v[a], v[b], face_x, c0, c1, face_x);
    let txx = mu_f * dudx;
    let txy = mu_f * dvdx;
    let mut q_wall = 0.0;
    if wall_temperature > 0.0 {
        let dtdn = quad_deriv_at(wall_temperature, t[a], t[b], face_x, c0, c1, face_x);
        q_wall = mu_f * coeffs.kappa * dtdn;
    }
    // the stored entries are the +x-direction fluxes: the positional
    // derivative already carries the wall orientation, so no side
    // factor. the energy entry is the conductor alone: the face
    // velocity is zero at a no-slip wall, so the stress work vanishes
    // there, and the kinetic energy the wall shear removes from the
    // cell dissipates in place instead of leaving through the face.
    (txx, txy, q_wall)
}

/// the no-slip isothermal wall flux on one BODY y-face (face f between
/// cells (i, f-1) and (i, f)). same orientation mapping as the domain
/// south/north walls: tangential u lands in txy, normal v in tyy, and
/// the energy entry carries the shear work plus the isothermal
/// conduction. below_solid stores the positive low-face entries;
/// above_solid mirrors the north-wall negation.
#[allow(clippy::too_many_arguments)]
pub(crate) fn body_wall_y(
    below_solid: bool,
    i: usize,
    f: usize,
    u: &[f64],
    v: &[f64],
    t: &[f64],
    nx: usize,
    g: &Grid2d,
    mu_cell: &dyn Fn(usize) -> f64,
    mu_t: &[f64],
    coeffs: &ViscCoeffs,
    wall_temperature: f64,
) -> (f64, f64, f64) {
    let idx = |ii: usize, jj: usize| jj * nx + ii;
    let (a, b, ok) = if below_solid {
        (idx(i, f), idx(i, f + 1), f + 1 < g.ny)
    } else {
        (idx(i, f - 1), idx(i, f - 2), f >= 2)
    };
    if !ok {
        return (0.0, 0.0, 0.0);
    }
    let face_y = g.faces_y[f];
    let (c0, c1) = (g.centers_y[a], g.centers_y[b]);
    let mu_f = if mu_t.is_empty() {
        mu_cell(a)
    } else {
        mu_cell(a) + mu_t[a]
    };
    let dudy = quad_deriv_at(0.0, u[a], u[b], face_y, c0, c1, face_y);
    let dvdy = quad_deriv_at(0.0, v[a], v[b], face_y, c0, c1, face_y);
    let txy = mu_f * dudy;
    let tyy = mu_f * dvdy;
    let mut q_wall = 0.0;
    if wall_temperature > 0.0 {
        let dtdn = quad_deriv_at(wall_temperature, t[a], t[b], face_y, c0, c1, face_y);
        q_wall = mu_f * coeffs.kappa * dtdn;
    }
    // the stored entries are the +y-direction fluxes; the positional
    // derivative carries the orientation. the energy entry is the
    // conductor alone: the face velocity is zero at a no-slip wall.
    (txy, tyy, q_wall)
}

/// the eddy-viscosity context for a turbulence-aware viscous pass: the
/// per-cell eddy viscosity, its prandtl number, and the boundaries (the
/// no-slip sides carry the one-sided wall shear).
#[derive(Clone, Copy)]
pub struct TurbCtx<'a> {
    /// per-cell eddy viscosity mu_t (empty means laminar).
    pub mu_t: &'a [f64],
    /// turbulent prandtl number for the eddy heat flux.
    pub pr_t: f64,
    /// boundary sides; no-slip walls get the wall shear flux.
    pub bc: &'a Boundaries2d,
}

/// the wall-cell y-gradient override with the same quadratic-consistent
/// stencil: du/dy at the wall cell = (3 u_0 + u_1) / (3 dy).
pub(crate) fn wall_cell_grad(
    g: &mut Grads,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    dy: f64,
    flip: f64,
) {
    let k = 1.0 / (3.0 * dy);
    g.uy = flip * (3.0 * u0 + u1) * k;
    g.vy = flip * (3.0 * v0 + v1) * k;
}

/// the stretched wall-cell y-gradient: the true derivative of the same
/// quadratic at the wall cell's center (the sign is physical, so unlike the
/// uniform shorthand there is no flip).
pub(crate) fn wall_cell_grad_st(
    g: &mut Grads,
    uv: (f64, f64),
    uv1: (f64, f64),
    y_wall: f64,
    c0: f64,
    c1: f64,
) {
    g.uy = quad_deriv_at(0.0, uv.0, uv1.0, y_wall, c0, c1, c0);
    g.vy = quad_deriv_at(0.0, uv.1, uv1.1, y_wall, c0, c1, c0);
}

/// the all-transmissive boundary set a laminar (wall-agnostic) pass uses.
pub(crate) static LAMINAR_BC: Boundaries2d = Boundaries2d {
    west: crate::solver2d::Bc2d::Transmissive,
    east: crate::solver2d::Bc2d::Transmissive,
    south: crate::solver2d::Bc2d::Transmissive,
    north: crate::solver2d::Bc2d::Transmissive,
};

/// the split-viscosity form of the viscous half-step: mu_lam is the constant
/// molecular dynamic viscosity and turb the eddy-viscosity context (None for
/// a laminar pass), each viscosity contributing to the heat flux through its
/// own prandtl number. a laminar call is byte-identical to add_viscous, and
/// a turbulent call applies the one-sided wall shear on no-slip sides.
pub fn add_viscous_cells(
    state: &mut ConservedState2d,
    g: &Grid2d,
    gamma: f64,
    mu_lam: f64,
    pr: f64,
    turb: Option<TurbCtx>,
    tc: crate::solver2d::TimeControl,
) -> Result<(), Error> {
    add_viscous_cells_model(state, g, gamma, mu_lam, pr, turb, tc, None)
}

#[allow(clippy::too_many_arguments)]
/// the closure-aware form of `add_viscous_cells`: `closure` selects the
/// thermodynamic model for pressure and temperature (None = the scalar
/// gamma path, byte-identical to the legacy behavior). `mu_lam` is the
/// constant molecular viscosity; per-cell sutherland-law viscosity
/// enters through `mu_cells` when it is non-empty (len nx*ny).
pub fn add_viscous_cells_model(
    state: &mut ConservedState2d,
    g: &Grid2d,
    gamma: f64,
    mu_lam: f64,
    pr: f64,
    turb: Option<TurbCtx>,
    tc: crate::solver2d::TimeControl,
    closure: Option<crate::thermo::ThermoModel>,
) -> Result<(), Error> {
    let mu_cells: &[f64] = &[];
    add_viscous_cells_mu(
        state, g, gamma, mu_lam, mu_cells, pr, turb, tc, closure, 0.0, 1, None,
    )
}

#[allow(clippy::too_many_arguments)]
/// the per-cell form: `mu_cells` (dynamic viscosity per cell) replaces
/// the scalar mu when non-empty, evaluated already from the closure
/// temperature (sutherland). `closure` selects how p and T are derived.
/// `solid` is the body SDF when the march carries one (empty means
/// body-free): every face touching a solid cell becomes a no-slip
/// isothermal wall with one-sided shear and conductor flux, mirroring
/// the domain-face wall treatment. the solid classification is cached
/// per grid+body, same cache the euler flux zeroing reads.
pub fn add_viscous_cells_mu(
    state: &mut ConservedState2d,
    g: &Grid2d,
    gamma: f64,
    mu_lam: f64,
    mu_cells: &[f64],
    pr: f64,
    turb: Option<TurbCtx>,
    tc: crate::solver2d::TimeControl,
    closure: Option<crate::thermo::ThermoModel>,
    wall_temperature: f64,
    nthreads: usize,
    solid: Option<&dyn Fn(f64, f64) -> f64>,
) -> Result<(), Error> {
    let (dt, dts) = tc.parts();
    let bc = turb.map(|t| t.bc).unwrap_or(&LAMINAR_BC);
    let mu_t: &[f64] = turb.map(|t| t.mu_t).unwrap_or(&[]);
    let pr_t = turb.map(|t| t.pr_t).unwrap_or(pr);
    let nx = g.nx;
    let ny = g.ny;
    let idx = |i: usize, j: usize| j * nx + i;
    let turb = !mu_t.is_empty();
    if turb && mu_t.len() != nx * ny {
        return Err(Error::InvalidArgs);
    }
    let mu_max = if turb {
        mu_t.iter().cloned().fold(0.0f64, f64::max)
    } else {
        0.0
    };
    if (mu_lam <= 0.0 && mu_max <= 0.0) || pr <= 0.0 || pr <= 0.0 && !turb || pr_t <= 0.0 && turb {
        return Ok(());
    }
    if mu_lam <= 0.0 && !turb && dt <= 0.0 {
        return Ok(());
    }
    if dt <= 0.0 {
        return Ok(());
    }
    // the cached solid classification: same mask the euler flux zeroing
    // reads, so the viscous wall treatment and the advective closure
    // agree on exactly which faces are walls.
    let mask_arc = solid.map(|dist| crate::body::solid_mask(g, dist));
    let solid_mask: &[bool] = match mask_arc.as_deref() {
        Some(m) => m.as_slice(),
        None => &[],
    };
    let has_body = mask_arc.is_some();
    let is_solid = |i: usize, j: usize| -> bool {
        if !has_body || i >= nx || j >= ny {
            return false;
        }
        solid_mask[j * nx + i]
    };
    let (u, v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e)?;
    let t = if let Some(cl) = closure {
        // the closure-aware path: pressure and temperature both come
        // from the closure (perfect gas under Perfect or the tgast
        // fits under EqAir), so the heat-conduction term sees the same
        // temperature the euler march does.
        let mut e_int = vec![0.0; nx * ny];
        for k in 0..nx * ny {
            e_int[k] = et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k]);
        }
        let p = crate::thermo::pressure(cl, &state.rho, &e_int, &u, &v)?;
        // eqair: one fused read per cell instead of the (rho,p) bisection.
        match cl {
            crate::thermo::ThermoModel::EqAir { .. } => {
                crate::eqair_cea::fused_state_mu(&state.rho, &e_int, |_| 0.0).1
            }
            crate::thermo::ThermoModel::Perfect { .. } => {
                crate::thermo::temperature(cl, &state.rho, &p)?
            }
            crate::thermo::ThermoModel::Park5 { .. } | ThermoModel::Combustion { .. } => {
                // the species lanes are inviscid-cartesian only; every other
                // lane must reject them loudly.
                return Err(Error::InvalidArgs);
            }
        }
    } else {
        let p = eos_pressure2d(gamma, &state.rho, &et, &u, &v)?;
        p.iter().zip(&state.rho).map(|(pp, r)| pp / r).collect()
    };
    // the per-row y centers the profile inflow ghosts evaluate at.
    let centers_y: Vec<f64> = (0..ny).map(|j| g.centers_y[j * nx]).collect();
    let (pu, pv, pt) = (
        pad2d_vel(&u, nx, ny, bc, &centers_y, 0),
        pad2d_vel(&v, nx, ny, bc, &centers_y, 1),
        pad2d(&t, nx, ny),
    );
    // stretched axes take the exact position-aware stencils; uniform keeps
    // the scalar fast path bit-for-bit.
    let unif_x = (0..nx).all(|i| (g.dxs[i] - g.dxs[0]).abs() <= 1e-9 * g.dxs[0].abs().max(1e-12));
    let unif_y = (0..ny).all(|j| (g.dys[j] - g.dys[0]).abs() <= 1e-9 * g.dys[0].abs().max(1e-12));
    let m = if unif_x && unif_y {
        None
    } else {
        Some(MeshMetrics::new(g))
    };
    let grads = {
        let mut grads = match &m {
            None => cell_grads(&pu, &pv, &pt, nx, ny, 2.0 * g.dx, 2.0 * g.dy),
            Some(mm) => cell_grads_metric(&pu, &pv, &pt, nx, ny, mm),
        };
        // near-wall y-gradients use the quadratic-consistent one-sided
        // stencil so the wall cells balance exactly with the wall flux.
        let south = matches!(bc.south, crate::solver2d::Bc2d::NoSlipWall);
        let north = matches!(bc.north, crate::solver2d::Bc2d::NoSlipWall);
        if south {
            for i in 0..nx {
                let (a, b) = (idx(i, 0), idx(i, 1));
                match &m {
                    None => wall_cell_grad(&mut grads[a], u[a], u[b], v[a], v[b], g.dy, 1.0),
                    Some(mm) => wall_cell_grad_st(
                        &mut grads[a],
                        (u[a], v[a]),
                        (u[b], v[b]),
                        g.faces_y[0],
                        mm.y_c[0],
                        mm.y_c[1],
                    ),
                }
            }
        }
        if north {
            for i in 0..nx {
                let (a, b) = (idx(i, ny - 1), idx(i, ny - 2));
                match &m {
                    None => wall_cell_grad(&mut grads[a], u[a], u[b], v[a], v[b], g.dy, -1.0),
                    Some(mm) => wall_cell_grad_st(
                        &mut grads[a],
                        (u[a], v[a]),
                        (u[b], v[b]),
                        g.faces_y[ny],
                        mm.y_c[ny - 1],
                        mm.y_c[ny - 2],
                    ),
                }
            }
        }
        // body wall cells: a fluid cell adjacent to a solid cell keeps the
        // centered stencil ONLY on fluid-flanked components. any gradient
        // component whose stencil would read a solid cell becomes a
        // one-sided interior difference (fluid cells only, evaluated at
        // the cell center): the wall flux itself is handled by the face
        // branches, so the cell gradient must never carry the huge wall
        // slope into its fluid-fluid faces.
        if has_body {
            for j in 0..ny {
                for i in 0..nx {
                    let a = idx(i, j);
                    if is_solid(i, j) {
                        continue;
                    }
                    let west = i > 0 && is_solid(i - 1, j);
                    let east = i + 1 < nx && is_solid(i + 1, j);
                    let south = j > 0 && is_solid(i, j - 1);
                    let north = j + 1 < ny && is_solid(i, j + 1);
                    if west || east {
                        // one-sided along x on the fluid side.
                        let (m, m2) = if west && !east {
                            (idx(i + 1, j), idx(i + 2, j))
                        } else if east && !west {
                            (idx(i - 1, j), idx(i - 2, j))
                        } else {
                            (idx(i + 1, j), idx(i - 1, j))
                        };
                        let (c0, c1, cm) = (g.centers_x[a], g.centers_x[m], g.centers_x[m2]);
                        let d = |f: &[f64]| {
                            if west != east {
                                quad_deriv_at(f[a], f[m], f[m2], c0, c1, cm, c0)
                            } else {
                                (f[m] - f[m2]) / (cm - c1).max(1e-12)
                            }
                        };
                        grads[a].ux = d(&u);
                        grads[a].vx = d(&v);
                        grads[a].tx = d(&t);
                    }
                    if south || north {
                        let (m, m2) = if south && !north {
                            (idx(i, j + 1), idx(i, j + 2))
                        } else if north && !south {
                            (idx(i, j - 1), idx(i, j - 2))
                        } else {
                            (idx(i, j + 1), idx(i, j - 1))
                        };
                        let (c0, c1, cm) = (g.centers_y[a], g.centers_y[m], g.centers_y[m2]);
                        let d = |f: &[f64]| {
                            if south != north {
                                quad_deriv_at(f[a], f[m], f[m2], c0, c1, cm, c0)
                            } else {
                                (f[m] - f[m2]) / (cm - c1).max(1e-12)
                            }
                        };
                        grads[a].uy = d(&u);
                        grads[a].vy = d(&v);
                        grads[a].ty = d(&t);
                    }
                }
            }
        }
        grads
    };
    // the closure state is dimensional (rho kg/m3, T K, mu kg/m/s), so the
    // conduction coefficient is the physical k = mu*cp/pr with
    // cp = gamma*r_gas/(gamma-1). the perfect lane keeps the r-free form
    // because its temperature carries velocity-squared units.
    let kappa = conduction_coeff(closure, gamma, pr);
    let kappa_t = if turb {
        gamma / ((gamma - 1.0) * pr_t)
    } else {
        0.0
    };
    let coeffs = ViscCoeffs {
        kappa,
        kappa_t,
        gamma,
    };
    // per-cell molecular viscosity overrides the scalar mu when given.
    let mu_cell = |k: usize| {
        if mu_cells.is_empty() {
            mu_lam
        } else {
            mu_cells[k]
        }
    };
    #[allow(unused_variables)]
    let (dtdx, dtdy) = (dt / g.dx, dt / g.dy);
    let (dxs_w, dys_w) = (&g.dxs, &g.dys);
    // x-face viscous flux (nx+1 faces per row); domain-edge faces carry zero
    // flux. the flux arrays are face-major (slot f*ny + j), so threads take
    // contiguous face blocks and own raw slices: disjoint writes, identical
    // result to the serial loop.
    let mut fxm = vec![0.0; (nx + 1) * ny];
    let mut fym = vec![0.0; (nx + 1) * ny];
    let mut fe = vec![0.0; (nx + 1) * ny];
    let xthreads = if nthreads <= 1 || ny < 2 || nx < 2 {
        1
    } else {
        nthreads.min(nx - 1)
    };
    if xthreads == 1 {
        for j in 0..ny {
            for f in 1..nx {
                let (a, b) = (idx(f - 1, j), idx(f, j));
                let k = f * ny + j;
                if has_body && (is_solid(f - 1, j) || is_solid(f, j)) {
                    // body wall face: solid on one side, fluid on the other
                    // (solid-solid carries zero). one-sided shear and the
                    // isothermal conductor into the fluid side, mirroring
                    // the domain-face wall treatment with the normal along x.
                    let (txx, txy, q_wall) = body_wall_x(
                        is_solid(f - 1, j),
                        f,
                        j,
                        &u,
                        &v,
                        &t,
                        nx,
                        g,
                        &mu_cell,
                        mu_t,
                        &coeffs,
                        wall_temperature,
                    );
                    fxm[k] = txx;
                    fym[k] = txy;
                    fe[k] = q_wall;
                    continue;
                }
                let gf = face_grad_interp(
                    &grads[a],
                    &grads[b],
                    u[a],
                    u[b],
                    v[a],
                    v[b],
                    (g.centers_x[a], g.centers_x[b], g.faces_x[f]),
                );
                let mu_face = 0.5 * (mu_cell(a) + mu_cell(b));
                let (txx, txy, _, qx, _) = face_flux_split(&gf, mu_face, mu_t, a, b, &coeffs);
                fxm[k] = txx;
                fym[k] = txy;
                fe[k] = gf.u * txx + gf.v * txy + qx;
            }
        }
    } else {
        let chunk_f = (nx - 1).div_ceil(xthreads) + 1;
        let slots = chunk_f * ny;
        let u_ref = &u[..];
        let v_ref = &v[..];
        let t_ref = &t[..];
        let grads_ref = &grads[..];
        let mu_cell_ref = &mu_cell;
        let coeffs_ref = &coeffs;
        let solid_ref = solid_mask;
        std::thread::scope(|sc| {
            let zipped = fxm
                .chunks_mut(slots)
                .zip(fym.chunks_mut(slots))
                .zip(fe.chunks_mut(slots))
                .enumerate();
            for (ci, ((cx, cy), ce)) in zipped {
                sc.spawn(move || {
                    let f_lo = ci * chunk_f;
                    let f_hi = (f_lo + chunk_f).min(nx);
                    // start at max(f_lo, 1): face 0 is the domain edge, but
                    // chunk-interior faces start exactly at f_lo or the seam
                    // faces between chunks would be skipped.
                    for f in f_lo.max(1)..f_hi {
                        for j in 0..ny {
                            let (a, b) = (idx(f - 1, j), idx(f, j));
                            let k = (f - f_lo) * ny + j;
                            if has_body && (solid_ref[(j) * nx + (f - 1)] || solid_ref[j * nx + f])
                            {
                                let (txx, txy, q_wall) = body_wall_x(
                                    solid_ref[j * nx + (f - 1)],
                                    f,
                                    j,
                                    u_ref,
                                    v_ref,
                                    t_ref,
                                    nx,
                                    g,
                                    mu_cell_ref,
                                    mu_t,
                                    coeffs_ref,
                                    wall_temperature,
                                );
                                cx[k] = txx;
                                cy[k] = txy;
                                ce[k] = q_wall;
                                continue;
                            }
                            let gf = face_grad_interp(
                                &grads_ref[a],
                                &grads_ref[b],
                                u_ref[a],
                                u_ref[b],
                                v_ref[a],
                                v_ref[b],
                                (g.centers_x[a], g.centers_x[b], g.faces_x[f]),
                            );
                            let mu_face = 0.5 * (mu_cell_ref(a) + mu_cell_ref(b));
                            let (txx, txy, _, qx, _) =
                                face_flux_split(&gf, mu_face, mu_t, a, b, coeffs_ref);
                            cx[k] = txx;
                            cy[k] = txy;
                            ce[k] = gf.u * txx + gf.v * txy + qx;
                        }
                    }
                });
            }
        });
    }
    // y-face viscous flux (ny+1 faces per column); interior faces use the
    // centered pair, no-slip wall faces carry the one-sided wall shear, and
    // open domain-edge faces carry zero flux.
    let mut gym_x = vec![0.0; nx * (ny + 1)];
    let mut gym_y = vec![0.0; nx * (ny + 1)];
    let mut gye = vec![0.0; nx * (ny + 1)];
    let y_c0 = g.centers_y[0];
    let y_c1 = g.centers_y[g.nx];
    let y_c_n = g.centers_y[(g.ny - 1) * g.nx];
    let y_c_nm1 = g.centers_y[(g.ny - 2) * g.nx];
    // one column of the y-face viscous flux, including the two domain-edge
    // wall faces. the column writes only its own ny+1 slots of the three
    // column-major face arrays, so disjoint columns never share a cache line
    // of state and the arithmetic is the serial loop's, term for term.
    let y_col = |i: usize, li: usize, gx: &mut [f64], gy: &mut [f64], ge: &mut [f64]| {
        let base = li * (ny + 1);
        for f in 1..ny {
            let (a, b) = (idx(i, f - 1), idx(i, f));
            let k = base + f;
            if has_body && (is_solid(i, f - 1) || is_solid(i, f)) {
                // body wall face along y: same one-sided wall treatment as
                // the x loop, normal along y.
                let (txy, tyy, q_wall) = body_wall_y(
                    is_solid(i, f - 1),
                    i,
                    f,
                    &u,
                    &v,
                    &t,
                    nx,
                    g,
                    &mu_cell,
                    mu_t,
                    &coeffs,
                    wall_temperature,
                );
                gx[k] = txy;
                gy[k] = tyy;
                ge[k] = q_wall;
                continue;
            }
            let cy_a = g.centers_y[a];
            let cy_b = g.centers_y[b];
            let gf = face_grad_interp(
                &grads[a],
                &grads[b],
                u[a],
                u[b],
                v[a],
                v[b],
                (cy_a, cy_b, g.faces_y[f]),
            );
            let mu_face = 0.5 * (mu_cell(a) + mu_cell(b));
            let (_, txy, tyy, _, qy) = face_flux_split(&gf, mu_face, mu_t, a, b, &coeffs);
            gx[k] = txy;
            gy[k] = tyy;
            ge[k] = gf.u * txy + gf.v * tyy + qy;
        }
        // bottom face f=0: no-slip walls shear the flow; other bcs free-slip.
        if matches!(bc.south, crate::solver2d::Bc2d::NoSlipWall) {
            let (a, b) = (idx(i, 0), idx(i, 1));
            let mu_f = if mu_t.is_empty() {
                mu_cell(a)
            } else {
                mu_cell(a) + mu_t[a]
            };
            let (txy, tyy) = if unif_y {
                wall_shear_flux(u[a], u[b], v[a], v[b], mu_f, g.dy)
            } else {
                (
                    mu_f * wall_shear_deriv(u[a], u[b], g.faces_y[0], y_c0, y_c1),
                    mu_f * wall_shear_deriv(v[a], v[b], g.faces_y[0], y_c0, y_c1),
                )
            };
            let k = base;
            gx[k] = txy;
            gy[k] = tyy;
            // wall heat flux: conductor into the isothermal wall, or 0
            // for the adiabatic recovery temperature (the zero-gradient
            // padding already makes free walls adiabatic).
            let mut q_wall = 0.0;
            if wall_temperature > 0.0 {
                let t0 = t[idx(i, 0)];
                let t1 = t[idx(i, 1)];
                let dtdn = if unif_y {
                    (-3.0 * wall_temperature + 4.0 * t0 - t1) / (2.0 * g.dy)
                } else {
                    quad_deriv_at(
                        wall_temperature,
                        t0,
                        t1,
                        g.faces_y[0],
                        y_c0,
                        y_c1,
                        g.faces_y[0],
                    )
                };
                q_wall = mu_f * coeffs.kappa * dtdn;
            }
            ge[k] = u[a] * txy + v[a] * tyy + q_wall;
        }
        // top face f=ny. the outward normal is -y, so the shear the wall
        // exerts enters the flux difference with the opposite sign.
        if matches!(bc.north, crate::solver2d::Bc2d::NoSlipWall) {
            let (a, b) = (idx(i, ny - 1), idx(i, ny - 2));
            let mu_f = if mu_t.is_empty() {
                mu_cell(a)
            } else {
                mu_cell(a) + mu_t[a]
            };
            // the uniform shorthand returns the south-oriented magnitude, so
            // the stretched branch mirrors it: negate the sign-true derivative.
            let (txy, tyy) = if unif_y {
                wall_shear_flux(u[a], u[b], v[a], v[b], mu_f, g.dy)
            } else {
                (
                    -mu_f * wall_shear_deriv(u[a], u[b], g.faces_y[ny], y_c_n, y_c_nm1),
                    -mu_f * wall_shear_deriv(v[a], v[b], g.faces_y[ny], y_c_n, y_c_nm1),
                )
            };
            let k = base + ny;
            gx[k] = -txy;
            gy[k] = -tyy;
            let mut q_wall = 0.0;
            if wall_temperature > 0.0 {
                let t0 = t[idx(i, ny - 1)];
                let t1 = t[idx(i, ny - 2)];
                let dtdn = if unif_y {
                    (3.0 * wall_temperature - 4.0 * t0 + t1) / (2.0 * g.dy)
                } else {
                    -quad_deriv_at(
                        wall_temperature,
                        t0,
                        t1,
                        g.faces_y[ny],
                        y_c_n,
                        y_c_nm1,
                        g.faces_y[ny],
                    )
                };
                q_wall = -mu_f * coeffs.kappa * dtdn;
            }
            ge[k] = -(u[a] * txy + v[a] * tyy + q_wall);
        }
    };
    let ythreads = if nthreads <= 1 || nx < 2 {
        1
    } else {
        nthreads.min(nx)
    };
    if ythreads == 1 {
        for i in 0..nx {
            y_col(i, i, &mut gym_x, &mut gym_y, &mut gye);
        }
    } else {
        // each thread owns a contiguous block of columns; the face arrays are
        // column-major, so the block is a contiguous, disjoint slice.
        let chunk = nx.div_ceil(ythreads);
        let stride = chunk * (ny + 1);
        let y_col_ref = &y_col;
        std::thread::scope(|sc| {
            let zipped = gym_x
                .chunks_mut(stride)
                .zip(gym_y.chunks_mut(stride))
                .zip(gye.chunks_mut(stride))
                .enumerate();
            for (ci, ((gx, gy), ge)) in zipped {
                sc.spawn(move || {
                    let i0 = ci * chunk;
                    let i1 = (i0 + chunk).min(nx);
                    for i in i0..i1 {
                        y_col_ref(i, i - i0, &mut *gx, &mut *gy, &mut *ge);
                    }
                });
            }
        });
    }
    for (j, &dyw) in dys_w.iter().enumerate() {
        for (i, &dxw) in dxs_w.iter().enumerate() {
            let c = idx(i, j);
            // local time stepping pairs the increment per face (the slower
            // neighbor's): a shared viscous face must move the same
            // flux*time both ways or the band cells manufacture momentum
            // and energy at every dt mismatch. the global path keeps the
            // scalar ratios.
            // local stepping pairs the increment per face (the slower
            // neighbor's): a shared viscous face must move the same
            // flux*time both ways or the band cells manufacture momentum
            // and energy at every dt mismatch. the global path keeps the
            // scalar ratios.
            let (dl, dr, db, dt_) = match dts {
                None => (dt, dt, dt, dt),
                Some(a) => (
                    if i > 0 {
                        a[c].min(a[idx(i - 1, j)])
                    } else {
                        a[c]
                    },
                    if i + 1 < nx {
                        a[c].min(a[idx(i + 1, j)])
                    } else {
                        a[c]
                    },
                    if j > 0 {
                        a[c].min(a[idx(i, j - 1)])
                    } else {
                        a[c]
                    },
                    if j + 1 < ny {
                        a[c].min(a[idx(i, j + 1)])
                    } else {
                        a[c]
                    },
                ),
            };
            // x-face divergence: faces i and i+1 bound cell i.
            let (a, b) = (i * ny + j, (i + 1) * ny + j);
            state.mx[c] += (dr * fxm[b] - dl * fxm[a]) / dxw;
            state.my[c] += (dr * fym[b] - dl * fym[a]) / dxw;
            state.e[c] += (dr * fe[b] - dl * fe[a]) / dxw;

            // y-face divergence: faces j and j+1 bound cell j.
            let (d, e) = (i * (ny + 1) + j, i * (ny + 1) + j + 1);
            state.mx[c] += (dt_ * gym_x[e] - db * gym_x[d]) / dyw;
            state.my[c] += (dt_ * gym_y[e] - db * gym_y[d]) / dyw;
            state.e[c] += (dt_ * gye[e] - db * gye[d]) / dyw;
        }
    }
    Ok(())
}

/// the physical parameters of the viscous fluid.
#[derive(Debug, Clone, Copy)]
pub struct ViscParams {
    /// dynamic viscosity.
    pub mu: f64,
    /// prandtl number linking heat conduction to viscosity.
    pub pr: f64,
}

/// the time-step cap from the sa diffusion: explicit stability wants
/// dt < dx^2 / (2 * (nu + nu_tilde_max)/sigma) per dimension, matching the
/// shape of the viscous bound so the same cfl-style safety factor applies.
pub fn sa_dt_cap(g: &Grid2d, nu_max: f64) -> f64 {
    let dcoef = nu_max / crate::sa::SIGMA;
    if dcoef <= 0.0 {
        return f64::INFINITY;
    }
    0.25 * g.dx.min(g.dy).powi(2) / dcoef
}

/// one coupled heun step: mean flow (euler + viscous with eddy viscosity)
/// and the sa transport, each stage using the other's updated state.
///
/// stage 1 advances both from the current state; stage 2 re-evaluates the
/// fluxes at the stage-1 state; the heun average closes the step. the
/// eddy-viscosity coupling uses stage-local nu_tilde so the momentum
/// diffusion and the transported field stay consistent.
pub fn advance2d_sa_rk2(
    state: &mut ConservedState2d,
    turb: &mut crate::turb2d::TurbState,
    g: &Grid2d,
    gamma: f64,
    cfl: f64,
    muscl: bool,
    bc: &Boundaries2d,
) -> Result<f64, Error> {
    use crate::sa::eddy_viscosity;
    use crate::solver2d::advance2d_capped;
    use crate::turb2d::advance_turb;
    let n = g.nx * g.ny;
    let sa = turb.params;
    let d = &turb.d;
    if turb.nu_tilde.len() != n || d.len() != n {
        return Err(Error::InvalidArgs);
    }
    let nu = sa.mu; // molecular dynamic viscosity
                    // the sa cap uses the largest diffusivity in the field.
    let nt_max = turb
        .nu_tilde
        .iter()
        .cloned()
        .fold(sa.nu_tilde_inf, f64::max);
    let nu_max = nu / state.rho.iter().cloned().fold(f64::INFINITY, f64::min) + nt_max;
    let dt_cap = sa_dt_cap(g, nu_max);
    // eddy viscosity per cell from the current nu_tilde.
    let mu_t_of = |t: &crate::turb2d::TurbState, rho: &[f64]| -> Vec<f64> {
        t.nu_tilde
            .iter()
            .zip(rho)
            .map(|(&nt, &r)| eddy_viscosity(r, nt, nu / r.max(1e-12)))
            .collect()
    };
    // stage 1: euler + viscous + turb from (state, turb).
    let mut s1 = state.clone();
    let mut t1 = turb.clone();
    let (dt1, _) = advance2d_capped(&mut s1, g, gamma, cfl, muscl, bc, dt_cap)?;
    let mu_t1 = mu_t_of(&t1, &s1.rho);
    let ctx1 = TurbCtx {
        mu_t: &mu_t1,
        pr_t: sa.pr_t,
        bc,
    };
    add_viscous_cells(
        &mut s1,
        g,
        gamma,
        nu,
        sa.pr,
        Some(ctx1),
        crate::solver2d::TimeControl::Global(dt1),
    )?;
    advance_turb(&mut t1, &s1, g, bc, dt1, None, 1)?;
    // stage 2 from the stage-1 state (heun's second evaluation).
    let (dt2, _) = advance2d_capped(&mut s1, g, gamma, cfl, muscl, bc, dt_cap)?;
    let mu_t1b = mu_t_of(&t1, &s1.rho);
    let ctx2 = TurbCtx {
        mu_t: &mu_t1b,
        pr_t: sa.pr_t,
        bc,
    };
    add_viscous_cells(
        &mut s1,
        g,
        gamma,
        nu,
        sa.pr,
        Some(ctx2),
        crate::solver2d::TimeControl::Global(dt2),
    )?;
    advance_turb(&mut t1, &s1, g, bc, dt2, None, 1)?;
    // heun average of the original and the twice-advanced state.
    for k in 0..n {
        state.rho[k] = 0.5 * state.rho[k] + 0.5 * s1.rho[k];
        state.mx[k] = 0.5 * state.mx[k] + 0.5 * s1.mx[k];
        state.my[k] = 0.5 * state.my[k] + 0.5 * s1.my[k];
        state.e[k] = 0.5 * state.e[k] + 0.5 * s1.e[k];
        turb.nu_tilde[k] = 0.5 * turb.nu_tilde[k] + 0.5 * t1.nu_tilde[k];
    }
    Ok(dt1)
}

/// second-order heun step with viscous terms added at each stage.
pub fn advance2d_visc_rk2(
    state: &mut ConservedState2d,
    g: &Grid2d,
    gamma: f64,
    cfl: f64,
    muscl: bool,
    bc: &Boundaries2d,
    v: ViscParams,
) -> Result<(f64, f64), Error> {
    use crate::solver2d::advance2d_capped;
    // explicit diffusion bounds the step; the binding coefficient is the larger
    // of momentum and heat diffusion (kappa = conductivity / mu).
    let mu = v.mu;
    let pr = v.pr;
    let kappa = gamma / ((gamma - 1.0) * pr);
    let rho_min = state
        .rho
        .iter()
        .cloned()
        .fold(f64::INFINITY, f64::min)
        .max(1e-6);
    let dt_visc = 0.25 * g.dx.min(g.dy).powi(2) * rho_min / (mu * kappa.max(1.0));
    let mut s1 = state.clone();
    let (dt1, _) = advance2d_capped(&mut s1, g, gamma, cfl, muscl, bc, dt_visc)?;
    add_viscous_bc(&mut s1, g, gamma, mu, pr, bc, dt1)?;
    let (dt2, _) = advance2d_capped(&mut s1, g, gamma, cfl, muscl, bc, dt_visc)?;
    add_viscous_bc(&mut s1, g, gamma, mu, pr, bc, dt2)?;
    for k in 0..g.nx * g.ny {
        state.rho[k] = 0.5 * state.rho[k] + 0.5 * s1.rho[k];
        state.mx[k] = 0.5 * state.mx[k] + 0.5 * s1.mx[k];
        state.my[k] = 0.5 * state.my[k] + 0.5 * s1.my[k];
        state.e[k] = 0.5 * state.e[k] + 0.5 * s1.e[k];
    }
    Ok((dt1, 0.0))
}

/// the per-cell time increment for local time stepping: the acoustic cfl
/// bound on the cell's own spacing, capped by its local viscous and sa
/// diffusion bounds. the global path uses the smallest of these over the
/// whole field; taking each cell's own value accelerates steady-state
/// convergence while every cell stays inside its explicit stability region.
pub fn local_dts(
    state: &ConservedState2d,
    turb: &crate::turb2d::TurbState,
    g: &Grid2d,
    gamma: f64,
    cfl: f64,
) -> Vec<f64> {
    use crate::sa::SIGMA;
    let n = g.nx * g.ny;
    let (u, v, et) = cons_to_prim2d(&state.rho, &state.mx, &state.my, &state.e).unwrap();
    let p = eos_pressure2d(gamma, &state.rho, &et, &u, &v).unwrap();
    let mu = turb.params.mu;
    let pr = turb.params.pr_t;
    let kappa = gamma / ((gamma - 1.0) * pr);
    let mut out = vec![0.0f64; n];
    for k in 0..n {
        let rho = state.rho[k].max(1e-6);
        let a = (gamma * p[k].max(1e-12) / rho).sqrt();
        let s = u[k].abs().max(v[k].abs()) + a;
        // the smallest width touching the cell bounds the acoustic term.
        let (i, j) = (k % g.nx, k / g.nx);
        let h = g.dxs[i].min(g.dys[j]);
        let dt_ac = cfl * h / s;
        // local viscous and sa diffusion bounds, same shape as the globals.
        let nu_t = turb.nu_tilde[k] * crate::sa::fv1(turb.nu_tilde[k] / (mu / rho).max(1e-12));
        let dif = (mu / rho * kappa.max(1.0)) + ((mu + rho * nu_t) / rho / SIGMA);
        let dt_dif = 0.25 * h * h / dif.max(1e-14);
        out[k] = dt_ac.min(dt_dif);
    }
    out
}

/// one local-time-stepping heun sweep of the coupled mean-flow + sa system,
/// the steady-state counterpart of advance2d_sa_rk2. not time-accurate: each
/// cell advances by its own increment, so only the converged state (all
/// residuals zero) is physically meaningful. returns the smallest cell
/// increment for progress accounting.
pub fn advance2d_sa_lts(
    state: &mut ConservedState2d,
    turb: &mut crate::turb2d::TurbState,
    g: &Grid2d,
    gamma: f64,
    cfl: f64,
    muscl: bool,
    bc: &Boundaries2d,
) -> Result<f64, Error> {
    use crate::sa::eddy_viscosity;
    use crate::solver2d::{advance2d_capped_dts, TimeControl};
    use crate::turb2d::advance_turb;
    let n = g.nx * g.ny;
    let sa = turb.params;
    let nu = sa.mu;
    if turb.nu_tilde.len() != n || turb.d.len() != n {
        return Err(Error::InvalidArgs);
    }
    let dts = local_dts(state, turb, g, gamma, cfl);
    let mu_t_of = |t: &crate::turb2d::TurbState, rho: &[f64]| -> Vec<f64> {
        t.nu_tilde
            .iter()
            .zip(rho)
            .map(|(&nt, &r)| eddy_viscosity(r, nt, nu / r.max(1e-12)))
            .collect()
    };
    // stage 1 from the current state, each cell at its own increment.
    let mut s1 = state.clone();
    let mut t1 = turb.clone();
    let (dt1, _) =
        advance2d_capped_dts(&mut s1, g, gamma, cfl, muscl, bc, TimeControl::Local(&dts))?;
    let mu_t1 = mu_t_of(&t1, &s1.rho);
    let ctx1 = TurbCtx {
        mu_t: &mu_t1,
        pr_t: sa.pr_t,
        bc,
    };
    add_viscous_cells(
        &mut s1,
        g,
        gamma,
        nu,
        sa.pr,
        Some(ctx1),
        crate::solver2d::TimeControl::Local(&dts),
    )?;
    advance_turb(&mut t1, &s1, g, bc, dt1, Some(&dts), 1)?;
    // stage 2 from the stage-1 state.
    let dts2 = local_dts(&s1, &t1, g, gamma, cfl);
    let (dt2, _) =
        advance2d_capped_dts(&mut s1, g, gamma, cfl, muscl, bc, TimeControl::Local(&dts2))?;
    let mu_t1b = mu_t_of(&t1, &s1.rho);
    let ctx2 = TurbCtx {
        mu_t: &mu_t1b,
        pr_t: sa.pr_t,
        bc,
    };
    add_viscous_cells(
        &mut s1,
        g,
        gamma,
        nu,
        sa.pr,
        Some(ctx2),
        crate::solver2d::TimeControl::Local(&dts2),
    )?;
    advance_turb(&mut t1, &s1, g, bc, dt2, Some(&dts2), 1)?;
    // heun average of the original and the twice-advanced state.
    for k in 0..n {
        state.rho[k] = 0.5 * state.rho[k] + 0.5 * s1.rho[k];
        state.mx[k] = 0.5 * state.mx[k] + 0.5 * s1.mx[k];
        state.my[k] = 0.5 * state.my[k] + 0.5 * s1.my[k];
        state.e[k] = 0.5 * state.e[k] + 0.5 * s1.e[k];
        turb.nu_tilde[k] = 0.5 * turb.nu_tilde[k] + 0.5 * t1.nu_tilde[k];
    }
    Ok(dts.iter().cloned().fold(f64::INFINITY, f64::min))
}
