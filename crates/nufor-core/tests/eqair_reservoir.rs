//! the eqair reservoir ghost.
//!
//! the eqair lane reconstructs internal energy per mass, so the reservoir
//! ghost cannot read the cell's closure value as a pressure. a
//! closure-blind ghost turns 5e4 J/kg into a ghost density of 9104
//! kg/m3 against an interior of 0.5 kg/m3, and the expansion speed it
//! derives from that pressure collapses to zero, so the reservoir feeds
//! nothing. the ghost keeps the edge cell's own density and internal
//! energy and takes only the expansion speed from the reservoir.

use nufor_core::{
    advance2d_model_rk2, eqair_energy, grid2d, Bc2d, Boundaries2d, ConservedState2d, ThermoModel,
};

fn uniform_eqair_state(g: &nufor_core::Grid2d, rho: f64, u: f64, p: f64) -> ConservedState2d {
    let e_int = eqair_energy(&[rho], &[p]).unwrap()[0];
    let et = e_int + 0.5 * u * u;
    let n = g.nx * g.ny;
    let (mx, my, e) =
        nufor_core::prim_to_cons2d(&vec![rho; n], &vec![u; n], &vec![0.0; n], &vec![et; n])
            .unwrap();
    ConservedState2d {
        rho: vec![rho; n],
        mx,
        my,
        e,
    }
}

fn reservoir_bc() -> Boundaries2d {
    Boundaries2d {
        west: Bc2d::ReservoirInflow {
            pt: 1.0e5,
            tt: 300.0,
            gamma: 1.4,
            gas_const: 287.05,
        },
        east: Bc2d::Transmissive,
        south: Bc2d::Transmissive,
        north: Bc2d::Transmissive,
    }
}

/// the reservoir ghost must not inflate the edge cell. the ghost's
/// density is the edge cell's own density, so the edge can only move
/// by the mass the reservoir actually carries.
#[test]
fn eqair_reservoir_inflow_does_not_inflate_the_edge_cell() {
    let g = grid2d(24, 16, -1.0, 1.0, -1.0, 1.0).unwrap();
    let bc = reservoir_bc();
    let model = ThermoModel::EqAir { r_gas: 287.0 };
    let mut st = uniform_eqair_state(&g, 0.5, 20.0, 5.0e4);
    for _ in 0..10 {
        advance2d_model_rk2(&mut st, &g, model, 0.4, true, &bc, 1, None).unwrap();
    }
    assert!(
        st.rho[0] < 2.0 * 0.5,
        "the west edge density ran to {} kg/m3, the ghost is not the cell's own density",
        st.rho[0]
    );
}

/// the reservoir must feed the domain. the ghost carries the expansion
/// speed from the tank state to the edge cell's pressure, so the west
/// edge's velocity has to grow past its entry value.
#[test]
fn eqair_reservoir_inflow_feeds_the_west_edge() {
    let g = grid2d(24, 16, -1.0, 1.0, -1.0, 1.0).unwrap();
    let bc = reservoir_bc();
    let model = ThermoModel::EqAir { r_gas: 287.0 };
    let mut st = uniform_eqair_state(&g, 0.5, 20.0, 5.0e4);
    let u0 = st.mx[0] / st.rho[0];
    for _ in 0..10 {
        advance2d_model_rk2(&mut st, &g, model, 0.4, true, &bc, 1, None).unwrap();
    }
    let u1 = st.mx[0] / st.rho[0];
    assert!(
        u1 > u0,
        "the west edge velocity fell from {u0} to {u1}, the reservoir feeds nothing"
    );
}
