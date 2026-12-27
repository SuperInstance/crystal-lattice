//! Basic example for `crystal-lattice`, from the README quick-start (verified as a doctest where the crate includes it).
#![allow(unused_variables, unused_mut)]

use crystal_lattice::{Miller, UnitCell};

fn main() {
    let cell = UnitCell::hexagonal(2.95, 4.68);
    let d = Miller::new(1, 0, 0).spacing(&cell).unwrap();
    assert!((d - 2.95 * 3f64.sqrt() / 2.0).abs() < 1e-9);
    assert!(cell.volume().is_some());
    println!("crystal-lattice basic example ok");
}
