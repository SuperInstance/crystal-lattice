//! Proving-ground harness for `crystal-lattice`: runs the README quick-start workload
//! 20 times, asserting its checks every iteration, and prints a deterministic
//! iteration count plus measured wall time. Same count on every machine;
//! elapsed time is the measured part. See docs/THOR-PROVING-GROUND.md.
#![allow(unused_variables, unused_mut)]

use crystal_lattice::{Miller, UnitCell};

fn main() {
    let iterations: u64 = 20;
    let start = std::time::Instant::now();
    let mut count_checksum: u64 = 0;
    for i in 0..iterations {
        count_checksum += i + 1;
        let cell = UnitCell::hexagonal(2.95, 4.68);
        let d = Miller::new(1, 0, 0).spacing(&cell).unwrap();
        assert!((d - 2.95 * 3f64.sqrt() / 2.0).abs() < 1e-9);
        assert!(cell.volume().is_some());
    }
    let elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
    println!(
        "proving_ground crate=crystal-lattice iterations={iterations} count_checksum={count_checksum} elapsed_ms={elapsed_ms:.3}"
    );
}
