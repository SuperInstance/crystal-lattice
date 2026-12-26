//! Checked against plane geometry and textbook d-spacing formulas
//! (Cullity & Stock, Elements of X-Ray Diffraction, appendix 3), fixed seed.
use crystal_lattice::*;

type V = (f64, f64, f64);
fn sub(a: V, b: V) -> V {
    (a.0 - b.0, a.1 - b.1, a.2 - b.2)
}
fn dot(a: V, b: V) -> f64 {
    a.0 * b.0 + a.1 * b.1 + a.2 * b.2
}
fn cross(a: V, b: V) -> V {
    (
        a.1 * b.2 - a.2 * b.1,
        a.2 * b.0 - a.0 * b.2,
        a.0 * b.1 - a.1 * b.0,
    )
}

struct Rng(u64);
impl Rng {
    fn f(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        lo + (hi - lo) * (self.0 % 1_000_000) as f64 / 1e6
    }
}

#[test]
fn random_cells_match_plane_geometry() {
    let mut r = Rng(9);
    let mut cells = 0;
    while cells < 2000 {
        let mut cell = UnitCell::orthorhombic(r.f(1.0, 9.0), r.f(1.0, 9.0), r.f(1.0, 9.0));
        (cell.alpha, cell.beta, cell.gamma) = (r.f(0.5, 2.6), r.f(0.5, 2.6), r.f(0.5, 2.6));
        if !cell.is_valid() {
            assert_eq!(cell.volume(), None);
            continue;
        }
        cells += 1;
        let at = |x, y, z| cell.fractional_to_cartesian(x, y, z).unwrap();
        let (a, b, c) = (at(1.0, 0.0, 0.0), at(0.0, 1.0, 0.0), at(0.0, 0.0, 1.0));
        // The edges have the stated lengths and angles.
        for (u, v, want) in [(b, c, cell.alpha), (a, c, cell.beta), (a, b, cell.gamma)] {
            let got = (dot(u, v) / (dot(u, u) * dot(v, v)).sqrt()).acos();
            assert!((got - want).abs() < 1e-7);
        }
        assert!((dot(a, a).sqrt() - cell.a).abs() < 1e-9);
        assert!((dot(c, c).sqrt() - cell.c).abs() < 1e-9);
        assert!((dot(a, cross(b, c)) - cell.volume().unwrap()).abs() < 1e-7);
        let area = |u, v| dot(cross(u, v), cross(u, v)).sqrt();
        let want = 2.0 * (area(a, b) + area(b, c) + area(a, c));
        assert!((cell.surface_area().unwrap() - want).abs() < 1e-7);
        // Plane (hkl) cuts the edges at a/h, b/k, c/l.
        let (h, k, l) = (r.f(1.0, 5.0) as i32, r.f(1.0, 5.0) as i32, 1);
        let p = at(1.0 / h as f64, 0.0, 0.0);
        let n = cross(
            sub(at(0.0, 1.0 / k as f64, 0.0), p),
            sub(at(0.0, 0.0, 1.0 / l as f64), p),
        );
        let d = dot(n, p).abs() / dot(n, n).sqrt();
        let m = Miller::new(h, k, l);
        assert!((m.spacing(&cell).unwrap() - d).abs() < 1e-7);
        let unit = m.normal(&cell).unwrap();
        assert!((dot(unit, n).abs() / dot(n, n).sqrt() - 1.0).abs() < 1e-7);
    }
}

#[test]
fn textbook_hexagonal_spacing() {
    let cell = UnitCell::hexagonal(2.5, 4.1);
    for h in -3..=3 {
        for k in -3..=3 {
            for l in 1..=3 {
                let want = (4.0 * (h * h + h * k + k * k) as f64 / (3.0 * 2.5 * 2.5)
                    + (l * l) as f64 / (4.1 * 4.1))
                    .powf(-0.5);
                let got = Miller::new(h, k, l).spacing(&cell).unwrap();
                assert!((got - want).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn parallel_means_one_is_a_multiple() {
    let all: Vec<[i32; 3]> = (0..125)
        .map(|i| [i / 25 - 2, i / 5 % 5 - 2, i % 5 - 2])
        .collect();
    for &p in &all {
        for &q in &all {
            let c = cross(
                (p[0] as f64, p[1] as f64, p[2] as f64),
                (q[0] as f64, q[1] as f64, q[2] as f64),
            );
            let want = p != [0; 3] && q != [0; 3] && c == (0.0, 0.0, 0.0);
            let got = Miller::new(p[0], p[1], p[2]).is_parallel_to(&Miller::new(q[0], q[1], q[2]));
            assert_eq!(got, want, "{p:?} {q:?}");
        }
    }
}

#[test]
fn large_indices_do_not_overflow() {
    let big = Miller::new(i32::MIN, i32::MIN, i32::MIN);
    assert_eq!(big.magnitude_squared(), 3 << 62);
    assert_eq!(big.sum(), 3 * i64::from(i32::MIN));
    assert!(big.normal(&UnitCell::cubic(1.0)).is_some());
    assert_eq!(big.zone_axis(&Miller::new(1, i32::MAX, 1)), None);
}

#[test]
fn symmetry_orders_are_exact() {
    use SymmetryOp::*;
    for op in [
        Identity,
        Inversion,
        Rotation2,
        Rotation3,
        Rotation4,
        Rotation6,
        Mirror,
        Rotoinversion2,
        Rotoinversion3,
        Rotoinversion4,
        Rotoinversion6,
    ] {
        let mut p = (0.3, 0.5, 0.7);
        for n in 1..=op.order() {
            p = op.apply_to(p.0, p.1, p.2);
            let d = sub(p, (0.3, 0.5, 0.7));
            assert_eq!(dot(d, d) < 1e-20, n == op.order(), "{op:?} {n}");
        }
    }
}
