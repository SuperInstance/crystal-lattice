# crystal-lattice

[![License](https://img.shields.io/badge/license-MIT-blue)] [![SuperInstance](https://img.shields.io/badge/SuperInstance-Fleet-purple)] [![GitHub](https://img.shields.io/badge/GitHub-SuperInstance-lightgrey)]



---

## Quick Start

```bash
git clone https://github.com/SuperInstance/crystal-lattice
cd crystal-lattice
```

## What it does

Unit cells (any triclinic cell), the 14 Bravais types, Miller planes, defect
records and point symmetry operations about the z axis. Angles are in radians.
Impossible cells give `None`.

```rust
use crystal_lattice::{Miller, UnitCell};

let cell = UnitCell::hexagonal(2.95, 4.68);
let d = Miller::new(1, 0, 0).spacing(&cell).unwrap();
assert!((d - 2.95 * 3f64.sqrt() / 2.0).abs() < 1e-9);
assert!(cell.volume().is_some());
```

## About

Part of the [SuperInstance](https://github.com/SuperInstance) fleet ecosystem — a distributed cognitive agent orchestration platform built across ARM64 and x86_64 clusters.

### Related Fleet Repos

- [⏱️ tminus-dispatcher](https://github.com/SuperInstance/tminus-dispatcher) — Temporal heartbeat for agent coordination
- [🔌 tminus-client](https://github.com/SuperInstance/tminus-client) — Client SDK + CLI
- [🌉 fleet-bridge](https://github.com/SuperInstance/fleet-bridge) — A2A dual-transport communication
- [🎼 symphony-runtime](https://github.com/SuperInstance/symphony-runtime) — Cognitive orchestration grammar
- [🧠 composite-headspace](https://github.com/SuperInstance/composite-headspace) — Dual-shell parallel reasoning
- [📡 i2i-bottle-agent](https://github.com/SuperInstance/i2i-bottle-agent) — Inter-agent bottle protocol
- [🧮 constraint-tminus-bridge](https://github.com/SuperInstance/constraint-tminus-bridge) — Constraint networks for agent alignment
- [🎻 symphony-orchestrator](https://github.com/SuperInstance/symphony-orchestrator) — Full stack orchestrator

## Installation

```toml
[dependencies]
crystal-lattice = "0.2"
```

## Limitations

This is a 0.x research-grade crate: the API may change between minor versions, and it has not been independently audited. Where results are numerical, they are computed in floating point with tolerances, so validate against your own references before relying on them in production.

## Links

- API docs: https://docs.rs/crystal-lattice
- crates.io: https://crates.io/crates/crystal-lattice

## License

MIT

---

*🦀 Part of the **SuperInstance Fleet** — The crab inherits the shell. The forge shapes the steel.*
