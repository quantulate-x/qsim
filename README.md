# Quantulatex QSim

CPU quantum simulation backends for Quantulatex.

## Initial stabilizer backend

The first backend is a pure-Rust stabilizer-state simulator using signed Pauli generators. It stores an $n$-generator tableau with $O(n^2)$ bits rather than allocating a $2^n$ state vector. Each generator's X and Z vectors are packed into `u64` words, so bitwise row multiplication and commutation-parity calculations operate a machine word at a time. Tests cover widths on both sides of 64-bit boundaries.

Initial support:

- Clifford gates: I, X, Y, Z, H, S, Sdg, CZ, and SWAP.
- One-control I, X, Y, and Z operations, including negative controls.
- Computational-basis (Z) measurement with state collapse.
- Reset through measurement and conditional X.
- Barriers as state-preserving operations.
- QCI backend capability preflight before execution.

T, Tdg, arbitrary rotations, multi-controlled operations, controlled non-Pauli gates, and dynamic classical conditions are not supported by this backend. Unsupported operations are rejected before simulation starts.

## Reproducibility

Measurement randomness is initialized from a caller-provided 64-bit seed using a local SplitMix64 stream. Replays are deterministic for the same crate version and seed. Cross-version and cross-backend bit-for-bit compatibility is not promised.

## Correctness validation

The test suite includes a randomized differential check against QCI's state-vector reference: 32 reproducibly generated Clifford circuits (2–5 qubits, 24–56 gates each) are sampled for 768 shots each. The observed computational-basis distributions are compared using total variation distance with a fixed test threshold. A separate randomized invariant test checks Hermiticity, pairwise commutation, and generator independence after each generated Clifford operation and each measurement collapse. These checks exercise internal tableau consistency in addition to output-distribution comparison. This is test coverage for the implemented subset, not a proof of correctness for every circuit or every backend operation.

## Development

```sh
cargo fmt --all -- --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-targets
```

QSim consumes the versioned circuit model from [QCI](https://github.com/quantulatex/qci).

## Multi-shot execution

Use `StabilizerSimulator::run_shots(&circuit, shots, seed)` to execute independent
shots from the all-zero initial state. QCI validation and backend capability
preflight run once per batch; one stabilizer tableau and measurement workspace
are allocated for the batch and reinitialized in place for each independent shot.
Each shot retains its own classical register, measurement list, and generator
diagnostics in the returned ordered `Vec<SimulationResult>`. The measurement
list reserves capacity from the circuit's measurement-operation count before
execution, avoiding incremental growth while recording a shot. A zero-shot batch
returns an empty vector after validating the circuit.

A deterministic SplitMix64 stream derives one seed per shot from the supplied
batch seed. Repeating the same request with the same crate version and seed
replays the same ordered results. This API is synchronous and currently returns
per-shot details rather than aggregated counts.

### Aggregated shot counts

For workloads that only need measurement statistics, use
`StabilizerSimulator::run_shots_counts(&circuit, shots, seed)`. It returns
`ShotCounts`, whose `counts` map is keyed by the complete classical register
(`Vec<bool>`, with index zero as the lowest-index classical bit). The
`probability(&[...])` method returns the empirical probability for an observed
bit string. Unlike `run_shots`, this API does not retain one full
`SimulationResult` per shot. It executes shots sequentially while reusing one stabilizer tableau and one classical-register scratch buffer across shots. The simulator also retains its deterministic-measurement elimination basis and Pauli scratch rows across measurements, reusing allocated basis rows rather than rebuilding the workspace for every deterministic measurement. Basis reduction now advances directly to each row's leading non-identity X/Z bit instead of scanning every tableau column one by one; this skips empty pivot columns while preserving the same full 2n-bit Pauli-space elimination. The completed row-echelon basis is cached across consecutive deterministic measurements because those measurements do not change the stabilizer state. Any non-identity gate, random measurement collapse, or new shot invalidates the cache before it can be reused. It does not construct per-shot `SimulationResult`, measurement diagnostics, or generator strings; a bit-vector key is cloned only when a new distinct outcome is first observed. Parallel execution remains a future optimization.


## QCI data path

QSim uses the QCI typed Rust API directly. Its QCI dependency is built with default features disabled, so the optional Serde/JSON adapter is not pulled into the QSim dependency graph. Circuit validation and simulation do not serialize circuits.
