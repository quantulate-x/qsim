use num_complex::Complex64;
use quantulatex_qci::{Circuit, Control, Gate, GateOperation, Operation, ValidationError};
use crate::MeasurementResult;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum ExecutionError {
    #[error("cannot allocate state vector for {0} qubits")] TooManyQubits(u32),
    #[error("state-vector allocation failed: {0}")] AllocationFailed(String),
    #[error("invalid circuit: {0}")] InvalidCircuit(#[from] ValidationError),
    #[error("operation {0}: measurement/reset is not supported by the state-vector runner")] UnsupportedOperation(usize),
    #[error("unsupported required QCI feature: {0}")]
    UnsupportedRequiredFeature(String),
    #[error("invalid quantum state encountered during trajectory execution")]
    InvalidState,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TrajectoryResult {
    pub state: Vec<Complex64>,
    pub classical_bits: Vec<bool>,
    pub measurements: Vec<MeasurementResult>,
}

struct SplitMix64 { state: u64 }

impl SplitMix64 {
    fn new(seed: u64) -> Self { Self { state: seed } }
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / 9007199254740992.0)
    }
}


fn validate_required_features(circuit: &Circuit, supported: &[&str]) -> Result<(), ExecutionError> {
    for feature in &circuit.required_features {
        if !supported.contains(&feature.as_str()) {
            return Err(ExecutionError::UnsupportedRequiredFeature(feature.clone()));
        }
    }
    Ok(())
}

/// Executes a single deterministic trajectory. The seed initializes the
/// reference runner's SplitMix64 stream; the circuit itself stores no RNG state.
pub fn run_trajectory(circuit: &Circuit, seed: u64) -> Result<TrajectoryResult, ExecutionError> {
    circuit.validate().map_err(ExecutionError::InvalidCircuit)?;
    validate_required_features(circuit, &["dynamic.measurement", "dynamic.reset"])?;
    if circuit.num_qubits >= usize::BITS {
        return Err(ExecutionError::TooManyQubits(circuit.num_qubits));
    }
    let dimension = 1usize.checked_shl(circuit.num_qubits)
        .ok_or(ExecutionError::TooManyQubits(circuit.num_qubits))?;
    let mut state = Vec::new();
    state.try_reserve_exact(dimension)
        .map_err(|e| ExecutionError::AllocationFailed(e.to_string()))?;
    state.resize(dimension, Complex64::new(0.0, 0.0));
    state[0] = Complex64::new(1.0, 0.0);

    let mut classical_bits = Vec::new();
    classical_bits.try_reserve_exact(circuit.num_clbits as usize)
        .map_err(|e| ExecutionError::AllocationFailed(e.to_string()))?;
    classical_bits.resize(circuit.num_clbits as usize, false);

    let mut rng = SplitMix64::new(seed);
    let mut measurements = Vec::new();
    for (operation_index, operation) in circuit.operations.iter().enumerate() {
        match operation {
            Operation::Gate(gate) => apply_gate(&mut state, gate),
            Operation::Barrier { .. } => {}
            Operation::Measure { qubit, target, .. } => {
                let value = sample_and_collapse(&mut state, *qubit, &mut rng)?;
                classical_bits[*target as usize] = value;
                measurements.push(MeasurementResult {
                    operation_index, qubit: *qubit, target: *target, value,
                });
            }
            Operation::Reset { qubit, .. } => {
                if sample_and_collapse(&mut state, *qubit, &mut rng)? {
                    apply_gate(&mut state, &GateOperation::new(Gate::X, vec![*qubit]));
                }
            }
        }
    }
    Ok(TrajectoryResult { state, classical_bits, measurements })
}

fn sample_and_collapse(
    state: &mut [Complex64],
    qubit: u32,
    rng: &mut SplitMix64,
) -> Result<bool, ExecutionError> {
    let mask = 1usize << qubit;
    let total: f64 = state.iter().map(|a| a.norm_sqr()).sum();
    if !total.is_finite() || total <= 0.0 { return Err(ExecutionError::InvalidState); }
    let one: f64 = state.iter().enumerate()
        .filter(|(index, _)| index & mask != 0)
        .map(|(_, amplitude)| amplitude.norm_sqr())
        .sum();
    let probability_one = (one / total).clamp(0.0, 1.0);
    let outcome = rng.next_f64() < probability_one;
    let branch_probability = if outcome { probability_one } else { 1.0 - probability_one };
    if branch_probability <= 0.0 { return Err(ExecutionError::InvalidState); }
    let normalization = (total * branch_probability).sqrt();
    for (index, amplitude) in state.iter_mut().enumerate() {
        if ((index & mask) != 0) == outcome {
            *amplitude /= normalization;
        } else {
            *amplitude = Complex64::new(0.0, 0.0);
        }
    }
    Ok(outcome)
}

/// Exact small state-vector reference runner. Qubit 0 is the least-significant bit.
pub fn run_statevector(circuit: &Circuit) -> Result<Vec<Complex64>, ExecutionError> {
    circuit.validate().map_err(ExecutionError::InvalidCircuit)?;
    validate_required_features(circuit, &[])?;
    if circuit.num_qubits >= usize::BITS { return Err(ExecutionError::TooManyQubits(circuit.num_qubits)); }
    if let Some((index, _)) = circuit.operations.iter().enumerate().find(|(_, op)| {
        matches!(op, Operation::Measure { .. } | Operation::Reset { .. })
    }) {
        return Err(ExecutionError::UnsupportedOperation(index));
    }
    let size = 1usize.checked_shl(circuit.num_qubits).ok_or(ExecutionError::TooManyQubits(circuit.num_qubits))?;
    let mut state = Vec::new();
    state.try_reserve_exact(size).map_err(|e| ExecutionError::AllocationFailed(e.to_string()))?;
    state.resize(size, Complex64::new(0.0, 0.0));
    state[0] = Complex64::new(1.0, 0.0);
    for (index, op) in circuit.operations.iter().enumerate() {
        match op {
            Operation::Gate(g) => apply_gate(&mut state, g),
            Operation::Barrier { .. } => {},
            Operation::Measure { .. } | Operation::Reset { .. } => return Err(ExecutionError::UnsupportedOperation(index)),
        }
    }
    Ok(state)
}

fn controls_match(index: usize, controls: &[Control]) -> bool {
    controls.iter().all(|c| (((index >> c.qubit) & 1) != 0) == c.value)
}

fn apply_gate(state: &mut [Complex64], op: &GateOperation) {
    let a = op.targets[0] as usize;
    match op.gate {
        Gate::Cz => {
            let b = op.targets[1] as usize;
            for (i, amplitude) in state.iter_mut().enumerate() {
                if ((i >> a) & 1) == 1 && ((i >> b) & 1) == 1 && controls_match(i, &op.controls) { *amplitude = -*amplitude; }
            }
        }
        Gate::Swap => {
            let b = op.targets[1] as usize;
            for i in 0..state.len() {
                if ((i >> a) & 1) == 0 && ((i >> b) & 1) == 1 && controls_match(i, &op.controls) {
                    state.swap(i, i ^ (1usize << a) ^ (1usize << b));
                }
            }
        }
        gate => {
            let m = matrix(gate, op.params.first().map(|p| p.value).unwrap_or(0.0));
            let mask = 1usize << a;
            for base in 0..state.len() {
                if base & mask == 0 && controls_match(base, &op.controls) {
                    let i0 = base; let i1 = base | mask;
                    let v0 = state[i0]; let v1 = state[i1];
                    state[i0] = m[0][0] * v0 + m[0][1] * v1;
                    state[i1] = m[1][0] * v0 + m[1][1] * v1;
                }
            }
        }
    }
}

fn matrix(g: Gate, theta: f64) -> [[Complex64; 2]; 2] {
    let z = Complex64::new(0.0, 0.0); let o = Complex64::new(1.0, 0.0);
    let i = Complex64::new(0.0, 1.0); let mi = -i;
    match g {
        Gate::I => [[o,z],[z,o]], Gate::X => [[z,o],[o,z]], Gate::Y => [[z,mi],[i,z]],
        Gate::Z => [[o,z],[z,-o]],
        Gate::H => { let h = Complex64::new(std::f64::consts::FRAC_1_SQRT_2,0.0); [[h,h],[h,-h]] },
        Gate::S => [[o,z],[z,i]], Gate::Sdg => [[o,z],[z,-i]],
        Gate::T => [[o,z],[z,Complex64::from_polar(1.0,std::f64::consts::FRAC_PI_4)]],
        Gate::Tdg => [[o,z],[z,Complex64::from_polar(1.0,-std::f64::consts::FRAC_PI_4)]],
        Gate::Rx => { let c=(theta/2.0).cos(); let s=(theta/2.0).sin(); let a=Complex64::new(c,0.0); let b=Complex64::new(0.0,-s); [[a,b],[b,a]] },
        Gate::Ry => { let c=(theta/2.0).cos(); let s=(theta/2.0).sin(); [[Complex64::new(c,0.0),Complex64::new(-s,0.0)],[Complex64::new(s,0.0),Complex64::new(c,0.0)]] },
        Gate::Rz => [[Complex64::from_polar(1.0,-theta/2.0),z],[z,Complex64::from_polar(1.0,theta/2.0)]],
        Gate::Cz | Gate::Swap => unreachable!(),
    }
}

