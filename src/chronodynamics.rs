//! Quasistatic radial thin-shell optics and finite circulating tactical registers.
//!
//! Lengths in the optical model are metres. Each exterior leg ends at the next
//! throat. The amplitude is the square root of the van Vleck determinant, with
//! one factor R/2l per defocusing: Kim and Thorne (Phys. Rev. D 43, 3929) Eqs.
//! (5), (24), (48) and (64), and Visser (gr-qc/9311026).
//!
//! Three different sizes of the vacuum polarization are computed, and they do
//! not agree on a ten-gate interstellar ring:
//!
//! * `log_metric_perturbation`: the integrated metric perturbation
//!   2 l_P^2 sqrt(Delta) / s^2. This is the quantity Kim and Thorne (Eq. 9c,
//!   with sigma = s^2/2 ~ D dt from Eq. 6a) and Hawking (Phys. Rev. D 46, 603,
//!   Sec. VI) both use to judge back-reaction.
//! * `log_disruption`: the invariant scalar hbar sqrt(Delta) / s^4 of Visser's
//!   Roman-ring Eq. (1) against a support stress hbar / (l_P^2 R^2). This
//!   comparison, and the rule that equality pinches the throat, are this
//!   repository's constitutive model. Neither paper states them.
//! * `log_mouth_frame_energy_factor`: the extra factor 1 + 4 T^2 / s^2 that the
//!   tensor eta - 4 t t of Visser's Eqs. (3) and (10) puts on the energy density
//!   in the rest frame of the mouths. It is the frame dependence Kim and Thorne
//!   show as 1 / (D dt^3) in Eq. (8), where the invariant scalar is 1 / (D dt)^2.
//!
//! Two different cutoffs exist as well. `reliability_m` is Visser's invariant
//! one (gr-qc/9702043, gr-qc/9702041): sqrt(l^2 - T^2) = l_P per cell, so
//! s = N l_P. It is of the kind Hawking argues for (invariant interval of order
//! l_P). Kim and Thorne instead stop at dt ~ l_P in the rest frame of a mouth,
//! which is the much larger invariant length `kim_thorne_cutoff_m`.

use std::f64::consts::LN_2;

pub const PLANCK_LENGTH_M: f64 = 1.616_255e-35;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum CausalityAxiom {
    #[default]
    SemiclassicalVisser,
    ChronodynamicLatch,
    NovikovSelfConsistent,
    DeutschQuantumFixedPoint,
}

fn log_add(a: f64, b: f64) -> f64 {
    let largest = a.max(b);
    if largest == f64::NEG_INFINITY {
        return largest;
    }
    largest + (-(a - b).abs()).exp().ln_1p()
}

/// Natural logarithms of the four entries (zero is represented by -infinity).
/// The radial defocusing product has nonnegative entries, so no cancellation
/// occurs even when a long ring's ordinary monodromy overflows.
#[derive(Clone, Copy, Debug)]
pub struct JacobiTransfer {
    pub log_entries: [[f64; 2]; 2],
}

impl JacobiTransfer {
    const IDENTITY: Self = Self {
        log_entries: [[0.0, f64::NEG_INFINITY], [f64::NEG_INFINITY, 0.0]],
    };

    fn cell(length: f64, next_radius: f64) -> Self {
        let b = length.ln();
        let c = LN_2 - next_radius.ln();
        // K_(i+1) P_i
        Self {
            log_entries: [[0.0, b], [c, log_add(0.0, b + c)]],
        }
    }

    fn times(self, rhs: Self) -> Self {
        let a = self.log_entries;
        let b = rhs.log_entries;
        Self {
            log_entries: std::array::from_fn(|i| {
                std::array::from_fn(|j| log_add(a[i][0] + b[0][j], a[i][1] + b[1][j]))
            }),
        }
    }

    // acosh(tr M / 2) = asinh(sqrt((A-D)^2/4 + B*C)) by unimodularity.
    // This form also resolves very weak kicks where tr M rounds to two.
    fn exponent(self) -> f64 {
        let [[a, b], [c, d]] = self.log_entries;
        let log_abs_diff = a.max(d) + (-(-(a - d).abs()).exp_m1()).ln();
        let log_sinh = 0.5 * log_add(2.0 * (log_abs_diff - LN_2), b + c);
        if log_sinh > 20.0 {
            log_sinh + LN_2
        } else {
            log_sinh.exp().asinh()
        }
    }
}

#[derive(Debug, Clone)]
pub struct ThroatOptics {
    pub monodromy: JacobiTransfer,
    pub log_sqrt_delta: f64,
    pub log_s_star_m: f64,
}

impl ThroatOptics {
    /// log(K sqrt(Delta) l_P^2 R^2 / s^4), for positive invariant length s.
    pub fn log_disruption(&self, s_m: f64) -> f64 {
        4.0 * (self.log_s_star_m - s_m.ln())
    }

    /// Primitive image, integrated scalar estimate log(2 l_P^2 sqrt(Delta) / s^2).
    pub fn log_metric_perturbation(&self, s_m: f64) -> f64 {
        LN_2 + self.log_sqrt_delta + 2.0 * (PLANCK_LENGTH_M.ln() - s_m.ln())
    }
}

#[derive(Debug, Clone)]
pub struct RadialCycle {
    pub throats: Vec<ThroatOptics>,
    /// Primitive winding reliability scale N l_P. The simple cutoff is PLANCK_LENGTH_M.
    pub reliability_m: f64,
    /// Total exterior length L of one circuit.
    pub length_m: f64,
    exponent: f64,
}

impl RadialCycle {
    /// Invariant length s = sqrt(2 L l_P) of the primitive orbit when an
    /// observer at rest with the mouths is one Planck time from the horizon
    /// (Kim and Thorne Eq. 6a with dt = l_P and D = L).
    pub fn kim_thorne_cutoff_m(&self) -> f64 {
        (2.0 * self.length_m * PLANCK_LENGTH_M).sqrt()
    }

    /// log(1 + 4 T^2 / s^2) with T^2 = L^2 - s^2: mouth-frame energy density of
    /// eta - 4 t t over the invariant scalar, for s below L.
    pub fn log_mouth_frame_energy_factor(&self, s_m: f64) -> f64 {
        let ratio = self.length_m / s_m;
        (4.0 * ratio * ratio - 3.0).ln()
    }

    pub fn winding_reliability_m(&self, n: usize) -> Result<f64, &'static str> {
        if n == 0 {
            return Err("a winding must contain at least one circuit");
        }
        Ok(n as f64 * self.reliability_m)
    }

    /// log(nL / (B_k U_(n-1)(chi))). U_(n-1)(cosh h) = sinh(nh)/sinh h.
    pub fn log_winding_amplitude(&self, k: usize, n: usize) -> Result<f64, &'static str> {
        let base = self
            .throats
            .get(k)
            .ok_or("unknown throat cut")?
            .log_sqrt_delta;
        if n == 0 {
            return Err("a winding must contain at least one circuit");
        }
        let h = self.exponent;
        if h == 0.0 || n == 1 {
            return Ok(base);
        }
        let laps = n as f64;
        let log_u =
            (laps - 1.0) * h + (-(-2.0 * laps * h).exp_m1()).ln() - (-(-2.0 * h).exp_m1()).ln();
        Ok(base + laps.ln() - log_u)
    }

    /// All mouths reaching the earliest material threshold on a decreasing-s approach.
    /// Empty at or below the winding reliability boundary. The tie tolerance covers
    /// rounding differences from cyclic parenthesization of the same optical cells.
    pub fn first_disruptions(&self) -> Vec<usize> {
        let peak = self
            .throats
            .iter()
            .map(|t| t.log_s_star_m)
            .fold(f64::NEG_INFINITY, f64::max);
        let boundary = self.reliability_m.ln();
        if peak <= boundary {
            return Vec::new();
        }
        let tol = 16.0 * f64::EPSILON * (1.0 + peak.abs() + self.throats.len() as f64);
        self.throats
            .iter()
            .enumerate()
            .filter_map(|(i, t)| {
                (t.log_s_star_m > boundary && peak - t.log_s_star_m <= tol).then_some(i)
            })
            .collect()
    }
}

/// Every cut uses the same cells. Prefix and suffix products supply all cyclic
/// permutations in linear time. K includes the chosen local tensor projection
/// and support coefficient, with the primitive orbit dominant.
pub fn analyze_radial_cycle(
    radii_m: &[f64],
    legs_m: &[f64],
    support_coefficients: &[f64],
) -> Result<RadialCycle, &'static str> {
    let n = radii_m.len();
    if n == 0 || legs_m.len() != n || support_coefficients.len() != n {
        return Err("each throat needs a radius, an outgoing leg and a support coefficient");
    }
    if radii_m
        .iter()
        .chain(legs_m)
        .chain(support_coefficients)
        .any(|&v| !v.is_finite() || v <= 0.0)
    {
        return Err("radial optics requires finite positive lengths, radii and coefficients");
    }
    let cells: Vec<_> = (0..n)
        .map(|i| JacobiTransfer::cell(legs_m[i], radii_m[(i + 1) % n]))
        .collect();
    let mut prefix = vec![JacobiTransfer::IDENTITY; n];
    for i in 1..n {
        prefix[i] = cells[i - 1].times(prefix[i - 1]);
    }
    let log_length = legs_m
        .iter()
        .fold(f64::NEG_INFINITY, |l, x| log_add(l, x.ln()));
    let mut suffix = JacobiTransfer::IDENTITY;
    let mut throats = Vec::with_capacity(n);
    for i in (0..n).rev() {
        suffix = suffix.times(cells[i]);
        let monodromy = prefix[i].times(suffix);
        let log_sqrt_delta = log_length - monodromy.log_entries[0][1];
        let log_s_star_m = 0.25 * (support_coefficients[i].ln() + log_sqrt_delta)
            + 0.5 * (PLANCK_LENGTH_M.ln() + radii_m[i].ln());
        throats.push(ThroatOptics {
            monodromy,
            log_sqrt_delta,
            log_s_star_m,
        });
    }
    throats.reverse();
    Ok(RadialCycle {
        throats,
        exponent: suffix.exponent(),
        reliability_m: n as f64 * PLANCK_LENGTH_M,
        length_m: log_length.exp(),
    })
}

/// Boolean scattering at one event slot. Inputs carry prepared exterior facts
/// or previously committed records. Other operands name incoming signal slots.
#[derive(Clone, Copy, Debug)]
pub enum LocalRule {
    Input(bool),
    Copy(usize),
    Not(usize),
    And(usize, usize),
    Or(usize, usize),
    Xor(usize, usize),
}

impl LocalRule {
    fn operands(self) -> [Option<usize>; 2] {
        match self {
            Self::Input(_) => [None, None],
            Self::Copy(a) | Self::Not(a) => [Some(a), None],
            Self::And(a, b) | Self::Or(a, b) | Self::Xor(a, b) => [Some(a), Some(b)],
        }
    }

    fn evaluate(self, read: impl Fn(usize) -> bool) -> bool {
        match self {
            Self::Input(value) => value,
            Self::Copy(a) => read(a),
            Self::Not(a) => !read(a),
            Self::And(a, b) => read(a) && read(b),
            Self::Or(a, b) => read(a) || read(b),
            Self::Xor(a, b) => read(a) ^ read(b),
        }
    }
}

#[derive(Clone, Debug)]
pub struct TacticalEncounter {
    pub slots: Vec<LocalRule>,
    /// Readers of cut[j] see bit j of the assumed input word. At the far side
    /// of that cut, the slot's scattering rule computes bit j of the return.
    pub cut: Vec<usize>,
}

#[derive(Debug)]
pub struct CompiledEncounter {
    pub returns: Vec<usize>,
    program: Vec<(usize, LocalRule)>,
    cut_bits: Vec<Option<usize>>,
}

impl TacticalEncounter {
    /// Open the selected feedback wires, check that every remaining dependency
    /// is acyclic, and compose the local scattering maps for each input word.
    pub fn compile(&self) -> Result<CompiledEncounter, &'static str> {
        let n = self.slots.len();
        let mut cut_bits = vec![None; n];
        for (bit, &slot) in self.cut.iter().enumerate() {
            let assigned = cut_bits
                .get_mut(slot)
                .ok_or("cut references unknown slot")?;
            if assigned.replace(bit).is_some() {
                return Err("feedback slot cut twice");
            }
        }
        let mut consumers = vec![Vec::new(); n];
        let mut pending = vec![0; n];
        for (i, rule) in self.slots.iter().enumerate() {
            for source in rule.operands().into_iter().flatten() {
                if source >= n {
                    return Err("scattering rule reads unknown slot");
                }
                if cut_bits[source].is_none() {
                    pending[i] += 1;
                    consumers[source].push(i);
                }
            }
        }
        let mut ready: Vec<_> = (0..n).filter(|&i| pending[i] == 0).collect();
        let mut program = Vec::with_capacity(n);
        while let Some(i) = ready.pop() {
            program.push((i, self.slots[i]));
            for &j in &consumers[i] {
                pending[j] -= 1;
                if pending[j] == 0 {
                    ready.push(j);
                }
            }
        }
        if program.len() != n {
            return Err("encounter has an uncut feedback loop");
        }

        if self.cut.len() >= usize::BITS as usize {
            return Err("cut word exceeds addressable memory");
        }
        let words = 1usize << self.cut.len();
        let mut compiled = CompiledEncounter {
            returns: Vec::new(),
            program,
            cut_bits,
        };
        compiled
            .returns
            .try_reserve_exact(words)
            .map_err(|_| "return table exceeds available memory")?;
        let mut scattered = vec![false; n];
        for word in 0..words {
            compiled.scatter(word, &mut scattered);
            let returned = self.cut.iter().enumerate().fold(0, |bits, (j, &slot)| {
                bits | ((scattered[slot] as usize) << j)
            });
            compiled.returns.push(returned);
        }
        Ok(compiled)
    }
}

impl CompiledEncounter {
    fn scatter(&self, word: usize, scattered: &mut [bool]) {
        for &(slot, rule) in &self.program {
            scattered[slot] = rule.evaluate(|source| match self.cut_bits[source] {
                Some(j) => word & (1 << j) != 0,
                None => scattered[source],
            });
        }
    }

    /// Replay the local decisions for an assumed or selected input word.
    pub fn transcript(&self, word: usize) -> Option<Vec<bool>> {
        if word >= self.returns.len() {
            return None;
        }
        let mut scattered = vec![false; self.cut_bits.len()];
        self.scatter(word, &mut scattered);
        Some(scattered)
    }

    pub fn output(&self, word: usize, slot: usize) -> Option<bool> {
        self.transcript(word)?.get(slot).copied()
    }
}

fn check_return_map(returns: &[usize]) -> Result<(), &'static str> {
    if returns.is_empty() || returns.iter().any(|&x| x >= returns.len()) {
        Err("each cut assignment must return another assignment of the same register")
    } else {
        Ok(())
    }
}

/// Cut the feedback wires, then evaluate the resulting acyclic scattering circuit
/// once per joint input assignment. The table may couple multiple bits. Committed
/// observations can be enforced on any subset of their slots.
pub fn consistent_histories(
    returns: &[usize],
    compatible: impl Fn(usize) -> bool,
) -> Result<Vec<usize>, &'static str> {
    check_return_map(returns)?;
    Ok((0..returns.len())
        .filter(|&x| returns[x] == x && compatible(x))
        .collect())
}

pub fn solve_novikov(
    returns: &[usize],
    committed: Option<usize>,
) -> Result<Vec<usize>, &'static str> {
    if committed.is_some_and(|x| x >= returns.len()) {
        return Err("unknown committed assignment");
    }
    consistent_histories(returns, |x| committed.is_none_or(|known| known == x))
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    fn real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }
    fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }
}

impl std::ops::Mul for Complex {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            re: self.re * b.re - self.im * b.im,
            im: self.re * b.im + self.im * b.re,
        }
    }
}

type Matrix = Vec<Complex>;

fn axpy(target: &mut [Complex], alpha: f64, v: &[Complex]) {
    for (x, y) in target.iter_mut().zip(v) {
        x.re += alpha * y.re;
        x.im += alpha * y.im;
    }
}

fn inner(a: &[Complex], b: &[Complex]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| x.re * y.re + x.im * y.im)
        .sum()
}

fn identity(d: usize, weight: f64) -> Matrix {
    let mut a = vec![Complex::default(); d * d];
    for i in 0..d {
        a[i * d + i] = Complex::real(weight);
    }
    a
}

fn adjoint(a: &[Complex], d: usize) -> Matrix {
    (0..d * d).map(|i| a[(i % d) * d + i / d].conj()).collect()
}

fn multiply(a: &[Complex], b: &[Complex], d: usize) -> Matrix {
    let mut out = vec![Complex::default(); d * d];
    for i in 0..d {
        for k in 0..d {
            let x = a[i * d + k];
            for j in 0..d {
                let value = x * b[k * d + j];
                out[i * d + j].re += value.re;
                out[i * d + j].im += value.im;
            }
        }
    }
    out
}

/// Effective channel after preparing exterior inputs and tracing over the
/// outgoing exterior system. Row-major Kraus matrices encode arbitrary complex
/// phases, noise, recording, and discarding. Completeness checks trace preservation.
#[derive(Debug, Clone)]
pub struct KrausChannel {
    dimension: usize,
    operators: Vec<(Matrix, Matrix)>,
}

impl KrausChannel {
    pub fn new(d: usize, operators: Vec<Vec<Complex>>) -> Result<Self, &'static str> {
        let size = d
            .checked_mul(d)
            .ok_or("quantum register dimension overflow")?;
        if !d.is_power_of_two()
            || operators.is_empty()
            || operators.iter().any(|k| {
                k.len() != size || k.iter().any(|z| !z.re.is_finite() || !z.im.is_finite())
            })
        {
            return Err("a qubit register needs square, finite Kraus operators");
        }
        let operators: Vec<_> = operators
            .into_iter()
            .map(|k| {
                let dag = adjoint(&k, d);
                (k, dag)
            })
            .collect();
        let mut error = identity(d, -1.0);
        for (k, dag) in &operators {
            axpy(&mut error, 1.0, &multiply(dag, k, d));
        }
        let residual = inner(&error, &error).sqrt();
        if !residual.is_finite() || residual > 5e-13 * (d as f64).sqrt() {
            return Err("Kraus operators must satisfy sum(K†K) = I");
        }
        Ok(Self {
            dimension: d,
            operators,
        })
    }

    fn apply(&self, a: &[Complex], heisenberg: bool) -> Matrix {
        let d = self.dimension;
        let mut sum = vec![Complex::default(); d * d];
        for (k, dag) in &self.operators {
            let (left, right) = if heisenberg { (dag, k) } else { (k, dag) };
            let term = multiply(&multiply(left, a, d), right, d);
            axpy(&mut sum, 1.0, &term);
        }
        sum
    }

    /// Hermitian constraints spanning the range of Phi†-I. A state fixes the
    /// circulating marginal iff every constraint has zero expectation in it.
    fn constraints(&self) -> Vec<Matrix> {
        let d = self.dimension;
        let mut basis = Vec::<Matrix>::new();
        for i in 0..d {
            for j in i..d {
                for imaginary in 0..(if i == j { 1 } else { 2 }) {
                    let mut probe = vec![Complex::default(); d * d];
                    let entry = if imaginary == 0 {
                        Complex::real(1.0)
                    } else {
                        Complex { re: 0.0, im: 1.0 }
                    };
                    probe[i * d + j] = entry;
                    probe[j * d + i] = entry.conj();
                    let mut row = self.apply(&probe, true);
                    axpy(&mut row, -1.0, &probe);
                    // Twice-modified Gram-Schmidt avoids amplifying roundoff on
                    // nearly redundant constraints.
                    for _ in 0..2 {
                        for q in &basis {
                            let coeff = inner(&row, q);
                            axpy(&mut row, -coeff, q);
                        }
                    }
                    let norm = inner(&row, &row).sqrt();
                    if norm > 32.0 * f64::EPSILON * d as f64 {
                        for z in &mut row {
                            z.re /= norm;
                            z.im /= norm;
                        }
                        basis.push(row);
                    }
                }
            }
        }
        basis
    }
}

#[derive(Debug, Clone)]
pub struct DeutschState {
    pub dimension: usize,
    /// Hermitian density operator, row-major in the tactical register basis.
    pub density: Vec<Complex>,
    pub entropy_nats: f64,
    pub residual: f64,
}

impl DeutschState {
    /// Born distribution when the exterior writes the incoming word to its record.
    pub fn probabilities(&self) -> Vec<f64> {
        (0..self.dimension)
            .map(|i| self.density[i * self.dimension + i].re)
            .collect()
    }
}

// Hermitian eigenfunctions through the real symmetric representation
// [[Re A, -Im A], [Im A, Re A]]. Each eigenvalue appears twice.
struct Spectrum {
    values: Vec<f64>,
    vectors: Vec<f64>,
}

impl Spectrum {
    fn of(a: &[Complex], d: usize) -> Result<Self, &'static str> {
        let n = 2 * d;
        let mut h = vec![0.0; n * n];
        let mut v = vec![0.0; n * n];
        for i in 0..d {
            for j in 0..d {
                let z = a[i * d + j];
                h[i * n + j] = z.re;
                h[(i + d) * n + j + d] = z.re;
                h[(i + d) * n + j] = z.im;
                h[i * n + j + d] = -z.im;
            }
        }
        for i in 0..n {
            v[i * n + i] = 1.0;
        }
        let scale = h.iter().fold(0.0_f64, |x, y| x.max(y.abs())).max(1.0);
        for _ in 0..64 {
            let mut rotated = false;
            for p in 0..n {
                for q in p + 1..n {
                    let off = h[p * n + q];
                    if off.abs() <= 4.0 * f64::EPSILON * scale {
                        continue;
                    }
                    let tau = (h[q * n + q] - h[p * n + p]) / (2.0 * off);
                    let t = tau.signum() / (tau.abs() + tau.hypot(1.0));
                    let c = 1.0 / t.hypot(1.0);
                    let s = t * c;
                    h[p * n + p] -= t * off;
                    h[q * n + q] += t * off;
                    h[p * n + q] = 0.0;
                    h[q * n + p] = 0.0;
                    for k in 0..n {
                        if k != p && k != q {
                            let (u, w) = (h[k * n + p], h[k * n + q]);
                            h[k * n + p] = c * u - s * w;
                            h[k * n + q] = s * u + c * w;
                            h[p * n + k] = h[k * n + p];
                            h[q * n + k] = h[k * n + q];
                        }
                        let (u, w) = (v[k * n + p], v[k * n + q]);
                        v[k * n + p] = c * u - s * w;
                        v[k * n + q] = s * u + c * w;
                    }
                    rotated = true;
                }
            }
            if !rotated {
                return Ok(Self {
                    values: (0..n).map(|i| h[i * n + i]).collect(),
                    vectors: v,
                });
            }
        }
        Err("Hermitian eigensolver did not converge")
    }

    fn entropy(&self) -> f64 {
        -0.5 * self
            .values
            .iter()
            .filter(|&&x| x > 0.0)
            .map(|x| x * x.ln())
            .sum::<f64>()
    }

    /// exp(H)/Tr(exp(H)), with its log partition function.
    fn gibbs(&self) -> (Matrix, f64) {
        let n = self.values.len();
        let d = n / 2;
        let max = self
            .values
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        let weights: Vec<_> = self.values.iter().map(|x| (x - max).exp()).collect();
        let z = 0.5 * weights.iter().sum::<f64>();
        let element = |i: usize, j: usize| -> f64 {
            weights
                .iter()
                .enumerate()
                .map(|(k, w)| self.vectors[i * n + k] * self.vectors[j * n + k] * w)
                .sum::<f64>()
                / z
        };
        let mut state = vec![Complex::default(); d * d];
        for i in 0..d {
            for j in 0..d {
                state[i * d + j] = Complex {
                    re: 0.5 * (element(i, j) + element(i + d, j + d)),
                    im: 0.5 * (element(i + d, j) - element(i, j + d)),
                };
            }
        }
        (state, max + z.ln())
    }
}

fn damped_stationary(
    channel: &KrausChannel,
    mut state: Matrix,
    constraints: &[Matrix],
) -> Result<Option<DeutschState>, &'static str> {
    let d = channel.dimension;
    for _ in 0..512 {
        let mut change = channel.apply(&state, false);
        axpy(&mut change, -1.0, &state);
        let residual = inner(&change, &change).sqrt();
        if residual <= 2e-12 && constraints.iter().all(|q| inner(q, &state).abs() <= 2e-12) {
            return Ok(Some(DeutschState {
                dimension: d,
                entropy_nats: Spectrum::of(&state, d)?.entropy(),
                density: state,
                residual,
            }));
        }
        axpy(&mut state, 0.5, &change);
    }
    Ok(None)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

struct GibbsDual {
    state: Matrix,
    upper: f64,
    gradient: Vec<f64>,
}

fn entropy_dual(theta: &[f64], rows: &[Matrix], d: usize) -> Result<GibbsDual, &'static str> {
    let mut h = vec![Complex::default(); d * d];
    for (v, row) in theta.iter().zip(rows) {
        axpy(&mut h, *v, row);
    }
    let (state, upper) = Spectrum::of(&h, d)?.gibbs();
    let gradient = rows.iter().map(|q| inner(q, &state)).collect();
    Ok(GibbsDual {
        state,
        upper,
        gradient,
    })
}

/// Select the maximum-von-Neumann-entropy fixed marginal of a finite CPTP
/// channel. Damped channel iteration yields feasible states, even for periodic
/// channels. To distinguish fixed points use the Gibbs variational inequality:
/// any fixed state has S <= log Tr exp(H), for every H in range(Phi†-I),
/// because Tr(H rho_fixed) = 0. Minimize this smooth convex upper bound by
/// BFGS and compare with a stationary state's entropy. This also handles
/// channels which discard a transient subspace. Starting at I/d and merely
/// time-averaging would assign incorrect recurrent-sector weights in general.
pub fn solve_deutsch(channel: &KrausChannel) -> Result<DeutschState, &'static str> {
    let d = channel.dimension;
    let rows = channel.constraints();
    let m = rows.len();
    let mut best = damped_stationary(channel, identity(d, 1.0 / d as f64), &rows)?;
    if m + 1 == d * d {
        if let Some(state) = best {
            return Ok(state);
        } // unique trace-one solution
    }
    let mut theta = vec![0.0; m];
    let mut dual = entropy_dual(&theta, &rows, d)?;
    let mut inv_hessian = vec![0.0; m * m];
    for i in 0..m {
        inv_hessian[i * m + i] = 1.0;
    }
    for _ in 0..256 {
        if dot(&dual.gradient, &dual.gradient) < 1e-10 {
            if let Some(state) = damped_stationary(channel, dual.state.clone(), &rows)? {
                if best
                    .as_ref()
                    .is_none_or(|prev| state.entropy_nats > prev.entropy_nats)
                {
                    best = Some(state);
                }
            }
        }
        if best
            .as_ref()
            .is_some_and(|state| (dual.upper - state.entropy_nats).abs() <= 3e-10)
        {
            return Ok(best.unwrap());
        }

        let mut direction: Vec<_> = (0..m)
            .map(|i| -dot(&inv_hessian[i * m..(i + 1) * m], &dual.gradient))
            .collect();
        let mut slope = dot(&direction, &dual.gradient);
        if slope >= 0.0 {
            direction = dual.gradient.iter().map(|g| -g).collect();
            slope = -dot(&dual.gradient, &dual.gradient);
        }
        let mut step = 1.0;
        let (next_theta, next) = loop {
            let trial: Vec<_> = theta
                .iter()
                .zip(&direction)
                .map(|(x, p)| x + step * p)
                .collect();
            let trial_dual = entropy_dual(&trial, &rows, d)?;
            if trial_dual.upper <= dual.upper + 1e-4 * step * slope + 4e-15 {
                break (trial, trial_dual);
            }
            step *= 0.5;
            if step < 1e-14 {
                return Err("Deutsch entropy line search did not converge");
            }
        };
        let s: Vec<_> = direction.iter().map(|p| step * p).collect();
        let y: Vec<_> = next
            .gradient
            .iter()
            .zip(&dual.gradient)
            .map(|(a, b)| a - b)
            .collect();
        let ys = dot(&y, &s);
        if ys > 1e-28 {
            let hy: Vec<_> = (0..m)
                .map(|i| dot(&inv_hessian[i * m..(i + 1) * m], &y))
                .collect();
            let scale = (1.0 + dot(&y, &hy) / ys) / ys;
            for i in 0..m {
                for j in 0..m {
                    inv_hessian[i * m + j] +=
                        scale * s[i] * s[j] - (s[i] * hy[j] + hy[i] * s[j]) / ys;
                }
            }
        }
        theta = next_theta;
        dual = next;
    }
    Err("Deutsch maximum entropy fixed point did not converge")
}

/// The exterior records the incoming computational-basis word x. Tracing it
/// out gives one Kraus operator |f(x)><x| per word, including for permutations.
/// A recorded bit flip therefore has a unique I/2 fixed state.
pub fn solve_deutsch_recorded(returns: &[usize]) -> Result<DeutschState, &'static str> {
    check_return_map(returns)?;
    let d = returns.len();
    if !d.is_power_of_two() {
        return Err("the circulating register must encode whole qubits");
    }
    let mut operators = Vec::with_capacity(d);
    for (x, &y) in returns.iter().enumerate() {
        let mut k = vec![Complex::default(); d * d];
        k[y * d + x] = Complex::real(1.0);
        operators.push(k);
    }
    solve_deutsch(&KrausChannel::new(d, operators)?)
}

#[cfg(test)]
mod chronodynamics_tests {
    use super::*;

    fn near(got: f64, expected: f64, tol: f64) {
        assert!((got - expected).abs() <= tol, "{got:e} vs {expected:e}");
    }

    #[test]
    fn transfer_order_and_chebyshev_windings_match_direct_ray_propagation() {
        let (r, l) = ([4.0, 9.0, 6.0], [2.0, 3.0, 5.0]);
        let cycle = analyze_radial_cycle(&r, &l, &[1.0; 3]).unwrap();
        for k in 0..3 {
            for n in 1..=6 {
                let mut b = 0.0;
                let mut v = 1.0;
                for step in 0..3 * n {
                    let i = (k + step) % 3;
                    b += l[i] * v;
                    v += 2.0 * b / r[(i + 1) % 3];
                }
                near(
                    cycle.log_winding_amplitude(k, n).unwrap(),
                    (10.0 * n as f64 / b).ln(),
                    1e-13,
                );
            }
        }
        let one = analyze_radial_cycle(&[1.0], &[1e18], &[1.0]).unwrap();
        assert_eq!(one.throats[0].log_sqrt_delta, 0.0);
        near(
            one.log_winding_amplitude(0, 2).unwrap(),
            -(1e18_f64 + 1.0).ln(),
            1e-13,
        );
        near(
            one.throats[0].log_s_star_m.exp(),
            PLANCK_LENGTH_M.sqrt(),
            1e-31,
        );
        assert_eq!(one.first_disruptions(), vec![0]);
    }

    #[test]
    fn larger_throat_reaches_its_support_limit_first_for_two_equal_support_laws() {
        let cycle = analyze_radial_cycle(&[300.0, 100.0], &[1e18, 2e18], &[1.0; 2]).unwrap();
        let harmonic_leg = 1.0 / (1.0 / 1e18 + 1.0 / 2e18);
        let cut = &cycle.throats[0];
        near(
            cut.log_sqrt_delta,
            -(2.0_f64 * harmonic_leg / 100.0).ln_1p(),
            1e-13,
        );
        near(cut.log_disruption(cut.log_s_star_m.exp()), 0.0, 1e-13);
        assert!(
            cut.log_disruption(cycle.reliability_m)
                > cycle.throats[1].log_disruption(cycle.reliability_m)
        );
        assert!(cut.log_s_star_m.exp() > cycle.reliability_m);
        assert_eq!(cycle.first_disruptions(), vec![0]);
        let symmetric = analyze_radial_cycle(&[100.0; 2], &[1e18; 2], &[1.0; 2]).unwrap();
        assert_eq!(symmetric.first_disruptions(), vec![0, 1]);
    }

    #[test]
    fn interstellar_ring_reaches_winding_boundary_with_weak_backreaction() {
        let cycle =
            analyze_radial_cycle(&[100.0; 10], &[9.460_730_472e15; 10], &[1.0; 10]).unwrap();
        assert!(cycle.first_disruptions().is_empty());
        for throat in &cycle.throats {
            assert!(throat.log_disruption(cycle.reliability_m) < -125.0);
            assert!(throat.log_metric_perturbation(cycle.reliability_m) < -290.0);
        }
        assert_eq!(
            cycle.winding_reliability_m(5).unwrap(),
            5.0 * cycle.reliability_m
        );
        // The three measures at the two cutoffs, for the first throat.
        let throat = &cycle.throats[0];
        let log10 = |x: f64| x / std::f64::consts::LN_10;
        let invariant = cycle.reliability_m;
        let mouth_frame = cycle.kim_thorne_cutoff_m();
        near(mouth_frame, 1.749e-9, 1e-12);
        // Invariant cutoff s = 10 l_P (Visser; Hawking's kind).
        near(log10(throat.log_disruption(invariant)), -57.911, 2e-3);
        near(log10(throat.log_metric_perturbation(invariant)), -129.192, 2e-3);
        let projected = throat.log_disruption(invariant)
            + cycle.log_mouth_frame_energy_factor(invariant);
        near(log10(projected), 44.226, 2e-3);
        // Mouth-frame cutoff dt = l_P (Kim and Thorne).
        near(log10(throat.log_metric_perturbation(mouth_frame)), -179.26, 1e-2);
        let projected = throat.log_disruption(mouth_frame)
            + cycle.log_mouth_frame_energy_factor(mouth_frame);
        assert!(log10(projected) < -100.0);
        // Kim and Thorne Eq. (9c): delta g = sqrt(Delta) (l_P / L) (l_P / dt).
        near(
            throat.log_metric_perturbation(mouth_frame),
            throat.log_sqrt_delta + (PLANCK_LENGTH_M / cycle.length_m).ln(),
            1e-9,
        );
        // Their one-wormhole number: D = 1 m gives l_P / D ~ 1e-35 (Eq. 13).
        let single = analyze_radial_cycle(&[1e-3], &[1.0], &[1.0]).unwrap();
        near(
            log10(single.throats[0].log_metric_perturbation(single.kim_thorne_cutoff_m())),
            -34.79,
            1e-2,
        );
        let long = analyze_radial_cycle(&[100.0; 100], &[1e18; 100], &[1.0; 100]).unwrap();
        assert!(long.throats[0].log_sqrt_delta < -3000.0);
        assert!(long.log_winding_amplitude(0, 1000).unwrap().is_finite());
        assert!(analyze_radial_cycle(&[0.0], &[1.0], &[1.0]).is_err());
    }

    #[test]
    fn novikov_histories_must_extend_all_committed_feedback_slots() {
        assert_eq!(solve_novikov(&[1, 1], None).unwrap(), vec![1]);
        assert_eq!(solve_novikov(&[0, 1], None).unwrap(), vec![0, 1]);
        assert_eq!(solve_novikov(&[0, 1], Some(1)).unwrap(), vec![1]);
        assert!(solve_novikov(&[1, 0], None).unwrap().is_empty());
        // Two feedback wires are crossed. Both local assignments must rejoin.
        assert_eq!(
            consistent_histories(&[0, 2, 1, 3], |x| x & 1 == 1).unwrap(),
            vec![3]
        );
        assert!(solve_novikov(&[2, 1], None).is_err());
    }

    #[test]
    fn coupled_reports_scatter_into_launch_and_diversion_decisions() {
        use LocalRule::*;
        // Two pickets report a diversion and a launch across feedback wires.
        // The local controller can divert only if a fleet is available.
        let graph = TacticalEncounter {
            slots: vec![Copy(3), Copy(2), And(0, 4), Copy(1), Input(true)],
            cut: vec![0, 1],
        };
        let compiled = graph.compile().unwrap();
        assert_eq!(compiled.returns, vec![0, 2, 1, 3]);
        assert_eq!(solve_novikov(&compiled.returns, None).unwrap(), vec![0, 3]);
        assert_eq!(
            compiled.transcript(1).unwrap(),
            vec![false, true, true, false, true]
        );
        assert_eq!(compiled.output(3, 2), Some(true));
        assert_eq!(compiled.output(0, 3), Some(false));
        assert_eq!(compiled.output(4, 3), None);
        let mut no_fleet = graph;
        no_fleet.slots[4] = Input(false);
        assert_eq!(
            solve_novikov(&no_fleet.compile().unwrap().returns, None).unwrap(),
            vec![0]
        );
    }

    #[test]
    fn encounter_validates_the_cut_and_acyclic_remainder() {
        use LocalRule::*;
        let slots = vec![Not(0), Copy(2), Copy(1)];
        let encounter = |cut| TacticalEncounter {
            slots: slots.clone(),
            cut,
        };
        assert!(encounter(vec![0]).compile().is_err());
        assert!(encounter(vec![0, 1, 1]).compile().is_err());
        assert!(encounter(vec![0, 3]).compile().is_err());
        assert!(encounter(vec![0, 2]).compile().is_ok());
        assert!(TacticalEncounter {
            slots: vec![And(0, 2)],
            cut: vec![0]
        }
        .compile()
        .is_err());
    }

    #[test]
    fn recorded_and_coherent_flips_have_different_fixed_spaces() {
        let mixed = solve_deutsch_recorded(&[1, 0]).unwrap();
        assert_eq!(mixed.probabilities(), vec![0.5, 0.5]);
        near(mixed.entropy_nats, std::f64::consts::LN_2, 1e-13);
        let args = |v: &[f64]| v.iter().copied().map(Complex::real).collect::<Vec<_>>();
        let coherent = KrausChannel::new(2, vec![args(&[0.0, 1.0, 1.0, 0.0])]).unwrap();
        let recorded = KrausChannel::new(
            2,
            vec![args(&[0.0, 0.0, 1.0, 0.0]), args(&[0.0, 1.0, 0.0, 0.0])],
        )
        .unwrap();
        let plus = args(&[0.5; 4]);
        assert_eq!(coherent.apply(&plus, false), plus);
        assert_eq!(coherent.constraints().len(), 2);
        assert_eq!(recorded.constraints().len(), 3);
        assert_eq!(recorded.apply(&plus, false), mixed.density);
        assert_eq!(solve_deutsch(&coherent).unwrap().density, mixed.density);
    }

    #[test]
    fn entropy_tie_break_corrects_unequal_transient_basins() {
        // States 0 and 1 persist. 2 and 3 feed 0. Time-averaging I/4 alone
        // yields (3/4,1/4,0,0), a stationary but lower-entropy answer.
        let state = solve_deutsch_recorded(&[0, 1, 0, 0]).unwrap();
        for (p, q) in state.probabilities().into_iter().zip([0.5, 0.5, 0.0, 0.0]) {
            near(p, q, 1e-8);
        }
        near(state.entropy_nats, std::f64::consts::LN_2, 1e-8);
    }

    #[test]
    fn complex_nonunital_channel_retains_coherence_and_rejects_postselection() {
        // Reset to (|0>+i|1>)/sqrt(2), irrespective of the incoming state.
        let r = std::f64::consts::FRAC_1_SQRT_2;
        let a = Complex::real(r);
        let b = Complex { re: 0.0, im: r };
        let z = Complex::default();
        let channel = KrausChannel::new(2, vec![vec![a, z, b, z], vec![z, a, z, b]]).unwrap();
        let fixed = solve_deutsch(&channel).unwrap();
        near(fixed.density[1].im, -0.5, 2e-12);
        near(fixed.density[2].im, 0.5, 2e-12);
        near(fixed.entropy_nats, 0.0, 1e-10);
        assert!(KrausChannel::new(2, vec![vec![Complex::real(1.0), z, z, z]]).is_err());
    }
}
