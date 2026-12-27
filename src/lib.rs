//! Anytime-valid inference: e-values, e-processes, confidence sequences.
//!
//! A p-value is only valid at a pre-registered stopping time; peek and it
//! lies. An **e-value** E ≥ 0 with E[E] ≤ 1 under the null stays valid under
//! *optional stopping and optional continuation*: by Ville's inequality, for
//! an e-process (E_t), P(∃t: E_t ≥ 1/α) ≤ α. Reject when E ≥ 1/α, whenever
//! that happens — no peeking penalty, ever. E-values compose: products of
//! sequential e-values are e-processes; averages of e-values are e-values
//! (merging evidence without independence assumptions).
//!
//! Uniqueness (SCOUTING.md, crates.io verified 2026-12-27): `wald` 73 dl,
//! `risksieve` 257 dl, `canary-machines` 77 dl — no general e-process /
//! confidence-sequence library existed on crates.io.
#![forbid(unsafe_code)]

/// An e-value: nonnegative evidence against a null, E[E] ≤ 1 under it.
/// 1/α is the rejection threshold at level α (Markov/Ville).
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub struct EValue(pub f64);
impl EValue {
    pub fn new(e: f64) -> Option<Self> { if e.is_finite() && e >= 0.0 { Some(Self(e)) } else { None } }
    pub fn rejects_at(&self, alpha: f64) -> bool { alpha > 0.0 && self.0 >= 1.0 / alpha }
    /// Corresponding (conservative) p-value bound min(1, 1/E).
    pub fn p_bound(&self) -> f64 { if self.0 <= 1.0 { 1.0 } else { 1.0 / self.0 } }
    /// Average-merging: valid under arbitrary dependence between sources.
    pub fn merge_average(values: &[EValue]) -> EValue {
        if values.is_empty() { return EValue(1.0); }
        EValue(values.iter().map(|v| v.0).sum::<f64>() / values.len() as f64)
    }
}

/// Betting e-process for Bernoulli data testing H0: p = p0.
/// Each observation x∈{0,1} multiplies wealth by (1 + λ(x−p0)), λ∈(−1/(1−p0), 1/p0)
/// chosen *predictably* (from past data only) — here a plug-in Kelly fraction
/// shrunk toward 0, which keeps the process a nonnegative martingale under H0
/// for any predictable λ sequence. Wealth is the e-value at every t.
#[derive(Clone, Debug)]
pub struct BernoulliBetting {
    p0: f64, wealth: f64, n: u64, successes: u64, max_wealth: f64,
}
impl BernoulliBetting {
    pub fn new(p0: f64) -> Self {
        assert!((0.0..1.0).contains(&p0));
        Self { p0, wealth: 1.0, n: 0, successes: 0, max_wealth: 1.0 }
    }
    /// Predictable bet fraction: plug-in estimate with a prior pseudo-count,
    /// capped to keep multipliers strictly positive.
    fn lambda(&self) -> f64 {
        let phat = (self.successes as f64 + self.p0 * 2.0) / (self.n as f64 + 2.0);
        let lam = (phat - self.p0) / (self.p0 * (1.0 - self.p0));
        lam.clamp(-0.9 / (1.0 - self.p0), 0.9 / self.p0)
    }
    pub fn observe(&mut self, x: bool) -> EValue {
        let lam = self.lambda();
        let payoff = if x { 1.0 - self.p0 } else { -self.p0 };
        self.wealth *= 1.0 + lam * payoff;
        self.n += 1; if x { self.successes += 1; }
        self.max_wealth = self.max_wealth.max(self.wealth);
        EValue(self.wealth)
    }
    pub fn e_value(&self) -> EValue { EValue(self.wealth) }
    pub fn n(&self) -> u64 { self.n }
    pub fn phat(&self) -> f64 { if self.n == 0 { self.p0 } else { self.successes as f64 / self.n as f64 } }
}

/// Hoeffding confidence sequence for a [0,1]-bounded mean: an interval valid
/// *simultaneously for all t* (union bound over a geometric epoch grid with
/// α-spending α_t ∝ 1/(t log²t)-style weights, here the standard
/// Robbins/mixture boundary in Hoeffding form):
/// radius(t) = sqrt( (ln(2/α) + ln(1+ln t) ) / (2t) )-family. We use the
/// explicit, checkable form below; it is conservative (documented), which is
/// the honest direction.
#[derive(Clone, Debug)]
pub struct HoeffdingCS { alpha: f64, n: u64, sum: f64 }
impl HoeffdingCS {
    pub fn new(alpha: f64) -> Self { assert!((0.0..1.0).contains(&alpha)); Self { alpha, n: 0, sum: 0.0 } }
    pub fn observe(&mut self, x: f64) { assert!((0.0..=1.0).contains(&x)); self.n += 1; self.sum += x; }
    pub fn mean(&self) -> f64 { if self.n == 0 { 0.5 } else { self.sum / self.n as f64 } }
    pub fn radius(&self) -> f64 {
        if self.n == 0 { return 1.0; }
        let t = self.n as f64;
        // α-spending over epochs: sum_t alpha/(t*(1+ln t)^2) converges; the
        // log term below is the resulting boundary (conservative constant).
        let log_term = (2.0 / self.alpha).ln() + (1.0 + t.ln()).ln() + 1.0;
        (log_term / (2.0 * t)).sqrt().min(1.0)
    }
    pub fn interval(&self) -> (f64, f64) {
        let (m, r) = (self.mean(), self.radius());
        ((m - r).max(0.0), (m + r).min(1.0))
    }
    /// Anytime-valid test of H0: mean = mu0 — reject iff mu0 leaves the CS.
    pub fn rejects(&self, mu0: f64) -> bool { let (lo, hi) = self.interval(); mu0 < lo || mu0 > hi }
}

/// Deterministic xorshift RNG for reproducible simulations in tests/examples.
pub struct Rng(pub u64);
impl Rng {
    pub fn next_u64(&mut self) -> u64 { let mut x = self.0; x ^= x << 13; x ^= x >> 7; x ^= x << 17; self.0 = x; x }
    pub fn bernoulli(&mut self, p: f64) -> bool { (self.next_u64() % 1_000_000) as f64 / 1_000_000.0 < p }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ville_type_i_under_peeking() {
        // Peek after every obs, stop at first rejection: type-I must stay ≤ α
        // (plus sim error). A fixed-horizon p-value would inflate badly here.
        let (alpha, trials, horizon) = (0.05, 400, 500);
        let mut rejects = 0;
        for s in 0..trials {
            let mut rng = Rng(0x9e3779b97f4a7c15 ^ (s as u64).wrapping_mul(0x2545F491));
            let mut ep = BernoulliBetting::new(0.5);
            for _ in 0..horizon {
                if ep.observe(rng.bernoulli(0.5)).rejects_at(alpha) { rejects += 1; break; }
            }
        }
        let rate = rejects as f64 / trials as f64;
        assert!(rate <= alpha + 0.035, "type-I {rate} exceeds Ville bound");
    }
    #[test]
    fn power_under_alternative() {
        let mut rng = Rng(42);
        let mut ep = BernoulliBetting::new(0.5);
        let mut e = EValue(1.0);
        for _ in 0..400 { e = ep.observe(rng.bernoulli(0.65)); }
        assert!(e.rejects_at(0.01), "e={}", e.0);
    }
    #[test]
    fn cs_covers_and_shrinks() {
        let mut rng = Rng(7);
        let mut cs = HoeffdingCS::new(0.05);
        let mut prev = 1.0;
        for i in 0..2000 {
            cs.observe(if rng.bernoulli(0.3) { 1.0 } else { 0.0 });
            if i % 200 == 199 { assert!(cs.radius() < prev); prev = cs.radius(); }
        }
        let (lo, hi) = cs.interval();
        assert!(lo <= 0.3 && 0.3 <= hi, "[{lo},{hi}]");
        assert!(cs.radius() < 0.06);
    }
    #[test]
    fn merging_is_valid_shape() {
        let m = EValue::merge_average(&[EValue(0.0), EValue(40.0)]);
        assert_eq!(m.0, 20.0); assert!(m.rejects_at(0.05));
        assert_eq!(EValue(4.0).p_bound(), 0.25);
    }
}
