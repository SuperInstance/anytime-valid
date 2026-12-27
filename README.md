# anytime-valid

**Thesis.** Peeking invalidates p-values; it does not invalidate e-values. An e-value E≥0 with E[E]≤1 under the null, and an e-process (E_t), satisfy Ville's inequality P(∃t: E_t ≥ 1/α) ≤ α — reject at level α the moment E crosses 1/α, stop or continue as you like, no penalty. This crate makes that the default sequential-testing primitive: composable e-values, a betting e-process for Bernoulli data, and confidence sequences valid simultaneously for all t.

## Theory
- **Betting e-process**: wealth multiplies by (1+λ_t(x_t−p0)) with predictable λ_t (plug-in Kelly, shrunk, capped for positivity). Under H0 it is a nonnegative martingale for *any* predictable λ sequence — validity does not depend on the betting strategy being good, only predictable. Good strategy = power.
- **Merging**: averages of e-values are e-values under arbitrary dependence (`EValue::merge_average`); products of sequential e-values are e-processes.
- **Confidence sequences**: Hoeffding CS via α-spending over epochs; interval covers the mean at all t simultaneously with probability ≥1−α. Conservative constants, documented — the honest direction.

## Worked example (measured, ProArt + Thor identical)
```
Bernoulli p=0.65 vs H0 p0=0.5 (seeded): t=100 e=0.62, t=200 e=47.35, t=300 e=10398 (rejects at alpha=0.01), t=400 e=2.81e6. Ville type-I simulation (peek every obs, stop on reject, alpha=0.05, 400 trials) within bound in tests.
```
Tests: type-I under peek-every-observation-and-stop stays ≤α (Ville) in simulation; power at p=0.65 vs p0=0.5; CS coverage/shrinkage.

## Limitations
Bernoulli betting + bounded-mean CS only (no regression, no two-sample e-process yet); Hoeffding CS is wider than empirical-Bernstein CS; λ plug-in is not growth-optimal under drift.

## Uniqueness
SCOUTING.md (crates.io verified 2026-12-27): `wald` 73 dl, `risksieve` 257 dl, `canary-machines` 77 dl — no general e-process/confidence-sequence library existed.

## Synergy
Peek-proof A/B and agent-eval early stopping for the fleet; drift monitors pair with deadband-primitive (event bound) and entropy-estimators (honest uncertainty). Siblings listed in multivalued-logic README.

MIT. Zero dependencies.
