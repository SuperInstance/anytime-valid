use anytime_valid::*;
fn main() {
    let mut rng = Rng(42);
    let mut ep = BernoulliBetting::new(0.5);
    for t in 1..=400 { let e = ep.observe(rng.bernoulli(0.65));
        if t % 100 == 0 { println!("t={t} phat={:.3} e={:.2} rejects@0.01={}", ep.phat(), e.0, e.rejects_at(0.01)); } }
}
