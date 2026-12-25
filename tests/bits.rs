//! The rule of thumb in the README, from another direction.
use channel_capacity::{
    capacity::awgn_capacity, channel_capacity, mutual_information, DiscreteChannel, ZChannel, BEC,
    BSC,
};

/// The share of a Gaussian below x, by adding up small steps.
fn below(x: f64) -> f64 {
    let n = 200;
    let h = (x + 9.0) / n as f64;
    let g = |i: usize| (-(-9.0 + h * i as f64).powi(2) / 2.0).exp();
    let sum: f64 = (0..n)
        .map(|i| g(i) + 4.0 * (-(-9.0 + h * (i as f64 + 0.5)).powi(2) / 2.0).exp() + g(i + 1))
        .sum();
    (sum * h / 6.0 / (2.0 * std::f64::consts::PI).sqrt()).clamp(0.0, 1.0)
}

#[test]
fn a_step_as_large_as_the_noise_costs_a_sixteenth_of_a_bit() {
    // A fine step adds an error of step^2 / 12 to the square of the noise, which
    // costs (step / noise)^2 / (24 ln 2) bits.
    let noise = 0.1;
    let n = 500;
    let x = |i: usize| -4.5 + 9.0 * (i as f64 + 0.5) / n as f64;
    let w: Vec<f64> = (0..n).map(|i| (-x(i) * x(i) / 2.0).exp()).collect();
    let all: f64 = w.iter().sum();
    let px: Vec<f64> = w.iter().map(|w| w / all).collect();
    let most = awgn_capacity(20.0);
    for ratio in [1.0, 0.5] {
        let step = noise * ratio;
        let levels = (10.0 / step) as usize;
        let channel: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                let edge =
                    |k: usize| below(((-5.0 + k as f64 * step - x(i)) / noise).clamp(-8.0, 8.0));
                let edges: Vec<f64> = (0..=levels).map(edge).collect();
                edges.windows(2).map(|e| e[1] - e[0]).collect()
            })
            .collect();
        let lost = most - mutual_information(&px, &channel);
        let rule = ratio * ratio / (24.0 * std::f64::consts::LN_2);
        assert!(
            (lost - rule).abs() < 0.1 * rule + 1e-3,
            "{ratio}: {lost} {rule}"
        );
    }
}

#[test]
fn known_capacities_by_two_roads() {
    for (p, bsc, bec, z) in [(0.1, 0.531_004, 0.9, 0.762_852), (0.5, 0.0, 0.5, 0.321_928)] {
        let matrix = |rows: &[&[f64]]| {
            channel_capacity(&DiscreteChannel::new(
                rows.iter().map(|r| r.to_vec()).collect(),
            ))
        };
        let q = 1.0 - p;
        for (got, want) in [
            (BSC::new(p).capacity(), bsc),
            (matrix(&[&[q, p], &[p, q]]), bsc),
            (BEC::new(p).capacity(), bec),
            (matrix(&[&[q, p, 0.0], &[0.0, p, q]]), bec),
            (ZChannel::new(p).capacity(), z),
            (matrix(&[&[1.0, 0.0], &[p, q]]), z),
        ] {
            assert!((got - want).abs() < 1e-4, "{p}: {got} {want}");
        }
    }
}
