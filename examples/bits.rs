//! `cargo run --release --example bits`: how many bits does a reading deserve?
//!
//! A quantity is Gaussian with spread 1. A sensor adds Gaussian noise, and the
//! reading is rounded to one of 2^bits steps between -4 and 4. How much do we
//! know about the quantity afterwards?

use channel_capacity::{capacity::awgn_capacity, mutual_information};

/// The share of a Gaussian of spread 1 below x (Abramowitz and Stegun 26.2.17,
/// off by less than 1e-7).
fn below(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.2316419 * x.abs());
    let p = t
        * (0.319381530
            + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    let tail = (-x * x / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt() * p;
    if x > 0.0 {
        1.0 - tail
    } else {
        tail
    }
}

struct Reading {
    /// What the reading tells of the quantity, in bits.
    tells: f64,
    /// The root of the mean square of reading less quantity.
    off: f64,
}

/// Rounds to one of `levels` even steps between -4 and 4, after noise.
fn read(noise: f64, levels: usize) -> Reading {
    let grid = 1600;
    let step = 8.0 / levels as f64;
    let x = |i: usize| -5.0 + 10.0 * (i as f64 + 0.5) / grid as f64;
    let weight: Vec<f64> = (0..grid).map(|i| (-x(i) * x(i) / 2.0).exp()).collect();
    let all: f64 = weight.iter().sum();
    let px: Vec<f64> = weight.iter().map(|w| w / all).collect();
    let mut square = 0.0;
    let channel: Vec<Vec<f64>> = (0..grid)
        .map(|i| {
            let mut before = 0.0;
            (0..levels)
                .map(|k| {
                    let upto = if k + 1 == levels {
                        1.0
                    } else {
                        below((-4.0 + (k + 1) as f64 * step - x(i)) / noise)
                    };
                    let p = upto - before;
                    before = upto;
                    let value = -4.0 + (k as f64 + 0.5) * step;
                    square += px[i] * p * (value - x(i)).powi(2);
                    p
                })
                .collect()
        })
        .collect();
    Reading {
        tells: mutual_information(&px, &channel),
        off: square.sqrt(),
    }
}

fn main() {
    for noise in [0.3, 0.1, 0.03] {
        let most = awgn_capacity(20.0 * (1.0f64 / noise).log10());
        println!(
            "\nNoise {noise} of the spread. No number of bits can tell more than {most:.2} bits.\n"
        );
        println!("bits   step/noise   tells   of what there is   off by");
        for bits in 2..=11 {
            let r = read(noise, 1 << bits);
            println!(
                "{bits:4}   {:10.2}   {:5.2}   {:15.1}%   {:.4}",
                8.0 / f64::from(1 << bits) / noise,
                r.tells,
                100.0 * r.tells / most,
                r.off
            );
        }
    }
}
