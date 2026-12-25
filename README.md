# channel-capacity

Shannon channel capacity and information-theoretic algorithms in pure Rust with no external dependencies.

## Features

- **Discrete memoryless channels**: BSC, BEC, Z-channel, generic discrete channels
- **Mutual information**: I(X;Y), conditional entropy H(X|Y), joint entropy H(X,Y)
- **Channel capacity**: Maximum mutual information via Blahut-Arimoto
- **Water-filling**: Optimal power allocation for parallel Gaussian channels
- **Bounds**: Fano's inequality, channel coding theorem bounds, sphere-packing bounds

## Usage

```rust
use channel_capacity::*;

// Binary symmetric channel
let bsc = BSC::new(0.1);
println!("BSC(0.1) capacity = {}", bsc.capacity()); // ≈ 0.531

// Binary erasure channel
let bec = BEC::new(0.5);
println!("BEC(0.5) capacity = {}", bec.capacity()); // 0.5

// Mutual information
let px = vec![0.5, 0.5];
let channel = vec![vec![0.9, 0.1], vec![0.1, 0.9]];
let mi = mutual_information(&px, &channel);

// Water-filling
let noise = vec![1.0, 2.0, 3.0];
let allocation = water_filling(&noise, 6.0);
```

## How many bits does a reading deserve?

A quantity with a Gaussian spread of 1 is read by a sensor with noise, and rounded to one of 2^bits even steps between -4 and 4. `cargo run --release --example bits` prints how much the reading tells:

| Bits | Noise 0.3: step over noise | It tells | Noise 0.03: step over noise | It tells |
|---|---|---|---|---|
| 3 | 3.3 | 77% | 33 | 40% |
| 5 | **0.83** | **98%** | 8.3 | 74% |
| 6 | 0.42 | 99.5% | 4.2 | 87% |
| 8 | 0.10 | 100% | **1.04** | **99%** |
| 10 | 0.03 | 100% | 0.26 | 99.9% |

100% is all that the noise lets through: 1.80 bits in the first case and 5.06 in the second.

**The rule:** make the step as large as the noise. That costs a sixteenth of a bit, and every further bit buys a quarter of what is left. (The loss is about (step/noise)² / (24 ln 2) bits, because an even step adds step²/12 to the square of the noise.) This is textbook material, and worth remembering before a wider number is paid for.

It is about *storing or sending* a reading. A program that adds up many readings needs more places inside: see [the boat that stayed 1.3 degrees off](https://github.com/SuperInstance/constraint-theory-core/pull/11).

## License

MIT
