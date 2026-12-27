// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use channel_capacity::{channel_capacity, water_filling, BSC};
    let bsc = BSC::new(0.0);
    assert!((channel_capacity(&bsc) - 1.0).abs() < 1e-9);
    let alloc = water_filling(&[1.0, 4.0], 3.0);
    assert!((alloc.iter().sum::<f64>() - 3.0).abs() < 1e-9);
    assert!(alloc[0] > alloc[1]);
}
