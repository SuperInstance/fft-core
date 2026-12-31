# fft-core

**Version 0.1.0** (`Cargo.toml`)

Fast Fourier Transform helpers in Rust, using only `std`.

## Features

- **Cooley-Tukey** (`cooley_tukey::fft`) — radix-2 decimation-in-time FFT. Input length must be a positive power of two; otherwise `fft` panics. `cooley_tukey::dft` is a naive \(O(n^2)\) DFT.
- **Bluestein** (`bluestein::bluestein_fft`) — chirp-\(z\) convolution for arbitrary length. If the length is a power of two, the call falls through to radix-2 `fft`.
- **Real FFT** (`real_fft::rfft`) — packs a real slice as complex values, zero-pads to the next power of two, runs the full complex FFT, and returns the first `n/2 + 1` bins of that padded transform, where `n` is the original length.
- **Inverse** (`inverse::ifft`, `inverse::irfft`) — `ifft` conjugates, runs radix-2 `fft`, conjugates, and scales by \(1/n\), so the length must be a power of two. `irfft` rebuilds a conjugate-symmetric spectrum from the supplied bins and runs `ifft`.
- **Windows** (`window`) — Hamming, Hanning (Hann), Blackman, rectangular, and `apply_window`. Hamming, Hanning, and Blackman divide by `n - 1`, so `n` must be at least 2.

`Complex` is a public `f64` pair with `re`/`im`, magnitude, phase, conjugate, and scale.

## Limits

- Radix-2 `fft` and `ifft` require power-of-two length.
- `rfft` is a padded complex FFT. When `n` is not a power of two, the returned bins belong to the padded length, and `n/2 + 1` is the original-length half-spectrum size.
- `irfft` ignores its `n` argument except as vector capacity. The reconstructed length is determined by the input bin count. `ifft` then requires that reconstructed length to be a power of two.
- The three Bluestein tests in `src/bluestein.rs` (3 of 21 tests in the crate) check output length 5 with finite components, finite components on a length-3 input after a naive DFT is computed and left unused, and DC \(\approx 4\) on four ones. They do not compare Bluestein bins to a DFT.
- `irfft` is exported. The test named `test_irfft_roundtrip` round-trips a length-4 real vector through `fft` and `ifft`. No test in the crate calls `irfft`.
- All four `rfft` tests use power-of-two lengths (4, 4, 8, and 16).

## Usage

```rust
use fft_core::cooley_tukey::fft;
use fft_core::Complex;

fn main() {
    let x: Vec<Complex> = vec![1.0, 2.0, 3.0, 4.0]
        .into_iter()
        .map(|v| Complex::new(v, 0.0))
        .collect();
    let spectrum = fft(&x);
    for (k, c) in spectrum.iter().enumerate() {
        println!("X[{}] = {:.4} + {:.4}j", k, c.re, c.im);
    }
}
```

Add the crate as a path or git dependency. `Cargo.toml` lists no crates.io dependencies.

## Modules

| Module | Public items |
|--------|----------------|
| `cooley_tukey` | `fft`, `dft` |
| `bluestein` | `bluestein_fft` |
| `real_fft` | `rfft` |
| `inverse` | `ifft`, `irfft` |
| `window` | `hamming`, `hanning`, `blackman`, `apply_window`, `rectangular` |

## Testing

```bash
cargo test
```

The crate has 21 of 21 `#[test]` functions, all in `src/`: 5 of 21 in `cooley_tukey.rs`, 3 of 21 in `bluestein.rs`, 4 of 21 in `real_fft.rs`, 3 of 21 in `inverse.rs`, and 6 of 21 in `window.rs`. There is no `tests/` directory.

Measured on 2026-12-30 while reviewing this README: `cargo test` gave 21 passed, 0 failed; `cargo clippy --all-targets` gave rc=0.

Radix-2 `fft` is checked against `dft` on the length-4 vector `[1, 2, 3, 4]` to \(10^{-10}\). Power-of-two `ifft` round-trips are checked on lengths 4 and 16.

## No Dependencies

This crate uses only `std`.

## License

`Cargo.toml` declares `MIT OR Apache-2.0`. The `LICENSE` file in the tree is the MIT license (copyright 2025 SuperInstance); there is no Apache-2.0 text in the repository.
