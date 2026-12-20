# EECE 442 Communication Systems: MATLAB project

MATLAB implementations for the EECE 442 (Communication Systems) course project at AUB, fall 2025: sampling and
reconstruction, Fourier series approximation, uniform and Lloyd-Max quantization, source coding (Huffman and
LZW), and BER simulations of digital modulation over AWGN and ISI channels. Done in a team of two.

## What's here

| Folder / files | Topic | What the code does |
|---|---|---|
| `part1.1/` | Sampling | `sample.m` samples a signal at `fs`, `reconstruct.m` rebuilds it with truncated sinc interpolation (`nsinc.m`, 8 neighbours each side). `test.m` compares a 1 kHz cosine sampled below and above Nyquist. |
| `part1.2/` | Fourier series | `ffs.m` computes complex Fourier coefficients over a window `T` with `trapz` and rebuilds the signal. `testpart2.m` and `testpart22.m` plot the approximation error `E(n,T)` against the number of harmonics and the window length. |
| `part2/` | Quantization | `part2_quantization.m`: 2, 4, 16 and 32 level uniform quantizers and a Lloyd-Max quantizer (iterative centroid/threshold updates), compared by MSE on a three-tone test signal. |
| `part3/` | Source coding | `part3_source_coding.m`: entropy of the quantized symbols, a Huffman coder with encode/decode verification, block Huffman on k-grams, and LZW, compared in bits per sample against the fixed-rate code. |
| `*.m` at the root | Modulation and channels | BPSK/QPSK modulators and detectors, a rate-3 repetition code, a Viterbi MLSE for the ISI channel `y = 2x[i] + x[i-1] + n`, a least-squares zero-forcing FIR equalizer, and BER scripts (`run_31_*`, `run_32*_*`, `run_compare_schemes.m` for BPSK, QPSK, 8-PSK and 16-QAM). |

## Running it

Open MATLAB in the repository folder (or the part's folder) and run a script, for example:

```matlab
cd part2
part2_quantization
```

The root `run_*` functions take no arguments and plot BER against SNR or Eb/N0. Some of them simulate 10^6
bits per point, so they take a while. `run_compare_schemes.m` uses `de2bi`, which needs the Communications
Toolbox.

## Team

- Ahmad Karnib (Ahmad860187): parts 1.1, 1.2, 2 and 3 (sampling, Fourier series, quantization, source coding).
- koumaira: the modulation, channel coding and equalization scripts at the repository root.
