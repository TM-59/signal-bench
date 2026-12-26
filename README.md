# signal-bench

Signal processing and communications in C11: sampling, filters, spectra, modulation, channel capacity and error-correcting codes, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook (`docs/theory`) with a figure, the function that implements it and the test that checks it numerically.

## Status

Work in progress. The first model and the theory handbook skeleton come in M1.

## Planned models

Signal processing and communications: Sampling theorem and aliasing, FIR filter design by windowing, IIR filters by the bilinear transform, Spectral analysis with windows, Amplitude and frequency modulation, QAM over a noisy channel, Shannon channel capacity, Hamming codes, Matched filter detection.

## License

MIT, see [LICENSE](LICENSE).
