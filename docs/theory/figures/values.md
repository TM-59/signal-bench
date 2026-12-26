# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

f_s = 1024 Hz, n = 1024 (one bin is 1 Hz), phase 0.3 rad unless stated.

| Figure | Point | Value |
|---|---|---|
| folding.svg | whole-hertz tones 0 to 3072 Hz, f_s = 1024 Hz, n = 1024 | largest bin at the predicted alias for 3073 of 3073 tones (97 of 97 drawn) |
| folding.svg | examples | 700 Hz -> 324 Hz, 1500 Hz -> 476 Hz, 2048 Hz -> 0 Hz, 2560 Hz -> 512 Hz |
| samples.svg | 9 Hz tone sampled at 10 Hz against the 1 Hz tone at the same instants | largest difference 2.2e-16 |
| spectrum.svg | 700.3 Hz, Hann window, bins 300 to 350 | FFT against DFT sums 1.2e-15 of the largest magnitude; peak_frequency 323.6840 Hz against the alias 323.7000 Hz (0.0160 bin) |
