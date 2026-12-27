# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

f_s = 1024 Hz, n = 1024 (one bin is 1 Hz), phase 0.3 rad unless stated.

| Figure | Point | Value |
|---|---|---|
| folding.svg | whole-hertz tones 0 to 3072 Hz, f_s = 1024 Hz, n = 1024 | largest bin at the predicted alias for 3073 of 3073 tones (97 of 97 drawn) |
| folding.svg | examples | 700 Hz -> 324 Hz, 1500 Hz -> 476 Hz, 2048 Hz -> 0 Hz, 2560 Hz -> 512 Hz |
| samples.svg | 9 Hz tone sampled at 10 Hz against the 1 Hz tone at the same instants | largest difference 2.2e-16 |
| spectrum.svg | 700.3 Hz, Hann window, bins 300 to 350 | FFT against DFT sums 1.2e-15 of the largest magnitude; peak_frequency 323.6840 Hz against the alias 323.7000 Hz (0.0160 bin) |
| fir-response.svg | rectangular window, M = 100, f_c = 0.25 | amplitude at f_c 0.500000000; largest amplitude from 0.28 to 0.40: -29.56 dB |
| fir-response.svg | Hann window, M = 100, f_c = 0.25 | amplitude at f_c 0.500000000; largest amplitude from 0.28 to 0.40: -54.63 dB |
| fir-response.svg | Hamming window, M = 100, f_c = 0.25 | amplitude at f_c 0.500000000; largest amplitude from 0.28 to 0.40: -57.71 dB |
| fir-response.svg | Blackman window, M = 100, f_c = 0.25 | amplitude at f_c 0.500000000; largest amplitude from 0.28 to 0.40: -75.28 dB |
| fir-edge.svg | rectangular window, M = 40 | overshoot 0.08991 |
| fir-edge.svg | rectangular window, M = 80 | overshoot 0.08959 |
| fir-edge.svg | rectangular window, M = 160 | overshoot 0.08951 |
| iir-orders.svg | order 1, f_c = 4.8 kHz, f_s = 48 kHz | -3.010300 dB at 4.8 kHz, -7.78 dB at 9.6 kHz |
| iir-orders.svg | order 2, f_c = 4.8 kHz, f_s = 48 kHz | -3.010300 dB at 4.8 kHz, -14.15 dB at 9.6 kHz |
| iir-orders.svg | order 4, f_c = 4.8 kHz, f_s = 48 kHz | -3.010300 dB at 4.8 kHz, -27.97 dB at 9.6 kHz |
| iir-orders.svg | order 8, f_c = 4.8 kHz, f_s = 48 kHz | -3.010300 dB at 4.8 kHz, -55.92 dB at 9.6 kHz |
| iir-warping.svg | order 4, asked for 1 kHz | -3 dB at 1.000000 kHz with pre-warping, 0.998576 kHz without |
| iir-warping.svg | order 4, asked for 11 kHz | -3 dB at 11.000000 kHz with pre-warping, 9.533850 kHz without |
| iir-warping.svg | order 4, asked for 21 kHz | -3 dB at 21.000000 kHz with pre-warping, 14.389776 kHz without |
| window-transforms.svg | rectangular window, 1024 samples | highest sidelobe -13.26 dB, noise bandwidth 1.0000 bins |
| window-transforms.svg | Hann window, 1024 samples | highest sidelobe -31.47 dB, noise bandwidth 1.5000 bins |
| window-transforms.svg | Hamming window, 1024 samples | highest sidelobe -42.67 dB, noise bandwidth 1.3628 bins |
| window-transforms.svg | Blackman window, 1024 samples | highest sidelobe -58.11 dB, noise bandwidth 1.7268 bins |
| window-resolution.svg | rectangular window, tones at bins 199 and 201 | 1.0000 at a tone, 0.0000 half way between |
| window-resolution.svg | Hann window, tones at bins 199 and 201 | 1.0000 at a tone, 1.0000 half way between |
| window-resolution.svg | Blackman window, tones at bins 199 and 201 | 1.0952 at a tone, 1.1905 half way between |
| am-lines.svg | m = 0.8 | 1.000000000 at the carrier, 0.400000000 and 0.400000000 beside it |
| fm-lines.svg | beta = 5, line 0 | amplitude 0.177596771, abs(J_0(5)) = 0.177596771 |
| fm-lines.svg | beta = 5, line 2 | amplitude 0.046565116, abs(J_2(5)) = 0.046565116 |
| fm-lines.svg | beta = 5, line 4 | amplitude 0.391232360, abs(J_4(5)) = 0.391232360 |
| fm-lines.svg | beta = 5, line 6 | amplitude 0.131048732, abs(J_6(5)) = 0.131048732 |
| fm-lines.svg | beta = 5, line 8 | amplitude 0.018405217, abs(J_8(5)) = 0.018405217 |
| fm-carson.svg | beta = 0.25, 0.50, .., 10.00 | the 98 % band is wider than Carson's rule for 10 of 40 |
| qam-constellation.svg | 16-QAM, Es/N0 = 17 dB, 1500 symbols | 5 decided wrongly |
| qam-error-rate.svg | 4-QAM, Es/N0 = 10 dB, 10^6 symbols | symbol error rate 0.001584 (theory 0.001565), bit error rate 0.000792 |
| qam-error-rate.svg | 16-QAM, Es/N0 = 16 dB, 10^6 symbols | symbol error rate 0.007082 (theory 0.007152), bit error rate 0.001774 |
| qam-error-rate.svg | 64-QAM, Es/N0 = 22 dB, 10^6 symbols | symbol error rate 0.010457 (theory 0.010491), bit error rate 0.001748 |
