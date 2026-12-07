# Stage 2A calibration (T13, T14)

Written by `software/s2_calibration.py` from the run records in `results/stage2/`.

## T13: record mode, K·2^m ± 1, K of 40 bits, 12 threads

| run | digits | depth | sieve | t per test | −1 tests | −1 primes (expected) | twins (expected from −1 primes) | tests per twin | E(B) | percentile of test count | 5-95% range | wall |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cal_rec_300 | 300 | 2^26 | 0.16 s | 0.0004 s | 1,423 | 75 (66) | 10 (3.5) | 142 | 460 | 0.1% | 2,495-7,223 | 0.57 s |
| cal_rec_1000 | 1,000 | 2^31 | 2.3 s | 0.0049 s | 25,489 | 401 (424) | 3 (6.7) | 8,496 | 3,614 | 97.2% | 2,955-22,751 | 27.6 s |
| cal_rec_2000 | 2,000 | 2^33 | 11.5 s | 0.0259 s | 12,072 | 124 (107) | 1 (1.1) | 12,072 | 12,767 | 61.2% | 655-38,247 | 76.3 s |
| cal_rec_3000 | 3,000 | 2^35 | 35.1 s | 0.0706 s | 94,148 | 594 (589) | 1 (3.7) | 94,148 | 25,544 | 97.5% | 1,310-76,523 | 23.9 min |
| cal_rec_1000_generic | 1,000 | 2^32 | 3.4 s | 0.0107 s | 9,147 | 157 (157) | 3 (2.7) | 3,049 | 3,391 | 50.6% | 2,773-21,352 | 31.0 s |

All five runs together: 1,351 −1 primes against 1,343 expected; 18 twins against 17.7 expected from those −1 primes.

## Throughput at 3,000 digits (depth 2^26, 250 −1 tests per thread)

| threads | −1 tests | seconds | tests per second | per thread |
|---|---|---|---|---|
| 1 | 250 | 17.8 | 14.0 | 14.0 |
| 2 | 500 | 20.2 | 24.8 | 12.4 |
| 4 | 1,000 | 21.1 | 47.5 | 11.9 |
| 6 | 1,500 | 22.6 | 66.3 | 11.1 |
| 8 | 2,000 | 29.5 | 67.9 | 8.5 |
| 12 | 3,000 | 41.4 | 72.5 | 6.0 |

## Time per test (one thread, median of 3, K = 2^40 − 1 and the next two odd K)

| digits | m | LLR special | Proth special | LLR generic | Proth generic | gain (LLR) |
|---|---|---|---|---|---|---|
| 300 | 954 | 0.0004 | 0.0003 | 0.0005 | 0.0003 | 1.4× |
| 1,000 | 3,280 | 0.0048 | 0.0046 | 0.0107 | 0.0091 | 2.2× |
| 2,000 | 6,602 | 0.0259 | 0.0253 | 0.0665 | 0.0563 | 2.6× |
| 3,000 | 9,924 | 0.0714 | 0.0701 | 0.1945 | 0.1573 | 2.7× |
| 5,000 | 16,568 | 0.2457 | 0.2432 | 0.7137 | 0.5576 | 2.9× |
| 10,000 | 33,176 | 1.1780 | 1.1711 | 4.0694 | 3.0541 | 3.5× |

## Predicted time per twin (whole machine, special reduction)

Sieve rate and the effective thread count are the measured 3,000-digit values; the depth is the power of 2 that gives the least wall time per twin, searched up to 2^40, the deepest sieve `--depth auto` reaches (AUTO_CAP in search.rs).

| digits | twins wanted | best depth | tests per twin | time per twin |
|---|---|---|---|---|
| 3,000 | 1 | 2^35 | 25,541 | 6.3 min |
| 3,000 | 20 | 2^39 | 20,570 | 5.0 min |
| 5,000 | 1 | 2^38 | 60,203 | 50.4 min |
| 5,000 | 20 | 2^40 | 54,333 | 43.7 min |
| 10,000 | 1 | 2^40 | 217,375 | 14.0 h |
| 10,000 | 20 | 2^40 | 217,375 | 13.8 h |

## T14: table k against random k (family mode, 300 digits, c in [1, 1,000,001))

| k | constant (odd primes) | depth | survivors | −1 tests | −1 primes | twins | predicted | z | tests per twin | sieve | tests | time per twin | same twins at every depth |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| table 28223278691360029662 | 19.591 | 10 (10) | 1,000,000 | 1,000,000 | 11,757 | 171 | 153.3 | +1.43 | 5,848 | 0.01 s | 89.2 s | 0.52 s | yes |
| table 28223278691360029662 | 19.591 | 1e4 (10,000) | 288,947 | 288,947 | 6,673 | 171 | 153.3 | +1.43 | 1,690 | 0.01 s | 28.4 s | 0.17 s | yes |
| table 28223278691360029662 | 19.591 | auto (134,217,728) | 70,488 | 70,488 | 3,329 | 171 | 153.3 | +1.43 | 412 | 0.42 s | 7.8 s | 0.05 s | yes |
| 95815028503973011889 | 0.221 | 10 (10) | 47,618 | 47,618 | 274 | 3 | 1.7 | +0.97 | 15,873 | 0.02 s | 4.4 s | 1.5 s | yes |
| 95815028503973011889 | 0.221 | 1e4 (10,000) | 3,276 | 3,276 | 63 | 3 | 1.7 | +0.97 | 1,092 | 0.03 s | 0.32 s | 0.11 s | yes |
| 95815028503973011889 | 0.221 | auto (524,288) | 1,630 | 1,630 | 48 | 3 | 1.7 | +0.97 | 543 | 0.04 s | 0.16 s | 0.07 s | yes |
| 51448639579792535354 | 0.222 | 10 (10) | 47,618 | 47,618 | 321 | 4 | 1.7 | +1.71 | 11,904 | 0.02 s | 4.4 s | 1.1 s | yes |
| 51448639579792535354 | 0.222 | 1e4 (10,000) | 3,333 | 3,333 | 65 | 4 | 1.7 | +1.71 | 833 | 0.03 s | 0.32 s | 0.09 s | yes |
| 51448639579792535354 | 0.222 | auto (524,288) | 1,671 | 1,671 | 49 | 4 | 1.7 | +1.71 | 418 | 0.04 s | 0.17 s | 0.05 s | yes |
| 70929373847968432893 | 5.268 | 10 (10) | 714,286 | 714,286 | 6,365 | 37 | 41.3 | -0.66 | 19,305 | 0.01 s | 66.7 s | 1.8 s | yes |
| 70929373847968432893 | 5.268 | 1e4 (10,000) | 77,978 | 77,978 | 1,813 | 37 | 41.3 | -0.66 | 2,108 | 0.02 s | 7.7 s | 0.21 s | yes |
| 70929373847968432893 | 5.268 | auto (67,108,864) | 20,455 | 20,455 | 910 | 37 | 41.3 | -0.66 | 553 | 0.23 s | 2.3 s | 0.07 s | yes |
| 33307764368791269162 | 4.428 | 10 (10) | 714,285 | 714,285 | 3,855 | 34 | 34.6 | -0.11 | 21,008 | 0.01 s | 68.5 s | 2.0 s | yes |
| 33307764368791269162 | 4.428 | 1e4 (10,000) | 65,686 | 65,686 | 1,521 | 34 | 34.6 | -0.11 | 1,932 | 0.02 s | 6.8 s | 0.20 s | yes |
| 33307764368791269162 | 4.428 | auto (67,108,864) | 17,279 | 17,279 | 754 | 34 | 34.6 | -0.11 | 508 | 0.24 s | 2.0 s | 0.07 s | yes |
| 33525686338809223063 | 1.298 | 10 (10) | 238,095 | 238,095 | 1,732 | 15 | 10.1 | +1.52 | 15,873 | 0.01 s | 22.9 s | 1.5 s | yes |
| 33525686338809223063 | 1.298 | 1e4 (10,000) | 19,309 | 19,309 | 487 | 15 | 10.1 | +1.52 | 1,287 | 0.02 s | 2.0 s | 0.14 s | yes |
| 33525686338809223063 | 1.298 | auto (16,777,216) | 5,940 | 5,940 | 278 | 15 | 10.1 | +1.52 | 396 | 0.11 s | 0.71 s | 0.05 s | yes |

## Independent checks of `kt test` (gmpy2 BPSW)

- 3,000 digits (m = 9,924), 20,000 odd K: 4 −1 primes, 9 +1 primes and 20 composite K re-tested with `kt test`: 0 disagreements.
- m = 3,280, 16,000,000 odd K sieved to 1,000,000: 70,017 −1 tests, 785 −1 primes (expected 749), 7 twins (expected 8.4); `kt test` on every −1 prime: 0 disagreements.
- m = 6,602, 18,000,000 odd K sieved to 1,000,000: 78,518 −1 tests, 421 −1 primes (expected 420), 2 twins (expected 2.3); `kt test` on every −1 prime: 0 disagreements.
- m = 954, 8,000,000 odd K sieved to 1,000,000: 34,604 −1 tests, 1219 −1 primes (expected 1237), 36 twins (expected 43.6); `kt test` on every −1 prime: 0 disagreements.
