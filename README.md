# Prime-rich quadratic twin generators: P(n) = kn² − 1 and Q(n) = kn² + 1

**Status: twin primes proven up to 10,000 digits (8 Dec 2026).** The first release (7 Dec 2026) reached 5,000
digits; work on version 2 of the software goes on, and the paper and all the text here will be rewritten when it
is finished. The plan for version 2 is in
[`docs/superpowers/plans/2026-12-07-v2-roadmap.md`](docs/superpowers/plans/2026-12-07-v2-roadmap.md).

This project asks two questions about twin primes of the form kn² ± 1:

1. **Which k gives the most twins?** For each number of decimal digits of k from 1 to 75 it finds the squarefree k
   with the largest twin-prime constant C2(k), with every result labelled as proven, exact (conditional on GRH) or
   bounded (conditional on RH).
2. **How fast can large twins of this family be found and proven?** A Rust generator (`kt`) searches
   K·2^m ± 1 = kn² ± 1 with n = 2^e, sieves the candidates, and proves each twin with the Proth (+1) and
   Lucas–Lehmer–Riesel (−1) tests, using its own FFT squaring with Montgomery reduction (2.66× faster than GMP at
   10,000 digits). Every twin comes with a certificate that an independent Python checker re-verifies.

- **Paper:** [`paper/paper.md`](paper/paper.md), with a plain-language summary in [`paper/summary.md`](paper/summary.md).
  Version 1 (5,000-digit release) is also available as [PDF](paper/paper_v1.pdf) and [Word](paper/paper_v1.docx),
  made with `python software/paper_export.py 1`. A version 2 will follow with the 10,000-digit results.
- **Records:** `TESTS.md` (every test was written down with its prediction before it ran, then its result),
  `LOG.md` (dated findings), `report/PAPER_TRACKER.md` (results and where the evidence is).
- **Related work:** `research/prior_work.md` and `research/stage2_*.md`.

## Headline results (first release)

- **Best k for 1–75 digits:** the squarefree k with the largest twin constant C2 at each size; C2 rises from 1.67
  (k = 3) to about 27 at 75 digits. Table below and in `results/kt_record.md`.
- **Proven 5,000-digit twin primes** (T22, 3 pairs in 71 minutes on one desktop PC, i5-11400F, 12 threads):
  1037982114183·2^16568 ± 1, 1039605699423·2^16568 ± 1 and 1038364958103·2^16568 ± 1. Certificates in
  `results/stage2/certs/final_5000_*.cert`, each re-checked by `software/recheck_cert.py`.
- **Proven 10,000-digit twin primes** (T35, 3 pairs in 8.3 hours on the same PC, with the own transform `vfft`
  and the checked order): 800339819235·2^33178 ± 1, 801070835235·2^33178 ± 1 and 800137685877·2^33178 ± 1.
  Certificates in `results/stage2/certs/v2_10000_*.cert`, each re-checked by `software/recheck_cert.py`. The run
  made 18.2 tests per second; one twin is expected every 3.3 hours.
- **Speed (first release):** one 10,000-digit proof test takes 0.44 s with our own FFT arithmetic, against 1.18 s with GMP and the
  special-form reduction (2.66×). Predicted time per twin: about 2.5 min at 3,000 digits, 21 min at 5,000 (24 min
  measured in T22) and 5.6 h at 10,000 digits.
- **What the best k buys:** a high-C2 k gives 4.6 to 57 times more twins per range of candidates (T14), but after a
  deep sieve the time per twin is about the same for any k; speed for large twins comes from the special form, fast
  arithmetic and sieve depth.

## Quick start

```
cd generator
cargo build --release
target/release/kt time --digits 3000                      # time one test of each kind
target/release/kt hunt record --digits 3000 --twins 1     # find and prove a 3,000-digit twin pair
python ../software/recheck_cert.py ../results/stage2/certs/<file>.cert   # re-check a certificate (needs gmpy2)
```

`kt --help` lists every command and option. Build requirements are below.

## Building the generator

The Rust generator lives in `generator/` (workspace `kt-core`, `kt-cli`) and needs the GNU toolchain, because later
parts use GMP through the `rug` crate.

1. Install Rust with rustup and the GNU toolchain: `rustup toolchain install stable-x86_64-pc-windows-gnu`.
   `generator/rust-toolchain.toml` selects it. Rust 1.89 or newer is needed (the AVX-512 intrinsics
   are stable from 1.89; `rust-version` in the Cargo.toml files); the channel stays `stable`.
2. Install MSYS2 (`C:\msys64`) and, in an MSYS2 shell, the packages: `pacman -S diffutils m4 make mingw-w64-x86_64-gcc`.
3. Put the compiler and shell tools on the PATH before building: `C:\msys64\mingw64\bin` and `C:\msys64\usr\bin`
   (and `%USERPROFILE%\.cargo\bin` for cargo).
4. In `generator/`: `cargo build --release`. Tests: `cargo test -p kt-core`; the slow release-only tests with
   `cargo test -p kt-core --release -- --ignored`. Run the tests from the repo, with `python` and gmpy2 on the PATH:
   `tiny_hunt_finds_twin` re-checks its certificate with `software/recheck_cert.py`, and `family_hunt_table_k`
   reads the table k from `results/kt_record.json`.

## Results

Best squarefree k at each size (full table: `results/kt_record.md`).

<!-- table:start -->
Exact and interval values are conditional: exact on GRH, interval on RH. 'every k' = complete search of that size; 'sweep' / 'forced' = best found in the time given.

| digits | best k | C2 | C(P) | C(Q) | squarefree status | method | run | verification |
|---|---|---|---|---|---|---|---|---|
| 1 | 3 | 1.67462 | 1.0376 | 0.8405 | proven | every k | run1 | exact 1.6746423 (conditional, GRH), interval 1.67446 to 1.67481 (conditional, RH), count z=+0.29 |
| 2 | 78 | 3.72465 | 1.5439 | 2.4497 | proven | every k | run1 | exact 3.7246169 (conditional, GRH), interval 3.72391 to 3.72528 (conditional, RH), count z=-0.66 |
| 3 | 462 | 8.44192 | 2.4313 | 3.4893 | proven | every k | run1 | exact 8.4420711 (conditional, GRH), interval 8.44018 to 8.44390 (conditional, RH), count z=+1.17 |
| 4 | 9030 | 8.59855 | 3.0475 | 2.8331 | proven | every k | run1 | exact 8.5986536 (conditional, GRH), interval 8.59622 to 8.60104 (conditional, RH), count z=+0.69 |
| 5 | 85470 | 9.27342 | 3.2279 | 2.8962 | proven | every k | run1 | exact 9.2732061 (conditional, GRH), interval 9.27023 to 9.27626 (conditional, RH), count z=+0.43 |
| 6 | 995610 | 10.17127 | 3.1533 | 3.2338 | proven | every k | run1 | exact 10.1709145 (conditional, GRH), interval 10.16714 to 10.17476 (conditional, RH), count z=-1.51 |
| 7 | 2905518 | 11.16948 | 3.7019 | 3.0259 | proven | every k | run1 | exact 11.1695003 (conditional, GRH), interval 11.16525 to 11.17411 (conditional, RH), count z=-1.54 |
| 8 | 83645562 | 12.51848 | 3.6959 | 3.3921 | proven | every k | run1 | exact 12.5188211 (conditional, GRH), interval 12.51305 to 12.52467 (conditional, RH), count z=-0.01 |
| 9 | 186114390 | 13.21578 | 3.9596 | 3.3414 | proven | every k | run1 | exact 13.2154789 (conditional, GRH), interval 13.20920 to 13.22189 (conditional, RH), count z=+0.12 |
| 10 | 2799260310 | 14.59515 | 3.9805 | 3.6728 | proven | every k | run1 | exact 14.5951862 (conditional, GRH), interval 14.58752 to 14.60313 (conditional, RH), count z=-0.47 |
| 11 | 81959474982 | 14.90975 | 3.8631 | 3.8628 | proven | every k | run1 | exact 14.9095155 (conditional, GRH), interval 14.90075 to 14.91872 (conditional, RH), count z=-0.30 |
| 12 | 881609116542 | 15.69049 | 4.1500 | 3.7841 | proven | forced | run1 | exact 15.6899262 (conditional, GRH), interval 15.67990 to 15.70031 (conditional, RH), count z=-0.16 |
| 13 | 3336301378410 | 16.18552 | 4.0962 | 3.9560 | proven | forced | run1 | exact 16.1851943 (conditional, GRH), interval 16.17433 to 16.19626 (conditional, RH), count z=+0.44 |
| 14 | 26617778651310 | 17.85528 | 4.1852 | 4.2706 | proven | forced | run1 | exact 17.8549140 (conditional, GRH), interval 17.84213 to 17.86781 (conditional, RH), count z=+0.60 |
| 15 | 993771295333278 | 17.43587 | 4.8066 | 3.6313 | proven | sweep | run1 | exact 17.4357971 (conditional, GRH), interval 17.42211 to 17.44973 (conditional, RH), count z=+0.02 |
| 16 | 7282944941762490 | 17.84342 | 4.0860 | 4.3687 | proven | forced | run1 | exact 17.8434494 (conditional, GRH), interval 17.82866 to 17.85836 (conditional, RH), count z=+0.80 |
| 17 | 87159921172521582 | 18.16301 | 4.6442 | 3.9132 | proven | sweep | run1 | exact 18.1632772 (conditional, GRH), interval 18.14742 to 18.17946 (conditional, RH), count z=+0.68 |
| 18 | 579220550597045742 | 18.78593 | 4.2978 | 4.3736 | proven | forced | run1 | exact 18.7862251 (conditional, GRH), interval 18.76881 to 18.80339 (conditional, RH), count z=-1.00 |
| 19 | 7766638459398550578 | 19.20664 | 4.1216 | 4.6627 | proven | forced | run1 | exact 19.2079699 (conditional, GRH), interval 19.18913 to 19.22649 (conditional, RH), count z=+0.20 |
| 20 | 28223278691360029662 | 19.58556 | 4.1651 | 4.7038 | proven | forced | run1 | exact 19.5866039 (conditional, GRH), interval 19.56707 to 19.60619 (conditional, RH), count z=-0.57 |
| 21 | 803032763714070433698 | 19.67814 | 4.2580 | 4.6238 | proven | forced | run1 | exact 19.6777766 (conditional, GRH), interval 19.65684 to 19.69879 (conditional, RH), count z=-0.77 |
| 22 | 5654248653002793015018 | 19.54686 | 4.4457 | 4.3986 | proven | forced | run1 | exact 19.5459678 (conditional, GRH), interval 19.52466 to 19.56786 (conditional, RH), count z=+0.20 |
| 23 | 28294432951426547783262 | 19.93499 | 4.4002 | 4.5329 | proven | forced | run1 | exact 19.9341448 (conditional, GRH), interval 19.91173 to 19.95709 (conditional, RH), count z=+0.79 |
| 24 | 898330479563234042805018 | 19.97977 | 4.2902 | 4.6581 | proven | forced | run1 | exact 19.9792836 (conditional, GRH), interval 19.95563 to 20.00387 (conditional, RH), count z=-0.92 |
| 25 | 8476755714307942896514218 | 20.37706 | 4.5660 | 4.4641 | proven | forced | run1 | exact 20.3775720 (conditional, GRH), interval 20.35209 to 20.40314 (conditional, RH), count z=-0.27 |
| 26 | 57423465207295272694665210 | 20.48781 | 4.4318 | 4.6246 | proven | forced | run1 | exact 20.4875623 (conditional, GRH), interval 20.46096 to 20.51386 (conditional, RH), count z=+0.81 |
| 27 | 989064484148003554501305942 | 21.12557 | 4.5057 | 4.6907 | proven | forced | run1 | exact 21.1257671 (conditional, GRH), interval 21.09738 to 21.15435 (conditional, RH), count z=+0.30 |
| 28 | 4897158881515817485782226398 | 21.39011 | 4.9955 | 4.2837 | proven | forced | run1 | exact 21.3899183 (conditional, GRH), interval 21.36032 to 21.41938 (conditional, RH), count z=-0.16 |
| 29 | 77398011491019634395995858382 | 21.64380 | 4.6813 | 4.6250 | proven | forced | run1 | exact 21.6431158 (conditional, GRH), interval 21.61236 to 21.67453 (conditional, RH), count z=-0.82 |
| 30 | 218930778393415376053592820378 | 21.62012 | 4.9774 | 4.3451 | proven | forced | run1 | exact 21.6201122 (conditional, GRH), interval 21.58837 to 21.65138 (conditional, RH), count z=+0.25 |
| 31 | 1208207488367388041786312893218 | 21.40027 | 4.4528 | 4.8077 | proven | forced | run1 | exact 21.4010483 (conditional, GRH), interval 21.36895 to 21.43279 (conditional, RH), count z=+0.60 |
| 32 | 80636819370524736608603542384002 | 21.79391 | 4.7144 | 4.6247 | proven | forced | run1 | exact 21.7942972 (conditional, GRH), interval 21.75961 to 21.82831 (conditional, RH), count z=+0.39 |
| 33 | 949608713721347224375594507820538 | 22.20309 | 4.6264 | 4.8004 | proven | forced | run1 | exact 22.2036662 (conditional, GRH), interval 22.16763 to 22.23983 (conditional, RH), count z=+0.03 |
| 34 | 6984726542070170628575400761955138 | 21.96201 | 4.7422 | 4.6328 | proven | forced | run1 | exact 21.9615330 (conditional, GRH), interval 21.92497 to 21.99814 (conditional, RH), count z=-0.41 |
| 35 | 79366925473825932491697635966807790 | 22.32674 | 4.5713 | 4.8854 | proven | forced | run1 | exact 22.3265776 (conditional, GRH), interval 22.28832 to 22.36490 (conditional, RH), count z=-0.54 |
| 36 | 600463590799453873661412017492489310 | 22.56180 | 4.8283 | 4.6753 | proven | forced | run1 | exact 22.5622583 (conditional, GRH), interval 22.52237 to 22.60160 (conditional, RH), count z=-0.79 |
| 37 | 9568457453471421496797220209720959418 | 22.43676 | 4.5057 | 4.9808 | proven | forced | run1 | interval 22.39648 to 22.47777 (conditional, RH), count z=-0.85 |
| 38 | 35228393048251913501596615404484878942 | 22.79585 | 4.2998 | 5.3028 | proven | forced | run1 | interval 22.75340 to 22.83718 (conditional, RH), count z=+0.81 |
| 39 | 658022380311434963642147413562050549362 | 22.60772 | 4.6131 | 4.9027 | proven | forced | run1 | interval 22.56610 to 22.65186 (conditional, RH), count z=-0.68 |
| 40 | 3872152829096406982518155602843667429922 | 22.91473 | 4.9137 | 4.6653 | proven | forced | run1 | interval 22.87101 to 22.95957 (conditional, RH), count z=-1.85 |
| 41 | 59830903165796631130096200088885829810682 | 23.60371 | 4.7795 | 4.9398 | proven | forced | run1 | interval 23.55627 to 23.65009 (conditional, RH), count z=-1.37 |
| 42 | 332197120707633669157155891186273716107422 | 23.40809 | 4.8505 | 4.8273 | proven | forced | run1 | interval 23.36136 to 23.45602 (conditional, RH), count z=-1.18 |
| 43 | 1278471413487877648992342805609345038961458 | 23.52905 | 4.8132 | 4.8895 | proven | forced | run1 | interval 23.48062 to 23.57704 (conditional, RH), count z=-1.45 |
| 44 | 26280871091087779404328845247240346198842242 | 23.81375 | 5.1722 | 4.6060 | proven | forced | run1 | interval 23.76361 to 23.86411 (conditional, RH), count z=-0.47 |
| 45 | 589860850764388684335160104003112596606148770 | 23.93618 | 4.7663 | 5.0231 | proven | forced | run1 | interval 23.88334 to 23.98735 (conditional, RH), count z=-0.04 |
| 46 | 8303498562856518156663715825593704499463927830 | 23.93448 | 5.0186 | 4.7708 | proven | forced | run1 | interval 23.88114 to 23.98769 (conditional, RH), count z=+0.48 |
| 47 | 98265872267291430810410718879229199222121017070 | 24.26310 | 4.8945 | 4.9586 | proven | forced | run1 | interval 24.20804 to 24.31847 (conditional, RH), count z=+1.64 |
| 48 | 547492405026359434280012815186761669686845515318 | 24.28325 | 5.1783 | 4.6906 | proven | forced | run1 | interval 24.22726 to 24.33946 (conditional, RH), count z=+0.26 |
| 49 | 4805318054149103924501091731362741266464924141502 | 24.14165 | 5.2148 | 4.6308 | proven | forced | run1 | interval 24.08537 to 24.19903 (conditional, RH), count z=+0.07 |
| 50 | 87614873044177960290560041381316470690738632093138 | 24.43488 | 4.9560 | 4.9315 | proven | forced | run1 | interval 24.37564 to 24.49353 (conditional, RH), count z=+0.02 |
| 51 | 514948421191421328770009757560459048192467871136438 | 24.88630 | 4.8494 | 5.1329 | proven | forced | run1 | interval 24.82495 to 24.94680 (conditional, RH), count z=+1.59 |
| 52 | 2640979477500981955548246999642988707202653618725418 | 24.61353 | 5.0455 | 4.8793 | proven | forced | run1 | interval 24.55184 to 24.67397 (conditional, RH), count z=-1.54 |
| 53 | 18023897826882368920843933308281408311784780066326182 | 24.88127 | 5.0884 | 4.8915 | proven | forced | run1 | interval 24.81939 to 24.94479 (conditional, RH), count z=+0.07 |
| 54 | 627017884630479572420311927124492357498506092219146982 | 24.96045 | 4.9092 | 5.0863 | proven | forced | run1 | interval 24.89631 to 25.02567 (conditional, RH), count z=-1.73 |
| 55 | 5059703892651416996982789893111750435113388987580058338 | 25.25299 | 4.9599 | 5.0925 | proven | forced | run1 | interval 25.18648 to 25.31948 (conditional, RH), count z=-0.45 |
| 56 | 29222204695582493158797016151458086384115902708650169438 | 25.07658 | 4.9277 | 5.0903 | proven | forced | run1 | interval 25.00983 to 25.14367 (conditional, RH), count z=-0.83 |
| 57 | 613193825220373385206103636521585374276158944318244680098 | 25.36369 | 5.1747 | 4.9023 | proven | forced | run1 | interval 25.29530 to 25.43378 (conditional, RH), count z=+0.35 |
| 58 | 5921218676442063071077945860160765486254152313711726818970 | 25.45541 | 4.9894 | 5.1033 | proven | forced | run1 | interval 25.38460 to 25.52590 (conditional, RH), count z=+0.57 |
| 59 | 61989648108206059322140471588725219628813496445930710060322 | 25.47227 | 4.9260 | 5.1725 | proven | forced | run1 | interval 25.40048 to 25.54429 (conditional, RH), count z=+0.70 |
| 60 | 266308449021920097980437719470503234597842006018725122050510 | 25.69106 | 5.1475 | 4.9920 | proven | forced | run1 | interval 25.61919 to 25.76575 (conditional, RH), count z=-0.32 |
| 61 | 7382117454610128068184600522230556029373931735568564710898310 | 25.58413 | 5.2091 | 4.9127 | proven | forced | run1 | interval 25.50968 to 25.65905 (conditional, RH), count z=+0.85 |
| 62 | 15408773186206739145268824451312297586234093212166433238412898 | 26.08076 | 5.2698 | 4.9502 | proven | forced | run1 | interval 26.00337 to 26.15640 (conditional, RH), count z=+1.25 |
| 63 | 597906277995784066793965499455614971471117339805641726858890638 | 25.68913 | 5.0635 | 5.0746 | proven | forced | run1 | interval 25.61177 to 25.76630 (conditional, RH), count z=+2.53 |
| 64 | 7063881886837333103352032479719295811808856420835599483379487282 | 26.19056 | 5.1428 | 5.0940 | proven | forced | run1 | interval 26.11076 to 26.27091 (conditional, RH), count z=+1.29 |
| 65 | 26458832470777386090911757251040696181166753399734803500071304922 | 26.32892 | 5.2782 | 4.9892 | proven | forced | run1 | interval 26.24732 to 26.40971 (conditional, RH), count z=+0.30 |
| 66 | 691113329609441500755807120492457999194911590073952742033209568830 | 26.38162 | 5.4881 | 4.8080 | proven | forced | run1 | interval 26.29862 to 26.46480 (conditional, RH), count z=+0.20 |
| 67 | 9214069436066830127770918487182483365204396127558343104398101580822 | 26.30795 | 5.1669 | 5.0929 | proven | forced | run1 | interval 26.22474 to 26.39321 (conditional, RH), count z=-1.07 |
| 68 | 60149620939974772938648661593565547513229941743198385434539911474358 | 26.56312 | 4.8821 | 5.4420 | proven | forced | run1 | interval 26.47594 to 26.64804 (conditional, RH), count z=-0.32 |
| 69 | 135450548258811566849451102779462241586882771648956295540671947591742 | 26.77599 | 5.0442 | 5.3095 | proven | forced | run1 | interval 26.68988 to 26.86424 (conditional, RH), count z=+0.41 |
| 70 | 1341394253645064673826592932753831919725443063861753730838117436578798 | 26.64236 | 5.1991 | 5.1252 | proven | forced | run1 | interval 26.55401 to 26.72996 (conditional, RH), count z=+0.09 |
| 71 | 32076861144457372265220703390876153868479979376328261786240082490784278 | 26.90432 | 5.1434 | 5.2322 | proven | forced | run1 | interval 26.81318 to 26.99430 (conditional, RH), count z=-0.79 |
| 72 | 582329815148712960770269569276820503236439164779488859308661706335135362 | 26.85394 | 5.2193 | 5.1463 | proven | forced | run1 | interval 26.76246 to 26.94638 (conditional, RH), count z=-1.12 |
| 73 | 6732898220129341530526516201813907757613972583792317880675740386521713662 | 27.07605 | 5.3862 | 5.0284 | proven | forced | run1 | interval 26.98202 to 27.17013 (conditional, RH), count z=+2.28 |
| 74 | 83741154111476255511076331829267370742505579619244498214712158881427607170 | 26.99236 | 5.4674 | 4.9381 | proven | forced | run1 | interval 26.89607 to 27.08632 (conditional, RH), count z=-0.77 |
| 75 | 123855671276278066554544823899057063002241892472342621829675578605252415870 | 27.06819 | 5.1274 | 5.2805 | proven | forced | run1 | interval 26.97320 to 27.16443 (conditional, RH), count z=+0.18 |
<!-- table:end -->

## Stage 2 generator: calibration (Stage 2A, 6-7 Dec 2026)

`kt hunt record --digits D` looks for twin primes K·2^m ± 1 with a 40-bit odd K. It proves each one with LLR and Proth
tests and writes a certificate, which `software/recheck_cert.py` re-checks independently. Machine: i5-11400F, 6 cores
and 12 threads, GMP arithmetic with the special-form reduction.

| digits | sieve depth | sieve | −1 tests per twin (expected) | measured run | expected time per twin |
|---|---|---|---|---|---|
| 300 | 2^26 | 0.2 s | 460 | 10 twins in 0.6 s | 0.1 s |
| 1,000 | 2^31 | 2.3 s | 3,614 | 3 twins in 28 s | 6 s |
| 2,000 | 2^33 | 11.5 s | 12,767 | 1 twin in 76 s | 76 s |
| 3,000 | 2^35 | 35 s | 25,544 | 1 twin in 24 min (unlucky: 3.7× the expected tests) | 6.3 min |
| 5,000 | (2^38) | - | 60,203 | not run | 50 min (predicted) |
| 10,000 | (2^40) | - | 217,375 | not run | 14.0 h (predicted) |

Predicted depths are capped at 2^40, the deepest sieve `--depth auto` reaches. The two predicted rows are for this
stage's GMP arithmetic. With the later `fft` arithmetic, 5,000 digits has since been run (T22: 23.7 min per twin
measured, 20.6 predicted); 10,000 digits was run with the still later `vfft` arithmetic (T35: 3 twins in 8.3 h; 3.3 h expected per twin).

One test takes 1.18 s at 10,000 digits, against 4.07 s with GMP's generic reduction. Full tables, the table k against
random k comparison and the independent checks are in `results/stage2/calibration.md`. Faster squaring on the CPU is
described below (Stage 2C); a GPU sieve and batched GPU tests come next.

### Squaring options (Stage 2C)

`kt time`, `kt test`, `kt sieve` and `kt hunt` take `--reduce special|generic|fft|vfft|auto` (`kt sieve` uses it only to
time a test for `--to auto`, resolving `auto` as a new hunt would, so its depth matches the hunt's):

- `special`: GMP squaring, then the reduction that uses K·2^m ≡ ±1.
- `generic`: GMP squaring and GMP's general reduction.
- `fft`: our own floating-point FFT squaring, with a division-free Montgomery reduction (R = 2^m) on the raw limbs
  for K < 2^64 (the residue is carried as x·2^m mod N; the special reduction for larger K). A square whose
  round-off error is above 0.25, or that fails the size guard, the carry check or the check that the unused outputs
  are zero, is thrown away and done again with GMP (counted as a fallback). The passes around
  the transform use AVX-512 or AVX2 when the CPU has them (chosen at run time; same results as the plain code).
  The environment variable `KT_SIMD` (`auto`, the default, or `avx512`, `avx2`, `scalar`) picks the level for the
  whole run; a level the CPU lacks is an error. `kt time` prints the level, and each hunt session records it (`simd`).
- `vfft`: our own transform, written for this problem (`generator/kt-core/src/vsq/`). Each thread tests 8
  candidates of the same m at once (4 with AVX2; it needs AVX-512, or AVX2 with FMA): digit j of all 8 numbers sits
  in one vector, so every pass over the data works on 8 numbers. The residues stay in digit form for the whole test
  (balanced 21-bit digits at 10,000 digits); a step is a right-angle transform at a length that may be shorter than
  the square (1,536 at 10,000 digits, against 2,048 for `fft`; the few coefficients that wrap around are restored by
  a short exact product), the squaring, and a Montgomery step with two carry chains done on the digits. A number
  whose step fails a check (round-off error above 0.25, a size guard) is tested again with `special`, the others in
  its group go on. The transform's table of lengths ends near 281,000 digits; above that size `kt` works with
  the slower `fft` or `special` arithmetic. A larger table is planned. A hunt keeps the test order, so its record is the same as with any other reduction; the +1 side
  of a −1 prime is tested with `special`. K·2^e must fit in 61 bits (e is what m leaves over a whole number of
  digits; any K up to 40 bits fits); other numbers are tested as with `fft`. `kt time` and `kt bench` print seconds
  per number of a full group. A tag keeps its reduction, so a `vfft` tag can only be continued on a CPU with
  AVX-512, or AVX2 with FMA; elsewhere `kt` says so and leaves the record as it is.
- `auto` (default): a new record hunt uses `vfft` where the CPU and the size allow it (T33); otherwise, and for
  single tests (`kt time`, `kt test`, `kt bench`) and family hunts, it times both `special` and `fft` at the size
  and uses the faster. A hunt resolves it once for a new tag and stores the choice in the record (`reduce_resolved`); a resume must use the same method, and `auto`
  keeps the stored one without timing again. The timing runs on one thread; the FFT chain gains less from extra
  threads than `special` (T18: 4.77 against 5.18 effective threads on 6 cores / 12 threads), so near the
  ~700-digit crossover a many-thread hunt may run faster with `--reduce special` than with what `auto` picked.

In the plain order with `fft` or `vfft`, `kt hunt` re-tests about 1 in N of the −1 composites with `special` (`--spot-check N`, default 100;
`0` turns it off), and with `fft` every +1 composite that follows a prime −1 side (always; these are rare, and each
could be a lost twin). A disagreement stops the hunt with an error naming K and m. The record counts `fft_fallbacks`,
`max_fft_error`, `spot_checks`, `spot_disagreements`, `plus_checks` and `plus_disagreements`. `kt test` without
`--cert` re-checks an `fft` or `vfft` twin with GMP (the certificate checked in memory) before printing "twin primes".

**Checked order** (`--chain checked`; what a new `vfft` hunt uses, T31). Spot checks cover 1 test in 100. The
checked order covers every squaring of every −1 test: the −1 side first gets a Fermat test to base 3 in the same vector
lanes (3^K, then m squarings; N is a probable prime iff the end is 9), and that chain carries the Gerbicz check: the
squarings are cut into about √(m/5) blocks, a running product of the block ends is kept with GMP, and at the end
one identity between the last two products must hold. A wrong residue anywhere breaks it (a residue wiped to zero
is caught by a test for a zero product), and the number is then tested again with GMP (`gerbicz_failures` in the record; `gerbicz_checks` counts the tests that reached the check).
A number that fails the Fermat test is composite. A probable prime gets the LLR test with `special`
(`fermat_prp`; one that LLR finds composite is counted in `fermat_pseudoprimes`), and after an LLR prime the +1
side is tested with `special` as before. So every "prime" comes from GMP arithmetic and every "composite" from a
checked chain; no spot checks are made. The order is stored in the record (`chain`); a resumed tag keeps it
(`--chain auto`, the default), and records written before the option existed continue in the plain order.
`--chain plain` gives a new `vfft` hunt the old order with spot checks; `fft` hunts, and `vfft` hunts on sizes the
chain does not take, are always plain. `kt bench --side fermat --reduce vfft` times the checked test on a list.

Checked against plain (T31, 7 Dec 2026; `logs/t31_bench.log`, `results/stage2/t31_summary.json`): the check costs
2.2% of a test on one thread at 10,000 digits (2.5% at 5,000), about what the spot checks cost a plain hunt.

| digits | 12-thread hunt, plain with spot checks | 12-thread hunt, checked | tests covered, plain → checked |
|---|---|---|---|
| 5,000 | 85.2 /s | 85.4 /s | 1 in 100 → all |
| 10,000 | 18.58 /s | 18.63 /s | 1 in 100 → all |

32,544 checks in these hunts, none failed; in tests, 1,000 of 1,000 injected silent faults were caught.

`kt hunt record --digits D --exact-digits` sizes m so that every K of the range gives exactly D digits on both sides
of the pair (without it m is sized for the largest K, and smaller K can give D − 1 digits; T30a).

One LLR test, one thread (`kt time`; `logs/s2c_time_mont.log`, 5,000 and 10,000 digits from `logs/c2_t18.log`):

| digits | special | fft | fft speed-up |
|---|---|---|---|
| 300 | 0.35 ms | 0.42 ms | 0.80× |
| 700 | 2.0 ms | 1.8 ms | 1.13× |
| 1,000 | 4.8 ms | 3.9 ms | 1.26× |
| 3,000 | 70 ms | 32 ms | 2.22× |
| 5,000 | 244 ms | 105 ms | 2.31× |
| 10,000 | 1.18 s | 0.44 s | 2.66× |

Below about 700 digits `fft` is slower and `auto` picks `special`.

`vfft` against `fft` (T33, 7 Dec 2026; `logs/t33_bench.log`, `results/stage2/t33_summary.json`). One thread: seconds
per number in full groups of 8. Whole PC: −1 tests per second of a 12-thread hunt at the PC's 65 W power limit.

| digits | one thread, fft | one thread, vfft | 12-thread hunt, fft | 12-thread hunt, vfft | joules per test, fft → vfft |
|---|---|---|---|---|---|
| 5,000 | 0.106 s | 0.047 s | 37.6 /s | 85.6 /s | 1.79 → 0.79 |
| 10,000 | 0.446 s | 0.201 s | 8.24 /s | 18.2 /s | 8.0 → 3.63 |
| 20,000 | 2.01 s | 1.13 s | | | |

Against two established programs on the same PC, same candidates, same evening (T27b, 7 Dec 2026; one process
per thread on lists of 24 sieved candidates; `results/stage2/t27b_yardstick.json`). −1 side; kt runs its checked
Fermat test, PFGW 4.1.9 (gwnum) its Fermat test, PRST 14.0 its default test, which is a proof. One thread:
seconds per test; whole PC: tests per second.

| digits | kt, one thread | PFGW, one thread | PRST, one thread | kt, whole PC | PFGW, whole PC | PRST, whole PC |
|---|---|---|---|---|---|---|
| 5,000 | 0.049 s | 0.039 s | 0.097 s | 84.0 | 97.0 | 39.4 |
| 10,000 | 0.207 s | 0.178 s | 0.412 s | 18.9 | 20.9 | 9.2 |
| 20,000 | 1.16 s | 0.75 s | 1.64 s | 2.95 | 5.18 | 2.35 |

All three give the same verdict on every candidate. On the +1 side PRST and kt are level at 5,000 and 10,000
digits. At 20,000 digits kt's transform length is not tuned yet. The other two programs test one number at a
time; they do not sieve for twins, pair the two sides or write certificates.

Re-calibration of the whole program with these defaults (T34, 7 Dec 2026; `results/stage2/calibration_t34.md`):
three proven twins each at 1,000, 2,000, 3,000 and 5,000 digits in 3.3 s, 35 s, 56 s and 14.3 minutes per twin,
every certificate re-checked, 269,470 Gerbicz checks with none failed; 227 −1 tests/s at 3,000 digits.

Re-calibration with `--reduce auto` (T18, 12 threads; `results/stage2/calibration_2c.md`,
`report/figures/s2c_speedup.png`): 7 twins proven at 1,000-3,000 digits, every certificate re-checked, no FFT fallback
and no spot-check disagreement. At 3,000 digits the whole PC runs 128.6 −1 tests/s (72.5 with `special`). Predicted
time per twin with the sieve capped at 2^40: 2.5 min at 3,000 digits, 21 min at 5,000 and 5.6 h at 10,000 (13.8 h
with `special`).
