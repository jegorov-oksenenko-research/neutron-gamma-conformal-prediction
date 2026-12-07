
# Neutron and Gamma Pulse Separation Using Conformal Prediction under Noise and Time Shifts

**Authors:** Elina Oksenenko, Aleksandr Jegorov, Irina Zaitseva, Dmitry Shlaev, Tatiana Smirnova, Natalya Breider.

**Conference:** SUMMA 2026  
**Status:** Accepted for publication

## Overview

This study investigates the reliability of neutron–gamma pulse shape discrimination using conformal prediction.

The main objective is to determine how Gaussian noise and temporal shifts affect classification reliability and prediction-set coverage.

## Dataset

The research is based on an open experimental dataset recorded using an NE213A scintillation detector.

- Total pulses: 21,001
- Neutron events: 13,822
- Gamma events: 7,179
- Samples per pulse: 1,001
- Target coverage: 95%

[Original dataset](https://zenodo.org/records/16730902)

## Methods

- Pulse shape discrimination (PSD)
- Logistic regression
- Split conformal prediction
- Global and class-conditional calibration
- Peak-aligned signal preprocessing
- Gaussian noise and time-shift simulations

## Results

| Signal condition | Global coverage | Class-conditional coverage |
|---|---:|---:|
| Original signals | 94.93% | 95.02% |
| Gaussian noise at 10 dB | 82.13% | 83.16% |

The results demonstrate that:

- Conformal prediction achieves approximately nominal coverage under original signal conditions.
- Strong Gaussian noise reduces empirical coverage.
- Peak alignment improves robustness against the tested temporal shifts.
- High decision acceptance does not necessarily indicate reliable prediction-set coverage.
- Global conformal prediction and conventional confidence thresholding produce equivalent accepted decisions and errors at matched acceptance in the investigated setting.

The conclusions are limited to the studied dataset and synthetic perturbations.

## Repository Contents

- `src/` — source code
- `docs/` — supporting documentation

## Publication

8th International Conference on Control Systems, Mathematical Modeling, Automation and Energy Efficiency (SUMMA 2026).

Lipetsk, Russia, November 11–13, 2026.

- Publication status: Accepted
- DOI: Pending
- IEEE Xplore: Pending

## Researcher Profiles

- [Elina Oksenenko — ORCID](https://orcid.org/0009-0006-4646-0215)
- [Aleksandr Jegorov — ORCID](https://orcid.org/0009-0003-8477-3050)

## Copyright

Research materials are made available subject to publisher policies, dataset licensing, and co-author permissions.
