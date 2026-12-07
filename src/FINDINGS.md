# Pilot Experiment Results

September 17, 2026

These results summarize the initial exploratory experiment on the supplied dataset.

## Dataset

The selected PuBe subset (2 MeV threshold) contains 21,001 waveforms with 1,001 samples each:

- 13,822 neutron events (label 0)
- 7,179 gamma events (label 1)

Class labels were verified against the separate training and test files for each class. Validation labels also matched the corresponding records in the full dataset.

No duplicate rows were found after rounding to five decimal places, and no non-finite values were detected. The original training, test, and validation sets are mutually disjoint and together constitute the full dataset. The absence of duplicate rows does not establish statistical independence between recorded events.

## Results across five data splits

| Condition | Coverage | Single-class acceptance | Error rate among accepted decisions |
|---|---:|---:|---:|
| Original signals | 95.09% | 95.65% | 5.14% |
| Added noise, 20 dB | 93.60% | 94.33% | 6.78% |
| Added noise, 10 dB | 82.12% | 93.58% | 19.11% |
| Time shift of +20 samples | 79.83% | 95.18% | 21.19% |

The target coverage is 95%. Acceptance is the proportion of events assigned a single-class prediction set.

## Class-specific coverage

Under the original signal conditions, the base classifier achieves an accuracy of 93.35%. Conformal coverage is 97.20% for neutron events and 91.03% for gamma events.

This difference illustrates the importance of class-specific evaluation, even when overall coverage is close to the nominal target. Lower coverage for an individual class does not, by itself, violate the marginal coverage guarantee of standard conformal prediction.

With a positive time shift of 20 samples, gamma-event coverage decreases to 41.42%, while neutron-event coverage remains at 99.87%. Since the pilot uses fixed integration windows, these results cannot be generalized to methods that realign individual pulses.

## Interpretation

Strong signal perturbations substantially increase classification errors, although the proportion of single-class predictions remains high. Conformal prediction does not necessarily identify a change in signal conditions or abstain from classification under distribution shift.

The results therefore do not support a general guarantee of reliability under distribution shift.

The five data splits overlap. Standard deviations across runs measure sensitivity to data splitting rather than uncertainty estimated from independent experiments.

All reported values were generated using `run_psd.py`. Detailed metrics and error denominators are available in the `results/` directory.

