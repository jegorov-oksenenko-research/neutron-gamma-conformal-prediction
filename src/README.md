# Neutron–Gamma Pulse Shape Discrimination and Conformal Prediction

This repository documents an exploratory study of neutron–gamma classification and conformal prediction under noise and time shifts. The code was tested with Python 3.12.

## Running the experiment

Extract the project archive and place the original `Datasets.zip` in the project directory. Open a terminal in that directory and create a virtual environment:

```bash
python -m venv .venv
```

Windows (PowerShell):

```powershell
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe run_psd.py --archive Datasets.zip --out my_results
```

Linux:

```bash
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python run_psd.py --archive Datasets.zip --out my_results
```

Five runs are performed by default. For a quick test, add `--seeds 17` to the run command.

The dataset archive does not need to be extracted. Loading and validating the data takes longer than training the model. Several gigabytes of available RAM are recommended. The experiment runs locally without a GPU or MATLAB. Dependency versions are pinned to the tested environment.

## Dataset and validation

Only the `PuBe/NE213A_PbBe_2.0MeV_21001/Dataset` subset is used. The original `PbBe` spelling and `.txt.txt` file extensions are retained.

Labels were verified by matching records against the separate neutron and gamma files: label 0 corresponds to neutrons and label 1 to gamma events.

The loader checks for non-finite values, duplicate rows after rounding to five decimal places, inconsistencies in validation labels, and overlap between the original training, test, and validation sets. Rounding is used for these comparisons because the split files have lower numerical precision.

The full `Dataset` already includes the events stored in the split directories; these files must not be concatenated. Subsets with energy thresholds of 3–5 MeV are excluded, and overlap with these subsets was not assessed. The SHA-256 hash of the original archive is recorded in `audit.json`.

The time-of-flight (TOF) labels are supported by the original dataset publication. The archived records alone do not allow independent replication of the experimental labeling procedure.

## Experimental protocol

### Data splitting

Individual events are randomly divided into training (60%), calibration (20%), and test (20%) sets using seeds 17, 29, 43, 71, and 101. Neither stratification nor class balancing is applied. Split indices are saved, and models are trained from scratch. Within each run, the trained model and conformal threshold remain fixed across all perturbation conditions.

### Signal processing and classification

- The baseline is the median of the first 100 samples of each waveform.
- The reference index `a` is the median peak position in the training set.
- The total integration window is `[a-20, a+300)`.
- Tail integration windows are `[a+k, a+300)`, where `k = 20, 40, 80, 120`.
- Four tail-to-total area ratios are extracted after baseline subtraction.

The windows are fixed relative to `a`; individual pulses are not realigned. These windows were selected for the exploratory experiment and were not optimized.

The conventional charge comparison (CC) baseline uses the first feature, with a threshold set halfway between the two class medians in the training set. The main classifier uses `StandardScaler` and `LogisticRegression(C=1)`. The scaler is fitted exclusively on the training data.

### Split conformal prediction

The nonconformity score is `s_i = 1 - p(y_i | x_i)`. With `alpha = 0.05`, the calibration rank is `k = ceil((n_cal + 1) * (1 - alpha))`.

The threshold `q` is the k-th order statistic of the calibration scores, without interpolation. If `k > n_cal`, the threshold is infinite. A class is included in the prediction set when `1 - p(y | x) <= q`.

Empty and two-class prediction sets are not accepted as single-class decisions. Prediction-set coverage is distinct from classification accuracy and does not impose a 5% error limit on accepted decisions. In binary classification, a shared conformal threshold is related to conventional confidence-based rejection. This experiment does not establish superiority over maximum-probability thresholding.

### Signal perturbations

Perturbations are applied only to test waveforms, before baseline re-estimation and feature extraction.

- White Gaussian noise at SNR levels of 40, 30, 20, and 10 dB.
- Signal RMS is calculated within `[a-20, a+300)` after baseline subtraction.
- Noise amplitude is determined by `sigma_noise = RMS_signal / 10**(SNR/20)`. These SNR values refer to the added noise, not the total measured detector noise.
- The same standard Gaussian noise realization is scaled to obtain different noise levels.
- Time shifts of -20, -10, -5, +5, +10, and +20 samples are applied without circular wrapping. Vacated positions are filled with the original median baseline.

Time shifts are expressed in samples rather than nanoseconds.

## Output files

| File | Description |
|---|---|
| `audit.json` | Dataset structure and label validation |
| `config.json` | Model parameters, integration windows, and conformal thresholds |
| `split_indices.npz` | Original row indices for each split |
| `metrics_by_seed.csv` | Per-run metrics, error counts, and denominators |
| `cc_baseline.csv` | Charge comparison baseline results |
| `summary.csv` | Means and standard deviations across five runs |
| `pilot_results.png` / `.pdf` | Diagnostic plots |
| `example_pulses.png` | Individual waveform examples from each class |
| `environment.json` | Software versions and execution time |

## Limitations

- Random event-level splits do not establish generalization to independent measurement sessions. Session and acquisition-time identifiers were not established in the selected files.
- The five runs use overlapping data. Their standard deviations describe sensitivity to data splitting and cannot be treated as confidence intervals from independent experiments. Dividing the standard deviation by the square root of five is therefore not a justified confidence-interval procedure.
- The sampling interval, amplitude units, and complete preprocessing history of the supplied waveforms were not verified. Synthetic noise should not be interpreted as a precise model of detector electronics.
- Time-shift results partly reflect the sensitivity of fixed integration windows. Pulse realignment requires separate evaluation.
- The integration windows and perturbation ranges are preliminary. The experiment is exploratory rather than an independent final evaluation. Previously inspected test data cannot subsequently be treated as an unseen test set.
- Further evaluation requires physical justification of integration windows, appropriate statistical uncertainty estimates, and class-specific analysis. Coverage and error rates among accepted decisions must be reported separately.

See [FINDINGS.md](FINDINGS.md) for the pilot results.

## References

- [Experimental dataset (Zenodo)](https://zenodo.org/records/16730902)
- [Dataset publication](https://arxiv.org/abs/2508.02750)
- [Conformal prediction](https://arxiv.org/abs/2107.07511)
- [Conformal prediction beyond exchangeability](https://arxiv.org/abs/2202.13415)
