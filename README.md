# NEO-cursor8D

MATLAB code for the manuscript: **Bilateral Motor Representation in Unilateral Epidural BCI Enables Fine-grained Two-dimensional Control**

Clinical trials: NCT05920174, NCT06990412

## Overview and scope
The NEO (Neural Electronic Opportunity) is a wireless, minimally invasive epidural BCI: two 4-electrode Pt–Ir arrays (8 channels, sampled at 1000 Hz) over the hand sensorimotor cortex.
- **P01**: male, C4 AIS A, implanted over the **right** sensorimotor cortex (left movements ipsilateral to implant).
- **P02**: female, C3 AIS C, implanted over the **left** sensorimotor cortex (left movements contralateral to implant).
- Paradigm: instructed-delay single movements (LE, LH, RE, RH = left/right elbow flexion, left/right hand grasp) and dual movements (LE&LH, LE&RE, LH&RH, RE&RH), interleaved with Rest.

This is a **partial public release** covering offline PSD analyses and Center-out simulation from two processed datasets. Not included: raw ECoG / MNE-Python preprocessing and DPSS TFR (ED Fig. 3), surrogate-signal simulation (Fig. 2f), online experiments and mapping-vector optimization (Fig. 4, ED Table 3–4; scripts use precomputed `Pv_best`), and long-term stability (Fig. 5, ED Fig. 8).

## Requirements and data setup
- MATLAB R2023b+ and **Statistics and Machine Learning Toolbox** only. Communications Toolbox is **not** needed (`randsrc` replaced by inverse-CDF sampling); colormaps are vendored in `utils/slanCM_palette.m` (adapted from `slanCM` by slandarer, File Exchange #120088).
- Download `PSDdata-P01.mat` and `PSDdata-P02.mat` from Figshare into `data/` (git-ignored). These two files suffice for all scripts here.

| Variable | Size | Description |
|---|---|---|
| `Spectra` | `76 × 8 × N` double | Trial-wise Welch PSD (`μV²/Hz`): frequency × channel (CH1–CH8) × trial |
| `fb` | `76 × 1` double | 1.953–148.438 Hz, spacing 1.953 Hz (= 1000/512) |
| `Ylab` | `N × 1` double | Labels: `100`=Rest; `101–104`=LE/LH/RE/RH; `121, 122, 125, 126`=LE&LH, LE&RE, LH&RH, RE&RH |

- Epoch counts (rest + movement): P01 = **5,588**; P02 = **1,912**.
- Rest and movement epochs strictly alternate (`Ylab(1:2:end)=100`, `Ylab(2:2:end)`=movement). `erds_spectra.m` optionally reads non-public `data/HGseqdata-P*.mat` for HG time courses and skips that block if absent.
- Features (Methods): encoding uses high-gamma (>50 Hz) RMS `sqrt(Spectra)` minus rest mean (task 0.2–1.2 s, baseline −1–0 s); decoding uses `log10(Spectra)` with shrinkage LDA (`fitcdiscr`, `Gamma=0.5`, uniform priors, train-set z-score).

## How to run
1. `cd` to the repository root (all paths are relative `data/...`) and run `startup` once per session to add `utils/`.
2. Set `SUBJECT` (`'P01'` or `'P02'`, default `'P01'`) in base workspace before running a script:
   ```matlab
   SUBJECT = 'P02'; movement_dpca
   SUBJECT = 'P02'; dual_psd_decomposition
   SUBJECT = 'P02'; decoding_confusion_matrices
   ```
   Exception: `erds_spectra.m` always runs both P01 and P02. Do not run these scripts inside a plain script `for` loop—`clearvars -except SUBJECT` at the top of each script wipes loop variables (use separate functions or calls).
3. Axis limits and display orders are tuned for manuscript panels (subject-specific). `movement_dpca` stores `explVar_single` (not printed); `componentVar(1:2)` = **24.85%/1.75%** (P01) and **21.82%/5.07%** (P02), matching the paper.

## Scripts and manuscript figures
| Script | Paper figure | Content | Runtime |
|---|---|---|---|
| `erds_spectra.m` | Fig. 1c | CH3 SNR (`10log10 PSD_move − 10log10 PSD_rest`) with 99% CIs; optional HG traces | <1 min |
| `movement_dpca.m` | Fig. 2a, c | HG-minus-rest patterns, z-score, `NEO_single_DPCA`, single-trial & dual projections with 50% ellipses | <1 min |
| `class_psd_maps.m` | ED Fig. 4a | CH×frequency RMS maps (`[-0.3, 0.3]`, coolwarm) after 98th-percentile HG-peak trial rejection | <1 min |
| `class_distance_clustering.m` | ED Fig. 4b, Fig. 2b | Pairwise Mahalanobis distances (`raks` order, subject `clim`) and Ward dendrogram | <1 min |
| `dual_psd_decomposition.m` | Fig. 2e, ED Fig. 5a, b | Dual HG RMS regressed (`fitlm`) on self-PCs, orthogonal PCs, and single-movement bases; R² bars, `(w_a,w_b)` scatters | ~1–3 min |
| `decoding_confusion_matrices.m` | ED Fig. 7a–d (left) | Shrinkage LDA confusion matrices (5-class and merged 4D + rest, 100 repeats) | ~1–3 min |
| `offline_bci_simulation.m` | Fig. 3b, 3d | 9-class / 4D confusion matrices; Center-out simulation (radius 0.4, hit 0.11, max 10 s, gain 0.025/0.2 s, 9 rounds) with `Pv_best` and direction permutations | ~6–15 min |

Merged 4D groups (label → raw codes; rest stays 100):
- **P01**: 101←{101,122}, 102←{102,121,125}, 103←{103}, 104←{104,126}.
- **P02**: 101←{101}, 102←{102,121}, 103←{103,122,126}, 104←{104,125}.
- Both decoding scripts exclude P02 outlier trials `indx = [29 164 627 857 858 1025 1026 1527 1528]` (raw trial indices).

