# Frequency-resolved causal analysis of transonic buffet

How does the coupling between shock motion, flow separation and the wake vary with frequency? This Python program uses [Tigramite](https://github.com/jakobrunge/tigramite) to run PCMCI with a partial correlation test (ParCorr) on band-pass filtered pressure signals. It reports the direction, lag and signed statistic for each tested link.

The default case is **nominal transonic buffet at Mach 0.71 and 5.2° angle of attack**. The analysis uses three preselected pressure probes and three prescribed frequency bands.

## Quick start

Run these commands from the repository root in a Python 3.12 environment.

```bash
python -m pip install -r requirements.txt
python causal_pcmci_nominal_buffet.py --demo
```

The demo generates 26 synthetic probe records in memory, selects three of them and runs the full analysis. It writes a CSV with **54 tests** and a six-panel figure in PNG and PDF formats to `demo_output/`. The demo uses a fixed random seed and leaves any local `pressure.txt` untouched.

![Synthetic demonstration of six PCMCI heatmaps. Columns show low, mid and high frequencies. Rows show lags of one and two samples.](docs/synthetic_heatmaps.png)

*Software demonstration using synthetic signals. The figure illustrates how to read the output. The repository contains no CFD pressure records.*

## Run with pressure data

Place `pressure.txt` in the working directory or supply a path with `--input`.

```bash
python causal_pcmci_nominal_buffet.py --input pressure.txt
```

Use a **whitespace-delimited file without a header**. Each row represents one probe at one flow condition. The excerpt below illustrates the first four samples of two rows. A complete input needs at least 23 probes for the selected case.

```text
0.71  5.2  0.050  0.032  0.9172  0.9181  0.9176  0.9169
0.71  5.2  0.100  0.043  0.8731  0.8740  0.8726  0.8734
```

| Columns | Contents |
| --- | --- |
| 1–2 | Mach number and angle of attack in degrees |
| 3–4 | Probe coordinates normalized by chord, `x/c` and `y/c` |
| 5 onward | Synchronized pressure samples at uniform time intervals |

Use the same number of samples on every row. Provide finite values and records long enough to resolve the lowest frequency of interest. At 10 Hz, one cycle spans 2,000 samples at the default sampling rate.

### Check the probe mapping

The loader selects one matching flow condition and sorts its probes by increasing `x/c`. Ties retain the input order. **Check the coordinates printed at startup** to confirm that the probes represent the intended regions.

| Sorted position | Signal | Flow region |
| ---: | --- | --- |
| 9 | `Shock_S9` | Shock oscillation |
| 16 | `Separation_S16` | Separated flow |
| 23 | `Wake_S23` | Wake |

## Analysis settings

The program designs a Butterworth band-pass filter with `N=4` in second-order sections. It filters forward and backward, then standardizes each signal within its band. PCMCI selects candidate parents and tests lagged conditional dependencies separately for each band.

| Setting | Default |
| --- | --- |
| Sampling rate | 20,000 Hz |
| Low, mid and high bands | 10–40 Hz, 40–300 Hz and 300–9,999 Hz |
| Tested lags | 1 and 2 samples, equivalent to 50 and 100 µs |
| Parent selection | `pc_alpha=0.01` |
| Link threshold | Unadjusted p ≤ 0.01 |

To use another case, edit the constants at the top of [the script](causal_pcmci_nominal_buffet.py). Set `TARGET_MA`, `TARGET_AOA` and `PROBES` for the selected geometry and condition. Set `FS_HZ` to the sampling rate of the **stored records**. Keep each band below the Nyquist frequency and choose `TAU_MIN` and `TAU_MAX` in samples. The demo assumes the original settings.

## Read the results

Data runs write to `results/`. Repeating a run replaces the files with the same names.

| File | Contents |
| --- | --- |
| `pcmci_links.csv` | Band limits, source, target, lag in samples and µs, signed ParCorr statistic, p-value and threshold flag for every test |
| `shallow_buffet_causal_heatmaps_lag1_lag2.png` | Six heatmaps at 300 dpi |
| `shallow_buffet_causal_heatmaps_lag1_lag2.pdf` | The same heatmaps for printing |

Read each panel from the **source column** to the **target row**. For example, in the high-frequency panel at lag 2, the cell in column `Separation_S16` and row `Wake_S23` tests whether separation pressure 100 µs earlier is associated with current wake pressure after conditioning. The synthetic example gives approximately −0.628 for that cell.

Red and blue show positive and negative partial correlations. Blank grey cells have p > 0.01. Diagonal cells measure self-dependence. The console lists only cross-probe links that pass the threshold. The CSV includes all 3 bands × 2 lags × 3 sources × 3 targets.

## Interpretation and reproducibility

- A signed ParCorr statistic measures conditional linear association. Physical interpretation depends on the observed variables, stationarity and the selected lag range.
- Forward–backward filtering uses past and future samples. Check sensitivity to filtering, record length and lag range before interpreting a statistical lag as a propagation time.
- The synthetic example checks the software workflow. Reproducing a physical result requires the corresponding pressure records and probe coordinates.

This version uses [Tigramite's source, target, lag indexing](https://jakobrunge.github.io/tigramite/_modules/tigramite/pcmci.html) and [SciPy second-order sections](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.butter.html). The console, heatmaps and CSV use the same link statistics.

## Method reference

Runge, J., Nowack, P., Kretschmer, M., Flaxman, S. & Sejdinovic, D. (2019). [Detecting and quantifying causal associations in large nonlinear time series datasets](https://doi.org/10.1126/sciadv.aau4996). *Science Advances*, 5(11), eaau4996.

For reproducibility, record the repository commit, software versions, input sampling rate, probe coordinates, band limits and tested lags with your results.
