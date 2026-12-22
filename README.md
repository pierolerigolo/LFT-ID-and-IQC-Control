# Data-driven LFT identification and IQC robust control — MIVIDA vibration platform

Code and data of the paper. The pipeline:

1. measures one FRF for each added mass on the platform,
2. identifies an LFT model `G = G_dm(θ) · G_LTI · (1 + W2 Δ)`,
3. synthesises two fixed-order controllers by frequency-domain IQC synthesis that reject a 40 Hz disturbance:
   - a **robust** controller, valid for any mass in the identified range;
   - a **parameter-dependent** controller, which uses a mass estimate θ̂ through the compensation `u = (1 + dm̂ · G_nom) u_K`.
4. tests both controllers on the platform.

The second-order part is `P̂(s) = s² / (θ s² + c s + k)`.

## Contents

| Path | What it is |
|---|---|
| `main.m` | **Whole pipeline** (steps a–d): raw sweeps → FRFs → LFT → syntheses → sensitivity and Nyquist plots of both controllers. Holds every setting of the paper and the parameter sweep. |
| `paper_figures.m` | **All figures and tables of the paper**, from saved results only. Default: the backup in `Data/paper`. |
| `+pipeline/` | One function per step (`a_frfID`, `b_lftID`, `b_lftEst`, `c_synthesis`, `d_sweep`, `d_summary`, `d_dmhat`). Each has a help header listing its options. |
| `+datadriven/` | Frequency-domain controller synthesis: controller parametrisations, H∞ and IQC objectives (YALMIP/MOSEK). |
| `+utils/` | Helpers: grey-box fit of `G_dm`, Nyquist / encirclement checks, metrics, plotting. |
| `Gdm.m` | Grey-box model structure (`idgrey`) of the mass-dependent part. |
| `Data/raw/identification/` | Open-loop identification sweeps, one per added mass. |
| `Data/raw/experiments/` | Closed-loop recordings of both controllers. |
| `Data/paper/` | **Backup of the paper results**: FRFs, identified LFTs, both controllers, their synthesis diaries, and the figures/tables as in the paper. |
| `simulink/` | dSPACE model of the experiments (identification sweeps and both controllers), with `build_model.m`. |

`plots/` and `results/` are created by the scripts.

## Requirements

- MATLAB with these toolboxes: Control System, Robust Control, System Identification, Signal Processing.
- [YALMIP](https://yalmip.github.io) and [MOSEK](https://www.mosek.com) for step c.
- Set the solver paths at the top of `main.m`.
- `paper_figures.m` needs no solver.
- Figures use the CMU Serif font, if it is installed.

Run both scripts from the repository root; they `cd` there themselves.

## Quick start

**Reproduce the figures and tables of the paper** (seconds, no solver needed):

```matlab
paper_figures      % data_dir = 'Data/paper' (backup)
```

It writes:

- the figures to `plots/`;
- the tables to `results/results_tables.tex`;
- in the command window, any number that differs from the paper.

The paper's own versions are in `Data/paper/figures/`.

**Rerun the whole pipeline from the raw sweeps:**

```matlab
main               % steps a-d, configuration of the paper
paper_figures      % after setting data_dir = 'Data' in its Config section
```

- Outputs that already exist are reused (`redo = false`), so an interrupted run can be restarted.
- Each synthesis is saved as soon as it ends: `Data/controller/<name>.mat` plus `Data/diaries/<name>.txt`.
- Rerun numbers can differ slightly from the backup (solver version, platform).

## The pipeline (`main.m`)

| Step | Function | Input → output | What it does |
|---|---|---|---|
| a | `pipeline.a_frfID` | `Data/raw/identification/gfrf_<label>_xssweep_id.mat` → `Data/GFRF_iddata_<expname>.mat` | Computes the FRF of each operating point (etfe, lag window 1000, 0.25 Hz grid) from `x_command/0.1` to `Payload_acc1`. The test point is saved apart (`GFRF_test`). |
| b | `pipeline.b_lftID` | → `Data/LFT_GFRF_GdmGLTIW2opt_<expname>_40hz_fmin18_hyb_d40.mat` | Grey-box fit of `G_dm(θ)` over Ω_b, then the residual `G_LTI`, its mean, `W2`, the synthesis grid and the LFT. |
| b | `pipeline.b_lftEst` | → `..._estfix0.mat` | The same LFT seen through the compensation `(1 + dm̂ G_nom)`. The uncertain parameter is the estimation error. |
| c | `pipeline.c_synthesis` | → `Data/controller/`, `Data/diaries/` | IQC synthesis for every combination of the lists (robust: `mode "robust"`; parameter-dependent: `mode "est"`, prefix `EST_`). |
| d | `pipeline.d_sweep` | → `plots/d_sweep_*_table.csv` | Evaluates every synthesised controller on the measured FRFs and the test point: K stable, encirclements, min\|1+L\|, worst \|S(40 Hz)\|. |
| d | `pipeline.d_summary` | → `plots/sensitivity_40hz.pdf`, `plots/nyquist_test_*`, `plots/cl_test_40hz.pdf`, `results/results_summary_40hz.txt` | For the chosen pair: \|S\| on every identified operating point and on the test point, and Nyquist plots. |
| d | `pipeline.d_dmhat` | → `results/dmhat_40hz.txt`, `plots/dmhat_40hz.pdf` | Checks the mass estimate dm̂ at the test point: interpolated value vs the best value for its FRF. |

Switch steps on or off with `run_a … run_d`.

### Sweeping the parameters

All sweep settings are in one block of `main.m`:

```matlab
paper_sweep = false;   % false: the two controllers of the paper; true: the whole sweep of the paper
robust.orderK_list = [16 18];   robust.peak_extra_list = [1000 1500 2000];   robust.eta0_list = 1;
est.orderK_list    = 16;        est.peak_extra_list    = [2000 3000 4000 5000];
est.eta0_list      = [0.05 0.1 0.15 0.2];
```

Every combination of the lists is synthesised. Change the lists to sweep other values.

`peak_extra` sets the W1 peak: `|W1(40 Hz)| = 0.5 + 0.1·peak_extra`, i.e. a target `|S(40 Hz)| ≤ −20 log10(·)`.

| peak_extra | 1000 | 1500 | 2000 | 3000 | 4000 | 5000 |
|---|---|---|---|---|---|---|
| W1 peak (dB) | −40 | −44 | −46 | −50 | −52 | −54 |

The controllers that `d_summary` plots are chosen in `pick.robust` / `pick.est`, either by their settings (order, peak in dB, η0) or with `[]` to take the best of the sweep table.

## Configuration of the paper

### Data

| Setting | Value | Where |
|---|---|---|
| Identification name | `expname = 'newsim38l_etfe_nat'` | `main.m` |
| Identified operating points | 0, 2.1, 3.8 (mass on the left), 7.6 kg | `main.m`, `id_labels` |
| Test point (not identified) | 5.9 kg on the left, mounted as in the closed-loop tests (`5.9kg_left_test2`) | `main.m`, `test_labels` |
| Sampling | Ts = 1 ms | dSPACE model |
| FRF | etfe, lag window 1000, native 0.25 Hz grid, 40 Hz added | `a_frfID` |

### Identification

| Setting | Value | Where |
|---|---|---|
| Plant | `G = G_dm(θ) G_LTI (1 + W2 Δ)`, `P̂ = s²/(θs² + cs + k)` | `b_lftID` |
| Fit band of G_dm, Ω_b | 25–75 Hz | `b_lftID`: `fmin_dm`, `fmax_dm` |
| Identified θ_i | 2.334, 3.477, 4.299, 5.857 | `Data/paper/LFT_*.mat` |
| θ̄, θ_r | 4.095, 1.762 (range θ̄ ± θ_r) | `Data/paper/LFT_*.mat` |
| c, k | 97.055, 251122 | `Data/paper/LFT_*.mat` |
| First-mode frequency | 52.2, 42.8, 38.5, 33.0 Hz | `Data/paper/LFT_*.mat` |
| Synthesis grid | 18–500 Hz, 320 points: 30 log points 18–20 Hz, 270 linear points, 20 extra points at 40 ± 0.25 Hz (0.025 Hz spacing) | `main.m`: `f_min`; `b_lftID`: grid block |
| W2 | fitted over the residual variation on the grid, from 18 Hz | `b_lftID` |

### Synthesis

| Setting | Robust | Parameter-dependent |
|---|---|---|
| Controller order | 16 | 16 |
| W1 = 0.5 + peak at 40 Hz (ζ_d = 0.001) | −44 dB (`peak_extra` 1500) | −50 dB (`peak_extra` 3000) |
| η0 (initial size of the parameter set) | 1 (whole identified range) | 0.05 (estimation error \|θ − θ̂\|/θ_r) |
| Certified η | 1.20 | 0.41 |
| Multiplier | frequency-dependent D, E | frequency-dependent D, E |
| Solver | MOSEK, seed 22 | MOSEK, seed 22 |
| File (`Data/paper/controller/`) | `LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq.mat` | `EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq.mat` |

- W1 is built in `c_synthesis` (`floor_gain`, `zeta_d`, `zeta_n_ratio`).
- The IQC settings are in `c_synthesis` (`alpha_PI`, `beta_PI`, `multiplier_type`).
- A diary of each synthesis, with the same name, is in `Data/paper/diaries/`.
- The parameter-dependent controller was chosen in the sweep for a modulus margin similar to the robust one (min\|1+L\| ≈ 0.4).

**Implementation on the board** (`simulink/build_model.m`):

- a first-order 1 Hz high-pass in front of both controllers;
- `x_command = u/10`;
- the parameter-dependent controller runs with `u = (1 + dm̂ G_nom) u_K`. The value of dm̂ is:
  - the identified value at 0, 2.1, 3.8 and 7.6 kg;
  - linearly interpolated in the mass at 5.9 kg.

### Expected results

`paper_figures` prints these values and flags any difference.

| | Robust | Param.-dependent |
|---|---|---|
| Certified η | 1.20 | 0.41 |
| Worst \|S(40 Hz)\| (dB) | −29.2 | −48.1 |
| Spread at 40 Hz (dB) | 11.6 | 1.9 |
| min\|1+L\| | 0.42 | 0.40 |

Measured (predicted) \|S(40 Hz)\| in dB, from the sine tests:

| Added mass | Robust | Param.-dependent |
|---|---|---|
| 0 kg | −32.4 (−32.4) | −50.1 (−50.0) |
| 2.1 kg | −40.6 (−40.3) | −49.5 (−49.0) |
| 3.8 kg | −40.8 (−40.8) | −48.5 (−48.4) |
| 5.9 kg (test point) | −31.2 (−31.2) | −46.4 (−46.4) |
| 7.6 kg | −29.2 (−29.2) | −48.2 (−48.1) |

Both loops have no encirclement of −1 (N = 0) on every measured FRF. That includes 5.9 kg, where the closest approach is min\|1+L\| = 0.14 (robust) and 0.18 (param.-dependent), near 250 Hz.

## Data

All recordings come from the dSPACE model in `simulink/` and are stored as ControlDesk `.mat` exports, read with `utils.loadexp`. The channels used are:

| Channel | Signal | Unit |
|---|---|---|
| `Y(1)` | `x_command`: actuator command (= u/10) | V |
| `Y(10)` | `Payload_acc1`: payload acceleration (ADC ×0.5 → 1/(10.5 V/g) → ×9.80655 → low-pass) | m/s² |
| `Y(13)` | `Command`: disturbance (shaker) command | V |

No controller on/off signal is logged. `paper_figures` (section 6) detects the switch-on from `x_command`.

**`Data/raw/identification/gfrf_<mass>_xssweep_id.mat`** (open loop, controller off)

- Linear sine sweep from 1 to 500 Hz in 50 s, `Sweep_amp` 0.5 (Command peak 0.15 V).
- `5.9kg_left_test2` is the 5.9 kg test point, mounted as in the closed-loop tests.

**`Data/raw/experiments/`** (test of 16.12.2026; both controllers behind the 1 Hz high-pass)

- `<mass>kg_sine_{rob,paramvar}.mat`: 40 Hz sine disturbance, `TMS_amp` 0.5 (Command amplitude 0.05 V). Open loop first, then the controller is switched on.
  - \|S(40 Hz)\| = median closed-loop / median open-loop amplitude over 1 s windows.
- `{0,7.6}kg_sswp_paramvar_rob.mat`: sine sweep as disturbance, `Sweep_amp` 0.1. Three sweeps in order: open loop, parameter-dependent, robust.
  - \|S\| = H_cl/H_ol.
- dm̂ used on the board:

  | Mass | 0 kg | 2.1 kg | 3.8 kg | 5.9 kg (interpolated) | 7.6 kg |
  |---|---|---|---|---|---|
  | dm̂ | −1.7616 | −0.6181 | 0.2040 | 1.0648 | 1.7616 |

**`Data/paper/`** (backup of the results of the paper)

- `GFRF_iddata_newsim38l_etfe_nat.mat`: output of step a. It also holds two more test points that are not used in the paper.
- `LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40.mat`: output of `b_lftID`.
- `LFT_..._estfix0.mat`: output of `b_lftEst`.
- `controller/`: the two controllers (`K_final`, `W1_frd`, `eta`, …).
- `diaries/`: the synthesis log of each controller.
- `figures/`: the figures and `results_tables.tex` as in the paper.

## Simulink model

`simulink/Pierre_Controller_robustlti_paramvar.slx` is the dSPACE (DS1202) model. It runs the identification sweeps and both controllers; the active controller is selected in ControlDesk.

`simulink/build_model.m`:

- loads the controllers from `Data/paper`;
- adds the high-pass;
- sets the nominal model and the mass estimate (`mass_kg`);
- prints |S(40 Hz)| as a check;
- builds the model with `rti_build2`.

It needs dSPACE RTI and the lab's PRBS toolbox (`genPRBS_freqDiv`, not part of this repository; the PRBS is not used in the paper).
