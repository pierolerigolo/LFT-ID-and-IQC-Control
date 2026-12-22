# Data-Driven Robust Control with Explicit Parameter Dependence from Frequency Data

Code and data of the paper by P. Grétillat, E. Klauser, V. Gupta and A. Karimi (EPFL Laboratoire d'Automatique and CSEM).

When a plant varies with a parameter, FRFs measured at several operating points don't show how the parameter enters the system. The method works in four steps:

1. **Identify** a low-order model in which the parameter θ appears explicitly, and combine it with a residual uncertainty into an LFR.
2. **Synthesise** a fixed-order controller from the FRFs with a dedicated IQC multiplier for that LFR (data-driven synthesis of Gupta et al., 2026).
3. **Compensate** with the explicit parameter: a parameter-dependent controller is built from an estimate θ̂, so its robustness only has to cover the estimation error.
4. **Validate** on the MIVIDA micro-vibration isolation platform, where the payload mass varies.

On MIVIDA, a 40 Hz disturbance is attenuated by 46–50 dB with the parameter-dependent controller, against 29–41 dB with a robust controller.

## Contents

| Path | What it is |
|---|---|
| `main.m` | **Whole pipeline** (steps a–d): raw sweeps → FRFs → LFRs → IQC syntheses → sensitivity and Nyquist plots of both controllers. Holds every setting of the paper and the parameter sweep. |
| `paper_figures.m` | **Every figure and table of the paper**, from saved results only. Default: the backup in `Data/paper`. |
| `+pipeline/` | One function per step (`a_frfID`, `b_lfrID`, `b_lfrTheta`, `c_synthesis`, `d_sweep`, `d_summary`, `d_thetahat`). Each has a help header with its options and the equations it implements. |
| `+datadriven/` | Frequency-domain controller synthesis (Schuchert et al., 2024; Gupta et al., 2026): controller parametrisation K = XY⁻¹, H∞ and IQC constraints (YALMIP/MOSEK). |
| `+utils/` | Helpers: grey-box fit of P̂ (`Phat_greyest`), Nyquist and encirclement checks, metrics, plotting. |
| `Phat.m` | Grey-box model structure (`idgrey`) of P̂(s, ρ, θ). |
| `Data/raw/identification/` | Open-loop identification sweeps, one per added mass. |
| `Data/raw/experiments/` | Closed-loop recordings of both controllers. |
| `Data/paper/` | **Backup of the results of the paper**: FRFs, both LFRs, both controllers, their synthesis diaries, and the figures and tables as in the paper. |
| `simulink/` | dSPACE model of the experiments (identification sweeps and both controllers) and `build_model.m`. |

`plots/` and `results/` are created by the scripts. Like the outputs in `Data/` (`Data/*.mat`, `Data/controller/`, `Data/diaries/`), they are not tracked: the repository holds only the raw data and the backup of the paper in `Data/paper`.

## Requirements

- MATLAB with these toolboxes: Control System, Robust Control, System Identification, Signal Processing.
- [YALMIP](https://yalmip.github.io) and [MOSEK](https://www.mosek.com), for step c (the syntheses) only. Nothing else is needed (no tbxmanager).

  | What | Where it goes | Set in `main.m` (default: the computer of the paper) |
  |---|---|---|
  | YALMIP | the unzipped `YALMIP-master` folder, anywhere | `yalmip_dir = fullfile(userpath, "YALMIP-master")`, i.e. in your `Documents/MATLAB` folder (paper: YALMIP R20230609) |
  | MOSEK | its installation folder, anywhere | `mosek_dir = "C:\Program Files\Mosek\10.1"` (paper: MOSEK 10.1) |
  | MOSEK licence | fixed place: `<user folder>/mosek/mosek.lic` (Windows `%USERPROFILE%\mosek\mosek.lic`, macOS/Linux `~/mosek/mosek.lic`) | nothing: MOSEK finds it there |

  `main.m` adds both folders to the path when `run_c = true`. Steps a, b and d, and `paper_figures.m`, need no solver.

  **Installing them**

  1. **YALMIP**: on [github.com/yalmip/YALMIP](https://github.com/yalmip/YALMIP), *Code → Download ZIP*, and unzip it. This gives the `YALMIP-master` folder. Put it in your `Documents/MATLAB` folder (MATLAB's `userpath`), or anywhere and set `yalmip_dir`. YALMIP is installed by adding this folder with its subfolders to the path, `addpath(genpath(yalmip_dir))`, which `main.m` does. To check: `yalmiptest`.
  2. **MOSEK**: download and install MOSEK from [mosek.com](https://www.mosek.com/downloads/). Set `mosek_dir` to the installation folder if it isn't `C:\Program Files\Mosek\10.1`. To check: `mosekdiag`.
  3. **MOSEK licence**: MOSEK needs a licence file, `mosek.lic`, sent by email:
     - **Academic licence** (free): for students and staff of a university, requested with your university email address on [mosek.com/products/academic-licenses](https://www.mosek.com/products/academic-licenses/). Valid one year, renewable.
     - **Trial licence** (free, 30 days, for anyone): [mosek.com/products/trial](https://www.mosek.com/products/trial/).

     Save the file as `<user folder>/mosek/mosek.lic` (create the `mosek` folder). To keep it elsewhere, set the environment variable `MOSEKLM_LICENSE_FILE` to its full path.
- The CMU Serif font for the figures (CTAN `cm-unicode`, install the `.otf` files and restart MATLAB). Without it MATLAB uses a sans-serif font, and `paper_figures` warns.

Run both scripts from the repository root; they `cd` there themselves.

## Quick start

**1. Reproduce the figures and tables of the paper** (seconds, no solver needed):

```matlab
paper_figures      % data_dir = 'Data/paper' (backup)
```

It writes:

- the figures to `plots/`;
- the tables to `results/results_tables.tex`;
- in the command window, any number that differs from the paper.

The versions in the paper are in `Data/paper/figures/`.

| Output | Paper | Section of `paper_figures.m` |
|---|---|---|
| `plots/frf_multimodel.pdf` | Fig. 5: measured FRFs of the four added masses | 1 |
| `plots/identification.pdf` | Fig. 6: identified model vs FRFs over Ω_b, residuals and W2 | 2 |
| `plots/sensitivity.pdf` | Fig. 8: sensitivities of both controllers on the measured FRFs | 3 |
| `plots/exp_vs_th.pdf` | Fig. 11: measured vs predicted sensitivity, 0 and 7.6 kg | 4 |
| `plots/nyquist.pdf` | Fig. 9: Nyquist plots of L_i = K C_i G_i near −1 | 5 |
| `plots/time_on_off.pdf` | Fig. 10: payload acceleration at 7.6 kg, controller switched on | 6 |
| `results/results_tables.tex` | Table 1 (synthesis) and Table 2 (measured attenuation) | 7 |

**2. Rerun the whole pipeline from the raw sweeps:**

```matlab
main               % steps a-d, configuration of the paper
paper_figures      % after setting data_dir = 'Data' in its Config section
```

- Outputs that already exist are reused (`redo = false`), so an interrupted run can be restarted.
- Each synthesis is saved as soon as it ends: `Data/controller/<name>.mat` plus `Data/diaries/<name>.txt`.
- **A full rerun does not give the controllers of the paper exactly.** The grey-box fit gives slightly different parameters on different MATLAB versions (~1e-8; the LFRs of the paper were identified on R2025b, the syntheses run on R2026b with MOSEK 10.1). The synthesis amplifies such differences: its stopping tests (stage 2: objective change < 1e-3) and η bisections are yes/no decisions, and a change in the 6th digit can flip one of them. Identifying on R2026b, for example, gives robust η 1.37 instead of 1.20 and param.-dependent η 0.33 instead of 0.41 (min\|1+L\| 0.27 instead of 0.40). On one machine the syntheses are deterministic. **To get the controllers of the paper, set `lfr_source = "paper"` in `main.m`**: the LFRs of `Data/paper` are copied to `Data/` and the syntheses run on them. On R2026b with MOSEK 10.1 this reproduces the controllers of the paper bit for bit (identical diaries). The controllers of the paper themselves are in `Data/paper/controller`.

## Notation: paper ↔ code

| Paper | Code | Notes |
|---|---|---|
| G_i(jω), i = 1…M | `Gi` (1×M `frd`), `Gi_cell` | measured FRFs, eq. (1) |
| m_a | `m_a` | added mass (kg) of each operating point |
| Ω | FRF grid of `Gi` | etfe grid, 0.25 Hz |
| Ω_b | `fb_min`, `fb_max` (`b_lfrID`) | 25–75 Hz |
| Ω_s | `w_s` (`b_lfrID`) = `G.Frequency` | synthesis grid |
| P̂(s, ρ, θ) = s²/(θs² + cs + k), ρ = (c, k) | `Phat.m`, `utils.Phat_greyest` | eq. (19), fitted with eq. (7) |
| θ_i | `theta_i` | identified values |
| θ̄, θ_r | `theta_bar`, `theta_r` | centre and half-range |
| P̂_d(jω, ρ, θ_i) | `Pd_i` | Tustin-discretised model at θ_i |
| P22 = P̂(θ̄) | `P22` (tf), `P22_frd` | nominal model |
| δθ (θ = θ̄ + θ_r δθ) | real block `dtheta` of `Delta` | declared as θ_r·δθ ∈ [−θ_r, θ_r] |
| δθ_i | `dtheta_i` | normalised value of each operating point |
| δθ̂ | `dtheta_hat` | estimate used on the board |
| a | `a` (= `theta_r`) | eq. (20) |
| ε = δθ − δθ̂ | real block `eps` of `Delta` | estimation error |
| R_i, R̄ | `Ri`, `Rbar` | residuals and their average, eq. (8) |
| \|(R_i − R̄)/R̄\| | `Ri_dev` | eq. (9) |
| W2, Δ2 | `W2`, `W2_frd`, block `Delta2` | multiplicative uncertainty |
| G, eq. (11) | `G` in `LFR_<…>.mat` | LFR for the robust controller; uncertain model `G_unc`, blocks `Delta` |
| G^θ, eq. (14) | `G` in `LFR_<…>_theta.mat` | LFR for the parameter-dependent controller |
| C_i = 1 + a P22 δθ̂_i | `GiCi` = G_i C_i | compensation (Fig. 7); C_i = 1 for the robust controller |
| K = XY⁻¹ | `K` (controller file), `datadriven.Controller.SS` | order `orderK` |
| W1, S0, G0 = P22 R̄ | `W1_frd`, `G0` (`c_synthesis`) | nominal performance, eq. (17) |
| γ | `gamma` | ‖W1 S0‖∞, eq. (18) |
| η0, η | `eta0`, `eta` | initial and certified bound |
| D, E | `D_itr`, `E_itr` (iteration history) | multiplier (15), `multiplier_type` "frequency": free at each frequency |

`P.mode = "robust"` gives the robust controller on G; `"pdep"` gives the parameter-dependent controller on G^θ.

**File names**

| Content | File |
|---|---|
| FRFs | `Data/FRF_<expname>.mat` |
| LFR G | `Data/LFR_<expname>_<f>hz_fmin<f_min>_hyb_d<f>.mat` |
| LFR G^θ | the LFR G name + `_theta.mat` |
| Controllers | `Data/controller/{Krob,Kpdep}_<LFR>_order<n>_<f>hz_<W1 peak>db_eta0_<η0>_eta_<η>.mat` |
| Synthesis diaries | `Data/diaries/<controller name>.txt` |

## The pipeline (`main.m`)

| Step | Function | Paper | What it does |
|---|---|---|---|
| a | `pipeline.a_frfID` | Sec. 2.1, 4.1 | Computes the FRF G_i of each operating point (etfe, lag window 1000) from `x_command/0.1` to `Payload_acc1`. The test point is saved apart (`Gi_test`). |
| b | `pipeline.b_lfrID` | Sec. 3.1–3.3, 4.2 | Grey-box fit of P̂ over Ω_b, then the residuals R_i and R̄, W2, the synthesis grid Ω_s and the LFR G. |
| b | `pipeline.b_lfrTheta` | eq. (12)–(14) | The LFR G^θ in the estimation error ε, and the compensated FRFs G_i C_i. |
| c | `pipeline.c_synthesis` | Sec. 3.4, 4.3 | IQC synthesis for every combination of the lists: stage 1 robust stability at η0, stage 2 min γ, stage 3 alternating η bisection and min γ. Each iterate is kept only if K is stable and the loop is stable on every measured FRF. |
| d | `pipeline.d_sweep` | Sec. 5.1 | Evaluates every synthesised controller on the measured FRFs and the test point: K stable, encirclements, min\|1+L\|, worst \|S(40 Hz)\|. Output: `plots/d_sweep_*_table.csv`. |
| d | `pipeline.d_summary` | Sec. 5.1 | For the chosen pair: numbers in `results/results_summary_40hz.txt`; S and T on every operating point and the test point (`plots/cl_test_40hz.pdf`); Nyquist plots (`plots/nyquist_test_*`). The paper's Fig. 8 is made by `paper_figures`. |
| d | `pipeline.d_thetahat` | Sec. 5.2, "Choice of δθ̂ at 5.9 kg" | Checks the δθ̂ used on the board at 5.9 kg (interpolated in the mass) against the value that best fits its FRF, and what the difference costs at 40 Hz. Output: `results/thetahat_40hz.txt` and `plots/thetahat_40hz.pdf` (\|S(40 Hz)\| as a function of δθ̂). |

Switch steps on or off with `run_a … run_d`.

### Sweeping the parameters

All sweep settings are in one block of `main.m`:

```matlab
paper_sweep = false;   % false: the two controllers of the paper; true: the whole sweep of the paper
robust.orderK_list = [16 18];   robust.peak_extra_list = [1000 1500 2000];   robust.eta0_list = 1;
pdep.orderK_list   = 16;        pdep.peak_extra_list   = [2000 3000 4000 5000];
pdep.eta0_list     = [0.05 0.1 0.15 0.2];
```

Every combination of the lists is synthesised; change them to sweep other values.

`peak_extra` sets the W1 peak: `|W1(40 Hz)| = 0.5 + 0.1·peak_extra`, so γ ≤ 1 requires `|S0(40 Hz)| ≤ −20 log10(·)`.

| peak_extra | 1000 | 1500 | 2000 | 3000 | 4000 | 5000 |
|---|---|---|---|---|---|---|
| W1 peak (dB) | −40 | −44 | −46 | −50 | −52 | −54 |

The controllers that `d_summary` plots are chosen in `pick.robust` / `pick.pdep`, either by their settings (order, peak in dB, η0) or with `[]` to take the best of the sweep table.

## Configuration of the paper

### Software and machines

| Step | Machine | Software |
|---|---|---|
| Identification (steps a–b, the LFRs in `Data/paper`) | Windows  | MATLAB R2025b |
| Syntheses (step c, the controllers in `Data/paper/controller`) and checks (step d) | Windows (lab computer) | MATLAB R2026b, MOSEK 10.1, YALMIP R20230609 |
| Figures of the paper (`Data/paper/figures`) | Mac | MATLAB R2024b, `pt_per_px = 1` layout |
| Experiments | dSPACE DS1202 | `simulink/` model, ControlDesk |

- The identification depends slightly on the MATLAB version (see "A full rerun does not give the controllers of the paper exactly" above).
- With `lfr_source = "paper"` (the default in `main.m`), R2026b and MOSEK 10.1 reproduce the controllers of the paper bit for bit.

### Data and identification (Sec. 4.1–4.2)

| Setting | Value | Where |
|---|---|---|
| Channel | common command of the two x-axis proof-mass actuators → payload acceleration (x) | dSPACE model |
| Sampling time | Ts = 1 ms | dSPACE model |
| Operating points | m_a = 0, 2.1, 3.8, 7.6 kg (M = 4) | `main.m`, `id_labels` |
| Test point (not identified) | 5.9 kg, mounted as in the closed-loop tests (`5.9kg_left_test2`) | `main.m`, `test_labels` |
| Excitation | 50 s linear sine sweep, 1 → 500 Hz | Simulink, `Sweep_amp` 0.5 |
| FRF | etfe, lag window 1000, 0.25 Hz grid, 40 Hz added | `a_frfID` |
| Ω_b | 25–75 Hz | `b_lfrID`: `fb_min`, `fb_max` |
| Sign of the FRFs | `phasesgn = -1`: the fitted model is +P̂. If the grey-box fit fails (fit near 0 %, compare plot 180° off), it is probably a phase issue: flip it | `main.m`: `phasesgn` |
| θ_i | 2.334, 3.477, 4.299, 5.857 | `Data/paper/LFR_*.mat` |
| θ̄, θ_r | 4.10, 1.76 (≈ 3.8 kg of added mass) | `Data/paper/LFR_*.mat` |
| c, k | 97.055, 251122 | `Data/paper/LFR_*.mat` |
| First-mode frequency | 52, 43, 38, 33 Hz | Fig. 6 |
| Data discarded | below 18 Hz (low coherence) | `main.m`: `f_min` |
| W2 | pointwise max of \|(R_i − R̄)/R̄\| on Ω_s | `b_lfrID` |

### Synthesis (Sec. 4.3)

| Setting | Robust | Parameter-dependent |
|---|---|---|
| LFR | G, eq. (11) | G^θ, eq. (14) with δθ̂ = 0 |
| Controller order | 16 | 16 |
| W1: 0.5 + narrow peak at 40 Hz (ζ_d = 0.001) | −44 dB (`peak_extra` 1500) | −50 dB (`peak_extra` 3000) |
| η0 | 1 | 0.05 |
| Certified η | 1.20 | 0.41 (≈ 1.3–1.7 kg of added mass) |
| Synthesis grid Ω_s | 320 points, 18–500 Hz: 30 log 18–20 Hz, 270 linear, refined to 0.025 Hz within 40 ± 0.25 Hz | same |
| Multiplier | eq. (15), D and E free at each frequency | same |
| Solver | MOSEK, seed 22 | same |

- W1 is built in `c_synthesis` (`floor_gain`, `zeta_d`, `zeta_n_ratio`).
- The IQC settings are in `c_synthesis` (`alpha_PI`, `beta_PI`, `multiplier_type`).
- Both controllers were selected from the sweep with a similar modulus margin min_ω\|1+L\| ≈ 0.4: gain and phase margins of at least 4.4 dB and 23°.
- Controller files (`Data/paper/controller/`):
  - robust: `Krob_LFR_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_order16_40hz_-44db_eta0_1.00_eta_1.20.mat`
  - parameter-dependent: `Kpdep_LFR_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_theta_order16_40hz_-50db_eta0_0.05_eta_0.41.mat`
- Each controller's synthesis diary, with the same name, is in `Data/paper/diaries/`.

**Implementation on the board** (`simulink/build_model.m`):

- a first-order 1 Hz high-pass in front of both controllers;
- `x_command = u/10`;
- the parameter-dependent controller runs as u = C u_K with C = 1 + a P22 δθ̂ (eq. (12), (20)). The value of δθ̂ is:
  - δθ_i at 0, 2.1, 3.8 and 7.6 kg;
  - linearly interpolated in the mass at 5.9 kg.

### Expected results

`paper_figures` prints these values and flags any difference.

**Table 1**: synthesis results, evaluated on the measured FRFs

| | Robust | Param.-dependent |
|---|---|---|
| Certified η | 1.20 | 0.41 |
| Worst \|S(40 Hz)\| (dB) | −29.2 | −48.1 |
| Spread at 40 Hz (dB) | 11.6 | 1.9 |
| min_ω\|1+L\| | 0.42 | 0.40 |

**Table 2**: measured attenuation \|S\| at 40 Hz (dB), predicted value in parentheses

| Added mass | Robust | Param.-dependent |
|---|---|---|
| 0 kg | −32.4 (−32.4) | −50.1 (−50.0) |
| 2.1 kg | −40.6 (−40.3) | −49.5 (−49.0) |
| 3.8 kg | −40.8 (−40.8) | −48.5 (−48.4) |
| 5.9 kg (not identified) | −31.2 (−31.2) | −46.4 (−46.4) |
| 7.6 kg | −29.2 (−29.2) | −48.2 (−48.1) |

- No Nyquist curve encircles −1, including at 5.9 kg, where min_ω\|1+L\| = 0.14 (robust) and 0.18 (param.-dependent), near 250 Hz.
- At 5.9 kg the interpolated δθ̂ underestimates the value fitted to the FRF by 0.21 θ_r (about 0.9 kg). This costs 2.2 dB (`d_thetahat`).

## Data

All recordings come from the dSPACE model in `simulink/` and are stored as ControlDesk `.mat` exports, read with `utils.loadexp`. The channels used are:

| Channel | Signal | Unit |
|---|---|---|
| `Y(1)` | `x_command`: actuator command (= u/10) | V |
| `Y(10)` | `Payload_acc1`: payload acceleration (ADC ×0.5 → 1/(10.5 V/g) → ×9.80655 → low-pass) | m/s² |
| `Y(13)` | `Command`: disturbance (shaker) command | V |

No controller on/off signal is logged. `paper_figures` (section 6) detects the switch-on from `x_command`.

**`Data/raw/identification/gfrf_<mass>_xssweep_id.mat`** (open loop, controller off)

- 50 s linear sine sweep, 1 → 500 Hz, `Sweep_amp` 0.5 (Command peak 0.15 V).
- `5.9kg_left_test2` is the 5.9 kg test point, mounted as in the closed-loop tests.

**`Data/raw/experiments/`** (16.12.2026; both controllers behind the 1 Hz high-pass)

- `<mass>kg_sine_{rob,paramvar}.mat`: 40 Hz sine disturbance, `TMS_amp` 0.5 (Command amplitude 0.05 V). Open loop first, then the controller is switched on. Used for Table 2 and Fig. 10.
- `{0,7.6}kg_sswp_paramvar_rob.mat`: sine sweep as disturbance, `Sweep_amp` 0.1. Three sweeps: open loop, parameter-dependent, robust (Fig. 11).
- `3.8kg_sswp_rob_paramvar.mat`: the same at 3.8 kg, in the order open loop, robust, parameter-dependent (mentioned in Sec. 5.2, not plotted).
- `2.1kg_sswp_newid_or{a,b}.mat`, `7.6kg_sswp_newid.mat`: open-loop sweeps after remounting the 2.1 and 7.6 kg payloads ("Effect of the mounting", Sec. 5.2). They change the FRFs by less than 0.8 dB below 150 Hz. The 7.6 kg one was taken at `Sweep_amp` 0.1.
- δθ̂ used on the board:

  | Mass | 0 kg | 2.1 kg | 3.8 kg | 5.9 kg (interpolated) | 7.6 kg |
  |---|---|---|---|---|---|
  | δθ̂ | −1 | −0.351 | 0.116 | 0.604 | 1 |
  | a δθ̂ (`dmhat` block) | −1.7616 | −0.6181 | 0.2040 | 1.0648 | 1.7616 |

**`Data/paper/`** (backup of the results of the paper)

- `FRF_newsim38l_etfe_nat.mat`: output of step a. It also holds two more test points that are not used in the paper.
- `LFR_newsim38l_etfe_nat_40hz_fmin18_hyb_d40.mat`: LFR G, output of `b_lfrID`.
- `LFR_…_theta.mat`: LFR G^θ, output of `b_lfrTheta`.
- `controller/`: the two controllers.
- `diaries/`: the synthesis log of each controller.
- `figures/`: the figures and `results_tables.tex` as in the paper.

## Simulink model

`simulink/Pierre_Controller_robustlti_paramvar.slx` is the dSPACE (DS1202) model. It runs the identification sweeps and both controllers; the active controller is selected in ControlDesk.

`simulink/build_model.m`:

- loads the controllers from `Data/paper`;
- adds the high-pass;
- sets P22 and the estimate δθ̂ (`m_a_test`; block value `dmhat = a·δθ̂`);
- prints \|S(40 Hz)\| as a check;
- builds the model with `rti_build2`.

The model's own workspace names (`Krob`, `Kparvar`, `Gnomnum`/`Gnomden`, `dmhat`) are kept so the `.slx` does not change. The script needs dSPACE RTI and the lab's PRBS toolbox (`genPRBS_freqDiv`, not part of this repository; the PRBS is not used in the paper).

## License

MIT License, see [LICENSE](LICENSE). The synthesis package `+datadriven/` is by Vaibhav Gupta (DDMAC, EPFL), also MIT.
