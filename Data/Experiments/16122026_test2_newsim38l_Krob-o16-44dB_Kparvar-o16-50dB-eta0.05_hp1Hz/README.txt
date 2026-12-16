Experiments 16.12.2026, test 2 (setup: simulink/Pierre_controller_robustlti_paramvar, build of commit
47aa47a, id newsim38l: 0 / 2.1 / 3.8 left / 7.6 kg, high-pass 1 Hz in front of both controllers).
Folder first pushed as "161226 test final normally". Controllers on the board (Data/controller):

  Krob    LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq
          robust, order 16, W1 -44 dB, eta 1.20 (design: worst |S(40 Hz)| -29.2 dB)
  Kparvar EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq
          parameter-dependent (EST), order 16, W1 -50 dB, eta0 0.05, eta 0.41 (design: worst -48.1 dB)

dmhat: 0.2040 (3.8 kg), 1.0648 (5.9 kg, interpolated). 5.9 kg: left, screws less tight (test point, not
in the identification).

dmhat at 0 kg: -1.7616, 2.1 kg: -0.6181, 7.6 kg: 1.7616.

Results, 40 Hz acceleration closed / open loop (sine) vs predicted on the measured FRF (d_summary):
                     Krob measured (pred.)     Kparvar measured (pred.)
  0 kg               -32.5 dB (-32.4)          -50.0 dB (-50.0)
  2.1 kg             -40.6 dB (-40.3)          -49.5 dB (-49.0)
  3.8 kg left        -40.8 dB (-40.8)          -48.5 dB (-48.4)
  5.9 kg left (test) -31.2 dB (-31.2)          -46.4 dB (-46.4)   remounted, less tight (commit 99e077d);
                                                                  first mounting: -28.6 / -44.2 dB (git 5a0cf56)
  7.6 kg             -29.2 dB (-29.2)          -48.2 dB (-48.1)
  no drift (x_command mean about -0.06, constant), no saturation in steady state
3.8kg_sswep_rob_paramvar.mat: sweep as disturbance (Command), open loop 4-54 s, Krob 64-114 s,
  Kparvar 124-174 s; |S| = closed/open: S_measured_3.8kg_sweep.png
<mass>_sswp_paramvar_rob.mat (0 kg, 7.6 kg): sweeps open loop, Kparvar, Krob (in this order)
7.6kg_sswp_newid.mat: open-loop identification sweep, Sweep_amp 0.1: same FRF as the id within 0.5 dB
  at 18-100 Hz (+0.2 dB / 1 deg at 40 Hz)
