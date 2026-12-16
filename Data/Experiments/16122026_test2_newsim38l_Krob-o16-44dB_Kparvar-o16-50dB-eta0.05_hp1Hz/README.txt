Experiments 16.12.2026, test 2 (setup: simulink/Pierre_controller_robustlti_paramvar, build of commit
47aa47a, id newsim38l: 0 / 2.1 / 3.8 left / 7.6 kg, high-pass 1 Hz in front of both controllers).
Folder first pushed as "161226 test final normally". Controllers on the board (Data/controller):

  Krob    LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq
          robust, order 16, W1 -44 dB, eta 1.20 (design: worst |S(40 Hz)| -29.2 dB)
  Kparvar EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq
          parameter-dependent (EST), order 16, W1 -50 dB, eta0 0.05, eta 0.41 (design: worst -48.1 dB)

Excitation settings (build_model / ControlDesk):
  TMS_amp   0.5 for the 40 Hz sine performance tests (about 1.5 A in the shaker amplifier);
            Command (V) channel: 40 Hz amplitude 0.05
  Sweep_amp 0.1 for the closed-loop test sweeps (Command peak 0.03),
            0.5 for the open-loop identification sweeps (Command peak 0.15, same as Data/MIVIDA 151226)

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
  (taken by mistake at Sweep_amp 0.1, Command peak 0.03; the id keeps gfrf_7.6kg_xssweep_id.mat)
5.9+kg_sswp_newid.mat: open-loop identification sweep (Sweep_amp 0.5) of the 5.9 kg left mounting of the
  redone sine tests; copied to Data/MIVIDA 151226/gfrf_5.9kg_left_test2_xssweep_id.mat (test point in main).
  Below 60 Hz equal to the less-tight mounting; theoretical min|1+L| 0.14 (Krob) / 0.18 (Kparvar) near 250 Hz

2.1 kg orientation check (mass turned, two orientations ora / orb, same 2.1 kg operating point):
  2.1kg_sswp_newid_ora.mat, 2.1kg_sswp_newid_orb.mat: open-loop identification sweeps (Sweep_amp 0.5)
    vs the id (Data/MIVIDA 151226/gfrf_2.1kg_xssweep_id.mat): within 0.8 dB / 11 deg at 18-150 Hz
    (40 Hz: ora +0.7 dB / -3.7 deg, orb +0.5 dB / -5.4 deg); above 150 Hz 4-7 dB / 35-45 deg different,
    ora and orb close to each other (0.7 dB at 250-400 Hz) -> remount effect, not the orientation
  2.1kg_sine_rob_ora/orb.mat, 2.1kg_sine_paramvar_ora/orb.mat: 40 Hz sine tests
                     Krob          Kparvar
    first mounting   -40.6 dB      -49.5 dB
    ora              -41.0 dB      -49.8 dB
    orb              -41.0 dB      -49.6 dB
    steady, no oscillation (content above 50 Hz at the open-loop level), PMA below 0.14 V in steady state
