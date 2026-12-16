Experiments 16.12.2026, test 1 (setup: simulink/Pierre_controller_robustlti_paramvar, id newsim38l:
0 / 2.1 / 3.8 left / 7.6 kg). Controllers on the board (Data/controller):

  Krob    LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order18_40hz_-40db_nperfoptiIQC_notconv_etai1.00_etaf1.02_multi_freq
          robust, order 18, W1 -40 dB, eta 1.02 (design: worst |S(40 Hz)| -27.5 dB)
  Kparvar EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-54db_nperfoptiIQC_notconv_etai0.10_etaf0.48_multi_freq
          parameter-dependent (EST), order 16, W1 -54 dB, eta 0.48 (design: worst -48.5 dB)

Settings (ControlDesk): TMS_amp = 0.5 (40 Hz disturbance), Sweep_amp = 0.1 (closed-loop sweep through
u_exc_cmd), dmhat = 0.2040 (3.8 kg)

Files (all at 3.8 kg left):
  sinuson_switchbtcont.mat           40 Hz disturbance, loop open, switch Krob -> Kparvar: NO high-pass
                                     (hp_fc = 0): Kparvar holds a stored DC (-1.48) and pins the PMA
  3.8kg_sine_rob.mat / _parvar.mat   40 Hz disturbance, open -> closed -> open, high-pass 1 Hz (hp_fc = 1):
                                     Krob -39.0 dB, Kparvar <= -48.8 dB at 40 Hz
                                     (the first versions of these two files, without high-pass, are in
                                     git history: commit ef085de)
  3.8kg_sswp_rob.mat / _parvar.mat   closed-loop sine sweep, high-pass 1 Hz
