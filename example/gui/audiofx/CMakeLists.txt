# ------------------------------------------------------------
# Audio FX (GUI)
# ------------------------------------------------------------
add_qwqdsp_gui_example(echo echo.cpp)
add_qwqdsp_gui_example(pitch_quantize_rt pitch_quantize_rt.cpp)
add_qwqdsp_gui_example(psola_rt psola_rt.cpp)
add_qwqdsp_gui_example(filters filters.cpp NO_MINIAUDIO)
add_qwqdsp_gui_example(nonlinear_filter nonlinear_filter.cpp NO_MINIAUDIO)
add_qwqdsp_gui_example(erb_multiband_maximizer erb_multiband_maximizer.cpp)
add_qwqdsp_gui_example(formant_shifter formant_shifter.cpp)
add_qwqdsp_gui_example(pitch_shift_rt pitch_shift_rt/pitch_shift_rt.cpp)
add_qwqdsp_gui_example(lpc_vocoder lpc_vocoder/lpc_vocoder.cpp)
add_qwqdsp_gui_example(unmask unmask.cpp)
add_qwqdsp_gui_example(ott_live ott_live.cpp)
