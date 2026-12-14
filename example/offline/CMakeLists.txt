# ------------------------------------------------------------
# 无头 example（跑完导出 WAV/PNG 供试听试看）
#
# 新增：add_qwqdsp_example(<name> <file> [EXTRA_LIBS ...]) -> qwqdsp-example-<name>
# ------------------------------------------------------------

# ----- Audio FX -----
add_qwqdsp_example(auto_notch audiofx/auto_notch.cpp)
add_qwqdsp_example(conv_feedback audiofx/conv_feedback.cpp)
add_qwqdsp_example(conv_feedback2 audiofx/conv_feedback2.cpp)
add_qwqdsp_example(freq_shifter audiofx/freq_shifter.cpp)
add_qwqdsp_example(oversample audiofx/oversample.cpp)
add_qwqdsp_example(pghi_stretch audiofx/pghi_stretch.cpp)
target_sources(qwqdsp-example-pghi_stretch PRIVATE "${QWQDSP_SRC_DIR}/support/miniaudio.c")
target_compile_definitions(qwqdsp-example-pghi_stretch PRIVATE
    MA_NO_DEVICE_IO MA_NO_ENGINE MA_NO_RESOURCE_MANAGER MA_NO_NODE_GRAPH MA_NO_THREADING)
add_qwqdsp_example(pitch_shift audiofx/pitch_shift.cpp)
add_qwqdsp_example(pitch_quantizers audiofx/pitch_quantizers.cpp)
add_qwqdsp_example(piwarp audiofx/piwarp.cpp)
add_qwqdsp_example(piwarp5_comb audiofx/piwarp5_comb.cpp)
add_qwqdsp_example(resample audiofx/resample.cpp)
add_qwqdsp_example(wiener_filter audiofx/wiener_filter.cpp)

# ----- Reverb -----
add_qwqdsp_example(stretch_reverb audiofx/reverb/stretch_reverb.cpp)
add_qwqdsp_example(spring_fdn audiofx/reverb/spring_fdn.cpp)
add_qwqdsp_example(spectral_reverb audiofx/reverb/spectral_reverb.cpp)
add_qwqdsp_example(reverb audiofx/reverb/reverb.cpp)
add_qwqdsp_example(conv_noise audiofx/reverb/conv_noise.cpp)
add_qwqdsp_example(velvet_noise audiofx/reverb/velvet_noise.cpp)

# ----- Filter -----
add_qwqdsp_example(any_hilbert filter/any_hilbert.cpp)
add_qwqdsp_example(lp2bp_noise filter/lp2bp/noise.cpp)

# ----- Pitch -----
add_qwqdsp_example(vad pitch/vad.cpp)
add_qwqdsp_example(pitch_osc pitch/pitch_osc.cpp)
add_qwqdsp_example(pmpm-vs-pyin pitch/pmpm_vs_pyin.cpp)
add_qwqdsp_example(pyin-vis pitch/pyin_vis.cpp EXTRA_LIBS qwqdsp_support_stb_image)

if(QWQDSP_USE_EIGEN)
    add_qwqdsp_example(swift_f0-vis pitch/swift_f0_vis.cpp EXTRA_LIBS qwqdsp_support_stb_image)
endif()

# ----- Spectral -----
add_qwqdsp_example(dft_filter_bank spectral/dft_filter_bank.cpp)
add_qwqdsp_example(fold spectral/fold.cpp)

# ----- Synth -----
add_qwqdsp_example(stupid_resynthsis synth/stupid_resynthsis.cpp)

# ----- Adaptive -----
# 需要 matplot++（外层 CMake 里 add_subdirectory + 置 QWQDSP_USE_MATPLOT）
if(QWQDSP_USE_MATPLOT)
    add_qwqdsp_example(burg_lp_spectrum adaptive/burg_lp_spectrum.cpp EXTRA_LIBS matplot)
    # RLS 是 Eigen 模板类（RLSFIlter），需要 QWQDSP_USE_EIGEN
    if(QWQDSP_USE_EIGEN)
        add_qwqdsp_example(rls_lp_spectrum adaptive/rls_lp_spectrum.cpp EXTRA_LIBS matplot)
    endif()
endif()
