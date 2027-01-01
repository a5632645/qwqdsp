# ------------------------------------------------------------
# GUI example 分发
# ------------------------------------------------------------
if(QWQDSP_USE_RAYLIB)
    # ----- General -----
    add_qwqdsp_gui_example(interpolations interpolations.cpp)
    add_qwqdsp_gui_example(iir_design iir_design.cpp NO_MINIAUDIO)
    add_qwqdsp_gui_example(filter_designers filter_designers.cpp NO_MINIAUDIO)

    add_subdirectory(audiofx)
    add_subdirectory(dynamic)
    add_subdirectory(visualization)
    add_subdirectory(synth)
    add_subdirectory(nl_filter)
endif()
