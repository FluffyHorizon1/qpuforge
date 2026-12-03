# GPU builds only: runs test_determinism --digest with the frame sampler on the CPU (QPUFORGE_FRAME_GPU=0) and on the
# GPU (QPUFORGE_FRAME_GPU=1) and fails unless the two outputs are identical. The digest covers run_memory_frame with
# heralds (fixed, derived, DQLR transfer), the streaming decoder, impact injection with a calibrated veto, and
# run_surgery_frame / run_surgery_decoders, so every frame-sampling path is compared.
#   cmake -DEXE=<path to test_determinism> -P compare_gpu_digests.cmake
set(_ref "")
foreach(g 0 1)
  execute_process(COMMAND ${CMAKE_COMMAND} -E env QPUFORGE_FRAME_GPU=${g} ${EXE} --digest
                  OUTPUT_VARIABLE _out RESULT_VARIABLE _rc OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "test_determinism --digest failed at QPUFORGE_FRAME_GPU=${g} (exit ${_rc})")
  endif()
  if(g EQUAL 0)
    set(_ref "${_out}")
    message(STATUS "QPUFORGE_FRAME_GPU=0: ${_out}")
  elseif(NOT _out STREQUAL _ref)
    message(FATAL_ERROR "QPUFORGE_FRAME_GPU=1 differs from QPUFORGE_FRAME_GPU=0:\n  CPU: ${_ref}\n  GPU: ${_out}")
  else()
    message(STATUS "QPUFORGE_FRAME_GPU=1: identical")
  endif()
endforeach()
