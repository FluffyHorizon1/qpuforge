# CLI guard (not one of the validation checks): the exit statuses that the usage text and README document. The other
# cli_* tests match output with PASS_REGULAR_EXPRESSION, which ignores the exit status.
#   0 done, 1 usage error, 2 error while running, 3 hwgate: gate not passed (surgery: a noiseless check failed)
# Option dependencies and value ranges are checked on a chip file that does not exist: a usage error exits 1 before any
# file is read, so a check that went missing (or ran after load_design) shows as exit 2, "cannot open".
# Usage: cmake -DEXE=<qpuforge> -DCHIP=<examples/alpha1.json> -DMISSING=<a path that does not exist>
#              -DOUT=<a characterisation file to write> -P check_cli_exit_status.cmake
foreach(v EXE CHIP MISSING OUT)
  if(NOT DEFINED ${v})
    message(FATAL_ERROR "check_cli_exit_status.cmake: -D${v}=... is required")
  endif()
endforeach()

function(expect_status status)
  execute_process(COMMAND "${EXE}" ${ARGN} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT "${rc}" STREQUAL "${status}")
    message(SEND_ERROR "qpuforge ${ARGN}: exit status ${rc}, expected ${status}\n${err}")
  else()
    message(STATUS "exit ${rc}: qpuforge ${ARGN}")
  endif()
endfunction()

expect_status(0 --version)
expect_status(0 analyze "${CHIP}")
expect_status(1)                                    # no arguments: the usage
expect_status(1 anaylze "${CHIP}")                  # unknown command
expect_status(1 analyze "${CHIP}" --shots 5)        # unknown option
expect_status(1 run "${CHIP}" ghz:3 --shots)        # missing value
expect_status(1 run "${CHIP}" ghz:3 --shots lots)   # malformed number (was 2, from std::stoi)
expect_status(1 run "${CHIP}")                      # missing <circuit>
expect_status(2 analyze "${MISSING}")               # error while running: the chip file cannot be read
expect_status(2 run "${CHIP}" "${CMAKE_CURRENT_LIST_DIR}/data/h_two_operands.qasm")   # a circuit file with a statement that cannot be read
# 3: a virtual chip with 8 us of dephasing the model does not know fails the gate by a wide margin (logical error per
# round above the limit, measured/model ratio about 4-5 against 2). Made here, so no committed design file is involved.
expect_status(0 synth-chip "${CHIP}" "${OUT}" --seed 1 --shots 200 --rounds 2,4,6 --z-only --hidden-dephasing-us 8)
expect_status(3 hwgate "${CHIP}" "${OUT}" --shots 200)

# circuits without a state fidelity
expect_status(2 run "${CHIP}" qft:30000)            # wider than the chip, refused before it is built
expect_status(0 run "${CHIP}" "${CMAKE_CURRENT_LIST_DIR}/data/reuse_qubit.qasm" --traj 20)      # measures before its end: outcomes only
expect_status(2 budget "${CHIP}" "${CMAKE_CURRENT_LIST_DIR}/data/reuse_qubit.qasm" --traj 20)   # ... and no fidelity to split up
expect_status(0 new "${OUT}.line2.json" --line 2 --arch tunable)
expect_status(0 run "${OUT}.line2.json" xeb:3 --traj 2)     # the 3 is the number of cycles, not of qubits
file(REMOVE "${OUT}.line2.json")

# qec: options that need another option
expect_status(1 qec "${MISSING}" --veto)
foreach(o --burst-rate --burst-tau-ms --burst-t1-us --burst-tphi-us)
  expect_status(1 qec "${MISSING}" ${o} 1)          # needs --bursts
endforeach()
foreach(o --veto-window --veto-radius --veto-false --impact-p --burst-radius)
  expect_status(1 qec "${MISSING}" --bursts ${o} 1)   # needs --veto
endforeach()
foreach(o --herald-fidelity --herald-false --herald-factor)
  expect_status(1 qec "${MISSING}" ${o} 0.5)        # needs --herald
endforeach()
expect_status(1 qec "${MISSING}" --herald-rule detector)
expect_status(1 qec "${MISSING}" --herald-weights derived)             # needs --herald
expect_status(1 qec "${MISSING}" --dqlr-herald)                        # needs --herald
expect_status(1 qec "${MISSING}" --herald --dqlr-herald)               # needs --leakage-removal lrr+dqlr
expect_status(1 qec "${MISSING}" --herald --dqlr-herald --leakage-removal dqlr)
expect_status(1 qec "${MISSING}" --herald --herald-weights model)      # unknown choice
expect_status(1 qec "${MISSING}" --herald --herald-weights derived --herald-factor 0.3)   # the factor belongs to the fixed rule
expect_status(1 qec "${MISSING}" --herald --herald-weights derived --herald-rule detector)
expect_status(2 qec "${MISSING}" --herald --herald-weights derived --leakage-removal lrr+dqlr --dqlr-herald)   # accepted: stops at the missing chip
expect_status(2 qec "${MISSING}" --leak-prior)                         # accepted, with or without heralds
expect_status(2 qec "${MISSING}" --herald --leak-prior)
expect_status(1 qec "${MISSING}" --leak-prior on)                      # a flag: it takes no value
# derived herald weights in the impact veto's runs too (was 2: that section had no herald model)
expect_status(0 qec "${CHIP}" --rounds 2 --shots 100 --herald --herald-weights derived --bursts --veto)
# qec: value ranges (probabilities and the herald factor in [0, 1], the veto window >= 1, radii and rates >= 0)
foreach(o --herald-fidelity --herald-false --herald-factor)
  expect_status(1 qec "${MISSING}" --herald ${o} 1.5)
  expect_status(1 qec "${MISSING}" --herald ${o} -0.1)
endforeach()
foreach(o --veto-false --impact-p)
  expect_status(1 qec "${MISSING}" --bursts --veto ${o} 1.5)
  expect_status(1 qec "${MISSING}" --bursts --veto ${o} -0.1)
endforeach()
expect_status(1 qec "${MISSING}" --bursts --veto --veto-window 0)
foreach(o --veto-radius --burst-radius)
  expect_status(1 qec "${MISSING}" --bursts --veto ${o} -1)
endforeach()
foreach(o --burst-rate --burst-tau-ms)
  expect_status(1 qec "${MISSING}" --bursts ${o} -1)
endforeach()
expect_status(1 qec "${MISSING}" --herald --herald-rule detecter)   # unknown choice (was exit 2)
# qec: the streaming decoder's window options need it, and it commits fewer rounds than it holds
expect_status(1 qec "${MISSING}" --window 4)
expect_status(1 qec "${MISSING}" --commit 2)
expect_status(1 qec "${MISSING}" --decoder uf-stream --window 3 --commit 3)
expect_status(1 qec "${MISSING}" --decoder uf-stream --window 1)
expect_status(1 qec "${MISSING}" --decoder uf-stream --commit 0)
# qec: the parallel-window decoder's options need it; each is at least one round; --window is the sliding window's only
expect_status(1 qec "${MISSING}" --buffer 2)
expect_status(1 qec "${MISSING}" --gap 2)
expect_status(1 qec "${MISSING}" --decoder uf-stream --buffer 2)
expect_status(1 qec "${MISSING}" --decoder uf-parallel --window 4)
expect_status(1 qec "${MISSING}" --decoder uf-parallel --commit 0)
expect_status(1 qec "${MISSING}" --decoder uf-parallel --buffer 0)
expect_status(1 qec "${MISSING}" --decoder uf-parallel --gap 0)
expect_status(1 qec "${MISSING}" --decoder uf-parallel --buffer 1000001)
expect_status(1 qec "${MISSING}" --decoder uf-parallel --gap 2147483647)
# surgery (no chip file): the noiseless check alone passes; bad values are usage errors
expect_status(0 surgery --op cnot --d 3 --shots 0 --samples 1)
expect_status(1 surgery --op yy)
expect_status(1 surgery --d 3,4)
expect_status(1 surgery --readout X)                 # zz reads each patch in its input basis
expect_status(1 surgery --post 0)
expect_status(1 surgery --shots 1e5)                # malformed number
expect_status(1 surgery --input 0 --shots 0)        # input of the wrong length (exit 2 until the fix of finding F18)
expect_status(1 surgery --input 0+ --shots 0)       # inputs in different bases
expect_status(1 surgery --op cnot --input ++ --readout Z --shots 0)   # no deterministic observable for that readout
expect_status(0 surgery --op zz --d 3 --gap 3 --decoder joint --shots 0 --samples 1)   # routing strip
expect_status(1 surgery --gap 2)                     # the strip length is odd
expect_status(1 surgery --gap 0)
expect_status(1 surgery --gap 17)
expect_status(1 surgery --decoder exact)             # exact is a decoder of qec only
expect_status(1 surgery --hints unfiltered --shots 0)                      # the hints belong to the two-pass decoders
expect_status(1 surgery --decoder correlated-uf --hints none --shots 0)    # filtered or unfiltered
expect_status(0 surgery --op zz --d 3 --decoder correlated-uf --hints filtered --shots 0 --samples 1)   # the default, named
expect_status(0 surgery --op zz --d 3 --decoder uf-stream --window 6 --commit 3 --offset 2 --shots 0 --samples 1)
expect_status(0 surgery --op zz --d 3 --decoder uf-parallel --commit 3 --buffer 3 --seam 3 --units 2 --shots 0 --samples 1)
expect_status(1 surgery --window 6 --shots 0)                              # the window options belong to the window decoders
expect_status(1 surgery --decoder all --commit 3 --shots 0)
expect_status(1 surgery --decoder uf-stream --window 1 --shots 0)
expect_status(1 surgery --decoder uf-stream --commit 0 --shots 0)
expect_status(1 surgery --decoder uf-stream --window 3 --commit 3 --shots 0)
expect_status(1 surgery --decoder uf-stream --commit 2 --offset 2 --shots 0)
expect_status(1 surgery --decoder uf-stream --units 1 --shots 0)           # sliding windows are one chain
expect_status(1 surgery --decoder uf-stream --buffer 3 --shots 0)
expect_status(1 surgery --decoder uf-parallel --window 6 --shots 0)
expect_status(1 surgery --decoder uf-parallel --seam 0 --shots 0)
expect_status(1 surgery --decoder uf-parallel --units 0 --shots 0)
expect_status(1 surgery --decoder uf-parallel --buffer 1000001 --shots 0)
# analyze: the materials options
expect_status(1 analyze "${MISSING}" --loss-tangent)
expect_status(1 analyze "${MISSING}" --materials "")
# materials apply: a missing --out or another action is a usage error before any file is read; overwriting the chip or
# a chip file that does not exist is an error while running
expect_status(1 materials apply "${MISSING}" "${MISSING}")
expect_status(1 materials apply "${MISSING}" "${MISSING}" --out "")
expect_status(1 materials merge "${MISSING}" "${MISSING}" --out "${OUT}.chip.json")
expect_status(2 materials apply "${MISSING}" "${MISSING}" --out "${OUT}.chip.json")
expect_status(2 materials apply "${CHIP}" "${CHIP}" --out "${CHIP}")
