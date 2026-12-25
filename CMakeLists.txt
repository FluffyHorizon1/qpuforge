cmake_minimum_required(VERSION 3.16)
project(qpuforge VERSION 0.4.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(OpenMP)
add_library(qpuforge INTERFACE)
target_include_directories(qpuforge INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
if(OpenMP_CXX_FOUND)
  target_link_libraries(qpuforge INTERFACE OpenMP::OpenMP_CXX)
endif()
# -ffp-contract=off: no fused multiply-add contraction, so results do not depend on -march / -mfma (or on an
# FMA-by-default target such as aarch64). With contraction, -march=native moves the Alpha-1 Gen-0 noise model
# enough to change eps from 0.01200 to 0.01223 at 8 threads (see results/PROVENANCE.md).
# Every target, including the fp_contract guard, must use this list (see tests/check_fp_contract_flags.cmake).
set(QPUFORGE_COMPILE_OPTIONS -Wall -Wextra -O3 -ffp-contract=off)
foreach(t qpuforge_cli:src/qpuforge.cpp test_qpuforge:tests/test_qpuforge.cpp layout_gates:tests/layout_gates.cpp design_study:examples/design_study.cpp alpha1_review:examples/alpha1_review.cpp alpha1_v11_review:examples/alpha1_v11_review.cpp beta1_review:examples/beta1_review.cpp gamma1_review:examples/gamma1_review.cpp decoder_study:examples/decoder_study.cpp decoder_sweeps:examples/decoder_sweeps.cpp decoder_study2:examples/decoder_study2.cpp surgery_study:examples/surgery_study.cpp surgery_stream_study:examples/surgery_stream_study.cpp flux_distortion_study:examples/flux_distortion_study.cpp cz_spectator_study:examples/cz_spectator_study.cpp parallel_window_study:examples/parallel_window_study.cpp leak_prior_study:examples/leak_prior_study.cpp correlated_uf_study:examples/correlated_uf_study.cpp test_fp_contract:tests/test_fp_contract.cpp)
  string(REPLACE ":" ";" parts ${t})
  list(GET parts 0 name)
  list(GET parts 1 src)
  add_executable(${name} ${src})
  target_link_libraries(${name} PRIVATE qpuforge)
  # Shared with test_fp_contract so a lost -ffp-contract=off fails the guard as well as the real binaries.
  target_compile_options(${name} PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
  if(NOT OpenMP_CXX_FOUND)
    # serial build: the '#pragma omp' lines are intentionally ignored
    target_compile_options(${name} PRIVATE -Wno-unknown-pragmas)
  endif()
endforeach()
set_target_properties(qpuforge_cli PROPERTIES OUTPUT_NAME qpuforge)
# layout_presets reads the committed cell files (designs/*/layout_cells.json)
target_compile_definitions(test_qpuforge PRIVATE QPUFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
# `qpuforge --version` prints this (the version comes from project(... VERSION ...) above)
target_compile_definitions(qpuforge_cli PRIVATE QPUFORGE_VERSION="${PROJECT_VERSION}")
# Provenance of the review and study programs (examples/git_stamp.hpp): the commit they are built from and whether
# tracked files are modified, taken on every build, so that the stamp describes the tree the binary was built from.
# (It used to be two compile definitions computed when CMake configured the build directory: a directory configured at
# one commit and rebuilt after later commits kept writing the old commit into its outputs.)
# qpuforge_git_stamp_update is always out of date and runs cmake/git_stamp.cmake, which rewrites git_stamp.cpp only
# when the stamp changes. That file is the whole of the static library the programs below link, so a new commit costs
# one small compile and one relink per program, and a build with nothing new recompiles and relinks nothing.
# One way of building does not take the stamp: the Makefile rules <target>/fast skip the dependencies of the target,
# so a program built that way is linked with the stamp of the last ordinary build.
find_package(Git QUIET)   # a hint for the script, which looks for git on PATH when this one is missing at build time
set(QPUFORGE_GIT_STAMP_CPP ${CMAKE_CURRENT_BINARY_DIR}/git_stamp.cpp)
add_custom_target(qpuforge_git_stamp_update
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR} -DOUTPUT=${QPUFORGE_GIT_STAMP_CPP}
          -DGIT_EXECUTABLE=${GIT_EXECUTABLE} -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/git_stamp.cmake
  BYPRODUCTS ${QPUFORGE_GIT_STAMP_CPP}
  COMMENT "Stamping the source commit"
  VERBATIM)
add_library(qpuforge_git_stamp STATIC ${QPUFORGE_GIT_STAMP_CPP})
add_dependencies(qpuforge_git_stamp qpuforge_git_stamp_update)
target_include_directories(qpuforge_git_stamp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/examples)   # git_stamp.hpp
target_compile_definitions(qpuforge_git_stamp PUBLIC QPUFORGE_GIT_STAMP)   # git_stamp.hpp: the stamp is linked in
target_compile_options(qpuforge_git_stamp PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
# Every program that includes git_stamp.hpp (through review_io.hpp) belongs in this list. One that is left out says
# "unknown" in its outputs; the CTest guard git_stamp_wiring fails for it.
foreach(name alpha1_v11_review beta1_review gamma1_review decoder_study decoder_sweeps decoder_study2 surgery_study surgery_stream_study flux_distortion_study cz_spectator_study
             parallel_window_study leak_prior_study correlated_uf_study)
  target_link_libraries(${name} PRIVATE qpuforge_git_stamp)
endforeach()
# the materials group reads its forge.materials.v0 sidecar fixtures from the source tree
target_compile_definitions(test_qpuforge PRIVATE QPUFORGE_TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")

# One CTest entry per validation test, labelled by layer:  ctest -L unit | physics | pulse | qec | layout | smoke
#   ctest -LE smoke    everything except the end-to-end review smoke runs and the full mask gates of BF-49 and GF-97
enable_testing()
# Build-flag guard (not one of the validation checks): fails if this build contracts a*b+c into an FMA.
# Built with QPUFORGE_COMPILE_OPTIONS via the target helper above, so dropping the flag fails this test.
add_test(NAME fp_contract COMMAND test_fp_contract)
set_tests_properties(fp_contract PROPERTIES LABELS unit)
# Issue #86: fixture tests for the expected-fail summary and the reproducibility policy.
# No build of qpuforge; the scripts and tests/data/ci_tools are enough.
add_test(NAME ci_tools_expected_fail COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ci_tools.py expected_fail)
add_test(NAME ci_tools_masking COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ci_tools.py masking)
add_test(NAME ci_tools_policy COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ci_tools.py policy)
set_tests_properties(ci_tools_expected_fail ci_tools_masking ci_tools_policy PROPERTIES LABELS unit
                     WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
# CLI guards (not validation checks): `--version` / `-V` print the project version, and the usage text lists them.
add_test(NAME cli_version COMMAND qpuforge_cli --version)
add_test(NAME cli_version_short COMMAND qpuforge_cli -V)
set_tests_properties(cli_version cli_version_short PROPERTIES LABELS unit PASS_REGULAR_EXPRESSION "^qpuforge ${PROJECT_VERSION}")
add_test(NAME cli_usage COMMAND qpuforge_cli)   # no arguments: prints usage and exits 1 (ignored with a pass regex)
set_tests_properties(cli_usage PROPERTIES LABELS unit PASS_REGULAR_EXPRESSION "qpuforge --version \\| -V")
# CLI argument guards. Each command takes only the options it reads; anything else is a usage error that names the
# problem and exits 1 before any file is read. A pass regex ignores the exit status, so cli_exit_status checks the
# documented statuses. All fast: a 2-qubit line chip written into the build tree, examples/alpha1.json (no CZ
# calibration) or, for cz and gds (minutes of work), a chip file that does not exist, whose "error: cannot open" shows
# that the command line itself was accepted.
set(CLI_CHIP ${CMAKE_CURRENT_SOURCE_DIR}/examples/alpha1.json)
set(CLI_OUT ${CMAKE_CURRENT_BINARY_DIR}/cli)                # prefix of the files the CLI tests write
set(CLI_NO_CHIP ${CMAKE_CURRENT_BINARY_DIR}/cli_no_chip.json)   # never written
function(qpuforge_cli_test name regex)
  add_test(NAME cli_${name} COMMAND qpuforge_cli ${ARGN})
  set_tests_properties(cli_${name} PROPERTIES LABELS unit PASS_REGULAR_EXPRESSION "${regex}")
endfunction()
# rejected
qpuforge_cli_test(unknown_option_hwgate "qpuforge hwgate: unknown option '--hidden-dephasing-us' \\(an option of synth-chip\\)"
  hwgate ${CLI_CHIP} ${CMAKE_CURRENT_SOURCE_DIR}/designs/alpha1-v11/example_characterisation_synthetic.json --hidden-dephasing-us 8)
qpuforge_cli_test(unknown_option_run "qpuforge run: unknown option '--shot' \\(did you mean '--shots'\\?\\)" run ${CLI_CHIP} ghz:3 --shot 1000)
qpuforge_cli_test(unknown_option_qec "qpuforge qec: unknown option '--round' \\(did you mean '--rounds'\\?\\)" qec ${CLI_CHIP} --round 4)
qpuforge_cli_test(unknown_option_budget "qpuforge budget: unknown option '--shots'" budget ${CLI_CHIP} ghz:3 --shots 100)
qpuforge_cli_test(unknown_option_gds "qpuforge gds: unknown option '--synthesise' \\(did you mean '--synthesize'\\?\\)"
  gds ${CLI_CHIP} ${CLI_OUT}.gds --synthesise)
qpuforge_cli_test(unknown_short_option "qpuforge new: unknown option '-grid' \\(did you mean '--grid'\\?\\)" new ${CLI_OUT}.json -grid 3x3)
qpuforge_cli_test(unknown_command "qpuforge: unknown command 'anaylze' \\(did you mean 'analyze'\\?\\)" anaylze ${CLI_CHIP})
qpuforge_cli_test(missing_value "qpuforge run: option '--shots' requires a value" run ${CLI_CHIP} ghz:3 --shots)
qpuforge_cli_test(missing_value_before_option "qpuforge cz: option '--cache' requires a value" cz ${CLI_CHIP} --cache --out ${CLI_OUT}_cal.json)
qpuforge_cli_test(bad_number_shots "qpuforge run: --shots expects an integer >= 0, got 'lots'" run ${CLI_CHIP} ghz:3 --shots lots)
qpuforge_cli_test(bad_number_exponent "qpuforge qec: --shots expects an integer >= 1, got '1e5'" qec ${CLI_CHIP} --shots 1e5)
qpuforge_cli_test(bad_number_real "qpuforge new: --f-hi expects a number, got '5.4GHz'" new ${CLI_OUT}.json --line 2 --f-hi 5.4GHz)
qpuforge_cli_test(bad_count "qpuforge fab: --samples expects an integer >= 1, got '0'" fab ${CLI_CHIP} --samples 0)
qpuforge_cli_test(bad_choice "qpuforge new: --arch expects fixed or tunable, got 'tunabel' \\(did you mean 'tunable'\\?\\)"
  new ${CLI_OUT}.json --line 2 --arch tunabel)
qpuforge_cli_test(bad_noise_source "qpuforge run: --off: 'contrl' is not one of .*\\(did you mean 'control'\\?\\)" run ${CLI_CHIP} ghz:3 --off zz,contrl)
qpuforge_cli_test(bad_circuit "qpuforge run: circuit 'ghz:three': ghz:N needs a whole number N >= 1" run ${CLI_CHIP} ghz:three)
# (a circuit file that the reader refuses is an error while running, exit status 2)
qpuforge_cli_test(bad_circuit_file "error: qasm: h takes 1 qubit, got 2 in 'h q\\[0\\],q\\[1\\]'" run ${CLI_CHIP} ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/h_two_operands.qasm)
qpuforge_cli_test(repeated_option "qpuforge run: option '--traj' given more than once" run ${CLI_CHIP} ghz:3 --traj 2 --traj 3)
qpuforge_cli_test(extra_argument "qpuforge analyze: unexpected argument 'extra.json'" analyze ${CLI_CHIP} extra.json)
qpuforge_cli_test(missing_argument "qpuforge run: missing <circuit>" run ${CLI_CHIP})
# (tests/data/reuse_qubit.qasm resets a qubit after its measurement and uses it again)
qpuforge_cli_test(run_reused_qubit "no state fidelity: the circuit resets a qubit or uses one again after its measurement\n  40 shots, one per trajectory\n  top outcomes:"
  run ${CLI_CHIP} ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/reuse_qubit.qasm --traj 40)
qpuforge_cli_test(budget_reused_qubit "error: budget: no state fidelity to split up: the circuit resets a qubit or uses one again after its measurement"
  budget ${CLI_CHIP} ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/reuse_qubit.qasm --traj 40)
qpuforge_cli_test(circuit_too_wide "error: circuit needs 2147483648 qubits, chip has 17" run ${CLI_CHIP} bv:2147483647)
qpuforge_cli_test(preset_takes_only_distance "qpuforge new: --name cannot be combined with --preset" new ${CLI_OUT}.json --preset alpha1 --name X)
qpuforge_cli_test(burst_options_need_bursts "qpuforge qec: --burst-rate needs --bursts" qec ${CLI_CHIP} --burst-rate 1)
qpuforge_cli_test(veto_needs_bursts "qpuforge qec: --veto needs --bursts" qec ${CLI_CHIP} --veto)
qpuforge_cli_test(veto_options_need_veto "qpuforge qec: --impact-p needs --veto" qec ${CLI_CHIP} --bursts --impact-p 0.1)
qpuforge_cli_test(herald_options_need_herald "qpuforge qec: --herald-rule needs --herald" qec ${CLI_CHIP} --herald-rule detector)
qpuforge_cli_test(herald_weights_need_herald "qpuforge qec: --herald-weights needs --herald" qec ${CLI_CHIP} --herald-weights derived)
qpuforge_cli_test(herald_factor_is_fixed_only "qpuforge qec: --herald-factor applies to --herald-weights fixed only"
  qec ${CLI_CHIP} --herald --herald-weights derived --herald-factor 0.3)
qpuforge_cli_test(dqlr_herald_needs_dqlr "qpuforge qec: --dqlr-herald needs --leakage-removal lrr\\+dqlr" qec ${CLI_CHIP} --herald --dqlr-herald)
qpuforge_cli_test(bad_herald_weights "qpuforge qec: --herald-weights expects fixed or derived, got 'model'" qec ${CLI_CHIP} --herald --herald-weights model)
# accepted: the leakage prior alone, with heralds, with the impact section (the text says which part is decoded without
# it), and on a chip whose leakage is switched off (nothing to add)
qpuforge_cli_test(leak_prior "leakage prior: [0-9.]+ excitations per shot; [0-9.]+ expected faults per shot added on [1-9][0-9]* edges \\(0 new\\)"
  qec ${CLI_CHIP} --rounds 2 --shots 500 --leak-prior)
qpuforge_cli_test(leak_prior_bursts "decoded by exact matching, without heralds and without a leakage prior(.|\n)*impact veto, memory-Z(.|\n)*without heralds and without a leakage prior"
  qec ${CLI_CHIP} --rounds 2 --shots 100 --herald --herald-weights derived --leak-prior --bursts --veto)
qpuforge_cli_test(leak_prior_no_leakage "leakage prior: .*leakage is not simulated: nothing to add" qec ${CLI_CHIP} --rounds 2 --shots 500 --off leakage --leak-prior)
qpuforge_cli_test(window_needs_stream "qpuforge qec: --window needs --decoder uf-stream" qec ${CLI_CHIP} --window 4)
qpuforge_cli_test(commit_below_window "qpuforge qec: --commit \\(4\\) must be smaller than --window \\(4\\)"
  qec ${CLI_CHIP} --decoder uf-stream --window 4 --commit 4)
qpuforge_cli_test(commit_needs_window_decoder "qpuforge qec: --commit needs --decoder uf-stream or uf-parallel" qec ${CLI_CHIP} --commit 2)
qpuforge_cli_test(buffer_needs_parallel "qpuforge qec: --buffer needs --decoder uf-parallel" qec ${CLI_CHIP} --decoder uf-stream --buffer 2)
qpuforge_cli_test(window_not_parallel "qpuforge qec: --window needs --decoder uf-stream" qec ${CLI_CHIP} --decoder uf-parallel --window 4)
qpuforge_cli_test(surgery_readout_needs_cnot "qpuforge surgery: --readout applies to --op cnot only" surgery --readout Z --shots 0)
qpuforge_cli_test(surgery_even_distance "qpuforge surgery: --d expects odd distances from 3 to 15, got 4" surgery --d 3,4 --shots 0)
qpuforge_cli_test(surgery_even_gap "qpuforge surgery: --gap expects an odd strip length from 1 to 15, got 2" surgery --gap 2 --shots 0)
qpuforge_cli_test(surgery_bad_decoder "qpuforge surgery: --decoder expects separate, joint, uf, joint-uf, correlated, correlated-uf, uf-stream, uf-parallel or all, got 'jiont' \\(did you mean 'joint'\\?\\)"
  surgery --decoder jiont --shots 0)
qpuforge_cli_test(surgery_hints_needs_two_pass "qpuforge surgery: --hints applies to the two-pass decoders only \\(--decoder correlated, correlated-uf or all\\)"
  surgery --decoder joint-uf --hints unfiltered --shots 0)
qpuforge_cli_test(surgery_bad_hints "qpuforge surgery: --hints expects filtered or unfiltered, got 'unfilterd' \\(did you mean 'unfiltered'\\?\\)"
  surgery --decoder correlated-uf --hints unfilterd --shots 0)
# the options of the window decoders; the defaults (2 d, d) follow each distance
qpuforge_cli_test(surgery_window_needs_stream "qpuforge surgery: --window needs --decoder uf-stream" surgery --decoder uf-parallel --window 6 --shots 0)
qpuforge_cli_test(surgery_offset_needs_stream "qpuforge surgery: --offset needs --decoder uf-stream" surgery --decoder uf-parallel --offset 1 --shots 0)
qpuforge_cli_test(surgery_commit_needs_windows "qpuforge surgery: --commit needs --decoder uf-stream or uf-parallel" surgery --decoder joint-uf --commit 2 --shots 0)
qpuforge_cli_test(surgery_units_needs_parallel "qpuforge surgery: --units needs --decoder uf-parallel" surgery --decoder uf-stream --units 2 --shots 0)
qpuforge_cli_test(surgery_seam_needs_parallel "qpuforge surgery: --seam needs --decoder uf-parallel" surgery --decoder uf-stream --seam 2 --shots 0)
qpuforge_cli_test(surgery_commit_below_window "qpuforge surgery: --commit \\(6\\) must be smaller than --window \\(6\\) at d = 3" surgery --d 5,3 --decoder uf-stream --commit 6 --shots 0)
qpuforge_cli_test(surgery_offset_below_commit "qpuforge surgery: --offset \\(3\\) must be smaller than --commit \\(3\\) at d = 3" surgery --decoder uf-stream --offset 3 --shots 0)
qpuforge_cli_test(unknown_option_surgery "qpuforge surgery: unknown option '--shot' \\(did you mean '--shots'\\?\\)" surgery --shot 100)
qpuforge_cli_test(bad_number_surgery_shots "qpuforge surgery: --shots expects an integer >= 0, got '1e5'" surgery --shots 1e5)
qpuforge_cli_test(bad_seed_surgery "qpuforge surgery: --seed expects an integer from 0 to 18446744073709551615, got '-1'" surgery --shots 0 --seed -1)
qpuforge_cli_test(bad_choice_surgery "qpuforge surgery: --op expects zz, xx or cnot, got 'zzz'" surgery --op zzz)
qpuforge_cli_test(surgery_extra_argument "qpuforge surgery: unexpected argument 'extra'" surgery extra)
# inputs and readout bases the protocol cannot run are usage errors, before any file is read (they used to exit 2)
qpuforge_cli_test(surgery_bad_input "qpuforge surgery: inputs are two characters, e.g. 00, 01, \\+\\+, \\+- \\(--op zz --input 0\\)" surgery --input 0)
qpuforge_cli_test(surgery_mixed_inputs "qpuforge surgery: both inputs must be in the same basis \\(--op zz --input 0\\+\\)" surgery --input 0+)
qpuforge_cli_test(surgery_no_observable "qpuforge surgery: no deterministic observable for these inputs and readout basis \\(--op cnot --input \\+\\+ --readout Z\\)"
  surgery --op cnot --input ++ --readout Z)
qpuforge_cli_test(bad_probability "qpuforge qec: --herald-fidelity expects a number from 0 to 1, got '1.5'" qec ${CLI_CHIP} --herald --herald-fidelity 1.5)
qpuforge_cli_test(loss_tangent_needs_materials "qpuforge analyze: --loss-tangent needs --materials <sidecar.json>"   # before the chip is read
  analyze ${CLI_NO_CHIP} --loss-tangent)
# accepted: one run per command with every option given, four for qec (the burst options; the decoding options;
# the streaming decoder; the parallel-window decoder);
# cz and gds stop at the missing chip file
qpuforge_cli_test(ok_new "wrote .*cli_line2.json \\(2 qubits, 1 couplers\\)"
  new ${CLI_OUT}_line2.json --line 2 --f-hi 5.4 --f-lo 4.8 --alpha -0.22 --g-MHz 4 --arch tunable --Q 3e6 --plan 8
  --stagger-MHz 60 --name cli-line2 --feedlines 1 --kappa-MHz 1 --chi-MHz 0 --purcell 30 --readout-ns 500 --reset-ns 200
  --reset-err 0.003 --err2q 0.002 --residual-zz-kHz 5 --active-reset)
qpuforge_cli_test(ok_new_preset "wrote .*cli_gen0.json \\(17 qubits, 24 couplers\\)" new ${CLI_OUT}_gen0.json --preset gen0 --distance 3)
qpuforge_cli_test(ok_analyze "cli-line2 .+ 2 qubits, 1 couplers" analyze ${CLI_OUT}_line2.json)
qpuforge_cli_test(ok_layout "wrote .*cli_line2.svg" layout ${CLI_OUT}_line2.json ${CLI_OUT}_line2.svg)
qpuforge_cli_test(ok_fab "collision-free yield: [0-9]+ / 3 " fab ${CLI_OUT}_line2.json --samples 3 --seed 2)
qpuforge_cli_test(ok_run "state fidelity .*\\(2 trajectories\\)" run ${CLI_OUT}_line2.json ghz:2 --traj 2 --shots 4 --seed 5 --off zz,control --top 2)
qpuforge_cli_test(ok_budget "error budget for GHZ-2" budget ${CLI_OUT}_line2.json ghz:2 --traj 2 --seed 5)
set_tests_properties(cli_ok_new PROPERTIES FIXTURES_SETUP cli_line2)
set_tests_properties(cli_ok_analyze cli_ok_layout cli_ok_fab cli_ok_run cli_ok_budget PROPERTIES FIXTURES_REQUIRED cli_line2)
qpuforge_cli_test(ok_qec "logical-error floor from impacts"
  qec ${CLI_CHIP} --rounds 2 --shots 50 --seed 3 --basis Z --statevector 0 --off leakage --decoder exact --leakage-removal none
  --cache ${CLI_OUT}_unused_cache.json --bursts --burst-rate 0.1 --burst-tau-ms 25 --burst-t1-us 1 --burst-tphi-us 0)
# the Phase Gamma decoding options (union-find, heralds, impact veto), none at its default: the run echoes each value
qpuforge_cli_test(ok_qec_decoding
  "decoder: weighted union-find.*fidelity 0\\.900, false-herald rate 2\\.0e-03; detector rule, factor 0\\.50.*impact veto, memory-Z \\(2 rounds\\): window 4 rounds x radius 1\\.5, .*target 2\\.0e-02\\).*impacts injected in 10\\.0% of shots \\(onset uniform in the shot, local\\)"
  qec ${CLI_CHIP} --rounds 2 --shots 50 --seed 3 --decoder uf --herald --herald-fidelity 0.9 --herald-false 0.002
  --herald-factor 0.5 --herald-rule detector --bursts --veto --veto-window 4 --veto-radius 1.5 --veto-false 0.02
  --impact-p 0.1 --burst-radius 2)
qpuforge_cli_test(ok_qec_stream "decoder: streaming union-find.*window 4 rounds, committing 2 per step.*logical error per round"
  qec ${CLI_CHIP} --rounds 4 --shots 50 --seed 3 --decoder uf-stream --window 4 --commit 2)
qpuforge_cli_test(ok_qec_parallel
  "decoder: parallel-window union-find.*first-layer windows commit 2 rounds with 1-round buffers on both sides; seams of 2 rounds.*logical error per round"
  qec ${CLI_CHIP} --rounds 4 --shots 50 --seed 3 --decoder uf-parallel --commit 2 --buffer 1 --gap 2)
# derived herald weights and DQLR with heralding, through the streaming decoder: each is echoed
qpuforge_cli_test(ok_qec_herald_derived
  "decoder: streaming union-find.*weights derived from the leakage model.*DQLR with heralding.*decoded without heralds \\(streaming union-find\\)"
  qec ${CLI_CHIP} --rounds 4 --shots 50 --seed 3 --decoder uf-stream --window 4 --commit 2 --leakage-removal lrr+dqlr --herald
  --herald-weights derived --dqlr-herald)
qpuforge_cli_test(ok_surgery "CNOT d=3 .*noiseless tableau check, 2 random branches: 0 detector firings, 0 wrong observables, 0 wrong reference bits  \\(ok\\)"
  surgery --op cnot --d 3 --input 00 --readout Z --chip beta1 --shots 0 --seed 1 --merge-rounds 0 --pre 1 --post 1 --samples 2
  --cache ${CLI_OUT}_unused_cache.json)   # --shots 0: the noiseless check only (no CZ calibration)
# the ZZ and XX measurements (ok_surgery is the CNOT); a "FAILED" or an error in the output is a regression
qpuforge_cli_test(ok_surgery_zz "ZZ measurement d=3 \\|00>.*0 detector firings, 0 wrong observables, 0 wrong reference bits  \\(ok\\)"
  surgery --op zz --d 3 --input 00 --shots 0 --seed 5)
qpuforge_cli_test(ok_surgery_xx "XX measurement d=3 \\|\\+\\+>.*0 detector firings, 0 wrong observables, 0 wrong reference bits  \\(ok\\)"
  surgery --op xx --d 3 --shots 0)
set_tests_properties(cli_ok_surgery cli_ok_surgery_zz cli_ok_surgery_xx PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:")
# the routing strip and the decoder choice: 89 qubits = three d = 3 patches and two strips of length 3
qpuforge_cli_test(ok_surgery_routing "CNOT d=3 \\|\\+\\+> strips 3: 89 qubits, .*noiseless tableau check, 2 random branches: 0 detector firings, 0 wrong observables, 0 wrong reference bits  \\(ok\\)"
  surgery --op cnot --d 3 --input ++ --gap 3 --decoder joint --shots 0 --samples 2)
set_tests_properties(cli_ok_surgery_routing PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:")
# routes with bends: an S (B shifted sideways, the band 3 deep) and a bus below two side-by-side patches
qpuforge_cli_test(ok_surgery_shift "ZZ measurement d=3 \\|00> strip 3 shift 4: 77 qubits, .*0 detector firings, 0 wrong observables, 0 wrong reference bits  \\(ok\\)"
  surgery --op zz --d 3 --gap 3 --shift 4 --shots 0 --samples 2)
qpuforge_cli_test(ok_surgery_bus "XX measurement d=3 \\|00> bus 3 \\(patches 1 apart\\): 75 qubits, .*0 detector firings, 0 wrong observables, 0 wrong reference bits  \\(ok\\)"
  surgery --op xx --d 3 --input 00 --bus 3 --shots 0 --samples 2)
set_tests_properties(cli_ok_surgery_shift cli_ok_surgery_bus PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:")
qpuforge_cli_test(surgery_odd_shift "qpuforge surgery: --shift expects an even shift from 0 to 30, got 3" surgery --gap 3 --shift 3 --shots 0)
qpuforge_cli_test(surgery_shallow_bus "qpuforge surgery: --bus expects a depth from 3 to 15 \\(0: none\\), got 2" surgery --bus 2 --shots 0)
qpuforge_cli_test(surgery_shift_and_bus "qpuforge surgery: --shift and --bus exclude each other" surgery --gap 3 --shift 2 --bus 3 --shots 0)
qpuforge_cli_test(surgery_cnot_bus "qpuforge surgery: --shift and --bus apply to --op zz and xx only" surgery --op cnot --bus 3 --shots 0)
qpuforge_cli_test(surgery_shallow_band "qpuforge surgery: a route with bends needs a band at least 3 deep \\(gap >= 3\\) \\(--op zz --input 00\\)"
  surgery --shift 4 --shots 0)
# runs that decode shots: the six choices that `all` runs, once each, and all of them on the same shots (in this order). They read a
# copy of results/cz_cache.json (a full cache: nothing is calibrated and the copy is not rewritten).
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/results/cz_cache.json ${CLI_OUT}_surgery_cz_cache.json COPYONLY)
qpuforge_cli_test(ok_surgery_decoders_all
  "ZZ measurement d=3 \\|00>.*prepared just in time.*correlated edge pairs; hints filtered.*decoder: separate matching.*any observable wrong.*decoder: joint matching.*decoder: separate union-find.*decoder: joint union-find.*decoder: correlated joint matching.*decoder: correlated joint union-find.*against separate matching on the same shots"
  surgery --op zz --d 3 --input 00 --shots 200 --seed 3 --decoder all --cache ${CLI_OUT}_surgery_cz_cache.json)
foreach(pair "separate:separate matching" "joint:joint matching" "uf:separate union-find" "joint-uf:joint union-find" "correlated:correlated joint matching"
             "correlated-uf:correlated joint union-find")
  string(REPLACE ":" ";" parts ${pair})
  list(GET parts 0 choice)
  list(GET parts 1 name)
  qpuforge_cli_test(ok_surgery_decoder_${choice} "decoder: ${name} \\(.*any observable wrong  0\\.[0-9]+"
    surgery --op zz --d 3 --input 00 --shots 200 --seed 3 --decoder ${choice} --cache ${CLI_OUT}_surgery_cz_cache.json)
  set_tests_properties(cli_ok_surgery_decoder_${choice} PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:|against ")   # one decoder only
endforeach()
set_tests_properties(cli_ok_surgery_decoders_all PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:")
# --hints unfiltered, with the union-find two-pass decoder alone. The hints printed are those that the run reports (SurgeryResult::correlated),
# so the option reached the decoder; the run of every decoder above names the default
qpuforge_cli_test(ok_surgery_hints_unfiltered "correlated edge pairs; hints unfiltered.*decoder: correlated joint union-find \\(.*any observable wrong  0\\.[0-9]+"
  surgery --op zz --d 3 --input 00 --shots 200 --seed 3 --decoder correlated-uf --hints unfiltered --cache ${CLI_OUT}_surgery_cz_cache.json)
set_tests_properties(cli_ok_surgery_hints_unfiltered PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:|against ")   # one decoder only
# joint union-find in windows, after joint-uf on the same shots. The expressions hold every kind of number that the command
# prints: the layout, error rates of both decoders, differing, fixed and broken shots, the end of the merge, the rounds and
# times, the shares of work. By default a commit region ends with the last edge that carries the outcome (round 4 here), so it
# is final after 8 rounds
qpuforge_cli_test(ok_surgery_stream "any observable wrong  0\\.02000 \\+- 0\\.00990\n    decoder: joint union-find in sliding windows of 6 rounds committing 3, 1 round early \\(6/3\\+1\\): 3 windows\n.*any observable wrong   0\\.02000 \\+- 0\\.00990\n    against joint union-find on the same shots: 0 .*merge over at 4\\.56\\).* m_ZZ +8 of 9 rounds +6\\.03 +6\\.09 +6\\.47 +6\\.46 +13\\.42\n +Z_A +the readout +6\\.75 +6\\.80 +7\\.13 .*with 1 unit at 250 MHz.* 2 % \\(parallel growth\\) and 15 % \\(serial\\)"
  surgery --op zz --d 3 --input 00 --pre 3 --post 3 --shots 200 --seed 3 --decoder uf-stream --cache ${CLI_OUT}_surgery_cz_cache.json)
# (the same operation with one round before and after: --offset 0 is kept, where the default would be 5, and one window holds it)
qpuforge_cli_test(ok_surgery_stream_whole "sliding windows of 9 rounds committing 8 \\(9/8\\): 1 window\n    \\(one window holds the whole operation: this is joint union-find;.* 0 predictions differ"
  surgery --op zz --d 3 --input 00 --shots 200 --seed 3 --decoder uf-stream --window 9 --commit 8 --offset 0 --cache ${CLI_OUT}_surgery_cz_cache.json)
# (commit, buffer and seam differ from each other and from the default; one of these shots is decoded otherwise than by joint-uf)
qpuforge_cli_test(ok_surgery_parallel "any observable wrong  0\\.02000 .*parallel windows committing 2 rounds with 4 on both sides, seams of 5 rounds \\(par 2/4/5\\): 4 windows\n.*logical error Z_A      0\\.02000 .*any observable wrong   0\\.02500 \\+- 0\\.01104\n.* 1 predictions differ; any wrong fixed in 0 shots, broken in 1\n.* m_ZZ +the readout +6\\.75 +6\\.88 +7\\.71 +7\\.63 +22\\.71\n +Z_A +the readout +6\\.75 +6\\.88 +7\\.71 +7\\.64 +22\\.71\n.*with 2 units at 250 MHz.* 3 % \\(parallel growth\\) and 19 % \\(serial\\)"
  surgery --op zz --d 3 --input 00 --pre 3 --post 3 --shots 200 --seed 3 --decoder uf-parallel --commit 2 --buffer 4 --seam 5 --units 2 --cache ${CLI_OUT}_surgery_cz_cache.json)
set_tests_properties(cli_ok_surgery_stream cli_ok_surgery_stream_whole cli_ok_surgery_parallel PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|error:|uncleared")
# this graph has an edge over two rounds. A layout too short for it stops before the shots, with this command's option names
qpuforge_cli_test(surgery_seam_too_short "error: at d = 3 an edge of the operation's graph spans 2 rounds, so --commit \\(3\\), --buffer \\(3\\) and --seam \\(1\\) must be at least 2"
  surgery --op zz --d 3 --input 00 --pre 3 --post 3 --shots 200 --seed 3 --decoder uf-parallel --seam 1 --cache ${CLI_OUT}_surgery_cz_cache.json)
set_tests_properties(cli_surgery_seam_too_short PROPERTIES FAIL_REGULAR_EXPRESSION "logical error")
qpuforge_cli_test(ok_synth_chip "wrote .*cli_synth.json: 17 qubits"
  synth-chip ${CLI_CHIP} ${CLI_OUT}_synth.json --seed 1 --shots 50 --rounds 2 --z-only --hidden-dephasing-us 0 --cache ${CLI_OUT}_unused_cache.json)
qpuforge_cli_test(ok_hwgate "wrote .*cli_gate.json"   # exit 3 (gate not passed) is ignored by the pass regex
  hwgate ${CLI_CHIP} ${CLI_OUT}_synth.json --phase alpha --shots 50 --seed 1 --out ${CLI_OUT}_gate.json --cache ${CLI_OUT}_unused_cache.json)
set_tests_properties(cli_ok_synth_chip PROPERTIES FIXTURES_SETUP cli_synth)
set_tests_properties(cli_ok_hwgate PROPERTIES FIXTURES_REQUIRED cli_synth)
qpuforge_cli_test(ok_cz "error: cannot open .*cli_no_chip.json"
  cz ${CLI_NO_CHIP} --out ${CLI_OUT}_cal.json --cache ${CLI_OUT}_unused_cache.json --g-qc 160 --f-on 6.1 --rise 7)
qpuforge_cli_test(ok_gds "error: cannot open .*cli_no_chip.json"
  gds ${CLI_NO_CHIP} ${CLI_OUT}.gds --cells ${CLI_OUT}_cells.json --synthesize --from ${CLI_OUT}_cells0.json --cell TOP)
# output files that cannot be written are errors (exit 2), not "wrote ..."
qpuforge_cli_test(write_fails_new "error: cannot write .*no-such-dir/chip.json" new ${CLI_OUT}_no-such-dir/chip.json --line 2)
qpuforge_cli_test(write_fails_layout "error: cannot write .*no-such-dir/chip.svg" layout ${CLI_OUT}_line2.json ${CLI_OUT}_no-such-dir/chip.svg)
qpuforge_cli_test(write_fails_hwgate_out "error: cannot write .*no-such-dir/gate.json"
  hwgate ${CLI_CHIP} ${CLI_OUT}_synth.json --shots 50 --out ${CLI_OUT}_no-such-dir/gate.json)
set_tests_properties(cli_write_fails_layout PROPERTIES FIXTURES_REQUIRED cli_line2)
set_tests_properties(cli_write_fails_hwgate_out PROPERTIES FIXTURES_REQUIRED cli_synth)
if(EXISTS /dev/full)   # opens, then every write fails: caught by the check after close()
  qpuforge_cli_test(write_fails_full "error: cannot write /dev/full" synth-chip ${CLI_CHIP} /dev/full --shots 50 --rounds 2 --z-only)
endif()
add_test(NAME cli_exit_status COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:qpuforge_cli> -DCHIP=${CLI_CHIP} -DMISSING=${CLI_NO_CHIP}
         -DOUT=${CLI_OUT}_exit_status_synth.json
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_exit_status.cmake)
set_tests_properties(cli_exit_status PROPERTIES LABELS unit)
# `qec --decoder uf-stream --herald`: the "decoded without heralds" comparison must run the streaming decoder too (it
# used to run the batch decoder). With heralds that never fire the two runs are the same decoding of the same syndromes.
add_test(NAME cli_herald_stream COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:qpuforge_cli> -DCHIP=${CLI_CHIP}
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_herald_stream.cmake)
set_tests_properties(cli_herald_stream PROPERTIES LABELS unit)
# `qec --leak-prior`: the prior must reach the decoder of the run with heralds and of its comparison, batch and streaming
add_test(NAME cli_leak_prior_decoders COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:qpuforge_cli> -DCHIP=${CLI_CHIP} -DOUT=${CLI_OUT}_leaky.json
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_leak_prior.cmake)
set_tests_properties(cli_leak_prior_decoders PROPERTIES LABELS unit)
# usage on request (exit 0, stdout): the pass-regex tests cannot see the exit status, so a script checks it
foreach(m long:cli_help short:cli_help_short word:cli_help_word command:cli_help_command)
  string(REPLACE ":" ";" mp ${m})
  list(GET mp 0 mode)
  list(GET mp 1 tname)
  add_test(NAME ${tname} COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:qpuforge_cli> -DMODE=${mode}
           -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_cli_help.cmake WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
  set_tests_properties(${tname} PROPERTIES LABELS unit)
endforeach()
# CLI guards for `analyze --materials` (not validation checks), on the committed Alpha-1 v1.1 design: a sidecar with
# values is applied before the device report, atomforge's placeholder sidecar changes nothing, the loss tangent needs
# --loss-tangent, a chip design given as the sidecar is refused, and the usage text lists the flags.
set(QPUFORGE_CLI_CHIP ${CMAKE_CURRENT_SOURCE_DIR}/designs/alpha1-v11/alpha1_v11.json)
set(QPUFORGE_CLI_DATA ${CMAKE_CURRENT_SOURCE_DIR}/tests/data)
add_test(NAME cli_materials COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_CHIP} --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_materials_placeholder COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_CHIP} --materials ${QPUFORGE_CLI_DATA}/materials-contract-CuAu.json)
add_test(NAME cli_materials_loss_tangent COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_CHIP} --materials ${QPUFORGE_CLI_DATA}/materials-loss-tangent.json --loss-tangent)
add_test(NAME cli_materials_refused COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_CHIP} --materials ${QPUFORGE_CLI_CHIP})
add_test(NAME cli_materials_loss_tangent_opt_in COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_CHIP} --materials ${QPUFORGE_CLI_DATA}/materials-loss-tangent.json)
add_test(NAME cli_usage_materials COMMAND qpuforge_cli)
set_tests_properties(cli_materials PROPERTIES FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +Q_dielectric +materials.Q_dielectric 3e\\+06 -> 1e\\+06.*applied +junction_gap_ueV +materials.junction_gap_ueV 180 -> 190.*materials: Q_diel=1e\\+06  junction gap 190 ueV.*mean T1")
set_tests_properties(cli_materials_placeholder PROPERTIES FAIL_REGULAR_EXPRESSION "applied |error:" PASS_REGULAR_EXPRESSION
  "skipped +Q_dielectric +placeholder.*skipped +loss_tangent +placeholder.*skipped +junction_gap_ueV +placeholder.*materials: Q_diel=3e\\+06  junction gap 180 ueV.*mean T1")
set_tests_properties(cli_materials_loss_tangent PROPERTIES FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +loss_tangent +materials.Q_dielectric 3e\\+06 -> 4e\\+06, Q_dielectric = 1/loss_tangent.*materials: Q_diel=4e\\+06.*mean T1")
set_tests_properties(cli_materials_loss_tangent_opt_in PROPERTIES FAIL_REGULAR_EXPRESSION "applied +loss_tangent|error:" PASS_REGULAR_EXPRESSION
  "skipped +loss_tangent .*is opt-in.*materials: Q_diel=3e\\+06.*mean T1")
set_tests_properties(cli_materials_refused PROPERTIES PASS_REGULAR_EXPRESSION "error: .*alpha1_v11.json: materials sidecar: schema must be")
set_tests_properties(cli_usage_materials PROPERTIES PASS_REGULAR_EXPRESSION "analyze <chip.json> \\[--materials <sidecar.json> \\[--loss-tangent\\]\\]")
set_tests_properties(cli_materials cli_materials_placeholder cli_materials_loss_tangent cli_materials_loss_tangent_opt_in cli_materials_refused
  cli_usage_materials PROPERTIES LABELS unit)
# --materials on the other design-consuming sub-commands (it used to be silently ignored there): applied before the command
# runs, the sidecar's error is raised, and layout/gds refuse it instead of ignoring it.
add_test(NAME cli_materials_fab COMMAND qpuforge_cli fab ${QPUFORGE_CLI_CHIP} --materials ${QPUFORGE_CLI_DATA}/materials-values.json --samples 5)
add_test(NAME cli_materials_run COMMAND qpuforge_cli run ${QPUFORGE_CLI_CHIP} ghz:3 --traj 10 --shots 2 --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_materials_budget COMMAND qpuforge_cli budget ${QPUFORGE_CLI_CHIP} ghz:3 --traj 10 --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_materials_run_refused COMMAND qpuforge_cli run ${QPUFORGE_CLI_CHIP} ghz:3 --traj 10 --shots 2 --materials ${QPUFORGE_CLI_CHIP})
add_test(NAME cli_materials_layout_refused COMMAND qpuforge_cli layout ${QPUFORGE_CLI_CHIP} cli_materials_layout.svg --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_loss_tangent_alone COMMAND qpuforge_cli fab ${QPUFORGE_CLI_CHIP} --loss-tangent --samples 5)
add_test(NAME cli_materials_gds_refused COMMAND qpuforge_cli gds ${QPUFORGE_CLI_CHIP} cli_materials_gds.gds --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_materials_qec COMMAND qpuforge_cli qec ${CMAKE_CURRENT_SOURCE_DIR}/examples/alpha1.json --rounds 2 --shots 50 --seed 3 --materials ${QPUFORGE_CLI_DATA}/materials-values.json --loss-tangent)
add_test(NAME cli_materials_cz_missing_chip COMMAND qpuforge_cli cz ${CMAKE_CURRENT_BINARY_DIR}/cli_no_chip.json --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_materials_hwgate_missing_chip COMMAND qpuforge_cli hwgate ${CMAKE_CURRENT_BINARY_DIR}/cli_no_chip.json ${QPUFORGE_CLI_DATA}/materials-values.json --materials ${QPUFORGE_CLI_DATA}/materials-values.json)
set_tests_properties(cli_materials_fab PROPERTIES FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +Q_dielectric +materials.Q_dielectric 3e\\+06 -> 1e\\+06.*fabrication Monte Carlo: 5 chips")
set_tests_properties(cli_materials_run PROPERTIES FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +Q_dielectric +materials.Q_dielectric 3e\\+06 -> 1e\\+06")
set_tests_properties(cli_materials_budget PROPERTIES FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +junction_gap_ueV.*scale with the gap.*error budget for GHZ-3")
set_tests_properties(cli_materials_run_refused PROPERTIES PASS_REGULAR_EXPRESSION "error: .*alpha1_v11.json: materials sidecar: schema must be")
set_tests_properties(cli_materials_layout_refused PROPERTIES PASS_REGULAR_EXPRESSION "qpuforge layout: --materials is not supported by `layout`")
set_tests_properties(cli_loss_tangent_alone PROPERTIES PASS_REGULAR_EXPRESSION "qpuforge fab: --loss-tangent needs --materials <sidecar.json>")
set_tests_properties(cli_materials_fab cli_materials_run cli_materials_budget cli_materials_run_refused cli_materials_layout_refused cli_loss_tangent_alone PROPERTIES LABELS unit)
set_tests_properties(cli_materials_gds_refused PROPERTIES PASS_REGULAR_EXPRESSION "qpuforge gds: --materials is not supported by `gds`")
# examples/alpha1.json has no physical coupler: no CZ calibration, so the run takes seconds
set_tests_properties(cli_materials_qec PROPERTIES FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +Q_dielectric +materials.Q_dielectric 3e\\+06 -> 1e\\+06.*memory-Z experiment, distance 3")
# cz and hwgate are expensive (CZ calibration, a full gate run): a chip file that does not exist shows that --materials was accepted by the
# command line and read the chip first (the sidecar is applied after the chip has loaded, so "cannot open" comes first)
set_tests_properties(cli_materials_cz_missing_chip cli_materials_hwgate_missing_chip PROPERTIES PASS_REGULAR_EXPRESSION "error: cannot open .*cli_no_chip.json")
set_tests_properties(cli_materials_gds_refused cli_materials_qec cli_materials_cz_missing_chip cli_materials_hwgate_missing_chip PROPERTIES LABELS unit)
# `materials apply --out` (decision D2): writes a copy of the chip with the sidecar applied and a materials_source block;
# analyze then reads the copy without --materials and sees the applied values (each qubit kept its Rn_kOhm, D1)
set(QPUFORGE_CLI_APPLIED ${CMAKE_CURRENT_BINARY_DIR}/cli_materials_applied.json)
add_test(NAME cli_materials_apply COMMAND qpuforge_cli materials apply ${QPUFORGE_CLI_CHIP} ${QPUFORGE_CLI_DATA}/materials-values.json --out ${QPUFORGE_CLI_APPLIED})
add_test(NAME cli_materials_apply_analyze COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_APPLIED})
add_test(NAME cli_materials_apply_no_out COMMAND qpuforge_cli materials apply ${QPUFORGE_CLI_CHIP} ${QPUFORGE_CLI_DATA}/materials-values.json)
add_test(NAME cli_materials_apply_action COMMAND qpuforge_cli materials merge ${QPUFORGE_CLI_CHIP} ${QPUFORGE_CLI_DATA}/materials-values.json --out ${CMAKE_CURRENT_BINARY_DIR}/cli_materials_never.json)
add_test(NAME cli_materials_apply_overwrite COMMAND qpuforge_cli materials apply ${QPUFORGE_CLI_CHIP} ${QPUFORGE_CLI_DATA}/materials-values.json --out ${QPUFORGE_CLI_CHIP})
set_tests_properties(cli_materials_apply PROPERTIES FIXTURES_SETUP materials_applied FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +Q_dielectric +materials.Q_dielectric 3e\\+06 -> 1e\\+06.*applied +junction_gap_ueV .*180 -> 190.*wrote .*cli_materials_applied.json: 2 applied, 1 skipped; materials_source records the sidecar \\(sha256 [0-9a-f]+\\)")
set_tests_properties(cli_materials_apply_analyze PROPERTIES FIXTURES_REQUIRED materials_applied FAIL_REGULAR_EXPRESSION "materials sidecar|error:" PASS_REGULAR_EXPRESSION
  "materials: Q_diel=1e\\+06  junction gap 190 ueV.*mean T1")
set_tests_properties(cli_materials_apply_no_out PROPERTIES PASS_REGULAR_EXPRESSION "qpuforge materials: materials apply needs --out <new-chip.json>")
set_tests_properties(cli_materials_apply_action PROPERTIES PASS_REGULAR_EXPRESSION "qpuforge materials: unknown materials action 'merge' \\(the only action is apply\\)")
set_tests_properties(cli_materials_apply_overwrite PROPERTIES PASS_REGULAR_EXPRESSION "error: materials apply: --out .*alpha1_v11.json would overwrite an input file")
set_tests_properties(cli_materials_apply cli_materials_apply_analyze cli_materials_apply_no_out cli_materials_apply_action cli_materials_apply_overwrite PROPERTIES LABELS unit)
# the hand-written Alpha-1 v1.1 sidecar (D5): both values applied with provenance assumed, the device numbers unchanged
add_test(NAME cli_materials_alpha1_handwritten COMMAND qpuforge_cli analyze ${QPUFORGE_CLI_CHIP} --materials ${CMAKE_CURRENT_SOURCE_DIR}/designs/alpha1-v11/materials-alpha1-v11-handwritten.json)
set_tests_properties(cli_materials_alpha1_handwritten PROPERTIES LABELS unit FAIL_REGULAR_EXPRESSION "error:" PASS_REGULAR_EXPRESSION
  "applied +Q_dielectric +materials.Q_dielectric 3e\\+06 -> 3e\\+06, provenance assumed.*skipped +loss_tangent .*applied +junction_gap_ueV +materials.junction_gap_ueV 180 -> 180, provenance assumed.*materials: Q_diel=3e\\+06  junction gap 180 ueV.*mean T1")
add_test(NAME fp_contract_flags COMMAND ${CMAKE_COMMAND}
  -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
  -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fp_contract_flags.cmake)
set_tests_properties(fp_contract_flags PROPERTIES LABELS unit)
# Stamp guards (not validation checks). Each works on a scratch git repository in the build tree, without network.
# git_stamp: cmake/git_stamp.cmake must follow HEAD and the dirty flag from one run to the next, and leave the stamp
# file alone when nothing changed.
# git_stamp_wiring: this file must run that script on every build and link its result into every program that includes
# git_stamp.hpp. A copy of this file, with a few lines in place of each program source, is configured once with this
# build's generator and compiler and built again after each commit; each program must then print the new commit.
# Without git each checks the "unknown" stamp only and is reported as skipped, not failed.
add_test(NAME git_stamp COMMAND ${CMAKE_COMMAND} -DSTAMP_SCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/cmake/git_stamp.cmake
         -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR} -DGIT_EXECUTABLE=${GIT_EXECUTABLE}
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_git_stamp.cmake)
add_test(NAME git_stamp_wiring COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
         -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR} -DGENERATOR=${CMAKE_GENERATOR} -DMAKE_PROGRAM=${CMAKE_MAKE_PROGRAM}
         -DCXX_COMPILER=${CMAKE_CXX_COMPILER} -DGIT_EXECUTABLE=${GIT_EXECUTABLE}
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_git_stamp_wiring.cmake)
set_tests_properties(git_stamp PROPERTIES LABELS unit SKIP_REGULAR_EXPRESSION "git_stamp: skipped")
set_tests_properties(git_stamp_wiring PROPERTIES LABELS unit SKIP_REGULAR_EXPRESSION "git_stamp_wiring: skipped")
# Thread-count determinism guard (not one of the validation checks): Monte Carlo results must be bit-identical for any
# OpenMP thread count (docs/design/deterministic-mc.md). 'determinism' compares 1/2/3/4/8 threads in one process;
# 'determinism_env' runs separate processes under OMP_NUM_THREADS=1,2,4,8 and compares their digests.
add_executable(test_determinism tests/test_determinism.cpp)
target_link_libraries(test_determinism PRIVATE qpuforge)
target_compile_options(test_determinism PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
if(NOT OpenMP_CXX_FOUND)
  target_compile_options(test_determinism PRIVATE -Wno-unknown-pragmas)
endif()
add_test(NAME determinism COMMAND test_determinism)
add_test(NAME determinism_env COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:test_determinism>
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/compare_thread_digests.cmake)
set_tests_properties(determinism determinism_env PROPERTIES LABELS unit)
set(QPUFORGE_TESTS
  "decomposition:unit" "transmon:physics" "coupler_and_flux:physics" "zz_and_inverse_design:physics" "qasm:unit" "compiler:unit" "decoherence:physics"
  "exchange:physics" "trajectories_vs_exact:physics" "noise_model_chip:unit" "ghz_metric:physics" "xeb:physics" "dynamic_circuits:unit"
  "surface_geometry:qec" "qec_circuits:qec" "frame_vs_statevector:qec" "eigensolver:unit" "pulse_cz:pulse" "flux_predistortion:pulse"
  "leakage_frame:qec" "calibrated_noise_plumbing:qec" "layout:layout" "layout_geometry:layout" "layout_checks:layout" "layout_presets:layout" "json_rfc:unit" "json_depth:unit" "gds_write:layout"
  "matching:qec" "fault_enumeration:qec" "memory_bases:qec" "bursts:qec" "characterisation:qec" "designs_v04:physics"
  "union_find:qec" "heralds:qec" "impact_veto:qec" "streaming_uf:qec" "herald_weights:qec" "dqlr_herald:qec" "leak_prior:qec" "stream_ops:qec" "parallel_windows:qec"
  "surgery:qec" "surgery_cnot:qec" "surgery_joint:qec" "surgery_routing:qec" "surgery_bends:qec" "correlated_uf:qec")
# fast unit groups for the serialisation layers (JSON parser/writer + design files, GDSII stream writer)
list(APPEND QPUFORGE_TESTS "json:unit" "gds:unit")
# sliding-window and parallel-window decoding of lattice-surgery operations (docs/design/windowed-surgery-decoding.md)
list(APPEND QPUFORGE_TESTS "surgery_stream:qec")
# forge.materials.v0 sidecar reader (atomforge -> qpuforge, docs/DATA_CONTRACT.md); fixtures in tests/data
list(APPEND QPUFORGE_TESTS "materials:unit")
# q18 opt-in flux-line distortion term (docs/design/flux-line-distortion.md); reads a copy of results/cz_cache.json
list(APPEND QPUFORGE_TESTS "flux_line:pulse")
# q36 CZ with spectator qubits (docs/design/cz-spectators.md): decoupled limit, Landau-Zener, opt-in term; reads a copy of results/cz_cache.json
list(APPEND QPUFORGE_TESTS "cz_spectators:pulse")
# q36 follow-ups (#85): simultaneous neighbouring CZ and flux-tail spectator effect; the opt-in term at Ls = 4 (slow, below); each reads a copy of results/cz_cache.json
list(APPEND QPUFORGE_TESTS "cz_spectator_followups:pulse" "cz_spectator_ls4:pulse")
# q36 item 5: both gates of two neighbouring pairs in one register, flux-line tails in time; one chip pair at 4 levels (slow, below)
list(APPEND QPUFORGE_TESTS "cz_simultaneous:pulse" "cz_simultaneous_chip:pulse")
# q17 FEM reference cross-check scaffold (fem.hpp): Elmer / Palace importers; synthetic fixtures in tests/data/fem
list(APPEND QPUFORGE_TESTS "fem:layout")
# the weight of the line's flux in M_cm: closed form, the etch above a T-bar, the same number without a weight (seconds)
list(APPEND QPUFORGE_TESTS "flux_common_mode:layout")
# the four fab-readiness decisions of 24 Dec 2026: 1050 um cells, both chips, the top-chip spec, the coupler's own flux line
list(APPEND QPUFORGE_TESTS "fab_readiness:layout")
# the grid flux solver on six AF-17 windows against recorded values (a guard for changes made for speed; about two minutes)
list(APPEND QPUFORGE_TESTS "flux_reference:smoke")
foreach(t ${QPUFORGE_TESTS})
  string(REPLACE ":" ";" parts ${t})
  list(GET parts 0 name)
  list(GET parts 1 label)
  add_test(NAME ${name} COMMAND test_qpuforge ${name})
  set_tests_properties(${name} PROPERTIES LABELS ${label} FAIL_REGULAR_EXPRESSION "FAIL ")
endforeach()
# The full mask gates of BF-49 and GF-97 from the committed cell files (tests/layout_gates.cpp: DRC, connectivity, ground
# bumps, the line budget with its crosstalk solves). Too slow for every CI job: layout_presets gates the line budget on
# AF-17 only, and these run with the nightly smoke tests.
add_test(NAME layout_gates_bf49 COMMAND layout_gates gates beta1 ${CMAKE_CURRENT_SOURCE_DIR}/designs/beta1/layout_cells.json)
add_test(NAME layout_gates_gf97 COMMAND layout_gates gates gamma1 ${CMAKE_CURRENT_SOURCE_DIR}/designs/beta1/layout_cells.json)
set_tests_properties(layout_gates_bf49 layout_gates_gf97 PROPERTIES LABELS smoke TIMEOUT 1800)
# The flux solve against tools/flux_check.py (numpy) on an AF-17 window: registered only where python3 imports numpy.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy" RESULT_VARIABLE QPUFORGE_NO_NUMPY OUTPUT_QUIET ERROR_QUIET)
  if(QPUFORGE_NO_NUMPY EQUAL 0)
    add_test(NAME flux_against_numpy COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:layout_gates> -DPYTHON=${Python3_EXECUTABLE}
             -DTOOL=${CMAKE_CURRENT_SOURCE_DIR}/tools/flux_check.py -DCELLS=${CMAKE_CURRENT_SOURCE_DIR}/tests/data/layout/af17_dev_cells_combined.json
             -DOUT=${CMAKE_CURRENT_BINARY_DIR}/flux_against_numpy_window.json -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_flux_against_numpy.cmake)
    set_tests_properties(flux_against_numpy PROPERTIES LABELS smoke TIMEOUT 900)
  endif()
endif()
# Sanitizer builds (-fsanitize in CMAKE_CXX_FLAGS, as the CI asan+ubsan jobs): cz_spectators and cz_spectator_followups run
# their reduced mode, the same checks on fewer points (see test_cz_spectators). Normal builds run the full workload.
if(CMAKE_CXX_FLAGS MATCHES "-fsanitize")
  set_tests_properties(cz_spectators cz_spectator_followups cz_spectator_ls4 cz_simultaneous cz_simultaneous_chip PROPERTIES ENVIRONMENT "QPUFORGE_SANITIZER_REDUCED=1")
endif()
# End-to-end smoke runs of the review and study programs: 200 shots, outputs in the build tree, committed files
# untouched.
# They reuse results/cz_cache.json (copied); with a stale or missing cache they re-calibrate (a few minutes).
foreach(name alpha1_v11_review beta1_review gamma1_review surgery_study surgery_stream_study flux_distortion_study correlated_uf_study)
  add_test(NAME smoke_${name} COMMAND ${name} --smoke --out ${CMAKE_CURRENT_BINARY_DIR}/smoke_${name}
           WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
  set_tests_properties(smoke_${name} PROPERTIES LABELS smoke TIMEOUT 1800)
endforeach()
# A run of correlated_uf_study takes more than an hour and writes its outputs at the end. It has to stop at the start if it
# cannot write them: here a directory has the name of the JSON file.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/unwritable/correlated_uf_study.json)
add_test(NAME correlated_uf_study_unwritable COMMAND correlated_uf_study --smoke --out ${CMAKE_CURRENT_BINARY_DIR}/unwritable
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
set_tests_properties(correlated_uf_study_unwritable PROPERTIES LABELS unit TIMEOUT 60
                     PASS_REGULAR_EXPRESSION "^cannot write [^\n]*correlated_uf_study.json\n$")


# Hard fill-proof ground-strip gate (tests/test_layout_strip.cpp).
#   gate_ground_strip   every ground strip between a drive line and a coupler or bus pad within 60 um, in the
#                       final mask (after the ground-sliver fill), is at least 4 um, on AF-17, BF-49 and GF-97.
#                       The drive line is the XY line where a chip has one, otherwise the combined flux/drive
#                       line (FQ): the owner decided on 3 Dec 2026 that the gate applies to the combined line.
#                       No combined line comes within 60 um of a coupler or bus pad on the three masks (nearest
#                       87-89 um), so the gate is met and is a normal gate: a violation prints "FAIL " and exits 1
#                       (FAIL_REGULAR_EXPRESSION "FAIL "); it passes on exit 0. With XY lines it was an expected
#                       failure (PASS_REGULAR_EXPRESSION "GATE_VIOLATION", label expected_fail). Threshold unchanged.
#   gate_strip_measure  the same measurement, printed; this entry passes (it does not gate) so the widths
#                       stay visible in CI.  Run:  ctest -L gate   or  ctest -R 'gate_(ground_strip|strip_measure)'
add_executable(test_layout_strip tests/test_layout_strip.cpp)
target_link_libraries(test_layout_strip PRIVATE qpuforge)
target_compile_options(test_layout_strip PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
if(NOT OpenMP_CXX_FOUND)
  target_compile_options(test_layout_strip PRIVATE -Wno-unknown-pragmas)
endif()
target_compile_definitions(test_layout_strip PRIVATE QPUFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
# Sanitizer builds: CI passes -fsanitize in CMAKE_CXX_FLAGS (there is no project sanitizer option).
# The asan+ubsan (gcc) job times out at 75 min because ctest runs serially; under gcc ASan,
# gate_strip_measure is ~85 s and only repeats the gate's measurement, and gate_ground_strip is
# ~83 s across three chips. In sanitizer builds only: do not register gate_strip_measure, and run
# gate_ground_strip on AF-17 only (CLI arg). The 4 um check still runs. Normal gcc, clang and
# werror builds keep the full three-chip workload; the thresholds do not change.
string(FIND "${CMAKE_CXX_FLAGS}" "-fsanitize" _qpuforge_fsanitize_pos)
if(NOT _qpuforge_fsanitize_pos EQUAL -1)
  add_test(NAME gate_ground_strip COMMAND test_layout_strip strip AF-17)
else()
  add_test(NAME gate_ground_strip COMMAND test_layout_strip strip)
  add_test(NAME gate_strip_measure COMMAND test_layout_strip measure)
  set_tests_properties(gate_strip_measure PROPERTIES LABELS "gate;layout;measure;strip"
                       FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 180)
endif()
set_tests_properties(gate_ground_strip PROPERTIES LABELS "gate;hard;layout;strip"
                     FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 180)

# Fabrication gates (include/qpuforge/fab_gates.hpp, tests/test_fab_gates.cpp). A violation prints "FAIL " and exits 1.
#   fab_gates_mutants   synthetic reference layout passes the LVS plane-ground, strap and flux-reach gates; the mutants
#                       (shared strap, too-far flux short, SQUID on the XY pad / on the shorted flux line) are each
#                       caught. A normal test.
#   gate_lvs_plane      LVS plane-ground rule on the committed AF-17 v1.1 mask: every junction landed island-to-plane and
#                       touching no other island, every qubit / coupler SQUID ground and qubit flux short on plane metal
#   gate_strap_load     strap load / inductance on AF-17: at most 1 return per ground strap, at most 30 pH of series strap
#                       inductance in any return path, no ground without a path to plane metal
#   gate_flux_reach     flux reach on AF-17: every qubit flux line gives Phi0/2 in its SQUID loop with at most 2 mA
#   fab_gates_measure   the AF-17 LVS / strap numbers, printed; passes (it does not gate)
# The AF-17 mask has the scs-bot/fab-readiness geometry and meets all three gates, so they are normal gates: a violation
# prints "FAIL " and exits 1 (FAIL_REGULAR_EXPRESSION "FAIL "), and the test passes on exit 0. Until that geometry they
# were expected failures (PASS_REGULAR_EXPRESSION "GATE_VIOLATION", label expected_fail); the thresholds are unchanged.
# Run:  ctest -L fab   (or -L gate)
add_executable(test_fab_gates tests/test_fab_gates.cpp)
target_link_libraries(test_fab_gates PRIVATE qpuforge)
target_compile_options(test_fab_gates PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
if(NOT OpenMP_CXX_FOUND)
  target_compile_options(test_fab_gates PRIVATE -Wno-unknown-pragmas)
endif()
target_compile_definitions(test_fab_gates PRIVATE QPUFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME fab_gates_mutants COMMAND test_fab_gates mutants)
add_test(NAME gate_lvs_plane COMMAND test_fab_gates lvs)
add_test(NAME gate_strap_load COMMAND test_fab_gates strap)
add_test(NAME gate_flux_reach COMMAND test_fab_gates flux)
add_test(NAME fab_gates_measure COMMAND test_fab_gates measure)
set_tests_properties(fab_gates_mutants PROPERTIES LABELS "fab;layout" FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 300)
set_tests_properties(fab_gates_measure PROPERTIES LABELS "fab;gate;layout;measure" FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 300)
set_tests_properties(gate_lvs_plane gate_strap_load PROPERTIES LABELS "fab;gate;hard;layout"
                     FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 300)
# gate_flux_reach solves the flux coupling of every qubit's line (17 grid solves). On the relieved cells it was
# 78-102 s in the normal CI builds and 450-480 s under ASan + UBSan. The committed cells omit corner_relief_gap_um,
# so they are drawn without that relief. On a3e76ba the gcc sanitizer job passed in 1300 s and the clang sanitizer
# job was still inside the test at 1800 s. The gate itself passes (largest current 0.758 mA, limit 2). 2700 s stays
# inside the 90-minute sanitizer job: the rest of that clang run was about 33 minutes.
set_tests_properties(gate_flux_reach PROPERTIES LABELS "fab;gate;hard;layout" FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 2700)



# Hard control-line gates (tests/test_layout_gates.cpp). These are HARD checks, not relaxed gates.
#   gate_drive_crosstalk  worst drive crosstalk <= 10 % (literal; also fails if kMaxDriveCrosstalk is looser). It
#                         reads the crosstalk solve (line_budget_crosstalk): the drive the representative measure and
#                         data qubits' combined flux/drive lines put on every coupled neighbour.
#   gate_coupler_t1       coupler T1 limit through the coupler's own flux line >= 10x the longest qubit design T1
#                         (kLineT1Margin).
#   gate_lines_measure    the control-line budget once, with its crosstalk solve, printed and written to a fixture
#                         file; this entry passes.
# What the gates read was re-pointed from the XY lines (which the masks no longer have) by the owner's decision of
# 3 Dec 2026; thresholds unchanged. Until the scs-bot corrected geometry lands on every chip, the committed masks fail
# both hard gates on all three chips. When a gate
# check runs to completion and is violated, the program prints "GATE_VIOLATION <gate> <chip> <value>" (and "at_least"
# after a crosstalk that is the worst of those pairs that have one). The
# entries are registered with PASS_REGULAR_EXPRESSION "GATE_VIOLATION" and the label expected_fail, so a
# completed violation is a CTest pass. WILL_FAIL is deliberately not used: a crash or setup failure before
# the gate is evaluated would not print GATE_VIOLATION, so the test fails. When the geometry is fixed, flip
# each to a normal pass-on-exit-0 gate: remove PASS_REGULAR_EXPRESSION and drop expected_fail from the labels.
# The thresholds are not loosened.
# The fill-proof strip gate is already registered above (test_layout_strip, #63) and is not repeated.
# Run:  ctest -L gate   or  ctest -R 'gate_(lines_measure|drive_crosstalk|coupler_t1)'
add_executable(test_layout_gates tests/test_layout_gates.cpp)
target_link_libraries(test_layout_gates PRIVATE qpuforge)
target_compile_options(test_layout_gates PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
if(NOT OpenMP_CXX_FOUND)
  target_compile_options(test_layout_gates PRIVATE -Wno-unknown-pragmas)
endif()
target_compile_definitions(test_layout_gates PRIVATE QPUFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
# Sanitizer builds: CI passes -fsanitize in CMAKE_CXX_FLAGS (there is no project sanitizer option).
# gate_lines_measure is the full three-chip control-line budget (~552 s under gcc ASan). It stays
# disabled under -fsanitize, and so do the two hard gates that read its fixture. A reduced fixture
# (measure-reduced / crosstalk-reduced / coupler_t1-reduced: BF-49 and GF-97, the same mesh and the
# same 10 % / 10x literals) is registered only in sanitizer builds and labelled slow, so the PR
# asan job skips it and sanitizers-nightly runs it. Normal gcc, clang and werror keep the full
# three enabled and do not register the reduced trio. Thresholds do not change.
# The `slow` label from PR #69 is appended to gate_lines_measure below. Regular jobs run
# `ctest -LE smoke`, which still includes `slow`, so the measure runs there. PR sanitizer jobs
# exclude `slow`; sanitizers-nightly includes `slow` and is kept off these tests by DISABLED,
# not by the slow label alone.
string(FIND "${CMAKE_CXX_FLAGS}" "-fsanitize" _qpuforge_fsanitize_lines_pos)
set(QPUFORGE_GATE_LINES ${CMAKE_CURRENT_BINARY_DIR}/gate_lines_measure.txt)
set(_qpuforge_gate_lines_sanitizer FALSE)
if(NOT _qpuforge_fsanitize_lines_pos EQUAL -1)
  set(_qpuforge_gate_lines_sanitizer TRUE)
endif()
# A skipped solve must never read as a met gate. gate_lines_selftest: a budget whose crosstalk or coupler solve did not
# run, and a fixture row with the values it leaves, are refused. gate_lines_unevaluated_*: the two hard gates, run on
# tests/data/gate_lines_unevaluated.txt (what such a budget wrote before this check: crosstalk 0, coupler T1 1e300 on
# each chip), fail on the three rows as a setup failure and print no GATE_VIOLATION. Seconds; no solve.
add_test(NAME gate_lines_selftest COMMAND test_layout_gates selftest)
set_tests_properties(gate_lines_selftest PROPERTIES LABELS "gate;layout" FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 60)
add_test(NAME gate_lines_unevaluated_crosstalk
         COMMAND test_layout_gates crosstalk ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/gate_lines_unevaluated.txt)
add_test(NAME gate_lines_unevaluated_coupler_t1
         COMMAND test_layout_gates coupler_t1 ${CMAKE_CURRENT_SOURCE_DIR}/tests/data/gate_lines_unevaluated.txt)
set_tests_properties(gate_lines_unevaluated_crosstalk gate_lines_unevaluated_coupler_t1 PROPERTIES LABELS "gate;layout"
                     PASS_REGULAR_EXPRESSION "checks passed, 3 failed" FAIL_REGULAR_EXPRESSION "GATE_VIOLATION" TIMEOUT 60)
add_test(NAME gate_lines_measure COMMAND test_layout_gates measure ${QPUFORGE_GATE_LINES})
add_test(NAME gate_drive_crosstalk COMMAND test_layout_gates crosstalk ${QPUFORGE_GATE_LINES})
add_test(NAME gate_coupler_t1 COMMAND test_layout_gates coupler_t1 ${QPUFORGE_GATE_LINES})
# TIMEOUT 3600: the crosstalk solve on every coupled neighbour (16 grid solves per chip) took the three chips to 540 to
# 860 s on the CI runners; the second solve for the charge of the owner's mode adds about half of that.
set_tests_properties(gate_lines_measure PROPERTIES LABELS "gate;layout;measure;lines"
                     FIXTURES_SETUP gate_lines FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 3600)
# PASS_REGULAR_EXPRESSION / expected_fail: temporary, until the scs-bot geometry lands. Not a relaxed gate.
# Flip to a normal pass-on-exit-0 gate (remove PASS_REGULAR_EXPRESSION and drop expected_fail) when the geometry is fixed.
# A completed violation also prints a line starting "expected_fail:" so the status is in the test
# output. tools/expected_fail_summary.py copies that into the CI job log and the step summary:
# ctest --output-on-failure hides passing output, and a green "Passed" must not be read as the
# 10 % / 10x thresholds being met.
# The pass expression asks for the whole completed run, not GATE_VIOLATION alone: the GATE_VIOLATION lines, then the
# expected_fail: line, then the closing "<mode>: N checks passed, M failed" line that main prints last. A crash or a
# sanitizer abort after the first GATE_VIOLATION line therefore fails. (`.` matches across lines in CTest's regex.)
set_tests_properties(gate_drive_crosstalk PROPERTIES LABELS "gate;expected_fail;hard;layout;crosstalk"
                     FIXTURES_REQUIRED gate_lines
                     PASS_REGULAR_EXPRESSION "GATE_VIOLATION drive_crosstalk .*expected_fail:.*crosstalk: [0-9]+ checks passed, [0-9]+ failed"
                     FAIL_REGULAR_EXPRESSION "ERROR: AddressSanitizer|ERROR: LeakSanitizer|runtime error:" TIMEOUT 60)
set_tests_properties(gate_coupler_t1 PROPERTIES LABELS "gate;expected_fail;hard;layout;coupler_t1"
                     FIXTURES_REQUIRED gate_lines
                     PASS_REGULAR_EXPRESSION "GATE_VIOLATION coupler_t1 .*expected_fail:.*coupler_t1: [0-9]+ checks passed, [0-9]+ failed"
                     FAIL_REGULAR_EXPRESSION "ERROR: AddressSanitizer|ERROR: LeakSanitizer|runtime error:" TIMEOUT 60)
if(_qpuforge_gate_lines_sanitizer)
  # The full three-chip measure stays disabled under -fsanitize (too slow for the asan jobs).
  # The reduced fixture below is the sanitizer coverage: same mesh, same 10 % / 10x literals,
  # BF-49 and GF-97 only. It is labelled slow, so the PR asan job (`ctest -LE 'smoke|slow'`)
  # does not run it. sanitizers-nightly runs `ctest -LE smoke` and does.
  # Do not put "smoke" or "slow" in the sanitizer_disabled label: ctest -LE treats labels as
  # regexes, and the regular jobs exclude smoke while still running the full tests.
  set_tests_properties(gate_lines_measure gate_drive_crosstalk gate_coupler_t1 PROPERTIES DISABLED TRUE)
  set_property(TEST gate_lines_measure gate_drive_crosstalk gate_coupler_t1
               APPEND PROPERTY LABELS sanitizer_disabled)

  set(QPUFORGE_GATE_LINES_REDUCED ${CMAKE_CURRENT_BINARY_DIR}/gate_lines_measure_reduced.txt)
  add_test(NAME gate_lines_measure_reduced COMMAND test_layout_gates measure-reduced ${QPUFORGE_GATE_LINES_REDUCED})
  add_test(NAME gate_drive_crosstalk_reduced COMMAND test_layout_gates crosstalk-reduced ${QPUFORGE_GATE_LINES_REDUCED})
  add_test(NAME gate_coupler_t1_reduced COMMAND test_layout_gates coupler_t1-reduced ${QPUFORGE_GATE_LINES_REDUCED})
  # Cost of the reduced measure (BF-49 + GF-97): 173 s in a local Release build, 2 threads,
  # on 14 Dec 2026, which says little about sanitizers. Under ASan + UBSan in CI it took
  # 508.85 s (gcc) and 322.01 s (clang) in dispatch run 49971741871, and 575.16 s (gcc) in the
  # scheduled nightly 51303771084 (23 Dec 2026): about the ~552 s of the full three-chip
  # measure under gcc ASan, so the reduction barely saves time there. TIMEOUT 1800 s.
  set_tests_properties(gate_lines_measure_reduced PROPERTIES LABELS "gate;layout;measure;lines;slow"
                       FIXTURES_SETUP gate_lines_reduced FAIL_REGULAR_EXPRESSION "FAIL " TIMEOUT 1800)
  set_tests_properties(gate_drive_crosstalk_reduced PROPERTIES
                       LABELS "gate;expected_fail;hard;layout;crosstalk;slow"
                       FIXTURES_REQUIRED gate_lines_reduced PASS_REGULAR_EXPRESSION "GATE_VIOLATION" TIMEOUT 60)
  set_tests_properties(gate_coupler_t1_reduced PROPERTIES
                       LABELS "gate;expected_fail;hard;layout;coupler_t1;slow"
                       FIXTURES_REQUIRED gate_lines_reduced PASS_REGULAR_EXPRESSION "GATE_VIOLATION" TIMEOUT 60)
endif()


# Opt-in GPU frame sampler (docs/design/gpu-frame-sampler.md): -DQPUFORGE_GPU=ON. Off by default, so the CPU build, CI
# and every committed result are unaffected. The CUDA library is built by nvcc as a shared library with a plain C
# interface (include/qpuforge/frame_gpu_abi.h), because on Windows nvcc needs MSVC as its host compiler while the rest
# of the project may be built with another compiler. -fmad=false is the device counterpart of -ffp-contract=off.
# run_memory_frame (heralds and impact injection included) and run_surgery_frame then sample on the GPU when
# FrameRunOptions::gpu (or run_surgery_frame's gpu argument) is 1 or the environment has QPUFORGE_FRAME_GPU=1; the
# result is the same bit for bit (CTest gpu_frame_equivalence, gpu_frame_digest). Decoding stays on the CPU.
option(QPUFORGE_GPU "Build the opt-in CUDA frame sampler (needs nvcc)" OFF)
if(QPUFORGE_GPU)
  find_program(QPUFORGE_NVCC nvcc HINTS ENV CUDA_PATH PATH_SUFFIXES bin REQUIRED)
  set(QPUFORGE_CUDA_ARCH "61" CACHE STRING "CUDA compute capability to build for, without the dot (61: Pascal, e.g. GTX 1080)")
  set(QPUFORGE_NVCC_CCBIN "" CACHE PATH "nvcc host compiler (-ccbin); empty: nvcc's default (on Windows the installed MSVC)")
  set(nvcc_flags -O3 -std=c++17 -fmad=false -shared -gencode arch=compute_${QPUFORGE_CUDA_ARCH},code=[sm_${QPUFORGE_CUDA_ARCH},compute_${QPUFORGE_CUDA_ARCH}]
      -I${CMAKE_CURRENT_SOURCE_DIR}/include)
  if(QPUFORGE_NVCC_CCBIN)
    list(APPEND nvcc_flags -ccbin ${QPUFORGE_NVCC_CCBIN})
  endif()
  if(WIN32)
    set(gpu_lib ${CMAKE_CURRENT_BINARY_DIR}/qpuforge_gpu.dll)
    set(gpu_implib ${CMAKE_CURRENT_BINARY_DIR}/qpuforge_gpu.lib)
    # static C runtime, as in nvcc's static cudart: the DLL needs only the NVIDIA driver at run time
    list(APPEND nvcc_flags -Xcompiler /MT)
  else()
    set(gpu_lib ${CMAKE_CURRENT_BINARY_DIR}/libqpuforge_gpu.so)
    set(gpu_implib ${gpu_lib})
    list(APPEND nvcc_flags -Xcompiler -fPIC)
  endif()
  add_custom_command(OUTPUT ${gpu_lib}
    COMMAND ${QPUFORGE_NVCC} ${nvcc_flags} -o ${gpu_lib} ${CMAKE_CURRENT_SOURCE_DIR}/gpu/frame_sampler.cu
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/gpu/frame_sampler.cu ${CMAKE_CURRENT_SOURCE_DIR}/include/qpuforge/frame_gpu_abi.h
    COMMENT "nvcc: CUDA frame sampler (sm_${QPUFORGE_CUDA_ARCH})"
    VERBATIM)
  add_custom_target(qpuforge_gpu_build DEPENDS ${gpu_lib})
  add_library(qpuforge_gpu SHARED IMPORTED)
  set_target_properties(qpuforge_gpu PROPERTIES IMPORTED_LOCATION ${gpu_lib} IMPORTED_IMPLIB ${gpu_implib})
  target_link_libraries(qpuforge INTERFACE qpuforge_gpu)
  target_compile_definitions(qpuforge INTERFACE QPUFORGE_GPU)
  add_executable(test_gpu_frame tests/test_gpu_frame.cpp)
  target_link_libraries(test_gpu_frame PRIVATE qpuforge)
  target_compile_options(test_gpu_frame PRIVATE ${QPUFORGE_COMPILE_OPTIONS})
  target_compile_definitions(test_gpu_frame PRIVATE QPUFORGE_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  # every program links the library, so every program waits for it
  get_property(all_targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
  foreach(t ${all_targets})
    get_target_property(type ${t} TYPE)
    if(type STREQUAL "EXECUTABLE")
      add_dependencies(${t} qpuforge_gpu_build)
    endif()
  endforeach()
  add_test(NAME gpu_frame_equivalence COMMAND test_gpu_frame)
  # the same with a one-entry run list, so that every shot with leakage falls back to the CPU sampler
  add_test(NAME gpu_frame_fallback COMMAND test_gpu_frame)
  set_tests_properties(gpu_frame_fallback PROPERTIES ENVIRONMENT QPUFORGE_FRAME_GPU_RUN_CAP=1)
  set_tests_properties(gpu_frame_equivalence gpu_frame_fallback PROPERTIES LABELS gpu FAIL_REGULAR_EXPRESSION "FAIL "
                       SKIP_REGULAR_EXPRESSION "gpu_frame_equivalence: skipped")
  # the determinism digest (memory with heralds, impacts and veto; surgery) with the frame sampler on the CPU and the GPU
  add_test(NAME gpu_frame_digest COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:test_determinism>
           -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/compare_gpu_digests.cmake)
  set_tests_properties(gpu_frame_digest PROPERTIES LABELS gpu)
endif()

# CI slow-test label. The asan+ubsan jobs on pull_request and push run `ctest -LE slow`
# so PR sanitizer jobs keep their headroom. The scheduled (and workflow_dispatch) nightly
# sanitizer job runs the full set, including these. Threshold: more than about 60 s in the
# main CI gcc job (run 46312271970 on 9b3b54d, 29 Nov 2026). APPEND so existing labels
# (unit, qec, pulse, layout, ...) are kept.
# gate_lines_measure is labelled `slow` (long measure). Under -fsanitize the full three are
# registered but DISABLED and labelled sanitizer_disabled. The reduced fixture is also labelled
# slow and is registered only in sanitizer builds, so regular jobs never see it, the PR asan
# job excludes it, and sanitizers-nightly runs it. Regular jobs run `ctest -LE smoke`, so `slow`
# does not drop the full measure there.
set_property(TEST layout_presets frame_vs_statevector determinism_env surgery_routing
             cz_spectators cz_spectator_ls4 cz_simultaneous_chip pulse_cz determinism surgery_joint surgery_bends
             APPEND PROPERTY LABELS slow)
if(TEST gate_lines_measure)
  set_property(TEST gate_lines_measure APPEND PROPERTY LABELS slow)
endif()
