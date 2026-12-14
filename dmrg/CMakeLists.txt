add_custom_command(
  OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/GitRevision.h
  COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/createGitRevision.pl ${CMAKE_CURRENT_BINARY_DIR}/GitRevision.h
  DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/createGitRevision.pl
  COMMENT "Generating Git Revision File"
  VERBATIM)

if(DMRG_BATCHED_GEMM_TYPE STREQUAL "Plugin")
  add_subdirectory(GPUPlugin)
  set(PLUGIN_SC ON)
endif()

if(DMRG_BATCHED_GEMM_TYPE STREQUAL "Kokkos")
  set(KOKKOS_BATCHED ON)
endif()

add_subdirectory(KronUtil)

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/DMRGConfig.h.in ${CMAKE_CURRENT_BINARY_DIR}/DMRGConfig.h @ONLY)

# DMRG++ as a library so cincuenta can use it
add_library(dmrgpp_utils ProgramGlobals.cpp Provenance.cpp Utils.cpp Su2Related.cpp Qn.cpp Engine/VectorWithOffsets.cpp)
target_sources(dmrgpp_utils PUBLIC ${CMAKE_CURRENT_BINARY_DIR}/GitRevision.h)
target_include_directories(dmrgpp_utils PUBLIC ${CMAKE_CURRENT_BINARY_DIR} ${CMAKE_CURRENT_BINARY_DIR}/GPUPlugin Engine)
target_link_libraries(dmrgpp_utils PUBLIC psimaglite::psimaglite)
if(DMRG_BATCHED_GEMM_TYPE STREQUAL "Plugin")
  target_link_libraries(dmrgpp_utils PUBLIC gpuplugin)
endif()

# DMRG runner
add_library(dmrg_runner Engine/DmrgRunner.cpp)
target_link_libraries(dmrg_runner PUBLIC dmrgpp_utils kronutil)
if(DMRG_BATCHED_GEMM_TYPE STREQUAL "Plugin")
  target_link_libraries(dmrg_runner PUBLIC gpuplugin)
endif()

# Dmrg executable (main executable)
add_executable(dmrg ${instantiationFileList} dmrg.cpp)
target_link_libraries(dmrg dmrg_runner)
target_include_directories(dmrg PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

# Observe executable
add_executable(observe observe.cpp ObserveDriver0.cpp ObserveDriver1.cpp ObserveDriver2.cpp)
target_link_libraries(observe PUBLIC dmrgpp_utils kronutil)

# Toolbox executable
add_executable(toolboxdmrg toolboxdmrg.cpp)
target_link_libraries(toolboxdmrg dmrgpp_utils)

# Many omegas executable
add_executable(omegas manyOmegas.cpp)
target_link_libraries(omegas dmrgpp_utils dmrg_runner)

# Introspect executable
add_executable(introspect introspect.cpp)
target_link_libraries(introspect dmrgpp_utils dmrg_runner)

if(BUILD_TESTING)
  add_subdirectory(Engine/tests)
endif()

if(BUILD_SHARED_LIBS)
  install(TARGETS dmrg_runner dmrgpp_utils LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
endif()
install(TARGETS dmrg observe toolboxdmrg omegas introspect RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# Tests below for all executables

set(PATH_TO_INPUTS ${CMAKE_CURRENT_SOURCE_DIR}/../TestSuite/inputs)
find_program(
  H5DUMP_EXECUTABLE
  NAMES h5dump REQUIRED
  HINTS ${HDF5_DIR}/../../../bin)

if(DMRGPP_USE_MPI)
  function(add_mpi_test name nprocs executable)
    set(_cmd "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${nprocs}")
    list(APPEND _cmd ${MPIEXEC_PREFLAGS})
    list(APPEND _cmd "${executable}")
    list(APPEND _cmd ${MPIEXEC_POSTFLAGS})
    list(APPEND _cmd ${ARGN})
    add_test(NAME ${name} COMMAND ${_cmd})
    set_tests_properties(${name} PROPERTIES LABELS "MPI" PROCESSORS ${nprocs})
  endfunction()

  set(_omegas_mpi_tiny_workdir ${CMAKE_CURRENT_BINARY_DIR}/omegas_mpi_tiny_real)
  find_program(H5LS_EXECUTABLE NAMES h5ls REQUIRED)

  function(add_mpi_hdf5_check name filename depends)
    add_test(NAME ${name} COMMAND ${H5LS_EXECUTABLE} ${filename}/Def/Energies)
    set_tests_properties(${name} PROPERTIES LABELS "MPI" WORKING_DIRECTORY ${_omegas_mpi_tiny_workdir} DEPENDS
                                            ${depends})
  endfunction()

  add_mpi_test(omegas_mpi_dry_run 2 $<TARGET_FILE:omegas> -d -f ${PATH_TO_INPUTS}/inputManyOmegasDryRun.ain)

  file(MAKE_DIRECTORY ${_omegas_mpi_tiny_workdir})

  # Keep the producer/consumer chain explicit so ctest --parallel cannot race it.
  add_test(NAME omegas_mpi_tiny_clean COMMAND ${CMAKE_COMMAND} -E rm -f tinyGs.hd5 tinyOmega0.hd5 tinyOmega1.hd5)
  set_tests_properties(omegas_mpi_tiny_clean PROPERTIES LABELS "MPI" WORKING_DIRECTORY ${_omegas_mpi_tiny_workdir})

  add_test(NAME omegas_mpi_tiny_gs COMMAND $<TARGET_FILE:dmrg> -f ${PATH_TO_INPUTS}/inputManyOmegasTinyGs.ain)
  set_tests_properties(omegas_mpi_tiny_gs PROPERTIES LABELS "MPI" WORKING_DIRECTORY ${_omegas_mpi_tiny_workdir} DEPENDS
                                                     omegas_mpi_tiny_clean)
  add_mpi_hdf5_check(omegas_mpi_tiny_gs_output tinyGs.hd5 omegas_mpi_tiny_gs)

  add_mpi_test(
    omegas_mpi_tiny_real
    2
    $<TARGET_FILE:omegas>
    -f
    ${PATH_TO_INPUTS}/inputManyOmegasTiny.ain
    -O
    tinyOmega)
  set_tests_properties(omegas_mpi_tiny_real PROPERTIES WORKING_DIRECTORY ${_omegas_mpi_tiny_workdir} DEPENDS
                                                       omegas_mpi_tiny_gs_output)

  add_mpi_hdf5_check(omegas_mpi_tiny_omega0_output tinyOmega0.hd5 omegas_mpi_tiny_real)
  add_mpi_hdf5_check(omegas_mpi_tiny_omega1_output tinyOmega1.hd5 omegas_mpi_tiny_real)
endif()

# For introspect
add_test(
  NAME introspect0
  COMMAND sh -c "./introspect -f ${PATH_TO_INPUTS}/input2.ain -H >  ${CMAKE_CURRENT_BINARY_DIR}/introspect_output0.txt")
add_test(NAME introspect0_0 COMMAND diff -q ${PATH_TO_INPUTS}/introspect_ref0.txt
                                    ${CMAKE_CURRENT_BINARY_DIR}/introspect_output0.txt)

# For dmrg main executable

set(_dmrg_version_test_args -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg> -DEXPECTED_VERSION=7.1)
if(DMRGPP_USE_MPI)
  list(APPEND _dmrg_version_test_args -DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}
       -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG} "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
       "-DMPIEXEC_POSTFLAGS=${MPIEXEC_POSTFLAGS}")
endif()
add_test(NAME dmrg_version_output COMMAND ${CMAKE_COMMAND} ${_dmrg_version_test_args} -P
                                          ${CMAKE_SOURCE_DIR}/TestSuite/checkVersionOutput.cmake)

function(add_lowest_eigenvalue_check_test name dependent_name expected output_file)
  set(options SHOULD_FAIL)
  set(one_value_args TOLERANCE)
  set(multivalue_args)
  cmake_parse_arguments(PARSE "${options}" "${one_value_args}" "${multi_value_args}" ${ARGN})

  set(tolerance "2e-05")
  if(PARSE_TOLERANCE)
    set(tolerance "${PARSE_TOLERANCE}")
  endif()

  add_test(NAME ${name} COMMAND $<TARGET_FILE:check_value> "Found lowest eigenvalue=\\s+([.0-9eE+-]+)" "${expected}"
                                "${tolerance}" ${CMAKE_CURRENT_BINARY_DIR}/${output_file})

  set_tests_properties(${name} PROPERTIES DEPENDS ${dependent_name})
  if(PARSE_SHOULD_FAIL)
    set_tests_properties(${name} PROPERTIES WILL_FAIL TRUE)
  endif()
endfunction()

function(add_insitu_gold_check_test name dependent_name output_file observable_label reference_file)
  set(options)
  set(one_value_args TOLERANCE)
  set(multivalue_args)
  cmake_parse_arguments(PARSE "${options}" "${one_value_args}" "${multivalue_args}" ${ARGN})

  if("${PARSE_TOLERANCE}" STREQUAL "")
    message(FATAL_ERROR "add_insitu_gold_check_test(${name}) requires TOLERANCE")
  endif()

  add_test(NAME ${name}
           COMMAND $<TARGET_FILE:checkTextAndNumbers> ${reference_file} ${CMAKE_CURRENT_BINARY_DIR}/${output_file}
                   ${PARSE_TOLERANCE} "--insitu-label=${observable_label}")
  set_tests_properties(${name} PROPERTIES DEPENDS ${dependent_name})
endfunction()

add_test(NAME input2 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input2.ain)
add_lowest_eigenvalue_check_test(output2 input2 -9.51754 runForinput2.cout)

add_test(NAME input2_batchedgemm COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input2_batchedgemm.ain)
add_lowest_eigenvalue_check_test(output2_batchedgemm input2_batched_gemm -9.51754 runForinput2_batchedgemm.cout)

add_test(NAME input4 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input4.ain) # energy -15.9938
add_lowest_eigenvalue_check_test(output4 input4 -15.9938 runForinput4.cout)
add_test(NAME input5 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input5.ain) # energy -15.9938
add_lowest_eigenvalue_check_test(output5 input5 -15.9938 runForinput5.cout)
add_test(NAME input7 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input7.ain) # energy -15.9939
add_lowest_eigenvalue_check_test(output7 input7 -15.9939 runForinput7.cout)

# input8 is too slow (disabled)
# add_test(NAME input8 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input8.ain)
add_test(NAME input10 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input10.ain) # energy -19.6747
add_lowest_eigenvalue_check_test(output10 input10 -19.6747 runForinput10.cout)

# input11 is redundant
# add_test(NAME input11 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input11.ain)
add_test(NAME input12 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input12.ain) # energy 2.23292
add_lowest_eigenvalue_check_test(output12 input12 2.23292 runForinput12.cout)
add_test(NAME input20 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input20.ain) # energy -3.37493
add_lowest_eigenvalue_check_test(output20 input20 -3.37493 runForinput20.cout)
add_test(NAME input21 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input21.ain "<gs|sz|P0>") # none
set_tests_properties(input21 PROPERTIES DEPENDS input20)
add_insitu_gold_check_test(
  output21_sz_P0
  input21
  runForinput21.cout
  "<gs|sz|P0>"
  ${PATH_TO_INPUTS}/input21_sz_P0_ref.txt
  TOLERANCE
  2e-5)
add_test(NAME input22 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input22.ain "<gs|sz|P0>") # none
add_test(NAME input30 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input30.ain) # energy -4.29307
add_lowest_eigenvalue_check_test(output30 input30 -4.29307 runForinput30.cout)
add_test(NAME input31 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input31.ain) # energy -3.37493
# The tolerance 1e6 below acts so that real numbers aren't compared; this is because
# the values aren't unique from run to run due to eigenspaces with dimension greater than one.
# Strings ("words") and integers are still compared.
add_test(NAME input31_kron_dumper COMMAND $<TARGET_FILE:checkTextAndNumbers> ${PATH_TO_INPUTS}/kron_data31_0_ref.txt
                                          ${CMAKE_CURRENT_BINARY_DIR}/kron_data31_0.txt 1e6 "--ignore-line-prefix=##")
set_tests_properties(input31_kron_dumper PROPERTIES DEPENDS input31)
add_lowest_eigenvalue_check_test(output31 input31 -3.37493 runForinput31.cout)
add_test(NAME input32 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input32.ain) # energy -15.9931
add_lowest_eigenvalue_check_test(output32 input32 -15.9931 runForinput32.cout)
add_test(NAME input60 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input60.ain) # energy -21.7473
add_lowest_eigenvalue_check_test(output60 input60 -21.7473 runForinput60.cout)
add_test(NAME input61 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input61.ain) # energy -5.75007
add_lowest_eigenvalue_check_test(output61 input61 -5.75007 runForinput61.cout)
add_test(NAME input62 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input62.ain) # energy -3.73168
add_lowest_eigenvalue_check_test(output62 input62 -3.73168 runForinput62.cout)
add_test(NAME input63 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input63.ain) # none
add_test(NAME input70 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input70.ain) # energy -9.28874
add_lowest_eigenvalue_check_test(output70 input70 -9.28874 runForinput70.cout)
add_test(NAME input71 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input71.ain) # energy -9.74163
add_lowest_eigenvalue_check_test(output71 input71 -9.74163 runForinput71.cout)
add_test(NAME input72 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input72.ain) # energy -4.47214
add_lowest_eigenvalue_check_test(output72 input72 -4.47214 runForinput72.cout)
add_test(NAME input73 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input73.ain) # energy -4.47214
add_lowest_eigenvalue_check_test(output73 input73 -4.47214 runForinput73.cout)
add_test(NAME input74 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input74.ain) # energy -0.707712
add_lowest_eigenvalue_check_test(output74 input74 -0.707712 runForinput74.cout)
add_test(NAME input74_dmrg_version COMMAND ${H5DUMP_EXECUTABLE} -r -d /Def/ApplicationInfo/DmrgVersion
                                           ${CMAKE_CURRENT_BINARY_DIR}/data74.hd5)
set_tests_properties(input74_dmrg_version PROPERTIES DEPENDS input74 PASS_REGULAR_EXPRESSION "\"v7.1\"")
add_test(NAME input75 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input75.ain) # energy -2.80627
add_lowest_eigenvalue_check_test(output75 input75 -2.80627 runForinput75.cout)
add_test(NAME input76 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input76.ain) # energy -0.707712
# input76 is a restart check only; no g.s. computation
set_tests_properties(input76 PROPERTIES FAIL_REGULAR_EXPRESSION "FiniteLoopLengths=")
add_test(NAME input77 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input77.ain) # energy -2.80627
add_lowest_eigenvalue_check_test(output77 input77 -2.80627 runForinput77.cout)
add_test(NAME input78 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input78.ain) # energy -0.707712
# input78 is a restart check only; no g.s. computation
add_test(NAME input80 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input80.ain) # energy -7.37027
add_lowest_eigenvalue_check_test(output80 input80 -7.37027 runForinput80.cout)
add_test(NAME input120 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input120.ain) # energy -9.51754
add_lowest_eigenvalue_check_test(output120 input120 -9.51754 runForinput120.cout)
add_test(
  NAME time_expression_unsynchronized
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg> -DINPUT_FILE=${PATH_TO_INPUTS}/input9120.inp
    "-DEXPECTED_DIAGNOSTIC=BraTime= 0.1 but ketTime= 0" "-DBRAKET=<P1|c|P2>" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)
set_tests_properties(time_expression_unsynchronized PROPERTIES DEPENDS input120)

add_test(NAME input9121 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9121.inp -p 12 "<P1|c|P2>")
set_tests_properties(input9121 PROPERTIES DEPENDS input120)
add_test(NAME output9121_P1cP2 COMMAND sh -c "grep -q '<P1|c|P2>' ${CMAKE_CURRENT_BINARY_DIR}/runForinput9121.cout")
set_tests_properties(output9121_P1cP2 PROPERTIES DEPENDS input9121)

add_test(NAME input121 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input121.ain -p 12 "<gs|P0>") # none
add_test(NAME input122 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input122.ain -p 12 "<gs|P0>,<gs|P1>,<P0|P1>") # none
add_test(NAME input123 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input123.ain -p 12
                               "<gs|P0>,<P0|P1>,<gs|c'|P2>,<gs|c'|P3>,<P2|P3>") # none
set_tests_properties(input123 PROPERTIES DEPENDS input120)
add_test(NAME input124 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input124.ain -p 12 "<P1|nup|P1>") # none
set_tests_properties(input124 PROPERTIES DEPENDS input123)
add_insitu_gold_check_test(
  output124_nup_P1
  input124
  runForinput124.cout
  "<P1|nup|P1>"
  ${PATH_TO_INPUTS}/input124_nup_P1_ref.txt
  TOLERANCE
  2e-5)
add_test(NAME input126 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input126.ain) # energy -19.6759
add_lowest_eigenvalue_check_test(output126 input126 -19.6759 runForinput126.cout)
add_test(NAME input127 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input127.ain -p 12 "<gs|P0>") # none
add_test(NAME input170 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input170.ain) # energy -4.75877
add_lowest_eigenvalue_check_test(output170 input170 -4.75877 runForinput170.cout)
add_test(NAME input172 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input172.ain) # energy -7.0
add_lowest_eigenvalue_check_test(output172 input172 -7.0 runForinput172.cout)
add_test(NAME input250 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input250.ain) # energy -4.39454
add_lowest_eigenvalue_check_test(output250 input250 -4.39454 runForinput250.cout)
add_test(NAME input320 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input320.ain) # energy -18.8982
add_lowest_eigenvalue_check_test(output320 input320 -18.8982 runForinput320.cout)
if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug") # The following tests are expensive to run in Debug mode
  add_test(NAME input340 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input340.ain) # energy -0.0931258
  add_lowest_eigenvalue_check_test(output340 input340 -0.0931258 runForinput340.cout)
  add_test(NAME input341 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input341.ain) # energy -0.093321
  add_lowest_eigenvalue_check_test(output341 input341 -0.093321 runForinput341.cout)
  add_test(NAME input342 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input342.ain) # energy -0.0933211
  add_lowest_eigenvalue_check_test(output342 input342 -0.0933211 runForinput342.cout)
  add_test(NAME input342_batchedgemm COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input342_batchedgemm.ain) # energy -0.0933211
  add_lowest_eigenvalue_check_test(output342_batchedgemm input342_batchedgemm -0.0933211
                                   runForinput342_batchedgemm.cout)
endif()
add_test(NAME input351 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input351.ain) # energy -0.408019
add_lowest_eigenvalue_check_test(output351 input351 -0.408019 runForinput351.cout)
add_test(NAME input355 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input355.ain) # energy -37.03
add_lowest_eigenvalue_check_test(output355 input355 -37.03 runForinput355.cout)
add_test(NAME input356 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input356.ain) # none
add_test(NAME input501 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input501.ain) # energy -6.77334
add_lowest_eigenvalue_check_test(output501 input501 -6.77334 runForinput501.cout)
add_test(NAME input550 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input550.ain) # energy -4.66667
add_lowest_eigenvalue_check_test(output550 input550 -4.66667 runForinput550.cout)
add_test(NAME input1300 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1300.ain) # energy -2.32264
add_lowest_eigenvalue_check_test(output1300 input1300 -2.32264 runForinput1300.cout)
add_test(NAME input1302 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1302.ain) # energy -1.78118
add_lowest_eigenvalue_check_test(output1302 input1302 -1.78118 runForinput1302.cout)
add_test(NAME input1304 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1304.ain) # energy -1.78118
add_lowest_eigenvalue_check_test(output1304 input1304 -1.78118 runForinput1304.cout)
add_test(NAME input1306 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1306.ain) # energy -8.0
add_lowest_eigenvalue_check_test(output1306 input1306 -8.0 runForinput1306.cout)
add_test(NAME input1600 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1600.ain) # energy -9.51746

add_lowest_eigenvalue_check_test(output1600 input1600 -9.51746 runForinput1600.cout TOLERANCE 1e-4)
add_test(NAME input1814 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1814.ain) # energy -6.0
add_lowest_eigenvalue_check_test(output1814 input1814 -6.0 runForinput1814.cout)
add_test(NAME input1815 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1815.ain) # none
add_test(NAME input1817 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1817.ain) # none
# input1818 and 1819 --> too slow (disabled)
# add_test(NAME input1818 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1818.ain)
# add_test(NAME input1819 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input1819.ain)
add_test(NAME input2500 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input2500.ain) # energy -4.1632
add_lowest_eigenvalue_check_test(output2500 input2500 -4.1632 runForinput2500.cout)
add_test(NAME input2510 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input2510.ain) # none
# needs -DUSE_PTHREADS
# add_test(NAME input2700 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input2700.ain)
add_test(NAME input3020 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input3020.ain) # energy -1.44244
add_lowest_eigenvalue_check_test(output3020 input3020 -1.44244 runForinput3020.cout)
add_test(NAME input3021 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input3021.ain "<gs|c'|P2>") # energy -1.44244
add_lowest_eigenvalue_check_test(output3021 input3021 -1.44244 runForinput3021.cout)
add_test(NAME input3100 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input3100.ain) # energy -13.9973
add_lowest_eigenvalue_check_test(output3100 input3100 -13.9973 runForinput3100.cout)
# SDHS will remain disabled for a while
# add_test(NAME input4650 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input4650.ain)
add_test(NAME input4720 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input4720.ain) # energy 34.0013
add_lowest_eigenvalue_check_test(output4720 input4720 34.0013 runForinput4720.cout)
add_test(NAME input6020 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input6020.ain) # energy -2.59474
add_lowest_eigenvalue_check_test(output6020 input6020 -2.59474 runForinput6020.cout)
add_test(NAME input6700 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input6700.ain) # energy -4.17889 we don't check this
add_test(NAME input8900 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input8900.ain "<gs|sz_p|gs>") # none
add_test(NAME input8901 COMMAND $<TARGET_FILE:dmrg> -f ${PATH_TO_INPUTS}/input8901.ain "<gs|sz|gs>") # none
set_tests_properties(input8901 PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/input8901)

set(_ldaggerl_input_text)
file(READ ${PATH_TO_INPUTS}/input8902.ain _ldaggerl_input_text)

string(REPLACE "matrixvectorkron," "" _ldaggerl_default_input "${_ldaggerl_input_text}")
if(_ldaggerl_default_input STREQUAL _ldaggerl_input_text)
  message(FATAL_ERROR "input8902.ain must select matrixvectorkron")
endif()
string(REPLACE "OutputFile=\"data8902\";" "OutputFile=\"data8902_ldaggerl_default\";" _ldaggerl_default_input
               "${_ldaggerl_default_input}")
set(_ldaggerl_default_input_file ${CMAKE_CURRENT_BINARY_DIR}/input8902_ldaggerl_default.ain)
file(WRITE ${_ldaggerl_default_input_file} "${_ldaggerl_default_input}")

string(REPLACE "matrixvectorkron," "matrixvectorstored," _ldaggerl_stored_input "${_ldaggerl_input_text}")
if(_ldaggerl_stored_input STREQUAL _ldaggerl_input_text)
  message(FATAL_ERROR "input8902.ain must select matrixvectorkron")
endif()
string(REPLACE "OutputFile=\"data8902\";" "OutputFile=\"data8902_ldaggerl_stored\";" _ldaggerl_stored_input
               "${_ldaggerl_stored_input}")
set(_ldaggerl_stored_input_file ${CMAKE_CURRENT_BINARY_DIR}/input8902_ldaggerl_stored.ain)
file(WRITE ${_ldaggerl_stored_input_file} "${_ldaggerl_stored_input}")

string(REPLACE "matrixvectorkron," "MatrixVectorOnTheFly," _ldaggerl_onthefly_input "${_ldaggerl_input_text}")
set(_ldaggerl_onthefly_input_file ${CMAKE_CURRENT_BINARY_DIR}/input8902_ldaggerl_onthefly.ain)
file(WRITE ${_ldaggerl_onthefly_input_file} "${_ldaggerl_onthefly_input}")

add_test(NAME input8902 COMMAND $<TARGET_FILE:dmrg> -f ${PATH_TO_INPUTS}/input8902.ain)
add_test(NAME input8903 COMMAND $<TARGET_FILE:dmrg> -f ${PATH_TO_INPUTS}/input8903.ain)
add_test(NAME ldaggerl_default COMMAND $<TARGET_FILE:dmrg> -f ${_ldaggerl_default_input_file})
add_test(NAME ldaggerl_stored COMMAND $<TARGET_FILE:dmrg> -f ${_ldaggerl_stored_input_file})
add_test(
  NAME ldaggerl_kron_vs_stored
  COMMAND
    ${CMAKE_COMMAND} -DCHECK_VALUE_EXECUTABLE=$<TARGET_FILE:check_value>
    -DKRON_OUTPUT_FILE=${CMAKE_CURRENT_BINARY_DIR}/ldaggerl_default/runForinput8902_ldaggerl_default.cout
    -DSTORED_OUTPUT_FILE=${CMAKE_CURRENT_BINARY_DIR}/ldaggerl_stored/runForinput8902_ldaggerl_stored.cout
    -DTOLERANCE=2e-5 -P ${CMAKE_SOURCE_DIR}/TestSuite/checkLdaggerLEquivalence.cmake)
set_tests_properties(ldaggerl_kron_vs_stored PROPERTIES DEPENDS "ldaggerl_default;ldaggerl_stored")

add_test(
  NAME ldaggerl_hermitian_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg> -DINPUT_FILE=${PATH_TO_INPUTS}/input2.ain
    -DEXTRA_OPTION=LdAgGeRl "-DEXPECTED_DIAGNOSTIC=LdaggerL cannot be used with a Hermitian model" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME ldaggerl_onthefly_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg> -DINPUT_FILE=${_ldaggerl_onthefly_input_file}
    "-DEXPECTED_DIAGNOSTIC=LdaggerL is not implemented for MatrixVectorOnTheFly" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(NAME finite_loop_third_entry_valid COMMAND $<TARGET_FILE:dmrg> -f
                                                    ${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryValid.ain)
add_test(NAME finite_loop_third_entry_numeric COMMAND $<TARGET_FILE:dmrg> -f
                                                      ${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryNumeric.ain)

add_test(
  NAME finite_loop_third_entry_mixed_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryMixed.ain
    "-DEXPECTED_DIAGNOSTIC=Bit field already set for this finite loop" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_numeric_duplicate_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryNumericDuplicate.ain
    "-DEXPECTED_DIAGNOSTIC=Bit field already set for this finite loop" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_label_numeric_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryLabelNumeric.ain
    "-DEXPECTED_DIAGNOSTIC=Bit field already set for this finite loop" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_unknown_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryUnknown.ain
    "-DEXPECTED_DIAGNOSTIC=Unknown finite-loop option" -P ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_duplicate_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryDuplicate.ain
    "-DEXPECTED_DIAGNOSTIC=Finite-loop option @save already set" -P ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_fast_slow_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryFastSlow.ain
    "-DEXPECTED_DIAGNOSTIC=Only one bit of bit 1, bit 2, and bit 3 may be set" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_fast_random_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryFastRandom.ain
    "-DEXPECTED_DIAGNOSTIC=Only one bit of bit 1, bit 2, and bit 3 may be set" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

add_test(
  NAME finite_loop_third_entry_onesite_rejected
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg>
    -DINPUT_FILE=${PATH_TO_INPUTS}/inputFiniteLoopThirdEntryOneSite.ain
    "-DEXPECTED_DIAGNOSTIC=A finite loop that wants one site truncation must also want" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)

function(add_wft_parallelism_failure_test name mode)
  add_test(
    NAME ${name}
    COMMAND
      ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg> -DINPUT_GS=${PATH_TO_INPUTS}/input9100.inp
      -DINPUT_WFT=${PATH_TO_INPUTS}/input9102.inp -DMODE=${mode} -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/${name} -P
      ${CMAKE_SOURCE_DIR}/TestSuite/expectWftParallelismFailure.cmake)
endfunction()

add_wft_parallelism_failure_test(wft_blocks_parallel_rejected blocks)
add_wft_parallelism_failure_test(wft_patches_ctor_parallel_rejected patches-ctor)
add_wft_parallelism_failure_test(wft_patches_transform_parallel_rejected patches-transform)
add_wft_parallelism_failure_test(wft_noaccel_parallel_allowed noaccel)

set(_isolated_dmrg_test_names
    input8901
    input8902
    input8903
    ldaggerl_default
    ldaggerl_stored
    ldaggerl_kron_vs_stored
    ldaggerl_hermitian_rejected
    ldaggerl_onthefly_rejected
    finite_loop_third_entry_valid
    finite_loop_third_entry_numeric
    finite_loop_third_entry_mixed_rejected
    finite_loop_third_entry_numeric_duplicate_rejected
    finite_loop_third_entry_label_numeric_rejected
    finite_loop_third_entry_unknown_rejected
    finite_loop_third_entry_duplicate_rejected
    finite_loop_third_entry_fast_slow_rejected
    finite_loop_third_entry_fast_random_rejected
    finite_loop_third_entry_onesite_rejected)

foreach(test_name IN LISTS _isolated_dmrg_test_names)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test_name})
  set_tests_properties(${test_name} PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${test_name})
endforeach()

add_test(NAME input9000 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9000.ain) # energy -0.472136
add_test(NAME input9001 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9001.ain "<P0|n|P0>"
)# in-situ 1 (1.010966,0.000000) 0.500000 <P0|n|P0> (1.000000,0.000000)

# U=0->U=2 quench unit tests using TargetingExpression + TimeEvolve P.last syntax
# input9100: GS of H_i (U=0); energy = -sqrt(5) for uniform hopping 0.5
add_test(NAME input9100 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9100.inp) # energy -2.23607
add_lowest_eigenvalue_check_test(output9100 input9100 -2.23607 runForinput9100.cout)
add_test(NAME input9100_targeting_id COMMAND ${H5DUMP_EXECUTABLE} -r -d /Def/FinalPsi/Provenance/TargetingId
                                             ${CMAKE_CURRENT_BINARY_DIR}/data9100.hd5)
set_tests_properties(input9100_targeting_id PROPERTIES DEPENDS input9100 PASS_REGULAR_EXPRESSION "GroundState")
# input9102: TargetingExpression restart from 9100, computes P0 = c'[0]*|GS_i>
add_test(NAME input9102 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9102.inp)
set_tests_properties(input9102 PROPERTIES DEPENDS input9100 FAIL_REGULAR_EXPRESSION
                                          "Group Def/FinalPsi/TimeSerializer/ was not found")

file(READ ${PATH_TO_INPUTS}/input9103.inp _incompatible_targeting_restart_input)
set_property(
  DIRECTORY
  APPEND
  PROPERTY CMAKE_CONFIGURE_DEPENDS ${PATH_TO_INPUTS}/input9103.inp)
set(_incompatible_targeting_restart_input_original "${_incompatible_targeting_restart_input}")
string(REPLACE "SolverOptions=twositedmrg,geometryallinsystem,TargetingExpression,restart,usecomplex;"
               "SolverOptions=twositedmrg,geometryallinsystem,GroundStateTargeting,restart,usecomplex;"
               _incompatible_targeting_restart_input "${_incompatible_targeting_restart_input}")
if(_incompatible_targeting_restart_input STREQUAL _incompatible_targeting_restart_input_original)
  message(FATAL_ERROR "input9103.inp must select TargetingExpression")
endif()
set(_incompatible_targeting_restart_input_original "${_incompatible_targeting_restart_input}")
string(REPLACE "OutputFile=data9103;" "OutputFile=data9103_incompatible;" _incompatible_targeting_restart_input
               "${_incompatible_targeting_restart_input}")
if(_incompatible_targeting_restart_input STREQUAL _incompatible_targeting_restart_input_original)
  message(FATAL_ERROR "input9103.inp must write data9103")
endif()
set(_incompatible_targeting_restart_input_file ${CMAKE_CURRENT_BINARY_DIR}/input9103_incompatible_targeting_restart.inp)
file(WRITE ${_incompatible_targeting_restart_input_file} "${_incompatible_targeting_restart_input}")
add_test(
  NAME incompatible_targeting_restart
  COMMAND
    ${CMAKE_COMMAND} -DDMRG_EXECUTABLE=$<TARGET_FILE:dmrg> -DINPUT_FILE=${_incompatible_targeting_restart_input_file}
    "-DEXPECTED_DIAGNOSTIC=Incompatible targeting restart: source Expression, destination GroundState" -P
    ${CMAKE_SOURCE_DIR}/TestSuite/expectFailure.cmake)
set_tests_properties(incompatible_targeting_restart PROPERTIES DEPENDS input9102)
# input9103: tDMRG under H_f, measures <P2|c|P1> and consecutive overlap <P2.last|P2>
add_test(NAME input9103 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9103.inp "<P2|c|P1>,<P2.last|P2>")
set_tests_properties(input9103 PROPERTIES DEPENDS input9102)
add_test(NAME output9103_P2cP1 COMMAND sh -c "grep -q '<P2|c|P1>' ${CMAKE_CURRENT_BINARY_DIR}/runForinput9103.cout")
set_tests_properties(output9103_P2cP1 PROPERTIES DEPENDS input9103)
add_test(NAME output9103_P2lastP2 COMMAND sh -c
                                          "grep -q '<P2.last|P2>' ${CMAKE_CURRENT_BINARY_DIR}/runForinput9103.cout")
set_tests_properties(output9103_P2lastP2 PROPERTIES DEPENDS input9103)

# input9104: restart from 9103 and permute distinct nonzero P-vector times
add_test(NAME input9104 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9104.inp)
set_tests_properties(input9104 PROPERTIES DEPENDS input9103)
add_test(NAME output9104_pvector_times
         COMMAND $<TARGET_FILE:check_hdf5_vector> ${CMAKE_CURRENT_BINARY_DIR}/data9104.hd5
                 FinalPsi/TimeSerializer/PvectorTimes/Values 1e-12 0.7 0.625 0.6)
set_tests_properties(output9104_pvector_times PROPERTIES DEPENDS input9104)

add_test(NAME check_hdf5_vector_missing_dataset
         COMMAND $<TARGET_FILE:check_hdf5_vector> ${CMAKE_CURRENT_BINARY_DIR}/data9104.hd5
                 FinalPsi/TimeSerializer/PvectorTimes/Missing 1e-12 0.7 0.625 0.6)
set_tests_properties(check_hdf5_vector_missing_dataset PROPERTIES DEPENDS input9104 WILL_FAIL TRUE)
add_test(NAME check_hdf5_vector_wrong_length
         COMMAND $<TARGET_FILE:check_hdf5_vector> ${CMAKE_CURRENT_BINARY_DIR}/data9104.hd5
                 FinalPsi/TimeSerializer/PvectorTimes/Values 1e-12 0.7 0.625)
set_tests_properties(check_hdf5_vector_wrong_length PROPERTIES DEPENDS input9104 WILL_FAIL TRUE)
add_test(NAME check_hdf5_vector_wrong_value
         COMMAND $<TARGET_FILE:check_hdf5_vector> ${CMAKE_CURRENT_BINARY_DIR}/data9104.hd5
                 FinalPsi/TimeSerializer/PvectorTimes/Values 1e-12 0.7 0.625 0.5)
set_tests_properties(check_hdf5_vector_wrong_value PROPERTIES DEPENDS input9104 WILL_FAIL TRUE)

# input9105: verify negative mappings stay at zero and duplicate mappings copy time
add_test(NAME input9105 COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9105.inp)
set_tests_properties(input9105 PROPERTIES DEPENDS input9103)
add_test(NAME output9105_pvector_times
         COMMAND $<TARGET_FILE:check_hdf5_vector> ${CMAKE_CURRENT_BINARY_DIR}/data9105.hd5
                 FinalPsi/TimeSerializer/PvectorTimes/Values 1e-12 0.7 0.0 0.7)
set_tests_properties(output9105_pvector_times PROPERTIES DEPENDS input9105)

add_test(
  NAME input9106
  COMMAND ./dmrg -f ${PATH_TO_INPUTS}/input9106.inp
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(input9106 PROPERTIES DEPENDS input9103)

add_test(NAME output9106_direct_pvector_time
         COMMAND $<TARGET_FILE:check_hdf5_vector> ${CMAKE_CURRENT_BINARY_DIR}/data9106.hd5
                 FinalPsi/TimeSerializer/PvectorTimes/Values 1e-12 0.625 0.625 0.6)
set_tests_properties(output9106_direct_pvector_time PROPERTIES DEPENDS input9106)

# Tests for the observe executable
add_test(NAME observe0002 COMMAND ./observe -l "+r" -f ${PATH_TO_INPUTS}/input2.ain
                                  "<gs|c';c|gs>,<gs|2.0*sz;2.0*sz|gs>,<gs|n;n|gs>")
set_tests_properties(observe0002 PROPERTIES DEPENDS input2)
add_test(NAME observe0002_1 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/../scripts/correlations2.pl
                                    ${CMAKE_CURRENT_BINARY_DIR}/runForobserveinput2.cout)
set_tests_properties(observe0002_1 PROPERTIES DEPENDS observe0002)

add_test(NAME observe20 COMMAND ./observe -l "+r" -f ${PATH_TO_INPUTS}/input20.ain "<gs|sz;sz|gs>,<gs|splus;sminus|gs>")
set_tests_properties(observe20 PROPERTIES DEPENDS input20)
add_test(NAME observe20_1 COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/../scripts/correlations2.pl
                                  ${CMAKE_CURRENT_BINARY_DIR}/runForobserveinput20.cout)
set_tests_properties(observe20_1 PROPERTIES DEPENDS observe20)
