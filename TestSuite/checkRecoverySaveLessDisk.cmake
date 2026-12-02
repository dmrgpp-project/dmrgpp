if(NOT DEFINED RECOVERY_FILE OR RECOVERY_FILE STREQUAL "")
  message(FATAL_ERROR "RECOVERY_FILE is required")
endif()

if(NOT DEFINED H5DUMP_EXECUTABLE OR H5DUMP_EXECUTABLE STREQUAL "")
  message(FATAL_ERROR "H5DUMP_EXECUTABLE is required")
endif()

function(require_hdf5_path path)
  execute_process(
    COMMAND "${H5DUMP_EXECUTABLE}" -H -d "/Def/${path}" "${RECOVERY_FILE}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error)
  if(result EQUAL 0)
    return()
  endif()

  execute_process(
    COMMAND "${H5DUMP_EXECUTABLE}" -H -g "/Def/${path}" "${RECOVERY_FILE}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Missing required HDF5 path Def/${path}: ${error}")
  endif()
endfunction()

function(forbid_hdf5_path path)
  execute_process(
    COMMAND "${H5DUMP_EXECUTABLE}" -H -d "/Def/${path}" "${RECOVERY_FILE}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error)
  if(result EQUAL 0)
    message(FATAL_ERROR "Unexpected HDF5 path Def/${path} is present")
  endif()

  execute_process(
    COMMAND "${H5DUMP_EXECUTABLE}" -H -g "/Def/${path}" "${RECOVERY_FILE}"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error)
  if(result EQUAL 0)
    message(FATAL_ERROR "Unexpected HDF5 path Def/${path} is present")
  endif()
endfunction()

foreach(
  path
  PARAMETERS/opOnSiteThreshold
  CHKPOINTSYSTEM
  CHKPOINTENVIRON
  DiskStacksystem
  DiskStackenviron
  Energies
  FinalPsi
  IsComplex
  LastLoopSign
  Wft
  modalStruct)
  require_hdf5_path("${path}")
endforeach()

foreach(path InputBase64Encoded Recovery PARAMETERS/finiteLoop FinalPsi/TimeSerializer/targetVector2)
  forbid_hdf5_path("${path}")
endforeach()

execute_process(
  COMMAND "${H5DUMP_EXECUTABLE}" -d /Def/FinalPsi/TimeSerializer/TNUMBEROFVECTORS "${RECOVERY_FILE}"
  RESULT_VARIABLE result
  OUTPUT_VARIABLE output
  ERROR_VARIABLE error)
if(NOT result EQUAL 0 OR NOT output MATCHES "\\(0\\): 2")
  message(FATAL_ERROR "FinalPsi/TimeSerializer/TNUMBEROFVECTORS must contain 2: ${error}${output}")
endif()

execute_process(
  COMMAND "${H5DUMP_EXECUTABLE}" -H -d /Def/FinalPsi/TimeSerializer/PvectorTimes/Values "${RECOVERY_FILE}"
  RESULT_VARIABLE result
  OUTPUT_VARIABLE output
  ERROR_VARIABLE error)
if(NOT result EQUAL 0 OR NOT output MATCHES "DATASPACE  SIMPLE { \\( 2 \\) / \\( 2 \\) }")
  message(FATAL_ERROR "FinalPsi/TimeSerializer/PvectorTimes/Values must contain exactly two values: ${error}${output}")
endif()
