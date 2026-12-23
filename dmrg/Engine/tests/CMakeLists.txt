add_executable(test_LastKrylovSlots test_LastKrylovSlots.cpp)
target_link_libraries(test_LastKrylovSlots PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_LastKrylovSlots PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_LastKrylovSlots)

add_executable(test_LanczosIncrementalStorage test_LanczosIncrementalStorage.cpp)
target_link_libraries(test_LanczosIncrementalStorage PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_LanczosIncrementalStorage PRIVATE ${CMAKE_BINARY_DIR}/dmrg
                                                                  ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_LanczosIncrementalStorage)

add_executable(test_ProcOmegas test_ProcOmegas.cpp)
target_link_libraries(test_ProcOmegas PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_ProcOmegas PRIVATE ${CMAKE_BINARY_DIR}/dmrg ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_ProcOmegas)

add_executable(test_Pvector test_Pvector.cpp)
target_link_libraries(test_Pvector PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_Pvector PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_Pvector)

add_executable(test_GroupOfOneTimeEvolutions test_GroupOfOneTimeEvolutions.cpp)
target_link_libraries(test_GroupOfOneTimeEvolutions PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_GroupOfOneTimeEvolutions PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_GroupOfOneTimeEvolutions)

add_executable(test_OneTimeEvolution test_OneTimeEvolution.cpp)
target_link_libraries(test_OneTimeEvolution PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_OneTimeEvolution PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_OneTimeEvolution)

add_executable(test_TimeSerializer test_TimeSerializer.cpp)
target_link_libraries(test_TimeSerializer PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_TimeSerializer PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_TimeSerializer)

add_executable(testVectorWithOffsets testVectorWithOffsets.cpp)
target_link_libraries(testVectorWithOffsets PRIVATE Catch2::Catch2WithMain dmrgpp_utils psimaglite)
target_include_directories(testVectorWithOffsets PRIVATE ${CMAKE_SOURCE_DIR}/dmrg ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(testVectorWithOffsets)

add_executable(test_PermutationParity test_PermutationParity.cpp)
target_link_libraries(test_PermutationParity PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_PermutationParity PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_PermutationParity)

add_executable(test_WftParallelismPolicy test_WftParallelismPolicy.cpp)
target_link_libraries(test_WftParallelismPolicy PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_WftParallelismPolicy PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_WftParallelismPolicy)

# BatchedGemm test
add_executable(test_BatchedGemm test_BatchedGemm.cpp)
target_link_libraries(test_BatchedGemm PRIVATE Catch2::Catch2WithMain dmrgpp_utils psimaglite)
if(PLUGIN_SC)
  target_link_libraries(test_BatchedGemm PRIVATE gpuplugin)
endif()
target_include_directories(test_BatchedGemm PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine
                                                    ${CMAKE_SOURCE_DIR}/dmrg/Engine/MatrixVectorKron)
catch_discover_tests(test_BatchedGemm)

add_executable(test_MatrixVectorStored test_MatrixVectorStored.cpp)
target_link_libraries(test_MatrixVectorStored PRIVATE Catch2::Catch2WithMain dmrgpp_utils psimaglite)
target_include_directories(test_MatrixVectorStored PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_MatrixVectorStored)

add_executable(test_KronConnections test_KronConnections.cpp)
target_link_libraries(test_KronConnections PRIVATE Catch2::Catch2WithMain dmrgpp_utils kronutil psimaglite)
target_include_directories(test_KronConnections PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine
                                                        ${CMAKE_SOURCE_DIR}/dmrg/Engine/MatrixVectorKron)
catch_discover_tests(test_KronConnections)

add_executable(test_GsExpression test_GsExpression.cpp)
target_link_libraries(test_GsExpression PRIVATE Catch2::Catch2WithMain psimaglite)
target_include_directories(test_GsExpression PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine)
catch_discover_tests(test_GsExpression)

add_executable(bench_BatchedGemm bench_BatchedGemm.cpp)
target_link_libraries(bench_BatchedGemm PRIVATE dmrgpp_utils psimaglite)
target_include_directories(bench_BatchedGemm PRIVATE ${CMAKE_SOURCE_DIR}/dmrg/Engine
                                                     ${CMAKE_SOURCE_DIR}/dmrg/Engine/MatrixVectorKron)
