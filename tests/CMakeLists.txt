# CMake configuration for monofonIC regression tests

# Find Python3 for the comparison script
find_package(Python3 COMPONENTS Interpreter REQUIRED)

# Check that h5py is available
execute_process(
    COMMAND ${Python3_EXECUTABLE} -c "import h5py"
    RESULT_VARIABLE H5PY_CHECK
    OUTPUT_QUIET
    ERROR_QUIET
)

# Check that numpy is available
execute_process(
    COMMAND ${Python3_EXECUTABLE} -c "import numpy"
    RESULT_VARIABLE NUMPY_CHECK
    OUTPUT_QUIET
    ERROR_QUIET
)

if(NOT H5PY_CHECK EQUAL 0 OR NOT NUMPY_CHECK EQUAL 0)
    if(NOT H5PY_CHECK EQUAL 0)
        message(WARNING "Python h5py module not found. Tests will be registered but may fail.")
    endif()
    if(NOT NUMPY_CHECK EQUAL 0)
        message(WARNING "Python numpy module not found. Tests will be registered but may fail.")
    endif()
    message(WARNING "Install missing dependencies with: pip3 install h5py numpy")
    message(WARNING "Or with system package manager: brew install py3-h5py py3-numpy (macOS)")
endif()

# Set paths
set(TEST_CONFIG_DIR "${CMAKE_CURRENT_SOURCE_DIR}/configs")
set(TEST_REFERENCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/references")
set(TEST_SCRIPT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/scripts")
set(COMPARE_SCRIPT "${TEST_SCRIPT_DIR}/compare_hdf5.py")

# The references are written by a double precision build. A single precision build is compared to them
# with the single precision tolerance of compare_hdf5.py.
if(CODE_PRECISION STREQUAL "FLOAT")
    set(COMPARE_ARGS "--single-precision")
else()
    set(COMPARE_ARGS "")
endif()

# Helper function to add a regression test
# Usage: add_regression_test(<test_name> <config_file> <output_file>)
function(add_regression_test TEST_NAME CONFIG_FILE OUTPUT_FILE)
    set(CONFIG_PATH "${TEST_CONFIG_DIR}/${CONFIG_FILE}")
    set(REFERENCE_PATH "${TEST_REFERENCE_DIR}/${OUTPUT_FILE}")
    set(OUTPUT_PATH "${CMAKE_CURRENT_BINARY_DIR}/${OUTPUT_FILE}")

    # Add test that runs monofonIC and compares output
    add_test(
        NAME ${TEST_NAME}
        COMMAND ${CMAKE_COMMAND} -E env
            ${CMAKE_COMMAND}
            -DMONOFONIC_EXECUTABLE=$<TARGET_FILE:monofonIC>
            -DCONFIG_FILE=${CONFIG_PATH}
            -DOUTPUT_FILE=${OUTPUT_PATH}
            -DREFERENCE_FILE=${REFERENCE_PATH}
            -DCOMPARE_SCRIPT=${COMPARE_SCRIPT}
            -DCOMPARE_ARGS=${COMPARE_ARGS}
            -DPYTHON_EXECUTABLE=${Python3_EXECUTABLE}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/run_test.cmake
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )

    # Set test properties
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 300  # 5 minute timeout
        LABELS "regression"
    )

    # Check if reference file exists
    if(NOT EXISTS ${REFERENCE_PATH})
        set_tests_properties(${TEST_NAME} PROPERTIES
            DISABLED TRUE
        )
        message(STATUS "Test ${TEST_NAME}: Reference file not found - test will be disabled")
        message(STATUS "  Generate references with: cd build/tests && bash ${TEST_SCRIPT_DIR}/generate_references.sh")
    else()
        message(STATUS "Test ${TEST_NAME}: Registered")
    endif()
endfunction()

function(add_plane_wave_test TEST_NAME CONFIG_FILE DIAG_FILENAME OUTPUT_FILENAME CHECK_SCRIPT)
    set(CONFIG_SOURCE "${TEST_CONFIG_DIR}/${CONFIG_FILE}")
    set(CONFIG_BINARY "${CMAKE_CURRENT_BINARY_DIR}/${CONFIG_FILE}")
    configure_file(${CONFIG_SOURCE} ${CONFIG_BINARY} COPYONLY)

    get_filename_component(CONFIG_DIR "${CONFIG_BINARY}" DIRECTORY)
    get_filename_component(CONFIG_NAME_WE "${CONFIG_BINARY}" NAME_WE)
    set(CONFIG_BASENAME "${CONFIG_DIR}/${CONFIG_NAME_WE}")

    set(DIAG_PATH "${CONFIG_BASENAME}_${DIAG_FILENAME}")
    set(OUTPUT_PATH "${CMAKE_CURRENT_BINARY_DIR}/${OUTPUT_FILENAME}")
    set(CHECK_SCRIPT_PATH "${TEST_SCRIPT_DIR}/${CHECK_SCRIPT}")

    add_test(
        NAME ${TEST_NAME}
        COMMAND ${CMAKE_COMMAND}
            -DMONOFONIC_EXECUTABLE=$<TARGET_FILE:monofonIC>
            -DCONFIG_FILE=${CONFIG_BINARY}
            -DOUTPUT_FILE=${OUTPUT_PATH}
            -DDIAG_FILE=${DIAG_PATH}
            -DCHECK_SCRIPT=${CHECK_SCRIPT_PATH}
            -DPYTHON_EXECUTABLE=${Python3_EXECUTABLE}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/run_plane_wave_test.cmake
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )

    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 300
        LABELS "regression;plane-wave"
    )

    message(STATUS "Test ${TEST_NAME}: Registered")
endfunction()

# Register the 6 regression tests
add_regression_test(
    test_1lpt_sc_generic
    test_1lpt_sc_generic.conf
    test_1lpt_sc_generic.hdf5
)

add_regression_test(
    test_2lpt_sc_gadget
    test_2lpt_sc_gadget.conf
    test_2lpt_sc_gadget.hdf5
)

add_regression_test(
    test_3lpt_bcc_swift
    test_3lpt_bcc_swift.conf
    test_3lpt_bcc_swift.hdf5
)

add_regression_test(
    test_2lpt_baryons_generic
    test_2lpt_baryons_generic.conf
    test_2lpt_baryons_generic.hdf5
)

add_regression_test(
    test_2lpt_baryons_vrel_gadget
    test_2lpt_baryons_vrel_gadget.conf
    test_2lpt_baryons_vrel_gadget.hdf5
)

add_regression_test(
    test_2lpt_baryons_swift
    test_2lpt_baryons_swift.conf
    test_2lpt_baryons_swift.hdf5
)

# all 2LPT/3LPT potentials and densities (testing mode 'potentials_and_densities')
add_regression_test(
    test_lpt_terms
    test_lpt_terms.conf
    test_lpt_terms.hdf5
)

add_plane_wave_test(
    test_plane_wave_model1
    test_plane_wave_model1.conf
    plane_wave_model1_diag.hdf5
    plane_wave_model1_output.hdf5
    test_plane_wave_model1.py
)

add_plane_wave_test(
    test_plane_wave_model2
    test_plane_wave_model2.conf
    plane_wave_model2_diag.hdf5
    plane_wave_model2_output.hdf5
    test_plane_wave_model2.py
)

add_plane_wave_test(
    test_plane_wave_model3
    test_plane_wave_model3.conf
    plane_wave_model3_diag.hdf5
    plane_wave_model3_output.hdf5
    test_plane_wave_model3.py
)

# plane waves at wave numbers whose pair products are not resolved by the grid: checks that
# phi(3a) is the truncation of the analytical solution (single dealiased triple product).
# The naive convolver aliases these modes by design.
if(CONVOLVER_TYPE STREQUAL "ORSZAG")
    add_plane_wave_test(
        test_plane_wave_model3_highk
        test_plane_wave_model3_highk.conf
        plane_wave_model3_highk_diag.hdf5
        plane_wave_model3_highk_output.hdf5
        test_plane_wave_model3_highk.py
    )
endif()

# white noise written with WhiteNoiseOnly and read back with generator = FILE (on 2 tasks with MPI):
# must reproduce the reference of test_1lpt_sc_generic, and generating the noise directly with
# DoFixing and DoInversion
if(MPI_CXX_FOUND)
    set(WNFILE_USE_MPI ON)
else()
    set(WNFILE_USE_MPI OFF)
endif()
add_test(
    NAME test_white_noise_file
    COMMAND bash ${TEST_SCRIPT_DIR}/test_white_noise_file.sh
            $<TARGET_FILE:monofonIC>
            ${TEST_CONFIG_DIR}/test_1lpt_sc_generic.conf
            ${TEST_REFERENCE_DIR}/test_1lpt_sc_generic.hdf5
            ${COMPARE_SCRIPT}
            ${Python3_EXECUTABLE}
            ${WNFILE_USE_MPI}
            ${COMPARE_ARGS}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(test_white_noise_file PROPERTIES
    TIMEOUT 300
    LABELS "regression"
)
message(STATUS "Test test_white_noise_file: Registered")

# Add a test to verify the comparison script itself works
add_test(
    NAME compare_script_help
    COMMAND ${Python3_EXECUTABLE} ${COMPARE_SCRIPT} --help
)
set_tests_properties(compare_script_help PROPERTIES
    TIMEOUT 10
    LABELS "sanity"
)

#########################################################################################
# MPI consistency tests
#########################################################################################

# Check if MPI is available (same check as main CMakeLists.txt)
if(MPI_CXX_FOUND)
    set(MPI_TEST_SCRIPT "${TEST_SCRIPT_DIR}/test_mpi_consistency.sh")
    set(MPI_TEST_CONFIG "${TEST_CONFIG_DIR}/test_2lpt_mpi.conf")

    # Add MPI consistency test
    add_test(
        NAME test_mpi_consistency
        COMMAND bash ${MPI_TEST_SCRIPT}
                $<TARGET_FILE:monofonIC>
                ${MPI_TEST_CONFIG}
                ${COMPARE_SCRIPT}
                ${Python3_EXECUTABLE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )

    set_tests_properties(test_mpi_consistency PROPERTIES
        TIMEOUT 600  # 10 minute timeout (runs multiple times)
        LABELS "mpi;regression"
    )

    message(STATUS "Test test_mpi_consistency: Registered (tests with 1, 2, and 4 MPI tasks)")

    # same with 3LPT: the third-order velocity factors (incl. the transverse term) must agree on all tasks
    add_test(
        NAME test_mpi_consistency_3lpt
        COMMAND bash ${MPI_TEST_SCRIPT}
                $<TARGET_FILE:monofonIC>
                ${TEST_CONFIG_DIR}/test_3lpt_mpi.conf
                ${COMPARE_SCRIPT}
                ${Python3_EXECUTABLE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(test_mpi_consistency_3lpt PROPERTIES
        TIMEOUT 600
        LABELS "mpi;regression"
    )
    message(STATUS "Test test_mpi_consistency_3lpt: Registered (tests with 1, 2, and 4 MPI tasks)")

    # PANPHASIA with an old descriptor (Panph1), white noise only
    add_test(
        NAME test_mpi_consistency_panphasia
        COMMAND bash ${MPI_TEST_SCRIPT}
                $<TARGET_FILE:monofonIC>
                ${TEST_CONFIG_DIR}/test_panphasia_mpi.conf
                ${COMPARE_SCRIPT}
                ${Python3_EXECUTABLE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(test_mpi_consistency_panphasia PROPERTIES
        TIMEOUT 600
        LABELS "mpi;regression"
    )
    message(STATUS "Test test_mpi_consistency_panphasia: Registered (tests with 1, 2, and 4 MPI tasks)")
else()
    message(STATUS "Test test_mpi_consistency: Skipped (MPI not available)")
endif()

#########################################################################################
# Convolution (dealiasing) unit test: all BaseConvolver entry points vs. brute force
#########################################################################################

add_executable(test_convolver
    ${CMAKE_CURRENT_SOURCE_DIR}/test_convolver.cc
    ${PROJECT_SOURCE_DIR}/src/grid_fft.cc
    ${PROJECT_SOURCE_DIR}/src/logger.cc
)
# same libraries, definitions and include paths as the main executable
foreach(PROP LINK_LIBRARIES LINK_OPTIONS COMPILE_DEFINITIONS INCLUDE_DIRECTORIES)
    get_target_property(PROP_VALUE ${PRGNAME} ${PROP})
    if(PROP_VALUE)
        set_property(TARGET test_convolver PROPERTY ${PROP} ${PROP_VALUE})
    endif()
endforeach()

foreach(NGRID 8 12)
    add_test(NAME test_convolver_N${NGRID} COMMAND $<TARGET_FILE:test_convolver> ${NGRID})
    set_tests_properties(test_convolver_N${NGRID} PROPERTIES TIMEOUT 120 LABELS "convolver")
endforeach()

if(MPI_CXX_FOUND)
    # uneven slab decompositions, incl. tasks without local k-space planes (N=8 on 6 tasks)
    foreach(NGRID_NP "8;2" "8;6" "12;5")
        list(GET NGRID_NP 0 NGRID)
        list(GET NGRID_NP 1 NP)
        add_test(NAME test_convolver_N${NGRID}_np${NP}
                 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${NP} --oversubscribe $<TARGET_FILE:test_convolver> ${NGRID})
        set_tests_properties(test_convolver_N${NGRID}_np${NP} PROPERTIES TIMEOUT 120 LABELS "convolver;mpi")
    endforeach()
endif()

#########################################################################################
# Transfer function regression tests
#########################################################################################

# Build test_transfer_functions executable
# Include all source files except main.cc
file(GLOB TEST_TRANSFER_SOURCES
    ${PROJECT_SOURCE_DIR}/src/*.cc
)
list(FILTER TEST_TRANSFER_SOURCES EXCLUDE REGEX ".*main\\.cc$")

# Get plugin files - only transfer function and random plugins (exclude output plugins)
file(GLOB TEST_TRANSFER_PLUGINS
    ${PROJECT_SOURCE_DIR}/src/plugins/transfer_*.cc
    ${PROJECT_SOURCE_DIR}/src/plugins/random_*.cc
)

# Add the test executable (no version.cc needed since we exclude output plugins)
add_executable(test_transfer_functions
    ${CMAKE_CURRENT_SOURCE_DIR}/test_transfer_functions.cc
    ${TEST_TRANSFER_SOURCES}
    ${TEST_TRANSFER_PLUGINS}
)

# Add PANPHASIA sources if enabled (same as main executable)
if(ENABLE_PANPHASIA)
    if(ENABLE_MPI)
        target_sources(test_transfer_functions PRIVATE
            ${PROJECT_SOURCE_DIR}/external/panphasia/panphasia_routines.f
            ${PROJECT_SOURCE_DIR}/external/panphasia/generic_lecuyer.f90
            ${PROJECT_SOURCE_DIR}/external/panphasia_ho/high_order_panphasia_routines.c
            ${PROJECT_SOURCE_DIR}/external/panphasia_ho/pan_mpi_routines.c
            ${PROJECT_SOURCE_DIR}/external/panphasia_ho/uniform_rand_threefry4x64.c
        )
    endif()
endif()

# C++ standard and compile options are inherited from parent CMakeLists.txt

# Include directories
target_include_directories(test_transfer_functions PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/external
)

# Link libraries (same as main executable)
target_link_libraries(test_transfer_functions PRIVATE GSL::gsl)

# MPI and FFTW3 linking (same logic as main executable)
if(MPI_CXX_FOUND)
    if(CODE_PRECISION STREQUAL "FLOAT")
        if(FFTW3_SINGLE_MPI_FOUND)
            target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_SINGLE_MPI)
            target_compile_definitions(test_transfer_functions PRIVATE "USE_FFTW_MPI")
        endif()
    elseif(CODE_PRECISION STREQUAL "DOUBLE")
        if(FFTW3_DOUBLE_MPI_FOUND)
            target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_DOUBLE_MPI)
            target_compile_definitions(test_transfer_functions PRIVATE "USE_FFTW_MPI")
        endif()
    elseif(CODE_PRECISION STREQUAL "LONGDOUBLE")
        if(FFTW3_LONGDOUBLE_MPI_FOUND)
            target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_LONGDOUBLE_MPI)
            target_compile_definitions(test_transfer_functions PRIVATE "USE_FFTW_MPI")
        endif()
    endif()
    target_link_libraries(test_transfer_functions PRIVATE MPI::MPI_CXX)
    target_compile_definitions(test_transfer_functions PRIVATE "USE_MPI")
endif()

# FFTW3 serial/threads
if(CODE_PRECISION STREQUAL "FLOAT")
    if(FFTW3_SINGLE_THREADS_FOUND)
        target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_SINGLE_THREADS)
        target_compile_definitions(test_transfer_functions PRIVATE "USE_FFTW_THREADS")
    endif()
    target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_SINGLE_SERIAL)
elseif(CODE_PRECISION STREQUAL "DOUBLE")
    if(FFTW3_DOUBLE_THREADS_FOUND)
        target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_DOUBLE_THREADS)
        target_compile_definitions(test_transfer_functions PRIVATE "USE_FFTW_THREADS")
    endif()
    target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_DOUBLE_SERIAL)
elseif(CODE_PRECISION STREQUAL "LONGDOUBLE")
    if(FFTW3_LONGDOUBLE_THREADS_FOUND)
        target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_LONGDOUBLE_THREADS)
        target_compile_definitions(test_transfer_functions PRIVATE "USE_FFTW_THREADS")
    endif()
    target_link_libraries(test_transfer_functions PRIVATE FFTW3::FFTW3_LONGDOUBLE_SERIAL)
endif()

# HDF5
if(HDF5_FOUND)
    target_link_libraries(test_transfer_functions PRIVATE ${HDF5_LIBRARIES})
    target_include_directories(test_transfer_functions PRIVATE ${HDF5_INCLUDE_DIRS})
    target_compile_definitions(test_transfer_functions PRIVATE "USE_HDF5")
endif()

# PANPHASIA
if(ENABLE_PANPHASIA)
    target_compile_definitions(test_transfer_functions PRIVATE "USE_PANPHASIA")
endif()

# CLASS
if(ENABLE_CLASS)
    target_link_libraries(test_transfer_functions PRIVATE class::libclass)
    target_compile_definitions(test_transfer_functions PRIVATE "USE_CLASS")
endif()

# Helper function to add a transfer function regression test
function(add_transfer_test PLUGIN_NAME CONFIG_NAME)
    set(TEST_NAME "test_transfer_${PLUGIN_NAME}_${CONFIG_NAME}")
    set(CONFIG_FILE "${TEST_CONFIG_DIR}/transfer/${CONFIG_NAME}.conf")
    set(REFERENCE_FILE "${TEST_REFERENCE_DIR}/transfer/${PLUGIN_NAME}/${CONFIG_NAME}.txt")
    set(COMPARE_TF_SCRIPT "${TEST_SCRIPT_DIR}/compare_transfer_functions.py")

    # Add test
    add_test(
        NAME ${TEST_NAME}
        COMMAND $<TARGET_FILE:test_transfer_functions>
                --test
                ${PLUGIN_NAME}
                ${CONFIG_FILE}
                ${REFERENCE_FILE}
                1e-6  # rtol
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )

    # Set test properties
    set_tests_properties(${TEST_NAME} PROPERTIES
        TIMEOUT 120  # 2 minute timeout
        LABELS "transfer;regression"
    )

    # Check if reference file exists
    if(NOT EXISTS ${REFERENCE_FILE})
        set_tests_properties(${TEST_NAME} PROPERTIES DISABLED TRUE)
        message(STATUS "Test ${TEST_NAME}: Reference file not found - test will be disabled")
    else()
        message(STATUS "Test ${TEST_NAME}: Registered")
    endif()
endfunction()

# Register transfer function tests
# Test configurations
set(TF_CONFIGS fiducial dark_energy massive_nu low_omega_m high_z)

# CLASS plugin tests (all configs)
if(ENABLE_CLASS)
    foreach(CONFIG ${TF_CONFIGS})
        add_transfer_test("CLASS" ${CONFIG})
    endforeach()
endif()

# Eisenstein plugin tests (all configs)
foreach(CONFIG ${TF_CONFIGS})
    add_transfer_test("eisenstein" ${CONFIG})
endforeach()

message(STATUS "")
message(STATUS "Transfer function regression tests configured")
message(STATUS "  Generate references with: cd build && bash ../tests/scripts/generate_transfer_references.sh")
message(STATUS "  Run tests with: ctest -R test_transfer")
