#------------------------------------------------------------------------------
# PB3D test suite
#
# Two layers:
#  - unit tests: build against the dependency-light pb3d_core object library
#    and the vendored test-drive framework; they require no PETSc/SLEPc/HDF5
#    stack and thus run anywhere a Fortran compiler is available.
#  - smoke tests: run the PB3D/POST executables themselves; only registered
#    when those targets are built (PB3D_BUILD_EXECUTABLES=ON).
#
# Run with:  ctest [-L unit|smoke] [-R <test-name>] [--output-on-failure]
#------------------------------------------------------------------------------

#------------------------------------------------------------------------------
# Vendored test-drive unit testing framework (see vendor/test-drive/README.md)
#------------------------------------------------------------------------------
add_library(testdrive STATIC vendor/test-drive/testdrive.F90)
set_target_properties(testdrive PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/testdrive)
target_include_directories(testdrive PUBLIC ${CMAKE_BINARY_DIR}/mod/testdrive)

#------------------------------------------------------------------------------
# Unit tests
#------------------------------------------------------------------------------
set(PB3D_UNIT_SOURCES
    unit/main.f90
    unit/test_str_utilities.f90
    unit/test_files_utilities.f90
    unit/test_dtorh.f90
    unit/test_PB3D_utilities.f90
)
set(PB3D_UNIT_SUITES
    str_utilities
    files_utilities
    dtorh
    PB3D_utilities
)
# the numerics suites need num_utilities/num_ops in pb3d_core (see the LAPACK
# and ldebug conditions in the top-level CMakeLists.txt); X_utilities uses
# num_utilities's index helper c
if(PB3D_CORE_HAS_NUM)
    list(APPEND PB3D_UNIT_SOURCES unit/test_num_utilities.f90
        unit/test_X_utilities.f90)
    list(APPEND PB3D_UNIT_SUITES num_utilities X_utilities)
endif()
if(PB3D_CORE_HAS_NUM_OPS)
    list(APPEND PB3D_UNIT_SOURCES unit/test_num_ops.f90)
    list(APPEND PB3D_UNIT_SUITES num_ops)
endif()

add_executable(pb3d_unit_tests ${PB3D_UNIT_SOURCES})
set_target_properties(pb3d_unit_tests PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/tests)
target_link_libraries(pb3d_unit_tests PRIVATE pb3d_core testdrive)
if(PB3D_CORE_HAS_NUM)
    target_compile_definitions(pb3d_unit_tests PRIVATE PB3D_TEST_NUM)
endif()
if(PB3D_CORE_HAS_NUM_OPS)
    target_compile_definitions(pb3d_unit_tests PRIVATE PB3D_TEST_NUM_OPS)
endif()

# one CTest entry per suite, so failures show up individually and suites can
# be run in parallel
foreach(suite IN LISTS PB3D_UNIT_SUITES)
    add_test(NAME unit_${suite} COMMAND pb3d_unit_tests ${suite})
    set_tests_properties(unit_${suite} PROPERTIES LABELS "unit")
endforeach()

# Python for the reference checks: when no interpreter is given with
# -DPython3_EXECUTABLE, the project's own venv (made by `uv sync`, see
# pyproject.toml) if it exists, because it has the h5py, numpy and scipy that
# the HDF5 checks of the regression layer import
if(NOT Python3_EXECUTABLE AND EXISTS ${PROJECT_SOURCE_DIR}/.venv/bin/python)
    set(Python3_EXECUTABLE ${PROJECT_SOURCE_DIR}/.venv/bin/python)
endif()

#------------------------------------------------------------------------------
# Smoke tests of the executables
#------------------------------------------------------------------------------
# Some sandboxed/container environments break OpenMPI's default one-sided
# communication (MPI_Win_create fails in shared-memory/CMA paths, even for
# single-process runs). If this OpenMPI still ships the pt2pt osc component,
# force it for the tests that run the executables; it is slow but always
# works. OpenMPI >= 5 dropped pt2pt (and generally works out of the box), and
# other MPI implementations ignore the variable.
set(PB3D_TEST_MPI_ENV "")
find_program(OMPI_INFO_EXECUTABLE ompi_info)
if(OMPI_INFO_EXECUTABLE)
    execute_process(COMMAND ${OMPI_INFO_EXECUTABLE} --parsable
        OUTPUT_VARIABLE _ompi_info_out ERROR_QUIET)
    if(_ompi_info_out MATCHES "mca:osc:pt2pt")
        set(PB3D_TEST_MPI_ENV "OMPI_MCA_osc=pt2pt")
    endif()
endif()

# macOS: mpirun of Homebrew's OpenMPI 5 (its PRRTE launcher) can segfault in
# prte_hwloc_base_get_topo_signature while it reads the hwloc topology,
# before any program starts. Seen with OpenMPI 5.0.9 and hwloc 2.13 on an
# M3 Pro (macOS 27): its six efficiency and five performance cores sit under
# two L2 caches of different sizes, with no L3. A synthetic topology with the
# same number of cores avoids the crash, and costs nothing because macOS
# cannot bind processes to cores anyway. The probe below starts one process;
# only when that fails without the variable and works with it do the tests
# that use mpirun get HWLOC_SYNTHETIC. For runs by hand, export the same
# variable (Documentation/spack-setup.md).
if(APPLE AND MPIEXEC_EXECUTABLE AND NOT DEFINED ENV{HWLOC_SYNTHETIC})
    execute_process(
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 true
        RESULT_VARIABLE _mpiexec_plain
        OUTPUT_QUIET ERROR_QUIET TIMEOUT 60)
    if(NOT _mpiexec_plain EQUAL 0)
        cmake_host_system_information(RESULT _n_cores
            QUERY NUMBER_OF_PHYSICAL_CORES)
        set(_hwloc_synthetic "package:1 core:${_n_cores} pu:1")
        execute_process(
            COMMAND ${CMAKE_COMMAND} -E env "HWLOC_SYNTHETIC=${_hwloc_synthetic}"
                ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 true
            RESULT_VARIABLE _mpiexec_synthetic
            OUTPUT_QUIET ERROR_QUIET TIMEOUT 60)
        if(_mpiexec_synthetic EQUAL 0)
            list(APPEND PB3D_TEST_MPI_ENV "HWLOC_SYNTHETIC=${_hwloc_synthetic}")
            message(STATUS "mpiexec needs HWLOC_SYNTHETIC=\"${_hwloc_synthetic}\" "
                "on this Mac; the tests set it (export it for runs by hand)")
        else()
            message(WARNING "${MPIEXEC_EXECUTABLE} fails to start even one "
                "process, also with HWLOC_SYNTHETIC; the tests labelled mpi "
                "will fail (run ctest -LE mpi)")
        endif()
    endif()
endif()

# Settings of every test that runs under mpirun. OMPI_ALLOW_RUN_AS_ROOT covers
# container use and is ignored by non-root/non-OpenMPI setups; --oversubscribe
# keeps -n 4 working on smaller CI runners.
if(MPIEXEC_EXECUTABLE)
    set(_mpi_test_env "${PB3D_TEST_MPI_ENV}")
    list(APPEND _mpi_test_env
        "OMPI_ALLOW_RUN_AS_ROOT=1" "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1")
    set(_mpiexec_flags "")
    if(OMPI_INFO_EXECUTABLE)
        set(_mpiexec_flags "--oversubscribe")
    endif()
endif()

# Invoking without arguments has to print the usage message, and invoking
# with --help the help message. All processes then stop through stop_usage
# with the exit status that the script checks (issue #40). The rows _np2 run
# the same under mpirun -n 2: only rank 0 reads the command line, so the other
# process has to learn from rank 0 that it has to stop, or the run never ends
# and the TIMEOUT fails the test.
foreach(_prog PB3D POST)
    if(TARGET ${_prog})
        add_test(NAME smoke_${_prog}_usage
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/smoke/usage.sh
                $<TARGET_FILE:${_prog}>)
        set_tests_properties(smoke_${_prog}_usage PROPERTIES
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            LABELS "smoke"
            TIMEOUT 60)
        if(MPIEXEC_EXECUTABLE)
            add_test(NAME smoke_${_prog}_usage_np2
                COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/smoke/usage.sh
                    $<TARGET_FILE:${_prog}>
                    "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${_mpiexec_flags}")
            set_tests_properties(smoke_${_prog}_usage_np2 PROPERTIES
                PASS_REGULAR_EXPRESSION "PASS"
                FAIL_REGULAR_EXPRESSION "FAIL"
                ENVIRONMENT "${_mpi_test_env}"
                LABELS "smoke;mpi"
                PROCESSORS 2
                TIMEOUT 60)
        endif()
    endif()
endforeach()

# An input file that does not exist has to stop the program with a message, a
# link to the tutorial and an exit status that is not zero: there is no
# default input (issue #40).
foreach(_prog PB3D POST)
    if(TARGET ${_prog})
        add_test(NAME smoke_${_prog}_missing_input
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/smoke/missing_input.sh
                $<TARGET_FILE:${_prog}> ${_prog})
        set_tests_properties(smoke_${_prog}_missing_input PROPERTIES
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            LABELS "smoke"
            TIMEOUT 60)
    endif()
endforeach()

#------------------------------------------------------------------------------
# Full-stack tests
#------------------------------------------------------------------------------
# These link against the complete pb3d_modules library and therefore need the
# full dependency stack; they currently cover the vacuum module (Green's
# function kernels against brute-force references, Green's identity on a
# synthetic circular boundary, and the boundary potential solve). The suites
# are rank-agnostic (they assert on globally gathered quantities, see
# fullstack/fullstack_utils.f90): they run in MPI singleton mode by default
# and are additionally registered under mpirun -n 2 and 4 below, which
# exercises the 2-D block-cyclic ScaLAPACK distribution (block size 64)
# instead of one process holding the whole matrix.
if(PB3D_BUILD_EXECUTABLES)
    add_executable(pb3d_fullstack_tests
        fullstack/main.f90
        fullstack/fullstack_utils.f90
        fullstack/test_vac_kernels.f90
        fullstack/test_vac_greens.f90
        fullstack/test_vac_3d.f90
        fullstack/test_splines.f90
        fullstack/test_calc_int_vol.f90
        fullstack/test_read_HEL.f90
        fullstack/test_modes.f90
        fullstack/test_norm_range.f90
        $<TARGET_OBJECTS:pb3d_modules>
    )
    set_target_properties(pb3d_fullstack_tests PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod/tests_fullstack)
    target_include_directories(pb3d_fullstack_tests PRIVATE
        ${CMAKE_SOURCE_DIR}/include
        ${CMAKE_BINARY_DIR}/mod/full
    )
    # the same external libraries as PB3D and POST (pb3d_deps, top level)
    target_link_libraries(pb3d_fullstack_tests PRIVATE
        testdrive dfftpack foul pb3d_deps)

    set(PB3D_FULLSTACK_SUITES
        vac_kernels
        vac_greens
        vac_3d
        splines
        calc_int_vol
        modes
    )
    foreach(suite IN LISTS PB3D_FULLSTACK_SUITES)
        add_test(NAME fullstack_${suite} COMMAND pb3d_fullstack_tests ${suite})
        set_tests_properties(fullstack_${suite} PROPERTIES
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            LABELS "fullstack")
    endforeach()

    # Multi-rank rows for the suites with distributed linear algebra
    # (vac_kernels is purely local kernel math, so multi-rank runs of it
    # would only duplicate work).
    set(PB3D_FULLSTACK_MPI_SUITES
        vac_greens
        vac_3d
    )
    if(MPIEXEC_EXECUTABLE)
        foreach(np IN ITEMS 2 4)
            foreach(suite IN LISTS PB3D_FULLSTACK_MPI_SUITES)
                add_test(NAME fullstack_${suite}_np${np}
                    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                        ${_mpiexec_flags}
                        $<TARGET_FILE:pb3d_fullstack_tests> ${suite})
                set_tests_properties(fullstack_${suite}_np${np} PROPERTIES
                    ENVIRONMENT "${_mpi_test_env}"
                    PROCESSORS ${np}
                    LABELS "fullstack;mpi")
            endforeach()
        endforeach()
    endif()
endif()

# on by default when PETSc has a distributed LU (cmake/PB3DCheckPETSc.cmake),
# because only then can PB3D solve on more than one process
if(PB3D_PETSC_DIST_LU MATCHES "^(MUMPS|SuperLU_DIST)")
    set(_pb3d_mpi_regression_default ON)
else()
    set(_pb3d_mpi_regression_default OFF)
endif()
option(PB3D_TEST_MPI_REGRESSION
    "Also run the cbm18a fixed-boundary regression deck under mpirun -n 2 and 4 and require the eigenvalue to agree with the one-process run to 1e-6 (needs a distributed LU in PETSc, e.g. MUMPS; ON by default when PETSc has one)"
    ${_pb3d_mpi_regression_default})

#------------------------------------------------------------------------------
# Physics regression tests
#------------------------------------------------------------------------------
# The equilibrium fixtures are committed xz-compressed under tests/fixtures
# (cbm18a_extended_vac.12: 26 MB -> 5 MB) and decompressed into the build
# tree at configure time, so the regression layer runs anywhere - including
# CI - without external files. Passing -DPB3D_FIXTURE_DIR=<dir> overrides
# this with a local fixture directory (see Documentation/testing.md).
if(NOT PB3D_FIXTURE_DIR AND
   EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/cbm18a_extended_vac.12.xz)
    find_program(XZ_EXECUTABLE xz)
    if(XZ_EXECUTABLE)
        set(PB3D_FIXTURE_DIR ${CMAKE_BINARY_DIR}/fixtures)
        file(MAKE_DIRECTORY ${PB3D_FIXTURE_DIR})
        # every committed *.12.xz (cbm18a and, since issue #4 step 0, the two
        # circular external-kink cases) and *.nc.xz (the VMEC twin of the
        # eps = 0.33 circular case, issue #4 step 6e)
        file(GLOB _fixtures_xz ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/*.12.xz
                               ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/*.nc.xz)
        foreach(_fx ${_fixtures_xz})
            get_filename_component(_fx_name ${_fx} NAME_WLE)
            if(NOT EXISTS ${PB3D_FIXTURE_DIR}/${_fx_name})
                message(STATUS "Decompressing regression fixture ${_fx_name} to ${PB3D_FIXTURE_DIR}")
                execute_process(
                    COMMAND ${XZ_EXECUTABLE} -dkc ${_fx}
                    OUTPUT_FILE ${PB3D_FIXTURE_DIR}/${_fx_name}
                    RESULT_VARIABLE _xz_res)
                if(NOT _xz_res EQUAL 0)
                    message(WARNING "Fixture decompression failed - regression tests disabled")
                    unset(PB3D_FIXTURE_DIR)
                    break()
                endif()
            endif()
        endforeach()
    else()
        message(STATUS "xz not found - regression tests disabled (or pass PB3D_FIXTURE_DIR)")
    endif()
endif()

# the read_HEL golden-file suite and the norm_range suite (equilibrium range
# of a run, issue #88) need the fixture, so they are registered here rather
# than with the other fullstack suites above
if(TARGET pb3d_fullstack_tests AND PB3D_FIXTURE_DIR)
    if(EXISTS ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
        foreach(suite IN ITEMS read_HEL norm_range)
            add_test(NAME fullstack_${suite}
                COMMAND pb3d_fullstack_tests ${suite})
            set_tests_properties(fullstack_${suite} PROPERTIES
                ENVIRONMENT "${PB3D_TEST_MPI_ENV};PB3D_FIXTURE_DIR=${PB3D_FIXTURE_DIR}"
                LABELS "fullstack")
        endforeach()
    endif()
endif()

if(TARGET PB3D AND PB3D_FIXTURE_DIR)
    # the HDF5 checks (shear, vacuum response matrix) need a python3 with h5py;
    # pass -DPython3_EXECUTABLE=... to pick one. Without it the eigenvalue
    # assertions still run and the HDF5 checks are skipped.
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        execute_process(COMMAND ${Python3_EXECUTABLE} -c "import h5py"
            RESULT_VARIABLE _h5py_res OUTPUT_QUIET ERROR_QUIET)
    else()
        set(_h5py_res 1)
    endif()
    if(_h5py_res EQUAL 0)
        set(PB3D_TEST_PYTHON ${Python3_EXECUTABLE})
    else()
        set(PB3D_TEST_PYTHON "")
        message(STATUS "python3 with h5py not found - the HDF5 regression checks are skipped")
    endif()
    # The runners print "PASS: ..." or "FAIL: ..." as their verdict. With
    # PASS_REGULAR_EXPRESSION ctest ignores the exit code, and the "PASS" that
    # check_vac_res.py prints for the response matrix also matched, so an
    # anchor failure after it went unnoticed (the circular free deck was 6.7e-3
    # off its anchor and passed, 2 November 2026). FAIL_REGULAR_EXPRESSION
    # makes any "FAIL" in the output fail the test.
    if(EXISTS ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
        add_test(NAME regression_cbm18a_fixed_bnd
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/cbm18a_fixed_bnd.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_fixed_bnd
                ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
        set_tests_properties(regression_cbm18a_fixed_bnd PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 600)
        add_test(NAME regression_cbm18a_X_grid_styles
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/cbm18a_X_grid_styles.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_fixed_bnd
                ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
        set_tests_properties(regression_cbm18a_X_grid_styles PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 600)
        add_test(NAME regression_cbm18a_free_bnd
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/cbm18a_free_bnd.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_free_bnd
                ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12
                ${PB3D_TEST_PYTHON})
        set_tests_properties(regression_cbm18a_free_bnd PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 600)
        # n = -10 against n = 10: at fixed boundary with points added to the
        # perturbation grid, at free boundary, and with prescribed poloidal
        # mode numbers (issue #22)
        add_test(NAME regression_negative_n
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/negative_n.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_free_bnd
                ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
        set_tests_properties(regression_negative_n PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 600)
        # the shear check reads PB3D_out.h5 with h5py
        if(PB3D_TEST_PYTHON)
            add_test(NAME regression_cbm18a_shear_HEL
                COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/cbm18a_shear_HEL.sh
                    $<TARGET_FILE:PB3D>
                    ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_fixed_bnd
                    ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12
                    ${Python3_EXECUTABLE})
            set_tests_properties(regression_cbm18a_shear_HEL PROPERTIES
                LABELS "regression"
                PASS_REGULAR_EXPRESSION "PASS"
                FAIL_REGULAR_EXPRESSION "FAIL"
                ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
                TIMEOUT 600)
        endif()
        # PB3D has to stop on an input value that it does not accept, with its
        # message and an exit status that is not zero (issue #40). The deck is
        # the free-boundary one with BC_style = 1 4. PB3D stops in the input
        # check, before any linear algebra, so the row under mpirun needs no
        # distributed LU; it checks that the launcher returns the status.
        add_test(NAME regression_reject_BC_style
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/reject_BC_style.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_free_bnd
                ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
        set_tests_properties(regression_reject_BC_style PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 120)
        if(MPIEXEC_EXECUTABLE)
            add_test(NAME regression_reject_BC_style_np2
                COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/reject_BC_style.sh
                    $<TARGET_FILE:PB3D>
                    ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_free_bnd
                    ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12
                    "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${_mpiexec_flags}")
            set_tests_properties(regression_reject_BC_style_np2 PROPERTIES
                LABELS "regression;mpi"
                PASS_REGULAR_EXPRESSION "PASS"
                FAIL_REGULAR_EXPRESSION "FAIL"
                ENVIRONMENT "${_mpi_test_env}"
                PROCESSORS 2
                TIMEOUT 120)
        endif()
        # PB3D refuses incomplete or conflicting mode inputs (max_sec_X without
        # min_sec_X, max_sec_X with n_mod_X), and POST on a fixed-boundary run
        # with three solutions writes the energy decomposition of all three to
        # one file, treats PB3D_rich_lvl = 0 and 5 as documented, and runs on a
        # part of the normal range (min_r_plot)
        if(TARGET POST)
            add_test(NAME regression_post_checks
                COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/post_checks.sh
                    $<TARGET_FILE:PB3D>
                    $<TARGET_FILE:POST>
                    ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_fixed_bnd
                    ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12)
            set_tests_properties(regression_post_checks PROPERTIES
                LABELS "regression"
                PASS_REGULAR_EXPRESSION "PASS"
                FAIL_REGULAR_EXPRESSION "FAIL"
                ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
                TIMEOUT 300)
        endif()
        # multi-process consistency of the eigenvalue (issue #4: the 2e-5 shift of
        # redistribute_var sat inside the 1e-3 anchor tolerance); on by default
        # only when PETSc has a distributed LU, which more than one process needs
        if(PB3D_TEST_MPI_REGRESSION AND MPIEXEC_EXECUTABLE)
            foreach(np IN ITEMS 2 4)
                add_test(NAME regression_cbm18a_fixed_bnd_np${np}
                    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/cbm18a_fixed_bnd_np.sh
                        $<TARGET_FILE:PB3D>
                        ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_cbm18a_fixed_bnd
                        ${PB3D_FIXTURE_DIR}/cbm18a_extended_vac.12
                        "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np} ${_mpiexec_flags}")
                set_tests_properties(regression_cbm18a_fixed_bnd_np${np} PROPERTIES
                    LABELS "regression;mpi"
                    PASS_REGULAR_EXPRESSION "PASS"
                    FAIL_REGULAR_EXPRESSION "FAIL"
                    ENVIRONMENT "${_mpi_test_env}"
                    PROCESSORS ${np}
                    TIMEOUT 900)
            endforeach()
        endif()
    else()
        message(STATUS "PB3D_FIXTURE_DIR set but cbm18a_extended_vac.12 not found - regression test skipped")
    endif()
    # the circular external kink against MISHKA (issue #4, steps 0 and 3)
    if(EXISTS ${PB3D_FIXTURE_DIR}/circ_eps005_q104.12)
        add_test(NAME regression_circ_eps005_free_bnd
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/circ_eps005_free_bnd.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_circ_eps005
                ${PB3D_FIXTURE_DIR}/circ_eps005_q104.12
                ${PB3D_TEST_PYTHON})
        set_tests_properties(regression_circ_eps005_free_bnd PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 600)
    endif()
    # the HELENA fixture against its VMEC twin, fixed boundary (issue #4, step 6e);
    # with a python, also what PB3D stored from the wout file (issue #16)
    if(EXISTS ${PB3D_FIXTURE_DIR}/circ_eps033_q104.12 AND
       EXISTS ${PB3D_FIXTURE_DIR}/wout_circ_eps033_q104.nc)
        add_test(NAME regression_circ_eps033_vmec_twin
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/circ_eps033_vmec_twin.sh
                $<TARGET_FILE:PB3D>
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_circ_eps033
                ${PB3D_FIXTURE_DIR}/circ_eps033_q104.12
                ${PB3D_FIXTURE_DIR}/wout_circ_eps033_q104.nc
                ${PB3D_TEST_PYTHON})
        set_tests_properties(regression_circ_eps033_vmec_twin PROPERTIES
            LABELS "regression"
            PASS_REGULAR_EXPRESSION "PASS"
            FAIL_REGULAR_EXPRESSION "FAIL"
            ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
            TIMEOUT 600)
        # one Fourier mode on the twin with the poloidal and with the toroidal
        # flux as normal coordinate: the eigenvalue and the terms of POST's
        # energy decomposition at fixed boundary, and the eigenvalue at free
        # boundary through the 3-D vacuum (issue #22)
        if(TARGET POST)
            add_test(NAME regression_circ_eps033_flux_labels
                COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/circ_eps033_flux_labels.sh
                    $<TARGET_FILE:PB3D>
                    $<TARGET_FILE:POST>
                    ${CMAKE_CURRENT_SOURCE_DIR}/regression/input_circ_eps033
                    ${PB3D_FIXTURE_DIR}/wout_circ_eps033_q104.nc
                    ${PB3D_TEST_PYTHON})
            set_tests_properties(regression_circ_eps033_flux_labels PROPERTIES
                LABELS "regression"
                PASS_REGULAR_EXPRESSION "PASS"
                FAIL_REGULAR_EXPRESSION "FAIL"
                ENVIRONMENT "${PB3D_TEST_MPI_ENV}"
                TIMEOUT 600)
        endif()
    endif()
endif()
