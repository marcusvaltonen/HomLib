cmake_minimum_required(VERSION 3.15)

# ----------------------------------------------------------------------
# Extract version from pyproject.toml
# ----------------------------------------------------------------------
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/pyproject.toml" PYPROJECT_CONTENT)
string(REGEX MATCH "version[ \t]*=[ \t]*[\"']([^\"']+)[\"']" _ ${PYPROJECT_CONTENT})
set(PROJECT_VERSION_FULL ${CMAKE_MATCH_1})

if(NOT PROJECT_VERSION_FULL)
    message(FATAL_ERROR "Version not found in pyproject.toml")
endif()

message(STATUS "Project version: ${PROJECT_VERSION_FULL}")

# ----------------------------------------------------------------------
# Extract numeric version for CMake
# ----------------------------------------------------------------------
# Look for the pattern "major.minor.patch" at the beginning
string(REGEX MATCH "^([0-9]+)\\.([0-9]+)\\.([0-9]+)" _ "${PROJECT_VERSION_FULL}")
if(CMAKE_MATCH_1)
    set(VERSION_MAJOR ${CMAKE_MATCH_1})
    set(VERSION_MINOR ${CMAKE_MATCH_2})
    set(VERSION_PATCH ${CMAKE_MATCH_3})
    set(PROJECT_VERSION "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}")
else()
    # Fallback if no numeric parts found
    set(PROJECT_VERSION "0.0.0")
endif()

project(HomLib VERSION ${PROJECT_VERSION} LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE)
   set(CMAKE_BUILD_TYPE "Release")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -Wno-strict-aliasing -Wno-write-strings -Wno-deprecated)
    add_compile_options($<$<CONFIG:Release>:-funroll-loops>)
    if(HOMLIB_NATIVE_ARCH)
        add_compile_options(-march=native)
    endif()
endif()

# C++17 by default; configure with -DCMAKE_CXX_STANDARD=20 or 23 to build in a newer standard.
if(NOT CMAKE_CXX_STANDARD)
    set(CMAKE_CXX_STANDARD 17)
elseif(CMAKE_CXX_STANDARD LESS 17 OR CMAKE_CXX_STANDARD EQUAL 98)
    message(FATAL_ERROR "HomLib needs C++17 or later (CMAKE_CXX_STANDARD is ${CMAKE_CXX_STANDARD})")
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(HOMLIB_STRICT_STANDARD "GCC and clang: compile HomLib's own code as ISO C++ (no compiler extensions), with -pedantic-errors and deprecations as errors (MSVC ignores these flags)" OFF)

# HomLib's own targets call this; the third-party code is included as system headers, so that it
# isn't checked
function(homlib_strict_standard target)
    if(HOMLIB_STRICT_STANDARD)
        set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)
        target_compile_options(${target} PRIVATE -pedantic-errors -Werror=deprecated -Werror=deprecated-declarations
            # GCC (11 and later knows these flags) keeps these C++20 deprecations out of -Wdeprecated
            $<$<AND:$<CXX_COMPILER_ID:GNU>,$<VERSION_GREATER_EQUAL:$<CXX_COMPILER_VERSION>,11>>:-Werror=volatile;-Werror=deprecated-enum-enum-conversion;-Werror=deprecated-enum-float-conversion;-Werror=deprecated-copy-dtor>)
    endif()
endfunction()

option(HOMLIB_USE_SUPERANSAC "Enable SupeRANSAC backend (requires Boost, OpenCV)" ON)
option(HOMLIB_USE_GCRANSAC "Enable GC-RANSAC backend (requires OpenCV)" ON)
option(HOMLIB_USE_MAGSAC "Enable MAGSAC backend (requires OpenCV, gflags)" ON)
option(HOMLIB_NATIVE_ARCH "Use -march=native for CPU-specific optimizations (not portable)" OFF)

find_package(Eigen3 REQUIRED)
set(EIGEN_INCLUDE_DIRS ${EIGEN3_INCLUDE_DIR})

include_directories(${CMAKE_SOURCE_DIR})

# The backends use only OpenCV's core and calib3d modules (cv::Mat, cv::findHomography and
# cv::findFundamentalMat). Linking every module would also load videoio, which links FFmpeg:
# on macOS, a Homebrew OpenCV built against another FFmpeg then fails to load. OpenCV 5 has no
# calib3d module (both functions are in its geometry module): update the list when moving to it.
if(HOMLIB_USE_SUPERANSAC OR HOMLIB_USE_GCRANSAC OR HOMLIB_USE_MAGSAC)
    find_package(OpenCV REQUIRED COMPONENTS core calib3d)
endif()

if(HOMLIB_USE_SUPERANSAC)
    set(SUPERANSAC_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/superansac/include)
    add_subdirectory(thirdparty/superansac/src)
    # The submodule's src/CMakeLists.txt uses PROJECT_SOURCE_DIR/include which
    # resolves incorrectly when built as a subdirectory. Fix the include path.
    target_include_directories(SupeRANSAC PUBLIC ${SUPERANSAC_INCLUDE_DIR})
    # SupeRANSAC and GC-RANSAC (also used by MAGSAC) each bundle a different version of
    # Kolmogorov's max-flow classes Graph<> and Energy<> in the global namespace
    # (SupeRANSAC's is index-based, GC-RANSAC's pointer-based). Both end up in the
    # Python module, where the linker keeps only one definition of each inline member
    # (an ODR violation): rename SupeRANSAC's, in every target that uses its headers.
    target_compile_definitions(SupeRANSAC PUBLIC Graph=SuperansacGraph Energy=SuperansacEnergy)
    # The submodule links every OpenCV module: link only those found above
    foreach(_property LINK_LIBRARIES INTERFACE_LINK_LIBRARIES)
        get_target_property(_superansac_libs SupeRANSAC ${_property})
        if(_superansac_libs)
            list(FILTER _superansac_libs EXCLUDE REGEX "^opencv_")
            set_property(TARGET SupeRANSAC PROPERTY ${_property} ${_superansac_libs} ${OpenCV_LIBS})
        endif()
    endforeach()

    # SupeRansac::run updates its stopping test only when it runs local optimization inside the
    # loop, which is off by default, so every run takes maxIterations iterations
    # (danini/superansac#12). The SupeRANSAC target compiles a fixed copy of superansac.cpp
    # instead, which updates the stopping test after every new best model, and runs the local
    # optimization there only if the setting is on. When superansac.cpp no longer matches (fixed
    # upstream), the original is compiled and CMake says so.
    set(_superansac_cpp ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/superansac/src/superansac.cpp)
    set(_superansac_fixed_dir ${CMAKE_CURRENT_BINARY_DIR}/superansac_fixed)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_superansac_cpp})
    file(READ ${_superansac_cpp} _superansac)
    string(REGEX REPLACE
        "if \\(settings\\.localOptimizationInsideTheLoop && isModelUpdated\\)([ \t\r\n]*{[ \t\r\n]*// Perform local optimization if needed[ \t\r\n]*)if \\(localOptimizer != nullptr\\)"
        "if (isModelUpdated)  // (HomLib: update the stopping test without local optimization too)\\1if (settings.localOptimizationInsideTheLoop && localOptimizer != nullptr)"
        _superansac_fixed "${_superansac}")
    if(_superansac_fixed STREQUAL _superansac)
        file(REMOVE_RECURSE ${_superansac_fixed_dir})
        message(STATUS "SupeRANSAC: superansac.cpp no longer updates its stopping test only with local "
            "optimization inside the loop, using it as is (the workaround in ${CMAKE_CURRENT_LIST_FILE} "
            "is no longer needed)")
    else()
        # configure_file only writes the copy when its content changes
        file(WRITE ${_superansac_fixed_dir}/superansac.cpp.in "${_superansac_fixed}")
        configure_file(${_superansac_fixed_dir}/superansac.cpp.in ${_superansac_fixed_dir}/superansac.cpp COPYONLY)
        get_target_property(_superansac_sources SupeRANSAC SOURCES)
        list(TRANSFORM _superansac_sources REPLACE "^superansac\\.cpp$" "${_superansac_fixed_dir}/superansac.cpp")
        if(NOT "${_superansac_fixed_dir}/superansac.cpp" IN_LIST _superansac_sources)
            message(FATAL_ERROR "SupeRANSAC: the SupeRANSAC target no longer lists superansac.cpp, "
                "update the fix in ${CMAKE_CURRENT_LIST_FILE}")
        endif()
        set_property(TARGET SupeRANSAC PROPERTY SOURCES ${_superansac_sources})
        message(STATUS "SupeRANSAC: compiling a fixed copy of superansac.cpp in ${_superansac_fixed_dir}")
    endif()
endif()

# GC-RANSAC's headers: the GC-RANSAC backend uses them, and so does the MAGSAC backend (MAGSAC++
# is built on GC-RANSAC's samplers, model and estimator classes)
if(HOMLIB_USE_GCRANSAC OR HOMLIB_USE_MAGSAC)
    set(_gcransac_dir ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/graph-cut-ransac/src/pygcransac/include)
    set(GCRANSAC_INCLUDE_DIR ${_gcransac_dir})

    # Fixed copies of GC-RANSAC headers, written in _gcransac_fixed_dir, which is searched before
    # the original directory (their own includes resolve there). Each fix is a regular
    # expression and its replacement; when a header no longer matches (fixed upstream), the
    # original is used and CMake says so.
    set(_gcransac_fixed_dir ${CMAKE_CURRENT_BINARY_DIR}/gcransac_fixed)
    set(_gcransac_fixed_any FALSE)
    function(homlib_fix_gcransac_header name regex replacement why)
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_gcransac_dir}/${name})
        file(READ ${_gcransac_dir}/${name} _original)
        string(REGEX REPLACE "${regex}" "${replacement}" _fixed "${_original}")
        if(_fixed STREQUAL _original)
            file(REMOVE ${_gcransac_fixed_dir}/${name} ${_gcransac_fixed_dir}/${name}.in)
            message(STATUS "GC-RANSAC: ${name} no longer ${why}, using it as is "
                "(the workaround in ${CMAKE_CURRENT_LIST_FILE} is no longer needed)")
        else()
            # configure_file only writes the header when its content changes
            file(WRITE ${_gcransac_fixed_dir}/${name}.in "${_fixed}")
            configure_file(${_gcransac_fixed_dir}/${name}.in ${_gcransac_fixed_dir}/${name} COPYONLY)
            message(STATUS "GC-RANSAC: using a fixed copy of ${name} in ${_gcransac_fixed_dir}")
            set(_gcransac_fixed_any TRUE PARENT_SCOPE)
        endif()
    endfunction()
    # GCRANSAC::run (GCRANSAC.h) belongs to the GC-RANSAC backend only
    if(HOMLIB_USE_GCRANSAC)
        # GCRANSAC::run reads models[0] when the final least-squares fit returns no model
        # ("if (models.size() == 0) so_far_the_best_model.descriptor = models[0].descriptor;"): a
        # destroyed element of an empty vector, which aborts at random on macOS. The fixed copy
        # removes these two lines (the best model stays the one of the minimal samples).
        homlib_fix_gcransac_header(GCRANSAC.h
            "if \\(models\\.size\\(\\) == 0\\)[ \t\r\n]*so_far_the_best_model\\.descriptor = models\\[0\\]\\.descriptor;"
            "// (HomLib: removed the copy of models[0] when models is empty)"
            "reads models[0] of an empty vector")
    endif()
    # Each generator of GC-RANSAC's samplers is seeded from std::random_device: the fixed copy
    # seeds it from HomLib's seed setting, if any (HomLib/robust/backend_seed.h). The regular
    # expression patches a single constructor (its "(.*)" would skip all but the last one).
    file(READ ${_gcransac_dir}/uniform_random_generator.h _gcransac_urg)
    string(REGEX MATCHALL "std::random_device" _gcransac_devices "${_gcransac_urg}")
    list(LENGTH _gcransac_devices _gcransac_device_count)
    if(_gcransac_device_count GREATER 1)
        message(FATAL_ERROR "GC-RANSAC: uniform_random_generator.h now has ${_gcransac_device_count} "
            "std::random_device, the seed fix in ${CMAKE_CURRENT_LIST_FILE} patches only one")
    endif()
    homlib_fix_gcransac_header(uniform_random_generator.h
        "#include <random>(.*)std::random_device rand_dev;[ \t\r\n]*generator = std::mt19937\\(rand_dev\\(\\)\\);"
        "#include <random>\n#include \"backend_seed.h\"  // (HomLib)\\1generator = HomLib::backend_seed::next_generator();  // (HomLib)"
        "seeds its generators from std::random_device")
    if(_gcransac_fixed_any)
        set(GCRANSAC_INCLUDE_DIR ${_gcransac_fixed_dir} ${_gcransac_dir})
    else()
        file(REMOVE_RECURSE ${_gcransac_fixed_dir})
    endif()
endif()

# GC-RANSAC's graph-cut code (GCoptimization): the GC-RANSAC backend only
if(HOMLIB_USE_GCRANSAC)
    # GCoptimization sources needed by GCRANSAC headers
    set(GCOPTIMIZATION_SOURCES
        ${_gcransac_dir}/GCoptimization.cpp
        ${_gcransac_dir}/LinkedBlockList.cpp
        ${_gcransac_dir}/graph.cpp
        ${_gcransac_dir}/maxflow.cpp
    )
    add_library(GCoptimization STATIC ${GCOPTIMIZATION_SOURCES})
    target_include_directories(GCoptimization PUBLIC ${GCRANSAC_INCLUDE_DIR})
    target_link_libraries(GCoptimization PUBLIC Eigen3::Eigen ${OpenCV_LIBS})
    set_target_properties(GCoptimization PROPERTIES POSITION_INDEPENDENT_CODE ON)
endif()

if(HOMLIB_USE_MAGSAC)
    find_package(gflags REQUIRED)
    # Apple clang has no OpenMP runtime of its own, and Homebrew doesn't link its libomp into
    # Homebrew's prefix (keg-only): point FindOpenMP to it, unless OpenMP_ROOT is given.
    if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang" AND NOT DEFINED OpenMP_ROOT AND NOT DEFINED ENV{OpenMP_ROOT})
        foreach(_libomp $ENV{HOMEBREW_PREFIX}/opt/libomp /opt/homebrew/opt/libomp /usr/local/opt/libomp)
            if(EXISTS ${_libomp}/include/omp.h)
                set(OpenMP_ROOT ${_libomp})
                break()
            endif()
        endforeach()
    endif()
    find_package(OpenMP REQUIRED)
    set(MAGSAC_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/magsac/src/pymagsac/include)
    # A fixed copy of magsac.h, in a directory searched before the original one. Each fix replaces
    # exact text; when magsac.h no longer has it (fixed upstream), the fix is skipped and CMake
    # says so, but configuring stops if magsac.h would still read a gamma table of 4 degrees of
    # freedom.
    set(_magsac_fixed_dir ${CMAKE_CURRENT_BINARY_DIR}/magsac_fixed)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${MAGSAC_INCLUDE_DIR}/magsac.h)
    file(READ ${MAGSAC_INCLUDE_DIR}/magsac.h _magsac)
    set(_magsac_fixed "${_magsac}")
    # homlib_fix_magsac(<what magsac.h does> <text> <replacement> [<text> <replacement> ...]): the
    # texts are CMake list items, so they can't have semicolons.
    function(homlib_fix_magsac why)
        set(_fixed "${_magsac_fixed}")
        set(_replacements ${ARGN})
        while(_replacements)
            list(POP_FRONT _replacements _from _to)
            string(FIND "${_fixed}" "${_from}" _at)
            if(_at EQUAL -1)
                message(STATUS "MAGSAC: magsac.h no longer ${why}, skipping that fix")
                return()
            endif()
            string(REPLACE "${_from}" "${_to}" _fixed "${_fixed}")
        endwhile()
        set(_magsac_fixed "${_fixed}" PARENT_SCOPE)
    endfunction()
    # magsac.h reads a static constexpr member function through a reference parameter
    # (constexpr size_t sample_size = estimator_.sampleSize()). P2280 (C++23, adopted as a defect
    # report) allows it; GCC applies it in every mode, Clang only in C++23 mode. If the compiler
    # rejects it, the copy calls the function through the type.
    include(CheckCXXSourceCompiles)
    check_cxx_source_compiles("
        struct E { static constexpr int n() { return 4; } };
        template <class T> int f(const T &e) { constexpr int n = e.n(); return n; }
        int main() { return f(E()) - 4; }" HOMLIB_CXX_CONSTEXPR_THROUGH_REFERENCE)
    if(NOT HOMLIB_CXX_CONSTEXPR_THROUGH_REFERENCE)
        homlib_fix_magsac("reads estimator_.sampleSize() in a constant expression"
            "estimator_.sampleSize()" "ModelEstimator::sampleSize()")
    endif()
    # MAGSAC++'s IRLS weight (sigmaConsensusPlusPlus) has two mistakes, fixed as danini/magsac#49
    # does: it uses the threshold instead of sigma_max = threshold / k, and it looks up the index of
    # the fine gamma table (step 1e-4) in the coarse one (step 1e-3).
    homlib_fix_magsac("uses the threshold as sigma_max in the IRLS weight"
        "current_maximum_sigma * current_maximum_sigma * 2.0"
        "(current_maximum_sigma * threshold_to_sigma_multiplier) * (current_maximum_sigma * threshold_to_sigma_multiplier) * 2.0 /* (HomLib) */"
        "C_times_two_ad_dof / current_maximum_sigma"
        "C_times_two_ad_dof / (current_maximum_sigma * threshold_to_sigma_multiplier) /* (HomLib) */")
    homlib_fix_magsac("reads the coarse gamma table with the fine table's index in the IRLS weight"
        "round(precision_of_stored_gammas * squared_residual / squared_sigma_max_2)"
        "round(precision_of_stored_incomplete_gammas * squared_residual / squared_sigma_max_2) /* (HomLib) */"
        "stored_gamma_number" "stored_incomplete_gamma_number"
        "stored_gamma_values[x]" "stored_complete_gamma_values[x] /* (HomLib) */")
    # The original MAGSAC (sigmaConsensus) reads all_residuals.back() even when no point is closer
    # to the model than sigma_max, so that the vector is empty: it reads 16 bytes before the vector's
    # buffer, which crashes when that memory isn't mapped. The copy rejects the model then, as
    # danini/magsac#53 does. Not through homlib_fix_magsac: its texts can't have semicolons.
    set(_from "\tstd::sort(all_residuals.begin(), all_residuals.end(), comparator);\n")
    string(FIND "${_magsac_fixed}" "${_from}" _at)
    if(_at EQUAL -1 OR _magsac_fixed MATCHES "if \\(all_residuals\\.empty\\(\\)\\)")
        message(STATUS "MAGSAC: magsac.h no longer reads the last residual of an empty list, skipping that fix")
    else()
        string(REPLACE "${_from}" "${_from}\n\t// (HomLib) No point is closer to the model than the maximum threshold.\n\tif (all_residuals.empty())\n\t\treturn false;\n" _magsac_fixed "${_magsac_fixed}")
    endif()
    # MAGSAC++'s gamma tables (GC-RANSAC's gamma_values.cpp) are those of 4 degrees of freedom, and
    # HomLib's residual has 2 (HomLibMAGSACEstimator): the copy reads HomLib's tables of 2
    # (magsac_gamma_values.h). The estimator's constants assume them, so this fix is required.
    homlib_fix_magsac("reads the gamma tables of gamma_values.cpp"
        "#include \"gamma_values.cpp\""
        "#include \"gamma_values.cpp\"\n#include \"magsac_gamma_values.h\"  // (HomLib: the tables of 2 degrees of freedom)"
        "stored_complete_gamma_values" "HomLib::magsac_gamma::complete"
        "stored_lower_incomplete_gamma_values" "HomLib::magsac_gamma::lower"
        "stored_incomplete_gamma_number" "HomLib::magsac_gamma::number"
        "precision_of_stored_incomplete_gammas" "HomLib::magsac_gamma::precision")
    # Whatever magsac.h becomes, it must not read a table of 4 degrees of freedom any more
    string(REGEX MATCH "stored_[a-z_]*gamma_values" _left "${_magsac_fixed}")
    if(_left)
        message(FATAL_ERROR "MAGSAC: magsac.h still reads ${_left} of gamma_values.cpp (4 degrees of "
            "freedom): update the fixes in ${CMAKE_CURRENT_LIST_FILE}")
    endif()
    # configure_file only writes magsac.h when its content changes, so that a new configure doesn't
    # recompile the files that include it.
    file(WRITE ${_magsac_fixed_dir}/magsac.h.in "${_magsac_fixed}")
    configure_file(${_magsac_fixed_dir}/magsac.h.in ${_magsac_fixed_dir}/magsac.h COPYONLY)
    message(STATUS "MAGSAC: using a fixed copy of magsac.h in ${_magsac_fixed_dir}")
    set(MAGSAC_INCLUDE_DIR ${_magsac_fixed_dir} ${MAGSAC_INCLUDE_DIR})
endif()

# Fixed copies of RansacLib's headers (LO-MSAC, in the tests, examples and Python bindings), in a
# directory searched before the original one. When a header no longer has what its fix replaces
# (fixed upstream), the original is used and CMake says so.
set(_ransaclib_dir ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/RansacLib)
set(_ransaclib_fixed_dir ${CMAKE_CURRENT_BINARY_DIR}/ransaclib_fixed)
set(_ransaclib_fixed_any FALSE)
# homlib_write_ransaclib_header(<header> <original> <fixed> <what the original does>)
function(homlib_write_ransaclib_header name original fixed why)
    if(fixed STREQUAL original)
        file(REMOVE ${_ransaclib_fixed_dir}/RansacLib/${name} ${_ransaclib_fixed_dir}/RansacLib/${name}.in)
        message(STATUS "RansacLib: ${name} no longer ${why}, using it as is "
            "(the workaround in ${CMAKE_CURRENT_LIST_FILE} is no longer needed)")
    else()
        # configure_file only writes the header when its content changes, so that a new configure
        # doesn't recompile the files that include it.
        file(WRITE ${_ransaclib_fixed_dir}/RansacLib/${name}.in "${fixed}")
        configure_file(${_ransaclib_fixed_dir}/RansacLib/${name}.in ${_ransaclib_fixed_dir}/RansacLib/${name} COPYONLY)
        message(STATUS "RansacLib: using a fixed copy of ${name} in ${_ransaclib_fixed_dir}")
        set(_ransaclib_fixed_any TRUE PARENT_SCOPE)
    endif()
endfunction()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    ${_ransaclib_dir}/RansacLib/utils.h ${_ransaclib_dir}/RansacLib/ransac.h)
# NumRequiredIterations (utils.h, twice) converts the required number of iterations to uint32_t
# before comparing it with max_iterations: above 2^32 the conversion is undefined, and on x86-64 it
# wraps, so LO-MSAC can stop early (tsattler/RansacLib#24). The copy compares first.
file(READ ${_ransaclib_dir}/RansacLib/utils.h _ransaclib_utils)
# A regular expression rather than the exact text, to also match CRLF line endings
string(REGEX REPLACE
    "uint32_t num_req_iterations =[ \t\r\n]+std::min\\(static_cast<uint32_t>\\(num_iters\\), max_iterations\\);"
    "// Compare in double before converting: num_iters can exceed UINT32_MAX, and\n  // converting it first is undefined (it wraps on x86-64). Not std::min, which\n  // would return a NaN num_iters; this gives max_iterations for NaN and inf.\n  uint32_t num_req_iterations =\n      num_iters < max_iterations ? static_cast<uint32_t>(num_iters) : max_iterations;"
    _ransaclib_utils_fixed "${_ransaclib_utils}")
homlib_write_ransaclib_header(utils.h "${_ransaclib_utils}" "${_ransaclib_utils_fixed}"
    "converts the iteration count before clamping it")
# LO-MSAC (ransac.h, twice) passes NumRequiredIterations the inlier ratio I / N, which it raises to
# the sample size m: (I / N)^m is the probability that a sample is all inliers if its m data are
# drawn with replacement. They are drawn without replacement, and the probability is smaller,
# prod_{i < m} (I - i) / (N - i): with few inliers, LO-MSAC stops too early (Schönberger, Larsson
# and Pollefeys, "Fixing the RANSAC Stopping Criterion", 2025). The copy passes I and N to
# HomLib::num_required_iterations (HomLib/robust/ransac_stopping.h), which uses the exact
# probability. (Hybrid RANSAC, hybrid_ransac.h, has the same approximation; HomLib doesn't use it.)
file(READ ${_ransaclib_dir}/RansacLib/ransac.h _ransaclib_ransac)
set(_ransaclib_call "utils::NumRequiredIterations\\([ \t\r\n]*stats\\.inlier_ratio,")
string(REGEX MATCHALL "${_ransaclib_call}" _ransaclib_calls "${_ransaclib_ransac}")
list(LENGTH _ransaclib_calls _ransaclib_call_count)
if(_ransaclib_call_count EQUAL 0)
    set(_ransaclib_ransac_fixed "${_ransaclib_ransac}")
elseif(_ransaclib_call_count EQUAL 2)
    string(REGEX REPLACE "${_ransaclib_call}"
        "HomLib::num_required_iterations(  // (HomLib: the exact probability)\n            stats.best_num_inliers, kNumData,"
        _ransaclib_ransac_fixed "${_ransaclib_ransac}")
    string(REPLACE "#include <RansacLib/utils.h>"
        "#include <RansacLib/utils.h>\n#include \"ransac_stopping.h\"  // (HomLib)"
        _ransaclib_ransac_fixed "${_ransaclib_ransac_fixed}")
else()
    message(FATAL_ERROR "RansacLib: ransac.h now computes the iteration count from the inlier ratio "
        "${_ransaclib_call_count} times, the fix in ${CMAKE_CURRENT_LIST_FILE} expects 2")
endif()
homlib_write_ransaclib_header(ransac.h "${_ransaclib_ransac}" "${_ransaclib_ransac_fixed}"
    "computes the iteration count from the inlier ratio")
if(_ransaclib_fixed_any)
    set(RANSACLIB_INCLUDE_DIR ${_ransaclib_fixed_dir} ${_ransaclib_dir})
else()
    file(REMOVE_RECURSE ${_ransaclib_fixed_dir})
    set(RANSACLIB_INCLUDE_DIR ${_ransaclib_dir})
endif()


set(HOMLIB_INCLUDE_DIRS
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/includes/HomLib
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/helpers
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/robust
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/cai_pami_2025
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/dlt
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/fitzgibbon_cvpr_2001
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/kukelova_cvpr_2015
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/nakano_icpr_2025
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/valtonenornhag_icpr_2020
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/valtonenornhag_wacv_2021
    ${CMAKE_CURRENT_SOURCE_DIR}/HomLib/solvers/wadenback_3dv_2026
)

add_subdirectory(HomLib)

option(BUILD_EXAMPLES "Build examples" ON)
option(BUILD_TESTS "Build tests" ON)

if(BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(BUILD_TESTS)
    add_subdirectory(tests)
endif()

if(SKBUILD)
    add_subdirectory(python)
endif()
