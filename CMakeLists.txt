cmake_minimum_required (VERSION 3.5)
project (3DMCGlb LANGUAGES CXX)

set(libname "3dMCGlb")
set(exename "3dMCGlb.e")

# require C++11
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 6.0)
        message(FATAL_ERROR "Insufficient gcc version")
    endif()
endif()

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_PREFIX "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
message("prefix = " ${CMAKE_INSTALL_PREFIX})
message("rpath = " ${CMAKE_INSTALL_RPATH})

option (link_with_lib "Link executable with library" ON)
option (unittest "Build Unit tests" OFF)

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++11 -fsanitize=address")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++11")

if (unittest)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_IMPLEMENT_WITH_MAIN")
else (unittest)
    #set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_DISABLE -DNDEBUG")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_DISABLE")
endif (unittest)

# The LHAPDF that get_LHAPDF.sh builds into LHAPDF_Lib/, relative to this file, so it is the same
# in a standalone build and inside X-SCAPE (where CMAKE_HOME_DIRECTORY is X-SCAPE's top level).
# Linked by its full path: a conda environment with pythia8 also has conda-forge's lhapdf, whose
# lib/ comes first on the linker's path and whose mkPDF(string, size_t) does not match these
# headers' mkPDF(string, int): Metropolis.e then failed to link.
set(LHAPDF_LIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/LHAPDF_Lib/lib")
find_library(LHAPDF_OWN_LIBRARY NAMES LHAPDF PATHS "${LHAPDF_LIB_DIR}" NO_DEFAULT_PATH)
if (NOT LHAPDF_OWN_LIBRARY)
    message(WARNING "3dMCGlauber: no libLHAPDF in ${LHAPDF_LIB_DIR} (run get_LHAPDF.sh); "
                    "Metropolis.e links whichever LHAPDF the linker finds")
    set(LHAPDF_OWN_LIBRARY LHAPDF)
endif ()
include_directories("${CMAKE_CURRENT_SOURCE_DIR}/LHAPDF_Lib/include")
include_directories("${CMAKE_HOME_DIRECTORY}/eps09")
link_directories("${LHAPDF_LIB_DIR}")

add_subdirectory (src)
