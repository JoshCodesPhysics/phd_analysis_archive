cmake_minimum_required (VERSION 3.3)
project (b2dsd_acp)

list(APPEND CMAKE_MODULE_PATH "$ENV{ROOTSYS}/etc/cmake/")

file(GLOB_RECURSE b2dsd_acp_SRC src/*)
file(GLOB_RECURSE b2dsd_acp_HDR include/b2dsd_acp/*)

add_library(ampgenlib SHARED IMPORTED)
set_property(TARGET ampgenlib PROPERTY IMPORTED_LOCATION "/afs/cern.ch/work/j/jhorswil/BDD_analysis/AmpGen/build/lib/libAmpGen.so")

find_package(ROOT COMPONENTS Minuit RooFitCore RooFit RooStats Matrix Foam Gpad Tree XMLIO TMVA )
find_package(AmpGen REQUIRED)  
# find_package(Publish REQUIRED)
find_package(OpenMP)
find_package(Python3 COMPONENTS Interpreter Development)
if(NOT Python3_Development_FOUND)
  message(WARNING "Default Python installation did not provide development components. Falling back to Python 3.11.")
  set(Python3_EXECUTABLE "$ENV{CONDA_PREFIX}/bin/python3.11")
  find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
endif()


set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_DEBUG "${CMAKE_BINARY_DIR}/bin")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_RELEASE "${CMAKE_BINARY_DIR}/bin")
set(b2dsd_acp "${PROJECT_SOURCE_DIR}" CACHE STRING "b2dsd_acp")
list(APPEND CMAKE_PREFIX_PATH "$ENV{ROOTSYS}")

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -std=c++17 -Wall -Wextra -Wpedantic -Wno-unused-parameter -Wno-unused-function")

if(OpenMP_FOUND OR OpenMP_CXX_FOUND)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
else()
  message(STATUS "Not using OpenMP")
endif()

add_library(b2dsd_acp SHARED ${b2dsd_acp_SRC} ${b2dsd_acp_HDR})
target_compile_definitions(b2dsd_acp PUBLIC "b2dsd_acp=\"${b2dsd_acp}\"")
target_include_directories(b2dsd_acp PUBLIC "${CMAKE_SOURCE_DIR}/include/")
target_include_directories(b2dsd_acp PRIVATE ${ROOT_INCLUDE_DIRS}  ${Python3_INCLUDE_DIRS})
target_include_directories(b2dsd_acp SYSTEM PUBLIC "${AMPGEN_INCLUDE_DIRS} ${PUBLISH_INCLUDE_DIRS}")
target_link_libraries(b2dsd_acp PUBLIC ${ROOT_LIBRARIES} OpenMP::OpenMP_CXX  ${Python3_LIBRAIRIES}) # Publish::Publish dl gsl)
target_link_libraries(b2dsd_acp PUBLIC AmpGen::libAmpGen )

file( GLOB_RECURSE applications apps/*.cpp )

foreach( file ${applications} )
  get_filename_component( thisApplicationName ${file} NAME_WE )
  message(STATUS "Executable = ${thisApplicationName}")
  add_executable(${thisApplicationName} ${file})
  target_link_libraries(${thisApplicationName} PUBLIC b2dsd_acp)
endforeach()
