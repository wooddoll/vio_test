cmake_minimum_required(VERSION 3.16)
project(vio_test LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

enable_testing()
add_subdirectory(core)

option(VIO_BUILD_TOOLS "Build evaluation tools (need Ceres, Eigen)" ON)
if(VIO_BUILD_TOOLS)
  add_subdirectory(tools/e1)
endif()

option(VIO_BUILD_FRONTEND "Build the E4 frontend and its tools (need OpenCV, Eigen)" ON)
if(VIO_BUILD_FRONTEND)
  add_subdirectory(frontend)
  add_subdirectory(tools/e4)
  add_subdirectory(tools/e7)
endif()
