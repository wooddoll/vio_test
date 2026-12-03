# core library: no Eigen/Ceres/OpenCV, no exceptions/RTTI (dev_plan 1.2)
set(VIO_CORE_SRC src/arena.cpp src/opcount.cpp src/ba.cpp)
set(VIO_CORE_FLAGS -fno-exceptions -fno-rtti -Wall -Wextra)

add_library(vio_core STATIC ${VIO_CORE_SRC})
target_include_directories(vio_core PUBLIC include)
target_compile_options(vio_core PRIVATE ${VIO_CORE_FLAGS})

# Instrumented build: vio::real counts operations per phase.
add_library(vio_core_opcount STATIC ${VIO_CORE_SRC})
target_include_directories(vio_core_opcount PUBLIC include)
target_compile_definitions(vio_core_opcount PUBLIC VIO_OPCOUNT)
target_compile_options(vio_core_opcount PRIVATE ${VIO_CORE_FLAGS})

add_executable(test_core tests/test_core.cpp)
target_link_libraries(test_core vio_core)
add_test(NAME test_core COMMAND test_core)

add_executable(test_core_opcount tests/test_core.cpp)
target_link_libraries(test_core_opcount vio_core_opcount)
add_test(NAME test_core_opcount COMMAND test_core_opcount)
