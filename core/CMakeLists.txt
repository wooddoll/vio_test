# core library: no Eigen/Ceres/OpenCV, no exceptions/RTTI (dev_plan 1.2)
set(VIO_CORE_SRC src/arena.cpp src/opcount.cpp src/ba.cpp src/imu.cpp src/camera.cpp src/frontend.cpp src/sparse_align.cpp src/pose_only.cpp src/triangulate.cpp src/ransac2pt.cpp src/tsdf.cpp src/esdf2d.cpp src/pnp.cpp src/hamming.cpp)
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

add_executable(test_imu tests/test_imu.cpp)
target_link_libraries(test_imu vio_core)
add_test(NAME test_imu COMMAND test_imu)

add_executable(test_imu_opcount tests/test_imu.cpp)
target_link_libraries(test_imu_opcount vio_core_opcount)
add_test(NAME test_imu_opcount COMMAND test_imu_opcount)

add_executable(test_frontend tests/test_frontend.cpp)
target_link_libraries(test_frontend vio_core)
add_test(NAME test_frontend COMMAND test_frontend)

add_executable(test_sparse_align tests/test_sparse_align.cpp)
target_link_libraries(test_sparse_align vio_core)
add_test(NAME test_sparse_align COMMAND test_sparse_align)

add_executable(test_pose_only tests/test_pose_only.cpp)
target_link_libraries(test_pose_only vio_core)
add_test(NAME test_pose_only COMMAND test_pose_only)

add_executable(test_pose_only_opcount tests/test_pose_only.cpp)
target_link_libraries(test_pose_only_opcount vio_core_opcount)
add_test(NAME test_pose_only_opcount COMMAND test_pose_only_opcount)

add_executable(test_triangulate tests/test_triangulate.cpp)
target_link_libraries(test_triangulate vio_core)
add_test(NAME test_triangulate COMMAND test_triangulate)

add_executable(test_triangulate_opcount tests/test_triangulate.cpp)
target_link_libraries(test_triangulate_opcount vio_core_opcount)
add_test(NAME test_triangulate_opcount COMMAND test_triangulate_opcount)

add_executable(test_ransac2pt tests/test_ransac2pt.cpp)
target_link_libraries(test_ransac2pt vio_core)
add_test(NAME test_ransac2pt COMMAND test_ransac2pt)

add_executable(test_ransac2pt_opcount tests/test_ransac2pt.cpp)
target_link_libraries(test_ransac2pt_opcount vio_core_opcount)
add_test(NAME test_ransac2pt_opcount COMMAND test_ransac2pt_opcount)

add_executable(test_mapping tests/test_mapping.cpp)
target_link_libraries(test_mapping vio_core)
add_test(NAME test_mapping COMMAND test_mapping)

add_executable(test_mapping_opcount tests/test_mapping.cpp)
target_link_libraries(test_mapping_opcount vio_core_opcount)
add_test(NAME test_mapping_opcount COMMAND test_mapping_opcount)

add_executable(test_pnp tests/test_pnp.cpp)
target_link_libraries(test_pnp vio_core)
add_test(NAME test_pnp COMMAND test_pnp)

add_executable(test_pnp_opcount tests/test_pnp.cpp)
target_link_libraries(test_pnp_opcount vio_core_opcount)
add_test(NAME test_pnp_opcount COMMAND test_pnp_opcount)

add_executable(test_hamming tests/test_hamming.cpp)
target_link_libraries(test_hamming vio_core)
add_test(NAME test_hamming COMMAND test_hamming)
