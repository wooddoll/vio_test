# E1 evaluation tools (reference solver uses Ceres/Eigen: allowed on the tool side)
find_package(Ceres 2.1 REQUIRED)

add_executable(e1_run e1_run.cpp)
target_link_libraries(e1_run vio_core Ceres::ceres)

# same runner linked against the instrumented core: adds per-phase op counts
add_executable(e1_ops e1_run.cpp)
target_link_libraries(e1_ops vio_core_opcount Ceres::ceres)
