# E4 frontend tools (OpenCV, Eigen allowed on the tool side)
find_package(Eigen3 REQUIRED)
add_executable(track_bench track_bench.cpp)
target_link_libraries(track_bench vio_frontend vio_core Eigen3::Eigen)
