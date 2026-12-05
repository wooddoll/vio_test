# E8 own VIO pipeline (reports/E8.md): assembly layer, C++17. Numerical kernels stay in core;
# image processing (frontend/) uses OpenCV.
add_library(vio_pipeline STATIC dataset.cpp output.cpp frontend.cpp keyframes.cpp imu_hist.cpp vi_init.cpp estimator.cpp map.cpp posegraph.cpp)
target_include_directories(vio_pipeline PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(vio_pipeline PUBLIC vio_core vio_frontend)
target_compile_options(vio_pipeline PRIVATE -Wall -Wextra)
