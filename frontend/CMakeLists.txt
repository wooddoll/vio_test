# E4 frontend: image processing with OpenCV (dev_plan 1.2: allowed for KLT / corner detection)
find_package(OpenCV REQUIRED COMPONENTS core imgproc video features2d imgcodecs)

add_library(vio_frontend STATIC klt_tracker.cpp)
target_include_directories(vio_frontend PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${OpenCV_INCLUDE_DIRS})
target_link_libraries(vio_frontend PUBLIC ${OpenCV_LIBS})
target_compile_options(vio_frontend PRIVATE -Wall -Wextra)
