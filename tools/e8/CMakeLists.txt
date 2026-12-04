# E8 own pipeline tools (reports/E8.md)
add_executable(run_pipeline run_pipeline.cpp)
target_link_libraries(run_pipeline vio_pipeline)
target_compile_options(run_pipeline PRIVATE -Wall -Wextra)
