file(GLOB_RECURSE ODEYSSEUS_SOURCES "*.c")
add_library(odeysseus STATIC ${ODEYSSEUS_SOURCES})
target_include_directories(odeysseus PUBLIC ../include)
target_link_libraries(odeysseus PUBLIC m)
