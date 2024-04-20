# Create executables for test
add_executable(core_tests test_problem.c)

# Link the library
target_link_libraries(core_tests PRIVATE odeysseus)

# Register this executable with CTest
add_test(NAME problem_core_test COMMAND core_tests)
