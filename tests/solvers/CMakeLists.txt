add_executable(test_forward_euler test_forward_euler.c)
target_link_libraries(test_forward_euler PRIVATE odeysseus m)
add_test(NAME forward_euler_solver_test COMMAND test_forward_euler)

add_executable(test_symplectic_euler test_symplectic_euler.c)
target_link_libraries(test_symplectic_euler PRIVATE odeysseus m)
add_test(NAME symplectic_euler_solver_test COMMAND test_symplectic_euler)

add_executable(test_rk4 test_rk4.c)
target_link_libraries(test_rk4 PRIVATE odeysseus m)
add_test(NAME rk4_solver_test COMMAND test_rk4)

add_executable(test_backward_euler test_backward_euler.c)
target_link_libraries(test_backward_euler PRIVATE odeysseus m)
add_test(NAME backward_euler_solver_test COMMAND test_backward_euler)

add_executable(test_dopri5 test_dopri5.c)
target_link_libraries(test_dopri5 PRIVATE odeysseus m)
add_test(NAME dopri5_solver_test COMMAND test_dopri5)

add_executable(test_leapfrog test_leapfrog.c)
target_link_libraries(test_leapfrog PRIVATE odeysseus m)
add_test(NAME leapfrog_solver_test COMMAND test_leapfrog)

add_executable(test_midpoint test_midpoint.c)
target_link_libraries(test_midpoint PRIVATE odeysseus m)
add_test(NAME midpoint_solver_test COMMAND test_midpoint)

add_executable(test_implicit_trapezoidal test_implicit_trapezoidal.c)
target_link_libraries(test_implicit_trapezoidal PRIVATE odeysseus m)
add_test(NAME implicit_trapezoidal_solver_test COMMAND test_implicit_trapezoidal)

add_executable(test_heun test_heun.c)
target_link_libraries(test_heun PRIVATE odeysseus m)
add_test(NAME heun_solver_test COMMAND test_heun)

add_executable(test_ralston test_ralston.c)
target_link_libraries(test_ralston PRIVATE odeysseus m)
add_test(NAME ralston_solver_test COMMAND test_ralston)

add_executable(test_adams_bashforth test_adams_bashforth.c)
target_link_libraries(test_adams_bashforth PRIVATE odeysseus m)
add_test(NAME adams_bashforth_solver_test COMMAND test_adams_bashforth)

add_executable(test_adams_moulton test_adams_moulton.c)
target_link_libraries(test_adams_moulton PRIVATE odeysseus m)
add_test(NAME adams_moulton_solver_test COMMAND test_adams_moulton)

add_executable(test_adams_pc4 test_adams_pc4.c)
target_link_libraries(test_adams_pc4 PRIVATE odeysseus m)
add_test(NAME adams_pc4_solver_test COMMAND test_adams_pc4)