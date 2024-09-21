// Copyright (c) 2024 pseudofractal
#ifndef INCLUDE_ODEYSSEUS_SOLVERS_H_
#define INCLUDE_ODEYSSEUS_SOLVERS_H_

#include "odeysseus/hamiltonian.h"
#include "odeysseus/problem.h"
#include "odeysseus/solution.h"

/**
 * @file solvers.h
 * @brief Public API for all available ODE solvers.
 * @author pseudofractal
 * @date 2024-04-21
 */

#ifdef __cplusplus
// No name mangling
extern "C" {
#endif

/**
 * @brief Solves an IVP using the explicit Forward Euler method.
 *
 * This is a first-order method, simple but often unstable. It is suitable for
 * quick prototypes or non-stiff problems where high accuracy is not required.
 *
 * @param problem The initial value problem to solve. Must not be NULL.
 * @param step_size The constant step size `h` for integration. Must be
 * positive.
 * @param t_final The final time to integrate to. Must be greater than the
 * problem's initial time.
 * @return A pointer to an `ode_solution_t` containing the results, or NULL on
 * failure. The caller is responsible for freeing the solution with
 * `ode_solution_destroy`.
 */
ode_solution_t *ode_solve_forward_euler(const ode_problem_t *problem,
                                        double step_size, double t_final);

/**
 * @brief Solves an IVP using the implicit Backward Euler method.
 *
 * This is a first-order implicit method, making it A-stable and highly
 * suitable for "stiff" differential equations where explicit methods would
 * fail or require prohibitively small step sizes.
 *
 * @note At each time step, this solver must iteratively find a solution to an
 * algebraic equation. This implementation uses a simple fixed-point iteration.
 *
 * @param problem The initial value problem to solve. Must not be NULL.
 * @param step_size The constant step size `h` for integration. Must be
 * positive.
 * @param t_final The final time to integrate to. Must be greater than the
 * problem's initial time.
 * @return A pointer to an `ode_solution_t` containing the results, or NULL on
 * failure. The caller is responsible for freeing the solution with
 * `ode_solution_destroy`.
 */
ode_solution_t *ode_solve_backward_euler(const ode_problem_t *problem,
                                         double step_size, double t_final);

/**
 * @brief Solves an IVP using the classic 4th-order Runge-Kutta method.
 *
 * This is a fourth-order, fixed-step-size method. It offers a good balance
 * between accuracy and computational cost for a wide variety of non-stiff
 * problems.
 *
 * @param problem The initial value problem to solve. Must not be NULL.
 * @param step_size The constant step size `h` for integration. Must be
 * positive.
 * @param t_final The final time to integrate to. Must be greater than the
 * problem's initial time.
 * @return A pointer to an `ode_solution_t` containing the results, or NULL on
 * failure. The caller is responsible for freeing the solution with
 * `ode_solution_destroy`.
 */
ode_solution_t *ode_solve_rk4(const ode_problem_t *problem, double step_size,
                              double t_final);

/**
 * @brief Solves an IVP using the adaptive Dormand-Prince 5(4) method.
 *
 * This is a fifth-order adaptive-step method with a fourth-order embedded
 * error estimator (hence "5(4)"). It is the standard algorithm used in many
 * scientific computing packages (e.g., MATLAB's ode45) for non-stiff problems.
 *
 * The step size is automatically adjusted to meet the user-specified
 * tolerances, providing an efficient and accurate solution.
 *
 * @param problem The initial value problem to solve. Must not be NULL.
 * @param t_final The final time to integrate to. Must be greater than the
 * problem's initial time.
 * @param h_initial The initial guess for the step size. A reasonable value is
 * often `(t_final - t_initial) / 100.0`.
 * @param tol_abs The absolute error tolerance.
 * @param tol_rel The relative error tolerance. The error at each step is
 * controlled to be less than `tol_abs + tol_rel * |y|`.
 * @return A pointer to an `ode_solution_t` containing the results, or NULL on
 * failure. The caller is responsible for freeing the solution with
 * `ode_solution_destroy`.
 */
ode_solution_t *ode_solve_dopri5(const ode_problem_t *problem, double t_final,
                                 double h_initial, double tol_abs,
                                 double tol_rel);

/**
 * @brief Solves a Hamiltonian IVP using the Symplectic Euler method.
 *
 * @details This is a first-order, explicit symplectic integrator. Unlike
 * standard integrators, it is designed to conserve the symplectic form of
 * Hamiltonian systems, which results in excellent long-term energy stability
 * (the energy does not systematically drift). It is the method of choice for
 * many problems in mechanics and astronomy.
 *
 * The full state vector in the returned `ode_solution_t` is arranged as
 * `[q_0, q_1, ..., p_0, p_1, ...]`.
 *
 * @param problem The Hamiltonian problem to solve. Must not be NULL.
 * @param step_size The constant step size `h` for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to an `ode_solution_t`, or NULL on failure.
 */
#include "odeysseus/hamiltonian.h"
#include "odeysseus/problem.h"
#include "odeysseus/solution.h"

/**
 * @brief Solves an ordinary differential equation using the Forward Euler
 * method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_forward_euler(const ode_problem_t *problem,
                                        double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using the explicit Midpoint
 * method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_midpoint(const ode_problem_t *problem,
                                   double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using Heun's method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_heun(const ode_problem_t *problem, double step_size,
                               double t_final);

/**
 * @brief Solves an ordinary differential equation using Ralston's method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_ralston(const ode_problem_t *problem,
                                  double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using the 4th-order
 * Runge-Kutta method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_rk4(const ode_problem_t *problem, double step_size,
                              double t_final);

/**
 * @brief Solves an ordinary differential equation using the 4-step
 * Adams-Bashforth method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_adams_bashforth4(const ode_problem_t *problem,
                                           double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using the 4-step
 * Adams-Moulton method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_adams_moulton4(const ode_problem_t *problem,
                                         double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using the 4th-order
 * Adams-Bashforth-Moulton Predictor-Corrector method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_adams_pc4(const ode_problem_t *problem,
                                    double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using the implicit Backward
 * Euler method.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_backward_euler(const ode_problem_t *problem,
                                         double step_size, double t_final);

/**
 * @brief Solves an ordinary differential equation using the Implicit
 * Trapezoidal Rule.
 *
 * @param problem The ODE problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_implicit_trapezoidal(const ode_problem_t *problem,
                                               double step_size,
                                               double t_final);

/**
 * @brief Solves an ordinary differential equation using the adaptive
 * Dormand-Prince 5(4) method.
 *
 * @param problem The ODE problem to solve.
 * @param t_final The final time to integrate to.
 * @param h_initial The initial step size.
 * @param tol_abs The absolute error tolerance.
 * @param tol_rel The relative error tolerance.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_dopri5(const ode_problem_t *problem, double t_final,
                                 double h_initial, double tol_abs,
                                 double tol_rel);

/**
 * @brief Solves a Hamiltonian system using the Symplectic Euler method.
 *
 * @param problem The Hamiltonian problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *
ode_solve_symplectic_euler(const ode_hamiltonian_problem_t *problem,
                           double step_size, double t_final);

/**
 * @brief Solves a Hamiltonian system using the Leapfrog method.
 *
 * @param problem The Hamiltonian problem to solve.
 * @param step_size The fixed step size to use for integration.
 * @param t_final The final time to integrate to.
 * @return A pointer to the solution object, or NULL on failure.
 */
ode_solution_t *ode_solve_leapfrog(const ode_hamiltonian_problem_t *problem,
                                   double step_size, double t_final);

#ifdef __cplusplus
}
#endif

#endif // INCLUDE_ODEYSSEUS_SOLVERS_H_
