/**
 * @file rk4.c
 * @brief Implementation of the classic 4th-order Runge-Kutta integration
 * method.
 *
 * @details This file contains the implementation for `ode_solve_rk4`, a
 * widely-used, fixed-step-size solver for ordinary differential equations.
 *
 * @section characteristics Characteristics
 * - **Explicit:** The next state is calculated based only on the current state
 *   and derivatives at intermediate points within the step.
 * - **Fourth-Order Accurate:** The global error is O(h^4), providing a good
 *   balance of accuracy and computational cost for many problems.
 * - **Four Stages:** It requires four evaluations of the ODE function `f` per
 * step.
 *
 * @section implementation_details Implementation Details
 * The implementation uses the standard "classic" RK4 coefficients (1/6, 2/6,
 * 2/6, 1/6). It pre-allocates memory for the entire solution trajectory and
 * uses temporary buffers to store the results of the four intermediate stage
 * calculations (k1, k2, k3, k4).
 *
 * @see https://en.wikipedia.org/wiki/Runge%E2%80%93Kutta_methods
 */

#include <math.h>
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>

/**
 * @brief Internal helper to create and allocate a solution struct.
 * @param num_steps The total number of steps for the solution.
 * @param dim The dimension of the system.
 * @return A pointer to an allocated solution, or NULL on failure.
 */
static ode_solution_t *create_solution(int num_steps, int dim) {
  ode_solution_t *sol = malloc(sizeof(ode_solution_t));
  if (!sol)
    return NULL;

  sol->num_steps = num_steps;
  sol->dim = dim;
  sol->times = malloc(num_steps * sizeof(double));
  sol->states = malloc(num_steps * sizeof(double *));

  if (!sol->times || !sol->states) {
    ode_solution_destroy(sol);
    return NULL;
  }

  for (int i = 0; i < num_steps; i++) {
    sol->states[i] = NULL;
  }

  for (int i = 0; i < num_steps; i++) {
    sol->states[i] = malloc(dim * sizeof(double));
    if (!sol->states[i]) {
      ode_solution_destroy(sol);
      return NULL;
    }
  }
  return sol;
}

/**
 * @brief See header ::ode_solve_rk4
 */
ode_solution_t *ode_solve_rk4(const ode_problem_t *problem, double step_size,
                              double t_final) {
  if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
    return NULL;
  }

  int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;
  int dim = problem->dim;

  ode_solution_t *solution = create_solution(num_steps, dim);
  if (!solution)
    return NULL;

  double *y_current = malloc(dim * sizeof(double));
  double *y_temp = malloc(dim * sizeof(double));
  double *k1 = malloc(dim * sizeof(double));
  double *k2 = malloc(dim * sizeof(double));
  double *k3 = malloc(dim * sizeof(double));
  double *k4 = malloc(dim * sizeof(double));

  if (!y_current || !y_temp || !k1 || !k2 || !k3 || !k4) {
    free(y_current);
    free(y_temp);
    free(k1);
    free(k2);
    free(k3);
    free(k4);
    ode_solution_destroy(solution);
    return NULL;
  }

  double t = problem->t_initial;
  memcpy(y_current, problem->y_initial, dim * sizeof(double));
  solution->times[0] = t;
  memcpy(solution->states[0], y_current, dim * sizeof(double));

  for (int i = 1; i < num_steps; i++) {
    problem->func(t, dim, y_current, k1, problem->params);

    for (int j = 0; j < dim; j++)
      y_temp[j] = y_current[j] + 0.5 * step_size * k1[j];
    problem->func(t + 0.5 * step_size, dim, y_temp, k2, problem->params);

    for (int j = 0; j < dim; j++)
      y_temp[j] = y_current[j] + 0.5 * step_size * k2[j];
    problem->func(t + 0.5 * step_size, dim, y_temp, k3, problem->params);

    for (int j = 0; j < dim; j++)
      y_temp[j] = y_current[j] + step_size * k3[j];
    problem->func(t + step_size, dim, y_temp, k4, problem->params);

    for (int j = 0; j < dim; j++) {
      y_current[j] +=
          (step_size / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
    }
    t += step_size;

    solution->times[i] = t;
    memcpy(solution->states[i], y_current, dim * sizeof(double));
  }

  free(y_current);
  free(y_temp);
  free(k1);
  free(k2);
  free(k3);
  free(k4);

  return solution;
}
