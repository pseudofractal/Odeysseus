/**
 * @file forward_euler.c
 * @brief Implementation of the Forward Euler integration method.
 *
 * @details This file contains the implementation for `ode_solve_forward_euler`,
 * a basic, fixed-step-size solver for ordinary differential equations.
 *
 * @section characteristics Characteristics
 * - **Explicit:** The next state is calculated based only on the current state.
 * - **First-Order Accurate:** The local truncation error is O(h^2), and the
 *   global error is O(h). This is not suitable for high-precision work.
 * - **Simple:** It is the simplest ODE solver to implement.
 * - **Conditionally Stable:** The method can become unstable if the step size `h`
 *   is too large, especially for stiff problems.
 *
 * @section implementation_details Implementation Details
 * The implementation is straightforward, following the rule:
 * `y_{i+1} = y_i + h * f(t_i, y_i)`. Memory for the entire solution
 * trajectory is pre-allocated for efficiency.
 *
 * @see https://en.wikipedia.org/wiki/Euler_method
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

  // Initialize pointers to NULL for safe cleanup in case of failure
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
 * @brief See header ::ode_solve_forward_euler
 */
ode_solution_t *ode_solve_forward_euler(const ode_problem_t *problem,
                                        double step_size, double t_final) {
  if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
    return NULL;
  }

  // Calculate the total number of steps, including the initial state
  int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;
  int dim = problem->dim;

  ode_solution_t *solution = create_solution(num_steps, dim);
  if (!solution)
    return NULL;

  // Allocate temporary buffers for calculations
  double *y_current = malloc(dim * sizeof(double));
  double *dydt = malloc(dim * sizeof(double));
  if (!y_current || !dydt) {
    free(y_current);
    free(dydt);
    ode_solution_destroy(solution);
    return NULL;
  }

  // Set initial conditions
  double t = problem->t_initial;
  memcpy(y_current, problem->y_initial, dim * sizeof(double));
  solution->times[0] = t;
  memcpy(solution->states[0], y_current, dim * sizeof(double));

  // Integration loop
  for (int i = 1; i < num_steps; i++) {
    problem->func(t, dim, y_current, dydt, problem->params);

    for (int j = 0; j < dim; j++) {
      y_current[j] += step_size * dydt[j];
    }
    t += step_size;

    solution->times[i] = t;
    memcpy(solution->states[i], y_current, dim * sizeof(double));
  }

  free(y_current);
  free(dydt);

  return solution;
}
