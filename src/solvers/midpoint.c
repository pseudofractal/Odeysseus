/**
 * @file midpoint.c
 * @brief Implementation of the explicit Midpoint integration method.
 *
 * @details This file contains the implementation for `ode_solve_midpoint`, a
 * second-order explicit Runge-Kutta method.
 *
 * @section characteristics Characteristics
 * - **Explicit:** The next state is calculated based only on the current state.
 * - **Second-Order Accurate:** The global error is O(h^2), making it a good
 *   step up from the Forward Euler method.
 * - **Two Stages:** It requires two evaluations of the ODE function `f` per step.
 *
 * @section update_rule The Update Rule
 * 1. Calculate the derivative at the start of the step: `k1 = f(t_i, y_i)`
 * 2. Use k1 to find the state at the midpoint: `y_mid = y_i + (h/2) * k1`
 * 3. Calculate the derivative at the midpoint: `k2 = f(t_i + h/2, y_mid)`
 * 4. Use the midpoint derivative to take a full step: `y_{i+1} = y_i + h * k2`
 *
 * @see https://en.wikipedia.org/wiki/Midpoint_method
 */
#include <math.h>
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>

// Internal helper for solution creation.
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
    sol->states[i] = malloc(dim * sizeof(double));
    if (!sol->states[i]) {
      sol->num_steps = i;
      ode_solution_destroy(sol);
      return NULL;
    }
  }
  return sol;
}

ode_solution_t *ode_solve_midpoint(const ode_problem_t *problem,
                                   double step_size, double t_final) {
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

  if (!y_current || !y_temp || !k1 || !k2) {
    free(y_current);
    free(y_temp);
    free(k1);
    free(k2);
    ode_solution_destroy(solution);
    return NULL;
  }

  double t = problem->t_initial;
  memcpy(y_current, problem->y_initial, dim * sizeof(double));
  solution->times[0] = t;
  memcpy(solution->states[0], y_current, dim * sizeof(double));

  for (int i = 1; i < num_steps; i++) {
    problem->func(t, dim, y_current, k1, problem->params);

    for (int j = 0; j < dim; j++) {
      y_temp[j] = y_current[j] + 0.5 * step_size * k1[j];
    }
    problem->func(t + 0.5 * step_size, dim, y_temp, k2, problem->params);

    for (int j = 0; j < dim; j++) {
      y_current[j] += step_size * k2[j];
    }
    t += step_size;

    solution->times[i] = t;
    memcpy(solution->states[i], y_current, dim * sizeof(double));
  }

  free(y_current);
  free(y_temp);
  free(k1);
  free(k2);

  return solution;
}
