/**
 * @file heun.c
 * @brief Implementation of Heun's method (Improved Euler).
 *
 * @details This file contains the implementation for `ode_solve_heun`, a
 * second-order explicit Runge-Kutta method. It is often described as a
 * simple predictor-corrector method.
 *
 * @section characteristics Characteristics
 * - **Explicit:** The next state is calculated based only on the current state.
 * - **Second-Order Accurate:** The global error is O(h^2).
 * - **Two Stages:** It requires two evaluations of the ODE function `f` per step.
 *
 * @section update_rule The Update Rule (Predictor-Corrector Form)
 * 1. **Predictor:** Calculate a first guess for the next state using Forward Euler.
 *    `y_pred = y_i + h * f(t_i, y_i)`
 * 2. **Corrector:** Average the slope at the start (`f(t_i, y_i)`) and the predicted
 *    end (`f(t_{i+1}, y_pred)`) to take the final step.
 *    `y_{i+1} = y_i + (h/2) * (f(t_i, y_i) + f(t_{i+1}, y_pred))`
 *
 * @see https://en.wikipedia.org/wiki/Heun%27s_method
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

ode_solution_t *ode_solve_heun(const ode_problem_t *problem, double step_size,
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
  double *y_pred = malloc(dim * sizeof(double));
  double *k1 = malloc(dim * sizeof(double));
  double *k2 = malloc(dim * sizeof(double));

  if (!y_current || !y_pred || !k1 || !k2) {
    free(y_current);
    free(y_pred);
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
      y_pred[j] = y_current[j] + step_size * k1[j];
    }
    t += step_size;
    problem->func(t, dim, y_pred, k2, problem->params);

    for (int j = 0; j < dim; j++) {
      y_current[j] += 0.5 * step_size * (k1[j] + k2[j]);
    }

    solution->times[i] = t;
    memcpy(solution->states[i], y_current, dim * sizeof(double));
  }

  free(y_current);
  free(y_pred);
  free(k1);
  free(k2);

  return solution;
}
