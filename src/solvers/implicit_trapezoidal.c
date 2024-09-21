/**
 * @file implicit_trapezoidal.c
 * @brief Implementation of the Implicit Trapezoidal Rule.
 *
 * @details This file contains the implementation for `ode_solve_implicit_trapezoidal`,
 * a second-order implicit solver.
 *
 * @section characteristics Characteristics
 * - **Implicit:** Requires solving an algebraic equation at each time step.
 * - **A-Stable:** Excellent for stiff differential equations.
 * - **Second-Order Accurate:** Global error is O(h^2).
 * - **Symplectic:** Preserves the geometric structure of Hamiltonian systems.
 * - **Time-Reversible:** The method is symmetric in time.
 *
 * @section implementation_details Implementation Details
 * The implicit equation is solved using a fixed-point iteration, similar to the
 * implementation of the Backward Euler method. If the iteration fails to
 * converge, the solver fails.
 *
 * @see https://en.wikipedia.org/wiki/Trapezoidal_rule_(differential_equations)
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

ode_solution_t *ode_solve_implicit_trapezoidal(
    const ode_problem_t *problem, double step_size, double t_final) {
  if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
    return NULL;
  }

  const int max_fp_iter = 100;
  const double fp_tol = 1e-9;

  int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;
  int dim = problem->dim;

  ode_solution_t *solution = create_solution(num_steps, dim);
  if (!solution)
    return NULL;

  double *y_current = malloc(dim * sizeof(double));
  double *y_next_guess = malloc(dim * sizeof(double));
  double *dydt_current = malloc(dim * sizeof(double));
  double *dydt_next = malloc(dim * sizeof(double));

  if (!y_current || !y_next_guess || !dydt_current || !dydt_next) {
    free(y_current);
    free(y_next_guess);
    free(dydt_current);
    free(dydt_next);
    ode_solution_destroy(solution);
    return NULL;
  }

  double t = problem->t_initial;
  memcpy(y_current, problem->y_initial, dim * sizeof(double));
  memcpy(solution->states[0], y_current, dim * sizeof(double));
  solution->times[0] = t;

  for (int i = 1; i < num_steps; i++) {
    problem->func(t, dim, y_current, dydt_current, problem->params);
    t += step_size;

    memcpy(y_next_guess, y_current, dim * sizeof(double));

    int iter;
    for (iter = 0; iter < max_fp_iter; iter++) {
      problem->func(t, dim, y_next_guess, dydt_next, problem->params);

      double max_change = 0.0;
      for (int j = 0; j < dim; j++) {
        double new_val = y_current[j] + 0.5 * step_size * (dydt_current[j] + dydt_next[j]);
        double change = fabs(new_val - y_next_guess[j]);
        if (change > max_change) {
          max_change = change;
        }
        y_next_guess[j] = new_val;
      }

      if (max_change < fp_tol) {
        break;
      }
    }

    if (iter == max_fp_iter) {
      free(y_current);
      free(y_next_guess);
      free(dydt_current);
      free(dydt_next);
      ode_solution_destroy(solution);
      return NULL;
    }

    memcpy(y_current, y_next_guess, dim * sizeof(double));
    memcpy(solution->states[i], y_current, dim * sizeof(double));
    solution->times[i] = t;
  }

  free(y_current);
  free(y_next_guess);
  free(dydt_current);
  free(dydt_next);

  return solution;
}
