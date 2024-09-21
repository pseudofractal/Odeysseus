/**
 * @file problem.c
 * @brief Implementation of functions for creating and destroying an
 * ode_problem_t.
 */
#include <odeysseus/problem.h>
#include <stdlib.h>
#include <string.h>

/**
 * @brief See header ::ode_problem_create
 */
ode_problem_t *ode_problem_create(ode_function_t func, double t_initial,
                                  const double y_initial[], int dim,
                                  void *params) {
  if (!func || !y_initial || dim <= 0) {
    return NULL;
  }

  ode_problem_t *problem = malloc(sizeof(ode_problem_t));
  if (!problem) {
    return NULL;
  }

  problem->y_initial = malloc(dim * sizeof(double));
  if (!problem->y_initial) {
    free(problem);
    return NULL;
  }

  problem->func = func;
  problem->t_initial = t_initial;
  memcpy(problem->y_initial, y_initial, dim * sizeof(double));
  problem->dim = dim;
  problem->params = params;

  return problem;
}

/**
 * @brief See header ::ode_problem_destroy
 */
void ode_problem_destroy(ode_problem_t *problem) {
  if (problem) {
    free(problem->y_initial);
    free(problem);
  }
}
