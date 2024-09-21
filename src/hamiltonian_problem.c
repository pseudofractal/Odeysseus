/**
 * @file hamiltonian_problem.c
 * @brief Implements create/destroy functions for Hamiltonian problems.
 */
#include <odeysseus/hamiltonian.h>
#include <stdlib.h>
#include <string.h>

/**
 * @brief See header ::ode_hamiltonian_problem_create
 */
ode_hamiltonian_problem_t *ode_hamiltonian_problem_create(
    ode_hamiltonian_func_t p_dot_func, ode_hamiltonian_func_t q_dot_func,
    double t_initial, const double q_initial[], const double p_initial[],
    int dim, void *params) {
  if (!p_dot_func || !q_dot_func || !q_initial || !p_initial || dim <= 0) {
    return NULL;
  }

  ode_hamiltonian_problem_t *prob = malloc(sizeof(ode_hamiltonian_problem_t));
  if (!prob)
    return NULL;

  prob->q_initial = malloc(dim * sizeof(double));
  prob->p_initial = malloc(dim * sizeof(double));
  if (!prob->q_initial || !prob->p_initial) {
    free(prob->q_initial);
    free(prob->p_initial);
    free(prob);
    return NULL;
  }

  prob->p_dot_func = p_dot_func;
  prob->q_dot_func = q_dot_func;
  prob->t_initial = t_initial;
  memcpy(prob->q_initial, q_initial, dim * sizeof(double));
  memcpy(prob->p_initial, p_initial, dim * sizeof(double));
  prob->dim = dim;
  prob->params = params;

  return prob;
}

/**
 * @brief See header ::ode_hamiltonian_problem_destroy
 */
void ode_hamiltonian_problem_destroy(ode_hamiltonian_problem_t *problem) {
  if (problem) {
    free(problem->q_initial);
    free(problem->p_initial);
    free(problem);
  }
}
