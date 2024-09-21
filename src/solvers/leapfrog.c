/**
 * @file leapfrog.c
 * @brief Implementation of the Leapfrog integration method (Position Verlet).
 *
 * @details This file contains the implementation for `ode_solve_leapfrog`, a
 * second-order symplectic integrator for Hamiltonian systems.
 *
 * @section characteristics Characteristics
 * - **Symplectic:** It preserves the symplectic structure of Hamiltonian systems,
 *   making it excellent for long-term simulations of physical systems where
 *   energy conservation is critical.
 * - **Second-Order Accurate:** The global error is O(h^2), which is an
 *   improvement over the first-order Symplectic Euler method.
 * - **Time-Reversible:** The method is symmetric in time.
 *
 * @section update_rule The Update Rule (Position Verlet)
 * The Leapfrog method involves half-step updates for momentum and full-step
 * updates for position, "leaping" over each other.
 * 1. Update momentum by a half step: `p_{i+1/2} = p_i + (h/2) * F(q_i)`
 * 2. Update position by a full step: `q_{i+1} = q_i + h * V(p_{i+1/2})`
 * 3. Update momentum by the second half step: `p_{i+1} = p_{i+1/2} + (h/2) * F(q_{i+1})`
 * (Where F = dp/dt and V = dq/dt)
 *
 * @see https://en.wikipedia.org/wiki/Leapfrog_integration
 */
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// Internal helper for solution creation.
static ode_solution_t *create_solution(int num_steps, int dim) {
  ode_solution_t *sol = malloc(sizeof(ode_solution_t));
  if (!sol)
    return NULL;
  sol->num_steps = num_steps;
  sol->dim = 2 * dim;
  sol->times = malloc(num_steps * sizeof(double));
  sol->states = malloc(num_steps * sizeof(double *));
  if (!sol->times || !sol->states) {
    ode_solution_destroy(sol);
    return NULL;
  }
  for (int i = 0; i < num_steps; i++) {
    sol->states[i] = malloc((2 * dim) * sizeof(double));
    if (!sol->states[i]) {
      sol->num_steps = i;
      ode_solution_destroy(sol);
      return NULL;
    }
  }
  return sol;
}

ode_solution_t *ode_solve_leapfrog(const ode_hamiltonian_problem_t *problem,
                                   double step_size, double t_final) {
  if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
    return NULL;
  }

  int dim = problem->dim;
  int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;

  ode_solution_t *solution = create_solution(num_steps, dim);
  if (!solution)
    return NULL;

  double *q_current = malloc(dim * sizeof(double));
  double *p_current = malloc(dim * sizeof(double));
  double *p_half = malloc(dim * sizeof(double));
  double *dqdt = malloc(dim * sizeof(double));
  double *dpdt = malloc(dim * sizeof(double));

  if (!q_current || !p_current || !p_half || !dqdt || !dpdt) {
    free(q_current);
    free(p_current);
    free(p_half);
    free(dqdt);
    free(dpdt);
    ode_solution_destroy(solution);
    return NULL;
  }

  double t = problem->t_initial;
  memcpy(q_current, problem->q_initial, dim * sizeof(double));
  memcpy(p_current, problem->p_initial, dim * sizeof(double));

  memcpy(solution->states[0], q_current, dim * sizeof(double));
  memcpy(solution->states[0] + dim, p_current, dim * sizeof(double));
  solution->times[0] = t;

  for (int i = 1; i < num_steps; i++) {
    // 1. Update momentum by a half step
    problem->p_dot_func(t, dim, q_current, p_current, dpdt, problem->params);
    for (int j = 0; j < dim; j++) {
      p_half[j] = p_current[j] + 0.5 * step_size * dpdt[j];
    }

    t += step_size;

    // 2. Update position by a full step using p_half
    problem->q_dot_func(t, dim, q_current, p_half, dqdt, problem->params);
    for (int j = 0; j < dim; j++) {
      q_current[j] += step_size * dqdt[j];
    }

    // 3. Update momentum by the second half step using new q
    problem->p_dot_func(t, dim, q_current, p_half, dpdt, problem->params);
    for (int j = 0; j < dim; j++) {
      p_current[j] = p_half[j] + 0.5 * step_size * dpdt[j];
    }

    memcpy(solution->states[i], q_current, dim * sizeof(double));
    memcpy(solution->states[i] + dim, p_current, dim * sizeof(double));
    solution->times[i] = t;
  }

  free(q_current);
  free(p_current);
  free(p_half);
  free(dqdt);
  free(dpdt);

  return solution;
}
