/**
 * @file symplectic_euler.c
 * @brief Implementation of the Symplectic Euler integration method.
 *
 * @details This file implements the `ode_solve_symplectic_euler` function.
 * This solver is specifically designed for Hamiltonian systems.
 *
 * @section characteristics Characteristics
 * - **Symplectic:** It preserves the symplectic structure of the phase space for
 *   Hamiltonian systems, leading to excellent long-term energy stability.
 * - **First-Order Accuracy:** Like other Euler methods, it is first-order accurate.
 * - **Explicit:** Despite its name containing "Euler", it is an explicit method
 *   that does not require solving equations.
 *
 * @section update_rule The Update Rule
 * For a state `(q, p)` and step size `h`, the update proceeds in two steps:
 * 1. Update momentum: `p_{i+1} = p_i + h * (dp/dt)(t_i, q_i, p_i)`
 * 2. Update position: `q_{i+1} = q_i + h * (dq/dt)(t_i, q_i, p_{i+1})`
 * The key is that the position update uses the *newly computed* momentum.
 *
 * @section solution_format Solution State Vector
 * The solver combines the `q` and `p` vectors into a single state vector `y`
 * in the final `ode_solution_t` struct. The dimension of this final vector is
 * `2 * dim`. The layout is: `y = [q_0, ..., q_{dim-1}, p_0, ..., p_{dim-1}]`.
 *
 * @see https://en.wikipedia.org/wiki/Symplectic_Euler_method
 * @see https://en.wikipedia.org/wiki/Hamiltonian_mechanics
 */
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// Internal helper for solution creation.
static ode_solution_t *create_solution(int num_steps, int dim) {
  // Note: The final dimension is 2*dim for [q, p]
  ode_solution_t *sol = malloc(sizeof(ode_solution_t));
  if (!sol)
    return NULL;
  sol->num_steps = num_steps;
  sol->dim = 2 * dim; // Here is the key difference!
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

/**
 * @brief See header ::ode_solve_symplectic_euler
 */
ode_solution_t *
ode_solve_symplectic_euler(const ode_hamiltonian_problem_t *problem,
                           double step_size, double t_final) {
  if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
    return NULL;
  }

  int dim = problem->dim;
  int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;

  // The final solution object will have 2*dim dimensions.
  ode_solution_t *solution = create_solution(num_steps, dim);
  if (!solution)
    return NULL;

  double *q_current = malloc(dim * sizeof(double));
  double *p_current = malloc(dim * sizeof(double));
  double *dqdt = malloc(dim * sizeof(double));
  double *dpdt = malloc(dim * sizeof(double));
  if (!q_current || !p_current || !dqdt || !dpdt) {
    free(q_current);
    free(p_current);
    free(dqdt);
    free(dpdt);
    ode_solution_destroy(solution);
    return NULL;
  }

  double t = problem->t_initial;
  memcpy(q_current, problem->q_initial, dim * sizeof(double));
  memcpy(p_current, problem->p_initial, dim * sizeof(double));

  // Store initial state in the combined [q, p] format
  memcpy(solution->states[0], q_current, dim * sizeof(double));
  memcpy(solution->states[0] + dim, p_current, dim * sizeof(double));
  solution->times[0] = t;

  for (int i = 1; i < num_steps; i++) {
    // 1. Update momentum using current q and p.
    problem->p_dot_func(t, dim, q_current, p_current, dpdt, problem->params);
    for (int j = 0; j < dim; j++) {
      p_current[j] += step_size * dpdt[j];
    }

    t += step_size; // Advance time after first half-step

    // 2. Update position using current q and NEW p.
    problem->q_dot_func(t, dim, q_current, p_current, dqdt, problem->params);
    for (int j = 0; j < dim; j++) {
      q_current[j] += step_size * dqdt[j];
    }

    // Store the new state
    memcpy(solution->states[i], q_current, dim * sizeof(double));
    memcpy(solution->states[i] + dim, p_current, dim * sizeof(double));
    solution->times[i] = t;
  }

  free(q_current);
  free(p_current);
  free(dqdt);
  free(dpdt);

  return solution;
}
