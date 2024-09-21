/**
 * @file backward_euler.c
 * @brief Implementation of the implicit Backward Euler integration method.
 *
 * @details This file provides the implementation for `ode_solve_backward_euler`,
 * a first-order, implicit numerical solver for ordinary differential equations.
 *
 * @section characteristics Characteristics
 * - **Implicit:** The method is defined by `y_{i+1} = y_i + h * f(t_{i+1}, y_{i+1})`,
 *   which requires solving for `y_{i+1}` at each step.
 * - **A-Stable:** Its key advantage is A-stability, which allows it to remain
 *   numerically stable even with large step sizes when applied to stiff ODEs.
 * - **First-Order Accuracy:** The global error is O(h), so it is not suitable
 *   for problems requiring high precision.
 *
 * @section implementation_details Implementation Details
 * To solve the implicit equation, this implementation uses a **Fixed-Point Iteration**
 * method. At each time step, it iteratively refines a guess for `y_{i+1}` until
 * the change between successive guesses is below a specified tolerance. If the
 * iteration fails to converge, the entire solve is aborted.
 *
 * @see https://en.wikipedia.org/wiki/Backward_Euler_method
 * @see https://en.wikipedia.org/wiki/Stiff_equation
 */
#include <math.h>
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>

/**
 * @internal
 * @brief Allocates and initializes an `ode_solution_t` struct.
 *
 * This is an internal helper function that handles the memory allocation for
 * the solution structure and all of its internal arrays (`times` and `states`).
 * It performs robust error checking to ensure that it cleans up any partially
 * allocated memory in case of a failure.
 *
 * @param num_steps The total number of time steps (rows) to allocate for.
 * @param dim The dimension of the ODE system (columns) to allocate for.
 * @return A pointer to a newly allocated `ode_solution_t`, or `NULL` if any
 *         memory allocation fails.
 */
static ode_solution_t *create_solution(int num_steps, int dim) {
  ode_solution_t *solution = malloc(sizeof(ode_solution_t));
  if (!solution)
    return NULL;

  solution->num_steps = num_steps;
  solution->dim = dim;
  solution->times = malloc(num_steps * sizeof(double));
  solution->states = malloc(num_steps * sizeof(double *));

  if (!solution->times || !solution->states) {
    ode_solution_destroy(solution);
    return NULL;
  }

  // Allocate each row of the states matrix
  for (int i = 0; i < num_steps; i++) {
    solution->states[i] = malloc(dim * sizeof(double));
    if (!solution->states[i]) {
      // If a row allocation fails, we must free all previously allocated rows.
      // We adjust num_steps to the number of successfully allocated rows
      // so the destroy function knows what to clean up.
      solution->num_steps = i;
      ode_solution_destroy(solution);
      return NULL;
    }
  }
  return solution;
}

/**
 * @brief See header ::ode_solve_backward_euler
 */
ode_solution_t *ode_solve_backward_euler(const ode_problem_t *problem,
                                         double step_size, double t_final) {
  if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
    return NULL;
  }

  // --- Fixed-Point Iteration Parameters ---
  // The maximum number of iterations to perform before declaring failure.
  const int max_fp_iter = 100;
  // The convergence tolerance for the iteration.
  const double fp_tol = 1e-9;

  int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;
  int dim = problem->dim;

  ode_solution_t *solution = create_solution(num_steps, dim);
  if (!solution)
    return NULL;

  // --- Allocate temporary buffers for calculations ---
  double *y_current = malloc(dim * sizeof(double));
  double *y_next_guess = malloc(dim * sizeof(double));
  double *dydt = malloc(dim * sizeof(double));
  if (!y_current || !y_next_guess || !dydt) {
    free(y_current);
    free(y_next_guess);
    free(dydt);
    ode_solution_destroy(solution);
    return NULL;
  }

  // --- Set initial conditions ---
  double t = problem->t_initial;
  memcpy(y_current, problem->y_initial, dim * sizeof(double));
  memcpy(solution->states[0], y_current, dim * sizeof(double));
  solution->times[0] = t;

  // --- Main Time-Stepping Loop ---
  for (int i = 1; i < num_steps; i++) {
    t += step_size;

    // --- Start of Fixed-Point Iteration for the current time step ---
    // The simplest initial guess for y_{i+1} is the current state, y_i.
    memcpy(y_next_guess, y_current, dim * sizeof(double));

    int iter;
    for (iter = 0; iter < max_fp_iter; iter++) {
      // Evaluate the derivative using the *current guess* for the next state.
      problem->func(t, dim, y_next_guess, dydt, problem->params);

      double max_change = 0.0;
      for (int j = 0; j < dim; j++) {
        // Apply the fixed-point formula: y_new = y_i + h * f(t_{i+1},
        // y_old_guess)
        double new_val = y_current[j] + step_size * dydt[j];
        double change = fabs(new_val - y_next_guess[j]);
        if (change > max_change) {
          max_change = change;
        }
        y_next_guess[j] = new_val;
      }

      // Check for convergence using the infinity norm (max absolute change).
      if (max_change < fp_tol) {
        break; // Convergence achieved.
      }
    }
    // --- End of Fixed-Point Iteration ---

    // Check if the iteration failed to converge. This is a fatal error for
    // the solve, as it means a solution for this step could not be found.
    // This might happen if the step size `h` is too large for the problem's
    // non-linearity, even for a stable method.
    if (iter == max_fp_iter) {
      free(y_current);
      free(y_next_guess);
      free(dydt);
      ode_solution_destroy(solution);
      return NULL; // Return NULL to signal the failure.
    }

    // Iteration succeeded. The step is accepted.
    // Update y_current for the next time step.
    memcpy(y_current, y_next_guess, dim * sizeof(double));
    // Store the result in the solution object.
    memcpy(solution->states[i], y_current, dim * sizeof(double));
    solution->times[i] = t;
  }

  // --- Final Cleanup ---
  free(y_current);
  free(y_next_guess);
  free(dydt);

  return solution;
}
