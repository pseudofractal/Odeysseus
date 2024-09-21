/**
 * @file adams_bashforth.c
 * @brief Implementation of the 4-step Adams-Bashforth method.
 *
 * @details This file contains the implementation for `ode_solve_adams_bashforth4`,
 * a fourth-order, explicit multi-step solver.
 *
 * @section characteristics Characteristics
 * - **Explicit Multi-step:** It uses information from several previous steps
 *   (in this case, 4) to compute the next step.
 * - **Fourth-Order Accurate:** The global error is O(h^4).
 * - **Efficient:** Its main advantage is requiring only one function evaluation
 *   per step after the initial startup phase, making it much faster than RK4.
 *
 * @section implementation_details Implementation Details
 * A multi-step method cannot start itself. This implementation uses the RK4
 * method to generate the first three steps, providing the necessary history for
 * the Adams-Bashforth formula to take over. The derivatives from the last four
 * steps are stored in a circular buffer for efficiency.
 *
 * @see https://en.wikipedia.org/wiki/Linear_multistep_method
 */
#include <math.h>
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>

// Forward declaration for the internal RK4 stepper
static void rk4_step(ode_problem_t *problem, double t, double h, int dim, double *y_in, double *y_out);


// Internal helper for solution creation.
static ode_solution_t *create_solution(int num_steps, int dim) {
  ode_solution_t *sol = malloc(sizeof(ode_solution_t));
  if (!sol) return NULL;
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

ode_solution_t *ode_solve_adams_bashforth4(const ode_problem_t *problem, double step_size, double t_final) {
    if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
        return NULL;
    }

    int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;
    int dim = problem->dim;

    ode_solution_t *solution = create_solution(num_steps, dim);
    if (!solution) return NULL;

    // --- Startup Phase: Generate first 3 steps using RK4 ---
    // We need 4 points (y0, y1, y2, y3) to start.
    if (num_steps < 4) {
        // Not enough steps for this method, fall back to a simpler one or fail.
        // For now, we just use RK4 for the whole thing.
        ode_solution_destroy(solution);
        return ode_solve_rk4(problem, step_size, t_final);
    }

    // Create a temporary problem for the startup phase
    ode_problem_t* startup_problem = ode_problem_create(problem->func, problem->t_initial, problem->y_initial, dim, problem->params);
    if (!startup_problem) {
        ode_solution_destroy(solution);
        return NULL;
    }

    ode_solution_t* startup_solution = ode_solve_rk4(startup_problem, step_size, problem->t_initial + 3 * step_size);
    if (!startup_solution) {
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    for(int i=0; i<4; ++i) {
        solution->times[i] = startup_solution->times[i];
        memcpy(solution->states[i], startup_solution->states[i], dim * sizeof(double));
    }

    // --- Adams-Bashforth Main Loop ---
    double *f_history[4]; // Store last 4 derivatives
    for(int i=0; i<4; ++i) f_history[i] = malloc(dim * sizeof(double));

    // Check for allocation failure
    if (!f_history[0] || !f_history[1] || !f_history[2] || !f_history[3]) {
        for(int i=0; i<4; ++i) free(f_history[i]);
        ode_solution_destroy(startup_solution);
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    // Calculate initial derivatives
    for(int i=0; i<4; ++i) {
        problem->func(solution->times[i], dim, solution->states[i], f_history[i], problem->params);
    }

    double t = solution->times[3];

    for (int i = 4; i < num_steps; i++) {
        // AB4 formula
        // y_{n+1} = y_n + (h/24) * (55f_n - 59f_{n-1} + 37f_{n-2} - 9f_{n-3})
        double *y_current = solution->states[i-1];
        double *y_next = solution->states[i];

        for (int j = 0; j < dim; j++) {
            double f_n   = f_history[3][j];
            double f_n_1 = f_history[2][j];
            double f_n_2 = f_history[1][j];
            double f_n_3 = f_history[0][j];
            y_next[j] = y_current[j] + (step_size / 24.0) * (55.0 * f_n - 59.0 * f_n_1 + 37.0 * f_n_2 - 9.0 * f_n_3);
        }
        t += step_size;
        solution->times[i] = t;

        // Update derivative history (circular shift)
        double* temp = f_history[0];
        f_history[0] = f_history[1];
        f_history[1] = f_history[2];
        f_history[2] = f_history[3];
        f_history[3] = temp;
        problem->func(t, dim, y_next, f_history[3], problem->params);
    }

    // Cleanup
    for(int i=0; i<4; ++i) free(f_history[i]);
    ode_solution_destroy(startup_solution);
    ode_problem_destroy(startup_problem);

    return solution;
}
