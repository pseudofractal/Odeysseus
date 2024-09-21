/**
 * @file adams_pc4.c
 * @brief Implementation of the 4th-order Adams Predictor-Corrector method.
 *
 * @details This file contains the implementation for `ode_solve_adams_pc4`,
 * a fourth-order Adams-Bashforth-Moulton predictor-corrector method.
 *
 * @section characteristics Characteristics
 * - **Explicit:** Although it uses an implicit method (Adams-Moulton) for the
 *   corrector step, the overall scheme is explicit because the implicit
 *   equation is evaluated once using the predicted value, not solved iteratively.
 * - **Fourth-Order Accurate:** The global error is O(h^4).
 * - **Very Efficient:** Requires only two function evaluations per step after
 *   startup, while achieving the same order of accuracy as RK4 (which needs four).
 *
 * @section implementation_details Implementation Details
 * This method uses Adams-Bashforth 4 to "predict" a value for the next step,
 * then uses that prediction to evaluate the derivative, and finally uses the
 * Adams-Moulton 4 formula to "correct" the value. This avoids the costly
 * fixed-point iteration of a standalone implicit solver.
 *
 * @see https://en.wikipedia.org/wiki/Linear_multistep_method
 */
#include <math.h>
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>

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

ode_solution_t *ode_solve_adams_pc4(const ode_problem_t *problem, double step_size, double t_final) {
    if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
        return NULL;
    }

    int num_steps = (int)ceil((t_final - problem->t_initial) / step_size) + 1;
    int dim = problem->dim;

    ode_solution_t *solution = create_solution(num_steps, dim);
    if (!solution) return NULL;

    if (num_steps < 4) {
        ode_solution_destroy(solution);
        return ode_solve_rk4(problem, step_size, t_final);
    }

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

    double *f_history[4];
    for(int i=0; i<4; ++i) f_history[i] = malloc(dim * sizeof(double));
    if (!f_history[0] || !f_history[1] || !f_history[2] || !f_history[3]) {
        for(int i=0; i<4; ++i) free(f_history[i]);
        ode_solution_destroy(startup_solution);
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    for(int i=0; i<4; ++i) {
        problem->func(solution->times[i], dim, solution->states[i], f_history[i], problem->params);
    }

    double *y_pred = malloc(dim * sizeof(double));
    if (!y_pred) {
        for(int i=0; i<4; ++i) free(f_history[i]);
        ode_solution_destroy(startup_solution);
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    double t = solution->times[3];

    for (int i = 4; i < num_steps; i++) {
        double *y_current = solution->states[i-1];
        double *y_next = solution->states[i];

        // Predictor (Adams-Bashforth 4)
        for (int j = 0; j < dim; j++) {
            double f3 = f_history[3][j], f2 = f_history[2][j], f1 = f_history[1][j], f0 = f_history[0][j];
            y_pred[j] = y_current[j] + (step_size / 24.0) * (55.0 * f3 - 59.0 * f2 + 37.0 * f1 - 9.0 * f0);
        }

        t += step_size;
        solution->times[i] = t;

        // Evaluate
        double* f_pred = f_history[0]; // Recycle the oldest buffer for the new derivative
        problem->func(t, dim, y_pred, f_pred, problem->params);

        // Corrector (Adams-Moulton 4)
        for (int j = 0; j < dim; j++) {
            double f3 = f_history[3][j], f2 = f_history[2][j], f1 = f_history[1][j];
            y_next[j] = y_current[j] + (step_size / 24.0) * (9.0 * f_pred[j] + 19.0 * f3 - 5.0 * f2 + f1);
        }

        // Update derivative history
        f_history[0] = f_history[1];
        f_history[1] = f_history[2];
        f_history[2] = f_history[3];
        f_history[3] = f_pred;
    }

    free(y_pred);
    for(int i=0; i<4; ++i) free(f_history[i]);
    ode_solution_destroy(startup_solution);
    ode_problem_destroy(startup_problem);

    return solution;
}
