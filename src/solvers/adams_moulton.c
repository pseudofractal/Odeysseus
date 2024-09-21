/**
 * @file adams_moulton.c
 * @brief Implementation of the 4-step Adams-Moulton method.
 *
 * @details This file contains the implementation for `ode_solve_adams_moulton4`,
 * a fourth-order, implicit multi-step solver. This standalone version uses a
 * fixed-point iteration to solve the implicit equation, which is less efficient
 * than a predictor-corrector scheme.
 *
 * @section characteristics Characteristics
 * - **Implicit Multi-step:** It uses information from previous steps and the
 *   current step to compute the next step.
 * - **Fourth-Order Accurate:** The global error is O(h^4).
 * - **Good Stability:** As an implicit method, it has a larger stability region
 *   than its explicit counterparts.
 *
 * @section implementation_details Implementation Details
 * A multi-step method cannot start itself. This implementation uses the RK4
 * method to generate the first three steps. The implicit equation is then solved
 * at each step using a fixed-point iteration.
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

ode_solution_t *ode_solve_adams_moulton4(const ode_problem_t *problem, double step_size, double t_final) {
    if (!problem || step_size <= 0.0 || t_final <= problem->t_initial) {
        return NULL;
    }

    const int max_fp_iter = 100;
    const double fp_tol = 1e-9;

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
    ode_solution_t* startup_solution = ode_solve_rk4(startup_problem, step_size, problem->t_initial + 2 * step_size);
    if (!startup_solution) {
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    for(int i=0; i<3; ++i) {
        solution->times[i] = startup_solution->times[i];
        memcpy(solution->states[i], startup_solution->states[i], dim * sizeof(double));
    }

    double *f_history[3];
    for(int i=0; i<3; ++i) f_history[i] = malloc(dim * sizeof(double));
    if (!f_history[0] || !f_history[1] || !f_history[2]) {
        for(int i=0; i<3; ++i) free(f_history[i]);
        ode_solution_destroy(startup_solution);
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    for(int i=0; i<3; ++i) {
        problem->func(solution->times[i], dim, solution->states[i], f_history[i], problem->params);
    }

    double *y_next_guess = malloc(dim * sizeof(double));
    double *dydt_next = malloc(dim * sizeof(double));
    if(!y_next_guess || !dydt_next) {
        free(y_next_guess); free(dydt_next);
        for(int i=0; i<3; ++i) free(f_history[i]);
        ode_solution_destroy(startup_solution);
        ode_problem_destroy(startup_problem);
        ode_solution_destroy(solution);
        return NULL;
    }

    double t = solution->times[2];

    for (int i = 3; i < num_steps; i++) {
        t += step_size;
        solution->times[i] = t;
        double *y_current = solution->states[i-1];
        double *y_next = solution->states[i];

        memcpy(y_next_guess, y_current, dim * sizeof(double));

        int iter;
        for (iter = 0; iter < max_fp_iter; iter++) {
            problem->func(t, dim, y_next_guess, dydt_next, problem->params);
            double max_change = 0.0;
            for (int j = 0; j < dim; j++) {
                // AM4 formula: y_{n+1} = y_n + h/24 * (9f_{n+1} + 19f_n - 5f_{n-1} + f_{n-2})
                double f_n   = f_history[2][j];
                double f_n_1 = f_history[1][j];
                double f_n_2 = f_history[0][j];
                double new_val = y_current[j] + (step_size / 24.0) * (9.0 * dydt_next[j] + 19.0 * f_n - 5.0 * f_n_1 + f_n_2);
                double change = fabs(new_val - y_next_guess[j]);
                if (change > max_change) max_change = change;
                y_next_guess[j] = new_val;
            }
            if (max_change < fp_tol) break;
        }

        if (iter == max_fp_iter) {
            free(y_next_guess); free(dydt_next);
            for(int k=0; k<3; ++k) free(f_history[k]);
            ode_solution_destroy(startup_solution);
            ode_problem_destroy(startup_problem);
            ode_solution_destroy(solution);
            return NULL;
        }

        memcpy(y_next, y_next_guess, dim * sizeof(double));

        double* temp = f_history[0];
        f_history[0] = f_history[1];
        f_history[1] = f_history[2];
        f_history[2] = temp;
        problem->func(t, dim, y_next, f_history[2], problem->params);
    }

    free(y_next_guess); free(dydt_next);
    for(int i=0; i<3; ++i) free(f_history[i]);
    ode_solution_destroy(startup_solution);
    ode_problem_destroy(startup_problem);

    return solution;
}
