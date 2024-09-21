#include <math.h>
#include <odeysseus/problem.h>
#include <odeysseus/solvers.h>
#include <stdio.h>
#include <stdlib.h>

// Test case: y' = -y, with y(0) = 1.
// Analytical solution: y(t) = exp(-t).
void decay_func(double t, int dim, const double y[], double dydt[],
                void *params) {
  (void)t;
  (void)dim;
  (void)params;
  dydt[0] = -y[0];
}

int main() {
  printf("Running test: Dopri5 Solver...\n");

  double y0_val[] = {1.0};
  ode_problem_t *problem = ode_problem_create(decay_func, 0.0, y0_val, 1, NULL);
  if (!problem) {
    fprintf(stderr, "FAIL: Problem creation failed.\n");
    return 1;
  }

  // Set tight tolerances to test the adaptive stepping.
  double h_initial = 0.1;
  double t_final = 2.0;
  double tol_abs = 1e-7;
  double tol_rel = 1e-7;

  ode_solution_t *solution =
      ode_solve_dopri5(problem, t_final, h_initial, tol_abs, tol_rel);

  if (!solution) {
    fprintf(stderr, "FAIL: Solver returned a NULL solution.\n");
    ode_problem_destroy(problem);
    return 1;
  }

  int last_step = solution->num_steps - 1;
  double y_computed = solution->states[last_step][0];
  double y_exact = exp(-t_final);
  double error = fabs(y_computed - y_exact);

  // The error should be close to the specified tolerance.
  double tolerance = tol_abs * 10; // Allow some margin over the tolerance.

  printf("  t_final=%.2f, y_computed=%f, y_exact=%f, error=%e\n", t_final,
         y_computed, y_exact, error);
  printf("  Solver took %d steps.\n", solution->num_steps);

  int result = 0;
  if (error > tolerance) {
    fprintf(stderr, "FAIL: Error %e exceeds tolerance %e.\n", error, tolerance);
    result = 1;
  } else {
    printf("PASS: Solver accuracy is within the specified tolerance.\n");
  }

  ode_solution_destroy(solution);
  ode_problem_destroy(problem);

  return result;
}
