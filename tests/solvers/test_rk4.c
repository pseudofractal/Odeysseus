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
  printf("Running test: RK4 Solver...\n");

  // Set up the problem
  double y0_val[] = {1.0};
  ode_problem_t *problem = ode_problem_create(decay_func, 0.0, y0_val, 1, NULL);
  if (!problem) {
    fprintf(stderr, "FAIL: Problem creation failed.\n");
    return 1;
  }

  // Solve the problem
  double step_size = 0.1; // A larger step size than Euler is acceptable for RK4
  double t_final = 2.0;
  ode_solution_t *solution = 
      ode_solve_rk4(problem, step_size, t_final);

  if (!solution) {
    fprintf(stderr, "FAIL: Solver returned a NULL solution.\n");
    ode_problem_destroy(problem);
    return 1;
  }

  // Check the result
  int last_step = solution->num_steps - 1;
  double y_computed = solution->states[last_step][0];
  double y_exact = exp(-t_final);
  double error = fabs(y_computed - y_exact);
  // Tolerance should be much tighter for RK4.
  double tolerance = 1e-5;

  printf("  t_final=%.2f, y_computed=%f, y_exact=%f, error=%e\n", t_final,
         y_computed, y_exact, error);

  int result = 0;
  if (error > tolerance) {
    fprintf(stderr, "FAIL: Error %e exceeds tolerance %e.\n", error, tolerance);
    result = 1;
  } else {
    printf("PASS: Solver accuracy is within tolerance.\n");
  }

  // Clean up
  ode_solution_destroy(solution);
  ode_problem_destroy(problem);

  return result;
}
