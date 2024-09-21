#include <math.h>
#include <odeysseus/problem.h>
#include <odeysseus/solvers.h>
#include <stdio.h>
#include <stdlib.h>

// Test case: y' = -y, with y(0) = 1.
// This is a simple stiff problem.
// Analytical solution: y(t) = exp(-t).
void decay_func(double t, int dim, const double y[], double dydt[],
                void *params) {
  (void)t;
  (void)dim;
  (void)params;
  dydt[0] = -y[0];
}

int main() {
  printf("Running test: Backward Euler Solver...\n");

  double y0_val[] = {1.0};
  ode_problem_t *problem = ode_problem_create(decay_func, 0.0, y0_val, 1, NULL);
  if (!problem) {
    fprintf(stderr, "FAIL: Problem creation failed.\n");
    return 1;
  }

  // Use a large step size to test stability.
  // A forward method would likely fail here.
  double step_size = 0.5;
  double t_final = 5.0;
  ode_solution_t *solution =
      ode_solve_backward_euler(problem, step_size, t_final);

  if (!solution) {
    fprintf(stderr, "FAIL: Solver returned a NULL solution. This might indicate a convergence failure.\n");
    ode_problem_destroy(problem);
    return 1;
  }

  int last_step = solution->num_steps - 1;
  double y_computed = solution->states[last_step][0];
  double y_exact = exp(-t_final);
  double error = fabs(y_computed - y_exact);
  // Tolerance is very loose. We are testing for stability, not accuracy.
  double tolerance = 0.15;

  printf("  t_final=%.2f, y_computed=%f, y_exact=%f, error=%f\n", t_final,
         y_computed, y_exact, error);

  int result = 0;
  if (error > tolerance) {
    fprintf(stderr, "FAIL: Error %f exceeds tolerance %f.\n", error, tolerance);
    result = 1;
  } else {
    printf("PASS: Solver remained stable with a large step size.\n");
  }

  ode_solution_destroy(solution);
  ode_problem_destroy(problem);

  return result;
}
