#include <odeysseus/problem.h>
#include <stdio.h>
#include <string.h>

void dummy_func(double t, int dim, const double y[], double dydt[],
                void *params) {
  (void)t;
  (void)dim;
  (void)y;
  (void)dydt;
  (void)params;
}

int main() {
  printf("Running test: Problem Creation...\n");

  // Define test data
  double y0[] = {1.0, 2.0};
  int dim = 2;
  double t0 = 0.0;
  int dummy_param = 42;

  // Create the problem
  ode_problem_t *problem =
      ode_problem_create(dummy_func, t0, y0, dim, &dummy_param);

  // Run checks
  if (!problem) {
    fprintf(stderr, "FAIL: ode_problem_create returned NULL.\n");
    return 1;
  }
  if (problem->dim != dim) {
    fprintf(stderr, "FAIL: Dimension mismatch. Expected %d, got %d.\n", dim,
            problem->dim);
    return 1;
  }
  if (problem->t_initial != t0) {
    fprintf(stderr, "FAIL: Initial time mismatch. Expected %f, got %f.\n", t0,
            problem->t_initial);
    return 1;
  }
  if (memcmp(problem->y_initial, y0, dim * sizeof(double)) != 0) {
    fprintf(stderr, "FAIL: Initial state data was not copied correctly.\n");
    return 1;
  }
  if (problem->y_initial == y0) {
    fprintf(stderr,
            "FAIL: Initial state was not copied, pointer is the same.\n");
    return 1;
  }
  if (*(int *)problem->params != dummy_param) {
    fprintf(stderr, "FAIL: User parameter pointer is incorrect.\n");
    return 1;
  }

  // Clean up
  ode_problem_destroy(problem);

  printf("PASS: Problem creation test successful.\n");
  return 0;
}
