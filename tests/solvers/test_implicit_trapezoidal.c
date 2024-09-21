#include <math.h>
#include <odeysseus/problem.h>
#include <odeysseus/solvers.h>
#include <stdio.h>
#include <stdlib.h>

// --- Test 1: Stiff problem for stability check ---
void decay_func(double t, int dim, const double y[], double dydt[], void *params) {
  (void)t; (void)dim; (void)params;
  dydt[0] = -y[0];
}

int test_stiffness() {
  printf("  Running stiffness test...\n");
  double y0_val[] = {1.0};
  ode_problem_t *problem = ode_problem_create(decay_func, 0.0, y0_val, 1, NULL);

  double step_size = 0.5; // Large step size
  double t_final = 5.0;
  ode_solution_t *solution =
      ode_solve_implicit_trapezoidal(problem, step_size, t_final);

  if (!solution) {
    fprintf(stderr, "FAIL: Solver returned NULL on stiff problem.\n");
    ode_problem_destroy(problem);
    return 1;
  }

  int last_step = solution->num_steps - 1;
  double y_computed = solution->states[last_step][0];
  double y_exact = exp(-t_final);
  double error = fabs(y_computed - y_exact);
  double tolerance = 0.05; // Looser tolerance, checking for stability

  printf("    t_final=%.2f, y_computed=%f, y_exact=%f, error=%f\n", t_final,
         y_computed, y_exact, error);

  int result = 0;
  if (error > tolerance) {
    fprintf(stderr, "FAIL: Error %f exceeds tolerance %f.\n", error, tolerance);
    result = 1;
  } else {
    printf("    PASS: Solver remained stable with a large step size.\n");
  }

  ode_solution_destroy(solution);
  ode_problem_destroy(problem);
  return result;
}

// --- Test 2: Hamiltonian problem for energy conservation ---
#include <odeysseus/hamiltonian.h>

double calculate_energy(const double q[], const double p[]) {
  return 0.5 * p[0] * p[0] + 0.5 * q[0] * q[0];
}

void force_func(double t, int dim, const double q[], const double p[], double dpdt[], void *params) {
  (void)t; (void)dim; (void)p; (void)params;
  dpdt[0] = -q[0];
}

void velocity_func(double t, int dim, const double q[], const double p[], double dqdt[], void *params) {
  (void)t; (void)dim; (void)q; (void)params;
  dqdt[0] = p[0];
}

// This is a bit of a hack. The trapezoidal solver expects a standard problem,
// but we want to solve a Hamiltonian one. We wrap the Hamiltonian functions.
// The state vector is [q, p].
void hamiltonian_wrapper(double t, int dim, const double y[], double dydt[], void *params) {
    const double *q = y;
    const double *p = y + dim/2;
    double *dqdt = dydt;
    double *dpdt = dydt + dim/2;
    force_func(t, dim/2, q, p, dpdt, params);
    velocity_func(t, dim/2, q, p, dqdt, params);
}

int test_energy_conservation() {
  printf("  Running energy conservation test...\n");
  double y0[] = {1.0, 0.0}; // q0=1, p0=0
  ode_problem_t *problem = ode_problem_create(hamiltonian_wrapper, 0.0, y0, 2, NULL);

  double step_size = 0.1;
  double t_final = 100.0;
  ode_solution_t *solution =
      ode_solve_implicit_trapezoidal(problem, step_size, t_final);

  if (!solution) {
    fprintf(stderr, "FAIL: Solver returned NULL on Hamiltonian problem.\n");
    ode_problem_destroy(problem);
    return 1;
  }

  double initial_energy = calculate_energy(&y0[0], &y0[1]);
  int last_step = solution->num_steps - 1;
  double final_q = solution->states[last_step][0];
  double final_p = solution->states[last_step][1];
  double final_energy = calculate_energy(&final_q, &final_p);
  double energy_error = fabs(final_energy - initial_energy);

  printf("    Initial Energy: %f\n", initial_energy);
  printf("    Final Energy:   %f\n", final_energy);
  printf("    Energy Drift:   %e\n", energy_error);

  int result = 0;
  if (energy_error > 1e-3) { // Tighter tolerance than Symplectic Euler
    fprintf(stderr, "FAIL: Energy drift is too large.\n");
    result = 1;
  } else {
    printf("    PASS: Energy is well-conserved.\n");
  }

  ode_solution_destroy(solution);
  ode_problem_destroy(problem);
  return result;
}

int main() {
  printf("Running test: Implicit Trapezoidal Solver...\n");
  int result1 = test_stiffness();
  int result2 = test_energy_conservation();
  if (result1 == 0 && result2 == 0) {
      printf("PASS: All tests for Implicit Trapezoidal passed.\n");
      return 0;
  } else {
      fprintf(stderr, "FAIL: One or more tests for Implicit Trapezoidal failed.\n");
      return 1;
  }
}
