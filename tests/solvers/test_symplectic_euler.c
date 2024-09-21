#include <math.h>
#include <odeysseus/hamiltonian.h>
#include <odeysseus/solvers.h>
#include <stdio.h>

// Simple Harmonic Oscillator: H = 0.5 * p^2 + 0.5 * q^2 (mass=1, k=1)
// dp/dt = -∂H/∂q = -q
void force_func(double t, int dim, const double q[], const double p[],
                double dpdt[], void *params) {
  (void)t;
  (void)dim;
  (void)p;
  (void)params;
  dpdt[0] = -q[0];
}

// dq/dt = +∂H/∂p = p
void velocity_func(double t, int dim, const double q[], const double p[],
                   double dqdt[], void *params) {
  (void)t;
  (void)dim;
  (void)q;
  (void)params;
  dqdt[0] = p[0];
}

// Helper to calculate energy
double calculate_energy(const double q[], const double p[]) {
  return 0.5 * p[0] * p[0] + 0.5 * q[0] * q[0];
}

int main() {
  printf("Running test: Symplectic Euler Solver...\n");

  double q0[] = {1.0}; // Initial position
  double p0[] = {0.0}; // Initial momentum
  ode_hamiltonian_problem_t *problem = ode_hamiltonian_problem_create(
      force_func, velocity_func, 0.0, q0, p0, 1, NULL);

  double step_size = 0.1;
  double t_final = 100.0; // A moderately long simulation
  ode_solution_t *solution =
      ode_solve_symplectic_euler(problem, step_size, t_final);

  if (!solution) {
    fprintf(stderr, "FAIL: Solver returned NULL.\n");
    return 1;
  }

  double initial_energy = calculate_energy(q0, p0);
  int last_step = solution->num_steps - 1;
  double final_q = solution->states[last_step][0]; // q is the first component
  double final_p = solution->states[last_step][1]; // p is the second component
  double final_energy = calculate_energy(&final_q, &final_p);
  double energy_error = fabs(final_energy - initial_energy);

  printf("  Initial Energy: %f\n", initial_energy);
  printf("  Final Energy:   %f\n", final_energy);
  printf("  Energy Drift:   %e\n", energy_error);

  // For Symplectic Euler, the energy should oscillate but not drift away.
  // The error should remain small. A non-symplectic method would likely fail
  // this.
  int result = 0;
  if (energy_error > 0.1) {
    fprintf(stderr, "FAIL: Energy drift is too large.\n");
    result = 1;
  } else {
    printf("PASS: Energy is well-conserved over a long simulation.\n");
  }

  ode_solution_destroy(solution);
  ode_hamiltonian_problem_destroy(problem);
  return result;
}
