// examples/sho_rk4.c

/**
 * @file sho_rk4.c
 * @example sho_rk4.c
 * @brief Solving the Simple Harmonic Oscillator with RK4.
 *
 * This file serves as a complete, compilable example of how to solve a
 * classic physics problem using the Odeysseus library.
 *
 * ### Problem Statement: The Simple Harmonic Oscillator (SHO)
 *
 * A mass \f$m\f$ is attached to a spring with spring constant \f$k\f$.
 * According to Newton's second law, the equation of motion is:
 *
 * \f[ F = ma ⟹ -kx = m \frac{d^2x}{dt^2} \f]
 *
 * Rearranging this gives the classic second-order ODE:
 *
 * \f[ \frac{d^2x}{dt^2} = -\frac{k}{m} x \f]
 *
 * For simplicity, we will let \f$\omega^2 = k/m = 1\f$. So: \f$ x''(t) = -x(t)
 * \f$
 *
 * With initial conditions:
 * - \f$ x(0) = 1.0 \f$ (starts from a stretched position)
 * - \f$ x'(0) = 0.0 \f$ (starts with zero initial velocity)
 *
 * The analytical solution to this problem is \f$ x(t) = \cos(t) \f$.
 *
 * ### Converting to a First-Order System for the Library
 *
 * Odeysseus, like most ODE libraries, is designed to solve systems of
 * *first-order* differential equations. We must convert our second-order
 * problem into a first-order system.
 *
 * Let's define a state vector \f$ \mathbf{y} = \begin{bmatrix} y_0 \\ y_1
 * \end{bmatrix} \f$, where:
 * - \f$ y_0 = x \f$   (position)
 * - \f$ y_1 = x' \f$  (velocity)
 *
 * Now we need to find the derivatives of this state vector, \f$ \mathbf{y}'
 * \f$:
 * - \f$ y_0' = x' = y_1 \f$
 * - \f$ y_1' = x'' = -x = -y_0 \f$
 *
 * This gives us our system of first-order ODEs in matrix form:
 *
 * \f[ \mathbf{y}'(t) = \frac{d}{dt}\begin{bmatrix} y_0 \\ y_1 \end{bmatrix} =
 * \begin{bmatrix} y_1 \\ -y_0 \end{bmatrix} \f]
 *
 * This is the function \f$ f(t, \mathbf{y}) \f$ that we will implement below.
 */

#include <math.h>
#include <odeysseus/problem.h>
#include <odeysseus/solvers.h>
#include <stdio.h>
#include <stdlib.h>

void simple_harmonic_oscillator(double t, int dim, const double y[],
                                double dydt[], void *params) {
  (void)t;
  (void)dim;
  (void)params;
  dydt[0] = y[1];
  dydt[1] = -y[0];
}

int main() {
  double y0[] = {1.0, 0.0};
  int dim = 2;
  double t_initial = 0.0;
  ode_problem_t *problem =
      ode_problem_create(simple_harmonic_oscillator, t_initial, y0, dim, NULL);
  if (!problem) {
    fprintf(stderr, "Failed to create the ODE problem.\n");
    return 1;
  }
  double step_size = 0.1;
  double t_final = 10.0;
  ode_solution_t *solution = ode_solve_rk4(problem, step_size, t_final);
  if (!solution) {
    fprintf(stderr, "Solver failed to return a solution.\n");
    ode_problem_destroy(problem);
    return 1;
  }
  printf("--- Simple Harmonic Oscillator using RK4 ---\n");
  printf("%-10s %-20s %-20s\n", "Time (t)", "Computed x(t)", "Exact x(t)");
  printf("--------------------------------------------------\n");
  for (int i = 0; i < solution->num_steps; i++) {
    double time = solution->times[i];
    double computed_x = solution->states[i][0];
    double exact_x = cos(time);
    printf("%-10.4f %-20.15f %-20.15f\n", time, computed_x, exact_x);
  }
  ode_solution_destroy(solution);
  ode_problem_destroy(problem);
  return 0;
}
