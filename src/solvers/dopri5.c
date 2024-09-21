/**
 * @file dopri5.c
 * @brief Implementation of the adaptive Dormand-Prince 5(4) integration method.
 *
 * @details This file contains the implementation for `ode_solve_dopri5`, a
 * high-quality adaptive step-size solver for ordinary differential equations.
 * It is often referred to as "Dopri5" and is the basis for many modern ODE
 * solvers, including MATLAB's `ode45`.
 *
 * @section characteristics Characteristics
 * - **Adaptive Step-Size:** The solver automatically adjusts the step-size `h`
 *   to meet the desired error tolerances (`tol_abs` and `tol_rel`).
 * - **Embedded Method:** It computes two solutions, one of 5th-order accuracy
 *   and one of 4th-order. The difference between them is used to estimate the
 *   local truncation error.
 * - **FSAL (First Same As Last):** It uses an efficient optimization where the
 *   last stage evaluation of a successful step becomes the first stage
 *   evaluation of the next step, saving one function evaluation per step.
 * - **Explicit Method:** It does not require solving any equations and is thus
 *   computationally straightforward at each step.
 *
 * @section implementation_details Implementation Details
 * The implementation uses the classic Dormand-Prince coefficients, which were
 * specifically chosen to minimize the error of the 5th-order solution. It
 * features a robust step-size control algorithm with safety factors to prevent
 * overly aggressive step changes. To handle an unknown number of steps, the
 * solution is stored in dynamically allocated arrays that are resized as needed.
 *
 * @see https://en.wikipedia.org/wiki/Dormand%E2%80%93Prince_method
 * @see https://en.wikipedia.org/wiki/Runge%E2%80%93Kutta_methods
 * @see https://en.wikipedia.org/wiki/Adaptive_step_size
 */
#include <math.h>
#include <odeysseus/solvers.h>
#include <stdlib.h>
#include <string.h>

/**
 * @name Dormand-Prince 5(4) Butcher Tableau Coefficients
 * @brief These static constants define the Dormand-Prince method.
 *
 * The method is defined by its Butcher tableau, which specifies the time
 * points (c), the stage dependencies (a), the weights for the 5th-order
 * solution (b), and the weights for the embedded 4th-order error estimate (e).
 * These specific coefficients were chosen by Dormand and Prince to minimize
 * the error of the higher-order (5th) solution.
 * @{
 */
// Time fractions (c_i)
static const double c2 = 0.2, c3 = 0.3, c4 = 0.8, c5 = 8.0 / 9.0, c6 = 1.0,
                    c7 = 1.0;
// A matrix (a_ij)
static const double a21 = 0.2;
static const double a31 = 3.0 / 40.0, a32 = 9.0 / 40.0;
static const double a41 = 44.0 / 45.0, a42 = -56.0 / 15.0, a43 = 32.0 / 9.0;
static const double a51 = 19372.0 / 6561.0, a52 = -25360.0 / 2187.0,
                    a53 = 64448.0 / 6561.0, a54 = -212.0 / 729.0;
static const double a61 = 9017.0 / 3168.0, a62 = -355.0 / 33.0,
                    a63 = 46732.0 / 5247.0, a64 = 49.0 / 176.0,
                    a65 = -5103.0 / 18656.0;
static const double a71 = 35.0 / 384.0, a73 = 500.0 / 1113.0,
                    a74 = 125.0 / 192.0, a75 = -2187.0 / 6784.0,
                    a76 = 11.0 / 84.0;
// 5th-order weights (b_i)
static const double b1 = 35.0 / 384.0, b3 = 500.0 / 1113.0, b4 = 125.0 / 192.0,
                    b5 = -2187.0 / 6784.0, b6 = 11.0 / 84.0;
// Error estimation weights (e_i = b_i - b_star_i)
static const double e1 = 71.0 / 57600.0, e3 = -71.0 / 16695.0,
                    e4 = 71.0 / 1920.0, e5 = -17253.0 / 339200.0,
                    e6 = 22.0 / 525.0, e7 = -1.0 / 40.0;
/** @} */

/**
 * @brief See header ::ode_solve_dopri5
 */
ode_solution_t *ode_solve_dopri5(const ode_problem_t *problem, double t_final,
                                 double h_initial, double tol_abs,
                                 double tol_rel) {
  if (!problem || h_initial <= 0.0 || t_final <= problem->t_initial ||
      tol_abs <= 0.0 || tol_rel <= 0.0) {
    return NULL;
  }

  int dim = problem->dim;
  double t = problem->t_initial;
  double h = h_initial;
  const double h_min = (t_final - t) * 1e-15; // Minimum allowed step size
  const size_t max_steps = 1000000;           // Safety break

  // Dynamic storage for solution
  size_t capacity = 128;
  size_t step_count = 0;
  double *times = malloc(capacity * sizeof(double));
  double **states = malloc(capacity * sizeof(double *));
  if (!times || !states) {
    free(times);
    free(states);
    return NULL;
  }

  // Buffers for calculations
  double *y_current = malloc(dim * sizeof(double));
  double *y_temp = malloc(dim * sizeof(double));
  double *k1 = malloc(dim * sizeof(double));
  double *k2 = malloc(dim * sizeof(double));
  double *k3 = malloc(dim * sizeof(double));
  double *k4 = malloc(dim * sizeof(double));
  double *k5 = malloc(dim * sizeof(double));
  double *k6 = malloc(dim * sizeof(double));
  double *k7 = malloc(dim * sizeof(double));
  double *err_vec = malloc(dim * sizeof(double));

  if (!y_current || !y_temp || !k1 || !k2 || !k3 || !k4 || !k5 || !k6 || !k7 ||
      !err_vec) {
    free(times);
    free(states);
    free(y_current);
    free(y_temp);
    free(k1);
    free(k2);
    free(k3);
    free(k4);
    free(k5);
    free(k6);
    free(k7);
    free(err_vec);
    return NULL;
  }

  memcpy(y_current, problem->y_initial, dim * sizeof(double));
  states[0] = malloc(dim * sizeof(double));
  if (!states[0]) {
    // Free everything if the very first state allocation fails
    free(times);
    free(states);
    free(y_current);
    free(y_temp);
    free(k1);
    free(k2);
    free(k3);
    free(k4);
    free(k5);
    free(k6);
    free(k7);
    free(err_vec);
    return NULL;
  }
  memcpy(states[0], y_current, dim * sizeof(double));
  times[0] = t;
  step_count = 1;

  problem->func(t, dim, y_current, k1, problem->params);

  while (t < t_final) {
    if (t + h > t_final) {
      h = t_final - t;
    }

    for (int i = 0; i < dim; i++)
      y_temp[i] = y_current[i] + h * a21 * k1[i];
    problem->func(t + c2 * h, dim, y_temp, k2, problem->params);
    for (int i = 0; i < dim; i++)
      y_temp[i] = y_current[i] + h * (a31 * k1[i] + a32 * k2[i]);
    problem->func(t + c3 * h, dim, y_temp, k3, problem->params);
    for (int i = 0; i < dim; i++)
      y_temp[i] = y_current[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
    problem->func(t + c4 * h, dim, y_temp, k4, problem->params);
    for (int i = 0; i < dim; i++)
      y_temp[i] = y_current[i] +
                  h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
    problem->func(t + c5 * h, dim, y_temp, k5, problem->params);
    for (int i = 0; i < dim; i++)
      y_temp[i] = y_current[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] +
                                      a64 * k4[i] + a65 * k5[i]);
    problem->func(t + c6 * h, dim, y_temp, k6, problem->params);
    for (int i = 0; i < dim; i++)
      y_temp[i] = y_current[i] + h * (a71 * k1[i] + a73 * k3[i] + a74 * k4[i] +
                                      a75 * k5[i] + a76 * k6[i]);
    problem->func(t + c7 * h, dim, y_temp, k7, problem->params);

    for (int i = 0; i < dim; i++) {
      err_vec[i] = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] +
                        e6 * k6[i] + e7 * k7[i]);
    }

    double err_norm = 0.0;
    for (int i = 0; i < dim; i++) {
      double scale =
          tol_abs + tol_rel * fmax(fabs(y_current[i]), fabs(y_temp[i]));
      err_norm += (err_vec[i] / scale) * (err_vec[i] / scale);
    }
    err_norm = sqrt(err_norm / dim);

    if (err_norm <= 1.0) {
      // Accept step
      t += h;
      for (int i = 0; i < dim; i++) {
        y_current[i] += h * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] +
                             b6 * k6[i]);
      }

      if (step_count >= capacity) {
        size_t new_cap = capacity * 2;
        double *new_times = realloc(times, new_cap * sizeof(double));
        double **new_states = realloc(states, new_cap * sizeof(double *));
        if (!new_times || !new_states) {
          // Free what might have been allocated
          free(new_times);
          free(new_states);
          goto cleanup_and_fail;
        }
        times = new_times;
        states = new_states;
        capacity = new_cap;
      }
      states[step_count] = malloc(dim * sizeof(double));
      if (!states[step_count])
        goto cleanup_and_fail;
      memcpy(states[step_count], y_current, dim * sizeof(double));
      times[step_count] = t;
      step_count++;

      // First Step As Last
      memcpy(k1, k7, dim * sizeof(double));
    }

    double h_new_factor = 0.9 * pow(err_norm, -0.2);
    h_new_factor = fmax(0.2, fmin(5.0, h_new_factor));
    h *= h_new_factor;

    if (h < h_min)
      goto cleanup_and_fail;
    if (step_count >= max_steps)
      goto cleanup_and_fail;
    if (t >= t_final)
      break;
  }

  ode_solution_t *solution = malloc(sizeof(ode_solution_t));
  if (!solution)
    goto cleanup_and_fail;

  solution->times = malloc(step_count * sizeof(double));
  solution->states = malloc(step_count * sizeof(double *));
  if (!solution->times || !solution->states) {
    free(solution->times);
    free(solution->states);
    free(solution);
    goto cleanup_and_fail;
  }

  solution->num_steps = step_count;
  solution->dim = dim;
  memcpy(solution->times, times, step_count * sizeof(double));
  memcpy(solution->states, states, step_count * sizeof(double *));

  free(times);
  free(states);
  free(y_current);
  free(y_temp);
  free(k1);
  free(k2);
  free(k3);
  free(k4);
  free(k5);
  free(k6);
  free(k7);
  free(err_vec);
  return solution;

cleanup_and_fail:
  for (size_t i = 0; i < step_count; ++i)
    free(states[i]);
  free(times);
  free(states);
  free(y_current);
  free(y_temp);
  free(k1);
  free(k2);
  free(k3);
  free(k4);
  free(k5);
  free(k6);
  free(k7);
  free(err_vec);
  return NULL;
}
