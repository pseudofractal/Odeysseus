// Copyright (c) 2024 pseudofractal
#ifndef INCLUDE_ODEYSSEUS_PROBLEM_H_
#define INCLUDE_ODEYSSEUS_PROBLEM_H_

/**
 * @file problem.h
 * @brief Defines the structure and functions for an Initial Value Problem
 * (IVP).
 * @author pseudofractal
 * @date 2024-04-20
 */

#ifdef __cplusplus
// No name mangling
extern "C" {
#endif

/**
 * @brief Function pointer type for the ODE system's derivative function.
 *
 * This function computes the derivative of the state vector `y` at a given time
 * `t`. It corresponds to the function f in the ODE y'(t) = f(t, y).
 *
 * @param t The current time.
 * @param dim The dimension of the state vector.
 * @param y An array of size `dim` representing the current state vector.
 * @param dydt An array of size `dim` where the computed derivatives should be
 * stored.
 * @param params A user-provided pointer to any additional parameters needed by
 * the function.
 */
typedef void (*ode_function_t)(double t, int dim, const double y[],
                               double dydt[], void *params);

/**
 * @struct ode_problem_t
 * @brief Represents an Initial Value Problem (IVP) for an ODE solver.
 *
 * @details
 * This structure encapsulates all the necessary components of an IVP:
 * - The ODE derivative function (`func`)
 * - The initial time (`t_initial`)
 * - The initial state vector (`y_initial`)
 * - The dimension of the system (`dim`)
 * - Optional user-defined parameters (`params`)
 *
 * @note
 * It is typically created using ::ode_problem_create and destroyed using
 * ::ode_problem_destroy.
 *
 * @see ode_problem_create
 * @see ode_problem_destroy
 *
 * @code
 * // Example: dy/dt = -y
 * void decay(double t, int dim, const double y[], double dydt[], void *params)
 * { dydt[0] = -y[0];
 * }
 *
 * int main() {
 *     double y0[] = {1.0};
 *     ode_problem_t *prob = ode_problem_create(decay, 0.0, y0, 1, NULL);
 *     // ... pass prob to solver ...
 *     ode_problem_destroy(prob);
 * }
 * @endcode
 */
typedef struct {
  /** @var ode_problem_t::func
   *  @brief The ODE function \( f(t, y) \).
   *
   *  This function computes the derivative of the state vector at a given time.
   *  Must match the ::ode_function_t signature.
   */
  ode_function_t func;

  /** @var ode_problem_t::t_initial
   *  @brief The initial time for the integration.
   */
  double t_initial;

  /** @var ode_problem_t::y_initial
   *  @brief Pointer to the initial state vector.
   *
   *  This is a copy of the array passed to ::ode_problem_create.
   */
  double *y_initial;

  /** @var ode_problem_t::dim
   *  @brief The dimension (number of variables) in the system.
   */
  int dim;

  /** @var ode_problem_t::params
   *  @brief User-defined parameters passed to the ODE function.
   *
   *  Can be NULL if no extra parameters are needed.
   */
  void *params;
} ode_problem_t;

/**
 * @brief Creates and allocates a new ODE problem.
 *
 * This function allocates memory for a new `ode_problem_t` and its internal
 * copy of the initial state vector. The caller retains ownership of the
 * original `y_initial` array.
 *
 * @param func The derivative function for the ODE system. Must not be NULL.
 * @param t_initial The starting time for the integration.
 * @param y_initial An array of size `dim` for the initial state. Must not be
 * NULL.
 * @param dim The dimension of the state vector. Must be greater than 0.
 * @param params A pointer to user-defined parameters, can be NULL.
 * @return A pointer to the newly created `ode_problem_t`, or NULL on failure.
 */
ode_problem_t *ode_problem_create(ode_function_t func, double t_initial,
                                  const double y_initial[], int dim,
                                  void *params);

/**
 * @brief Frees the memory associated with an ODE problem.
 *
 * @param problem A pointer to the `ode_problem_t` to be destroyed. If NULL, the
 * function does nothing.
 */
void ode_problem_destroy(ode_problem_t *problem);

#ifdef __cplusplus
}
#endif

#endif // INCLUDE_ODEYSSEUS_PROBLEM_H_
