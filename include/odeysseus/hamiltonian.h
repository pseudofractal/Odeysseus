// Copyright (c) 2024 pseudofractal
#ifndef INCLUDE_ODEYSSEUS_HAMILTONIAN_H_
#define INCLUDE_ODEYSSEUS_HAMILTONIAN_H_

/**
 * @file hamiltonian.h
 * @brief Defines structures and functions for Hamiltonian systems.
 * @author pseudofractal
 * @date 2024-09-07
 *
 * @details This header provides the necessary data structures for defining
 * Hamiltonian dynamics, which are common in classical mechanics. These systems
 * are described by generalized coordinates (q) and momenta (p). The solvers
 * for these systems, like Symplectic Euler, often require separate functions
 * for the derivatives of q and p.
 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Function pointer type for a Hamiltonian system's derivative function.
 *
 * This signature is used for both the coordinate and momentum derivatives.
 *
 * @param t The current time.
 * @param dim The dimension of the coordinate/momentum space (number of q's or
 * p's).
 * @param q An array of size `dim` representing the current coordinates.
 * @param p An array of size `dim` representing the current momenta.
 * @param deriv An array of size `dim` where the computed derivatives (dq/dt or
 * dp/dt) should be stored.
 * @param params A user-provided pointer to any additional parameters.
 */
typedef void (*ode_hamiltonian_func_t)(double t, int dim, const double q[],
                                       const double p[], double deriv[],
                                       void *params);

/**
 * @struct ode_hamiltonian_problem_t
 * @brief Represents a Hamiltonian Initial Value Problem for a symplectic
 * solver.
 *
 * @details This structure encapsulates the components of a separable
 * Hamiltonian system, where `H(q, p) = T(p) + V(q)`. It requires two functions:
 * one for the derivative of momentum (typically the force, `-∂V/∂q`), and one
 * for the derivative of position (typically `+∂T/∂p`).
 */
typedef struct {
  /** @var ode_hamiltonian_problem_t::p_dot_func
   *  @brief Function to compute the time derivative of momentum, `dp/dt`.
   *  For a standard mechanical system, this is the force function `F(q)`.
   */
  ode_hamiltonian_func_t p_dot_func;

  /** @var ode_hamiltonian_problem_t::q_dot_func
   *  @brief Function to compute the time derivative of coordinates, `dq/dt`.
   *  For a standard mechanical system, this is `p/m`.
   */
  ode_hamiltonian_func_t q_dot_func;

  /** @var ode_hamiltonian_problem_t::t_initial
   *  @brief The initial time for the integration.
   */
  double t_initial;

  /** @var ode_hamiltonian_problem_t::q_initial
   *  @brief Pointer to the initial coordinates. A copy is stored.
   */
  double *q_initial;

  /** @var ode_hamiltonian_problem_t::p_initial
   *  @brief Pointer to the initial momenta. A copy is stored.
   */
  double *p_initial;

  /** @var ode_hamiltonian_problem_t::dim
   *  @brief The dimension of the configuration space (number of q's and p's).
   */
  int dim;

  /** @var ode_hamiltonian_problem_t::params
   *  @brief User-defined parameters passed to the derivative functions.
   */
  void *params;
} ode_hamiltonian_problem_t;

/**
 * @brief Creates and allocates a new Hamiltonian ODE problem.
 *
 * @param p_dot_func The function for `dp/dt`. Must not be NULL.
 * @param q_dot_func The function for `dq/dt`. Must not be NULL.
 * @param t_initial The starting time.
 * @param q_initial Array of initial coordinates. Must not be NULL.
 * @param p_initial Array of initial momenta. Must not be NULL.
 * @param dim The dimension of the coordinate/momentum space. Must be > 0.
 * @param params A pointer to user-defined parameters, can be NULL.
 * @return A pointer to the created problem, or NULL on failure.
 */
ode_hamiltonian_problem_t *
ode_hamiltonian_problem_create(ode_hamiltonian_func_t p_dot_func,
                               ode_hamiltonian_func_t q_dot_func,
                               double t_initial, const double q_initial[],
                               const double p_initial[], int dim, void *params);

/**
 * @brief Frees the memory associated with a Hamiltonian ODE problem.
 * @param problem A pointer to the problem to be destroyed.
 */
void ode_hamiltonian_problem_destroy(ode_hamiltonian_problem_t *problem);

#ifdef __cplusplus
}
#endif

#endif // INCLUDE_ODEYSSEUS_HAMILTONIAN_H_
