//  Copyright (c) 2024 pseudofractal
#ifndef INCLUDE_ODEYSSEUS_SOLUTION_H_
#define INCLUDE_ODEYSSEUS_SOLUTION_H_

/**
 * @file solution.h
 * @brief Defines the structure and functions for handling solver results.
 * @author pseudofractal
 * @date 2024-04-20
 */

#ifdef __cplusplus
// No name mangling
extern "C" {
#endif

/**
 * @struct ode_solution_t
 * @brief Stores the results produced by an ODE solver.
 *
 * @details
 * This structure contains:
 * - The number of time steps in the computed solution (`num_steps`)
 * - The dimension of the system (`dim`)
 * - An array of time points (`times`)
 * - A 2D array of state vectors (`states`) with the indexing [num_steps][dim]
 *
 * The solver fills this structure after integrating an ODE problem.
 * Each entry in `times` corresponds to a row in `states`, where:
 * - `times[i]` is the time at step `i`
 * - `states[i]` is an array of length `dim` containing the state vector at that
 * time
 *
 * @note
 * Memory for this struct and its arrays is allocated by the library.
 * The user must call ::ode_solution_destroy to free it when done.
 *
 * @see ode_solution_destroy
 *
 * @code
 * // Example: Accessing the solution
 * for (int i = 0; i < solution->num_steps; i++) {
 *     printf("t = %f: ", solution->times[i]);
 *     for (int j = 0; j < solution->dim; j++) {
 *         printf("%f ", solution->states[i][j]);
 *     }
 *     printf("\n");
 * }
 * @endcode
 */
typedef struct {
  /** @var ode_solution_t::num_steps
   *  @brief Number of time steps in the solution.
   *
   *  This is the length of the `times` array and the number of rows in
   * `states`.
   */
  int num_steps;

  /** @var ode_solution_t::dim
   *  @brief Dimension of the state vector.
   *
   *  This is the number of variables in the ODE system.
   */
  int dim;

  /** @var ode_solution_t::times
   *  @brief Array of time points.
   *
   *  Length is `num_steps`. Each `times[i]` corresponds to the time for
   * `states[i]`.
   */
  double *times;

  /** @var ode_solution_t::states
   *  @brief 2D array of state vectors.
   *
   *  Indexed as `states[step][variable]`:
   *  - Outer index: time step (0 to `num_steps - 1`)
   *  - Inner index: variable index (0 to `dim - 1`)
   *
   *  Each row is a dynamically allocated array of length `dim`.
   */
  double **states;
} ode_solution_t;

/**
 * @brief Frees the memory associated with a solution.
 *
 * Deallocates the `ode_solution_t` struct and all its internal arrays.
 *
 * @param solution A pointer to the `ode_solution_t` to be destroyed. If NULL,
 * the function does nothing.
 */
void ode_solution_destroy(ode_solution_t *solution);

#ifdef __cplusplus
}
#endif

#endif // INCLUDE_ODEYSSEUS_SOLUTION_H_
