/**
 * @file solution.c
 * @brief Implementation of the memory management for the ode_solution_t struct.
 */
#include <odeysseus/solution.h>
#include <stdlib.h>

/**
 * @brief See header ::ode_solution_destroy
 */
void ode_solution_destroy(ode_solution_t *solution) {
  if (!solution) {
    return;
  }
  // Free things one by one
  if (solution->states) {
    for (int i = 0; i < solution->num_steps; i++) {
      // State vector row for each time stamp
      free(solution->states[i]);
    }
    // Array of Pointers
    free(solution->states);
  }
  free(solution->times); // Time grid
  free(solution);        // Struct itself
}
