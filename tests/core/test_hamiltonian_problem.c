#include <odeysseus/hamiltonian.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Dummy functions for testing
void dummy_p_dot(double t, int dim, const double q[], const double p[], double deriv[], void *params) {
    (void)t; (void)dim; (void)q; (void)p; (void)deriv; (void)params;
}
void dummy_q_dot(double t, int dim, const double q[], const double p[], double deriv[], void *params) {
    (void)t; (void)dim; (void)q; (void)p; (void)deriv; (void)params;
}

// Assertion helper
int check(int condition, const char* message) {
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", message);
        return 1;
    }
    return 0;
}

int test_creation_and_destruction() {
    printf("  Running test: Creation and Destruction...\n");
    int failures = 0;

    double q0[] = {1.0, 2.0};
    double p0[] = {3.0, 4.0};
    int dim = 2;
    double t0 = 0.5;
    int dummy_param = 42;

    ode_hamiltonian_problem_t *prob = ode_hamiltonian_problem_create(
        dummy_p_dot, dummy_q_dot, t0, q0, p0, dim, &dummy_param
    );

    failures += check(prob != NULL, "Problem should be created successfully.");
    if (prob == NULL) return 1; // Cannot proceed if creation failed

    failures += check(prob->p_dot_func == dummy_p_dot, "p_dot_func not set correctly.");
    failures += check(prob->q_dot_func == dummy_q_dot, "q_dot_func not set correctly.");
    failures += check(prob->t_initial == t0, "t_initial not set correctly.");
    failures += check(prob->dim == dim, "dim not set correctly.");
    failures += check(prob->params == &dummy_param, "params not set correctly.");
    failures += check(memcmp(prob->q_initial, q0, dim * sizeof(double)) == 0, "q_initial not copied correctly.");
    failures += check(memcmp(prob->p_initial, p0, dim * sizeof(double)) == 0, "p_initial not copied correctly.");
    failures += check(prob->q_initial != q0, "q_initial should be a copy, not a pointer to the original.");
    failures += check(prob->p_initial != p0, "p_initial should be a copy, not a pointer to the original.");

    ode_hamiltonian_problem_destroy(prob);
    printf("    PASS: Creation and destruction seems to work.\n");
    return failures;
}

int test_invalid_creation() {
    printf("  Running test: Invalid Creation...\n");
    int failures = 0;
    double q0[] = {1.0};
    double p0[] = {1.0};

    // Test NULL function pointers
    ode_hamiltonian_problem_t *prob1 = ode_hamiltonian_problem_create(NULL, dummy_q_dot, 0.0, q0, p0, 1, NULL);
    failures += check(prob1 == NULL, "Creation should fail with NULL p_dot_func.");
    ode_hamiltonian_problem_destroy(prob1);

    ode_hamiltonian_problem_t *prob2 = ode_hamiltonian_problem_create(dummy_p_dot, NULL, 0.0, q0, p0, 1, NULL);
    failures += check(prob2 == NULL, "Creation should fail with NULL q_dot_func.");
    ode_hamiltonian_problem_destroy(prob2);

    // Test invalid dimension
    ode_hamiltonian_problem_t *prob3 = ode_hamiltonian_problem_create(dummy_p_dot, dummy_q_dot, 0.0, q0, p0, 0, NULL);
    failures += check(prob3 == NULL, "Creation should fail with dim <= 0.");
    ode_hamiltonian_problem_destroy(prob3);

    // Test NULL initial conditions
    ode_hamiltonian_problem_t *prob4 = ode_hamiltonian_problem_create(dummy_p_dot, dummy_q_dot, 0.0, NULL, p0, 1, NULL);
    failures += check(prob4 == NULL, "Creation should fail with NULL q_initial.");
    ode_hamiltonian_problem_destroy(prob4);

    ode_hamiltonian_problem_t *prob5 = ode_hamiltonian_problem_create(dummy_p_dot, dummy_q_dot, 0.0, q0, NULL, 1, NULL);
    failures += check(prob5 == NULL, "Creation should fail with NULL p_initial.");
    ode_hamiltonian_problem_destroy(prob5);

    // Test that destroy handles NULL gracefully
    ode_hamiltonian_problem_destroy(NULL);
    printf("    PASS: Invalid creation attempts were handled correctly.\n");

    return failures;
}

int main() {
    printf("Running test: Hamiltonian Problem Core...\n");
    int total_failures = 0;
    total_failures += test_creation_and_destruction();
    total_failures += test_invalid_creation();

    if (total_failures == 0) {
        printf("PASS: All Hamiltonian problem core tests passed.\n");
        return 0;
    } else {
        fprintf(stderr, "FAIL: %d assertion(s) failed in Hamiltonian problem core tests.\n", total_failures);
        return 1;
    }
}
