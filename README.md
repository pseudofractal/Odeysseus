# Odeysseus

A modern C library for solving Ordinary Differential Equations (ODEs).

Odeysseus provides a simple and clean API for defining  
Initial Value Problems (IVPs) and computing their solutions using numerical methods.

## Features

* Written in standard C11.
* CMake-based build system for easy compilation.
* Simple data structures (`ode_problem_t`, `ode_solution_t`) for defining problems and handling results.
* Currently includes a Forward Euler solver.
* Test suite built with CTest for validation.

## How to Build the Library

The project includes a convenient build script.

**Prerequisites**:
* A C compiler (like GCC or Clang)
* CMake (version 3.15+)
* Ninja (optional, for faster builds)

To build the project, run the build script from the root directory:
```bash
./build.sh
```
This will create a `build/` directory containing the compiled static library (`libodeysseus.a`).

To build and run the test suite, use the `--test` flag:
```bash
./build.sh --test
```

## How to Use Odeysseus in Your Project

To use Odeysseus, you need the compiled static library (`libodeysseus.a`)  
and the public header files from the `include/` directory.

### 1. File Structure

First, build the library as described above.  
Then, arrange the necessary files in a directory  
structure that your project can access. For example:

```
my_app/
├── odeysseus/
│   ├── lib/
│   │   └── libodeysseus.a
│   └── include/
│       └── odeysseus/
│           ├── problem.h
│           ├── solution.h
│           └── solvers.h
└── main.c
```

### 2. Write Your Code

In your C code, include the Odeysseus headers to define and solve your ODE problem.

**`main.c` Example:**
```c
#include <odeysseus/problem.h>
#include <odeysseus/solvers.h>
#include <stdio.h>

// Define the derivative function for your ODE.
// This example solves y' = -y.
void decay_function(double t, int dim, const double y[], double dydt[], void *params) {
  (void)t; (void)dim; (void)params; // Unused parameters
  dydt[0] = -y[0];
}

int main() {
  // 1. Define the initial value problem
  double y0[] = {1.0}; // Initial state y(0) = 1
  ode_problem_t *problem = ode_problem_create(decay_function, 0.0, y0, 1, NULL);

  if (!problem) {
    fprintf(stderr, "Failed to create the ODE problem.\\n");
    return 1;
  }

  // 2. Solve the problem using a solver
  double step_size = 0.01;
  double t_final = 2.0;
  ode_solution_t *solution = ode_solve_forward_euler(problem, step_size, t_final);

  if (!solution) {
    fprintf(stderr, "Solver failed to return a solution.\\n");
    ode_problem_destroy(problem);
    return 1;
  }

  // 3. Access the results
  int last_step = solution->num_steps - 1;
  double final_time = solution->times[last_step];
  double final_y = solution->states[last_step][0];

  printf("Solution at t = %.2f is y = %f\\n", final_time, final_y);

  // 4. Clean up allocated memory
  ode_solution_destroy(solution);
  ode_problem_destroy(problem);

  return 0;
}
```

### 3. Compile and Link

To compile your application,  
you must tell the compiler where to find the Odeysseus header files (`-I`)  
and instruct the linker where to find the library file (`-L`)  
and which library to link against (`-l`).

```bash
gcc main.c -I./odeysseus/include -L./odeysseus/lib -lodeysseus -lm -o my_program
```

* `-I./odeysseus/include`: Specifies the path to the directory containing the `odeysseus` headers.
* `-L./odeysseus/lib`: Specifies the path to the directory containing the `libodeysseus.a` file.
* `-lodeysseus`: Tells the linker to link against the `odeysseus` library.
* `-lm`: The Odeysseus library uses functions from the math library, so you must link against it as well. [4:1]

Now you can run your compiled program:
```bash
./my_program
```
