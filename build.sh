#!/bin/bash

# A simple build script for the Odeysseus.
#
# Flags:
#   -c, --clean:  Remove the build directory before building.
#   -t, --test:   Run the test suite (ctest) after a successful build.
#   -h, --help:   Show this help message.

# Exit immediately if a command exits with a non-zero status.
set -e

# --- Configuration ---
BUILD_DIR="build"
GENERATOR="Ninja" # Use Ninja for faster builds if available, otherwise "Unix Makefiles"

# --- Functions ---
show_help() {
    echo "Usage: $(basename "$0") [-c] [-t]"
    echo ""
    echo "Options:"
    echo "  -c, --clean   Clean the build directory before building."
    echo "  -t, --test    Run ctest after a successful build."
    echo "  -h, --help    Display this help message."
}

# --- Argument Parsing ---
CLEAN_BUILD=0
RUN_TESTS=0

for arg in "$@"; do
    case $arg in
        -c|--clean)
        CLEAN_BUILD=1
        shift
        ;;
        -t|--test)
        RUN_TESTS=1
        shift
        ;;
        -h|--help)
        show_help
        exit 0
        ;;
    esac
done

# --- Main Script ---

# Check for Ninja build system
if ! command -v ninja &> /dev/null; then
    GENERATOR="Unix Makefiles"
fi

# Clean build directory if requested
if [ "$CLEAN_BUILD" -eq 1 ]; then
    echo "--- Cleaning build directory ---"
    rm -rf "$BUILD_DIR"
fi

# Configure the project with CMake
echo "--- Configuring project (Generator: $GENERATOR) ---"
cmake -S . -B "$BUILD_DIR" -G "$GENERATOR"

# Build the project
echo "--- Building project ---"
cmake --build "$BUILD_DIR"

# Run tests if requested
if [ "$RUN_TESTS" -eq 1 ]; then
    echo "--- Running tests ---"
    cd "$BUILD_DIR"
    ctest --verbose
    cd ..
fi

echo "--- Build complete ---"
