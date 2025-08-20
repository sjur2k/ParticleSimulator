#pragma once
constexpr int numShells = 2; // Number of hexagonal shells
constexpr double epsilon = 1.0; // Interaction strength factor
constexpr double m = 1.0; // Particle mass
constexpr double a = 1.0; // Equilibrium distance
constexpr double r0 = 1.1; // Initial inter-particle distance
constexpr double V0 = 0.01; // Initial particle speed

// Simulation constants
constexpr int simSteps = 1000;
constexpr double dt = 0.01;

typedef struct{
    double x;
    double y;
}Position;

typedef struct{
    double x;
    double y;
}Velocity;

typedef struct{
    double x;
    double y;
}Force;