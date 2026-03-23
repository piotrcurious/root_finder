# root_finder
Simple root finder illustrating numerical methods for polynomial root approximation.

This repository contains various implementations for finding roots of polynomials of various degrees, including high-degree (septic) equations.

## Overview

The projects in this repository focus on numerical methods rather than symbolic ones, as general polynomials of degree five or higher cannot be solved by radicals (Abel-Ruffini theorem). Instead, we use robust iterative algorithms.

### Implementations

- **root_finder.cpp**: Implements the **Durand-Kerner method** (also known as the Weierstrass method) to find all roots of a 6th-degree polynomial simultaneously. It demonstrates how to approximate roots using standard C++ features like `std::complex` and `std::vector`.
- **arbitrary.cpp**: Provides a general-purpose numerical solver for polynomials of arbitrary degree with complex coefficients, using an optimized Durand-Kerner iteration with Aberth-style initial guesses.
- **7th_seal.ino**: An Arduino-compatible sketch that solves septic equations ($x^7 + px + q = 0$) using a **2D Newton-Raphson solver**. It represents roots in the form $x = a + b\zeta$, where $\zeta$ is a primitive 7th root of unity, and iteratively solves for the real parameters $a$ and $b$.

## Numerical Methods

### Durand-Kerner Method
The Durand-Kerner method is used in `root_finder.cpp` and `arbitrary.cpp`. It finds all roots $\alpha_i$ of a monic polynomial $P(z)$ by iterating:
$$z_i^{(k+1)} = z_i^{(k)} - \frac{P(z_i^{(k)})}{\prod_{j \neq i} (z_i^{(k)} - z_j^{(k)})}$$
This method is preferred for its simplicity and simultaneous convergence to all roots.

### 2D Newton-Raphson
In `7th_seal.ino`, we treat the complex equation $f(a, b) = 0$ as a system of two real equations (real and imaginary parts) and apply the multivariate Newton-Raphson method:
$$\mathbf{J} \Delta \mathbf{x} = -\mathbf{f}(\mathbf{x})$$
where $\mathbf{J}$ is the Jacobian matrix of partial derivatives with respect to parameters $a$ and $b$.
