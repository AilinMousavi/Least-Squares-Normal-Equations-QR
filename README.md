# Least Squares Solution Using Normal Equations and Gram-Schmidt QR Decomposition

## Overview

This project solves square linear systems using the least-squares approach. It combines the normal equations, QR decomposition via the Gram-Schmidt process, and backward substitution.

The program is written from scratch in Python, without external numerical libraries. It also computes the residual vector and its Euclidean norm to measure the accuracy of the solution.

## Mathematical Background

Given a square linear system

<p align="center"><b>Ax = b</b>,</p>

the least-squares approach looks for a solution **x** that minimizes the squared Euclidean norm of the residual:

<p align="center">min<sub>x</sub> ‖Ax − b‖<sub>2</sub><sup>2</sup></p>

### 1. Normal Equations

The least-squares solution satisfies the normal equations:

<p align="center">AᵀA x = Aᵀb</p>

### 2. QR Decomposition

To solve this system, the program applies the Gram-Schmidt process to **AᵀA** to obtain its QR decomposition:

<p align="center">AᵀA = QR</p>

where **Q** is an orthogonal matrix and **R** is an upper-triangular matrix.

Substituting this decomposition into the normal equations gives

<p align="center">QRx = Aᵀb</p>

Multiplying both sides by **Qᵀ** (since QᵀQ = I) gives

<p align="center">Rx = QᵀAᵀb</p>

### 3. Backward Substitution

Since **R** is upper triangular, the system is solved with backward substitution to obtain the solution vector **x**.

### 4. Residual Calculation

Finally, the program computes the residual vector

<p align="center">r = Ax − b</p>

and its Euclidean norm

<p align="center">‖r‖<sub>2</sub> = √( r<sub>1</sub><sup>2</sup> + r<sub>2</sub><sup>2</sup> + … + r<sub>n</sub><sup>2</sup> )</p>

This measures how closely the computed solution satisfies the original system.

## Implementation

The project implements the following operations from scratch:

- Matrix transposition and multiplication.
- Matrix-vector multiplication.
- Vector addition, scaling, and Euclidean norm calculation.
- QR decomposition using the Gram-Schmidt process.
- Backward substitution for upper-triangular systems.
- Residual calculation and error measurement.

The program also displays intermediate matrices, including **AᵀA**, **Q**, and **R**, so the QR decomposition can be inspected.

## How to Run

Make sure Python 3 is installed. Clone the repository, navigate to the project directory, and run:

```bash
python main.py
```

The program will ask for:

1. The size **n** of the square matrix.
2. The **n** rows of matrix **A**, with elements separated by spaces.
3. The **n** elements of vector **b**.

For example, for a 4 × 4 system:

```text
Enter the size of the square matrix (n): 4

Row 1: 0 2 0 1
Row 2: 2 2 3 2
Row 3: 4 -3 0 1
Row 4: 6 1 -6 -5

Enter the 4 elements of vector b: 0 -2 -7 6
```

The program then displays the intermediate calculations, the solution vector, the residual, and the residual norm.

## Testing

A built-in testing function verifies the implementation using the example discussed in class.

To run the test:

```bash
python main.py --test
```

The test compares the computed solution with the expected solution and checks that the residual norm is sufficiently close to zero.

## What I Learned

Through this project, I gained practical experience with several numerical linear algebra concepts, including the normal equations, QR decomposition, the Gram-Schmidt process, and backward substitution.

Implementing these methods from scratch helped me understand how matrix operations and orthogonalization work together to solve linear systems. I also gained experience evaluating numerical solutions using residuals and their norms.
