# 🔢 Jacobi Eigenvalue Solver

C++ implementation of the **Jacobi rotation method** for computing the eigenvalues and eigenvectors of symmetric matrices, with an application to the **normal modes of a coupled mass-spring system**.

## Overview

This project implements the **Jacobi iterative diagonalization method** from scratch to numerically determine the eigenvalues and eigenvectors of a real symmetric matrix.

The method is applied to the dynamical matrix

$$
K_r = M^{-1}K,
$$

where (K) is the stiffness matrix and (M) is the mass matrix of a system of coupled oscillators.

The resulting eigenvalues characterize the squared angular frequencies of the system, while the corresponding eigenvectors describe its **normal modes of oscillation**.

The implementation also includes a numerical verification of the eigenvalue equation

$$
A\mathbf{v}_i = \lambda_i\mathbf{v}_i.
$$

---

## ✨ Features

* Implementation of the **Jacobi rotation algorithm** for symmetric matrices.
* Numerical computation of **eigenvalues and eigenvectors**.
* Identification of the largest off-diagonal element at each iteration.
* Iterative diagonalization using orthogonal Jacobi rotations.
* Configurable numerical convergence tolerance.
* Accumulation of the eigenvector transformation matrix.
* Verification of the eigenvalue equation for every eigenvalue-eigenvector pair.
* Application to a coupled **mass-spring system**.
* Implementation in standard **C++** using the `cmatrix` matrix library.

---

## ⚙️ Mathematical Background

### Jacobi Method

For a real symmetric matrix (A), the Jacobi method diagonalizes the matrix through a sequence of orthogonal rotations.

At each iteration, the algorithm identifies the largest off-diagonal element ($A_{ij}$) and constructs a rotation matrix that eliminates this element.

The rotation angle is determined from

$$
\theta =
\frac{1}{2}
\tan^{-1}
\left(
\frac{2A_{ij}}
{A_{ii}-A_{jj}}
\right).
$$

The transformation is then applied according to

$$
A' = R^T A R,
$$

where (R) is the corresponding Jacobi rotation matrix.

The process is repeated until the magnitude of the largest off-diagonal element falls below a specified tolerance:

$$
|A_{ij}| < \varepsilon.
$$

Once convergence is reached, the diagonal elements of the transformed matrix correspond to the eigenvalues of the original matrix.

The eigenvectors are obtained by accumulating the sequence of orthogonal rotations.

---

## 🌀 Application: Coupled Mass-Spring System

The algorithm is applied to a system consisting of four coupled masses connected by springs.

The stiffness matrix is constructed as

$$
K =
\begin{pmatrix}
2k & -k & 0 & 0 \\
-k & 2k & -k & 0 \\
0 & -k & 2k & -k \\
0 & 0 & -k & k
\end{pmatrix},
$$

while the mass matrix is

$$
M =
\begin{pmatrix}
m & 0 & 0 & 0 \\
0 & m & 0 & 0 \\
0 & 0 & m & 0 \\
0 & 0 & 0 & m
\end{pmatrix}.
$$

The corresponding dynamical matrix is

$$
K_r = M^{-1}K.
$$

The eigenvalue problem

$$
K_r \mathbf{v}_i = \lambda_i \mathbf{v}_i
$$

provides the normal modes of the system.

For a system of coupled oscillators, the eigenvalues are related to the angular frequencies through

$$
\lambda_i = \omega_i^2,
$$

so that

$$
\omega_i = \sqrt{\lambda_i}.
$$

The eigenvectors define the relative displacement pattern associated with each normal mode.

---

## 🔧 Parameters

The system is initialized with the following parameters:

```cpp
constexpr double mass = 3.0e3;
constexpr double springConstant = 5.5e3;

constexpr int n = 4;
constexpr double tolerance = 1.0e-8;
```

where:

| Parameter        | Description                                 |
| ---------------- | ------------------------------------------- |
| `mass`           | Mass of each oscillator                     |
| `springConstant` | Spring constant                             |
| `n`              | Dimension of the system                     |
| `tolerance`      | Convergence criterion for the Jacobi method |

The tolerance controls when the iterative diagonalization is considered converged.

---

## 🧮 Implementation

The program is divided into three main components.

### 1. Finding the maximum off-diagonal element

```cpp
findMaxOffDiagonal()
```

This function searches the upper triangular part of the matrix and returns the indices of the off-diagonal element with the largest absolute value.

This element determines the next Jacobi rotation.

### 2. Jacobi diagonalization

```cpp
jacobiDiagonalization()
```

This function performs the iterative diagonalization process.

It:

1. Finds the largest off-diagonal element.
2. Computes the Jacobi rotation angle.
3. Applies the rotation to the matrix.
4. Updates the eigenvector matrix.
5. Checks convergence.
6. Extracts the eigenvalues from the diagonal.

### 3. Eigenvalue equation verification

```cpp
verifyEigenvalueEquation()
```

The computed eigenvalues and eigenvectors are independently checked using

$$
A\mathbf{v}_i-\lambda_i\mathbf{v}_i.
$$

The result is considered valid when the residual is smaller than the specified numerical tolerance.

---

## 📊 Output

The program reports:

* The dynamical matrix ($K_r$).
* The number of Jacobi rotations required for convergence.
* The computed eigenvalues.
* The eigenvector matrix.
* The verification of the eigenvalue equation for each eigenvalue-eigenvector pair.

The eigenvalues can subsequently be converted into angular frequencies using

$$
\omega_i = \sqrt{\lambda_i}.
$$

---

## 📚 Numerical Method

The Jacobi method is particularly suitable for real symmetric matrices because each transformation is orthogonal and preserves the eigenvalues of the matrix.

Although more efficient eigensolvers are available in numerical libraries, implementing the Jacobi algorithm explicitly provides a useful illustration of:

* Iterative numerical diagonalization.
* Orthogonal transformations.
* Eigenvalue and eigenvector computation.
* Numerical convergence.
* Normal-mode analysis of coupled dynamical systems.

---

## 🎯 Purpose

This project was developed as part of computational and numerical methods applied to physics.

Its main purpose is to connect the numerical implementation of an eigenvalue algorithm with a physical problem: the determination of the **normal modes of a system of coupled oscillators**.

The project combines concepts from **linear algebra, numerical analysis, and classical mechanics** in a single computational implementation.

---

## 👤 Author

**Mathias Rendón Fernández**

Physics student interested in computational physics, numerical methods, and scientific computing.
