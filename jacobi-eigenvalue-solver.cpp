#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

#include "matclpro/include/cmatrix"

using techsoft::matrix;
using std::cout;
using std::endl;
using std::vector;

constexpr double PI = 3.14159265358979323846;

/**
 * Find the indices of the largest off-diagonal element
 * in absolute value.
 *
 * @param A Symmetric matrix.
 * @param n Matrix dimension.
 * @return A vector containing the row and column indices.
 */
vector<int> findMaxOffDiagonal(const matrix<double>& A, int n)
{
    double maxValue = 0.0;
    vector<int> indices(2);

    for (int i = 0; i < n; ++i)
    {
        for (int j = i + 1; j < n; ++j)
        {
            const double absValue = std::fabs(A(i, j));

            if (absValue > maxValue)
            {
                maxValue = absValue;
                indices[0] = i;
                indices[1] = j;
            }
        }
    }

    return indices;
}

/**
 * Compute the eigenvalues and eigenvectors of a symmetric matrix
 * using the Jacobi rotation method.
 *
 * @param A Matrix to be diagonalized. Modified in place.
 * @param U Matrix containing the eigenvectors.
 * @param eigenvalues Vector containing the eigenvalues.
 * @param n Matrix dimension.
 * @param tolerance Convergence tolerance.
 */
void jacobiDiagonalization(
    matrix<double>& A,
    matrix<double>& U,
    vector<double>& eigenvalues,
    int n,
    double tolerance)
{
    int rotationCount = 0;

    U.unit();
    eigenvalues.resize(n);

    while (true)
    {
        ++rotationCount;

        // Find the largest off-diagonal element.
        const vector<int> indices = findMaxOffDiagonal(A, n);
        const int iMax = indices[0];
        const int jMax = indices[1];

        // Check convergence.
        if (std::fabs(A(iMax, jMax)) < tolerance)
        {
            break;
        }

        // Compute the Jacobi rotation angle.
        double theta;

        if (A(iMax, iMax) == A(jMax, jMax))
        {
            theta = PI / 4.0;
        }
        else
        {
            theta = 0.5 * std::atan(
                2.0 * A(iMax, jMax) /
                (A(iMax, iMax) - A(jMax, jMax))
            );
        }

        const double cosTheta = std::cos(theta);
        const double sinTheta = std::sin(theta);

        // Store the relevant matrix elements before rotation.
        const double Aii = A(iMax, iMax);
        const double Ajj = A(jMax, jMax);
        const double Aij = A(iMax, jMax);

        // Apply the Jacobi rotation to the diagonal elements.
        A(iMax, iMax) =
            cosTheta * cosTheta * Aii +
            sinTheta * sinTheta * Ajj +
            2.0 * cosTheta * sinTheta * Aij;

        A(jMax, jMax) =
            sinTheta * sinTheta * Aii +
            cosTheta * cosTheta * Ajj -
            2.0 * cosTheta * sinTheta * Aij;

        // The selected off-diagonal elements are eliminated.
        A(iMax, jMax) = 0.0;
        A(jMax, iMax) = 0.0;

        // Update the remaining elements of A.
        for (int k = 0; k < n; ++k)
        {
            if (k != iMax && k != jMax)
            {
                const double Aik = A(iMax, k);
                const double Ajk = A(jMax, k);

                A(iMax, k) = cosTheta * Aik + sinTheta * Ajk;
                A(jMax, k) = -sinTheta * Aik + cosTheta * Ajk;

                // Preserve symmetry.
                A(k, iMax) = A(iMax, k);
                A(k, jMax) = A(jMax, k);
            }
        }

        // Accumulate the eigenvector transformations.
        for (int k = 0; k < n; ++k)
        {
            const double Uki = U(k, iMax);
            const double Ukj = U(k, jMax);

            U(k, iMax) = cosTheta * Uki + sinTheta * Ukj;
            U(k, jMax) = -sinTheta * Uki + cosTheta * Ukj;
        }

        // Check that the selected off-diagonal element was reduced.
        if (std::fabs(A(iMax, jMax)) >= tolerance)
        {
            cout << "Warning: off-diagonal elements are not decreasing."
                 << endl;
            break;
        }
    }

    // The diagonal elements of the resulting matrix
    // are the eigenvalues.
    for (int i = 0; i < n; ++i)
    {
        eigenvalues[i] = A(i, i);
    }

    cout << "Number of Jacobi rotations: "
         << rotationCount << endl << endl;
}

/**
 * Verify the eigenvalue equation
 *
 *     A v_i = lambda_i v_i
 *
 * for all computed eigenvalue-eigenvector pairs.
 *
 * @param A Original matrix.
 * @param U Matrix whose columns are the eigenvectors.
 * @param eigenvalues Computed eigenvalues.
 * @param tolerance Numerical tolerance.
 * @param n Matrix dimension.
 */
void verifyEigenvalueEquation(
    const matrix<double>& A,
    const matrix<double>& U,
    const vector<double>& eigenvalues,
    double tolerance,
    int n)
{
    cout << "Verification of the eigenvalue equation:"
         << endl;

    for (int j = 0; j < n; ++j)
    {
        bool satisfiesEquation = true;

        for (int i = 0; i < n; ++i)
        {
            double Av = 0.0;

            for (int k = 0; k < n; ++k)
            {
                Av += A(i, k) * U(k, j);
            }

            const double lambdaV = eigenvalues[j] * U(i, j);
            const double residual = Av - lambdaV;

            if (std::fabs(residual) > tolerance)
            {
                satisfiesEquation = false;
                break;
            }
        }

        if (satisfiesEquation)
        {
            cout << "Eigenvalue " << j + 1
                 << " and its corresponding eigenvector satisfy "
                    "the eigenvalue equation."
                 << endl;
        }
        else
        {
            cout << "Eigenvalue " << j + 1
                 << " and its corresponding eigenvector do not satisfy "
                    "the eigenvalue equation."
                 << endl;
        }
    }
}

int main()
{
    // Physical parameters.
    constexpr double mass = 3.0e3;
    constexpr double springConstant = 5.5e3;

    constexpr int n = 4;
    constexpr double tolerance = 1.0e-8;

    // Eigenvector matrix.
    matrix<double> U(n, n);

    // -------------------------------------------------------------------------
    // Stiffness matrix K
    // -------------------------------------------------------------------------

    matrix<double> K(n, n);
    K.null();

    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            if (i == j)
            {
                K(i, j) = 2.0 * springConstant;
            }
            else if (i == j + 1 || i + 1 == j)
            {
                K(i, j) = -springConstant;
            }
        }
    }

    // Boundary condition for the final mass.
    K(n - 1, n - 1) = springConstant;

    // -------------------------------------------------------------------------
    // Mass matrix M
    // -------------------------------------------------------------------------

    matrix<double> M(n, n);
    M.null();

    for (int i = 0; i < n; ++i)
    {
        M(i, i) = mass;
    }

    // -------------------------------------------------------------------------
    // Dynamical matrix: K_r = M^(-1) K
    // -------------------------------------------------------------------------

    matrix<double> Kr = !M * K;

    cout << endl << "Dynamical matrix K_r:" << endl;
    cout << Kr << endl << endl;

    // Copy of K_r used for the Jacobi diagonalization.
    matrix<double> diagonalizedMatrix = Kr;

    // Eigenvalues.
    vector<double> eigenvalues;

    // -------------------------------------------------------------------------
    // Jacobi diagonalization
    // -------------------------------------------------------------------------

    jacobiDiagonalization(
        diagonalizedMatrix,
        U,
        eigenvalues,
        n,
        tolerance
    );

    cout << "Eigenvalues:" << endl;

    for (int i = 0; i < n; ++i)
    {
        cout << "   Lambda " << i + 1
             << " = " << eigenvalues[i] << endl;
    }

    cout << endl << endl;

    cout << "Eigenvector matrix U:" << endl;
    cout << U << endl;

    // -------------------------------------------------------------------------
    // Verification of the eigenvalue equation
    // -------------------------------------------------------------------------

    verifyEigenvalueEquation(
        Kr,
        U,
        eigenvalues,
        tolerance,
        n
    );

    return 0;
}