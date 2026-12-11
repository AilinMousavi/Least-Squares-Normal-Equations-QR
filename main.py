
import math
import sys

# Ailin Mousavi

def leading_submatrix(matrix, number):
    matrix_size = len(matrix)
    pishro_matrix = []
    if number == matrix_size - 1:
        return matrix
    else:
        for i in range(number + 1):
            list = []
            for j in range(number + 1):
                list.append(matrix[i][j])
            pishro_matrix.append(list)
        return pishro_matrix


# Creates a minor matrix by removing row I and column J.
def minor_matrix(I, J, matrix):
    length = len(matrix)
    m = []
    for i in range(length):
        list = []
        for j in range(length):
            if i != I and j != J:
                list.append(matrix[i][j])
        m.append(list)
    del m[0]
    return m


# Calculates a determinant recursively using cofactor expansion.
def determinant(A):
    determin = 0
    size = len(A)
    if size == 2:
        return ((A[0][0] * A[1][1]) - (A[0][1] * A[1][0]))
    elif size == 1:
        return A[0][0]
    else:
        for i in range(0, size):
            det_matrix = minor_matrix(0, i, A)
            size = len(det_matrix)
            a = A[0][i]
            # print(det_matrix, a, size)
            determin += ((-1) ** (i)) * a * (determinant(det_matrix))
    return determin


# Solves an upper-triangular system using backward substitution.
def back_substitution(a, b):
    # back substitution
    n = len(b)
    x = [float(0)] * n

    x[n - 1] = b[n - 1] / a[n - 1][n - 1]
    for i in range(n - 2, -1, -1):
        sum = 0
        for j in range(i + 1, n):
            sum += a[i][j] * x[j]
        x[i] = (b[i] - sum) / a[i][i]
    return x


# Creates a copy of a square matrix.
def copy_matrix(m):
    n = len(m)
    copy = []
    for i in range(n):
        copy.append([0] * n)
    for i in range(n):
        for j in range(n):
            copy[i][j] = m[i][j]

    return copy


# Creates a copy of a matrix with the specified dimensions.
def copy_rectangular_matrix(matrix, m, n):
    copy = []

    for i in range(m):
        list = [0] * n
        for j in range(n):
            list[j] = matrix[i][j]
        copy.append(list)
    return copy


# Calculates the Euclidean norm of a vector.
def euclidean_norm(b):
    sum = 0
    for i in b:
        sum += (i) * (i)
    norm2 = math.sqrt(sum)
    return norm2


# Converts a matrix into a list of its columns.
def get_columns(A):
    # It returns a list in which index zero contains column zero of matrix A, and so on.
    columns = []
    n = len(A)
    for i in range(n):
        columns.append([0] * n)

    for i in range(n):
        for j in range(n):
            columns[i][j] = A[j][i]
    return columns


# Converts the stored columns into the usual row-based matrix representation.
def get_rows(A):
    rows = []
    n = len(A)
    for i in range(n):
        rows.append([0] * n)

    for i in range(n):
        for j in range(n):
            rows[j][i] = A[i][j]
    return rows


# Multiplies every element of a vector by a scalar.
def scale_vector(number, border):
    n = len(border)
    for i in range(n):
        border[i] = number * (border[i])
    return border


# Adds two vectors element by element.
def add_vectors(b1, b2):
    n = len(b1)
    add = []
    for i in range(n):
        add.append(b1[i] + b2[i])
    return add


# Creates a copy of a vector.
def copy_vector(v):
    n = len(v)
    copy = [0] * n
    for i in range(n):
        copy[i] = v[i]
    return copy


# Gram-Schmidt process: calculates the QR decomposition of a matrix.
def gram_schmidt_qr(A):
    Q1 = []  # Stores the q_k columns.
    # Copies are used when accessing columns so that changes to a copied list
    # do not unintentionally affect the original Q1 matrix.
    n = len(A)
    matrix_a = get_columns(A)
    q = [0] * n
    R = []
    for i in range(n):
        R.append([0] * n)

    # Normalize the first column.
    norm2_a0 = euclidean_norm(matrix_a[0])
    R[0][0] = norm2_a0
    # print('matrix_a[0]', matrix_a[0])
    q[0] = scale_vector(1 / (norm2_a0), matrix_a[0])

    Q1.append(q[0].copy())
    # print('Q1[0],', Q1[0])

    # Calculate the remaining orthogonal columns.
    for k in range(1, n):
        sum = [0] * n

        # print('we are at k ', k)
        # print('sum is ', sum)
        for i in range(k):

            if i != k:
                R[i][k] = 0
                # print('Q1[0] is ', Q1[0], "Q1 is: ", Q1)
                for index in range(n):  # (q_i)^T * a_k
                    Qi = copy_rectangular_matrix(Q1, len(Q1), n)
                    R[i][k] += (Qi[i][index]) * (matrix_a[k][index])

            copyQ1 = copy_rectangular_matrix(Q1, len(Q1), n)
            # print('rik is ', R[i][k])
            rik_dar_qi = (scale_vector(-1 * (R[i][k]), copyQ1[i]))
            # print('rik_dar_qi is ', rik_dar_qi)
            sum = add_vectors(sum, rik_dar_qi)
            # print('sum is', sum)

        # print('matrix_a[k] ', matrix_a[k])
        # print('sum is ', sum)
        qk = add_vectors(sum, matrix_a[k])
        # print('not main_qk is', qk)

        # Calculate the diagonal entry of R and normalize the new column.
        R[k][k] = euclidean_norm(qk)
        main_qk = scale_vector(1 / (euclidean_norm(qk)), qk)

        # print(Q1[0])
        # print("qk main ", main_qk)
        Q1.append(main_qk.copy())
        # print('Q1K is', Q1[k])
        # print("k, i and q:", k, i, Q1)

    return Q1, R


# Multiplies two matrices.
def multiply_matrices(X, Y):
    Z = []
    n = len(X)
    for i in range(n):
        list = []
        for j in range(len(Y[0])):
            Z_ij = 0
            for k in range(len(Y)):
                Z_ij += X[i][k] * Y[k][j]
            list.append(Z_ij)
        Z.append(list)
    return Z


# Prints a matrix row by row.
def print_matrix(m):
    n = len(m)
    for i in range(n):
        print(m[i])


# Calculates the transpose of a matrix.
def transpose_matrix(A):
    AT = []
    n = len(A)
    for i in range(n):
        AT.append([0] * n)
    for i in range(n):
        for j in range(n):
            AT[j][i] = A[i][j]
    return AT


# Multiplies a matrix by a vector.
def multiply_matrix_vector(matrix, v):
    n = len(v)
    boradar_answer = [0] * n
    for i in range(n):
        sum = 0
        for j in range(n):
            sum += matrix[i][j] * v[j]
        boradar_answer[i] = sum
    return boradar_answer


# Main function for Part B.
def solve_least_squares(matrix_a, matrix_b):
    print()
    print()
    print()

    # Make copies of the input matrix and vector.
    a = copy_matrix(matrix_a)
    b = copy_vector(matrix_b)

    # Construct the normal equations: A^T A x = A^T b.
    aT = transpose_matrix(a)
    ATA = multiply_matrices(aT, a)
    B_bar = multiply_matrix_vector(aT, b)

    print("PART B: SOLVING ... ")
    print("main matrix a is: ")
    print_matrix(a)
    print("  vector b is : ", b)

    # Apply Gram-Schmidt QR decomposition to A^T A.
    q, R = gram_schmidt_qr(ATA)
    Q = get_rows(q)

    print("matrix Q is: ")
    print_matrix(Q)
    print()
    print("matrix R is : ")
    print_matrix(R)
    print()
    print("AT * A is: ")
    print_matrix(ATA)
    print()
    print("for checking Q*R is : ")
    print_matrix(multiply_matrices(Q, R))
    print()

    # Transform the system into Rx = Q^T A^T b.
    QT = transpose_matrix(Q)
    QTB_bar = multiply_matrix_vector(QT, B_bar)

    # Solve the resulting upper-triangular system.
    answerX = back_substitution(R, QTB_bar)
    print("Answer for minimum square is: ", answerX)

    # Calculate the residual vector Ax - b.
    AX = multiply_matrix_vector(a, answerX)
    _B = scale_vector(-1, b)
    AX_B = add_vectors(AX, _B)
    print("Error vector AX - B is : ", AX_B)

    # Calculate the Euclidean norm of the residual.
    print("The norm2 of error vector is: ", euclidean_norm(AX_B))

    return answerX


# Tests the solver using the example discussed in class.
def test_solver():
    a3 = [
        [0, 2, 0, 1],
        [2, 2, 3, 2],
        [4, -3, 0, 1],
        [6, 1, -6, -5]
    ]
    b3 = [0, -2, -7, 6]

    expected_solution = [-0.5, 1, 1 / 3, -2]

    print("Running the test...")
    calculated_solution = solve_least_squares(a3, b3)

    # Check that the calculated solution is close to the expected solution.
    for calculated, expected in zip(calculated_solution, expected_solution):
        assert math.isclose(calculated, expected, abs_tol=1e-9), (
            f"Expected {expected}, but got {calculated}"
        )

    # Check that the residual is approximately zero.
    residual = add_vectors(multiply_matrix_vector(a3, calculated_solution),
                           scale_vector(-1, copy_vector(b3)))

    assert euclidean_norm(residual) < 1e-9, (
        "The residual is not sufficiently close to zero."
    )

    print("Test passed successfully!")


# Gets the matrix and vector from the user.
def run_interactive():
    print("Solving a square linear system using normal equations and QR decomposition.")

    # Ask for the dimensions of the square matrix.
    while True:
        try:
            n = int(input("\nEnter the size of the square matrix (n): "))
            if n > 0:
                break
            print("Please enter a positive integer.")
        except ValueError:
            print("Invalid input. Please enter an integer.")

    # Read the matrix one row at a time.
    matrix_a = []
    print(f"\nEnter the {n} rows of matrix A.")
    print("Separate the elements of each row with spaces.")

    for i in range(n):
        while True:
            try:
                row = list(map(float, input(f"Row {i + 1}: ").split()))
                if len(row) == n:
                    matrix_a.append(row)
                    break
                print(f"Please enter exactly {n} numbers.")
            except ValueError:
                print("Invalid input. Please enter numerical values.")

    # Read the right-hand-side vector b.
    while True:
        try:
            matrix_b = list(map(float, input(
                f"\nEnter the {n} elements of vector b, separated by spaces: "
            ).split()))

            if len(matrix_b) == n:
                break
            print(f"Please enter exactly {n} numbers.")
        except ValueError:
            print("Invalid input. Please enter numerical values.")

    # Solve the system using the existing implementation.
    solve_least_squares(matrix_a, matrix_b)


# Run either the built-in test or the interactive program.
if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--test":
        test_solver()
    else:
        run_interactive()
