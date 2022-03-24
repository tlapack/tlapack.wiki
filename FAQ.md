# Frequently Asked Questions

### 1. Why do \<T\>LAPACK make a distinction between matrices and vectors?

When an routine in \<T\>LAPACK receives a matrix `A`, the routine will:

- access the data through `A(i,j)`.
- have layout, write and read policies.
- implement block operations: submatrix, rows, row, cols, col, diag.
- implement functions: nrows, ncols.

When an routine in \<T\>LAPACK receives a vector `v`, the routine will:

- access the data through `v[i]`.
- implement the block operation: subvector.
- implement the function: size.

**Can a matrix `A` be used as a vector in a given \<T\>LAPACK algorithm?**

Yes, provided the \<T\>LAPACK abstract matrix:

- defines access the data through `A[i]`.
- implement the block operation: subvector.
- implement the function: size.

**Can a vector be used as a matrix?**

Yes, and the answer is analogous, but now we need to add the functionality of matrices in the \<T\>LAPACK abstract vector.

Moreover,

1. the distinction between matrices and vectors allows us to use `std::vector` and `std::array` as vectors in \<T\>LAPACK. They can never be used as matrices since those classes do not implement access receiving 2 indexes.
2. Another example is for the support of `kokkos::mdspan`. Their matrices (arrays with 2 extents) only implement access receiving 2 indexes. Their vectors (arrays with 1 extent) only implement access receiving 1 index. So, the vector in `kokkos::mdspan` is another example that cannot be treated as a matrix.