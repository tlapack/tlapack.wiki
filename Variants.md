# About the variants

Some routines in \<T\>LAPACK have variants. Look for instance at the routines for a Cholesky decomposition. We have the following variants:
* `potrf_blocked` - computes the Cholesky decomposition using a blocked algorithm.
* `potrf2` - computes the Cholesky decomposition using a recursive algorithm.

Each variant is a separate function. The function `potrf` is the common interface that receives a optional parameter of type `PotrfVariant` which is an enum class with the following values:
* `PotrfVariant::Blocked` - calls `potrf_blocked`.
* `PotrfVariant::Recursive` - calls `potrf2`.
The same pattern should be applied to all routines that have variants.

# Variants commonly used

## Blocked

The algorithm for blocked variants usually has a loop over the sets of columns or rows of the given matrix. The size of the blocks is usually a optional parameter of the function. Those routines make calls to other variants to solve the smaller problems. For instance, the blocked variant of the Cholesky decomposition calls the recursive variant to solve the smaller problems.

## Recursive

The algorithm for recursive variants usually splits a given matrix into a fixed number of smaller matrices. The smaller matrices are used on recursive calls for the same function. For instance, the recursive variant of the Cholesky decomposition splits the matrix into 4 smaller matrices and calls itself for two of them.

## Level 3

The algorithm for level 3 variants usually uses level 3 BLAS routines for most of the computation.

## Level 2

The algorithm for level 2 variants usually uses the level 1 and level 2 BLAS routines.

## Level 0

The algorithm for level 0 variants does not use any other routines. It is usually a collection of for loops and conditional statements that solve the problem. It represents a naive implementation of the algorithm.