# About the variants

Some routines in \<T\>LAPACK have variants. Look for instance at the routines for a Cholesky decomposition. We currently have the following variants:
* `potrf_blocked` - computes the Cholesky decomposition using a blocked algorithm.
* `potrf2` - computes the Cholesky decomposition using a recursive algorithm.

All variants have the same interface. (Some differences can be "hidden" in the `opts` parameter.) Each variant is a separate function. The function `potrf` is the common interface that receives an optional parameter of type `PotrfVariant` which is an enum class with the following values:
* `PotrfVariant::Blocked` - calls `potrf_blocked`.
* `PotrfVariant::Recursive` - calls `potrf2`.
The same pattern should be applied to all routines that have variants.

# Types of variants commonly used

## Left-looking, Right-looking, Crout, etc.

There is a collection of variants to perform an LU, QR, Cholesky factorization, etc. You might have heard of names such as left-looking, right-looking, Crout, Doolittle, bordered, etc. All these variants are loop rearrangements from each other. A compiler should be able to perform loop transformation to go from variant to the another. The left-looking variant is better in term of I/O, performs (in general) half less I/O than the right variant, and it performs the minimum amount of "write" (most of the I/O are "read"). It a good variant when I/O is a bottleneck. The right-looking variant exhibits great parallelism in the trailing matrix update phase. It is a great option on a multicore system with a multithreaded BLAS. If the matrix is not SPD, the bordered variant of Cholesky "breaks" with the least amount of FLOPS, so the bordered variant is a good method to determine whether a matrix is SPD or not.

## Mathematical Variants

There are many ways to solve the symmetric eigenvalue problem: (1) Divide and Conquer, (2) Jacobi's method, (3) Sturm sequences, (4) MRRR, (5) Symmetric QR algorithm, (6) Bisection and Inverse Iteration. Probably more. Many of these methods have an interest in a particular situation.

## Blocked

The algorithm for blocked variants usually has a loop over the sets of columns or rows of the given matrix that process the matrix block by block. The size of the block is usually an optional parameter of the function and typically called `NB`. `NB` is a tuning parameter that is chosen to have good performance. A blocked algorithm will be a Level 3 algorithm and will rely on Level 3 BLAS for good performances. Those routines make calls to other variants to solve the smaller problems. For instance, the blocked variant of the Cholesky decomposition currently in \<T\>LAPACK calls the recursive variant to solve the smaller problems. A blocked variant can call itself with a smaller block size to enable multi-level blocking. (E.g., block the algorithm for L3 cache, then block for L1 cache, etc.) Another standard way to solve the subproblem is to use the Level 2 variant.

## Recursive

The algorithm for recursive variants usually splits a given matrix into a fixed number of smaller matrices. The smaller matrices are used on recursive calls for the same function. For instance, the recursive variant of the Cholesky decomposition splits the matrix into four smaller matrices and calls itself for two of them.

## Level 3

The algorithm for level 3 variants usually uses level 3 BLAS routines for most of the computation.

## Level 2

The algorithm for level 2 variants usually uses the level 1 and level 2 BLAS routines.

## Level 0

The algorithm for level 0 variants does not use any other routines. It is usually a collection of for loops and conditional statements that solve the problem. It represents an elemental implementation of the algorithm. (pro-1) It only relies on the access `A(i,j)` and so the algorithm can be used for matrix type when the operator slice() is not defined. (pro-2) These algorithms are extremely lightweight (no function call) and can be more efficient for small problem sizes. (pro-3) These algorithms are easier to understand for compilers and so compilers (e.g. polyhedral compilers) have an easier time finding tilings, loop fusion, loop rearrangement, etc. (con-1) most of the NaN propagation, protection against overflow, etc. is often ripped out, (con-2) these algorithms do not use Level 3 BLAS and so for large problem sizes, they are likely to perform poorly.