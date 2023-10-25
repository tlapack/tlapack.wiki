Workspaces are objects with a specific purpose: to be used as temporary storage for intermediate results in algorithms. They are optional in \<T\>LAPACK, i.e., if you do not provide a workspace, the algorithm will allocate one for you. A single routine may need multiple workspaces with different entry types, and therefore different matrices should be used. Since this design differs considerably from the original one, we keep the old design description [here](old/Workspace_old.md).

# Top-level design

There are two kinds of interfaces for a given routine. The first one allocates workspaces and the second one receives workspaces as arguments. The first interface is called _alloc interface_ for the purposes of this section. The alloc interface of a routine should always be available since workspaces are optional. The second interface of a routine is known as the _work interface_, similar to what is used in [LAPACKE](https://www.netlib.org/lapack/lapacke.html). The work interface of a routine has the same name as the alloc interface with the added suffix `_work`. The work interface must not use dynamic memory allocation. The alloc interface usually is just a wrapper to the work interface.

Let us look at the example of the routine `gehrd`. The alloc interface for `gehrd` is

```c++
template <TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
int gehrd(size_type<matrix_t> ilo,
          size_type<matrix_t> ihi,
          matrix_t& A,
          vector_t& tau,
          const GehrdOpts& opts = {});
```

and its work interface is

```c++
template <TLAPACK_SMATRIX matrix_t,
          TLAPACK_SVECTOR vector_t,
          TLAPACK_WORKSPACE work_t>
int gehrd_work(size_type<matrix_t> ilo,
               size_type<matrix_t> ihi,
               matrix_t& A,
               vector_t& tau,
               work_t& work,
               const GehrdOpts& opts = {});
```

The macros `TLAPACK_SMATRIX` and `TLAPACK_SVECTOR` are concepts for matrix and vector, respectively, and `TLAPACK_WORKSPACE` is a concept for workspace.
A workspace is any object that can be reshaped. The reshape operation returns
a `std::pair` of two objects: a matrix (or vector) and an object that holds the remaining workspace. The type, layout and other properties of the returned matrix (or vector) are defined by the reshape operation and, therefore, each object type has should have its own implementation of that functionality. See [concepts.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/concepts.hpp) for detailed information. As one can see, the work interface is just the alloc interface with an additional argument `work_t& work`. The alloc interface is a wrapper to the work interface that allocates the workspace and calls the work interface. The work interface will reshape the input workspaces to matrices and vectors, and use any remaining workspace for internal calls.

Here is how `gehrd()` looks like:

```c++
template <TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
int gehrd(size_type<matrix_t> ilo,
          size_type<matrix_t> ihi,
          matrix_t& A,
          vector_t& tau,
          const GehrdOpts& opts = {})
{
    /* Defines T and new_matrix() */

    // Allocates workspace
    WorkInfo workinfo = gehrd_worksize<T>(ilo, ihi, A, tau, opts);
    std::vector<T> work_;
    auto work = new_matrix(work_, workinfo.m, workinfo.n);

    return gehrd_work(ilo, ihi, A, tau, work, opts);
}
```

Notice that:

- It should be clearly stated in the documentation of `gehrd()` and/or `gehrd_work()` the number and types of workspaces that `gehrd` needs. This is done so that users and other routines can query for the correct workspace sizes.

# The reshape operation

After a reshape, all the remaining workspace should be returned to the caller. This design may induce some limitations on what can and cannot be reshaped. For instance, suppose one wants to reshape a 3-by-4 matrix with leading dimension 5 into a 2-by-2 matrix. The remaining workspace is a set of 8 entries that have a layout different from the 3-by-4 matrix on input and from the 2-by-2 matrix on output. Therefore, depending on the matrix class, there may be no way to reshape the 3-by-4 non-contiguous matrix into a 2-by-2 matrix. That being said, we expect that the following behavior:

1. There should exist operations to reshape the same workspace object into matrices and into vectors.
2. The reshape operation should always be able to deal with contiguous data. If the size of the workspace is larger than or equal to the requested size, then the reshape operation should be able to exit successfully.
3. The reshape operation should raise exceptions whenever the requested reshaping is impossible. For instance, if the size of the new matrix or vector is larger than the size of the original workspace.

It is worth mentioning cases where we expect to have successful reshaping for non-contiguous matrices and vectors:

- Non-contiguous strided vectors of size `n` can be reshaped into a strided vector of size `k <= n`.
- Non-contiguous strided vectors of size `n` can be reshaped into either (1) a `1-by-k` column-major matrix, or (2) a `k-by-1` row-major matrix, if `k <= n`.
- Non-contiguous column- or row-major `m-by-n` matrices can be reshaped into a `m-by-k` or `k-by-n` matrix if `k <= n` or `k <= m`, respectively.
- Non-contiguous column- or row-major `m-by-n` matrices can be reshaped into a vector of size `k` if either `k == n` or `k == m`.

# Workspace queries

A workspace query is a function that returns information about the required workspaces a routine needs. The arguments of this function are the same arguments in the alloc interface. The query function is usually named `<routine>_worksize` and is defined in the same header as the routine. The query function is a template function that takes the type of the entries of the workspace as template arguments. For instance, the query function for `gehrd` is

```c++
template <class T, TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
WorkInfo gehrd_worksize(size_type<matrix_t> ilo,
                        size_type<matrix_t> ihi,
                        const matrix_t& A,
                        const vector_t& tau,
                        const GehrdOpts& opts = {});
```

For each entry type `T`, the `gehrd_worksize<T>()` returns the information for the needed workspace with entries of type `T`. `gehrd` only needs a single workspace of the same type of `A` and `tau`, so that the routine will always returns a zero-sized need for workspace of types different from the type of `A` and `tau`. The `WorkInfo` structure is defined in [workspace.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/workspace.hpp). It contains information such as the number of rows, number of columns, and the need of providing a contiguous workspace or not. Let us look at the complete example of `gehrd_worksize()`:

```c++
template <class T, TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
WorkInfo gehrd_worksize(size_type<matrix_t> ilo,
                        size_type<matrix_t> ihi,
                        const matrix_t& A,
                        const vector_t& tau,
                        const GehrdOpts& opts = {})
{
    using idx_t = size_type<matrix_t>;
    using work_t = matrix_type<matrix_t, vector_t>;
    using range = pair<idx_t, idx_t>;

    const idx_t n = ncols(A);
    const idx_t nb = (ilo < ihi) ? min(opts.nb, ihi - ilo - 1) : 0;
    const idx_t nx = max(nb, opts.nx_switch);

    WorkInfo workinfo;
    if constexpr (is_same_v<T, type_t<work_t>>) {
        if (n > 0) {
            if ((ilo < ihi) && (nx < ihi - ilo - 1)) {
                workinfo = WorkInfo(n + nb, nb);

                const auto V =
                    slice(A, range{ilo + 1, ihi}, range{ilo, ilo + nb});
                const auto T_s = slice(A, range{0, nb}, range{0, nb});
                const auto A5 =
                    slice(A, range{ilo + 1, ihi}, range{ilo + nb, n});

                workinfo.minMax(larfb_worksize<T>(LEFT_SIDE, CONJ_TRANS,
                                                  FORWARD, COLUMNWISE_STORAGE,
                                                  V, T_s, A5)
                                    .transpose());
            }
            workinfo.minMax(gehd2_worksize<T>(ilo, ihi, A, tau));
        }
    }

    return workinfo;
}
```

First, notice that the reference workspace type is the one that is common to the types of `A` and `tau`, i.e., `work_t = matrix_type<matrix_t, vector_t>`. Therefore, the boolean expression `is_same_v<T, type_t<work_t>>` will be true only if the query entry type `T` is equivalent to the needed entry type `type_t<work_t>`. For all other cases, the query returns an empty (zero-valued) need for a workspace. If the query entry type `T` is the one needed by `gehrd`, then the query function proceeds and computes the needed sizes. The sizes are computed by calling the query functions of the routines that `gehrd` calls. In this case, `gehrd` calls `gehd2` and `larfb`. Moreover, `gehrd` itself needs a workspace of size `(n + nb)`-by-`nb`. For more details on `WorkInfo` and its member functions, see [workspace.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/workspace.hpp).

Additional information about the workspace query functions:

- We should never annotate the result of a workspace query in the documentation. This is to force the users to use the query if allocation will be treated outside the routine. If a routine changes its implementation, the workspace may change, and then users' codes do not need to be changed.

- A workspace query should use constant references instead of non-const references in the interface. In the example above, `matrix_t& A` was transformed into `const matrix_t& A`. The objective is to prohibit the query to modify inputs by mistake. Moreover a const reference may be bound to a temporary object, which is not possible with non-const references.

- The workspace sizes may depend on the size of matrices and vectors, and/or other sizes passed as optional arguments. If a given vector inside a routine does not depend on the sizes of the inputs, one should consider using static memory allocation in such a routine. For example, some auxiliary routines for eigenvalue solvers use vectors of size `3`. Those shouldn't be taken from a workspace, but instead should be allocated statically inside such routines. See [move_bulge.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/lapack/move_bulge.hpp).

Assumptions on workspace queries:

1. Given a routine that requires workspace. If we increase the size of one of the inputs of a routine, the workspace needed for the new call is either the same or larger than the one we had at the beginning.

2. The workspace sizes do not depend on the values of entries of matrices and vectors on input.

3. Every routine `foo` that allocates workspace should call `foo_worksize` internally. This helps to test the workspace allocation and avoids repetition of logic.

# Workspace allocation

Objects used as workspaces in the library must satisfy the concept `Workspace` (see [concepts.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/concepts.hpp)). Briefly, if `work_t` is a `Workspace`, there should exist two reshape operations in the namespace `tlapack`, namely:

- `reshape(work_t&, size_t m, size_t n)`: returns a pair (m-by-n matrix , remaining workspace).
- `reshape(work_t&, size_t n)`: returns a pair (vector of length n , remaining workspace).

# The Create functor

As described above, the alloc interface of a routine should be able to allocate its own workspace. Matrix and vector types that can be created should satisfy the concept `ConstructableMatrix` and `ConstructableVector` respectively (see [concepts.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/concepts.hpp)). Basically, an implementation of the functor
`tlapack::traits::CreateFunctor` should be available for that type. This functor implements either `operator()(std::vector<T>& v, size_t m, size_t n)` or `operator()(std::vector<T>& v, size_t n)`. See `traits::CreateFunctor` in [arrayTraits.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/arrayTraits.hpp) for more details. We use the following pattern to create new workspaces inside a routine `foo()`:

```c++
auto work_t = ...
auto T = ...

// Functor
Create<work_t> new_matrix;

// Allocates workspace
WorkInfo workinfo = foo_worksize<T>(...);
std::vector<T> work_;
auto work = new_matrix(work_, workinfo.m, workinfo.n);
```

The ellipsis replace code that are different from routine to routine.
