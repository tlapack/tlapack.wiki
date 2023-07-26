Workspaces are matrices with a specific purpose: to be used as temporary storage for intermediate results in algorithms. They are optional in \<T\>LAPACK, i.e., if you do not provide a workspace, the algorithm will allocate one for you. A single routine may need multiple workspaces with different entry types, and therefore different matrices should be used. Since this design differs considerably from the original one, we keep the old design description [here](old/Workspace_old.md).

# Top-level design

There are two kinds of interfaces for a given routine. The first one allocates workspaces and the second one receives workspaces as arguments. The former interface is called _alloc interface_ for the purposes of this section. The alloc interface of a routine should always be available since workspaces are optional. The latter is known as the _work interface_, similar to what is used in [LAPACKE](https://www.netlib.org/lapack/lapacke.html). The work interface have the same name as the alloc interface with the added suffix `_work`. The work interface must not use dynamic memory allocation. The alloc interface usually is just a wrapper to the work interface.

Let us look at the example of the routine `gehrd`. The alloc interface for `gehrd` is

```c++
template <TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
int gehrd(size_type<matrix_t> ilo,
          size_type<matrix_t> ihi,
          matrix_t& A,
          vector_t& tau,
          const GehrdOpts<size_type<matrix_t>>& opts = {});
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
               const GehrdOpts<size_type<matrix_t>>& opts = {});
```

The macros `TLAPACK_SMATRIX` and `TLAPACK_SVECTOR` are concepts for matrix and vector, respectively, and `TLAPACK_WORKSPACE` is a concept for workspace. A workspace is a matrix that can be transposed and reshaped. See [concepts.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/concepts.hpp) for more information. As one can see, the work interface is just the alloc interface with an additional argument `work_t& work`. The alloc interface is a wrapper to the work interface that allocates the workspace and calls the work interface. Here is how `gehrd()` looks like:

```c++
template <TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
int gehrd(size_type<matrix_t> ilo,
          size_type<matrix_t> ihi,
          matrix_t& A,
          vector_t& tau,
          const GehrdOpts<size_type<matrix_t>>& opts = {})
{
    /* Defines T and new_matrix() */

    // Allocates workspace
    WorkInfo workinfo = gehrd_worksize<T>(ilo, ihi, A, tau, opts);
    std::vector<T> work_;
    auto work = new_matrix(work_, workinfo.m, workinfo.n);

    return gehrd_work(ilo, ihi, A, tau, work, opts);
}
```

It should be clearly stated in the documentation of `gehrd()` and/or `gehrd_work()` the number and types of workspaces that `gehrd` needs. This is done so that users and other routines can query for the correct workspace sizes.

# Workspace queries

A workspace query is a function that returns information about the required workspaces a routine needs. The arguments of this function are the same arguments in the alloc interface. The query function is usually named `<routine>_worksize` and is defined in the same header as the routine. The query function is a template function that takes the type of the entries of the workspace as template arguments. For instance, the query function for `gehrd` is

```c++
template <class T, TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
WorkInfo gehrd_worksize(size_type<matrix_t> ilo,
                        size_type<matrix_t> ihi,
                        const matrix_t& A,
                        const vector_t& tau,
                        const GehrdOpts<size_type<matrix_t>>& opts = {});
```

For each entry type `T`, the `gehrd_worksize<T>()` returns the information for the needed workspace with entries of type `T`. `gehrd` only needs a single workspace of the same type of `A` and `tau`, so that the routine will always returns a zero-sized need for workspace of types different from the type of `A` and `tau`. The `WorkInfo` structure is defined in [workspace.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/workspace.hpp). It contains information such as the number of rows, number of columns, and the necessity of providing a contiguous workspace or not. Let us look at the complete example of `gehrd_worksize()`:

```c++
template <class T, TLAPACK_SMATRIX matrix_t, TLAPACK_SVECTOR vector_t>
WorkInfo gehrd_worksize(size_type<matrix_t> ilo,
                        size_type<matrix_t> ihi,
                        const matrix_t& A,
                        const vector_t& tau,
                        const GehrdOpts<size_type<matrix_t>>& opts = {})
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

- We should never annotate the result of a workspace query in the documentation. This is to force the users to use the query if allocation will be treated outside the routine. If a routine changes its implementation, the workspace may change, and then users' codes do not need to be changed. That is also another reason why the workspaces are always matrices and not matrices and vectors. It is reasonable to think that two variants of the same routine may need workspaces of size 2-by-n and 1-by-n, respectively.

- A workspace query should use constant references instead of non-const references in the interface. In the example above, matrix_t& A was transformed into const matrix_t& A. The objective is to prohibit the query to modify inputs by mistake. Moreover a const reference may be bound to a temporary object, which is not possible with non-const references.

- The workspace sizes may depend on the size of matrices and vectors, and/or other sizes passed as optional arguments. If a given vector inside a routine does not depend on the sizes of the inputs, one should consider using static memory allocation in such a routine. For example, some auxiliary routines for eigenvalue solvers use vectors of size `3`. Those shouldn't be taken from a workspace, but instead should be allocated statically inside such routines. See [move_bulge.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/lapack/move_bulge.hpp).

Assumptions on workspace queries:

1. Given a routine that requires workspace. If we increase the size of one of the inputs of a routine, the workspace needed for the new call is either the same or larger than the one we had at the beginning.

2. The workspace sizes do not depend on the values of entries of matrices and vectors on input.

3. Every routine `foo` that allocates workspace should call `foo_worksize` internally. This helps to test the workspace allocation and avoids repetition of logic.

# Workspace allocation

Matrices used as workspaces in the library must be _Constructable_, i.e., must satisfy the concept `ConstructableMatrix` (see [concepts.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/concepts.hpp)). Briefly, if `matrix_t` is a `ConstructableMatrix`, there should exists a class `Create<matrix_t>` which implements the construction operator: `operator()(std::vector<T>& v, size_t m, size_t n) const`. This operator takes a type `T` and two sizes `m` and `n`, and contructs a m-by-n matrix whose entries have type `T`. The vector `v` can be used to store data for the new matrix, which is helpful for non-owning matrix types. Creation of vectors is similar, see `traits::CreateFunctor` in [arrayTraits.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/arrayTraits.hpp).

We use the following pattern to create new workspaces inside a routine `foo()`:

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