A workspace is a column-major matrix of bytes. As such, it has the following attributes:
- Sizes `size_t m, n`, which represent "n pieces of a contiguous memory of size m bytes".
- Leading dimension `size_t ldim` in bytes.
- Pointer to a position in memory `byte* ptr` (`byte` is an alias to `unsigned char`).

<!-- Therefore, we could have implemented the Workspace class as a subclass of `legacyMatrix` with data type `byte`. We chose not to do so, to make the two classes independent of one another. -->

This design was meant to cover all possibilities of workspaces in LAPACK. In fact,
1. It allows for the use of both contiguous and non-contiguous arrays as workspace. Non-contiguous arrays are useful for some routines since they may use part of their matrices and vectors as workspace.
2. It covers row-major and column-major matrices, and vectors with various increments. This is because all those array types can be mapped to a column-major matrix. A vector with N double precision numbers with increment inc, for instance, can be mapped to a workspace with sizes `m = sizeof(double); n = N; ldim = inc*sizeof(double)`.
3. It abstracts the multiple workspace arrays existent in some LAPACK routines by using a single workspace with information in bytes. It is the responsibility of each routine to give shape to its workspace.

# Design choices

1. The objects of this class always maintain one of the states:
   a. `(n > 1) && (m > 0)`.
   b. `((n <= 1) || (m == 0)) && (ldim == m)`.
This is mainly to ease the check for a contiguous workspace. Observe that we do not assume that `ldim > 0` when m is 0.

2. The function `Workspace Workspace::extract( size_t m, size_t n )` returns a workspace that is obtained by removing `m*n` bytes from the current one. If the starting workspace is not contiguous, then we require that one of the following is true:
     
        this->m == m * n && this->n >= 1
        this->m == m     && this->n >= n
        this->n == n     && this->m >= m
        this->n == m * n && this->m >= 1
        
    This requirement prevents bad partitioning by the algorithms using this functionality. 

# Creating matrices and vectors from workspaces

Since the workspace is a very simple structure, we need some strategy to give them the shape of a specific matrix or vector type. Suppose we want to use the allocated workspace `work` as a m-by-n `Eigen::MatrixXd`. In this case, we want to call a routine `tlapack::Create< Eigen::MatrixXd >( work, m, n )` that will return the formatted object relative to the given type. `tlapack::Create` is a special kind of structure called functor (not function!). See, e.g., [www.geeksforgeeks.org/functors-in-cpp](https://www.geeksforgeeks.org/functors-in-cpp/). In general, if the functor is used multiple times, it is more efficient to create it once and then call it multiple times. To do so, you can create an alias for the functor, e.g., `using new_matrix = tlapack::Create< Eigen::MatrixXd >;`. Then, you can call `new_matrix( work, m, n )` multiple times.

Every new data class `matrix_t` that will be used with \<T\>LAPACK may be created from workspaces as described above. To do so, `matrix_t` needs to implement a `tlapack::internal::CreateImpl<matrix_t,int>`. Notice that `tlapack::Create<matrix_t>` is an alias to `tlapack::internal::CreateImpl<matrix_t,int>`. The functor should provide the functionalities:
1. `std::vector<T> w; Create<matrix_t>( w, m, n );` to create new objects without preallocated memory, where `T` is the type of the entries in `matrix_t`.
2. `Workspace w; Create<matrix_t>( w, m, n );` to create new objects from preallocated memory.
3. `Workspace wIn; Workspace wOut; Create<matrix_t>( wIn, m, n, wOut );` to create new objects from preallocated memory, and obtain the remaining workspace.

Analogously, the interface of the functor should provide `Create<matrix_t>( (std::vector<T> &) w, n )`, `Create<matrix_t>( (const Workspace &) w, n )`, `Create<matrix_t>( (const Workspace &) wIn, n, (Workspace &) wOut )` if `matrix_t` is a vector type.

# Workspace queries and workspace allocation

Since workspace is optional in \<T\>LAPACK, we provide queries for obtaining the workspace sizes for external allocation. We expect users query before allocating the workspace outside \<T\>LAPACK, as opposed to assuming the workspace size. Otherwise, let \<T\>LAPACK allocate the workspace for you. This helps user code to be always up-to-date with \<T\>LAPACK implementations. The common way to pass pre-allocated workspace to routines in \<T\>LAPACK is to use `workspace_opts_t<>` as we show below.

## Workspace queries

Let us look at an example

```c++
template <class matrix_t, class vector_t>
inline constexpr workinfo_t geqr2_worksize(const matrix_t& A,
                                           const vector_t& tau,
                                           const workspace_opts_t<>& opts = {})
{
    using idx_t = size_type<matrix_t>;

    // constants
    const idx_t n = ncols(A);
    const idx_t n = ncols(A);

    if (n > 1 && m > 1) {
        auto C = cols(A, range<idx_t>{1, n});
        return larf_worksize(left_side, forward, columnwise_storage, col(A, 0),
                             tau[0], C, opts);
    }

    return workinfo_t{};
}

template <class matrix_t, class vector_t>
int geqr2(matrix_t& A, vector_t& tau, const workspace_opts_t<>& opts = {})
{ ... }
```

- The interface of the query mimics the interface of the original function. The difference is that the query returns a `workinfo_t` that holds the required workspace number of rows and columns. It also dictates the rule to compare two workspace sizes and find the minimal workspace configuration that contains both. Look at the documentation of `workinfo_t` for more details.

- Simple queries should be `inline constexpr` to allow for better optimization by the compiler. This could be especially useful for recursive routines, where there will be multiple calls for those routines.

- We should never annotate the result of a workspace query in the documentation. This is to force the users to use the query if allocation will be treated outside the routine. If a routine changes its implementation, the workspace may change, and then users' codes do not need to be changed.

- Workspace queries should call other workspace queries depending on the internal calls of each algorithm. In the example above, the workspace query for `geqr2` calls the workspace query for `larf`. This is to avoid repetition of logic.

- A workspace query should use constant references instead of non-const references in the interface. In the example above, `matrix_t& A` was transformed into `const matrix_t& A`. The objective is to prohibit the query to modify inputs by mistake.

- The workspace sizes may depend on the size of arrays, and/or other sizes passed as optional arguments. If a given vector inside a routine does not depend on the sizes of the inputs, one should consider using static memory allocation in such a routine. For example, some auxiliary routines for eigenvalue solvers use vectors of size `3`. Those shouldn't be taken from a workspace, but instead should be allocated statically inside such routines. See `tlapack::move_bulge` for an example.

## Assumptions on workspace queries

1. Given a routine that requires workspace. If we increase the size of one of the inputs of a routine, the workspace needed for the new call is either the same or larger than the one we had at the beginning.

2. The workspace sizes do not depend on the values of entries of matrices and vectors on input.

3. Every routine `foo` that allocates workspace should call `foo_worksize` internally. This helps to test the workspace allocation and avoids repetition of logic.

## `workspace_opts_t`

```c++
/**
 * @brief Options structure with a Workspace attribute
 *
 * @tparam work_t Give specialized data type to the workspaces.
 *      Behavior defined by each implementation using this option.
 */
template <class... work_t>
struct workspace_opts_t {
    Workspace work;  ///< Workspace object

    // Constructors:

    inline constexpr workspace_opts_t(Workspace&& w = {}) : work(w) {}

    inline constexpr workspace_opts_t(const Workspace& w) : work(w) {}

    template <class matrix_t>
    inline constexpr workspace_opts_t(const matrix_t& A)
        : work(legacy_matrix(A))
    {}
};
```

`workspace_opts_t` is used in routines that needs workspace to execute. This is a variadic template class, and each routine may use a different set of template parameters. Those types are used to inform specific data formats for which the workspace should be mapped to. The functionality we have in mind is:
1. `workspace_opts_t<>` is used whenever the types of the objects created from a workspace should be deduced by the types of the arguments of the routine.
2. `workspace_opts_t< work_t >` is used whenever the object created from a workspace should have type `work_t`. The type is still deduced by the types of the arguments of the routine if `work_t = void`.
3. `workspace_opts_t< work_t... >` is used whenever a routine needs to create multiple objects for a single given Workspace, and those objects have classes provided by the user.

# Workspace allocation inside \<T\>LAPACK routines

Routines in \<T\>LAPACK should allocate space all at once, instead of letting multiple internal calls do that. Let us look at an example:

```c++
template <class matrix_t, class vector_t>
int geqr2(matrix_t& A, vector_t& tau, const workspace_opts_t<>& opts = {})
{
    // [...]

    // Allocates workspace
    vectorOfBytes localworkdata;
    Workspace work = [&]() {
        workinfo_t workinfo = geqr2_worksize(A, tau, opts);
        return alloc_workspace(localworkdata, workinfo, opts.work);
    }();

    // Options to forward
    auto&& larfOpts = workspace_opts_t<>{work};

    for (idx_t i = 0; i < k; ++i) {

        // [...]

        larf(left_side, forward, columnwise_storage, v, conj(tau[i]), C,
             larfOpts);
    }

    // [...]
}
```

In the QR factorization using elementary Householder reflectors, the level-2 routine (`geqr2`) needs extra space to apply the Householder reflectors, on every loop iteration, using `larf`. The allocation is done at `geqr2` for the larger space needed for the `larf` calls.

- `vectorOfBytes = std::vector<byte,byteAlloc>` is the type \<T\>LAPACK uses to store dynamically allocated memory inside each routine. `byteAlloc` is a specific kind of allocator that, if needed, can be modified to attend requisites of certain systems.

- `alloc_workspace` is a utility function to help workspace allocation inside and outside \<T\>LAPACK routines. `alloc_workspace( vectorOfBytes& v, std::size_t lwork )` is used whenever the dynamic memory should be allocated. `alloc_workspace( vectorOfBytes& v, const workinfo_t& workinfo, const Workspace& opts_w )` allocates memory if `workinfo` is empty and, if not, tries to use `opts_w` as workspace.

The lambda function we see inside `geqr2` is actually repeated throughout the whole library for every function `foo` with arguments `foo_args` that allocates workspace. The lambda function is:

```c++
    // Allocates workspace
    vectorOfBytes localworkdata;
    Workspace work = [&]() {
        workinfo_t workinfo = foo_worksize(foo_args, opts);
        return alloc_workspace(localworkdata, workinfo, opts.work);
    }();
```