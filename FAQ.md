Some items in this FAQ may (and should) be moved to other sections of the documentation.

### 1. Why do \<T\>LAPACK make a distinction between matrices and vectors?

When an routine in \<T\>LAPACK receives a matrix `A`, the routine will:

- access the data through `A(i,j)`.
- have layout, write and read policies.
- implement block operations: `slice`, `rows`, `row`, `cols`, `col`, `diag`.
- implement functions: `nrows`, `ncols`.

When an routine in \<T\>LAPACK receives a vector `v`, the routine will:

- access the data through `v[i]`.
- implement the block operation: `slice`.
- implement the function: `size`.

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

There is currently a PR dedicated to improve how \<T\>LAPACK works with matrices and vectors: https://github.com/tlapack/tlapack/pull/32

### 2. Why do we use parenthesis for matrix access `A(i,j)` and brackets for vector access `v[i]` ?

The `operator[]` is the standard way to access one-dimensional arrays in C++. For instance, `std::vector`, `std::array` and `std::span` use it. Up to C++20, the `operator[]` only accepts a single integer and `A[i,j] = A[j]`. The latter is due to the operator comma `operator,`, which returns the second argument. This said, the only possible way to define matrix access using `operator[]` is to call it twice as in `A[i][j]`. This kind of access is undesired because there is no guarantee the data stored in A will be aligned in memory. Because of this difficulty of using `operator[]` for multidimensional arrays, packages like `kokkos::mdspan`, `Eigen` and SLATE define the access using the parenthesis operator, i.e., use `A(i,j)`. Starting on C++20, the `operator[]` will accept multi-indexes. Moreover, the standard committee decided for the adoption of `operator[]` for all data accesses on STD types.

The current design of \<T\>LAPACK targets C++14 as it is already adopted on many compilers (See: [https://en.cppreference.com/w/cpp/compiler_support](https://en.cppreference.com/w/cpp/compiler_support)). For this reason, we are not allowed to use `A[i,j]` for matrix access and opt, as many other packages, to use `A(i,j)`. Since we want to support STD one-dimensional arrays, \<T\>LAPACK uses `v[i]` for vector access. This kind of access is also adopted on `kokkos::mdspan`, `Eigen` and SLATE for one-dimensional arrays. This is the initial design, and can be modified in the future.

**How do we plan to support C++23 ?**

If your data structure is conformed with C++23 and uses `operator[]` for two-dimensional arrays, it is still possible to use \<T\>LAPACK. For instance, you could use the following trick:

```c++
#if __cplusplus > FLAG_CPP23
    // C++23 or higher

    // Define mdspan with operator() :
    template< class ET, class Exts, class LP, class AP >
    struct mdspan : public std::mdspan< ET, Exts, LP, AP > {
        inline constexpr
        reference
        operator()( size_t i, size_t j ) const noexcept {
            return this->operator[]( i, j );
        }
    };
#else
    // C++20 or lower
    using std::mdspan;
#endif

// Then your main code looks like:

auto v = mdspan< float, std::dextents<2> >( ... );

// and here you call <T>LAPACK seamlessly for any C++ version.
std::cout << asum( v ) << std::cout;
```

### 3. What is a data type in \<T\>LAPACK?

A data type `T` is any type or class that implements the mathematical operations `+, -, *, /, sqrt` and, for non-complex types, has an implementation of the `std::numeric_limits<T>`. All routines from \<T\>LAPACK work with floating-point types, and most of them also accept complex types with floating-point entries. Multiprecision types are also accepted in \<T\>LAPACK provided they implement `std::numeric_limits<T>`. The latter is used in the functions from https://github.com/tlapack/tlapack/blob/master/include/blas/constants.hpp, which appear in routines recurring to scaling. Some routines in \<T\>LAPACK work with integer types, especially the ones that only use `+, -, *`. The continuous testing framework guarantees the accuracy of \<T\>LAPACK routines for single and double floating-point types, complex types with single and double entries. The testing framework also verifies that the multiprecision type GNU MPFR works on \<T\>LAPACK.

### 4. Can I call `tlapack::scal( 2.0, tlapack::slice(v, pair(0,n)) )`?

No, because the second argument in `tlapack::scal` is a non-const reference (lvalue) and `tlapack::slice(v, pair(0,n))` returns a temporary object (rvalue). The compiler will give you an error like "cannot bind non-const lvalue reference of type X to an rvalue of type Y". The solution is to use

```c++
auto s = tlapack::slice(v, pair(0,n));
tlapack::scal( 2.0, s );
```

However, we can definitely call `tlapack::asum( tlapack::slice(v, pair(0,n)) )` since the second argument in `tlapack::asum` is a const reference which can be bound to a temporary object.

### 5. Why do we need to explicitly write `tlapack::swap` and `tlapack::abs`?

Short answer: `tlapack::swap` has the same interface as `std::swap`. This means that by using a implicit `swap` inside a `tlapack` namespace you are either calling `tlapack::swap` or provoke a compilation error (ADL error). This avoids unexpected behavior. The same applies to `tlapack::abs`.

It is worth mentioning that, although they have the same name, `std::swap` and `tlapack::swap` do different things.

- `std::swap` takes 2 objects of the same type T and swaps either (1) their values, if T is a basic type; or (2) all their attributes, if T is a class.

- `tlapack::swap` takes 2 vectors of types `vectorX_t` and `vectorY_t` and swaps their entries.

Use `tlapack::swap` whenever you want to swap the entries between two vectors.

Currently, `std::swap` is only used in \<T\>LAPACK to avoid a code like 
```c++
// Swaps a and b. Equivalent to std::swap(a,b)
T aux = a;
a = b;
b = aux;
```

### 6. Does `auto B = A;` lead to a deep copy of A in B?

It depends on the type of `A`. One should avoid this construct. Instead, use
1. `auto& B = A;` if `B` is a reference of `A`, or
2. `lacpy(dense,A,B)` if the matrix `B` has the same entries of `A`.

Matrix classes like `Eigen::Matrix` and `std::vector` own their data. Therefore, `auto B = A;` will lead to a deep copy of `A` in `B`. In contrast, `std::mdspan` and `tlapack::legacyMatrix` do not own their data, which means that `auto B = A;` leads to a shallow copy where the data pointers of `A` and `B` will point to the same position in memory.
