Routines in \<T\>LAPACK are templated on the type of the input and output matrices and vectors. For example, the function `gemm` accepts a matrix `A` of type `matrixA_t`. Such design allows `gemm` to be used with different matrix and vector types. For C++20 and above, the library uses concepts to constrain the types that can be used with each routine. This also helps the compiler to provide better error messages when the user tries to use a type that does not satisfy the requirements of the routine.

In what follows, we describe briefly some of the concepts used in the library. For a more detailed description, see the [concepts documentation](https://tlapack.github.io/tlapack/group__concepts.html).

**Matrix:** A matrix is a two-dimensional array of elements that:

- can be queried about the number of rows and columns it has;
- allows for the access at given positions, i.e., `A(i,j)`;
- admits block operations, e.g., extracting a row or column of a matrix, or a submatrix.

**Vector:** A vector is a one-dimensional array of elements that:

- can be queried about the number of elements it has;
- allows for the access at given positions, i.e., `v[i]`;
- admits block operations, e.g., extracting a subvector.

**Real:** A real type is ordered and supports arithmetic operations. It must also support functions like `abs()`, `sqrt()` and `floor()`.

**Complex:** A complex type supports arithmetic operations and comparison operations, and some other operations like `abs()`, `sqrt()` and `conj()`.

**Scalar:** A scalar is a type that supports arithmetic and comparison operations, and some other operations like `abs()` and `sqrt()`.

**Workspace:** A workspace is any type that can be reshaped into a matrix or vector.

**Index:** An index is any integral type.

> [!NOTE]
> By default, the functions in \<T\>LAPACK assume that `+` and `*` are commutative, `0` is the additive identity, `1` is the multiplicative identity, `-x` is the additive inverse of `x`, and multiplication is distributive with respect to addition.

# Enumerations

There exists a concept for each of the main enumeration types in \<T\>LAPACK. They are: `Side`, `Direction`, `Op`, `Norm`, `Uplo`, `StoreV` and `Diag`. More information at [concepts documentation](https://tlapack.github.io/tlapack/group__concepts.html). The main reason to have those concepts is to allow the usage of compile-time flags. For example, the function `potrf2()` has the following interface:

```C++
template <TLAPACK_UPLO uplo_t, TLAPACK_SMATRIX matrix_t>
int potrf2(uplo_t uplo, matrix_t& A, const EcOpts& opts = {})
```

The name `TLAPACK_UPLO` is a concept of types that can be convert to the enumeration `Uplo` (`Upper` or `Lower`). \<T\>LAPACK provides classes `internal::UpperTriangle` and `internal::LowerTriangle` that satisfies the concept `TLAPACK_UPLO`, and constants `UPPER_TRIANGLE` and `LOWER_TRIANGLE` that are objects of those classes, respectively. Thus, one may call `potrf2()` routine in the following ways:

```C++
Uplo uplo = Uplo::Upper;
potrf2( uplo, A ); // Choice of the parameter value at runtime. potrf2 will check the parameter at runtime.

potrf2( Uplo::Upper, A ); // Choice of the parameter value at compile time. potrf2 will check the parameter at runtime.

potrf2( UPPER_TRIANGLE, A ); // Choice of the parameter value at compile time. potrf2 will check the parameter at compile time.
```

Those three calls would call instantiations of the same template. The first two call `potrf2<Uplo,...>` and the last one calls `potrf2<internal::UpperTriangle,...>`. The latter, would have the benefit of knowing the value of `uplo` at compile time. The two instantiations indeed induce different machine code, see the example using some Norm types at https://godbolt.org/z/3YM9z4356.

# Common type deductions

This section explains the rules for deducing the common type of a list of types using traits defined in the library.

## Scalar types

There are four kinds (or C++ concepts) for scalars in the library:

1. `TLAPACK_INDEX`. Any integral type, e.g., `int`, `long`, `std::size_t`, etc.
2. `TLAPACK_REAL`. Types that represent real numbers, e.g., `float`, `double`, `__float128`, `mpfr::mpreal`, etc.
3. `TLAPACK_COMPLEX`. Types that represent complex numbers, e.g., `std::complex<T>`, where `T` is a real type.
4. `TLAPACK_SCALAR`. Types that do not fall into the previous categories, e.g., or whose category may satisfy more than one of the previous categories.

The rules for deducing the common type of a list of scalars types are described at [scalar_type_traits.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/scalar_type_traits.hpp). The traits used for deducing the common type are:

1. `tlapack::real_type<Types...>`. Deduces the common real type of a list of types.
2. `tlapack::complex_type<Types...>`. Deduces the common complex type of a list of types.
3. `tlapack::scalar_type<Types...>`. Deduces the common scalar type of a list of types.

## Matrix and Vector types

Every matrix and vector type used with the library must satisfy the `TLAPACK_MATRIX` and `TLAPACK_VECTOR` concepts, respectively. This means the library can deduce the common type of a list of matrix and/or vector types using the traits `tlapack::matrix_type<Types...>` and `tlapack::vector_type<Types...>`. See [arrayTraits.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/arrayTraits.hpp). This file contains the rules for deducing a list of three or more types. The rules for deducing a list of two types should be implemented in the plugin for the matrix or vector type. See the plugins for `tlapack::LegacyMatrix` and `std::::vector` at [legacyArray.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/legacyArray.hpp) and [stdvector.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/stdvector.hpp), respectively.

### Deducing common type with multiple plugins

There are cases where it is useful to deduce a common type using a list of types associated with different plugins. For example, one may want to deduce the common matrix type between `tlapack::LegacyMatrix<float>` and `std::vector<double>`. In this case, one of the plugins must implement the traits

- `tlapack::traits::matrix_type_traits< tlapack::LegacyMatrix<float>, std::vector<double>, int >`, and/or
- `tlapack::traits::matrix_type_traits< std::vector<double>, tlapack::LegacyMatrix<float>, int >`.

In \<T\>LAPACK, the template type `std::vector` figures as a pivot. Every deduction using `std::vector` should be implemented in the plugin for the class interacting with std::vector. The deduction of the type `tlapack::traits::matrix_type_traits< std::vector<T>, std::vector<U>, int >` should also be implemented in the plugin for the class interacting with std::vector. This design allows the usage of `std::vector` with multiple plugins. The same applies to `tlapack::traits::vector_type_traits`.

The plugins [legacyArray.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/legacyArray.hpp), [eigen.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/eigen.hpp) and [mdspan.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/mdspan.hpp) are prepared to deduce the common type of a list of types that include `std::vector`. A list with a mixture of types defined on those plugins is also possible. See [example_interoperability.cpp](https://github.com/tlapack/tlapack/tree/master/examples/extreme_interoperability/example_interoperability.hpp) for an example. Mind that the result of the type deduction depends on the order one includes the headers. For instance, if one includes `tlapack/plugins/eigen.hpp` before `tlapack/plugins/legacyArray.hpp`,

- the common type of `tlapack::LegacyMatrix<float>` and `Eigen::MatrixXd` is `tlapack::LegacyMatrix<double>`,
- the common type of `Eigen::MatrixXd` and `std::vector<double>` is `Eigen::MatrixXd`,
- the common type of `std::vector<float>` and `std::vector<double>` is `Eigen::MatrixXd`, and
- the common type of `tlapack::LegacyMatrix<float>` and `std::vector<double>` is `tlapack::LegacyMatrix<double>`.

The rule is: the last plugin included is the one that deduces the common type.
