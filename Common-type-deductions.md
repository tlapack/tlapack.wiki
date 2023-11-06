This section explains the rules for deducing the common type of a list of types using traits defined in the library.

# Scalar types

There are four kinds (or C++ concepts) for scalars in the library:

1. `TLAPACK_INDEX`. Any integral type, e.g., `int`, `long`, `std::size_t`, etc.
2. `TLAPACK_REAL`. Types that represent real numbers, e.g., `float`, `double`, `__float128`, `mpfr::mpreal`, etc.
3. `TLAPACK_COMPLEX`. Types that represent complex numbers, e.g., `std::complex<T>`, where `T` is a real type.
4. `TLAPACK_SCALAR`. Types that do not fall into the previous categories, e.g., or whose category may satisfy more than one of the previous categories.

The rules for deducing the common type of a list of scalars types are described at [scalar_type_traits.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/scalar_type_traits.hpp). The traits used for deducing the common type are:

1. `tlapack::real_type<Types...>`. Deduces the common real type of a list of types.
2. `tlapack::complex_type<Types...>`. Deduces the common complex type of a list of types.
3. `tlapack::scalar_type<Types...>`. Deduces the common scalar type of a list of types.

# Matrix and Vector types

Every matrix and vector type used with the library must satisfy the `TLAPACK_MATRIX` and `TLAPACK_VECTOR` concepts, respectively. This means the library can deduce the common type of a list of matrix and/or vector types using the traits `tlapack::matrix_type<Types...>` and `tlapack::vector_type<Types...>`. See [arrayTraits.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/base/arrayTraits.hpp). This file contains the rules for deducing a list of three or more types. The rules for deducing a list of two types should be implemented in the plugin for the matrix or vector type. See the plugins for `tlapack::LegacyMatrix` and `std::::vector` at [legacyArray.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/legacyArray.hpp) and [stdvector.hpp](https://github.com/tlapack/tlapack/tree/master/include/tlapack/plugins/stdvector.hpp), respectively.

## Deducing common type with multiple plugins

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