\<T\>LAPACK uses a couple of different test suites for unit tests. The test suites are:

1. Tests in [test/blaspp](test/blaspp) and [test/lapackpp](test/lapackpp) are based on the test suites from [BLAS++](https://bitbucket.org/icl/blaspp) and [LAPACK++](https://bitbucket.org/icl/lapackpp). Those tests are used to check the forward errors of the wrappers to optimized BLAS and LAPACK libraries. An example of forward error is to check ||Q-Q'|| in an algorithm for QR factorization. Forward errors depend on the condition number of the problem. Please refer to the documentation of those libraries for more details.

2. [testBLAS](https://github/tlapack/testBLAS) is a test suite for BLAS routines. This is a (git) submodule of \<T\>LAPACK which is installed at [test/testBLAS](test/testBLAS). Tests in testBLAS are used to check that the legacy interface of the BLAS routines conform with the standard. Moreover, those checks verify that Infs and NaNs are properly handled. Please refer to the documentation of that library for more details.

3. Test routines in [test/src](test/src) are used to check various aspects of the \<T\>LAPACK library.

Check the [contributing guidelines](https://github.com/tlapack/tlapack/tree/master/CONTRIBUTING.md) for instructions on how to add new tests.

# Tests in test/src

The main purpose of the tests in [test/src](test/src) is to check the correctness of the \<T\>LAPACK templates regardless if an optimized BLAS library is used or not. Correctness is checked by using backward error analysis, i.e., error = ||A - A' || / ||A||, where A' is the approximation of A computed by post-processing the output of the routine. Algorithms in \<T\>LAPACK are designed to be numerically backward stable.

## Types tested

The test definitions are in [test/include/testdefinitions.hpp](test/include/testdefinitions.hpp).

1. Scalar types tested:

   - `float`
   - `double`
   - `std::complex<float>`
   - `std::complex<double>`
   - `Eigen::half`, 16-bit float type at https://eigen.tuxfamily.org/dox-devel/Half_8h_source.html
   - `mpfr::mpreal`, wrapper for the GNU MPFR library at https://github.com/advanpix/mpreal

2. Matrix types tested:

   - `tlapack::legacyMatrix`, simple class to abstract column- and row-major matrices
   - `Eigen::Matrix`, matrix type from the Eigen library at http://eigen.tuxfamily.org
   - `std::experimental::mdspan`, matrix type from the Kokkos library at https://github.com/kokkos/mdspan (standardized in C++23)

3. Layouts tested:

   - Column-major layout with all matrix types
   - Row-major layout with all matrix types

4. Index types tested:

   - `size_t` (unsigned), default type in `tlapack::legacyMatrix` and `std::experimental::mdspan`
   - `long int` (signed), default type in `Eigen::Matrix`

## Ideas

1. Add tests for IEEE 754 quadruple-precision floating-point format. E.g., `__float128` in GCC.

2. Test larger matrices, e.g., 1000x1000. Separate tests for larger matrices from the default tests.

3. Create automated smart way to create matrices that stress the question "Is it possible for the recommended LAPACK drivers for matrix eigenvalues to fail?". Create trustful results using multiprecision data types, e.g. `mpfr::mpreal`.