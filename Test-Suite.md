\<T\>LAPACK uses a couple of different test suites for unit tests. The test suites are:

1. Tests in [test/blaspp](test/blaspp) and [test/lapackpp](test/lapackpp) are based on the test suites from [BLAS++](https://bitbucket.org/icl/blaspp) and [LAPACK++](https://bitbucket.org/icl/lapackpp). Those tests are used to check the forward errors of the wrappers to optimized BLAS and LAPACK libraries. Those tests check the forward error in comparison with the routines in LAPACKE. Please refer to the documentation of those libraries for more details.

2. [testBLAS](https://github/tlapack/testBLAS) is a test suite for BLAS routines. This is a (git) submodule of \<T\>LAPACK which is installed at [test/testBLAS](test/testBLAS). Tests in testBLAS are used to check that the legacy interface of the BLAS routines conform with the standard. Moreover, those checks verify that Infs and NaNs are properly handled. Please refer to the documentation of that library for more details.

3. Test routines in [test/src](test/src) are used to check various aspects of the \<T\>LAPACK library. The test definitions are in [test/include/testdefinitions.hpp](test/include/testdefinitions.hpp). The types tested comprise:
  
    1. various precision types: `float`, `double`, `std::complex<float>`, `std::complex<double>`, `Eigen::half`.
  
    2. various matrix and vector data structures: `tlapack::legacyMatrix`, `Eigen::Matrix` and `std::experimental::mdspan` (the latter from `https://github.com/kokkos/mdspan`). The type `std::vector` is also used in some test.

Check the [contributing guidelines](https://github.com/tlapack/tlapack/tree/master/CONTRIBUTING.md) for instructions on how to add new tests.