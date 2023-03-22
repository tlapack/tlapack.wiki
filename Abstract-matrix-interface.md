__OBS: Under construction__

1. `transpose_type< matrix_t >` is used to get the transposed type corresponding to `matrix_t`. This is useful for creating matrices of size m-by-n from a workspace of size n-by-m. See the example in `gehrd`.

2. `CreateImpl< matrix_t, int >` is the functor used by `Create< matrix_t >`. It must implement different operators `operator()` as described in the section [Matrix and vector creation](#matrix-and-vector-creation).

3. `matrix_type< array_t... >` is the matrix type that better matches the list of types `array_t...`. `vector_type< array_t... >` is the vector type that better matches the list of types `array_t...`. Notice that is possible to use matrix types in the list for `vector_type`, as well as vector types in the list for `matrix_type`. Those structures are the key to the automatic deduction of the type of workspaces. The `TLAPACK_PREFERRED_MATRIX` macro is used to define the default matrix and vector types in \<T\>LAPACK.

   ```C++
   template< typename matrixA_t, typename matrixB_t >
   struct matrix_type_traits< matrixA_t, matrixB_t >

   template< typename vecA_t, typename vecB_t >
   struct vector_type_traits< vecA_t, vecB_t >
   ```