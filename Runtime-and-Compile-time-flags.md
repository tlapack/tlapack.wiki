__OBS: Under construction__

One advantage of using template types (e.g., `uplo_t`) instead parameters (e.g., `Uplo`) on the interface is that one may call a routine (e.g., `potrf2( uplo_t uplo, matrix_t& A )`) in the following ways:

```C++
uplo = Uplo::Upper;
potrf2( uplo, A ); // Choice of the parameter value at runtime. potrf2 will check the parameter at runtime.

potrf2( Uplo::Lower, A ); // Choice of the parameter value at compile time. potrf2 will check the parameter at runtime.

constexpr upper_triangle_t upper_triangle = { };
potrf2( upper_triangle, A ); // Choice of the parameter value at compile time. potrf2 will check the parameter at compile time.
```

Those 3 calls would call instantiations of the same template. The first two call `potrf2<Uplo,...>` and the last one calls `potrf2<upper_triangle_t,...>`. Note that, to obtain the desired behavior we must define the cast operator inside `upper_triangle_t`:

```C++
struct upper_triangle_t {
    constexpr operator Uplo() const { return Uplo::Upper; }
};
```

Inside `potrf2`, we use:
```C++
if( uplo == Uplo::Upper ) { ... }
```

See also this example using some Norm types: https://godbolt.org/z/3YM9z4356.