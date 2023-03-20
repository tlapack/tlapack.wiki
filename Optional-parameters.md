

Optional parameters are the last entry of a routine in \<T\>LAPACK. An option is a single object passed by reference. The object belongs to a structure that can have a variety of attributes like: workspace, error handling configurations, block sizes, etc. Each routine in the library may have a different set of options.

Options can be derived from other options, which is the case of all options that have a workspace. This design avoids code repetition and eases the cast from one option to another in internal calls. For instance, `gehrd_opts_t` is a subclass of `workspace_opts_t<>`. This means that `gehrd_opts_t` has a workspace attribute and additional attributes specific of the routine `gehrd`.

As naming convention, as you may have noticed, the name of the option structure is the name of the routine followed by `_opts_t`. The structs `workspace_opts_t<...>` and `ec_opts_t` are the base classes for other options.

Two examples of default options are as below:

```c++
/**
 * @brief Options for error checking.
 * @ingroup exception
 */
struct ec_opts_t {
    ErrorCheck ec = {};

    inline constexpr ec_opts_t(const ErrorCheck& ec_ = {}) : ec(ec_) {}
};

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
        : work(legacy_matrix(A).in_bytes())
    {}
};
```