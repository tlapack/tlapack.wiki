__OBS: Under construction__

In terms of macros:

   - `tlapack_check_false`: replaces `tblas_error_if` and `lapack_error_if`. Used to check parameters.
   - `tlapack_check` checks with the true condition. Opposite of `tlapack_check_false`. Used to check parameters.
   - `tlapack_error`: Calls the main error handler.
   - `tlapack_warning`: Calls the main warning handler.
   - `tlapack_error_internal`: Calls `tlapack_error` if the internal error checker (`ErrorCheck::internal`) is enabled. Condition can be resolved at runtime.
   - `tlapack_warn_infs_in_matrix`: Calls `tlapack_warning` if the Inf error checker (`ErrorCheck::inf`) is enabled and if the referred matrix has infs. Condition can be resolved at runtime.
   - `tlapack_warn_infs_in_vector`: Calls `tlapack_warning` if the Inf error checker (`ErrorCheck::inf`) is enabled and if the referred vector has infs. Condition can be resolved at runtime.
   - `tlapack_warn_nans_in_matrix`: Calls `tlapack_warning` if the Inf error checker (`ErrorCheck::nan`) is enabled and if the referred matrix has nans. Condition can be resolved at runtime.
   - `tlapack_warn_nans_in_vector`: Calls `tlapack_warning` if the Inf error checker (`ErrorCheck::nan`) is enabled and if the referred vector has nans. Condition can be resolved at runtime.