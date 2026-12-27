describe_lfq <- function(lfq) {
  cfg <- lfq$get_config()
  steps <- settings(lfq)
  args <- steps$args[[2]]
  args$path <- basename(args$path)
  for (key in c("hierarchy", "factors", "columns")) {
    args[[key]] <- as.list(args[[key]])
  }
  list(
    args = args, calls = steps$call,
    config = list(
      file_name = cfg$file_name, sample_name = cfg$sample_name, hierarchy = I(lfq$hierarchy_keys()),
      hierarchy_depth = cfg$hierarchy_depth, factors = I(as.character(lfq$factor_keys())),
      factor_depth = cfg$factor_depth,
      response = lfq$response(), ident_q_value = cfg$ident_q_value, nr_children = cfg$nr_children,
      is_transformed = cfg$is_response_transformed
    )
  )
}
