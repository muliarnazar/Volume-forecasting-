make_day_matrix <- function(df) {
  df <- df |>
    dplyr::rename(datetime = 1, volume = 2) |>
    dplyr::mutate(
      datetime = lubridate::ymd_hms(datetime),  
      volume = as.numeric(volume),
      day = substr(as.character(datetime), 1, 10),  
      bin_label = format(datetime, "%H:%M")      
    ) |>
    dplyr::select(day, bin_label, volume)
  
  df_wide <- df |>
    tidyr::pivot_wider(
      names_from = bin_label,
      values_from = volume
    ) |>
    dplyr::arrange(day)
  
  mat <- as.matrix(dplyr::select(df_wide, -day))
  mat[mat == 0 & !is.na(mat)] <- 1e-20
  return(mat)
}