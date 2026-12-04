build_gam_formula <- function(data) {
  
  terms <- c(
    "s(CMD.adj, k = 8)",
    "s(DD5_an, k = 8)",
    "s(VPD_sm, k = 8)",
    #"s(PAS_an, k = 8)",
    #"s(solar, k = 8)",
    #"s(DD18_an, k = 8)",
    #"s(TD, k = 8)",
    #"ti(TD, DD5_an, k = c(5, 5))",
    "ti(CMD.adj, DD5_an, k = c(5, 5))"
  )
  n_rSMR <- dplyr::n_distinct(
    data$rSMR,
    na.rm = TRUE
  )
  
  n_SNR <- dplyr::n_distinct(
    data$SNR,
    na.rm = TRUE
  )
  
  if (n_rSMR > 1) {
    terms <- c(
      terms,
      "rSMR",
      "rSMR:DD5_an"
    )
  }
  
  if (n_SNR > 1) {
    terms <- c(
      terms,
      "SNR"
    )
  }
  
  if (n_rSMR > 1 && n_SNR > 1) {
    
    n_combinations <- data |>
      dplyr::distinct(rSMR, SNR) |>
      nrow()
    
    if (n_combinations >= 3) {
      terms <- c(
        terms,
        "rSMR:SNR"
      )
    }
  }
  
  stats::as.formula(
    paste(
      "SI50 ~",
      paste(terms, collapse = " + ")
    )
  )
}