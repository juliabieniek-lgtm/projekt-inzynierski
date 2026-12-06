#metoda Grey Zone - szukamy progow L i U z docelowych PPV i NPV
gz_fit <- function(z, d, ppv_target = 0.70, npv_target = 0.90) {
  
  #PPV i NPV przeliczamy na LR
  p <- mean(d == 1)
  lr_plus_cel <- ppv_target / (1 - ppv_target) * (1 - p) / p
  lr_minus_cel <- (1 - npv_target) / npv_target * (1 - p) / p
  
  #kandydaci na progi - miedzy kolejnymi wynikami z
  wartosci <- sort(unique(z))
  progi <- (head(wartosci, -1) + tail(wartosci, -1)) / 2
  lr_plus <- rep(NA_real_, length(progi))
  lr_minus <- rep(NA_real_, length(progi))
  
  for (i in seq_along(progi)) {
    prog <- progi[i]
    se <- mean(z[d == 1] > prog)
    sp <- mean(z[d == 0] < prog)
    
    if (sp < 1) lr_plus[i] <- se / (1 - sp)
    else if (se > 0) lr_plus[i] <- Inf
    
    if (sp > 0) lr_minus[i] <- (1 - se) / sp
  }
  
  #wybieramy LR najblizsze docelowym
  dolne <- which(is.finite(lr_minus))
  gorne <- which(is.finite(lr_plus))
  
  i_L <- if (length(dolne) > 0)
    dolne[which.min(abs(lr_minus[dolne] - lr_minus_cel))] else NA_integer_
  i_U <- if (length(gorne) > 0)
    gorne[which.min(abs(lr_plus[gorne] - lr_plus_cel))] else NA_integer_
  
  L <- if (is.na(i_L)) NA_real_ else progi[i_L]
  U <- if (is.na(i_U)) NA_real_ else progi[i_U]
  sukces <- is.finite(L) && is.finite(U) && L < U
  
  ppv <- if (!is.na(i_U) && any(z > U)) mean(d[z > U] == 1) else NA_real_
  npv <- if (!is.na(i_L) && any(z < L)) mean(d[z < L] == 0) else NA_real_
  
  list(
    c_L = if (sukces) L else NA_real_,
    c_U = if (sukces) U else NA_real_,
    success = sukces,
    blad = if (sukces) NA_character_ else "Brak niepustej strefy dla docelowych LR",
    ppv_target = ppv_target,
    npv_target = npv_target,
    prevalence = p,
    lr_pos_target = lr_plus_cel,
    lr_neg_target = lr_minus_cel,
    lr_pos_emp = if (is.na(i_U)) NA_real_ else lr_plus[i_U],
    lr_neg_emp = if (is.na(i_L)) NA_real_ else lr_minus[i_L],
    ppv_emp = ppv,
    npv_emp = npv,
    c_L_kandydat = L,
    c_U_kandydat = U
  )
}
