
jeub_entropia <- function(c_val, z, d) {
  n <- length(z)
  y <- as.integer(z >= c_val)
  p <- c(
    sum(d == 0 & y == 0) / n,
    sum(d == 0 & y == 1) / n,
    sum(d == 1 & y == 0) / n,
    sum(d == 1 & y == 1) / n
  )
  p <- p[p > 0]
  -sum(p * log2(p))
}

jeub_fit <- function(z, d, variant = "KB", C = NULL) {
  # Punkt C wyznaczamy osobno dla KB i ED.
  z0 <- z[d == 0]
  z1 <- z[d == 1]
  
  # Wstepny obszar nakladania sie rozkladow [c01, c02] (wzor 3.18)
  c01 <- max(min(z0), min(z1))
  c02 <- min(max(z0), max(z1))
  if (!is.finite(c01) || !is.finite(c02) || c01 >= c02)
    stop("Brak niepustego obszaru nakladania sie rozkladow")
  
  # Wyznaczenie punktu centralnego C wewnatrz [c01, c02]
  if (is.null(C)) {
    if (variant == "KB") {
      # Wariant JE-UB-KB: estymacja jadrowa (wzor 3.12) i maksimum indeksu Youdena (2.18).
      d0 <- density(z0, from = min(z), to = max(z), n = 2048)
      d1 <- density(z1, from = min(z), to = max(z), n = 2048)
      
      cdf0 <- cumsum(d0$y) * (d0$x[2] - d0$x[1])
      cdf0 <- cdf0 / max(cdf0)
      cdf1 <- cumsum(d1$y) * (d1$x[2] - d1$x[1])
      cdf1 <- cdf1 / max(cdf1)
      
      siatka <- seq(c01, c02, length.out = 1024)
      sp <- approx(d0$x, cdf0, xout = siatka, rule = 2)$y
      se <- 1 - approx(d1$x, cdf1, xout = siatka, rule = 2)$y
      J <- se + sp - 1
      C <- siatka[which.max(J)]
    } else {
      # Wariant JE-UB-ED: minimalizacja sumy odleglosci euklidesowych (wzory 3.19-3.20)
      z_obszar <- z[z >= c01 & z <= c02]
      kandydaci_C <- sort(unique(z[z > c01 & z < c02]))
      if (!length(kandydaci_C)) stop("Brak kandydatow na punkt C wewnatrz (c01, c02)")
      sumy_odl <- sapply(kandydaci_C, function(punkt) sum(abs(punkt - z_obszar)))
      najlepsze <- kandydaci_C[abs(sumy_odl - min(sumy_odl)) < 1e-12]
      C <- najlepsze[which.min(abs(najlepsze - (c01 + c02) / 2))]
    }
  }
  
  if (length(C) != 1 || !is.finite(C) || C <= c01 || C >= c02)
    stop("Punkt centralny C poza wnetrzem obszaru [c01, c02]")
  
  # Dolna granica c_L ze zbioru C_L = {z_i : c01 <= z_i <= C} (wzor 3.21)
  C_L <- sort(unique(z[z >= c01 & z <= C]))
  if (!length(C_L)) stop("Pusty zbior kandydatow C_L")
  H_L <- sapply(C_L, jeub_entropia, z = z, d = d)
  L <- min(C_L[abs(H_L - max(H_L)) < 1e-12])
  
  # Gorna granica c_U ze zbioru C_U = {z_i : C <= z_i <= c02} (wzor 3.22)
  C_U <- sort(unique(z[z >= C & z <= c02]))
  if (!length(C_U)) stop("Pusty zbior kandydatow C_U")
  H_U <- sapply(C_U, jeub_entropia, z = z, d = d)
  U <- max(C_U[abs(H_U - max(H_U)) < 1e-12])
  
  sukces <- length(L) == 1 && length(U) == 1 &&
    is.finite(L) && is.finite(U) && L < U
  
  list(c_L = if (sukces) L else NA_real_,
       c_U = if (sukces) U else NA_real_,
       C = C,
       success = sukces,
       blad = if (sukces) NA_character_ else "Nieprawidlowe granice JE-UB")
}