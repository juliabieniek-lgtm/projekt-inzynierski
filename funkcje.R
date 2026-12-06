source("metody/ui.R")
source("metody/gz.R")
source("metody/jeub.R")


#gz w dwoch wersjach, domylnej i z progami 95 ppv i 98 npv
metody_dostepne <- function() {
  list(
    UI_normal = function(z, d) ui_fit(z, d, model = "normal"),
    UI_kernel = function(z, d) ui_fit(z, d, model = "kernel"),
    GZ = function(z, d) gz_fit(z, d),
    GZ_95_98 = function(z, d) gz_fit(z, d, ppv_target = 0.95, npv_target = 0.98),
    JEUB_KB = function(z, d) jeub_fit(z, d, variant = "KB"),
    JEUB_ED = function(z, d) jeub_fit(z, d, variant = "ED")
  )
}

auc <- function(z, d) {
  #jak w probce są sami zdrowi albo sami chorzy, to auc nie ma sensu
  if (!any(d == 0) || !any(d == 1)) return(NA_real_)
  r <- rank(z, ties.method = "average")
  n0 <- sum(d == 0)
  n1 <- sum(d == 1)
  (sum(r[d == 1]) - n1 * (n1 + 1) / 2) / (n0 * n1)
}

ocena_przedzialu <- function(z, d, fit) {
  L <- fit$c_L
  U <- fit$c_U
  if (!is.finite(L) || !is.finite(U) || L >= U)
    stop("Nieprawidlowe granice")
  poza <- z < L | z > U
  pred <- ifelse(z > U, 1, 0) #powyzej U uznajemy za chorych (1), ponizej L za zdrowych (0)
  chorzy <- poza & d == 1
  zdrowi <- poza & d == 0
  
  
  #coverage - odsetek niepewnych, reszta metryk tylko dla rozstrzygniętych
  list(width = U - L,
       coverage = mean(!poza),
       accuracy_outside = if (any(poza)) mean(pred[poza] == d[poza]) else NA_real_,
       sensitivity_outside = if (any(chorzy)) mean(pred[chorzy] == 1) else NA_real_,
       specificity_outside = if (any(zdrowi)) mean(pred[zdrowi] == 0) else NA_real_,
       auc_outside = auc(z[poza], d[poza]))
}


#dopsowujemy metode na zbiorze walidacyjnym i oceniamy na testowym
ocena_metody <- function(nazwa, fun, z_valid, d_valid, z_test, d_test) {
  w <- data.frame(metoda = nazwa, success = FALSE, blad = NA_character_,
                  c_L = NA_real_, c_U = NA_real_, C = NA_real_, n_przeciec = NA_integer_,
                  target = NA_real_, ui_se_target = NA_real_, ui_sp_target = NA_real_,
                  ui_se_pakiet = NA_real_, ui_sp_pakiet = NA_real_,
                  status_ui = NA_integer_,
                  width = NA_real_, coverage = NA_real_, coverage_D0 = NA_real_,
                  coverage_D1 = NA_real_, auc_before = auc(z_test, d_test),
                  auc_outside = NA_real_, accuracy_outside = NA_real_,
                  sensitivity_outside = NA_real_, specificity_outside = NA_real_,
                  TN = NA_integer_, FP = NA_integer_, FN = NA_integer_, TP = NA_integer_,
                  niepewne_D0 = NA_integer_, niepewne_D1 = NA_integer_)
  tryCatch({
    fit <- fun(z_valid, d_valid)
    if (!is.null(fit$C)) w$C <- fit$C
    if (!is.null(fit$n_przeciec)) w$n_przeciec <- fit$n_przeciec
    if (!is.null(fit$target)) w$target <- fit$target
    if (!is.null(fit$ui_se_target)) w$ui_se_target <- fit$ui_se_target
    if (!is.null(fit$ui_sp_target)) w$ui_sp_target <- fit$ui_sp_target
    if (!is.null(fit$ui_se_pakiet)) w$ui_se_pakiet <- fit$ui_se_pakiet
    if (!is.null(fit$ui_sp_pakiet)) w$ui_sp_pakiet <- fit$ui_sp_pakiet
    if (!is.null(fit$status_ui)) w$status_ui <- fit$status_ui
    if (!isTRUE(fit$success)) {
      w$blad <- if (!is.null(fit$blad)) fit$blad else "Brak poprawnego przedzialu"
      return(w)
    }
    oc <- ocena_przedzialu(z_test, d_test, fit) #progi na zbiorze testowym
    w$c_L <- fit$c_L
    w$c_U <- fit$c_U
    w$width <- oc$width
    w$coverage <- oc$coverage
    w$auc_outside <- oc$auc_outside
    w$accuracy_outside <- oc$accuracy_outside
    w$sensitivity_outside <- oc$sensitivity_outside
    w$specificity_outside <- oc$specificity_outside
    lewo <- z_test < fit$c_L
    prawo <- z_test > fit$c_U
    strefa <- !(lewo | prawo)
    w$TN <- sum(lewo & d_test == 0)
    w$FP <- sum(prawo & d_test == 0)
    w$FN <- sum(lewo & d_test == 1)
    w$TP <- sum(prawo & d_test == 1)
    w$niepewne_D0 <- sum(strefa & d_test == 0)
    w$niepewne_D1 <- sum(strefa & d_test == 1)
    w$coverage_D0 <- mean(strefa[d_test == 0])
    w$coverage_D1 <- mean(strefa[d_test == 1])
    w$success <- TRUE
    w
  }, error = function(e) {
    w$blad <- conditionMessage(e)
    w
  })
}

#funkcja pomocnicza tylko pod metodę UI, sprawdzamy co by bylo gdyby ludzi ze srodka 
#strefy podzielic punktem odcięcia
ui_empiryczne <- function(z, d, L, U, C) {
  w <- z >= L & z <= U
  n0 <- sum(w & d == 0)
  n1 <- sum(w & d == 1)
  c(n_D0 = n0, n_D1 = n1,
    Se = if (n1 > 0) sum(w & d == 1 & z >= C) / n1 else NA_real_,
    Sp = if (n0 > 0) sum(w & d == 0 & z < C) / n0 else NA_real_)
}

#jak wyzej tylko z rozkładów normalnych zamiast z empirycznych zliczeń 
ui_normalne <- function(z, d, L, U, C) {
  F0 <- function(x) pnorm(x, mean(z[d == 0]), sd(z[d == 0]))
  F1 <- function(x) pnorm(x, mean(z[d == 1]), sd(z[d == 1]))
  p0 <- F0(U) - F0(L)
  p1 <- F1(U) - F1(L)
  c(Se = if (p1 > 0) (F1(U) - F1(C)) / p1 else NA_real_,
    Sp = if (p0 > 0) (F0(C) - F0(L)) / p0 else NA_real_)
}


diagnostyka_ui <- function(w, z_valid, d_valid, z_test, d_test) {
  L <- w$c_L
  U <- w$c_U
  C <- w$C
  a <- ui_empiryczne(z_valid, d_valid, L, U, C)
  b <- ui_empiryczne(z_test, d_test, L, U, C)
  f <- ui_normalne(z_valid, d_valid, L, U, C)
  data.frame(model = w$model, metoda = w$metoda, Se_cel = w$ui_se_target, Sp_cel = w$ui_sp_target,
             Se_pakiet = w$ui_se_pakiet, Sp_pakiet = w$ui_sp_pakiet,
             status_ui = w$status_ui,
             Se_normal = f["Se"], Sp_normal = f["Sp"],
             n_D0_valid = a["n_D0"], n_D1_valid = a["n_D1"],
             Se_valid = a["Se"], Sp_valid = a["Sp"],
             n_D0_test = b["n_D0"], n_D1_test = b["n_D1"],
             Se_test = b["Se"], Sp_test = b["Sp"],
             row.names = NULL)
}