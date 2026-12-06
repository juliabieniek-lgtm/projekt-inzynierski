ui_fit <- function(z, d, model = "normal", se_target = 0.55,
                   sp_target = 0.55, C = NULL) {
  # Punkt C wyznaczamy z przeciecia gestosci, potem liczymy granice UI.
  # Dane pochodza z przygotowanej wczesniej walidacji Wisconsin.
  liczba_przeciec <- NA_integer_
  if (is.null(C)) {
    przeciecia <- UncertainInterval::get.intersection(d, z, model = "kernel")
    przeciecia <- przeciecia[is.finite(przeciecia)]
    if (!length(przeciecia)) stop("Nie znaleziono przeciecia gestosci")
    liczba_przeciec <- length(przeciecia)
    # Przeciecia sa uporzadkowane wedlug gestosci: ostatnie ma najwyzsza.
    C <- unname(tail(przeciecia, 1))
  }

  ui_se <- NA_real_
  ui_sp <- NA_real_
  status <- NA_integer_
  if (model == "normal") {
    wynik <- UncertainInterval::ui.binormal(d, z, UI.Se = se_target,
                                           UI.Sp = sp_target, intersection = C)
    L <- unname(wynik$solution[1])
    U <- unname(wynik$solution[2])
    status <- wynik$status
    ui_se <- unname(wynik$results["exp.UI.Se"])
    ui_sp <- unname(wynik$results["exp.UI.Sp"])
  } else if (model == "kernel") {
    wynik <- UncertainInterval::ui.nonpar(d, z, UI.Se = se_target,
                                         UI.Sp = sp_target, intersection = C,
                                         select = "nearest", direction = "<")
    L <- unname(wynik[["cp.l"]])
    U <- unname(wynik[["cp.h"]])
    ui_se <- unname(wynik[["UI.Se"]])
    ui_sp <- unname(wynik[["UI.Sp"]])
  } else stop("model: normal lub kernel")

  sukces <- length(L) == 1 && length(U) == 1 &&
    is.finite(L) && is.finite(U) && L < C && C < U
  list(c_L = if (sukces) L else NA_real_,
       c_U = if (sukces) U else NA_real_,
       C = C, n_przeciec = liczba_przeciec, success = sukces,
       target = NA_real_, ui_se_target = se_target,
       ui_sp_target = sp_target, ui_se_pakiet = ui_se, ui_sp_pakiet = ui_sp,
       status_ui = status,
       blad = if (sukces) NA_character_ else "Nieprawidlowe granice UI")
}
