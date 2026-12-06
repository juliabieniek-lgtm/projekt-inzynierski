#tworzymy foldery na wyniki, dane bedą 60/20/20.
katalog <- "wyniki"
zapis <- function(sciezka) file.path(katalog, sciezka)
dir.create(katalog, showWarnings = FALSE)
for (folder in c("tables", "figures", "latex"))
  dir.create(file.path(katalog, folder), showWarnings = FALSE)

#1. przygotowanie analizy i kolorow <3
source("funkcje.R")
source("modele.R")

kolory <- c(rozowy = "#EE3A8C", turkus = "#00CDCD",
            zielony = "#A2CD5A", fiolet = "#8968CD",
            pomaranczowy = "#FF8C00")
kolory_aic <- c(kolory["rozowy"], kolory["turkus"])
kolory_ridge <- c(kolory["fiolet"], kolory["zielony"])

kolory_metody <- function(metoda) {
  if (metoda %in% c("UI_normal", "UI_kernel"))
    return(c(kolory["rozowy"], kolory["turkus"]))
  if (metoda %in% c("GZ", "GZ_95_98"))
    return(c(kolory["fiolet"], kolory["zielony"]))
  if (metoda %in% c("JEUB_KB", "JEUB_ED"))
    return(c(kolory["pomaranczowy"], kolory["turkus"]))
  c(kolory["rozowy"], kolory["turkus"])
}


kolor_metody <- c(UI_normal = unname(kolory["rozowy"]),
                  UI_kernel = unname(kolory["turkus"]),
                  GZ = unname(kolory["fiolet"]),
                  GZ_95_98 = unname(kolory["fiolet"]),
                  JEUB_KB = unname(kolory["pomaranczowy"]),
                  JEUB_ED = unname(kolory["pomaranczowy"]))
for (pakiet in c("glmnet", "UncertainInterval")) {
  if (!requireNamespace(pakiet, quietly = TRUE))
    stop(paste("Zainstaluj pakiet", pakiet, "(README.md)"))
}

#2. wczytanie danych, B=0 to lagodny, M=1 to złośliwy
dane <- read.csv("data/breast_cancer_wisconsin.csv")
d <- as.integer(dane$diagnosis == "M")
cechy <- grep("_(mean|se|worst)$", names(dane), value = TRUE)
stopifnot(length(cechy) == 30)
dane_model <- data.frame(D = d, dane[cechy])

#3. podzial danych, 60-trening, 20-walidacja, 20-test
set.seed(2026)
indeksy <- list(train = integer(), valid = integer(), test = integer())
for (klasa in 0:1) {
  id <- sample(which(dane_model$D == klasa))
  m <- length(id)
  n_train <- floor(0.6 * m)
  n_valid <- floor(0.2 * m)
  indeksy$train <- c(indeksy$train, id[seq_len(n_train)])
  indeksy$valid <- c(indeksy$valid, id[n_train + seq_len(n_valid)])
  indeksy$test <- c(indeksy$test, id[(n_train + n_valid + 1):m])
}
train <- dane_model[indeksy$train, ]
valid <- dane_model[indeksy$valid, ]
test <- dane_model[indeksy$test, ]

podzial <- data.frame(
  id = dane$id[unlist(indeksy)],
  zbior = rep(names(indeksy), lengths(indeksy)),
  D = d[unlist(indeksy)]
)
write.csv(podzial, zapis("tables/wisconsin_podzial.csv"), row.names = FALSE)

#4. dopasowanie modeli skoringowych, aic i ridge tylko na zbiorze treningowym
aic <- fit_aic(train)
ridge <- fit_ridge(train)
cat("Lambda Ridge:", ridge$lambda.min, "\n")
cat("Lambda z domyslnej siatki:", ridge$lambda_poprzednia, "\n")
cat("Minimum na brzegu rozszerzonej siatki:", ridge$lambda_na_brzegu, "\n")

#obliczamy liniowe wyniki Z dla walidacji i testu, anie prawdopodbienstwa
wyniki_z <- list(
  AIC = list(
    valid = as.numeric(predict(aic$model, valid, type = "link")),
    test = as.numeric(predict(aic$model, test, type = "link"))
  ),
  Ridge = list(
    valid = score_ridge(ridge, valid),
    test = score_ridge(ridge, test)
  )
)
stopifnot(all(is.finite(unlist(wyniki_z))))

#5. zapisow wyników modeli
write.csv(data.frame(cecha = aic$wybrane),
          zapis("tables/wisconsin_wybrane_cechy.csv"), row.names = FALSE)

beta_aic <- coef(aic$model)
beta_ridge <- as.matrix(coef(ridge, s = "lambda.min"))

wspolczynniki <- rbind(
  data.frame(model = "AIC", cecha = names(beta_aic),
             wspolczynnik = unname(beta_aic)),
  data.frame(model = "Ridge", cecha = rownames(beta_ridge),
             wspolczynnik = as.numeric(beta_ridge))
)
write.csv(wspolczynniki, zapis("tables/wisconsin_wspolczynniki.csv"), row.names = FALSE)

modele <- data.frame(
  model = c("AIC", "Ridge"),
  liczba_cech = c(length(aic$wybrane), 30),
  AIC = c(AIC(aic$model), NA),
  lambda = c(NA, ridge$lambda.min),
  lambda_poprzednia = c(NA, ridge$lambda_poprzednia),
  lambda_na_brzegu = c(NA, ridge$lambda_na_brzegu),
  pominiete = c(aic$pominiete, NA),
  auc_test = sapply(wyniki_z, function(s) auc(s$test, test$D))
)
write.csv(modele, zapis("tables/wisconsin_modele.csv"), row.names = FALSE)

z_valid <- data.frame(
  id = dane$id[indeksy$valid], zbior = "valid", D = valid$D,
  Z_AIC = wyniki_z$AIC$valid, Z_Ridge = wyniki_z$Ridge$valid
)
z_test <- data.frame(
  id = dane$id[indeksy$test], zbior = "test", D = test$D,
  Z_AIC = wyniki_z$AIC$test, Z_Ridge = wyniki_z$Ridge$test
)
tabela_z <- rbind(z_valid, z_test)
write.csv(tabela_z, zapis("tables/wisconsin_wyniki_Z.csv"), row.names = FALSE)

#wyniki walidacji krzyżowej Ridge i wykres wyboru lambda
walidacja_ridge <- data.frame(
  lambda = ridge$lambda,
  dewiancja = ridge$cvm,
  SE = ridge$cvsd,
  wybrana = ridge$lambda == ridge$lambda.min
)
write.csv(walidacja_ridge, zapis("tables/ridge_walidacja_krzyzowa.csv"), row.names = FALSE)

pdf(zapis("figures/ridge_walidacja_krzyzowa.pdf"), width = 7, height = 5)
x_cv <- log(ridge$lambda)
plot(x_cv, ridge$cvm, pch = 19, col = kolory["rozowy"],
     ylim = range(ridge$cvm - ridge$cvsd, ridge$cvm + ridge$cvsd),
     xlab = "log(lambda)", ylab = "Dewiancja", main = "")
arrows(x_cv, ridge$cvm - ridge$cvsd,
       x_cv, ridge$cvm + ridge$cvsd, angle = 90, code = 3,
       length = 0.025, col = kolory["turkus"])
abline(v = log(ridge$lambda.min), col = kolory["rozowy"], lty = 2, lwd = 2)
dev.off()

#6. sprawdzenie normalnosci wynikow Z
#test Shapiro-wilka na walidacji, czy wyniki Z maja rozklad normalny
normalnosc <- list()
for (model in names(wyniki_z)) {
  for (klasa in 0:1) {
    x <- wyniki_z[[model]]$valid[valid$D == klasa]
    sw <- shapiro.test(x)
    normalnosc[[length(normalnosc) + 1]] <- data.frame(
      model = model, klasa = klasa, W = unname(sw$statistic), p_value = sw$p.value)
    pdf(paste0(zapis("figures/hist_"), model, "_D", klasa, ".pdf"), width = 7, height = 5)
    barwy <- if (model == "AIC") kolory_aic else kolory_ridge
    hist(x, breaks = "FD", main = "", xlab = paste(model, "Z, D =", klasa),
         col = barwy[klasa + 1], border = "white")
    dev.off()
    pdf(paste0(zapis("figures/qq_"), model, "_D", klasa, ".pdf"), width = 7, height = 5)
    qqnorm(x, main = "", xlab = "Kwantyle teoretyczne",
           ylab = paste("Kwantyle z proby -", model, "D =", klasa),
           pch = 19, cex = 0.8, col = barwy[1])
    qqline(x, col = barwy[2], lwd = 2)
    dev.off()
  }
}
normalnosc <- do.call(rbind, normalnosc)
write.csv(normalnosc, zapis("tables/wisconsin_normalnosc.csv"), row.names = FALSE)


#7. wyznaczenie granic i ocenka metod
#granice wyznaczamy na walidacji a wyniki oceniamy na testowym
metody <- metody_dostepne()
wyniki <- list()
for (model in names(wyniki_z)) {
  s <- wyniki_z[[model]]
  for (nazwa in names(metody)) {
    w <- ocena_metody(nazwa, metody[[nazwa]], s$valid, valid$D, s$test, test$D)
    wyniki[[length(wyniki) + 1]] <- cbind(model = model, w)
  }
}
wyniki <- do.call(rbind, wyniki)
write.csv(wyniki, zapis("tables/wisconsin.csv"), row.names = FALSE)
print(wyniki, row.names = FALSE)

#8. dodatkowe sprawdzenie kryteriow UI
#porowanie docelowe sp i se z wartosciami z pakietu
ui <- wyniki[wyniki$success & wyniki$metoda %in% c("UI_normal", "UI_kernel"), ]
if (nrow(ui)) {
  diagnostyka <- list()
  for (i in seq_len(nrow(ui))) {
    s <- wyniki_z[[ui$model[i]]]
    diagnostyka[[i]] <- diagnostyka_ui(ui[i, ], s$valid, valid$D, s$test, test$D)
  }
  diagnostyka <- do.call(rbind, diagnostyka)
  write.csv(diagnostyka, zapis("tables/wisconsin_diagnostyka_UI.csv"), row.names = FALSE)
  print(diagnostyka, row.names = FALSE)
}

#9. dodatkowa diagnostyka gz
#zapisujemy wymagane PPV, NPV i wyznaczone progi nawet przy braku strefy
{
  diagnostyka_gz <- list()
  for (model in names(wyniki_z)) {
    fit <- metody$GZ(wyniki_z[[model]]$valid, valid$D)
    diagnostyka_gz[[model]] <- data.frame(
      model = model, success = fit$success, blad = fit$blad,
      PPV_cel = fit$ppv_target, NPV_cel = fit$npv_target,
      prewalencja = fit$prevalence,
      LRplus_cel = fit$lr_pos_target, LRminus_cel = fit$lr_neg_target,
      LRplus_uzyskany = fit$lr_pos_emp, LRminus_uzyskany = fit$lr_neg_emp,
      PPV_uzyskane = fit$ppv_emp, NPV_uzyskane = fit$npv_emp,
      prog_dolny_kandydat = fit$c_L_kandydat,
      prog_gorny_kandydat = fit$c_U_kandydat)
  }
  diagnostyka_gz <- do.call(rbind, diagnostyka_gz)
  write.csv(diagnostyka_gz, zapis("tables/wisconsin_diagnostyka_GZ.csv"), row.names = FALSE)
  print(diagnostyka_gz, row.names = FALSE)
}

#analiza wrazliwsoci gz na 3 rozne progi
warianty_gz <- data.frame(
  wariant = c("podstawowy", "posredni", "rygorystyczny"),
  PPV = c(0.70, 0.90, 0.95),
  NPV = c(0.90, 0.95, 0.98)
)

wrazliwosc_gz <- list()
for (model in names(wyniki_z)) {
  s <- wyniki_z[[model]]
  
  for (i in seq_len(nrow(warianty_gz))) {
    ppv <- warianty_gz$PPV[i]
    npv <- warianty_gz$NPV[i]
    nazwa <- warianty_gz$wariant[i]
    
    fit <- gz_fit(s$valid, valid$D, ppv_target = ppv, npv_target = npv)
    oc <- ocena_metody("GZ", function(z, d) gz_fit(z, d,
                                                   ppv_target = ppv, npv_target = npv),
                       s$valid, valid$D, s$test, test$D)
    
    wrazliwosc_gz[[length(wrazliwosc_gz) + 1]] <- data.frame(
      model = model, wariant = nazwa, PPV_cel = ppv, NPV_cel = npv,
      LRplus_cel = fit$lr_pos_target, LRminus_cel = fit$lr_neg_target,
      sukces = oc$success, blad = oc$blad,
      prog_dolny_kandydat = fit$c_L_kandydat,
      prog_gorny_kandydat = fit$c_U_kandydat,
      c_L = oc$c_L, c_U = oc$c_U,
      udzial_strefy = oc$coverage,
      AUROC_poza = oc$auc_outside,
      dokladnosc_poza = oc$accuracy_outside,
      czulosc_poza = oc$sensitivity_outside,
      swoistosc_poza = oc$specificity_outside,
      TN = oc$TN, FP = oc$FP, FN = oc$FN, TP = oc$TP,
      niepewne_D0 = oc$niepewne_D0,
      niepewne_D1 = oc$niepewne_D1
    )
  }
}

wrazliwosc_gz <- do.call(rbind, wrazliwosc_gz)
write.csv(wrazliwosc_gz, zapis("tables/wisconsin_GZ_wrazliwosc.csv"),
          row.names = FALSE)
print(wrazliwosc_gz[, c("model", "wariant", "PPV_cel", "NPV_cel",
                        "sukces", "c_L", "c_U", "udzial_strefy", "FN", "FP")], row.names = FALSE)

#osobny wykres przedzialow GZ dla kazdej funkcji skoringowej
for (model in names(wyniki_z)) {
  w <- wrazliwosc_gz[wrazliwosc_gz$model == model, ]
  ok <- w[w$sukces, ]
  pdf(paste0(zapis("figures/GZ_wrazliwosc_"), model, ".pdf"),
      width = 8, height = 4)
  par(mar = c(5, 9, 2, 1))
  if (nrow(ok)) {
    x_lim <- range(c(ok$c_L, ok$c_U))
    zapas <- max(0.2, diff(x_lim) * 0.15)
    plot(NA, xlim = x_lim + c(-zapas, zapas), ylim = c(0.5, 3.5),
         yaxt = "n", xlab = paste("Wynik diagnostyczny Z -", model),
         ylab = "", main = "")
    axis(2, at = 3:1, labels = w$wariant, las = 1)
    for (i in seq_len(nrow(w))) {
      y <- 4 - i
      if (w$sukces[i]) {
        barwy <- kolory_metody("GZ")
        kolor_w <- barwy[if (i == 3) 2 else 1]
        segments(w$c_L[i], y, w$c_U[i], y, lwd = 5, col = kolor_w)
        points(c(w$c_L[i], w$c_U[i]), c(y, y), pch = 19, col = kolor_w)
      } else {
        text(mean(par("usr")[1:2]), y, "brak niepustej strefy", cex = 0.8)
      }
    }
  } else {
    plot.new()
    text(0.5, 0.5, "Brak niepustej GZ dla wszystkich wariantow")
  }
  dev.off()
}

#10. wykresy granic - gestosci i szara strefa
for (model in names(wyniki_z)) {
  s <- wyniki_z[[model]]$valid
  w <- wyniki[wyniki$model == model & wyniki$success, ]
  f0 <- density(s[valid$D == 0])
  f1 <- density(s[valid$D == 1])
  for (i in seq_len(nrow(w))) {
    pdf(paste0(zapis("figures/granice_"), model, "_", w$metoda[i], ".pdf"),
        width = 8, height = 5)
    xr <- range(f0$x, f1$x, w$c_L[i], w$c_U[i])
    yr <- c(0, max(f0$y, f1$y) * 1.05)
    barwy <- kolory_metody(w$metoda[i])
    plot(f0, xlim = xr, ylim = yr, main = "", xlab = paste("Z -", model),
         ylab = "Gestosc", col = barwy[1], lwd = 2)
    rect(w$c_L[i], 0, w$c_U[i], yr[2],
         col = adjustcolor(barwy[2], alpha.f = 0.16), border = NA)
    lines(f0, col = barwy[1], lwd = 2)
    lines(f1, col = barwy[2], lwd = 2)
    abline(v = c(w$c_L[i], w$c_U[i]), col = barwy[1], lty = 2, lwd = 2)
    legend("topright", c("D = 0", "D = 1", w$metoda[i]),
           col = c(barwy[1], barwy[2], barwy[1]),
           lwd = 2, lty = c(1, 1, 2), bty = "n")
    dev.off()
  }
}

#11. porównanie gestosci normalnych i jadrowych, nakladamy na siebie krzywa normalna i jadrowa
if (nrow(ui)) {
  for (model in names(wyniki_z)) {
    w <- ui[ui$model == model, ]
    if (!nrow(w)) next
    z <- wyniki_z[[model]]$valid
    z0 <- z[valid$D == 0]
    z1 <- z[valid$D == 1]
    f0 <- density(z0)
    f1 <- density(z1)
    xr <- range(f0$x, f1$x, w$c_L, w$c_U)
    okolica <- range(w$c_L, w$c_U)
    margines <- max(diff(okolica) * 0.3, sd(z) * 0.1)
    zakresy <- list("Caly rozklad" = xr,
                    "Okolica UI" = okolica + c(-margines, margines))
    for (tytul in names(zakresy)) {
      plik <- if (tytul == "Caly rozklad") "calosc" else "okolica"
      pdf(paste0(zapis("figures/dopasowanie_"), model, "_", plik, ".pdf"),
          width = 7, height = 5)
      zakres <- zakresy[[tytul]]
      x <- seq(zakres[1], zakres[2], length.out = 500)
      n0 <- dnorm(x, mean(z0), sd(z0))
      n1 <- dnorm(x, mean(z1), sd(z1))
      y0 <- density(z0, bw = f0$bw, from = min(x), to = max(x), n = 512)
      y1 <- density(z1, bw = f1$bw, from = min(x), to = max(x), n = 512)
      y0 <- approx(y0$x, y0$y, xout = x, rule = 2)$y
      y1 <- approx(y1$x, y1$y, xout = x, rule = 2)$y
      barwy <- kolory_metody("UI_normal")
      plot(x, y0, type = "l", lwd = 2, col = barwy[1],
           ylim = c(0, 1.1 * max(y0, y1, n0, n1)),
           xlab = paste("Z -", model), ylab = "Gestosc", main = "")
      lines(x, y1, col = barwy[2], lwd = 2)
      lines(x, n0, col = barwy[1], lty = 2, lwd = 2)
      lines(x, n1, col = barwy[2], lty = 2, lwd = 2)
      for (i in seq_len(nrow(w))) {
        abline(v = c(w$c_L[i], w$c_U[i]), col = barwy[1],
               lty = if (w$metoda[i] == "UI_normal") 3 else 4, lwd = 2)
      }
      legend("topright", c("D=0", "D=1", "Jadrowa", "Normalna",
                           "Granice normal", "Granice kernel"),
             col = c(barwy[1], barwy[2], barwy[1], barwy[1],
                     barwy[1], barwy[1]),
             lty = c(1, 1, 1, 2, 3, 4), cex = .75, bty = "n")
      dev.off()
    }
  }
}

#12. klasyfikacja bez strefy
#na walidacji wybieramy prog maksymalizujacy indeks Youdena, na tescie
#oceniamy zwykla klasyfikacje, bez przypadkow nierozstrzygnietych
bez_strefy <- list()
for (model in names(wyniki_z)) {
  z <- wyniki_z[[model]]$valid
  progi <- sort(unique(z))
  J <- sapply(progi, function(c) {
    mean(z[valid$D == 1] >= c) + mean(z[valid$D == 0] < c) - 1
  })
  #przy remisie wybieramy najmniejszy prog - wieksza czulosc
  prog <- progi[which.max(J)]
  pred <- as.integer(wyniki_z[[model]]$test >= prog)
  TN <- sum(pred == 0 & test$D == 0)
  FP <- sum(pred == 1 & test$D == 0)
  FN <- sum(pred == 0 & test$D == 1)
  TP <- sum(pred == 1 & test$D == 1)
  bez_strefy[[model]] <- data.frame(
    model = model, prog = prog, J_valid = max(J),
    AUROC = auc(wyniki_z[[model]]$test, test$D),
    accuracy = (TN + TP) / nrow(test),
    sensitivity = TP / (TP + FN), specificity = TN / (TN + FP),
    TN = TN, FP = FP, FN = FN, TP = TP
  )
}
bez_strefy <- do.call(rbind, bez_strefy)
write.csv(bez_strefy, zapis("tables/wisconsin_bez_strefy.csv"), row.names = FALSE)

#13. koncowe porównanie metod
#na teście zestawiamy AUROC poza strefą z odsetkiem obserwacji pozostawionych
#bez decyzji
w <- wyniki[wyniki$success & is.finite(wyniki$auc_outside), ]
if (nrow(w)) {
  pdf(zapis("figures/wisconsin_porownanie.pdf"), width = 9, height = 5)
  kolor <- ifelse(w$model == "AIC", kolory["rozowy"], kolory["zielony"])
  symbole <- match(w$metoda, unique(w$metoda)) + 14
  y_min <- max(0, min(w$auc_outside, bez_strefy$AUROC) - .01)
  plot(100 * w$coverage, w$auc_outside, pch = symbole, col = kolor,
       cex = 1.3, xlim = c(0, max(5, 100 * w$coverage) + 5), ylim = c(y_min, 1),
       xlab = "Udzial obserwacji w strefie (%)", ylab = "AUROC poza strefa")
  points(rep(0, nrow(bez_strefy)), bez_strefy$AUROC, pch = 4,
         col = ifelse(bez_strefy$model == "AIC", kolory["rozowy"], kolory["zielony"]), cex = 1.3)
  legend("bottomright", c("AIC", "Ridge"), col = c(kolory["rozowy"], kolory["zielony"]),
         pch = 19, bty = "n")
  legend("bottomleft", c(unique(w$metoda), "Bez strefy"),
         pch = c(seq_along(unique(w$metoda)) + 14, 4),
         bty = "n", cex = .8)
  dev.off()
}

#brak strefy dla lagodnych wymagan GZ jest wynikiem analizy, a nie błedem
if (any(!wyniki$success & wyniki$metoda == "GZ"))
  message("GZ (PPV=0.70, NPV=0.90): brak niepustej strefy; szczegoly w tabeli GZ.")
if (any(!wyniki$success & wyniki$metoda != "GZ"))
  warning("Nie wszystkie pozostale metody wyznaczyly granice; sprawdz wyniki/tables/wisconsin.csv")

#14. dodatkowe wykresy porównawcze
#porownujemy szerokosci i polozenie szarych stref wszystkich metod na jednej osi Z
for (model in names(wyniki_z)) {
  w <- wyniki[wyniki$model == model & wyniki$success, ]
  if (!nrow(w)) next
  pdf(paste0(zapis("figures/przedzialy_"), model, ".pdf"), width = 8, height = 4.5)
  par(mar = c(4, 8, 1, 1))
  y <- rev(seq_len(nrow(w)))
  plot(NA, xlim = range(w$c_L, w$c_U), ylim = c(0.5, nrow(w) + 0.5),
       yaxt = "n", xlab = paste("Z -", model), ylab = "")
  axis(2, at = y, labels = w$metoda, las = 1, cex.axis = .85)
  kolor_przedzialu <- kolor_metody[w$metoda]
  kolor_przedzialu[is.na(kolor_przedzialu)] <- kolory["zielony"]
  segments(w$c_L, y, w$c_U, y, col = kolor_przedzialu, lwd = 5)
  points(w$c_L, y, pch = 16, col = kolor_przedzialu)
  points(w$c_U, y, pch = 16, col = kolor_przedzialu)
  dev.off()
}

#decyzje na calym tescie, takze dla klasyfikacji bez strefy
#rozdzielamy bledy FN i FP oraz nierozstrzygniete przypadki obu klas.
w <- wyniki[wyniki$success, ]
decyzje <- data.frame(model = w$model, metoda = w$metoda,
                      poprawne = w$TN + w$TP, FN = w$FN, FP = w$FP,
                      niepewne_D0 = w$niepewne_D0, niepewne_D1 = w$niepewne_D1)
decyzje <- rbind(decyzje, data.frame(model = bez_strefy$model,
                                     metoda = "Bez strefy", poprawne = bez_strefy$TN + bez_strefy$TP,
                                     FN = bez_strefy$FN, FP = bez_strefy$FP, niepewne_D0 = 0, niepewne_D1 = 0))
for (model in names(wyniki_z)) {
  w <- decyzje[decyzje$model == model, ]
  m <- t(as.matrix(w[, 3:7]))
  pdf(paste0(zapis("figures/decyzje_"), model, ".pdf"), width = 9, height = 5)
  par(mar = c(4, 8, 3, 1))
  barplot(m, horiz = TRUE, names.arg = w$metoda, las = 1,
          col = c(kolory["rozowy"], kolory["pomaranczowy"], kolory["turkus"],
                  kolory["zielony"], kolory["fiolet"]),
          xlim = c(0, nrow(test)), xlab = "Liczba obserwacji", cex.names = .8)
  legend("top", inset = c(0, -.13), xpd = TRUE, horiz = TRUE, bty = "n",
         legend = c("Poprawne", "FN", "FP", "Niepewne D=0", "Niepewne D=1"),
         fill = c(kolory["rozowy"], kolory["pomaranczowy"], kolory["turkus"],
                  kolory["zielony"], kolory["fiolet"]), cex = .8)
  dev.off()
}

#15. gotowe tabele do latexa
zapisz_tex <- function(tabela, plik) {
  tekst <- function(x) {
    x <- ifelse(is.na(x), "--", as.character(x))
    gsub("_", "\\_", x, fixed = TRUE)
  }
  wiersze <- apply(tabela, 1, function(x)
    paste0(paste(tekst(x), collapse = " & "), " \\\\"))
  naglowek <- paste0(paste(tekst(names(tabela)), collapse = " & "), " \\\\")
  writeLines(c(paste0("\\begin{tabular}{l", paste(rep("r", ncol(tabela)-1), collapse = ""), "}"),
               "\\toprule", naglowek, "\\midrule", wiersze, "\\bottomrule", "\\end{tabular}"),
             file.path(katalog, "latex", paste0(plik, ".tex")), useBytes = TRUE)
}
#zapis liczb z przecinakiem dziesietnym
fmt <- function(x, cyfry = 3) {
  ifelse(is.na(x), "--", formatC(x, digits = cyfry, format = "f", decimal.mark = ","))
}

#tebalka z liczbnsocia zbiorów
tab <- table(factor(podzial$zbior, levels = c("train", "valid", "test")), podzial$D)
tab_podzial <- data.frame(Zbior = c("Trening", "Walidacja", "Test", "Razem"),
                          Lagodne = c(tab[, 1], sum(tab[, 1])),
                          Zlosliwe = c(tab[, 2], sum(tab[, 2])),
                          Razem = c(rowSums(tab), sum(tab)))
zapisz_tex(tab_podzial, "podzial")

#modele skoringowe i normalnosc
zapisz_tex(data.frame(Model = modele$model, Cechy = modele$liczba_cech,
                      AIC = fmt(modele$AIC, 2), Lambda = fmt(modele$lambda, 6),
                      AUROC = fmt(modele$auc_test, 4)), "modele")
zapisz_tex(data.frame(Model = normalnosc$model, D = normalnosc$klasa,
                      W = fmt(normalnosc$W, 4), p = fmt(normalnosc$p_value, 4),
                      Decyzja = ifelse(normalnosc$p_value < .05, "Odrzucenie", "Brak odrzucenia")), "normalnosc")

#klasyfikacja bez strefy (punkt odniesienia)
zapisz_tex(data.frame(Model = bez_strefy$model, Prog = fmt(bez_strefy$prog),
                      AUROC = fmt(bez_strefy$AUROC, 4), Dokl = fmt(100*bez_strefy$accuracy, 2),
                      Se = fmt(100*bez_strefy$sensitivity, 2), Sp = fmt(100*bez_strefy$specificity, 2)),
           "bez_strefy")

#porownanie metod
zapisz_tex(data.frame(Model = wyniki$model, Metoda = wyniki$metoda,
                      Dolna = fmt(wyniki$c_L), Gorna = fmt(wyniki$c_U),
                      Szerokosc = fmt(wyniki$width), Udzial = fmt(100*wyniki$coverage, 2)), "granice")
zapisz_tex(data.frame(Model = wyniki$model, Metoda = wyniki$metoda,
                      AUROC = fmt(wyniki$auc_outside, 4), Dokl = fmt(100*wyniki$accuracy_outside, 2),
                      Se = fmt(100*wyniki$sensitivity_outside, 2), Sp = fmt(100*wyniki$specificity_outside, 2)),
           "jakosc")

#liczby decuzji, osobno FN, FP oraz dwie klasy nierozstrzygnięte
#dodajemy klasyfikacje bez strefy, zeby mieć wspólny punkt odniesienia
zapisz_tex(decyzje, "decyzje")
if (nrow(ui)) {
  zapisz_tex(data.frame(Model = diagnostyka$model, Metoda = diagnostyka$metoda,
                        Se_cel = fmt(diagnostyka$Se_cel, 2),
                        Sp_cel = fmt(diagnostyka$Sp_cel, 2),
                        Se_model = fmt(diagnostyka$Se_pakiet),
                        Sp_model = fmt(diagnostyka$Sp_pakiet), Se_emp = fmt(diagnostyka$Se_valid),
                        Sp_emp = fmt(diagnostyka$Sp_valid), n0 = diagnostyka$n_D0_valid,
                        n1 = diagnostyka$n_D1_valid), "diagnostyka_UI")
}
if (exists("diagnostyka_gz")) {
  zapisz_tex(data.frame(Model = diagnostyka_gz$model,
                        Sukces = diagnostyka_gz$success,
                        LRplus_cel = fmt(diagnostyka_gz$LRplus_cel),
                        LRminus_cel = fmt(diagnostyka_gz$LRminus_cel),
                        LRplus = fmt(diagnostyka_gz$LRplus_uzyskany),
                        LRminus = fmt(diagnostyka_gz$LRminus_uzyskany)), "diagnostyka_GZ")
}
#dodatkowa tabela z analizy wrazliwosci GZ
zapisz_tex(data.frame(
  Model = wrazliwosc_gz$model,
  Wariant = wrazliwosc_gz$wariant,
  PPV = fmt(wrazliwosc_gz$PPV_cel, 2),
  NPV = fmt(wrazliwosc_gz$NPV_cel, 2),
  Dolna = fmt(wrazliwosc_gz$c_L),
  Gorna = fmt(wrazliwosc_gz$c_U),
  Udzial = fmt(100 * wrazliwosc_gz$udzial_strefy, 2),
  FN = wrazliwosc_gz$FN,
  FP = wrazliwosc_gz$FP
), "GZ_wrazliwosc")

#16. zbiorcze porównanie metod
#wyniki UI i JE-UB
wybrane <- wyniki[
  wyniki$success &
    wyniki$metoda %in% c("UI_normal", "UI_kernel", "JEUB_KB", "JEUB_ED"),
]

porownanie <- data.frame(
  model = wybrane$model,
  metoda = wybrane$metoda,
  niepewne = wybrane$niepewne_D0 + wybrane$niepewne_D1,
  FN = wybrane$FN,
  FP = wybrane$FP,
  dokladnosc = wybrane$accuracy_outside
)

#wariant rygorystyczny Grey Zone
gz <- wrazliwosc_gz[
  wrazliwosc_gz$wariant == "rygorystyczny" & wrazliwosc_gz$sukces,
]

porownanie <- rbind(porownanie, data.frame(
  model = gz$model,
  metoda = "GZ_95_98",
  niepewne = gz$niepewne_D0 + gz$niepewne_D1,
  FN = gz$FN,
  FP = gz$FP,
  dokladnosc = gz$dokladnosc_poza
))

# Klasyfikacja bez strefy
porownanie <- rbind(porownanie, data.frame(
  model = bez_strefy$model,
  metoda = "Bez_strefy",
  niepewne = 0,
  FN = bez_strefy$FN,
  FP = bez_strefy$FP,
  dokladnosc = bez_strefy$accuracy
))

porownanie <- porownanie[order(porownanie$model, porownanie$metoda), ]

write.csv(porownanie, zapis("tables/wisconsin_porownanie_zbiorcze.csv"),
          row.names = FALSE)

zapisz_tex(data.frame(
  Model = porownanie$model,
  Metoda = porownanie$metoda,
  Niepewne = porownanie$niepewne,
  FN = porownanie$FN,
  FP = porownanie$FP,
  Dokladnosc = fmt(100 * porownanie$dokladnosc, 2)
), "porownanie_zbiorcze")

#17. punkty centralne UI i JE-UB
punkty_centralne <- wyniki[
  wyniki$success &
    wyniki$metoda %in% c("UI_normal", "UI_kernel", "JEUB_KB", "JEUB_ED"),
  c("model", "metoda", "C", "c_L", "c_U")
]

write.csv(punkty_centralne,
          zapis("tables/wisconsin_punkty_centralne.csv"),
          row.names = FALSE)

zapisz_tex(data.frame(
  Model = punkty_centralne$model,
  Metoda = punkty_centralne$metoda,
  C = fmt(punkty_centralne$C),
  Dolna = fmt(punkty_centralne$c_L),
  Gorna = fmt(punkty_centralne$c_U)
), "punkty_centralne")

cat("\nGotowe wyniki w folderze:", katalog, "\n")
writeLines("Podzial 60/20/20: trening modeli, walidacja granic, niezalezny test.",
           file.path(katalog, "INFORMACJA_O_WYNIKACH.txt"))
