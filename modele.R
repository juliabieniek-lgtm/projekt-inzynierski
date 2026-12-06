#dwie funkcje skoringowe dopasowane tylko na treningu

fit_aic <- function(trening) {
  #selekcja krokowa AIC tylko na danych treningowych
  #pomijamy modele, ktore nie zbiegaja lub prowadza do skrajnych predykcji
  model <- glm(D ~ 1, data = trening, family = binomial())
  wybrane <- character(0)
  dostepne <- names(trening)[-1]
  pominiete <- 0
  
  repeat {
    najlepszy <- NULL
    wybrana_cecha <- NULL
    najmniejsze_aic <- AIC(model)
    
    for (cecha in dostepne) {
      wzor <- reformulate(c(wybrane, cecha), response = "D")
      kandydat <- tryCatch(
        suppressWarnings(glm(wzor, data = trening, family = binomial(),
                             control = glm.control(maxit = 50))),
        error = function(e) NULL)
      if (is.null(kandydat)) {
        pominiete <- pominiete + 1
        next
      }
      prawd <- fitted(kandydat)
      #odrzucamy modele ktore nie zbiegly albo daja skrajne prawdopodobienstwa
      poprawny <- isTRUE(kandydat$converged) &&
        all(is.finite(coef(kandydat))) &&
        all(is.finite(prawd)) &&
        all(prawd > 1e-10 & prawd < 1 - 1e-10)
      
      if (!poprawny) {
        pominiete <- pominiete + 1
        next
      }
      if (AIC(kandydat) < najmniejsze_aic - 1e-8) {
        najlepszy <- kandydat
        wybrana_cecha <- cecha
        najmniejsze_aic <- AIC(kandydat)
      }
    }
    
    if (is.null(najlepszy)) break
    model <- najlepszy
    wybrane <- c(wybrane, wybrana_cecha)
    dostepne <- setdiff(dostepne, wybrana_cecha)
  }
  
  if (!length(wybrane)) stop("Nie znaleziono stabilnego modelu z cechami")
  cat("AIC wybranego modelu:", round(AIC(model), 2), "\n")
  cat("Pominiete niestabilne dopasowania kandydatow:", pominiete, "\n")
  
  wybrane <- names(coef(model))[-1]
  cat("Liczba wybranych cech:", length(wybrane), "z", length(names(trening)[-1]), "\n")
  print(wybrane)
  
  list(model = model, wybrane = wybrane, pominiete = pominiete)
}

fit_ridge <- function(trening) {
  x <- as.matrix(trening[, names(trening) != "D", drop = FALSE])
  #losujemy 10 grup do walidacji krzyzowej, osobno dla obu klas.
  set.seed(2027)
  grupy <- integer(nrow(trening))
  for (klasa in 0:1) {
    i <- which(trening$D == klasa)
    grupy[i] <- sample(rep(1:10, length.out = length(i)))
  }
  #najpierw domyslna siatka, potem rozszerzenie w strone mniejszej kary
  pierwszy <- glmnet::cv.glmnet(x, trening$D, family = "binomial", alpha = 0,
                                foldid = grupy, type.measure = "deviance", standardize = TRUE)
  lambda <- sort(unique(c(pierwszy$lambda,
                          exp(seq(log(min(pierwszy$lambda)), log(min(pierwszy$lambda) / 1000),
                                  length.out = 80)))), decreasing = TRUE)
  model <- glmnet::cv.glmnet(x, trening$D, family = "binomial", alpha = 0,
                             lambda = lambda, foldid = grupy, type.measure = "deviance",
                             standardize = TRUE)
  model$lambda_poprzednia <- pierwszy$lambda.min
  model$lambda_na_brzegu <- model$lambda.min %in% range(model$lambda)
  if (model$lambda_na_brzegu)
    warning("Minimum CV na brzegu siatki lambda; sprawdz wykres")
  model
}

score_ridge <- function(model, dane) {
  x <- as.matrix(dane[, names(dane) != "D", drop = FALSE])
  as.numeric(predict(model, newx = x, s = "lambda.min", type = "link"))
}