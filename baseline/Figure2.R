# Figure 2 : effets d'un choc d'incertitude (BVAR de référence)
# Réplication de Leduc et Liu (2015), puis extension jusqu'en 2026:10
# A lancer depuis la racine du projet, après 01_data.R

set.seed(123)   # pour obtenir les mêmes tirages à chaque fois


# 1. Données et paramètres ----

base <- read.csv("baseline/output/data_monthly.csv")
base$date <- as.Date(base$date)

# L'ordre compte pour Cholesky : l'incertitude est en premier
variables <- c("incertitude", "chomage", "inflation", "tbill")
titres <- c("Uncertainty", "Unemployment", "Inflation", "Interest rate")

n <- 4              # nombre de variables
p <- 12             # nombre de retards
horizon <- 48       # nombre de mois pour les réponses
n_tirages <- 5000   # nombre de tirages


# 2. Fonction qui estime le BVAR ----

# On l'utilise quatre fois : une fois pour la réplication, trois fois pour
# l'extension. "indicatrices" sert seulement pour le Covid (partie 4).

# Choix des degrés de liberté : T ou T - k ?
#
# Pour mesurer la taille d'un choc, il faut estimer la variance des erreurs.
# On peut le faire de deux façons :
#   - avec T = 417, le nombre de mois utilisés dans l'estimation
#   - avec T - k = 368, où k = 49 est le nombre de coefficients par équation
#     (4 variables x 12 retards + 1 constante)
#
# T - k est le choix le plus courant : il tient compte du fait qu'on a déjà
# utilisé les données pour estimer les 49 coefficients.
# Il donne une variance plus grande, donc un choc plus grand.
#
#                      choc d'incertitude    pic du chômage
#   T - k                     1,43               0,174
#   T                         1,35               0,163
#   papier                    1,36               0,163
#
# Le papier ne dit pas quel choix a été fait. On prend T car il redonne
# presque les chiffres publiés. La forme des courbes ne change presque pas.

estimer_bvar <- function(donnees, indicatrices = NULL) {
  
  # a) Estimation par MCO : Y = X B + erreurs
  # embed() met côte à côte les variables du mois t, puis de t-1, ..., t-12
  tableau <- embed(as.matrix(donnees[, variables]), p + 1)
  Y <- tableau[, 1:n]
  X <- cbind(1, tableau[, -(1:n)])   # constante + retards
  degres <- nrow(X)                  # T, voir l'explication plus haut
  
  if (!is.null(indicatrices)) {
    # Les p premiers mois sont perdus à cause des retards
    X <- cbind(X, indicatrices[-(1:p), ])
    # Un mois avec indicatrice n'apporte plus d'information : on le retire
    degres <- degres - ncol(indicatrices)
  }
  
  XX_inv <- solve(t(X) %*% X)
  B_mco <- XX_inv %*% t(X) %*% Y
  residus <- Y - X %*% B_mco
  S <- t(residus) %*% residus
  
  # b) Tirages dans la loi a posteriori
  # Avec un prior plat, elle est connue :
  #   Sigma            suit une loi inverse-Wishart(S, degres)
  #   B sachant Sigma  suit une loi normale centrée sur les MCO
  S_inv <- solve(S)
  racine_XX <- t(chol(XX_inv))
  reponses <- array(0, dim = c(horizon, n, n_tirages))
  
  for (i in 1:n_tirages) {
    
    # Tirage de la variance des erreurs
    Sigma <- solve(rWishart(1, degres, S_inv)[, , 1])
    
    # Matrice de Cholesky : Sigma = P P'
    P <- t(chol(Sigma))
    
    # Tirage des coefficients
    Z <- matrix(rnorm(ncol(X) * n), ncol(X), n)
    B <- B_mco + racine_XX %*% Z %*% t(P)
    B_retards <- B[2:(n * p + 1), ]      # sans la constante ni les indicatrices
    
    # Réponses au choc d'incertitude
    # Les p premières lignes valent 0 : rien ne se passe avant le choc
    irf <- matrix(0, p + horizon, n)
    irf[p + 1, ] <- P[, 1]               # mois du choc (1 écart-type)
    
    for (t in (p + 2):(p + horizon)) {
      passe <- irf[(t - 1):(t - p), ]    # les 12 mois précédents
      passe <- as.vector(t(passe))       # même ordre que les colonnes de X
      irf[t, ] <- passe %*% B_retards
    }
    
    reponses[, , i] <- irf[(p + 1):(p + horizon), ]
  }
  
  # c) Médiane et bandes à 90 %
  list(mediane = apply(reponses, c(1, 2), median),
       bas = apply(reponses, c(1, 2), quantile, 0.05),
       haut = apply(reponses, c(1, 2), quantile, 0.95))
}


# 3. Réplication de la Figure 2 (1978:2 - 2013:10) ----

papier <- estimer_bvar(base[base$date <= as.Date("2013-10-01"), ])

# Comparaison avec le papier (le mois 0 est le mois du choc)
cat("Choc d'incertitude (papier : 1,36) :", round(papier$mediane[1, 1], 2), "\n")
cat("Pic du chômage (papier : 0,163) :", round(max(papier$mediane[, 2]), 3), "\n")
cat("Mois du pic du chômage (papier : 18) :", which.max(papier$mediane[, 2]) - 1, "\n")
cat("Mois du creux de l'inflation (papier : 20) :", which.min(papier$mediane[, 3]) - 1, "\n")
cat("Dernier mois où le chômage est significatif (papier : environ 36) :",
    max(which(papier$bas[, 2] > 0)) - 1, "\n")

# Figure
y_min <- c(-0.6, -0.3, -0.6, -0.6)
y_max <- c(1.6, 0.3, 0.3, 0.4)

png("baseline/output/figure2.png", width = 2200, height = 1700, res = 250)
par(mfrow = c(2, 2), mar = c(3, 3.5, 2.5, 1), oma = c(0, 0, 2, 0),
    las = 1, tcl = 0.2, mgp = c(2, 0.5, 0))

for (v in 1:n) {
  plot(1:horizon, papier$mediane[, v], type = "l", lwd = 2,
       ylim = c(y_min[v], y_max[v]), xlab = "", ylab = "",
       main = titres[v], font.main = 1, xaxt = "n", xaxs = "i", yaxs = "i")
  axis(1, at = c(12, 24, 36, 48))
  abline(v = c(12, 24, 36), lty = 3, col = "grey60")
  abline(h = 0, lty = 4, col = "cyan3")
  lines(1:horizon, papier$bas[, v], lty = 2, lwd = 2, col = "blue")
  lines(1:horizon, papier$haut[, v], lty = 2, lwd = 2, col = "blue")
}

mtext(".90 Error Bands", outer = TRUE, font = 2, cex = 0.9)
dev.off()


# 4. Extension : jusqu'en 2019, puis jusqu'en 2026 ----

# a) Jusqu'en décembre 2019, juste avant le Covid
avant_covid <- estimer_bvar(base[base$date <= as.Date("2019-12-01"), ])

# b) Toute la période (jusqu'en 2026:10), sans traiter le Covid
complet <- estimer_bvar(base)

# c) Toute la période, avec une indicatrice par mois de mars à août 2020
# Chacune vaut 1 pendant son mois et 0 sinon : elle absorbe le choc de ce mois,
# qui n'influence donc plus l'estimation des coefficients.
mois_covid <- seq(as.Date("2020-03-01"), as.Date("2020-08-01"), by = "month")

covid <- matrix(0, nrow(base), length(mois_covid))
for (j in 1:length(mois_covid)) {
  covid[base$date == mois_covid[j], j] <- 1
}

complet_covid <- estimer_bvar(base, covid)

# Comparaison des trois estimations
resultats <- list(avant_covid, complet, complet_covid)
noms <- c("1978-2019", "1978-2026", "1978-2026, Covid dummies")

for (r in 1:3) {
  res <- resultats[[r]]
  cat("\n", noms[r], "\n")
  cat("  Choc d'incertitude :", round(res$mediane[1, 1], 2), "\n")
  cat("  Pic du chômage :", round(max(res$mediane[, 2]), 3),
      "au mois", which.max(res$mediane[, 2]) - 1, "\n")
  cat("  Creux de l'inflation :", round(min(res$mediane[, 3]), 3),
      "au mois", which.min(res$mediane[, 3]) - 1, "\n")
  cat("  Mois où le chômage est significatif :", sum(res$bas[, 2] > 0), "sur 48\n")
  cat("  Mois où l'inflation est significative :", sum(res$haut[, 3] < 0), "sur 48\n")
}

# Figure : une ligne par estimation, une colonne par variable
png("baseline/output/figure2_extension.png", width = 3000, height = 2100, res = 250)
par(mfrow = c(3, 4), mar = c(2.5, 3, 2, 1), oma = c(0, 2, 1, 0),
    las = 1, tcl = 0.2, mgp = c(2, 0.5, 0))

for (r in 1:3) {
  res <- resultats[[r]]
  
  for (v in 1:n) {
    # Même échelle pour les trois estimations
    y_min <- min(avant_covid$bas[, v], complet$bas[, v], complet_covid$bas[, v])
    y_max <- max(avant_covid$haut[, v], complet$haut[, v], complet_covid$haut[, v])
    
    plot(1:horizon, res$mediane[, v], type = "l", lwd = 2,
         ylim = c(y_min, y_max), xlab = "", ylab = "",
         main = titres[v], font.main = 1, xaxt = "n", xaxs = "i")
    axis(1, at = c(12, 24, 36, 48))
    abline(v = c(12, 24, 36), lty = 3, col = "grey60")
    abline(h = 0, lty = 4, col = "cyan3")
    lines(1:horizon, res$bas[, v], lty = 2, lwd = 2, col = "blue")
    lines(1:horizon, res$haut[, v], lty = 2, lwd = 2, col = "blue")
    
    if (v == 1) {
      mtext(noms[r], side = 2, line = 2.8, las = 0, font = 2, cex = 0.7)
    }
  }
}

dev.off()
