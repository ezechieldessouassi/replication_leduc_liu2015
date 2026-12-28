# Figure 1 : incertitude des consommateurs et VIX
# Réplication de Leduc et Liu (2015), puis extension jusqu'à aujourd'hui
# A lancer depuis la racine du projet, après 01_data.R

library(zoo)


# 1. Données ----

base <- read.csv("baseline/output/data_monthly.csv")
base$date <- as.Date(base$date)

# Moyennes mobiles sur 3 mois (mois en cours et deux mois précédents)
base$incertitude_mm3 <- rollmean(base$incertitude, 3, fill = NA, align = "right")
base$vix_mm3 <- rollmean(base$vix, 3, fill = NA, align = "right")

fin_papier <- as.Date("2013-10-01")
base_papier <- base[base$date <= fin_papier, ]


# 2. Récessions NBER (du pic au creux) ----

debut_recession <- as.Date(c("1980-01-01", "1981-07-01", "1990-07-01",
                             "2001-03-01", "2007-12-01", "2020-02-01"))
fin_recession <- as.Date(c("1980-07-31", "1982-11-30", "1991-03-31",
                           "2001-11-30", "2009-06-30", "2020-04-30"))

bleu <- "#275D90"
rouge <- "#FF2600"
gris <- "grey75"


# 3. Figure 1 du papier (1978-2013) ----

png("baseline/output/figure1.png", width = 2000, height = 1400, res = 250)
par(mar = c(3, 3, 4, 3), las = 1, tcl = 0.3, mgp = c(2, 0.5, 0))

limites_x <- as.Date(c("1978-01-01", "2014-05-01"))
annees <- seq(as.Date("1978-01-01"), as.Date("2013-01-01"), by = "5 years")

# Cadre vide, puis récessions en gris
plot(base_papier$date, base_papier$vix_mm3, type = "n", axes = FALSE,
     xlab = "", ylab = "", xlim = limites_x, ylim = c(0, 70),
     xaxs = "i", yaxs = "i")
rect(debut_recession[1:5], 0, fin_recession[1:5], 70, col = gris, border = NA)

# VIX (axe de gauche)
lines(base_papier$date, base_papier$vix_mm3, col = rouge, lwd = 2, lty = 2)
axis(1, at = annees, labels = format(annees, "%Y"))
axis(2, at = seq(0, 70, 10))

# Incertitude des consommateurs (axe de droite)
par(new = TRUE)
plot(base_papier$date, base_papier$incertitude_mm3, type = "l", axes = FALSE,
     xlab = "", ylab = "", xlim = limites_x, ylim = c(0, 15),
     xaxs = "i", yaxs = "i", col = bleu, lwd = 2)
axis(4, at = c(0, 5, 10, 15))
box()

# Titres et légendes
title("Consumer Uncertainty vs. VIX Index", adj = 0, line = 2)
mtext("Index", side = 3, adj = -0.05, line = 0.5)
mtext("Percent", side = 3, adj = 1.05, line = 0.5)
text(as.Date("1994-01-01"), 12.8, "Consumer\nuncertainty\n(right axis)",
     col = bleu, font = 2, cex = 0.8)
text(as.Date("1998-07-01"), 8.8, "VIX Index\n(left axis)",
     col = rouge, font = 2, cex = 0.8)
mtext("Source: University of Michigan Survey of Consumers, FRED",
      side = 1, adj = 0, line = 1.8, cex = 0.7)

dev.off()


# 4. Figure 1 prolongée (1978-2026) ----

png("baseline/output/figure1_extension.png", width = 2600, height = 1400, res = 250)
par(mar = c(3, 3, 4, 3), las = 1, tcl = 0.3, mgp = c(2, 0.5, 0))

limites_x <- as.Date(c("1978-01-01", "2027-01-01"))
annees <- seq(as.Date("1978-01-01"), as.Date("2023-01-01"), by = "5 years")

# Cadre vide, fond jaune clair pour l'extension, puis récessions en gris
plot(base$date, base$vix_mm3, type = "n", axes = FALSE,
     xlab = "", ylab = "", xlim = limites_x, ylim = c(0, 70),
     xaxs = "i", yaxs = "i")
rect(fin_papier, 0, limites_x[2], 70, col = "#FFF6DC", border = NA)
rect(debut_recession, 0, fin_recession, 70, col = gris, border = NA)

# VIX (axe de gauche)
lines(base$date, base$vix_mm3, col = rouge, lwd = 2, lty = 2)
axis(1, at = annees, labels = format(annees, "%Y"))
axis(2, at = seq(0, 70, 10))

# Incertitude des consommateurs (axe de droite)
# L'axe va jusqu'à 20 car la série dépasse 15 après 2013
par(new = TRUE)
plot(base$date, base$incertitude_mm3, type = "l", axes = FALSE,
     xlab = "", ylab = "", xlim = limites_x, ylim = c(0, 20),
     xaxs = "i", yaxs = "i", col = bleu, lwd = 2)
axis(4, at = c(0, 5, 10, 15, 20))
abline(v = fin_papier, lwd = 1.5)
box()

# Titres et légendes
title("Consumer Uncertainty vs. VIX Index, extended sample", adj = 0, line = 2)
mtext("Index", side = 3, adj = -0.04, line = 0.5)
mtext("Percent", side = 3, adj = 1.04, line = 0.5)
text(as.Date("1994-06-01"), 16.5, "Consumer\nuncertainty\n(right axis)",
     col = bleu, font = 2, cex = 0.8)
text(as.Date("1998-07-01"), 11.8, "VIX Index\n(left axis)",
     col = rouge, font = 2, cex = 0.8)
mtext("Paper sample", side = 3, at = as.Date("1996-01-01"), line = 0.4, font = 3)
mtext("Extension", side = 3, at = as.Date("2019-06-01"), line = 0.4, font = 3)
mtext("Source: University of Michigan Survey of Consumers, FRED",
      side = 1, adj = 0, line = 1.8, cex = 0.7)

dev.off()
