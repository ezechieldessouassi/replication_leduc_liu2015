# Préparation des données mensuelles
# Réplication de Leduc et Liu (2015)
# A lancer depuis la racine du projet

library(readxl)
library(dplyr)


# 1. Taux de chômage ----

chomage <- read_excel("Data/UNRATE.xlsx", sheet = "Monthly")
names(chomage) <- c("date", "chomage")
chomage$date <- as.Date(chomage$date)

# Octobre 2025 : valeur imputée, PAS une valeur officielle.
# L'enquête auprès des ménages n'a pas eu lieu (shutdown du gouvernement
# américain), donc le BLS n'a jamais publié de taux de chômage pour ce mois.
# On prend la moyenne de septembre (4,4) et de novembre (4,5), soit 4,45.
sept <- chomage$chomage[chomage$date == as.Date("2025-09-01")]
nov <- chomage$chomage[chomage$date == as.Date("2025-11-01")]
chomage$chomage[chomage$date == as.Date("2025-10-01")] <- (sept + nov) / 2

# 2. Taux T-bill 3 mois ----

tbill <- read_excel("Data/TB3MS.xlsx", sheet = "Monthly")
names(tbill) <- c("date", "tbill")
tbill$date <- as.Date(tbill$date)


# 3. Inflation : variation du CPI sur 12 mois, en % ----

cpi <- read_excel("Data/CPIAUCSL.xlsx", sheet = "Monthly")
names(cpi) <- c("date", "cpi")
cpi$date <- as.Date(cpi$date)

# Octobre 2025 : valeur imputée, PAS une valeur officielle.
# Le BLS n'a pas collecté les prix (shutdown) et n'a pas publié le CPI du mois.
# On prend la moyenne géométrique de septembre et novembre : c'est la méthode
# que le BLS utilise lui-même pour combler ce mois dans ses calculs de
# désaisonnalisation.
# Source : https://www.bls.gov/cpi/additional-resources/2025-federal-government-shutdown-impact-cpi-faq.htm
sept <- cpi$cpi[cpi$date == as.Date("2025-09-01")]
nov <- cpi$cpi[cpi$date == as.Date("2025-11-01")]
cpi$cpi[cpi$date == as.Date("2025-10-01")] <- sqrt(sept * nov)

cpi$cpi_un_an_avant <- lag(cpi$cpi, 12)
cpi$inflation <- 100 * (cpi$cpi - cpi$cpi_un_an_avant) / cpi$cpi_un_an_avant

inflation <- select(cpi, date, inflation)


# 4. VIX : VXO avant 1990, VIX ensuite ----

vxo <- read_excel("Data/VXOCLS.xlsx", sheet = "Daily, Close")
names(vxo) <- c("date", "vix")
vxo$date <- as.Date(vxo$date)
vxo <- filter(vxo, date < as.Date("1990-01-01"))

vix <- read_excel("Data/VIXCLS.xlsx", sheet = "Daily, Close")
names(vix) <- c("date", "vix")
vix$date <- as.Date(vix$date)

vix <- rbind(vxo, vix)

# Passage du quotidien au mensuel : on remplace chaque jour par le 1er du mois,
# puis on fait la moyenne par mois
vix$date <- as.Date(format(vix$date, "%Y-%m-01"))
vix <- group_by(vix, date)
vix <- summarise(vix, vix = mean(vix, na.rm = TRUE))


# 5. Incertitude des consommateurs (Michigan, Table 38) ----

# Les 13 premières lignes du fichier sont des titres
michigan <- read_excel("Data/redbk38.xls", skip = 13, col_names = FALSE)

# Colonne 1 : mois, colonne 2 : année, colonne 13 : "Uncertain Future"
michigan <- michigan[, c(1, 2, 13)]
names(michigan) <- c("mois", "annee", "incertitude")

# L'enquête est mensuelle à partir de 1978
michigan <- filter(michigan, annee >= 1978)

# Construction de la date (month.name = noms des mois en anglais)
michigan$numero_mois <- match(michigan$mois, month.name)
michigan$date <- as.Date(paste(michigan$annee, michigan$numero_mois, "01", sep = "-"))

michigan <- select(michigan, date, incertitude)


# 6. Base finale ----

# Janvier 1978 n'est pas dans la Table 38 : la base commence en février 1978
base <- left_join(michigan, chomage, by = "date")
base <- left_join(base, inflation, by = "date")
base <- left_join(base, tbill, by = "date")
base <- left_join(base, vix, by = "date")

write.csv(base, "baseline/output/data_monthly.csv", row.names = FALSE)


# 7. Vérifications sur la période du papier ----

base_papier <- filter(base, date <= as.Date("2013-10-01"))
base_vix <- filter(base_papier, date >= as.Date("1986-01-01"))

# Nombre de mois et valeurs manquantes
nrow(base_papier)
nrow(base_vix)
colSums(is.na(base_papier))   # le VIX manque avant 1986, c'est normal
colSums(is.na(base_vix))

# Moyenne de l'incertitude (papier : 3,47)
mean(base_papier$incertitude)

# Corrélation entre les deux mesures d'incertitude (papier : environ 0,24)
cor(base_vix$incertitude, base_vix$vix)


##### COMMENTAIRES ####
# La corrélation entre les deux mesures d'incertitude n'est pas la même que dans le papier original 0.28 vs 0.24; Cependant, lorsqu'on utilise
# le VXO sur toute la période et pas seulement avant 1990, on retrouve une corrélation de 0.24.


