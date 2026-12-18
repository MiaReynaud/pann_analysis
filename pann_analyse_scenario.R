
#################################################################################
#
#                        PAAN ABM SCENARIOS ANALYSIS
#
#################################################################################

# Author: Mia REYNAUD
# Creation date: 2026/12/09

# ============================================================
# 0. INITIALISATION
# ============================================================

rm(list = ls())

library(tidyverse)
library(readr)
library(janitor)
library(skimr)
library(corrplot)
library(GGally)
library(viridis)
library(patchwork)
library(scales)
library(png)
library(grid)


# ============================================================
# 1. CHARGEMENT DES DONNEES
# ============================================================

data <- read.csv(
  "D:/Cormas/Models/pann-ecological-model/output/BAU_10ans.csv",
  header = TRUE,
  sep = ",",
  dec = ".",
  check.names = FALSE
)

# Aperçu
head(data, 10)

glimpse(data)

dim(data)

names(data)

str(data)

summary(data)

colSums(is.na(data))


# ============================================================
# 2. VERIFICATION DES VARIABLES
# ============================================================

required_variables <- c(
  "step",
  "averageDailyEarnings",
  "averageDailyEarningsOfCurrentTimeStep",
  "averageNumberOfCohorts",
  "freshBiomassOfExtractedShellfish",
  "numberOfExtractedShellfish",
  "numberOfFishers",
  "numberOfShellfishInFirstCohort",
  "numberOfShellfishInFirstPopulation",
  "shellfishDensitySare1",
  "shellfishDensitySare2",
  "shellfishDensitySare3",
  "sizeOfShellfishInFirstCohort",
  "totalAvailableFreshBiomass"
)

missing_variables <- setdiff(
  required_variables,
  names(data)
)

if (length(missing_variables) > 0) {
  stop(
    paste(
      "Variables absentes du fichier CSV :",
      paste(missing_variables, collapse = ", ")
    )
  )
}


# ============================================================
# 3. FONCTIONS STATISTIQUES
# ============================================================

safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

safe_max <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

safe_min <- function(x) {
  if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
}

safe_sum <- function(x) {
  if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
}


# ============================================================
# 4. PREPARATION DES DONNEES
# ============================================================

# Création de la variable année

data_annual <- data %>%
  filter(step > 0) %>%
  mutate(
    Year = ceiling(step / 365)
  )

# Vérification du nombre d'observations par année

data_annual %>%
  count(Year)

# Nombre d'années disponibles

n_years <- max(data_annual$Year, na.rm = TRUE)

year_breaks <- seq_len(n_years)


# ============================================================
# FIGURE 1 : BIOMASSE MAXIMALE DISPONIBLE PAR ANNEE
# ============================================================

biomass_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    Max.biomass = safe_max(totalAvailableFreshBiomass),
    .groups = "drop"
  )

p1 <- ggplot(
  biomass_annual,
  aes(x = Year, y = Max.biomass)
) +
  
  geom_line(
    color = "#238B45",
    linewidth = 1.2
  ) +
  
  geom_point(
    color = "#238B45",
    size = 3
  ) +
  
  scale_x_continuous(
    breaks = year_breaks,
    limits = c(1, n_years)
  ) +
  
  scale_y_continuous(
    labels = label_number(
      scale = 1e-6,
      suffix = " M",
      accuracy = 1
    )
  ) +
  
  labs(
    title = "Evolution de la biomasse maximale disponible",
    subtitle = "Maximum annuel de biomasse fraîche disponible",
    x = "Année de simulation",
    y = "Biomasse disponible (millions de g)"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold", size = 15),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p1


# ============================================================
# FIGURE 2 : BIOMASSE MAXIMALE, MOYENNE ET MINIMALE
# ============================================================

biomass_stats <- data_annual %>%
  group_by(Year) %>%
  summarise(
    Maximum = safe_max(totalAvailableFreshBiomass),
    Moyenne = safe_mean(totalAvailableFreshBiomass),
    Minimum = safe_min(totalAvailableFreshBiomass),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = -Year,
    names_to = "Indicateur",
    values_to = "Biomass"
  )

p2 <- ggplot(
  biomass_stats,
  aes(
    x = Year,
    y = Biomass / 1e6,
    color = Indicateur,
    group = Indicateur
  )
) +
  
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  scale_color_manual(
    values = c(
      "Maximum" = "#238B45",
      "Moyenne" = "#E69F00",
      "Minimum" = "#D73027"
    )
  ) +
  
  labs(
    title = "Evolution annuelle de la biomasse disponible",
    x = "Année de simulation",
    y = "Biomasse disponible (millions de g)",
    color = "Statistique"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p2


# ============================================================
# FIGURE 3 : EVOLUTION DE LA POPULATION
# ============================================================

population_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    Total.population = safe_mean(
      numberOfShellfishInFirstPopulation
    ),
    
    First.cohort = safe_mean(
      numberOfShellfishInFirstCohort
    ),
    
    Number.cohorts = safe_mean(
      averageNumberOfCohorts
    ),
    
    .groups = "drop"
  )


# Population totale

p3a <- ggplot(
  population_annual,
  aes(x = Year, y = Total.population / 1e6)
) +
  
  geom_line(color = "#2166AC", linewidth = 1.2) +
  geom_point(color = "#2166AC", size = 3) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Population totale",
    x = "Année",
    y = "Nombre d'individus (millions)"
  ) +
  
  theme_minimal(base_size = 12)


# Première cohorte

p3b <- ggplot(
  population_annual,
  aes(x = Year, y = First.cohort)
) +
  
  geom_line(color = "#762A83", linewidth = 1.2) +
  geom_point(color = "#762A83", size = 3) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Population de la première cohorte",
    x = "Année",
    y = "Nombre d'individus"
  ) +
  
  theme_minimal(base_size = 12)


# Nombre moyen de cohortes

p3c <- ggplot(
  population_annual,
  aes(x = Year, y = Number.cohorts)
) +
  
  geom_line(color = "#D95F02", linewidth = 1.2) +
  geom_point(color = "#D95F02", size = 3) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Nombre moyen de cohortes",
    x = "Année",
    y = "Nombre de cohortes"
  ) +
  
  theme_minimal(base_size = 12)


# Assemblage

p3a / p3b / p3c


# ============================================================
# FIGURE 4 : DENSITE DE COQUILLAGES PAR SARE
# ============================================================

density_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    Sare1 = safe_mean(shellfishDensitySare1),
    
    Sare2 = safe_mean(shellfishDensitySare2),
    
    Sare3 = safe_mean(shellfishDensitySare3),
    
    .groups = "drop"
    
  ) %>%
  
  pivot_longer(
    cols = starts_with("Sare"),
    names_to = "Sare",
    values_to = "Density"
  )


p4 <- ggplot(
  density_annual,
  aes(
    x = Year,
    y = Density,
    color = Sare,
    group = Sare
  )
) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  scale_color_manual(
    values = c(
      "Sare1" = "#1B9E77",
      "Sare2" = "#D95F02",
      "Sare3" = "#7570B3"
    ),
    
    labels = c(
      "Sare1" = "Sare 1",
      "Sare2" = "Sare 2",
      "Sare3" = "Sare 3"
    )
  ) +
  
  labs(
    title = "Evolution de la densité de coquillages",
    x = "Année de simulation",
    y = "Densité (individus/m²)",
    color = "Zone"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p4


# ============================================================
# FIGURE 5 : PRESSION DE PECHE
# ============================================================

fishing_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    Total.extracted = safe_sum(
      numberOfExtractedShellfish
    ),
    
    Average.fishers = safe_mean(
      numberOfFishers
    ),
    
    .groups = "drop"
  )


# Nombre annuel de coquillages extraits

p5a <- ggplot(
  fishing_annual,
  aes(x = Year, y = Total.extracted / 1e6)
) +
  
  geom_line(color = "#D73027", linewidth = 1.2) +
  geom_point(color = "#D73027", size = 3) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Quantité annuelle de coquillages extraits",
    x = "Année",
    y = "Coquillages extraits (millions)"
  ) +
  
  theme_minimal(base_size = 12)


# Nombre moyen de pêcheurs

p5b <- ggplot(
  fishing_annual,
  aes(x = Year, y = Average.fishers)
) +
  
  geom_line(color = "#2166AC", linewidth = 1.2) +
  geom_point(color = "#2166AC", size = 3) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Evolution du nombre de pêcheurs",
    x = "Année",
    y = "Nombre moyen de pêcheurs"
  ) +
  
  theme_minimal(base_size = 12)


p5a / p5b


# ============================================================
# FIGURE 6 : EVOLUTION DES REVENUS JOURNALIERS
# ============================================================

economic_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    Mean.earnings = safe_mean(
      averageDailyEarningsOfCurrentTimeStep
    ),
    
    Max.earnings = safe_max(
      averageDailyEarningsOfCurrentTimeStep
    ),
    
    Min.earnings = safe_min(
      averageDailyEarningsOfCurrentTimeStep
    ),
    
    .groups = "drop"
    
  ) %>%
  
  pivot_longer(
    cols = -Year,
    names_to = "Indicator",
    values_to = "Earnings"
  )


p6 <- ggplot(
  economic_annual,
  aes(
    x = Year,
    y = Earnings,
    color = Indicator,
    group = Indicator
  )
) +
  
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  scale_color_manual(
    values = c(
      "Mean.earnings" = "#2166AC",
      "Max.earnings" = "#1B9E77",
      "Min.earnings" = "#D95F02"
    ),
    
    labels = c(
      "Mean.earnings" = "Revenu moyen annuel",
      "Max.earnings" = "Revenu journalier maximal",
      "Min.earnings" = "Revenu journalier minimal"
    )
  ) +
  
  labs(
    title = "Evolution des revenus journaliers des pêcheurs",
    subtitle = "Statistiques calculées indépendamment pour chaque année",
    x = "Année de simulation",
    y = "Revenu journalier moyen (par pêcheur)",
    color = "Indicateur"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p6


# ============================================================
# FIGURE 7 : BIOMASSE EXTRAITE
# ============================================================

extraction_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    Total.extraction = safe_sum(
      freshBiomassOfExtractedShellfish
    ),
    
    Mean.extraction = safe_mean(
      freshBiomassOfExtractedShellfish
    ),
    
    .groups = "drop"
  )


p7 <- ggplot(
  extraction_annual,
  aes(x = Year, y = Total.extraction / 1e6)
) +
  
  geom_line(color = "#A6761D", linewidth = 1.2) +
  geom_point(color = "#A6761D", size = 3) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Biomasse totale extraite par année",
    x = "Année de simulation",
    y = "Biomasse extraite (millions de g)"
  ) +
  
  theme_minimal(base_size = 13)

p7


# ============================================================
# FIGURE 8 : TAILLE DES INDIVIDUS
# ============================================================

size_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    Mean.size = safe_mean(
      sizeOfShellfishInFirstCohort
    ),
    
    Min.size = safe_min(
      sizeOfShellfishInFirstCohort
    ),
    
    Max.size = safe_max(
      sizeOfShellfishInFirstCohort
    ),
    
    .groups = "drop"
  )


p8 <- ggplot(
  size_annual,
  aes(x = Year, y = Mean.size)
) +
  
  geom_ribbon(
    aes(ymin = Min.size, ymax = Max.size),
    fill = "#74ADD1",
    alpha = 0.3
  ) +
  
  geom_line(
    color = "#2166AC",
    linewidth = 1.2
  ) +
  
  geom_point(
    color = "#2166AC",
    size = 3
  ) +
  
  scale_x_continuous(breaks = year_breaks) +
  
  labs(
    title = "Evolution de la taille des individus",
    subtitle = "La zone ombrée représente l'étendue annuelle",
    x = "Année de simulation",
    y = "Taille (mm)"
  ) +
  
  theme_minimal(base_size = 13)

p8


# ============================================================
# 9. TABLEAU DE BORD ECOLOGIQUE
# ============================================================

dashboard_ecological <-
  (p1 | p2) /
  (p3a | p3b) /
  (p4 | p8)

dashboard_ecological


# ============================================================
# 10. TABLEAU DE BORD ECONOMIQUE ET PECHE
# ============================================================

dashboard_economic <-
  (p5a | p5b) /
  (p6 | p7)

dashboard_economic


#############################################################################
#
#                         ILLUSTRATED INDICATORS
#
#############################################################################


# ============================================================
# 11. INDICATEURS ANNUELS PAR PECHEUSE
# ============================================================

indicators_annual <- data_annual %>%
  group_by(Year) %>%
  summarise(
    
    # Quantité annuelle de coquillages extraits
    
    Total.shellfish = safe_sum(
      numberOfExtractedShellfish
    ),
    
    # Nombre moyen de pêcheurs
    
    Average.fishers = safe_mean(
      numberOfFishers
    ),
    
    # Nombre de coquillages extraits par pêcheur
    
    Shellfish.per.fisher = ifelse(
      is.na(Average.fishers) | Average.fishers == 0,
      NA_real_,
      Total.shellfish / Average.fishers
    ),
    
    # Revenu journalier moyen par pêcheur
    
    Daily.earnings.per.fisher = safe_mean(
      averageDailyEarnings
    ),
    
    .groups = "drop"
  )


# Afficher les résultats

print(indicators_annual)


# ============================================================
# 12. FONCTION DE CREATION DES FLECHES ILLUSTREES
# ============================================================

create_visual_arrow <- function(
    data,
    variable,
    image_path,
    title,
    subtitle,
    max_icons = 12
) {
  
  # Vérification du fichier image
  
  if (!file.exists(image_path)) {
    stop(paste("Image introuvable :", image_path))
  }
  
  # Vérification de la variable
  
  if (!variable %in% names(data)) {
    stop(paste("Variable introuvable :", variable))
  }
  
  # Chargement de l'image
  
  img <- png::readPNG(image_path)
  
  # Extraction des valeurs annuelles
  
  values <- data[[variable]]
  
  # Nombre maximal de valeurs
  
  max_value <- if (all(is.na(values))) {
    NA_real_
  } else {
    max(values, na.rm = TRUE)
  }
  
  # Calcul du nombre d'icônes
  
  if (is.na(max_value) || max_value <= 0) {
    
    icon_counts <- rep(0, length(values))
    
  } else {
    
    icon_counts <- round(
      values / max_value * max_icons
    )
    
  }
  
  # Garantir au moins une image pour une valeur positive
  
  icon_counts[
    !is.na(values) & values > 0
  ] <- pmax(
    1,
    icon_counts[!is.na(values) & values > 0]
  )
  
  # Remplacer les valeurs manquantes
  
  icon_counts[is.na(icon_counts)] <- 0
  
  # Nombre d'années
  
  number_years <- nrow(data)
  
  max_year <- max(data$Year, na.rm = TRUE)
  
  # Préparation des données
  
  arrow_data <- data %>%
    mutate(
      Value = values,
      N.icons = icon_counts,
      
      Value.label = ifelse(
        is.na(Value),
        "NA",
        format(
          round(Value),
          big.mark = " ",
          scientific = FALSE
        )
      )
    )
  
  # Création de la flèche
  
  p <- ggplot() +
    
    # Cases annuelles
    
    geom_rect(
      data = arrow_data,
      aes(
        xmin = Year - 0.5,
        xmax = Year + 0.5,
        ymin = 0,
        ymax = 3
      ),
      fill = "#F5F5F5",
      color = "#555555",
      linewidth = 0.8
    ) +
    
    # Numéro de l'année
    
    geom_text(
      data = arrow_data,
      aes(
        x = Year,
        y = 2.65,
        label = Year
      ),
      size = 5,
      fontface = "bold"
    ) +
    
    # Valeur réelle de l'indicateur
    
    geom_text(
      data = arrow_data,
      aes(
        x = Year,
        y = 0.25,
        label = Value.label
      ),
      size = 2.8,
      fontface = "bold"
    ) +
    
    # Pointe de la flèche
    
    geom_polygon(
      data = data.frame(
        x = c(
          max_year + 0.5,
          max_year + 0.7,
          max_year + 0.5
        ),
        
        y = c(0, 1.5, 3)
      ),
      
      aes(x = x, y = y),
      
      fill = "#777777",
      color = "#555555"
    ) +
    
    scale_x_continuous(
      breaks = NULL,
      limits = c(0.5, max_year + 0.7),
      expand = c(0, 0)
    ) +
    
    scale_y_continuous(
      breaks = NULL,
      limits = c(0, 3),
      expand = c(0, 0)
    ) +
    
    labs(
      title = title,
      subtitle = subtitle
    ) +
    
    theme_void() +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        hjust = 0.5
      ),
      
      plot.subtitle = element_text(
        size = 11,
        hjust = 0.5,
        color = "grey40"
      ),
      
      plot.margin = margin(15, 15, 15, 15)
    )
  
  
  # Ajout des images dans chaque case
  
  for (i in seq_len(nrow(arrow_data))) {
    
    n <- arrow_data$N.icons[i]
    
    year <- arrow_data$Year[i]
    
    if (n > 0) {
      
      for (j in seq_len(n)) {
        
        # Disposition :
        # 4 colonnes et 3 lignes maximum
        
        col <- (j - 1) %% 4
        
        row <- (j - 1) %/% 4
        
        x_center <- year - 0.30 + col * 0.20
        
        y_center <- 0.85 + row * 0.48
        
        p <- p + annotation_custom(
          
          grob = rasterGrob(
            img,
            width = unit(1, "npc"),
            height = unit(1, "npc")
          ),
          
          xmin = x_center - 0.085,
          xmax = x_center + 0.085,
          
          ymin = y_center - 0.19,
          ymax = y_center + 0.19
        )
        
      }
    }
  }
  
  return(p)
}


# ============================================================
# 13. FLECHE 1 : COQUILLAGES PECHES PAR PECHEUSE
# ============================================================

p_shellfish <- create_visual_arrow(
  
  data = indicators_annual,
  
  variable = "Shellfish.per.fisher",
  
  image_path = "D:/Mes Donnees/Analyses/R/Codes/Pann sensi analysis/shell.png",
  
  title = "Evolution des quantites de coquillages pechees",
  
  subtitle = "Nombre de coquillages peches par pecheuse et par an",
  
  max_icons = 12
)

# Afficher

p_shellfish


# ============================================================
# 14. FLECHE 2 : REVENUS JOURNALIERS MOYENS
# ============================================================

p_money <- create_visual_arrow(
  
  data = indicators_annual,
  
  variable = "Daily.earnings.per.fisher",
  
  image_path = "D:/Mes Donnees/Analyses/R/Codes/Pann sensi analysis/money.png",
  
  title = "Evolution des revenus des pecheuses",
  
  subtitle = "Revenu journalier moyen par pecheuse et par an",
  
  max_icons = 12
)

# Afficher

p_money


# ============================================================
# 15. FIGURE FINALE : CONDITIONS DES PECHEUSES
# ============================================================

dashboard_fishers <-
  
  p_shellfish /
  
  p_money +
  
  plot_annotation(
    
    title = "Evolution des conditions de vie des pecheuses",
    
    subtitle = "Scenario BAU - Simulation sur 10 ans",
    
    theme = theme(
      
      plot.title = element_text(
        size = 19,
        face = "bold",
        hjust = 0.5
      ),
      
      plot.subtitle = element_text(
        size = 12,
        hjust = 0.5
      )
    )
  )

dashboard_fishers





























































################################################################################
#
#       PAAN ABM - VISUAL INDICATORS FOR A NON-READER AUDIENCE
#
#       Comparison: beginning vs end of simulation
#
################################################################################


# ============================================================
# 0. INITIALISATION
# ============================================================

rm(list = ls())

library(tidyverse)
library(magick)


# ============================================================
# 1. CHEMINS DES FICHIERS
# ============================================================

model_file <- paste0(
  "D:/Cormas/Models/pann-ecological-model/output/BAU_10ans.csv"
)

fishers_file <- paste0(
  "D:/Cormas/Models/pann-ecological-model/output/BAU_10ans_Fisher.csv"
)

image_dir <- paste0(
  "D:/Cormas/Models/pann-ecological-model/images"
)

output_dir <- paste0(
  "D:/Cormas/Models/pann-ecological-model/output/visual_indicators"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2. CHARGEMENT DES IMAGES
# ============================================================

# Fonction permettant de trouver une image
# même si son extension est PNG ou WEBP.

find_image <- function(name) {
  
  extensions <- c(".png", ".webp", ".jpg", ".jpeg")
  
  for (ext in extensions) {
    
    path <- file.path(
      image_dir,
      paste0(name, ext)
    )
    
    if (file.exists(path)) {
      return(path)
    }
  }
  
  stop(paste("Image introuvable :", name))
}


# Chargement des images

money_img <- image_read(
  find_image("money")
)

basket_img <- image_read(
  find_image("basket")
)

landscape_img <- image_read(
  find_image("fishingLandscape")
)

shell_landscape_img <- image_read(
  find_image("shellForFishingLandscape")
)

shellfish_img <- image_read(
  find_image("shellfishHD")
)


# Suppression des éventuelles marges transparentes

money_img <- image_trim(money_img)
basket_img <- image_trim(basket_img)
shell_landscape_img <- image_trim(shell_landscape_img)
shellfish_img <- image_trim(shellfish_img)


# ============================================================
# 3. CHARGEMENT DES DONNEES
# ============================================================

model_data <- read.csv(
  model_file,
  header = TRUE,
  sep = ",",
  dec = ".",
  check.names = FALSE
)

fishers_data <- read.csv(
  fishers_file,
  header = TRUE,
  sep = ",",
  dec = ".",
  check.names = FALSE
)


# ============================================================
# 4. VERIFICATION DES VARIABLES
# ============================================================

model_variables <- c(
  "step",
  "shellfishDensitySare1",
  "shellfishDensitySare2",
  "shellfishDensitySare3",
  "sizeOfShellfishInFirstCohort"
)

fishers_variables <- c(
  "step",
  "averageEarnings",
  "basketsPerHour"
)

missing_model <- setdiff(
  model_variables,
  names(model_data)
)

missing_fishers <- setdiff(
  fishers_variables,
  names(fishers_data)
)

if (length(missing_model) > 0) {
  
  stop(
    paste(
      "Variables absentes du fichier modèle :",
      paste(missing_model, collapse = ", ")
    )
  )
}

if (length(missing_fishers) > 0) {
  
  stop(
    paste(
      "Variables absentes du fichier pêcheurs :",
      paste(missing_fishers, collapse = ", ")
    )
  )
}


# ============================================================
# 5. DEFINITION DU DEBUT ET DE LA FIN DE SIMULATION
# ============================================================

# On utilise les 365 premiers et les 365 derniers jours.

max_step <- max(
  c(model_data$step, fishers_data$step),
  na.rm = TRUE
)

first_start <- 0
first_end <- 364

last_start <- max(0, max_step - 364)
last_end <- max_step


# Fonction de sélection des périodes

select_period <- function(data, period) {
  
  if (period == "beginning") {
    
    data %>%
      filter(
        step >= first_start,
        step <= first_end
      )
    
  } else {
    
    data %>%
      filter(
        step >= last_start,
        step <= last_end
      )
  }
}


# ============================================================
# 6. CALCUL DES INDICATEURS
# ============================================================


# ------------------------------------------------------------
# INDICATEUR 1 : GAINS INDIVIDUELS MOYENS
# ------------------------------------------------------------

calculate_earnings <- function(period) {
  
  select_period(
    fishers_data,
    period
  ) %>%
    
    summarise(
      Value = mean(
        averageEarnings,
        na.rm = TRUE
      )
    ) %>%
    
    pull(Value)
}


earnings_beginning <- calculate_earnings("beginning")

earnings_end <- calculate_earnings("end")


# ------------------------------------------------------------
# INDICATEUR 2 : QUANTITE PECHEE
# ------------------------------------------------------------

# 1 heure = basketsPerHour paniers
# 4 heures = basketsPerHour * 4 paniers par jour

calculate_baskets <- function(period) {
  
  select_period(
    fishers_data,
    period
  ) %>%
    
    summarise(
      Value = mean(
        basketsPerHour * 4,
        na.rm = TRUE
      )
    ) %>%
    
    pull(Value)
}


baskets_beginning <- calculate_baskets("beginning")

baskets_end <- calculate_baskets("end")


# ------------------------------------------------------------
# INDICATEUR 3 : DENSITE MEDIANE DE COQUILLAGES
# ------------------------------------------------------------

# Calcul de la médiane des trois zones Sare
# pour chaque observation, puis médiane sur la période.

calculate_density <- function(period) {
  
  select_period(
    model_data,
    period
  ) %>%
    
    mutate(
      
      Daily.median = apply(
        select(
          .,
          shellfishDensitySare1,
          shellfishDensitySare2,
          shellfishDensitySare3
        ),
        1,
        function(x) {
          
          if (all(is.na(x))) {
            NA_real_
          } else {
            median(x, na.rm = TRUE)
          }
          
        }
      )
      
    ) %>%
    
    summarise(
      Value = median(
        Daily.median,
        na.rm = TRUE
      )
    ) %>%
    
    pull(Value)
}


density_beginning <- calculate_density("beginning")

density_end <- calculate_density("end")


# ------------------------------------------------------------
# INDICATEUR 4 : TAILLE MOYENNE DES COQUILLAGES
# ------------------------------------------------------------

calculate_size <- function(period) {
  
  select_period(
    model_data,
    period
  ) %>%
    
    summarise(
      Value = mean(
        sizeOfShellfishInFirstCohort,
        na.rm = TRUE
      )
    ) %>%
    
    pull(Value)
}


size_beginning <- calculate_size("beginning")

size_end <- calculate_size("end")


# ============================================================
# 7. RECAPITULATIF DES RESULTATS
# ============================================================

results <- tibble(
  
  Indicator = c(
    "Individual earnings",
    "Baskets per day",
    "Shellfish density",
    "Shellfish size"
  ),
  
  Beginning = c(
    earnings_beginning,
    baskets_beginning,
    density_beginning,
    size_beginning
  ),
  
  End = c(
    earnings_end,
    baskets_end,
    density_end,
    size_end
  )
  
)

print(results)


# ============================================================
# 8. FONCTION DE CREATION DES FLECHES
# ============================================================

create_arrow <- function(
    beginning,
    ending,
    width = 300,
    height = 260
) {
  
  # Vérification des valeurs
  
  if (
    !is.finite(beginning) ||
    !is.finite(ending)
  ) {
    stop("Impossible de créer la flèche : valeur manquante.")
  }
  
  # Détermination du sens
  
  if (ending > beginning) {
    
    direction <- "up"
    symbol <- "+"
    
  } else if (ending < beginning) {
    
    direction <- "down"
    symbol <- "-"
    
  } else {
    
    direction <- "right"
    symbol <- "="
    
  }
  
  
  # Création de la flèche en SVG
  
  if (direction == "up") {
    
    arrow_path <- paste0(
      '<path d="M150 225 L150 75
       M90 135 L150 75 L210 135"
       stroke="#9560C5"
       stroke-width="24"
       stroke-linecap="round"
       stroke-linejoin="round"
       fill="none"/>'
    )
    
  } else if (direction == "down") {
    
    arrow_path <- paste0(
      '<path d="M150 35 L150 185
       M90 125 L150 185 L210 125"
       stroke="#9560C5"
       stroke-width="24"
       stroke-linecap="round"
       stroke-linejoin="round"
       fill="none"/>'
    )
    
  } else {
    
    arrow_path <- paste0(
      '<path d="M40 130 L250 130
       M190 70 L250 130 L190 190"
       stroke="#9560C5"
       stroke-width="24"
       stroke-linecap="round"
       stroke-linejoin="round"
       fill="none"/>'
    )
    
  }
  
  
  svg <- paste0(
    
    '<svg width="300" height="260"
      xmlns="http://www.w3.org/2000/svg">',
    
    arrow_path,
    
    '<circle cx="150" cy="130" r="42"
      fill="#9560C5" stroke="white" stroke-width="6"/>',
    
    '<text x="150" y="146"
      text-anchor="middle"
      font-family="Arial"
      font-size="52"
      font-weight="bold"
      fill="white">',
    
    symbol,
    
    '</text>',
    
    '</svg>'
  )
  
  
  image_read_svg(
    svg,
    width = width,
    height = height
  )
  
}


# ============================================================
# 9. FONCTION POUR AJOUTER UN TEXTE
# ============================================================

add_text <- function(
    img,
    text,
    size = 45,
    color = "#444444",
    gravity = "north",
    location = "+0+20"
) {
  
  image_annotate(
    img,
    text = text,
    size = size,
    color = color,
    gravity = gravity,
    location = location,
    font = "Arial"
  )
  
}


# ============================================================
# 10. FONCTION POUR CREER UNE CASE COMPARATIVE
# ============================================================

create_comparison_panel <- function(
    title,
    beginning_img,
    end_img,
    beginning,
    ending
) {
  
  # Fond blanc
  
  canvas <- image_blank(
    width = 1800,
    height = 760,
    color = "#FFFFFF"
  )
  
  
  # Titre
  
  canvas <- add_text(
    canvas,
    title,
    size = 55,
    color = "#444444",
    location = "+0+30"
  )
  
  
  # Labels début et fin
  
  canvas <- add_text(
    canvas,
    "DEBUT",
    size = 38,
    color = "#777777",
    gravity = "northwest",
    location = "+260+135"
  )
  
  canvas <- add_text(
    canvas,
    "FIN",
    size = 38,
    color = "#777777",
    gravity = "northeast",
    location = "+260+135"
  )
  
  
  # Placement des images
  
  canvas <- image_composite(
    canvas,
    beginning_img,
    operator = "over",
    gravity = "northwest",
    offset = "+100+190"
  )
  
  canvas <- image_composite(
    canvas,
    end_img,
    operator = "over",
    gravity = "northeast",
    offset = "+100+190"
  )
  
  
  # Flèche
  
  arrow <- create_arrow(
    beginning,
    ending
  )
  
  canvas <- image_composite(
    canvas,
    arrow,
    operator = "over",
    gravity = "center"
  )
  
  
  canvas
  
}


# ============================================================
# 11. INDICATEUR 1 : ARGENT GAGNE
# ============================================================

# Taille proportionnelle aux gains.
# Une valeur plus élevée donne une image plus grande.

library(rsvg)

money_max <- max(
  earnings_beginning,
  earnings_end,
  na.rm = TRUE
)

money_min_size <- 180
money_max_size <- 430


money_beginning_size <- if (money_max > 0) {
  
  max(
    money_min_size,
    money_max_size * earnings_beginning / money_max
  )
  
} else {
  
  money_min_size
  
}


money_end_size <- if (money_max > 0) {
  
  max(
    money_min_size,
    money_max_size * earnings_end / money_max
  )
  
} else {
  
  money_min_size
  
}


money_beginning_img <- image_resize(
  money_img,
  paste0(
    round(money_beginning_size),
    "x",
    round(money_beginning_size)
  )
)

money_end_img <- image_resize(
  money_img,
  paste0(
    round(money_end_size),
    "x",
    round(money_end_size)
  )
)


p_money <- create_comparison_panel(
  
  title = "ARGENT GAGNE",
  
  beginning_img = money_beginning_img,
  
  end_img = money_end_img,
  
  beginning = earnings_beginning,
  
  ending = earnings_end
  
)


# ============================================================
# 12. INDICATEUR 2 : QUANTITE PECHEE
# ============================================================

# Création d'une illustration avec un panier par unité.
# La partie supérieure de l'image est utilisée pour un demi-panier.

create_basket_group <- function(
    number_baskets,
    max_display = 35
) {
  
  # Nombre de paniers entiers
  
  full_baskets <- floor(
    max(0, number_baskets)
  )
  
  # Présence éventuelle d'un demi-panier
  
  half_basket <- (
    number_baskets - full_baskets
  ) >= 0.5
  
  
  # Limiter le nombre d'images affichées
  # pour conserver une bonne lisibilité.
  
  if (full_baskets + as.integer(half_basket) > max_display) {
    
    warning(
      "Le nombre de paniers est supérieur à la limite visuelle."
    )
    
    scale_factor <- max_display /
      (full_baskets + as.integer(half_basket))
    
    full_baskets <- floor(
      full_baskets * scale_factor
    )
    
    half_basket <- FALSE
    
  }
  
  
  icon_width <- 95
  icon_height <- 78
  
  basket_small <- image_resize(
    basket_img,
    paste0(icon_width, "x", icon_height, "!")
  )
  
  
  # Fond transparent
  
  group <- image_blank(
    width = 480,
    height = 400,
    color = "none"
  )
  
  
  # Placement des paniers entiers
  
  for (i in seq_len(full_baskets)) {
    
    col <- (i - 1) %% 4
    
    row <- (i - 1) %/% 4
    
    x <- 15 + col * 115
    
    y <- 15 + row * 95
    
    group <- image_composite(
      group,
      basket_small,
      operator = "over",
      offset = paste0("+", x, "+", y)
    )
    
  }
  
  
  # Ajout d'un demi-panier si nécessaire
  
  if (half_basket) {
    
    # On coupe l'image horizontalement :
    # seule la moitié supérieure est conservée.
    
    half_img <- image_crop(
      basket_small,
      geometry = paste0(
        icon_width,
        "x",
        floor(icon_height / 2),
        "+0+0"
      )
    )
    
    i <- full_baskets
    
    col <- i %% 4
    
    row <- i %/% 4
    
    x <- 15 + col * 115
    
    y <- 15 + row * 95
    
    group <- image_composite(
      group,
      half_img,
      operator = "over",
      offset = paste0("+", x, "+", y)
    )
    
  }
  
  
  group
  
}


basket_beginning_img <- create_basket_group(
  baskets_beginning
)

basket_end_img <- create_basket_group(
  baskets_end
)


p_baskets <- create_comparison_panel(
  
  title = "QUANTITE PECHEE",
  
  beginning_img = basket_beginning_img,
  
  end_img = basket_end_img,
  
  beginning = baskets_beginning,
  
  ending = baskets_end
  
)


# ============================================================
# 13. INDICATEUR 3 : DENSITE DE COQUILLAGES
# ============================================================

# On utilise toujours le même paysage.
# Le nombre de coquillages est proportionnel à la densité.

create_fishing_landscape <- function(
    density,
    max_shells = 20,
    maximum_density
) {
  
  # Calcul du nombre d'illustrations
  
  if (
    is.na(density) ||
    !is.finite(density) ||
    density <= 0 ||
    maximum_density <= 0
  ) {
    
    number_shells <- 0
    
  } else {
    
    number_shells <- round(
      density / maximum_density * max_shells
    )
    
    number_shells <- max(
      1,
      min(max_shells, number_shells)
    )
    
  }
  
  
  # Mise à l'échelle du paysage
  
  landscape <- image_resize(
    landscape_img,
    "480x240!"
  )
  
  
  # Redimensionnement des coquillages
  
  shell_small <- image_resize(
    shell_landscape_img,
    "48x33!"
  )
  
  
  # Positionnement des coquillages
  # dans le tiers inférieur du paysage.
  
  if (number_shells > 0) {
    
    for (i in seq_len(number_shells)) {
      
      x <- 10 + (
        (i - 1) %% 10
      ) * 46
      
      y <- 155 + (
        (i - 1) %/% 10
      ) * 32
      
      landscape <- image_composite(
        landscape,
        shell_small,
        operator = "over",
        offset = paste0("+", x, "+", y)
      )
      
    }
    
  }
  
  landscape
  
}


maximum_density <- max(
  density_beginning,
  density_end,
  na.rm = TRUE
)

landscape_beginning_img <- create_fishing_landscape(
  density_beginning,
  maximum_density = maximum_density
)

landscape_end_img <- create_fishing_landscape(
  density_end,
  maximum_density = maximum_density
)


p_density <- create_comparison_panel(
  
  title = "COQUILLAGES DANS LE MILIEU",
  
  beginning_img = landscape_beginning_img,
  
  end_img = landscape_end_img,
  
  beginning = density_beginning,
  
  ending = density_end
  
)


# ============================================================
# 14. INDICATEUR 4 : TAILLE DES COQUILLAGES
# ============================================================

# La taille de l'image suit la taille moyenne réelle.

shell_max <- max(
  size_beginning,
  size_end,
  na.rm = TRUE
)

shell_min_size <- 150
shell_max_size <- 430


shell_beginning_size <- if (shell_max > 0) {
  
  max(
    shell_min_size,
    shell_max_size * size_beginning / shell_max
  )
  
} else {
  
  shell_min_size
  
}


shell_end_size <- if (shell_max > 0) {
  
  max(
    shell_min_size,
    shell_max_size * size_end / shell_max
  )
  
} else {
  
  shell_min_size
  
}


shell_beginning_img <- image_resize(
  shellfish_img,
  paste0(
    round(shell_beginning_size),
    "x",
    round(shell_beginning_size)
  )
)

shell_end_img <- image_resize(
  shellfish_img,
  paste0(
    round(shell_end_size),
    "x",
    round(shell_end_size)
  )
)


p_size <- create_comparison_panel(
  
  title = "TAILLE DES COQUILLAGES",
  
  beginning_img = shell_beginning_img,
  
  end_img = shell_end_img,
  
  beginning = size_beginning,
  
  ending = size_end
  
)


# ============================================================
# 15. CREATION DE L'INFOGRAPHIE COMPLETE
# ============================================================

# Les quatre indicateurs sont empilés verticalement.

dashboard <- image_append(
  c(
    p_money,
    p_baskets,
    p_density,
    p_size
  ),
  stack = TRUE
)


# ============================================================
# 16. EXPORTATION
# ============================================================

image_write(
  dashboard,
  path = file.path(
    output_dir,
    "BAU_visual_indicators.png"
  ),
  format = "png"
)


# Export individuel des quatre indicateurs

image_write(
  p_money,
  file.path(output_dir, "01_money.png")
)

image_write(
  p_baskets,
  file.path(output_dir, "02_baskets.png")
)

image_write(
  p_density,
  file.path(output_dir, "03_shellfish_density.png")
)

image_write(
  p_size,
  file.path(output_dir, "04_shellfish_size.png")
)


# ============================================================
# 17. AFFICHAGE
# ============================================================

print(dashboard)

cat(
  "\nInfographie créée avec succès !\n",
  "Dossier :", output_dir,
  "\n"
)






























































################################################################################
#
#       PAAN ABM - TEMPORAL EVOLUTION OF ECOLOGICAL AND ECONOMIC INDICATORS
#
#       Scenario: Mbissa
#
################################################################################


# ============================================================
# 0. INITIALISATION
# ============================================================

rm(list = ls())

library(tidyverse)
library(scales)
library(patchwork)
library(janitor)


# ============================================================
# 1. CHEMINS DES FICHIERS
# ============================================================

data_dir <- "D:/Cormas/Models/pann-ecological-model/output"

fisher_file <- file.path(
  data_dir,
  "fisher_numberOfFishingDaysPerMbissa_6.csv"
)

model_file <- file.path(
  data_dir,
  "model_numberOfFishingDaysPerMbissa_6.csv"
)

output_dir <- file.path(
  data_dir,
  "Mbissa_temporal_analysis"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2. CHARGEMENT DES DONNEES
# ============================================================

fisher_data <- read.csv(
  fisher_file,
  header = TRUE,
  sep = ",",
  dec = ".",
  check.names = FALSE
)

model_data <- read.csv(
  model_file,
  header = TRUE,
  sep = ",",
  dec = ".",
  check.names = FALSE
)


# Vérification des données

glimpse(fisher_data)

glimpse(model_data)

head(fisher_data)

head(model_data)


# ============================================================
# 3. VERIFICATION DES VARIABLES
# ============================================================

required_fisher <- c(
  "step",
  "id",
  "place",
  "earnings",
  "basketsPerHour"
)

required_model <- c(
  "step",
  "totalAvailableFreshBiomass",
  "sizeOfShellfishInFirstCohort"
)

missing_fisher <- setdiff(
  required_fisher,
  names(fisher_data)
)

missing_model <- setdiff(
  required_model,
  names(model_data)
)

if (length(missing_fisher) > 0) {
  
  stop(
    paste(
      "Variables absentes du fichier Fisher :",
      paste(missing_fisher, collapse = ", ")
    )
  )
}

if (length(missing_model) > 0) {
  
  stop(
    paste(
      "Variables absentes du fichier Model :",
      paste(missing_model, collapse = ", ")
    )
  )
}


# ============================================================
# 4. PREPARATION DES DONNEES
# ============================================================

# Conversion des variables numériques

fisher_data <- fisher_data %>%
  mutate(
    step = as.numeric(step),
    earnings = as.numeric(earnings),
    basketsPerHour = as.numeric(basketsPerHour),
    id = as.character(id),
    
    place_clean = str_to_lower(
      str_trim(as.character(place))
    )
  )

model_data <- model_data %>%
  mutate(
    step = as.numeric(step),
    totalAvailableFreshBiomass = as.numeric(
      totalAvailableFreshBiomass
    ),
    sizeOfShellfishInFirstCohort = as.numeric(
      sizeOfShellfishInFirstCohort
    )
  )


# Vérification des lieux présents dans les données

cat("\nLieux identifiés dans le fichier Fisher :\n")

print(
  sort(unique(fisher_data$place))
)


# ============================================================
# 5. IDENTIFICATION DES ZONES DE PECHE
# ============================================================

# On identifie les mudflats à partir du nom des lieux.
# Les valeurs correspondant au village sont exclues.

fisher_data <- fisher_data %>%
  mutate(
    Is.fishing = str_detect(
      place_clean,
      regex(
        "mudflat|sare|p[eê]che",
        ignore_case = TRUE
      )
    )
  )


# Vérification

cat("\nNombre de lignes correspondant à la pêche :\n")

print(
  sum(fisher_data$Is.fishing, na.rm = TRUE)
)

if (sum(fisher_data$Is.fishing, na.rm = TRUE) == 0) {
  
  stop(
    paste(
      "Aucune zone de pêche identifiée.",
      "Vérifie les valeurs de la variable place."
    )
  )
}


# ============================================================
# 6. INDICATEUR 1 : NOMBRE DE PECHEUSES
# ============================================================

# Nombre total de pêcheuses présentes dans la simulation
# à chaque pas de temps.
#
# On compte les identifiants distincts, y compris les
# pêcheuses présentes au village.

fishers_annual <- fisher_data %>%
  group_by(step) %>%
  summarise(
    
    Number.of.fishers = n_distinct(id),
    
    Number.of.active.fishers = n_distinct(
      id[Is.fishing]
    ),
    
    .groups = "drop"
  )


# ============================================================
# 7. INDICATEUR 2 : STOCK DE COQUILLAGES DISPONIBLE
# ============================================================

biomass_temporal <- model_data %>%
  group_by(step) %>%
  summarise(
    
    Available.biomass = if (
      all(is.na(totalAvailableFreshBiomass))
    ) {
      NA_real_
    } else {
      mean(
        totalAvailableFreshBiomass,
        na.rm = TRUE
      )
    },
    
    .groups = "drop"
  )


# ============================================================
# 8. INDICATEUR 3 : QUANTITE PECHEE EN BASSINES
# ============================================================

# Les pêcheuses travaillent 4 heures par jour.
#
# Nombre de bassines = basketsPerHour * 4
#
# On additionne les quantités de toutes les pêcheuses
# présentes sur les zones de pêche.

baskets_temporal <- fisher_data %>%
  
  filter(Is.fishing) %>%
  
  mutate(
    Baskets.per.day = basketsPerHour * 4
  ) %>%
  
  group_by(step) %>%
  
  summarise(
    
    Total.baskets = if (
      all(is.na(Baskets.per.day))
    ) {
      NA_real_
    } else {
      sum(
        Baskets.per.day,
        na.rm = TRUE
      )
    },
    
    Number.of.fishers.fishing = n_distinct(id),
    
    .groups = "drop"
  )


# ============================================================
# 9. INDICATEUR 4 : TAILLE MEDIANE DES COQUILLAGES
# ============================================================

# ATTENTION :
# La variable disponible est sizeOfShellfishInFirstCohort.
# Elle ne représente pas la distribution de taille de tous
# les coquillages disponibles.
#
# On conserve donc sa valeur à chaque pas de temps.

size_temporal <- model_data %>%
  group_by(step) %>%
  summarise(
    
    Median.shellfish.size = if (
      all(is.na(sizeOfShellfishInFirstCohort))
    ) {
      NA_real_
    } else {
      median(
        sizeOfShellfishInFirstCohort,
        na.rm = TRUE
      )
    },
    
    .groups = "drop"
  )


# ============================================================
# 10. INDICATEUR 5 : REVENU MEDIAN DES PECHEUSES
# ============================================================

# On utilise earnings, exprimé en FCFA.
#
# La médiane est calculée sur l'ensemble des pêcheuses
# enregistrées à chaque pas de temps.

earnings_temporal <- fisher_data %>%
  group_by(step) %>%
  summarise(
    
    Median.earnings = if (
      all(is.na(earnings))
    ) {
      NA_real_
    } else {
      median(
        earnings,
        na.rm = TRUE
      )
    },
    
    .groups = "drop"
  )


# ============================================================
# 11. FUSION DES INDICATEURS
# ============================================================

# On utilise les pas de temps du modèle comme référence.

indicators_temporal <- model_data %>%
  
  distinct(step) %>%
  
  left_join(
    fishers_annual,
    by = "step"
  ) %>%
  
  left_join(
    biomass_temporal,
    by = "step"
  ) %>%
  
  left_join(
    baskets_temporal,
    by = "step"
  ) %>%
  
  left_join(
    size_temporal,
    by = "step"
  ) %>%
  
  left_join(
    earnings_temporal,
    by = "step"
  ) %>%
  
  arrange(step)


# Vérification des résultats

print(
  head(indicators_temporal, 20)
)

summary(indicators_temporal)



# ============================================================
# 12. PARAMETRES GRAPHIQUES
# ============================================================

# Palette graphique

green <- "#238B45"
blue <- "#2166AC"
orange <- "#E69F00"
purple <- "#762A83"
red <- "#D73027"


# Fonction de thème commun

theme_analysis <- function() {
  
  theme_minimal(base_size = 13) +
    
    theme(
      
      plot.title = element_text(
        face = "bold",
        size = 15
      ),
      
      plot.subtitle = element_text(
        color = "grey40",
        size = 10
      ),
      
      axis.title = element_text(
        face = "bold"
      ),
      
      panel.grid.minor = element_blank(),
      
      panel.grid.major = element_line(
        color = "grey90"
      )
      
    )
}


# Axe temporel commun

step_breaks <- pretty(
  indicators_temporal$step,
  n = 10
)


# ============================================================
# FIGURE 1 : NOMBRE DE PECHEUSES
# ============================================================

p1 <- ggplot(
  indicators_temporal,
  aes(
    x = step,
    y = Number.of.fishers
  )
) +
  
  geom_line(
    color = purple,
    linewidth = 1.1
  ) +
  
  geom_point(
    color = purple,
    size = 1.5
  ) +
  
  scale_x_continuous(
    breaks = step_breaks
  ) +
  
  scale_y_continuous(
    labels = label_number(
      accuracy = 1,
      big.mark = " "
    )
  ) +
  
  labs(
    
    title = "Evolution du nombre de pêcheuses",
    
    subtitle = "Nombre total de pêcheuses présentes dans la simulation",
    
    x = "Pas de temps",
    
    y = "Nombre de pêcheuses"
    
  ) +
  
  theme_analysis()


p1


# ============================================================
# FIGURE 2 : STOCK DE COQUILLAGES DISPONIBLE
# ============================================================

p2 <- ggplot(
  indicators_temporal,
  aes(
    x = step,
    y = Available.biomass
  )
) +
  
  geom_line(
    color = green,
    linewidth = 1.1
  ) +
  
  geom_point(
    color = green,
    size = 1.5
  ) +
  
  scale_x_continuous(
    breaks = step_breaks
  ) +
  
  scale_y_continuous(
    labels = label_number(
      big.mark = " ",
      accuracy = 1
    )
  ) +
  
  labs(
    
    title = "Evolution du stock de coquillages disponible",
    
    subtitle = "Biomasse fraîche totale disponible dans le milieu",
    
    x = "Pas de temps",
    
    y = "Biomasse disponible (unité du modèle)"
    
  ) +
  
  theme_analysis()


p2


# ============================================================
# FIGURE 3 : QUANTITE PECHEE EN BASSINES
# ============================================================

p3 <- ggplot(
  indicators_temporal,
  aes(
    x = step,
    y = Total.baskets
  )
) +
  
  geom_line(
    color = orange,
    linewidth = 1.1
  ) +
  
  geom_area(
    fill = orange,
    alpha = 0.18
  ) +
  
  geom_point(
    color = orange,
    size = 1.5
  ) +
  
  scale_x_continuous(
    breaks = step_breaks
  ) +
  
  scale_y_continuous(
    labels = label_number(
      big.mark = " ",
      accuracy = 1
    )
  ) +
  
  labs(
    
    title = "Evolution des quantités pêchées",
    
    subtitle = "Nombre total de bassines pêchées par jour",
    
    x = "Pas de temps",
    
    y = "Nombre de bassines"
    
  ) +
  
  theme_analysis()


p3


# ============================================================
# FIGURE 4 : TAILLE DES COQUILLAGES
# ============================================================

# à faire

# ============================================================
# FIGURE 5 : REVENU MEDIAN DES PECHEUSES
# ============================================================

p5 <- ggplot(
  indicators_temporal,
  aes(
    x = step,
    y = Median.earnings
  )
) +
  
  geom_line(
    color = red,
    linewidth = 1.1
  ) +
  
  geom_area(
    fill = red,
    alpha = 0.15
  ) +
  
  geom_point(
    color = red,
    size = 1.5
  ) +
  
  scale_x_continuous(
    breaks = step_breaks
  ) +
  
  scale_y_continuous(
    labels = label_number(
      big.mark = " ",
      accuracy = 1,
      suffix = " FCFA"
    )
  ) +
  
  labs(
    
    title = "Evolution du revenu médian des pêcheuses",
    
    subtitle = "Médiane des revenus individuels à chaque pas de temps",
    
    x = "Pas de temps",
    
    y = "Revenu médian (FCFA)"
    
  ) +
  
  theme_analysis()


p5


# ============================================================
# 13. TABLEAU DE BORD GLOBAL
# ============================================================

dashboard <-
  
  (p1 | p2) /
  
  (p3 | p4) /
  
  p5 +
  
  plot_annotation(
    
    title = "Evolution écologique et socio-économique du système",
    
    subtitle = "Scenario Mbissa - Analyse sur toute la durée de simulation",
    
    theme = theme(
      
      plot.title = element_text(
        size = 19,
        face = "bold",
        hjust = 0.5
      ),
      
      plot.subtitle = element_text(
        size = 12,
        hjust = 0.5
      )
      
    )
    
  )


# Affichage

dashboard
