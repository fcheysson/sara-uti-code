current.dir = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(current.dir)

library(tidyverse)
library(ggforce)
library(scales)
library(lubridate)
library(glmtoolbox)
library(corrplot)
library(furrr)

countries = c("benin", "cameroun", "mada", "rca", "senegal", "maroc")
germes = c("Escherichia", "Klebsiella")
antibiotiques.interet = c("BLSE_worst", "BLSE_best")
# -Meropenem (enough data only in Benin)

dir.path = "RESULTATS/BLSE/"
dir.create(dir.path, showWarnings = FALSE)

alpha = .01

output = FALSE

# Import dataset ----------------------------------------------------------

tab = map_dfr(countries, function(pays) {
  
  # Filepath
  data.path = paste0("Partage Bich-tram/", 
                     case_when(
                       pays == "benin" ~ "D01_SARA_BENIN_ECBU_2025-01-21.csv",
                       pays == "cameroun" ~ "D01_SARA_CAMEROUN_ECBU_2025-01-22.csv",
                       pays == "mada" ~ "D01_SARA_MADA_ECBU_2025-01-13.csv",
                       pays == "rca" ~ "D01_SARA_RCA_ECBU_2025-01-22.csv",
                       pays == "senegal" ~ "D01_SARA_SENEGAL_ECBU2_2025-04-01.csv",
                       pays == "maroc" ~ "D03_SARA_MAROC_ECBU_2025-01-22.csv"
                     )
  )
  
  # Variable names
  variables = c("S_PRELDATE", "S_GERME", "S_AGE", "S_AGECAT", "S_SEXE", "S_CONFINEMENT")
  BLSE = "S_BLSE"
  
  # Import dataset
  dta = read_delim(file = data.path, delim = ",") %>% 
    select(any_of(variables), any_of(BLSE)) %>% 
    rename_with(
      ~ stringr::str_replace(.x, "^S_", "") %>% 
        stringi::stri_trans_general(id = "Latin-ASCII") %>% 
        stringr::str_to_title()
    ) %>% 
    rename(Date = "Preldate") %>% 
    mutate(id = row_number(),
           Date = ymd(Date)
    ) %>% 
    filter(!is.na(Age), !(Sexe == "Autre"),
           !Age < 0, !Age > 150, !is.na(Germe)) %>%
    select(id, Date, Germe, Age, Agecat, Sexe, Confinement, everything()) %>% 
    rename(BLSE = Blse) %>% 
    mutate(BLSE_best = if_else(BLSE == "Oui", "R", "S"),
           BLSE_worst = if_else(BLSE == "Non", "S", "R"))
  
  # Dates confinement
  ConfDates = dta %>% 
    group_by(Confinement) %>% 
    summarise(minTime = min(Date)) %>% 
    mutate(Confinement = ifelse(Confinement == "in", "In", Confinement)) %>% 
    spread(Confinement, minTime)
  
  dta = dta %>% 
    mutate(Confinement = case_when(
      Date >= ConfDates$Post ~ 0,
      Date >= ConfDates$In ~ as.numeric(Date - ConfDates$In) / as.numeric(ConfDates$Post - ConfDates$In) - 1,
      .default = -1
    ))
  
  # Mise en forme jeu de données
  dta_long = dta %>% 
    gather("Antibiotique", "Resistance", "BLSE_worst", "BLSE_best") %>% 
    mutate(
      Pays = pays,
      Resistance = case_match(Resistance, "S" ~ 0, "R" ~ 1, .default = NA),
      cosDate = cos(2*pi*as.numeric(Date)/365.25), 
      sinDate = sin(2*pi*as.numeric(Date)/365.25),
      Agecat = Agecat |> as.factor() |> relevel("21-60"),
      Sexe = Sexe |> as.factor() |> relevel("M")
    ) %>% 
    filter(!is.na(Resistance)) %>% 
    arrange(id, Antibiotique) 
  
  return(dta_long %>% filter(Germe %in% germes))
  
})

# BLSE --------------------------------------------------------------------

maxDate = as.Date("2022-01-01")
minDate = as.Date("2010-01-01")
time.diff = as.numeric(maxDate - minDate)

modal = expand_grid(pays = countries, germe = germes, antibiotique = antibiotiques.interet)

ellipsis = pmap_dfr(modal, function(pays, germe, antibiotique) {
  
  cat(pays, germe, antibiotique, sep = ", ")
  cat(": ")
  
  tib = tab %>% 
    filter(Pays == pays, Germe == germe, Antibiotique == antibiotique) %>% 
    mutate(DateNum = as.numeric(Date - maxDate))
  
  ConfDates = tib %>% 
    mutate(Confinement = ifelse(Confinement == -1, "Pré", ifelse(Confinement == 0, "Post", "in"))) %>% 
    group_by(Confinement) %>% 
    summarise(minTime = min(Date)) %>% 
    mutate(Confinement = ifelse(Confinement == "in", "In", Confinement)) %>% 
    spread(Confinement, minTime)
  
  formula.full = Resistance ~ 1 + DateNum + cosDate + sinDate + Sexe + Agecat + Confinement
  model <- glm(formula.full, data = tib, family = binomial)
  coefs = coef(model)
  VCov = vcov(model)[c("(Intercept)", "DateNum", "Confinement"), c("(Intercept)", "DateNum", "Confinement")]
  cat("OK\n")
  
  if (output) {
    file = dir.path %>% paste0(pays, "_", germe, "_", antibiotique, ".txt")
    cat("## RESULTAT DU MODELE LOGISTIQUE\n", file = file)
    capture.output(summary(model), file = file, append = TRUE)
  }
  
  out = tibble(Pays = pays, 
         Germe = germe,
         Antibiotique = antibiotique, 
         Basal = coefs["(Intercept)"],
         Trend = coefs["DateNum"],
         Init = Basal - time.diff * Trend - coefs["Confinement"],
         Basal.Low = Basal - qnorm(1.0 - alpha / 2.0) * sqrt(VCov["(Intercept)", "(Intercept)"]),
         Basal.High = Basal + qnorm(1.0 - alpha / 2.0) * sqrt(VCov["(Intercept)", "(Intercept)"]),
         Trend.Low = Trend - qnorm(1.0 - alpha / 2.0) * sqrt(VCov["DateNum", "DateNum"]),
         Trend.High = Trend + qnorm(1.0 - alpha / 2.0) * sqrt(VCov["DateNum", "DateNum"]),
         Init.Var = as.numeric(t(c(1, -time.diff, -1)) %*% VCov %*% c(1, -time.diff, -1)),
         Init.Low = Init - qnorm(1.0 - alpha / 2.0) * sqrt(Init.Var),
         Init.High = Init + qnorm(1.0 - alpha / 2.0) * sqrt(Init.Var),
         Signif = factor(case_when(Trend.Low <= 0.0 & Trend.High >= 0.0 ~ "Not significant",
                                   Trend.Low > 0.0 ~ "Higher",
                                   Trend.High < 0.0 ~ "Lower"),
                         levels = c("Not significant", "Higher", "Lower")))
  
  if(out$Signif == "Higher") {
 
     # Nice plots for resistance horizon
    newdata = expand_grid(Antibiotique = antibiotique, Sexe = "M", Agecat = "21-60",
                          Date = seq(min(tib$Date), max(tib$Date) + 500*365, by = "year"))  %>% 
      mutate(cosDate = cos(2*pi*as.numeric(Date)/365.25), 
             sinDate = sin(2*pi*as.numeric(Date)/365.25),
             Confinement = case_when(
               Date >= ConfDates$Post ~ 1,
               Date >= ConfDates$In ~ as.numeric(Date - ConfDates$In) / as.numeric(ConfDates$Post - ConfDates$In),
               .default = 0
             ),
             DateNum = as.numeric(Date - maxDate)) %>% 
      bind_cols(predict(model, newdata = ., type = 'link', se.fit = TRUE)) %>% 
      mutate(prob = plogis(fit),
             lo = plogis(fit - 1.96 * se.fit),
             hi = plogis(fit + 1.96 * se.fit))
    
    threshold = .9
    
    horizon = newdata %>% 
      gather(key = "Statistic", value = "Proba", prob:hi) %>% 
      filter(Proba >= threshold) %>% 
      group_by(Antibiotique, Statistic) %>% 
      summarise(Horizon = min(Date)) %>% 
      spread(Statistic, Horizon) %>% 
      ungroup()
    
    out = full_join(out, horizon, by = "Antibiotique")
  }
  
  return(out)
  
})

ellipsis$Pays = ellipsis$Pays %>% str_replace_all(c("benin" = "Benin", "cameroun" = "Cameroon", "mada" = "Madagascar", "rca" = "CAR", "senegal" = "Senegal", "maroc" = "Morocco"))

expit = scales::trans_new("expit",
                          function(x) 1 / (1 + exp(-x)),
                          function(y) log(y / (1 - y)),
                          domain=c(- Inf, Inf)
)

ggplot(ellipsis) +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = Pays)) +
  geom_point(aes(x = Trend, y = Basal, col = Pays, shape = Germe)) +
  geom_text(data = ellipsis, aes(x = Trend, y = Basal, label = Pays), hjust = -0.02, vjust = -0.2) +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform) +
  facet_wrap(~ Antibiotique)

if (output)
  ggsave(filename = paste0(dir.path, "basal_x_tendances_one_interval.png"), width = 1080*3, height = 720*3, units = 'px')

if (output) {
  currentWidth = getOption("width")
  options(width = 1e3)
  sink(dir.path %>% paste0("BASAL_X_TRENDS.txt"))
  cat("## ESTIMATION DU NIVEAU BASAL EN", as.character(minDate), "= Init\n")
  cat("## ESTIMATION DU NIVEAU BASAL EN", as.character(maxDate), "= Basal\n")
  cat("## ESTIMATION DE LA TENDANCE TEMPORELLE = Trend\n")
  cat("## Intervalles de confiance calculés au niveau alpha =", alpha, "\n")
  cat("## Significativité du test sur la tendance temporelle = Signif\n\n")
  ellipsis %>% 
    select(Pays:Init, Basal.Low:Trend.High, Init.Low:Signif) %>% 
    mutate_at(vars(starts_with("Basal")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Init")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Trend")), ~ exp(365.25 * .x)) %>% 
    print(n = Inf, width = Inf)
  sink()
  options(width = currentWidth)
  
  ellipsis %>% 
    select(Pays:Init, Basal.Low:Trend.High, Init.Low:Signif) %>% 
    mutate_at(vars(starts_with("Basal")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Init")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Trend")), ~ exp(365.25 * .x)) %>% 
    write_delim(file = dir.path %>% paste0("BASAL_X_TRENDS_DATA.csv"), delim = ";")
}

# Horizons
threshold = .9

ellipsis %>% 
  mutate(Germe = str_replace_all(Germe, c("Escherichia" = "Escherichia coli", "Klebsiella" = "Klebsiella pneumoniae"))) %>% 
  filter(Antibiotique == "BLSE_best") %>%
  mutate(Antibiotique = "BLSE") %>% 
  ggplot() +
  aes(y = Antibiotique) +
  geom_vline(xintercept = as.Date("2026-01-01"), lty = "dashed", col = "grey40") +
  geom_segment(aes(x = hi, xend = lo, col = prob)) +
  geom_point(aes(x = prob, col = prob)) +
  xlab(paste0("Predicted time that resistance reaches ", 100 * .9, "%")) +
  ylab("Antibiotic") +
  facet_grid(Pays ~ Germe) +
  scale_colour_gradient2(low = "firebrick2", mid = "firebrick4", high = "orange", midpoint = 2050) +
  theme(strip.text.x = element_text(face = "italic"))

if (output)
  ggsave(filename = paste0(dir.path, "horizon_resistance.png"), width = 1080*3, height = 720*3, units = 'px')

if (output) {
  currentWidth = getOption("width")
  options(width = 1e3)
  sink(paste0(dir.path, "horizon_resistance.txt"))
  cat("## ESTIMATION DU DEPASSEMENT DE RESISTANCE AU-DELA DE ", threshold*100, "%\n", sep = "")
  cat("## REFERENCE: Sexe = M, Agecat = 21-60\n")
  cat("## prob [hi-lo] = ESTIMATION [BORNE INF - BORNE SUP]\n")
  cat("## INTERVALLE DE CONFIANCE AU NIVEAU ALPHA = 0.05\n\n")
  ellipsis %>% select(Pays:Antibiotique, prob, hi, lo) %>% print(n = Inf, width = Inf)
  sink()
  options(width = currentWidth)
  
  ellipsis %>% select(Pays:Antibiotique, prob, hi, lo) %>% write_delim(file = paste0(dir.path, "horizon_resistance.csv"), delim = ";")
}
