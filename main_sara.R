current.dir = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(current.dir)

library(tidyverse)
library(ggforce)
library(ggbreak)
library(scales)
library(lubridate)
library(glmtoolbox)
library(corrplot)
library(furrr)

# pays = "benin"
pays = "cameroun"
# pays = "mada"
# pays = "rca"
# pays = "senegal"
# pays = "maroc"
type = "ecbu"
germe = "Escherichia"
# germe = "Klebsiella"

# Run everything for ECBU -------------------------------------------------

# sara.names = expand_grid(pays = "benin", type = c("hemo"), germe = c("Escherichia", "Klebsiella"))
sara.names = expand_grid(pays = c("benin", "cameroun", "mada", "rca", "senegal", "maroc"), type = c("ecbu"), germe = c("Escherichia", "Klebsiella"))

sara = pmap_dfr(sara.names, function(pays, type, germe) {
  
  pays = pays
  type = type
  germe = germe
  
  setwd(current.dir)
  source("code_sara_all_interest.R", local = TRUE)
  setwd(current.dir)
  
  tibble(pays = pays, type = type, germe = germe,
         ellipsis = list(ellipsis),
         horizon = list(horizon),
         estimates = list(summary(model)$coefficients), 
         vcov = list(vcov(model)))
  
})

sara$pays = sara$pays %>% str_replace_all(c("benin" = "Benin", "cameroun" = "Cameroon", "mada" = "Madagascar", "rca" = "CAR", "senegal" = "Senegal", "maroc" = "Morocco"))
save(sara, file = "RESULTATS/sara.RData")

# Nice plots --------------------------------------------------------------

antibiotiques.interet = c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amoxicillin", "Amox.clav.acid")

maxDate = as.Date("2022-01-01")
expit = scales::trans_new("expit",
                          function(x) 1 / (1 + exp(-x)),
                          function(y) log(y / (1 - y)),
                          domain=c(- Inf, Inf)
)
trend.range = sara %>% 
  unnest(ellipsis) %>% 
  {max(.$Trend.High) - min(.$Trend.Low)}

sara %>% 
  unnest(ellipsis) %>% 
  ggplot() +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = Signif)) +
  geom_point(aes(x = Trend, y = Basal, col = Signif)) +
  geom_text(aes(x = Trend, y = Basal, label = Antibiotique), hjust = -0.02, vjust = -0.2) +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform) +
  facet_grid(germe ~ pays)

sara %>% 
  unnest(ellipsis) %>% 
  mutate(Antibiotique = factor(Antibiotique, antibiotiques.interet)) %>% 
  ggplot() +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = pays)) +
  geom_point(aes(x = Trend, y = Basal, col = pays, shape = germe)) +
  geom_text(aes(x = Trend, y = Basal, label = pays), hjust = -0.02, vjust = -0.2) +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform) +
  facet_wrap(~ Antibiotique)

sara %>% 
  unnest(ellipsis) %>% 
  mutate(Antibiotique = factor(Antibiotique, antibiotiques.interet)) %>% 
  mutate(Basal = expit$transform(Basal)) %>% 
  ggplot() +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = pays)) +
  geom_point(aes(x = Trend, y = Basal, col = pays, shape = germe)) +
  geom_point(data = . %>% filter(Signif == "Higher"), aes(x = Trend.High + trend.range / 50, y = Basal), shape = "\u2605") +
  geom_point(data = . %>% filter(Signif == "Lower"), aes(x = Trend.Low - trend.range / 50, y = Basal), shape = "\u2605") +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  facet_wrap(~ Antibiotique, scales = "free_x") +
  scale_color_viridis_d(option = "D", end = .9)

# ggsave(filename = "RESULTATS/basal_x_tendances_per_country.png", width = 1080*3, height = 720*3, units = 'px')

sara %>% 
  unnest(ellipsis) %>% 
  mutate(Antibiotique = factor(Antibiotique, rev(antibiotiques.interet))) %>% 
  ggplot() +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Antibiotique, yend = Antibiotique, col = Signif)) +
  geom_point(aes(x = Trend, y = Antibiotique, col = Signif)) +
  xlab("Trend (Odds Ratio)") +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  facet_grid(germe ~ pays)

# ggsave(filename = "RESULTATS/tendances_per_country.png", width = 1080*3, height = 720*3, units = 'px')

sara %>% 
  unnest(ellipsis) %>% 
  mutate(Antibiotique = factor(Antibiotique, rev(antibiotiques.interet))) %>% 
  mutate_at(vars(starts_with("Basal")), ~ expit$transform(.x)) %>% 
  ggplot() +
  geom_segment(aes(x = Basal.Low, xend = Basal.High, y = Antibiotique, yend = Antibiotique)) +
  geom_point(aes(x = Basal, y = Antibiotique)) +
  xlab(paste0("Resistance on ", maxDate)) +
  facet_grid(germe ~ pays)

sara.signif = sara %>% 
  unnest(ellipsis) %>% 
  select(pays, germe, Antibiotique, Signif) %>% 
  spread(Antibiotique, Signif) %>% 
  gather("Antibiotique", "Signif", Amikacin:Norfloxacin) %>% 
  mutate(germe = str_replace_all(germe, c("Escherichia" = "E. coli", "Klebsiella" = "K. pneumoniae")))
sara.basal = sara %>% 
  unnest(ellipsis) %>% 
  select(pays, germe, Antibiotique, Basal.Low) %>% 
  mutate(Basal.Low = expit$transform(Basal.Low)) %>% 
  spread(Antibiotique, Basal.Low) %>% 
  gather("Antibiotique", "Basal.Low", Amikacin:Norfloxacin) %>% 
  mutate(germe = str_replace_all(germe, c("Escherichia" = "E. coli", "Klebsiella" = "K. pneumoniae")))
sara.cross = full_join(sara.signif, sara.basal, by = c("pays", "germe", "Antibiotique"))

sara.horizon = sara %>% 
  select(-ellipsis) %>% 
  unnest(horizon) %>% 
  mutate(germe = str_replace_all(germe, c("Escherichia" = "E. coli", "Klebsiella" = "K. pneumoniae"))) %>% 
  full_join(sara.signif, by = c("pays", "germe", "Antibiotique")) %>% 
  full_join(sara.basal, by = c("pays", "germe", "Antibiotique")) %>% 
  mutate(Antibiotique = factor(Antibiotique, rev(antibiotiques.interet)))

# After running BLSE file
sara.horizon = sara.horizon %>% 
  bind_rows(
    ellipsis %>% 
      select(Pays, Germe, Antibiotique, hi, lo, prob, Signif, Basal.Low) %>% 
      rename(pays = Pays, germe = Germe) %>% 
      mutate(germe = str_replace_all(germe, c("Escherichia" = "E. coli", "Klebsiella" = "K. pneumoniae"))) %>% 
      filter(Antibiotique == "BLSE_best") %>% 
      mutate(Antibiotique = "ESBL", type = "ecbu") %>% 
      relocate(type, .after = pays)
  ) %>% 
  mutate(Antibiotique = factor(Antibiotique, rev(c(antibiotiques.interet, "ESBL"))))

x0 = as.Date("2018-01-01") %>% decimal_date()
xdate = as.Date("2026-01-01") %>% decimal_date()
trans_horizon = trans_new(name = "trans_horizon", 
                          transform = function(x) sqrt(sqrt(x - x0)), #log(x - x0), 
                          inverse = function(y) x0 + y^4) #exp(y))

sara.horizon %>% 
  mutate_at(vars(hi:prob), ~ decimal_date(.x)) %>% 
  mutate(Antibiotique = if_else(Antibiotique == "Amox.clav.acid", "Amox.clav", Antibiotique)) %>% 
  mutate(Antibiotique = factor(Antibiotique, rev(c(antibiotiques.interet, "Amox.clav", "ESBL")))) %>% 
  {
    ggplot(.) +
      aes(y = Antibiotique) +
      geom_vline(xintercept = xdate, lty = "dashed", col = "grey40") +
      geom_errorbarh(aes(xmin = hi, xmax = lo, col = prob, height = .2), data = filter(., lo > xdate)) +
      geom_point(aes(x = prob, col = prob), data = filter(., lo > xdate), size = 1) +
      # geom_point(x = xdate, data = filter(sara.signif, is.na(Signif)), pch = "cross", size = 3) +
      geom_text(x = xdate, label = "No data", hjust = 1.05, data = filter(sara.signif, is.na(Signif)), size = 3) +
      geom_point(x = xdate, col = "#414487FF", data = filter(sara.cross, Signif %in% c("Not significant", "Lower") & Basal.Low > .9), size = 3) +
      geom_point(x = xdate, col = "#414487FF", data = filter(., lo < xdate), size = 3) +
      xlab(paste0("Predicted year when resistance reaches ", 100 * .9, "%")) +
      ylab("Antibiotic") +
      facet_grid(germe ~ pays) +
      coord_trans(x = trans_horizon) +
      scale_colour_viridis_c(begin = .2, end = .8) +
      # scale_colour_gradient2(low = "firebrick2", mid = "orange", high = "blue", midpoint = 2050) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            strip.text.y = element_text(face = "italic"),
            legend.position = "none")
  }

# sara.horizon %>% 
#   mutate_at(vars(hi:prob), ~ decimal_date(.x)) %>% 
#   {
#     ggplot(.) +
#       aes(y = Antibiotique) +
#       geom_vline(xintercept = xdate, lty = "dashed", col = "grey40") +
#       geom_segment(aes(x = hi, xend = lo), data = filter(., lo > xdate)) +
#       geom_point(aes(x = prob), data = filter(., lo > xdate)) +
#       geom_point(x = xdate, data = filter(sara.signif, is.na(Signif)), pch = "cross", size = 3) +
#       geom_point(x = xdate, data = filter(sara.cross, Signif %in% c("Not significant", "Lower") & Basal.Low > .9), size = 3) +
#       geom_point(x = xdate, data = filter(., lo < xdate), size = 3) +
#       xlab(paste0("Horizon de résistance à ", 100 * .9, "%")) +
#       facet_grid(germe ~ pays)
#     # coord_cartesian(xlim = c(as.Date("2025-01-01"), as.Date("2100-01-01")))
#   }

ggsave(filename = "RESULTATS/horizon_per_country.eps", width = 1080*4, height = 720*4, units = 'px')
ggsave(filename = "RESULTATS/horizon_per_country.png", width = 1080*4, height = 720*4, units = 'px')

# Trend by year -----------------------------------------------------------

maxDate = as.Date("2022-01-01")
expit = scales::trans_new("expit",
                          function(x) 1 / (1 + exp(-x)),
                          function(y) log(y / (1 - y)),
                          domain=c(- Inf, Inf)
)
sara.year = sara %>% 
  mutate(ellipsis = map(ellipsis, function(df) {df %>% mutate_at(vars(starts_with("Trend")), ~ 365 * .x)}))
trend.range = sara.year %>% 
  unnest(ellipsis) %>% 
  {max(.$Trend.High) - min(.$Trend.Low)}

sara.year %>% 
  unnest(ellipsis) %>% 
  mutate(Basal = expit$transform(Basal)) %>% 
  mutate(Antibiotique = if_else(Antibiotique == "Amox.clav.acid", "Amox.clav", Antibiotique)) %>% 
  mutate(Antibiotique = factor(Antibiotique, c(antibiotiques.interet, "Amox.clav"))) %>% 
  ggplot() +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = pays)) +
  geom_point(aes(x = Trend, y = Basal, col = pays, shape = germe)) +
  geom_point(data = . %>% filter(Signif == "Higher"), aes(x = Trend.High * exp(2*trend.range / 100), y = Basal), shape = "\u2605") +
  geom_point(data = . %>% filter(Signif == "Lower"), aes(x = Trend.Low * exp(2*trend.range / 100), y = Basal), shape = "\u2605") +
  xlab("Yearly trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(#breaks = exp_trans()$inverse(seq(0.6, 5, by = .2)),
                     labels = function(x) sprintf("%.1f", exp_trans()$transform(x))) +
  scale_shape_manual(labels = c("E. coli", "K. pneumoniae"), values = c(16,17)) +
  facet_wrap(~ Antibiotique, scales = "free_x") +
  labs(col = "Country", pch = "Species") +
  scale_color_viridis_d(option = "D", end = .9)

ggsave(filename = "RESULTATS/basal_x_tendances_per_country.eps", width = 1080*3, height = 720*3, units = 'px')
ggsave(filename = "RESULTATS/basal_x_tendances_per_country.png", width = 1080*3, height = 720*3, units = 'px')

sara.year %>% 
  unnest(ellipsis) %>% 
  mutate(Antibiotique = factor(Antibiotique, rev(antibiotiques.interet))) %>% 
  ggplot() +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Antibiotique, yend = Antibiotique, col = Signif)) +
  geom_point(aes(x = Trend, y = Antibiotique, col = Signif)) +
  xlab("Yearly trend (Odds Ratio)") +
  ylab("Antibiotic") +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.5, 3, by = .5)), labels = function(x) sprintf("%.1f", exp_trans()$transform(x))) +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  facet_grid(germe ~ pays, scales = "free_x") +
  labs(col = "Country", pch = "Species")

ggsave(filename = "RESULTATS/tendances_per_country.png", width = 1080*3, height = 720*3, units = 'px')
