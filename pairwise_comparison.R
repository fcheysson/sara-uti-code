current.dir = dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(current.dir)

library(tidyverse)
library(ggforce)
library(scales)
library(lubridate)
library(glmtoolbox)
library(corrplot)
library(furrr)

load("RESULTATS/sara.RData")

countries = c("Benin", "Cameroon", "CAR", "Madagascar", "Morocco", "Senegal")
germes = c("Escherichia", "Klebsiella")
antibiotiques.interet = c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amoxicillin", "Amox.clav.acid")

maxDate = as.Date("2022-01-01")

dir.path = "RESULTATS/pairwise_comparison/"
dir.create(dir.path, showWarnings = FALSE)

output = FALSE

# Pairwise comparisons: countries----------------------------------------------------

unsara = sara %>% unnest(ellipsis) %>% mutate(Signif = factor(Signif, c("Not significant", "Lower", "Higher")))

pairwise.countries = combn(countries, 2)
n = ncol(pairwise.countries)

modal = expand_grid(index = 1:n, germ = germes) 
trends = pmap_dfr(modal, function(index, germ) {
  
  pays1 = pairwise.countries[1, index]
  pays2 = pairwise.countries[2, index]
  
  db = unsara %>% 
    filter(pays %in% c(pays1, pays2), germe == germ) %>% 
    group_by(Antibiotique) %>% 
    mutate(Include = sum(as.numeric(Signif))) %>% 
    filter(Include == 6) %>% 
    select(pays, Antibiotique, Trend, VCov) %>% 
    pivot_wider(names_from = pays, values_from = c(Trend, VCov)) %>% 
    mutate(across(starts_with("VCov"), ~ map_dbl(.x, function(mat) mat[2,2])))
  
  if (nrow(db) == 0) return()
    
  coef1 = db[, paste0("Trend_", pays1)] %>% pull()
  coef2 = db[, paste0("Trend_", pays2)] %>% pull()
  var1 = db[, paste0("VCov_", pays1)] %>% pull()
  var2 = db[, paste0("VCov_", pays2)] %>% pull()
  
  z.score = abs(coef1 - coef2) / sqrt(var1 + var2)
  sign = sign(coef1 - coef2)
  p.value = 2 * pnorm(z.score, lower.tail = FALSE)
  
  tibble(Pays1 = pays1, 
         Pays2 = pays2, 
         Germe = germ,
         Antibiotique = db$Antibiotique,
         p.value = p.value)
  
})

trends = trends %>% 
  mutate(Pays1 = factor(Pays1, levels = countries),
         Pays2 = factor(Pays2, levels = countries),
         Germe = factor(Germe, levels = germes),
         Antibiotique = factor(Antibiotique, levels = antibiotiques.interet),
         `p-value` = case_when(
           (p.value < .001) ~ "< .001",
           (p.value < .01) ~ "< .01",
           (p.value < .05) ~ "< .05",
           (p.value >= .05) ~ "> .05",
         ) %>% ordered())

trends = trends %>% 
  mutate(Pays3 = Pays1) %>% 
  select(-Pays1) %>% 
  rename(Pays1 = Pays2, Pays2 = Pays3) %>% 
  relocate(Pays2, .after = Pays1) %>% 
  bind_rows(trends)

p1 = trends %>% filter(Germe == "Escherichia") %>% 
  ggplot() +
  aes(x = Pays1, y = Pays2, fill = `p-value`) +
  geom_tile() +
  scale_fill_viridis_d(option = "D", direction = -1, end = .8) +
  facet_wrap(~ Antibiotique) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
        axis.title = element_blank()) 
p1

ggsave(filename = paste0(dir.path, "p-values_escherichia.eps"), width = 1080*3, height = 720*3, units = 'px')
ggsave(filename = paste0(dir.path, "p-values_escherichia.png"), width = 1080*3, height = 720*3, units = 'px')

p2 = trends %>% filter(Germe == "Klebsiella") %>% 
  ggplot() +
  aes(x = Pays1, y = Pays2, fill = `p-value`) +
  geom_tile() +
  scale_fill_viridis_d(option = "D", direction = -1, end = .6) +
  facet_wrap(~ Antibiotique) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
        axis.title = element_blank())
p2

ggsave(filename = paste0(dir.path, "p-values_klebsiella.eps"), width = 1080*3, height = 720*3, units = 'px')
ggsave(filename = paste0(dir.path, "p-values_klebsiella.png"), width = 1080*3, height = 720*3, units = 'px')

cowplot::plot_grid(p1, p2, nrow = 1, labels = c("A", "B"))

ggsave(filename = paste0(dir.path, "p-values.eps"), width = 1080*3, height = 720*3, units = 'px')
ggsave(filename = paste0(dir.path, "p-values.png"), width = 1080*3, height = 720*3, units = 'px')


if (output) {
  trends %>% 
    spread(Pays2, p.value) %>% 
    rename(Pays = Pays1) %>% 
    write_delim(file = dir.path %>% paste0("pairwise_by_country.csv"), delim = ";")
}
