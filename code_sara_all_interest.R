# setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
this.dir <- dirname(parent.frame(2)$ofile)
setwd(this.dir)

library(tidyverse)
library(ggforce)
library(scales)
library(lubridate)
library(glmtoolbox)
library(corrplot)
library(furrr)

output = FALSE
output.new = TRUE

dir.path = paste0("RESULTATS/SARA_", toupper(pays), "_", toupper(type), "/")
dir.create(dir.path, showWarnings = FALSE)

# Import dataset ----------------------------------------------------------

data.path = paste0("Partage Bich-tram/", 
                   case_when(
                     pays == "benin" & type == "ecbu" ~ "D01_SARA_BENIN_ECBU_2025-01-21.csv",
                     pays == "benin" & type == "hemo" ~ "D01_SARA_BENIN_HEMO_2025-01-21.csv",
                     pays == "cameroun" & type == "ecbu" ~ "D01_SARA_CAMEROUN_ECBU_2025-01-22.csv",
                     pays == "cameroun" & type == "hemo" ~ "D01_SARA_CAMEROUN_HEMOC_2025-01-23.csv",
                     pays == "mada" & type == "ecbu" ~ "D01_SARA_MADA_ECBU_2025-01-13.csv",
                     pays == "mada" & type == "hemo" ~ "D01_SARA_MADA_HEMO_2025-01-10.csv",
                     pays == "rca" & type == "ecbu" ~ "D01_SARA_RCA_ECBU_2025-01-22.csv",
                     pays == "rca" & type == "hemo" ~ "D01_SARA_RCA_HEMO_2025-01-23.csv",
                     pays == "senegal" & type == "ecbu" ~ "D01_SARA_SENEGAL_ECBU2_2025-04-01.csv",
                     pays == "maroc" & type == "ecbu" ~ "D03_SARA_MAROC_ECBU_2025-01-22.csv",
                     )
                   )

variables = c("S_PRELDATE", "S_GERME", "S_AGE", "S_AGECAT", "S_SEXE", "S_CONFINEMENT")

C3G = paste0("S_", c("Céfotaxim", "Ceftazidim", "Ceftriaxon"))
C4G = paste0("S_", c("Céfotaxim", "Ceftazidim", "Ceftriaxon", "Céfépime", "Céfixim"))
C2G = paste0("S_", c("Céfuroxim", "Céfamandole"))
Aminoglycosides = paste0("S_", c("Amikacin", "Gentamicin", "Nétilmicin", "Tobramycin"))
Carbapenem = paste0("S_", c("Ertapénèm", "Imipénèm", "Méropénèm"))
Fluoroquinolone = paste0("S_", c("Ciprofloxacin", "Lévofloxacin", "Norfloxacin", "Ofloxacin", "Péfloxacine"))
Penicilline = paste0("S_", c("Amoxicilline", "Ampicillin", "Oxacilline", "Pipéracillin", "Ticarcillin"))

Antipseudo = paste0("S_", c("Amoxicilline.ac.clavulaniqu", "Pipéracillin.tazobacta", "Ticarcillin.ac.clavulaniqu"))
Others = paste0("S_", c("Cotrimoxazol", "Fosfomycin"))

antibios = lst(C3G, C4G, C2G, Aminoglycosides, Carbapenem, Fluoroquinolone, Penicilline, Antipseudo, Others)

dta = read_delim(file = data.path, delim = ",") %>% 
  select(any_of(variables), any_of(as.character(unlist(antibios)))) %>% 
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
  select(id, Date, Germe, Age, Agecat, Sexe, Confinement, everything())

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

antibiotiques = antibios |> lapply(function(vec) vec %>% 
                                     stringr::str_replace("^S_", "") %>% 
                                     stringi::stri_trans_general(id = "Latin-ASCII"))

references = list(C3G = "Ceftazidim", C4G = "Ceftazidim", C2G = "", Aminoglycosides = "Gentamicin",
                  Carbapenem = "Ertapenem", Fluoroquinolone = "Ciprofloxacine",
                  Penicilline = "Amoxicilline", Others = "Cotrimoxazol")

dta_long = dta %>% 
  gather("Antibiotique", "Resistance", any_of(unlist(antibiotiques))) %>% 
  mutate(Family = case_when(
    Antibiotique %in% antibiotiques$C4G ~ "C4G",
    Antibiotique %in% antibiotiques$C2G ~ "C2G",
    Antibiotique %in% antibiotiques$Aminoglycosides ~ "Aminoglycosides",
    Antibiotique %in% antibiotiques$Carbapenem ~ "Carbapenem",
    Antibiotique %in% antibiotiques$Fluoroquinolone ~ "Fluoroquinolone",
    Antibiotique %in% antibiotiques$Penicilline ~ "Penicilline",
    Antibiotique %in% antibiotiques$Antipseudo ~ "Antipseudo",
    .default = "Others"),
    Resistance = case_match(Resistance, "S" ~ 0, "R" ~ 1, .default = NA),
    cosDate = cos(2*pi*as.numeric(Date)/365.25), 
    sinDate = sin(2*pi*as.numeric(Date)/365.25),
    Agecat = Agecat |> as.factor() |> relevel("21-60"),
    Sexe = Sexe |> as.factor() |> relevel("M"),
    Antibiotique = Antibiotique %>% str_replace_all(c("Amoxicilline.ac.clavulaniqu" = "Amox.ac.clav", "Piperacillin.tazobacta" = "Pipe.tazo", "Ticarcillin.ac.clavulaniqu" = "Ticar.ac.clav")),
    Antibiotique = Antibiotique %>% str_replace_all(c("Cefotaxim" = "Cefotaxime", "Ceftazidim" = "Ceftazidime", "Ceftriaxon" = "Ceftriaxone", "Amoxicilline" = "Amoxicillin", "Amox.ac.clav" = "Amox.clav.acid"))) %>% 
  filter(!is.na(Resistance)) %>% 
  arrange(id, Antibiotique) 

antibiotiques$Antipseudo = antibiotiques$Antipseudo %>% str_replace_all(c("Amoxicilline.ac.clavulaniqu" = "Amox.clav.acid", "Piperacillin.tazobacta" = "Pipe.tazo", "Ticarcillin.ac.clavulaniqu" = "Ticar.ac.clav"))

setwd(dir.path)

# Jolis graphiques --------------------------------------------------------

dta_long %>% filter(Germe == germe) %>% 
  group_by( Antibiotique) %>% 
  mutate(YearMonth = floor_date(Date, "month")) %>% 
  group_by(Family, Antibiotique, YearMonth) %>% 
  summarise(meanRes = mean(Resistance), count = n()) %>% 
  arrange(YearMonth) %>% 
  ggplot() +
  aes(x = YearMonth, y = meanRes, col = Antibiotique) +
  geom_line() +
  facet_wrap(~ Family)

# dta_long %>% filter(Germe == germe) %>% 
#   group_by(Antibiotique) %>% 
#   mutate(YearMonth = floor_date(Date, "month")) %>% 
#   arrange(YearMonth) %>% 
#   ggplot() +
#   aes(x = YearMonth, y = Resistance, col = Antibiotique) +
#   stat_smooth(method = "lm") +
#   facet_wrap(~ Family) +
#   coord_cartesian(ylim = c(0, 1))

dta_long %>% filter(Germe == germe) %>% 
  group_by( Antibiotique) %>% 
  mutate(YearMonth = floor_date(Date, "month")) %>% 
  group_by(Family, Antibiotique, YearMonth) %>% 
  summarise(meanRes = mean(Resistance), count = n()) %>% 
  arrange(YearMonth) %>% 
  ggplot() +
  aes(x = YearMonth, y = count, col = Antibiotique) +
  geom_line() +
  facet_wrap(~ Family)

# Analyse de données -----------------------------------------------------

file.root = paste("sara", pays, type, tolower(germe), "", sep = "_")

antibiotiques.interet = case_when(
  type == "ecbu" & germe == "Escherichia" ~ list(c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amoxicillin", "Amox.clav.acid")),
  type == "ecbu" & germe == "Klebsiella" ~ list(c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amox.clav.acid")),
  
  type == "hemo" & germe == "Escherichia" ~ list(c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Gentamicin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amoxicillin", "Amox.clav.acid", "Pipe.tazo", "Ticar.ac.clav")),
  type == "hemo" & germe == "Klebsiella" ~ list(c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Gentamicin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amox.clav.acid", "Pipe.tazo", "Ticar.ac.clav"))
)[[1]]

dta_long %>% filter(Germe == germe, Antibiotique %in% antibiotiques.interet) %>% 
  group_by( Antibiotique) %>% 
  mutate(YearMonth = floor_date(Date, "month")) %>% 
  group_by(Family, Antibiotique, YearMonth) %>% 
  summarise(meanRes = mean(Resistance), count = n()) %>% 
  arrange(YearMonth) %>% 
  mutate(Antibiotique = factor(Antibiotique, antibiotiques.interet)) %>% 
  ggplot() +
  aes(x = YearMonth, y = meanRes, col = Antibiotique) +
  geom_line() +
  facet_wrap(~ Antibiotique) +
  theme(axis.title = element_blank())

if (output)
  ggsave(filename = paste0(file.root, "tendances_brutes.png"), width = 1080*3, height = 720*3, units = 'px')
if (output.new)
  ggsave(filename = paste0(file.root, "tendances_brutes.eps"), width = 1080*3, height = 720*3, units = 'px')

dta_long %>% filter(Germe == germe) %>% 
  group_by(Antibiotique) %>% 
  summarise(min = min(Date), max = max(Date)) %>% 
  print(n = nrow(.))

dta_long %>% filter(Germe == germe, Antibiotique %in% antibiotiques.interet) %>% 
  group_by( Antibiotique) %>% 
  mutate(YearMonth = floor_date(Date, "month")) %>% 
  group_by(Family, Antibiotique, YearMonth) %>% 
  summarise(meanRes = mean(Resistance), count = n()) %>% 
  arrange(YearMonth) %>% 
  mutate(Antibiotique = factor(Antibiotique, antibiotiques.interet)) %>% 
  ggplot() +
  aes(x = YearMonth, y = count, col = Antibiotique) +
  geom_line() +
  geom_point(size = .5) +
  facet_wrap(~ Antibiotique)

if (output)
  ggsave(filename = paste0(file.root, "comptage.png"), width = 1080*3, height = 720*3, units = 'px')

# remove.base = switch(germe, "Escherichia" = antibiotiques$Antipseudo, "Klebsiella" = antibiotiques$Penicilline)
remove.base = switch(germe, "Escherichia" = c(), "Klebsiella" = antibiotiques$Penicilline)
remove.specific = case_when(
  pays == "cameroun" & type == "ecbu" & germe == "Escherichia" ~ list(c("Cefepime", "Meropenem", "Netilmicin", "Ticar.ac.clav")),
  pays == "mada" & type == "ecbu" & germe == "Escherichia" ~ list(c("Cefamandole", "Levofloxacin", "Meropenem", "Netilmicin", "Pefloxacine", "Tobramycin")),
  pays == "rca" & type == "ecbu" & germe == "Escherichia" ~ list(c("Ertapenem", "Norfloxacin")),
  pays == "senegal" & type == "ecbu" & germe == "Escherichia" ~ list(c("Meropenem", "Cefixim")),
  pays == "cameroun" & type == "ecbu" & germe == "Klebsiella" ~ list(c("Cefepime", "Ertapenem", "Meropenem", "Netilmicin", "Ticar.ac.clav")),
  pays == "mada" & type == "ecbu" & germe == "Klebsiella" ~ list(c("Cefamandole", "Levofloxacin", "Meropenem", "Netilmicin", "Pefloxacine", "Tobramycin")),
  pays == "rca" & type == "ecbu" & germe == "Klebsiella" ~ list(c("Ertapenem", "Norfloxacin")),
  pays == "senegal" & type == "ecbu" & germe == "Klebsiella" ~ list(c("Cefixim", "Meropenem")),
  
  pays == "benin" & type == "hemo" & germe == "Escherichia" ~ list(c("Piperacillin")),
  pays == "benin" & type == "hemo" & germe == "Klebsiella" ~ list(c("Pefloxacine", "Piperacillin")),
  .default = list(c())
)[[1]]
remove.merge = switch(germe, "Escherichia" = c("Ampicillin"), "Klebsiella" = c())
remove = c(remove.base, remove.specific, remove.merge)

tib_s = dta_long %>% 
  filter(Germe == germe) %>% 
  select(id, Antibiotique, Resistance) %>% 
  spread(Antibiotique, Resistance) %>% 
  select(any_of(antibiotiques.interet))

# Naive prob
tib_s %>% select(-any_of(remove)) %>% summarise_all(~ sum(!is.na(.x))) %>% as.data.frame()
tib_s %>% select(-any_of(remove)) %>% summarise_all(~ mean(.x, na.rm = TRUE)) %>% round(3) %>% as.data.frame()

# Pairwise abundance
tib_s %>% 
  select(-any_of(remove)) %>% 
  mutate_all(~ ifelse(is.na(.x), 0, 1)) %>% 
  as.matrix() %>% 
  {t(.) %*% .}

tib_s %>% 
  select(-any_of(remove)) %>% 
  mutate_all(~ ifelse(is.na(.x), 0, 1)) %>% 
  as.matrix() %>% 
  {t(.) %*% .} %>% 
  {. / max(abs(.))} %>% 
  corrplot()

# Correlation analysis
tib_s %>% 
  select(-any_of(remove)) %>% 
  cor(use = "pairwise.complete.obs") %>% 
  corrplot()

tib_s %>% 
  select(-any_of(remove)) %>% 
  cor(use = "pairwise.complete.obs") %>%
  {. * (abs(.) > .9)} %>% 
  corrplot()

# Clustering antibiotics that are too much correlated (> threshold)
k = case_when(
  pays == "benin" & type == "ecbu" & germe == "Escherichia" ~ 7,
  pays == "cameroun" & type == "ecbu" & germe == "Escherichia" ~ 8,
  pays == "mada" & type == "ecbu" & germe == "Escherichia" ~ 11,
  pays == "rca" & type == "ecbu" & germe == "Escherichia" ~ 6,
  pays == "senegal" & type == "ecbu" & germe == "Escherichia" ~ 8,
  pays == "maroc" & type == "ecbu" & germe == "Escherichia" ~ 6,
  pays == "benin" & type == "ecbu" & germe == "Klebsiella" ~ 6,
  pays == "cameroun" & type == "ecbu" & germe == "Klebsiella" ~ 6,
  pays == "mada" & type == "ecbu" & germe == "Klebsiella" ~ 10,
  pays == "rca" & type == "ecbu" & germe == "Klebsiella" ~ 7,
  pays == "senegal" & type == "ecbu" & germe == "Klebsiella" ~ 7,
  pays == "maroc" & type == "ecbu" & germe == "Klebsiella" ~ 5,
  
  pays == "benin" & type == "hemo" & germe == "Escherichia" ~ 7,
  pays == "benin" & type == "hemo" & germe == "Klebsiella" ~ 7
)

tib.cor = tib_s %>% 
  select(-any_of(remove)) %>%
  cor(use = "pairwise.complete.obs") 

if (any(is.na(tib.cor))) tib.cor[is.na(tib.cor) | abs(tib.cor) < .9] = 0

tib.cor %>%
  corrplot(order = "hclust", hclust.method = "ward.D2", addrect = k)

tib.hc = hclust(as.dist(1 - tib.cor), method = "ward.D2")
family.hc = cutree(tib.hc, k = k) %>% sort()

# Merge Ampicillin with Amoxicilline
if (germe == "Escherichia") family.hc = c(family.hc, Ampicillin = as.numeric(family.hc["Amoxicillin"])) %>% sort()
remove = c(remove.base, remove.specific)

# Modèle logistique-------------------------------------------------------------

# maxDate = as.Date("2022-01-01")
maxDate = as.Date("2019-01-01")
minDate = as.Date("2010-01-01")
time.diff = as.numeric(maxDate - minDate)

# In the same familyHC, Resistance is set to R if any is R, to S if all are S
tib = dta_long %>% 
  filter(Germe == germe) %>% 
  filter(Antibiotique %in% names(family.hc)) %>% 
  mutate(familyHC = family.hc[match(Antibiotique, names(family.hc))]) %>% 
  group_by_at(vars(id:Confinement, cosDate:familyHC)) %>% 
  reframe(Resistance = 1 - prod(1 - Resistance, na.rm = TRUE)) %>% 
  arrange(id, Date, familyHC) %>% 
  mutate(familyHC = as.factor(familyHC),
         DateNum = as.numeric(Date - maxDate))

formula.full = Resistance ~ 0 + familyHC + familyHC:DateNum + cosDate + sinDate + Sexe + Agecat + Confinement

# model.glm = glm(formula.full,
#                 data = tib, family = binomial)
# summary(model.glm)

model = glmgee(formula.full,
               data = tib, id = id, family = binomial, corstr = "unstructured", 
               waves = as.numeric(familyHC), scale.fix = TRUE, trace = TRUE, maxit = 200)
summary(model)

na.values = tib %>% select(id, familyHC, Resistance) %>% 
  spread(familyHC, Resistance) %>% 
  select(-id) %>% 
  cor(use = "pairwise.complete.obs") %>% 
  {which(is.na(.))}

model$corr %>% replace(na.values, NA) %>% corrplot()
family.hc

coefs = summary(model)$coefficients
coefs = coefs %>% 
  as_tibble() %>% 
  select(Estimate, Std.Error) %>% 
  mutate(Coefficient = rownames(coefs)) %>% 
  relocate(Coefficient, .before = Estimate) %>% 
  filter(str_starts(Coefficient, "familyHC\\d+:")) %>% 
  mutate(Estimate = 365 * Estimate,
         Std.Error = 365 * Std.Error,
         Odds.Ratio = exp(Estimate),
         CI.Low = exp(Estimate - 1.96 * Std.Error),
         CI.High = exp(Estimate + 1.96 * Std.Error))

if (output) {
  sink(file.root %>% str_sub(end = -2L) %>% toupper())
  cat("## RESULTAT DU MODELE GEE\n")
  summary(model)
  cat("\n\n## FAMILLES SYNTHETIQUES\n\n")
  print(family.hc)
  cat("\n\n## TENDANCES TEMPORELLES (ECHELLE DE L'ANNEE)\n\n")
  print(coefs)
  cat("\n\n")
  sink()
}

# Corrplot et trends ------------------------------------------------------

alpha = 0.01

family.hc = family.hc[which(names(family.hc) %in% antibiotiques.interet)]
family.corr = model$corr[family.hc, family.hc]
attr(family.corr, "dimnames") = list(names(family.hc), names(family.hc))

na.values = tib %>% select(id, familyHC, Resistance) %>% 
  spread(familyHC, Resistance) %>% 
  select(-id) %>% 
  {.[, family.hc]} %>% 
  cor(use = "pairwise.complete.obs") %>% 
  {which(is.na(.))}

if (output) {
  png(filename = paste0(file.root, "corrplot.png"), width = 480, height = 480)
  family.corr %>% replace(na.values, NA) %>% corrplot()
  dev.off()
}
if (output) {
  setEPS()
  postscript(file = paste0(file.root, "corrplot.eps"), width = 5, height = 5)
  family.corr %>% replace(na.values, NA) %>% corrplot()
  dev.off()
}

coefs = model$coefficients
trends = tibble(Antibiotique = names(family.hc),
       Classe.synth = as.factor(family.hc),
       Estimate = coefs[paste0("familyHC", Classe.synth, ":DateNum"), 1],
       Std.Error = vcov(model)[paste0("familyHC", Classe.synth, ":DateNum"), paste0("familyHC", Classe.synth, ":DateNum")] %>% diag() %>% sqrt(),
       Conf.Low = Estimate - qnorm(1.0 - alpha / 2.0) * Std.Error,
       Conf.High = Estimate + qnorm(1.0 - alpha / 2.0) * Std.Error) %>%
  mutate(Antibiotique = fct_reorder(Antibiotique, desc(Estimate)),
         Signif = factor(case_when(Conf.Low <= 0.0 & Conf.High >= 0.0 ~ "Not significant",
                                   Conf.Low > 0.0 ~ "Higher",
                                   Conf.High < 0.0 ~ "Lower"),
                         levels = c("Not significant", "Higher", "Lower"))) %>% 
  mutate_if(is.numeric, ~ exp(.x))
  
ggplot(trends) +
  geom_vline(xintercept = 1.0, col = "grey", lty = "dashed") +
  geom_segment(aes(x = Conf.Low, xend = Conf.High, y = Antibiotique, yend = Antibiotique, col = Signif)) +
  geom_point(aes(x = Estimate, y = Antibiotique, col = Signif)) +
  xlab("Odds Ratio") +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  theme(legend.position = "none")

if (output)
  ggsave(filename = paste0(file.root, "tendances_logit.png"), width = 480*3, height = 720*3, units = 'px')

ellipsis = tibble(Antibiotique = names(family.hc),
                  Classe.synth = as.factor(family.hc),
                  Basal = coefs[paste0("familyHC", Classe.synth), 1],
                  Trend = coefs[paste0("familyHC", Classe.synth, ":DateNum"), 1],
                  Init = Basal - time.diff * Trend - coefs["Confinement", 1],
                  VCov = map(Classe.synth, ~ vcov(model)[c(paste0("familyHC", .x), paste0("familyHC", .x, ":DateNum"), "Confinement"), c(paste0("familyHC", .x), paste0("familyHC", .x, ":DateNum"), "Confinement")]),
                  Eigen = map(VCov, ~ eigen(.x[1:2, 1:2])),
                  a = map_dbl(Eigen, ~ sqrt(.x$values[1])) * sqrt(qchisq(1 - alpha, df = 2)), 
                  b = map_dbl(Eigen, ~ sqrt(.x$values[2])) * sqrt(qchisq(1 - alpha, df = 2)),
                  phi = map_dbl(Eigen, ~ atan2(.x$vectors[2,1], .x$vectors[1,1])),
                  Basal.Low = Basal - qnorm(1.0 - alpha / 2.0) * map_dbl(VCov, ~ sqrt(.x[1,1])),
                  Basal.High = Basal + qnorm(1.0 - alpha / 2.0) * map_dbl(VCov, ~ sqrt(.x[1,1])),
                  Trend.Low = Trend - qnorm(1.0 - alpha / 2.0) * map_dbl(VCov, ~ sqrt(.x[2,2])),
                  Trend.High = Trend + qnorm(1.0 - alpha / 2.0) * map_dbl(VCov, ~ sqrt(.x[2,2])),
                  Init.Var = map_dbl(VCov, ~ t(c(1, -time.diff, -1)) %*% .x %*% c(1, -time.diff, -1)),
                  Init.Low = Init - qnorm(1.0 - alpha / 2.0) * sqrt(Init.Var),
                  Init.High = Init + qnorm(1.0 - alpha / 2.0) * sqrt(Init.Var),
                  Signif = factor(case_when(Trend.Low <= 0.0 & Trend.High >= 0.0 ~ "Not significant",
                                            Trend.Low > 0.0 ~ "Higher",
                                            Trend.High < 0.0 ~ "Lower"),
                                  levels = c("Not significant", "Higher", "Lower")))

expit = scales::trans_new("expit",
    function(x) 1 / (1 + exp(-x)),
    function(y) log(y / (1 - y)),
    domain=c(- Inf, Inf)
)
# log.expit = scales::trans_new("expit",
#     function(x) log(1 / (1 + exp(-x))),
#     function(y) log(exp(y) / (1 - exp(y))),
#     domain=c(- Inf, Inf)
# )

ggplot(ellipsis) +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_ellipse(aes(y0 = Basal, x0 = Trend, b = a, a = b, angle = -phi, col = Signif)) +
  geom_text(aes(x = Trend.High, y = Basal.High, label = Antibiotique), hjust = 0, vjust = 0) +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform)
  # coord_trans(x = exp_trans(), y = log.expit) +
  # scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform)

if (output)
  ggsave(filename = paste0(file.root, "basal_x_tendances_ellipsis.png"), width = 1080*3, height = 720*3, units = 'px')

ggplot(ellipsis) +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = Signif)) +
  geom_segment(aes(x = Trend, xend = Trend, y = Basal.Low, yend = Basal.High, col = Signif)) +
  geom_text(data = ellipsis, aes(x = Trend, y = Basal, label = Antibiotique), hjust = -0.02, vjust = -0.2) +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform)
  
if (output)
  ggsave(filename = paste0(file.root, "basal_x_tendances_segment.png"), width = 1080*3, height = 720*3, units = 'px')

ggplot(ellipsis) +
  geom_vline(aes(xintercept = 0.0), col = "grey", lty = "dashed") +
  geom_segment(aes(x = Trend.Low, xend = Trend.High, y = Basal, yend = Basal, col = Signif)) +
  geom_point(aes(x = Trend, y = Basal, col = Signif)) +
  geom_text(data = ellipsis, aes(x = Trend, y = Basal, label = Antibiotique), hjust = -0.02, vjust = -0.2) +
  xlab("Trend (Odds Ratio)") +
  ylab(paste0("Resistance on ", maxDate)) +
  scale_colour_manual(values = c("grey20", "firebrick", "forestgreen")) +
  coord_trans(x = exp_trans()) +
  scale_x_continuous(breaks = exp_trans()$inverse(seq(0.9, 1.1, by = .0005)), labels = function(x) sprintf("%.4f", exp_trans()$transform(x))) +
  scale_y_continuous(breaks = expit$inverse((0:10)/10), minor_breaks = expit$inverse(seq(.05, .95, by = .1)), labels = expit$transform)

if (output)
  ggsave(filename = paste0(file.root, "basal_x_tendances_one_interval.png"), width = 1080*3, height = 720*3, units = 'px')

if (output) {
  currentWidth = getOption("width")
  options(width = 1e3)
  sink(file.root %>% str_sub(end = -2L) %>% toupper() %>% paste0("_BASAL_X_TRENDS.txt"))
  cat("## ESTIMATION DU NIVEAU BASAL EN", as.character(minDate), "= Init\n")
  cat("## ESTIMATION DU NIVEAU BASAL EN", as.character(maxDate), "= Basal\n")
  cat("## ESTIMATION DE LA TENDANCE TEMPORELLE = Trend\n")
  cat("## Intervalles de confiance calculés au niveau alpha =", alpha, "\n")
  cat("## Significativité du test sur la tendance temporelle = Signif\n\n")
  ellipsis %>% 
    select(Antibiotique:Init, Basal.Low:Trend.High, Init.Low:Signif) %>% 
    mutate_at(vars(starts_with("Basal")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Init")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Trend")), ~ exp(365.25 * .x)) %>% 
    print(n = Inf, width = Inf)
  sink()
  options(width = currentWidth)
  
  ellipsis %>% 
    select(Antibiotique:Init, Basal.Low:Trend.High, Init.Low:Signif) %>% 
    mutate_at(vars(starts_with("Basal")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Init")), ~ expit$transform(.x)) %>% 
    mutate_at(vars(starts_with("Trend")), ~ exp(365.25 * .x)) %>% 
    write_delim(file = file.root %>% str_sub(end = -2L) %>% toupper() %>% paste0("_BASAL_X_TRENDS_DATA.csv"), delim = ";")
}
  
# Prédictions et horizons -------------------------------------------------

# Nice plots for predicted
newdata = expand_grid(Antibiotique = names(family.hc), Sexe = levels(tib$Sexe), Agecat = as.character(tib$Agecat %>% unique()),
                      Date = seq(min(tib$Date), max(tib$Date), by = "week"))  %>% 
  mutate(cosDate = cos(2*pi*as.numeric(Date)/365.25), 
         sinDate = sin(2*pi*as.numeric(Date)/365.25),
         Confinement = case_when(
           Date >= ConfDates$Post ~ 1,
           Date >= ConfDates$In ~ as.numeric(Date - ConfDates$In) / as.numeric(ConfDates$Post - ConfDates$In),
           .default = 0
         ),
         DateNum = Date - maxDate,
         familyHC = as.factor(family.hc[Antibiotique]),
         Antibiotique = factor(Antibiotique, levels = antibiotiques.interet)) %>% 
  bind_cols(predict(model, newdata = ., type = 'link', se.fit = TRUE)) %>% 
  mutate(prob = plogis(fit),
         lo = plogis(fit - 1.96 * se.fit),
         hi = plogis(fit + 1.96 * se.fit))

newdata %>% filter(Sexe == "M", Agecat == "21-60") %>% 
  ggplot() +
  aes(x = Date, y = prob, col = familyHC) +
  geom_line() +
  geom_line(aes(y = lo), lty = "dashed") +
  geom_line(aes(y = hi), lty = "dashed") +
  facet_wrap(~ Antibiotique)

if (output)
  ggsave(filename = paste0(file.root, "tendances.png"), width = 1080*3, height = 720*3, units = 'px')

# last.date = newdata %>% filter(Sexe == "M", Agecat == "21-60", Date == max(Date))

# Nice plots for previsions
newdata = expand_grid(Antibiotique = names(family.hc), Sexe = levels(tib$Sexe), Agecat = as.character(tib$Agecat %>% unique()),
                      Date = seq(min(tib$Date), max(tib$Date) + 10*365, by = "week"))  %>% 
  mutate(cosDate = cos(2*pi*as.numeric(Date)/365.25), 
         sinDate = sin(2*pi*as.numeric(Date)/365.25),
         Confinement = case_when(
           Date >= ConfDates$Post ~ 1,
           Date >= ConfDates$In ~ as.numeric(Date - ConfDates$In) / as.numeric(ConfDates$Post - ConfDates$In),
           .default = 0
         ),
         DateNum = Date - maxDate,
         familyHC = as.factor(family.hc[Antibiotique]),
         Antibiotique = factor(Antibiotique, levels = antibiotiques.interet)) %>% 
  bind_cols(predict(model, newdata = ., type = 'link', se.fit = TRUE)) %>% 
  mutate(prob = plogis(fit),
         lo = plogis(fit - 1.96 * se.fit),
         hi = plogis(fit + 1.96 * se.fit))

newdata %>% filter(Sexe == "M", Agecat == "21-60") %>% 
  ggplot() +
  aes(x = Date, y = prob, col = familyHC) +
  geom_line() +
  geom_line(aes(y = lo), lty = "dashed") +
  geom_line(aes(y = hi), lty = "dashed") +
  facet_wrap(~ Antibiotique)

if (output)
  ggsave(filename = paste0(file.root, "previsions.png"), width = 1080*3, height = 720*3, units = 'px')

# Nice plots for resistance horizon
newdata = expand_grid(Antibiotique = names(family.hc), Sexe = levels(tib$Sexe), Agecat = as.character(tib$Agecat %>% unique()),
                      Date = seq(min(tib$Date), max(tib$Date) + 500*365, by = "year"))  %>% 
  mutate(cosDate = cos(2*pi*as.numeric(Date)/365.25), 
         sinDate = sin(2*pi*as.numeric(Date)/365.25),
         Confinement = case_when(
           Date >= ConfDates$Post ~ 1,
           Date >= ConfDates$In ~ as.numeric(Date - ConfDates$In) / as.numeric(ConfDates$Post - ConfDates$In),
           .default = 0
         ),
         DateNum = Date - maxDate,
         familyHC = as.factor(family.hc[Antibiotique]),
         Antibiotique = factor(Antibiotique, levels = antibiotiques.interet)) %>% 
  bind_cols(predict(model, newdata = ., type = 'link', se.fit = TRUE)) %>% 
  mutate(prob = plogis(fit),
         lo = plogis(fit - 1.96 * se.fit),
         hi = plogis(fit + 1.96 * se.fit))

growing.atb = trends %>% filter(Conf.Low > 1.0) %>% pull(Antibiotique)

# newdata = map_dfr(1:length(family.hc), 
#         function(k) newdata %>% filter(familyHC == family.hc[k]) %>% mutate(Antibiotique = names(family.hc)[k])) %>% 
#   relocate(Antibiotique)

threshold = .9

horizon = newdata %>% 
  filter(Sexe == "M", Agecat == "21-60", Antibiotique %in% growing.atb) %>% 
  gather(key = "Statistic", value = "Proba", prob:hi) %>% 
  filter(Proba >= threshold) %>% 
  group_by(Antibiotique, familyHC, Statistic) %>% 
  summarise(Horizon = min(Date)) %>% 
  spread(Statistic, Horizon) %>% 
  ungroup() %>% 
  select(-familyHC)

newdata %>% 
  filter(Sexe == "M", Agecat == "21-60", Antibiotique %in% growing.atb) %>% 
  gather(key = "Statistic", value = "Proba", prob:hi) %>% 
  filter(Proba >= threshold) %>% 
  group_by(Antibiotique, familyHC, Statistic) %>% 
  summarise(Horizon = min(Date)) %>% 
  spread(Statistic, Horizon) %>% 
  ggplot() +
  aes(y = Antibiotique, col = familyHC) +
  geom_segment(aes(x = hi, xend = lo)) +
  geom_point(aes(x = prob)) +
  xlab(paste0("Horizon de résistance à ", 100 * threshold, "%"))
  
if (output)
  ggsave(filename = paste0(file.root, "horizon_resistance.png"), width = 1080*3, height = 720*3, units = 'px')

if (output) {
  currentWidth = getOption("width")
  options(width = 1e3)
  sink(file.root %>% str_sub(end = -2L) %>% toupper() %>% paste0("_HORIZON.txt"))
  cat("## ESTIMATION DU DEPASSEMENT DE RESISTANCE AU-DELA DE ", threshold*100, "%\n", sep = "")
  cat("## REFERENCE: Sexe = M, Agecat = 21-60\n")
  cat("## prob [hi-lo] = ESTIMATION [BORNE INF - BORNE SUP]\n")
  cat("## INTERVALLE DE CONFIANCE AU NIVEAU ALPHA = 0.05\n\n")
  horizon %>% print(n = Inf, width = Inf)
  sink()
  options(width = currentWidth)
  
  horizon %>% write_delim(file = file.root %>% str_sub(end = -2L) %>% toupper() %>% paste0("_HORIZON.csv"), delim = ";")
}
