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

sara.names = expand_grid(pays = c("benin", "cameroun", "mada", "rca", "senegal", "maroc"), type = c("ecbu"), germe = c("Escherichia", "Klebsiella"))

load("RESULTATS/sara_models.RData")

CrossSum = function(vc) {
  n = nrow(vc) - 1
  design = cbind(c(1, rep(0, n)), rbind(t(rep(1, n)), diag(rep(1, n))))
  return(t(design) %*% vc %*% design)
}

x = sara %>% 
  mutate(
    SexeF = map_dbl(estimates, ~ .x["SexeF", "Estimate"]),
    Agecat = map(estimates, ~ .x[which(rownames(.x) %in% paste0("Agecat", c("0-5", "6-20", "60+"))), "Estimate"]),
    VCov = map(vcov, ~ .x [z <- rownames(.x) %in% c("SexeF", paste0("Agecat", c("0-5", "6-20", "60+"))), z])
  ) %>% 
  select(-ellipsis, -horizon, -estimates, -vcov) %>% 
  mutate(
    ORF = pmap(list(SexeF, Agecat, VCov), 
               function(sexe, agecat, vc) 
                 tibble(Agecat = c("Agecat21-60", names(agecat)),
                        Estimate = c(0, agecat) + sexe,
                        Std.Err = sqrt(diag(CrossSum(vc))),
                        Sexe = "F")
    ),
    ORM = map2(Agecat, VCov, ~ tibble(Agecat = c("Agecat21-60", names(.x)),
                               Estimate = c(0, .x),
                               Std.Err = c(0, sqrt(diag(.y[-1, -1]))),
                               Sexe = "M")
    ),
    OR = map2(ORM, ORF, 
              ~ bind_rows(.x, .y) %>% 
                mutate(Agecat = factor(Agecat, paste0("Agecat", c("0-5", "6-20", "21-60", "60+"))),
                       Low = Estimate - 1.96 * Std.Err,
                       High = Estimate + 1.96 * Std.Err,
                       OR = exp(Estimate),
                       OR.Low = exp(Low),
                       OR.High = exp(High)) %>% 
                arrange(Sexe, Agecat)
    )
  )

y = x %>% select(pays, germe, OR) %>% 
  unnest(OR) %>% 
  select(-Estimate, -Std.Err, -Low, -High) %>% 
  mutate(across(starts_with("OR"), ~ format(round(.x, 3), nsmall = 3))) %>% 
  unite("OR.CI", OR:OR.Low, sep = " [ ") %>% 
  unite("OR.CI", OR.CI:OR.High, sep = " - ") %>% 
  mutate(OR.CI = paste0(OR.CI, " ]")) %>% 
  spread(Agecat, OR.CI)

y[y$Sexe == "M", "Agecat21-60"] = NA

currentWidth = getOption("width")
options(width = 1e3)
sink("RESULTATS/OR_Sexe_Agecat_RAW.txt")
x %>% select(pays, germe, OR) %>% 
  unnest(OR) %>% 
  select(-Estimate, -Std.Err, -Low, -High) %>% 
  mutate(across(starts_with("OR"), ~ format(round(.x, 3), nsmall = 3))) %>% 
  print(n = Inf, width = Inf)
sink()
options(width = currentWidth)

currentWidth = getOption("width")
options(width = 1e3)
sink("RESULTATS/OR_Sexe_Agecat_FORMATTED.txt")
y %>% 
  print(n = Inf, width = Inf)
sink()
options(width = currentWidth)