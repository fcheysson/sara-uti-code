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
antibiotiques.interet = c("Cefotaxime", "Ceftazidime", "Ceftriaxone", "Cefepime", "Amikacin", "Ertapenem", "Imipenem", "Meropenem", "Ciprofloxacin", "Norfloxacin", "Amoxicillin", "Amox.clav.acid")

dir.path = "RESULTATS/"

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
  
  # Import dataset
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
  
  antibiotiques = antibios |> lapply(function(vec) vec %>% 
                                       stringr::str_replace("^S_", "") %>% 
                                       stringi::stri_trans_general(id = "Latin-ASCII"))
  
  references = list(C3G = "Ceftazidim", C4G = "Ceftazidim", C2G = "", Aminoglycosides = "Gentamicin",
                    Carbapenem = "Ertapenem", Fluoroquinolone = "Ciprofloxacine",
                    Penicilline = "Amoxicilline", Others = "Cotrimoxazol")
  
  # Mise en forme jeu de données
  dta_long = dta %>% 
    gather("Antibiotique", "Resistance", any_of(unlist(antibiotiques))) %>% 
    mutate(Pays = pays,
      Resistance = case_match(Resistance, "S" ~ 0, "R" ~ 1, .default = NA),
      cosDate = cos(2*pi*as.numeric(Date)/365.25), 
      sinDate = sin(2*pi*as.numeric(Date)/365.25),
      Agecat = Agecat |> as.factor() |> relevel("21-60"),
      Sexe = Sexe |> as.factor() |> relevel("M"),
      Antibiotique = Antibiotique %>% str_replace_all(c("Amoxicilline.ac.clavulaniqu" = "Amox.ac.clav", "Piperacillin.tazobacta" = "Pipe.tazo", "Ticarcillin.ac.clavulaniqu" = "Ticar.ac.clav")),
      Antibiotique = Antibiotique %>% str_replace_all(c("Cefotaxim" = "Cefotaxime", "Ceftazidim" = "Ceftazidime", "Ceftriaxon" = "Ceftriaxone", "Amoxicilline" = "Amoxicillin", "Amox.ac.clav" = "Amox.clav.acid"))) %>% 
    filter(!is.na(Resistance)) %>% 
    arrange(id, Antibiotique) 
  
  return(dta_long %>% filter(Germe %in% germes))
  
})

tab = tab %>%
  filter(Antibiotique %in% antibiotiques.interet) %>% 
  mutate(Antibiotique = factor(Antibiotique, levels = antibiotiques.interet),
         Pays = Pays %>% str_replace_all(c("benin" = "Benin", "cameroun" = "Cameroon", "mada" = "Madagascar", "rca" = "CAR", "senegal" = "Senegal", "maroc" = "Morocco")),
         Germe = Germe %>% str_replace_all(c("Escherichia" = "E. coli", "Klebsiella" = "K. pneumoniae")))

tab %>% spread(Antibiotique, Resistance) %>% 
  mutate(YearMonth = floor_date(Date, "month")) %>% 
  group_by(Pays, Germe, YearMonth) %>% 
  summarise(count = n()) %>% 
  arrange(YearMonth) %>% 
  ggplot() +
  aes(x = YearMonth, y = count, col = count) +
  geom_col() +
  facet_grid(Pays ~ Germe) +
  scale_y_continuous(trans=scales::pseudo_log_trans(base = 10), 
                     breaks = c(0, 1, 10, 100), minor_breaks = NULL) + #sqrt(10) * c(1, 10, 100)) +
  theme(strip.text.x = element_text(face = "italic")) +
  labs(x = "", y = "Number of samples per month") +
  scale_color_viridis_c(trans = "log", breaks = c(0, 1, 3, 10, 32, 100), name = "Count")

ggsave(filename = paste0(dir.path, "comptage.eps"), width = 1080*3, height = 720*3, units = 'px')

tab %>% filter((Pays != "CAR") | ((Pays == "CAR") & (Date <= as.Date("2023-01-01")))) %>% 
  spread(Antibiotique, Resistance) %>% 
  mutate(YearMonth = floor_date(Date, "quarter")) %>% 
  group_by(Pays, Germe, YearMonth) %>% 
  summarise(count = n()) %>% 
  arrange(YearMonth) %>% 
  ggplot() +
  aes(x = YearMonth, y = count, fill = count) +
  geom_col() +
  facet_grid(Pays ~ Germe) +
  scale_y_continuous(trans=scales::pseudo_log_trans(base = 10), 
                     breaks = c(0, 1, 10, 100), minor_breaks = NULL) + #sqrt(10) * c(1, 10, 100)) +
  theme(strip.text.x = element_text(face = "italic")) +
  labs(x = "", y = "Number of samples per quarter") +
  scale_fill_viridis_c(trans = "log", breaks = c(0, 1, 3, 10, 32, 100, 316), name = "Count", end = 0.9)

ggsave(filename = paste0(dir.path, "comptage.eps"), width = 1080*3, height = 720*3, units = 'px')
ggsave(filename = paste0(dir.path, "comptage.png"), width = 1080*3, height = 720*3, units = 'px')

