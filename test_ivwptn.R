library(tidyverse)
df <- readRDS("data/disability_attend_18_22_data.rds")
df_sub <- df |>
  select(xwaveid, ivwptn) |>
  head(20)

df_sub <- df_sub |>
  mutate(
    p18 = substr(ivwptn, 18, 18),
    p19 = substr(ivwptn, 19, 19),
    p20 = substr(ivwptn, 20, 20),
    p21 = substr(ivwptn, 21, 21),
    p22 = substr(ivwptn, 22, 22)
  )

# Function to determine dropout
# Last wave observed
get_last_wave <- function(p18, p19, p20, p21, p22) {
  case_when(
    p22 == "X" ~ 22,
    p21 == "X" ~ 21,
    p20 == "X" ~ 20,
    p19 == "X" ~ 19,
    p18 == "X" ~ 18,
    TRUE ~ 17 # never observed in window
  )
}

df_sub <- df_sub |>
  mutate(
    last_wave = get_last_wave(p18, p19, p20, p21, p22),
    C_18 = if_else(last_wave >= 19, 1, 0),
    C_19 = if_else(last_wave >= 20, 1, 0),
    C_20 = if_else(last_wave >= 21, 1, 0),
    C_21 = if_else(last_wave >= 22, 1, 0),
    C_22 = if_else(last_wave >= 22, 1, 0) # Outcome is at wave 22
  )
print(df_sub)
