library(targets)
library(mice)
library(tidyverse)
source("R/functions.R")
source("R/cleaning_hilda_vars.R")
source("R/Shifting exposure.R")

tar_load(analytic_df)
tar_load(lmtp_var_lists)
waves <- 18:22

vars_to_keep <- c(
    "id", "wt", "svy_wt", "baseline_outcome", "outcome",
    paste0("C_", waves),
    paste0("obs_disability_w", waves),
    unname(unlist(lmtp_var_lists[c("baseline_covs", "tv_covs")])),
    lmtp_var_lists$tv_exposure
)
df_sub <- analytic_df |> dplyr::select(dplyr::all_of(vars_to_keep))

exclude_vars <- c("id", "psu", "strata", "wt", "svy_wt", "long_wt")
c_vars <- grep("^C_", names(df_sub), value = TRUE)
obs_vars <- grep("^obs_", names(df_sub), value = TRUE)
meta_cols <- intersect(c(exclude_vars, c_vars, obs_vars), names(df_sub))

data_meta <- df_sub |> dplyr::select(dplyr::all_of(meta_cols))
data_imp <- df_sub |> 
    dplyr::select(-dplyr::any_of(meta_cols)) |>
    dplyr::mutate(
        dplyr::across(
            tidyselect::where(is.character),
            as.factor
        )
    )

print("Starting mice...")
system.time(imp <- mice::mice(data_imp, m = 2, maxit = 2, seed = 123))
print("Finished mice.")
