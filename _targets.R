library(targets)
library(tarchetypes)

# Define custom functions and other global objects -----------------------------
source("R/functions.R")
source("R/cleaning_hilda_vars.R")
source("R/Shifting exposure.R")

tar_option_set(
	packages = c(
		"tidyverse",
		"targets",
		"tarchetypes",
		"haven",
		"upultools",
		"lmtp",
		"mice",
		"tableone",
		"survey",
		"gtsummary"
	)
)

# Global Parameters
trim <- 0.99 # density ratio trimming
folds <- 2 # "outer" folds for cross-fitting
SL_folds <- 2 # "inner" folds for super learning

# Starting the list of targets -------------------------------------------------
list(
	# 1. Input Data & Processing -------------------------------------------------
	tar_target(
		df_file,
		"data/disability_attend_18_22_data.rds",
		format = "file"
	),
	tar_target(working_df, readRDS(file = df_file)),
	tar_target(processed_list, process_raw_data(working_df)),

	# 2. Analytic Datasets -------------------------------------------------------
	tar_target(
		analytic_df,
		processed_list$analytic |> filter(age > 24 & age < 80)
	),
	tar_target(long_wts, processed_list$long_wts),
	tar_target(svy_wts, processed_list$svy_wts),

	# Sensitivity Analysis: Participants with Baseline Outcome = 1
	tar_target(analytic_sen, analytic_df |> filter(baseline_outcome == 1)),

	# 3. Descriptive Summaries & Plots -------------------------------------------
	tar_target(
		disability_summary,
		create_disability_summary(
			analytic_df,
			paste0("disability_w", 18:22)
		)
	),
	tar_target(
		disability_plot,
		plot_disability_scenarios(
			analytic_df,
			paste0("disability_w", 18:22)
		)
	),

	tar_target(
		variable_labels,
		c(
			age = "Age (Years)",
			sex = "Sex",
			educ = "Highest Education",
			country = "Country of Birth",
			baseline_outcome = "Dental Attendance (Baseline)",
			eq_inc_w18 = "Equivalised Income (Wave 17)",
			emp_status_w18 = "Employment Status (Wave 17)",
			remoteness_area_w17 = "Remoteness Area (Wave 17)",
			marital_status_w18 = "Marital Status (Wave 17)",
			disability_w18 = "Disability (Wave 17)",
			outcome = "Dental Attendance (Final Wave)"
		)
	),

	tar_target(table1_vars, {
		keep_vars <- c(
			"age",
			"sex",
			"educ",
			"country",
			"baseline_outcome"
		)
		w18_vars <- grep(
			"_w18$",
			processed_list$all_covariates,
			value = TRUE
		)
		c(keep_vars, w18_vars)
	}),

	# Main Table 1
	tar_target(
		table1,
		create_weighted_table1(
			analytic_df,
			"outcome",
			table1_vars,
			"wt",
			variable_labels
		)
	),
	tar_target(
		table1_csv,
		{
			file_path <- "output/table1.csv"
			readr::write_csv(table1, file_path)
			file_path # Return path explicitly for format="file"
		},
		format = "file"
	),

	# Sensitivity Table 1
	tar_target(
		table1_sen,
		create_weighted_table1(
			analytic_sen,
			"outcome",
			table1_vars,
			"wt",
			variable_labels
		)
	),
	tar_target(
		table1_sen_csv,
		{
			file_path <- "output/table1_sensitivity.csv"
			readr::write_csv(table1_sen, file_path)
			file_path
		},
		format = "file"
	),

	# 4. TMLE Data Preparation ---------------------------------------------------
	tar_target(waves, 18:22),
	tar_target(
		baseline_stems,
		c(
			"id",
			"age",
			"sex",
			"educ",
			"country"
		)
	),
	tar_target(
		tv_stems,
		c(
			"eq_inc_w",
			"emp_status_w",
			"remoteness_area_w",
			"marital_status_w"
		)
	),
	tar_target(exposure_stem, "disability_w"),
	tar_target(
		sl_lib,
		c(
			"SL.glm",
			"SL.gam",
			"SL.ranger",
			"SL.nnet"
		)
	),

	# Step A: Identify vars on unexpanded analytic dataset
	tar_target(
		lmtp_var_lists,
		clean_tmle_varlists(
			analytic_df,
			waves,
			baseline_stems,
			tv_stems,
			exposure_stem
		)
	),

	# Step B: Get raw LMTP data (this expands factors into dummies)
	tar_target(
		lmtp_data_raw,
		upultools::get_lmtp_data(
			analytic_df,
			covs = c(
				unname(unlist(lmtp_var_lists[c("baseline_covs", "tv_covs")])),
				lmtp_var_lists$tv_exposure,
				"outcome",
				paste0("C_", waves)
			)
		)
	),

	# Step C: Re-identify vars on the dummy-expanded dataset
	tar_target(
		lmtp_expanded_var_lists,
		clean_tmle_varlists(
			lmtp_data_raw,
			waves,
			baseline_stems,
			tv_stems,
			exposure_stem
		)
	),
	tar_target(baseline_covs, lmtp_expanded_var_lists$baseline_covs),
	tar_target(tv_covs, lmtp_expanded_var_lists$tv_covs),
	tar_target(tv_exposure, lmtp_expanded_var_lists$tv_exposure),

	# Step D: Apply imputation and censoring fixes to the main data
	# Note: get_lmtp_data lowercases columns, so we switch to "c_" here
	tar_target(
		lmtp_data,
		lmtp_data_raw |>
			fix_lmtp_censoring(
				paste0("c_", waves),
				tv_covs,
				tv_exposure,
				"outcome"
			) |>
			impute_lmtp_data()
	),

	# Step E: Do the same for sensitivity data
	tar_target(
		lmtp_data_sen_raw,
		upultools::get_lmtp_data(
			analytic_sen,
			covs = c(
				unname(unlist(lmtp_var_lists[c(
					"baseline_covs",
					"tv_covs"
				)])),
				lmtp_var_lists$tv_exposure,
				"outcome",
				paste0("C_", waves)
			)
		)
	),
	tar_target(
		lmtp_data_sen,
		lmtp_data_sen_raw |>
			fix_lmtp_censoring(
				paste0("c_", waves),
				tv_covs,
				tv_exposure,
				"outcome"
			) |>
			impute_lmtp_data()
	),

	# 5. LMTP Models (Mapped over scenarios) -------------------------------------
	tarchetypes::tar_map(
		values = tibble::tibble(
			scenario = c(
				"nat",
				"non_dis",
				"mtp1",
				"mtp2"
			),
			shift_func = rlang::syms(c(
				"obs",
				"non_dis",
				"shift_p2",
				"shift_p3"
			)),
			shift_label = c(
				"Natural Course",
				"No Disability",
				"MTP 1: reduce up to 2 years",
				"MTP 2: reduce up to 3 years"
			)
		),
		names = scenario,

		tar_target(
			model,
			{
				normalized_wts <- analytic_df$svy_wt /
					mean(analytic_df$svy_wt)

				est <- lmtp::lmtp_tmle(
					data = lmtp_data,
					trt = tv_exposure,
					outcome = "outcome",
					cens = paste0("c_", waves), # <-- Switch to lowercase "c_" here too
					baseline = baseline_covs,
					time_vary = tv_covs,
					shift = shift_func,
					outcome_type = "binomial",
					folds = folds,
					learners_outcome = sl_lib,
					learners_trt = sl_lib,
					weights = normalized_wts,
					control = lmtp::lmtp_control(
						.trim = trim,
						.learners_outcome_folds = SL_folds,
						.learners_trt_folds = SL_folds
					)
				)
				tibble::tibble(shift = shift_label, est = list(est))
			}
		)
	),

	# 6. LMTP Sensitivity Models -------------------------------------------------
	tarchetypes::tar_map(
		values = tibble::tibble(
			scenario = c(
				"nat",
				"non_dis",
				"mtp1",
				"mtp2"
			),
			shift_func = rlang::syms(c(
				"obs",
				"non_dis",
				"shift_p2",
				"shift_p3"
			)),
			shift_label = c(
				"Natural Course",
				"No Disability",
				"MTP 1: reduce up to 2 years",
				"MTP 2: reduce up to 3 years"
			)
		),
		names = scenario,

		tar_target(
			model_sen,
			{
				normalized_wts <- analytic_sen$svy_wt /
					mean(analytic_sen$svy_wt)

				est <- lmtp::lmtp_tmle(
					data = lmtp_data_sen,
					trt = tv_exposure,
					outcome = "outcome",
					cens = paste0("c_", waves),
					baseline = baseline_covs,
					time_vary = tv_covs,
					shift = shift_func,
					outcome_type = "binomial",
					folds = folds,
					learners_outcome = sl_lib,
					learners_trt = sl_lib,
					weights = normalized_wts,
					control = lmtp::lmtp_control(
						.trim = trim,
						.learners_outcome_folds = SL_folds,
						.learners_trt_folds = SL_folds
					)
				)
				tibble::tibble(shift = shift_label, est = list(est))
			}
		)
	),

	# 7. Contrasts & Export ------------------------------------------------------
	tar_target(
		rr_results,
		compute_rr_contrasts(
			ref_model = model_nat,
			model_non_dis,
			model_mtp1,
			model_mtp2
		)
	),
	tar_target(
		rr_results_csv,
		{
			file_path <- "output/risk_ratios_clean.csv"
			readr::write_csv(rr_results, file_path)
			file_path
		},
		format = "file"
	),

	tar_target(
		rr_results_sen,
		compute_rr_contrasts(
			ref_model = model_sen_nat,
			model_sen_non_dis,
			model_sen_mtp1,
			model_sen_mtp2
		)
	),
	tar_target(
		rr_results_sen_csv,
		{
			file_path <- "output/risk_ratios_sen_clean.csv"
			readr::write_csv(rr_results_sen, file_path)
			file_path
		},
		format = "file"
	)
)
