library(targets)
library(tarchetypes)

# Define custom functions and other global objects -----------------------------
source("R/functions.R")
source("R/functions_sensitivity.R")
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
trim <- 0.999 # density ratio trimming
folds <- 5 # "outer" folds for cross-fitting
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
	tar_target(processed_list, process_cohort_data(working_df, base = 18, end = 22)),

	# 2. Analytic Datasets -------------------------------------------------------
	tar_target(
		analytic_df,
		processed_list$analytic |> dplyr::filter(age > 24 & age < 66)
	),
	tar_target(long_wts, processed_list$long_wts),
	tar_target(svy_wts, processed_list$svy_wts),

	# Sensitivity Analysis: Participants with Baseline Outcome = 0
	tar_target(
		analytic_sen,
		analytic_df |> dplyr::filter(baseline_outcome == 0)
	),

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
			eq_inc_w18 = "Equivalised Income (Wave 18)",
			emp_status_w18 = "Employment Status (Wave 18)",
			remoteness_area_w18 = "Remoteness Area (Wave 18)",
			marital_status_w18 = "Marital Status (Wave 18)",
			disability_w18 = "Disability (Wave 18)",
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
			"SL.xgboost",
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

	# Step B1: Impute analytic_df BEFORE dummy expansion using mice
	tar_target(
		imputed_analytic_df_list,
		{
			# Only select variables we actually need for the model to speed up imputation
			vars_to_keep <- c(
				"id",
				"wt",
				"svy_wt",
				"baseline_outcome",
				"outcome",
				paste0("C_", waves),
				paste0("obs_disability_w", waves),
				unname(unlist(lmtp_var_lists[c("baseline_covs", "tv_covs")])),
				lmtp_var_lists$tv_exposure
			)
			df_sub <- analytic_df |> dplyr::select(dplyr::all_of(vars_to_keep))
			impute_lmtp_data_mice(df_sub, m = 5)
		},
		iteration = "list"
	),

	# Step B2: Get raw LMTP data (this expands factors into dummies)
	tar_target(
		lmtp_data_list,
		upultools::get_lmtp_data(
			imputed_analytic_df_list,
			covs = c(
				unname(unlist(lmtp_var_lists[c("baseline_covs", "tv_covs")])),
				lmtp_var_lists$tv_exposure,
				"outcome",
				paste0("C_", waves)
			)
		),
		pattern = map(imputed_analytic_df_list),
		iteration = "list"
	),

	# Step C: Re-identify vars on the dummy-expanded dataset using a template
	tar_target(
		lmtp_data_template,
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
	tar_target(
		lmtp_expanded_var_lists,
		clean_tmle_varlists(
			lmtp_data_template,
			waves,
			baseline_stems,
			tv_stems,
			exposure_stem
		)
	),
	tar_target(baseline_covs, lmtp_expanded_var_lists$baseline_covs),
	tar_target(tv_covs, lmtp_expanded_var_lists$tv_covs),
	tar_target(tv_exposure, lmtp_expanded_var_lists$tv_exposure),

	# Step D: Do the same for sensitivity data
	tar_target(
		imputed_analytic_sen_list,
		{
			vars_to_keep <- c(
				"id",
				"wt",
				"svy_wt",
				"baseline_outcome",
				"outcome",
				paste0("C_", waves),
				paste0("obs_disability_w", waves),
				unname(unlist(lmtp_var_lists[c("baseline_covs", "tv_covs")])),
				lmtp_var_lists$tv_exposure
			)
			df_sub <- analytic_sen |> dplyr::select(dplyr::all_of(vars_to_keep))
			impute_lmtp_data_mice(df_sub, m = 5)
		},
		iteration = "list"
	),
	tar_target(
		lmtp_data_sen_list,
		upultools::get_lmtp_data(
			imputed_analytic_sen_list,
			covs = c(
				unname(unlist(lmtp_var_lists[c("baseline_covs", "tv_covs")])),
				lmtp_var_lists$tv_exposure,
				"outcome",
				paste0("C_", waves)
			)
		),
		pattern = map(imputed_analytic_sen_list),
		iteration = "list"
	),

	# 5. LMTP Models (Mapped over scenarios) -------------------------------------
	tarchetypes::tar_map(
		values = tibble::tibble(
			scenario = c(
				"nat",
				"all_dis",
				"non_dis",
				"ipsi_05",
				"ipsi_075"
			),
			shift_func = rlang::syms(c(
				"obs",
				"all_dis",
				"non_dis",
				"shift_ipsi_05",
				"shift_ipsi_075"
			)),
			shift_label = c(
				"Natural Course",
				"All Disability",
				"No Disability",
				"IPSI 0.5 (50% reduction in odds)",
				"IPSI 0.75 (25% reduction in odds)"
			)
		),
		names = scenario,

		tar_target(
			model,
			{
				normalized_wts <- analytic_df$svy_wt / mean(analytic_df$svy_wt)

				est <- lmtp::lmtp_tmle(
					data = lmtp_data_list,
					trt = tv_exposure,
					outcome = "outcome",
					cens = paste0("c_", waves), # get_lmtp_data lowercases everything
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
			},
			pattern = map(lmtp_data_list)
		)
	),

	# 6. LMTP Sensitivity Models -------------------------------------------------
	tarchetypes::tar_map(
		values = tibble::tibble(
			scenario = c(
				"nat",
				"all_dis",
				"non_dis",
				"ipsi_05",
				"ipsi_075"
			),
			shift_func = rlang::syms(c(
				"obs",
				"all_dis",
				"non_dis",
				"shift_ipsi_05",
				"shift_ipsi_075"
			)),
			shift_label = c(
				"Natural Course",
				"All Disability",
				"No Disability",
				"IPSI 0.5 (50% reduction in odds)",
				"IPSI 0.75 (25% reduction in odds)"
			)
		),
		names = scenario,

		tar_target(
			model_sen,
			{
				normalized_wts <- analytic_sen$svy_wt /
					mean(analytic_sen$svy_wt)

				est <- lmtp::lmtp_tmle(
					data = lmtp_data_sen_list,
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
			},
			pattern = map(lmtp_data_sen_list)
		)
	),

	# 7. Contrasts & Export ------------------------------------------------------
	tar_target(
		rr_results,
		compute_rr_contrasts(
			ref_model = model_nat,
			model_all_dis,
			model_non_dis,
			model_ipsi_05,
			model_ipsi_075
		)
	),
	tar_target(
		add_results,
		compute_rr_contrasts(
			ref_model = model_nat,
			model_all_dis,
			model_non_dis,
			model_ipsi_05,
			model_ipsi_075,
			type = "additive"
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
		add_results_csv,
		{
			file_path <- "output/risk_differences_clean.csv"
			readr::write_csv(add_results, file_path)
			file_path
		},
		format = "file"
	),

	tar_target(
		rr_results_sen,
		compute_rr_contrasts(
			ref_model = model_sen_nat,
			model_sen_all_dis,
			model_sen_non_dis,
			model_sen_ipsi_05,
			model_sen_ipsi_075
		)
	),
	tar_target(
		add_results_sen,
		compute_rr_contrasts(
			ref_model = model_sen_nat,
			model_sen_all_dis,
			model_sen_non_dis,
			model_sen_ipsi_05,
			model_sen_ipsi_075,
			type = "additive"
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
		),
	tar_target(
		add_results_sen_csv,
		{
			file_path <- "output/risk_differences_sen_clean.csv"
			readr::write_csv(add_results_sen, file_path)
			file_path
		},
		format = "file"
		),

		# 8. Sensitivity Analysis: Wave 14-18 Cohort --------------------------------
		tar_target(df_file_14_18, "data/disability_unafford_14_18_data.rds", format = "file"),
		tar_target(working_df_14_18, readRDS(file = df_file_14_18)),
		tar_target(processed_list_14_18, process_cohort_data(working_df_14_18, base = 14, end = 18)),
		tar_target(analytic_df_14_18, processed_list_14_18$analytic |> dplyr::filter(age > 24 & age < 66)),
		tar_target(waves_14_18, 14:18),

		# Descriptive Summaries & Plots for 14-18
		tar_target(
		disability_summary_14_18,
		create_disability_summary(
		analytic_df_14_18,
		paste0("disability_w", 14:18)
		)
		),
		tar_target(
		disability_plot_14_18,
		plot_disability_scenarios(
		analytic_df_14_18,
		paste0("disability_w", 14:18)
		)
		),

		# Step A: Identify vars on unexpanded analytic dataset
		tar_target(
		lmtp_var_lists_14_18,
		clean_tmle_varlists(
		analytic_df_14_18,
		waves_14_18,
		baseline_stems,
		tv_stems,
		exposure_stem
		)
		),

		# Step B1: Impute
		tar_target(
		imputed_analytic_14_18_list,
		{
		vars_to_keep <- c(
		"id", "wt", "svy_wt", "baseline_outcome", "outcome",
		paste0("C_", waves_14_18),
		paste0("obs_disability_w", waves_14_18),
		unname(unlist(lmtp_var_lists_14_18[c("baseline_covs", "tv_covs")])),
		lmtp_var_lists_14_18$tv_exposure
		)
		df_sub <- analytic_df_14_18 |> dplyr::select(dplyr::all_of(vars_to_keep))
		impute_lmtp_data_mice(df_sub, m = 5)
		},
		iteration = "list"
		),

		# Step B2: get_lmtp_data
		tar_target(
		lmtp_data_14_18_list,
		upultools::get_lmtp_data(
		imputed_analytic_14_18_list,
		covs = c(
		unname(unlist(lmtp_var_lists_14_18[c("baseline_covs", "tv_covs")])),
		lmtp_var_lists_14_18$tv_exposure,
		"outcome",
		paste0("C_", waves_14_18)
		)
		),
		pattern = map(imputed_analytic_14_18_list),
		iteration = "list"
		),

		# Step C: expanded vars
		tar_target(
		lmtp_data_template_14_18,
		upultools::get_lmtp_data(
		analytic_df_14_18,
		covs = c(
		unname(unlist(lmtp_var_lists_14_18[c("baseline_covs", "tv_covs")])),
		lmtp_var_lists_14_18$tv_exposure,
		"outcome",
		paste0("C_", waves_14_18)
		)
		)
		),
		tar_target(
		lmtp_expanded_var_lists_14_18,
		clean_tmle_varlists(
		lmtp_data_template_14_18,
		waves_14_18,
		baseline_stems,
		tv_stems,
		exposure_stem
		)
		),
		tar_target(baseline_covs_14_18, lmtp_expanded_var_lists_14_18$baseline_covs),
		tar_target(tv_covs_14_18, lmtp_expanded_var_lists_14_18$tv_covs),
		tar_target(tv_exposure_14_18, lmtp_expanded_var_lists_14_18$tv_exposure),

		# Step D: TMLE Models
		tarchetypes::tar_map(
		values = tibble::tibble(
		scenario = c("nat", "all_dis", "non_dis", "ipsi_05", "ipsi_075"),
		shift_func = rlang::syms(c("obs", "all_dis", "non_dis", "shift_ipsi_05", "shift_ipsi_075")),
		shift_label = c("Natural Course", "All Disability", "No Disability", "IPSI 0.5", "IPSI 0.75")
		),
		names = scenario,
		tar_target(
		model_14_18,
		{
		normalized_wts <- analytic_df_14_18$svy_wt / mean(analytic_df_14_18$svy_wt)
		est <- lmtp::lmtp_tmle(
		data = lmtp_data_14_18_list,
		trt = tv_exposure_14_18,
		outcome = "outcome",
		cens = paste0("c_", waves_14_18),
		baseline = baseline_covs_14_18,
		time_vary = tv_covs_14_18,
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
		},
		pattern = map(lmtp_data_14_18_list)
		)
		),

		# Step E: Results
		tar_target(
		rr_results_14_18,
		compute_rr_contrasts(
		ref_model = model_14_18_nat,
		model_14_18_all_dis,
		model_14_18_non_dis,
		model_14_18_ipsi_05,
		model_14_18_ipsi_075
		)
		),
		tar_target(
		add_results_14_18,
		compute_rr_contrasts(
		ref_model = model_14_18_nat,
		model_14_18_all_dis,
		model_14_18_non_dis,
		model_14_18_ipsi_05,
		model_14_18_ipsi_075,
		type = "additive"
		)
		),
		tar_target(
		rr_results_14_18_csv,
		{
		file_path <- "output/risk_ratios_14_18_clean.csv"
		readr::write_csv(rr_results_14_18, file_path)
		file_path
		},
		format = "file"
		),
		tar_target(
		add_results_14_18_csv,
		{
		file_path <- "output/risk_differences_14_18_clean.csv"
		readr::write_csv(add_results_14_18, file_path)
		file_path
		},
		format = "file"
		)
		)

