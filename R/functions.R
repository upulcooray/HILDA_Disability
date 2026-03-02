# Define core data processing and modeling functions --------------------------

#' Process Raw Data
#'
#' Cleans raw data, applies basic recoding, and flags intermittent missingness.
#'
#' @param data Raw dataframe
#' @param base Integer indicating baseline wave
#' @param end Integer indicating final wave
#' @param outcome_stem Character stem for outcome
#' @param exposure_stem Character stem for exposure
#' @param tv_var_stems Character vector of time-varying variable stems
#' @param baseline_vars Character vector of baseline variables
#' @return A list containing analytic data, excluded data, and metadata.
#' @export
process_raw_data <- function(
	data,
	base = 18,
	end = 22,
	outcome_stem = "dental_afford_w",
	exposure_stem = "disability_w",
	tv_var_stems = c(
		"eq_inc_w",
		"emp_status_w",
		"remoteness_area_w",
		"marital_status_w"
	),
	baseline_vars = c("age", "sex", "educ", "country")
) {
	id_vars <- c("id", "psu", "strata")

	data_processed <- data |>
		dplyr::mutate(
			dplyr::across(
				c(id = "xwaveid", psu = "xhhraid", strata = "xhhstrat"),
				~ haven::zap_labels(as.numeric(.x))
			),
			dplyr::across(
				dplyr::starts_with(outcome_stem),
				~ dplyr::case_when(
					.x == 1 ~ 1,
					.x == 0 ~ 0,
					TRUE ~ NA_real_
				)
			),
			dplyr::across(
				dplyr::starts_with(exposure_stem),
				~ dplyr::if_else(.x == 2, 0, .x)
			),

			age = !!rlang::sym(paste0("age_w", base)),
			sex = dplyr::if_else(!!rlang::sym(paste0("sex_w", base)) == 1, "M", "F"),
			baseline_outcome = !!rlang::sym(paste0(outcome_stem, base)),

			educ = clean_education(!!rlang::sym(paste0("edu_highest_w", base))),
			country = clean_country(!!rlang::sym(paste0("country_w", base))),

			dplyr::across(dplyr::starts_with("emp_status"), clean_employment_status),
			dplyr::across(
				dplyr::starts_with("remoteness_area"),
				clean_remoteness_area
			),
			dplyr::across(dplyr::starts_with("marital_status"), clean_marital_status),

			outcome = !!rlang::sym(paste0(outcome_stem, end)),
			long_wt = !!rlang::sym(paste0("wlr", letters[base], letters[end])),

			# Create backup of observed exposure for reference in MTPs
			dplyr::across(
				dplyr::starts_with(exposure_stem),
				~.x,
				.names = "obs_{.col}"
			),

			exclude_flag = FALSE,
			exclude_reason = NA_character_
		) |>
		dplyr::filter(long_wt > 0) |>
		dplyr::mutate(
			is_missing_baseline = dplyr::if_any(
				dplyr::all_of(c(baseline_vars, "baseline_outcome")),
				is.na
			),
			exclude_reason = dplyr::if_else(
				is_missing_baseline,
				"Missing Baseline",
				exclude_reason
			),
			exclude_flag = dplyr::if_else(is_missing_baseline, TRUE, exclude_flag)
		)

	# Check Time-Varying Missingness wave by wave
	for (w in base:end) {
		cens_col <- paste0("C_", w)
		current_tv_vars <- paste0(c(tv_var_stems, exposure_stem), w)

		if (w == end) {
			current_tv_vars <- c(current_tv_vars, "outcome")
		}

		data_processed <- data_processed |>
			dplyr::mutate(
				has_missing_in_wave = !!rlang::sym(cens_col) == 0 &
					dplyr::if_any(dplyr::all_of(current_tv_vars), is.na),
				exclude_reason = dplyr::if_else(
					has_missing_in_wave & !exclude_flag,
					paste0("Missing Wave ", w),
					exclude_reason
				),
				exclude_flag = dplyr::if_else(has_missing_in_wave, TRUE, exclude_flag)
			)
	}

	data_processed <- data_processed |>
		dplyr::select(
			dplyr::all_of(id_vars),
			wt = long_wt,
			dplyr::all_of(baseline_vars),
			baseline_outcome,
			dplyr::all_of(paste0("disability_w", base:end)),
			dplyr::all_of(paste0("obs_disability_w", base:end)),
			dplyr::all_of(paste0("eq_inc_w", base:end)),
			dplyr::all_of(paste0("emp_status_w", base:end)),
			dplyr::all_of(paste0("remoteness_area_w", base:end)),
			dplyr::all_of(paste0("marital_status_w", base:end)),
			outcome,
			dplyr::all_of(paste0("C_", base:end)),
			exclude_flag,
			exclude_reason
		)

	# Attach Survey Weights
	svy <- survey::svydesign(
		ids = ~psu,
		strata = ~strata,
		weights = ~wt,
		data = data_processed
	)
	data_processed <- data_processed |>
		dplyr::bind_cols(svy_wt = as.vector(svy$prob))

	analytic_clean <- data_processed |> dplyr::filter(!exclude_flag)
	excluded_participants <- data_processed |> dplyr::filter(exclude_flag)
	miss_compare_data <- data_processed |>
		dplyr::mutate(status = dplyr::if_else(exclude_flag, "Excluded", "Included"))

	missing_table <- tibble::tribble(
		~metric                     , ~count                                                            ,
		"Original N"                , nrow(data)                                                        ,
		"Zero Longitudinal Weights" , nrow(data) - (nrow(analytic_clean) + nrow(excluded_participants)) ,
		"Excluded (Missing Data)"   , nrow(excluded_participants)                                       ,
		"Final Analytic N"          , nrow(analytic_clean)
	)

	all_covs <- c(
		baseline_vars,
		unlist(purrr::map(base:end, ~ paste0(tv_var_stems, .x)))
	)

	list(
		analytic = analytic_clean,
		excluded = excluded_participants,
		miss_comparison_df = miss_compare_data,
		missing_summary = missing_table,
		all_covariates = all_covs,
		long_wts = analytic_clean$wt,
		svy_wts = analytic_clean$svy_wt
	)
}

#' Create Disability Summary
#' @export
create_disability_summary <- function(data, trt_cols) {
	data |>
		dplyr::mutate(
			total_disability_yrs = rowSums(
				dplyr::pick(dplyr::all_of(trt_cols)),
				na.rm = TRUE
			)
		) |>
		dplyr::count(total_disability_yrs) |>
		dplyr::mutate(
			percentage = (n / sum(n)) * 100,
			label = dplyr::case_when(
				total_disability_yrs == 0 ~ "Never Disabled",
				total_disability_yrs == length(trt_cols) ~ "Always Disabled",
				TRUE ~ paste(total_disability_yrs, "Years Disabled")
			)
		)
}

#' Plot Disability Scenarios
#' @export
plot_disability_scenarios <- function(
	data,
	trt_cols,
	n_sample = 100,
	seed = 123
) {
	set.seed(seed)

	df_subset <- data |>
		tidyr::drop_na(dplyr::all_of(trt_cols)) |>
		dplyr::slice_sample(n = n_sample)

	sample_ids <- df_subset$id

	natural_plot <- df_subset |>
		dplyr::select(id, dplyr::all_of(trt_cols)) |>
		dplyr::mutate(scenario = "Natural Course")
	p2_plot <- df_subset |> dplyr::select(id, dplyr::all_of(trt_cols))
	p3_plot <- df_subset |> dplyr::select(id, dplyr::all_of(trt_cols))

	for (trt_node in trt_cols) {
		p2_plot[[trt_node]] <- shift_p2(df_subset, trt_node)
		p3_plot[[trt_node]] <- shift_p3(df_subset, trt_node)
	}

	p2_plot <- p2_plot |> dplyr::mutate(scenario = "Policy: Remove Up to 2")
	p3_plot <- p3_plot |> dplyr::mutate(scenario = "Policy: Remove Up to 3")

	df_combined_plot <- dplyr::bind_rows(natural_plot, p2_plot, p3_plot) |>
		tidyr::pivot_longer(
			cols = dplyr::all_of(trt_cols),
			names_to = "wave",
			values_to = "status"
		) |>
		dplyr::mutate(
			wave = readr::parse_number(wave),
			scenario = factor(
				scenario,
				levels = c(
					"Natural Course",
					"Policy: Remove Up to 2",
					"Policy: Remove Up to 3"
				)
			),
			id = factor(id, levels = sample_ids)
		)

	ggplot2::ggplot(
		df_combined_plot,
		ggplot2::aes(x = wave, y = id, fill = factor(status))
	) +
		ggplot2::geom_tile(color = "white", linewidth = 0.1) +
		ggplot2::facet_wrap(~scenario) +
		ggplot2::scale_fill_manual(
			values = c("0" = "#00BE67", "1" = "#F5766D"),
			labels = c("No Disability", "Disabled"),
			name = "Status"
		) +
		ggplot2::theme_minimal() +
		ggplot2::labs(
			title = "Comparison of Disability Trajectories",
			subtitle = paste("Sample of", n_sample, "individuals"),
			x = "Wave (Year)",
			y = "Individual (Ranked)"
		) +
		ggplot2::theme(
			axis.text.y = ggplot2::element_blank(),
			panel.grid = ggplot2::element_blank(),
			strip.text = ggplot2::element_text(face = "bold", size = 10)
		)
}

#' Clean TMLE Variable Lists
#' @export
clean_tmle_varlists <- function(
	data,
	waves = 17:21,
	baseline_stems = c("age", "sex", "educ", "country"),
	tv_stems = c(
		"eq_inc_w",
		"emp_status_w",
		"remoteness_area_w",
		"marital_status_w"
	),
	exposure_stem = "disability_w"
) {
	all_vars <- names(data)
	base <- purrr::keep(
		all_vars,
		~ stringr::str_detect(.x, paste0("^", baseline_stems, collapse = "|"))
	)

	tv <- purrr::map(waves, function(wave) {
		combined_pattern <- paste(paste0(tv_stems, wave), collapse = "|")
		purrr::keep(all_vars, ~ stringr::str_detect(.x, combined_pattern))
	})

	tv_expo <- purrr::map_chr(waves, function(w) {
		pat <- paste0("^", exposure_stem, w, "$")
		match <- all_vars[stringr::str_detect(all_vars, pat)]
		if (length(match) == 0) {
			stop(paste("No exposure variable found for wave", w))
		}
		if (length(match) > 1) {
			stop(paste("Multiple exposure variables found for wave", w))
		}
		match
	})

	list(baseline_covs = base, tv_covs = tv, tv_exposure = tv_expo)
}

#' Create Weighted Table 1 Stratified by Outcome
#' @export
create_weighted_table1 <- function(
	data,
	outcome_var,
	vars,
	weight_var = "wt",
	var_labels = NULL
) {
	data_clean <- data |>
		dplyr::mutate(
			dplyr::across(tidyselect::where(is.character), as.factor),
			!!rlang::sym(outcome_var) := factor(
				dplyr::if_else(
					is.na(!!rlang::sym(outcome_var)),
					"Censored",
					as.character(!!rlang::sym(outcome_var))
				),
				levels = c("0", "1", "Censored")
			)
		)

	if (!is.null(var_labels)) {
		for (v in names(var_labels)) {
			if (v %in% names(data_clean)) {
				attr(data_clean[[v]], "label") <- var_labels[[v]]
			}
		}
	}

	vars <- intersect(vars, names(data_clean))
	vars_to_keep <- purrr::keep(
		vars,
		~ !any(
			tapply(data_clean[[.x]], data_clean[[outcome_var]], function(x) {
				sum(!is.na(x))
			}) ==
				0,
			na.rm = TRUE
		)
	)

	svy_des <- survey::svydesign(
		ids = ~1,
		data = data_clean,
		weights = ~ get(weight_var)
	)

	tb1 <- svy_des |>
		gtsummary::tbl_svysummary(
			by = dplyr::all_of(outcome_var),
			include = dplyr::all_of(vars_to_keep),
			statistic = list(
				gtsummary::all_categorical() ~ "{p}%",
				gtsummary::all_continuous() ~ "{mean} ({sd})"
			),
			missing = "no"
		) |>
		gtsummary::add_ci(pattern = "{stat} ({ci})") |>
		gtsummary::modify_header(label = "**Variable**") |>
		gtsummary::bold_labels()

	res <- gtsummary::as_tibble(tb1)

	n_0 <- sum(data_clean[[outcome_var]] == "0", na.rm = TRUE)
	n_1 <- sum(data_clean[[outcome_var]] == "1", na.rm = TRUE)
	n_cens <- sum(data_clean[[outcome_var]] == "Censored", na.rm = TRUE)

	if (ncol(res) == 4) {
		colnames(res) <- c(
			"Variable",
			paste0("0 (N=", prettyNum(n_0, big.mark = ","), ")"),
			paste0("1 (N=", prettyNum(n_1, big.mark = ","), ")"),
			paste0("Censored (N=", prettyNum(n_cens, big.mark = ","), ")")
		)
	}

	res
}

#' Fix LMTP Censoring Indicators
#' @export
fix_lmtp_censoring <- function(
	data,
	cens_vars,
	time_vary_list,
	exposure_vec,
	outcome_col = NULL
) {
	n_waves <- length(cens_vars)

	data_fixed <- data |>
		dplyr::mutate(dplyr::across(dplyr::all_of(cens_vars), as.numeric))

	for (i in 1:(n_waves - 1)) {
		curr_c <- cens_vars[i]
		check_vars <- c(time_vary_list[[i + 1]], exposure_vec[i + 1])
		data_fixed[[curr_c]] <- dplyr::if_else(
			rowSums(is.na(data_fixed[, check_vars, drop = FALSE])) > 0,
			0,
			1
		)
	}

	if (!is.null(outcome_col)) {
		data_fixed[[cens_vars[n_waves]]] <- dplyr::if_else(
			is.na(data_fixed[[outcome_col]]),
			0,
			1
		)
	}

	for (i in 2:n_waves) {
		data_fixed[[cens_vars[i]]] <- pmin(
			data_fixed[[cens_vars[i]]],
			data_fixed[[cens_vars[i - 1]]]
		)
	}

	data_fixed
}

#' Impute Missing Values for LMTP Data
#' @export
impute_lmtp_data <- function(data) {
	get_mode <- function(v) {
		uniqv <- unique(na.omit(v))
		if (length(uniqv) == 0) {
			return(NA)
		}
		uniqv[which.max(tabulate(match(v, uniqv)))]
	}

	data |>
		dplyr::mutate(
			dplyr::across(
				tidyselect::where(is.numeric),
				~ dplyr::if_else(
					is.na(.),
					tidyr::replace_na(median(., na.rm = TRUE), 0),
					.
				)
			),
			dplyr::across(
				tidyselect::where(~ is.factor(.) || is.character(.)),
				~ dplyr::if_else(is.na(.), get_mode(.), .)
			)
		)
}


#' Compute Risk Ratio Contrasts for Individual LMTP Targets
#'
#' @param ref_model The target tibble for the reference scenario (e.g., model_nat)
#' @param ... The target tibbles for the intervention scenarios to contrast
#' @return A polished tibble of Risk Ratios and 95% CIs
#' @export
compute_rr_contrasts <- function(ref_model, ...) {
	# 1. Bind the intervention targets passed via ... into a single dataframe
	int_models <- dplyr::bind_rows(list(...))

	# 2. Extract the actual lmtp object from the reference tibble
	ref_obj <- ref_model$est[[1]]

	# 3. Calculate contrasts for each intervention
	int_models |>
		dplyr::mutate(
			# Map lmtp_contrast over the intervention objects
			contrast_obj = purrr::map(
				est,
				~ lmtp::lmtp_contrast(obs = .x, ref = ref_obj, type = "rr")
			),

			# Extract metrics from the nested 'estimates' dataframe
			rr_theta = purrr::map_dbl(contrast_obj, ~ .x$estimates$estimate),
			rr_se = purrr::map_dbl(contrast_obj, ~ .x$estimates$std.error),
			# Recalculate CI on log scale (Delta Method) for more reliable bounds in ratios
			rr_low = exp(log(rr_theta) - stats::qnorm(0.975) * (rr_se / rr_theta)),
			rr_high = exp(log(rr_theta) + stats::qnorm(0.975) * (rr_se / rr_theta)),
			p_val = purrr::map_dbl(contrast_obj, ~ .x$estimates$p.value),

			# Format strings for a clean table output
			rr_format = sprintf("%.3f", rr_theta),
			ci_format = sprintf("(%.3f, %.3f)", rr_low, rr_high),
			`RR (95% CI)` = paste(rr_format, ci_format),

			# Format p-value (e.g., <0.001 or rounded)
			`P-value` = dplyr::if_else(
				p_val < 0.001,
				"<0.001",
				sprintf("%.3f", p_val)
			)
		) |>
		# 4. Select and rename columns for the final output
		dplyr::select(
			Intervention = shift,
			`Risk Ratio` = rr_theta,
			`Std. Error` = rr_se,
			`Formatted RR` = `RR (95% CI)`,
		)
}
