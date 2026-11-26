# Define core data processing and modeling functions --------------------------

# Create Disability Summary
create_disability_summary <- function(data, trt_cols) {
	data |>
		# Calculate total years of disability by summing across wave-specific columns
		dplyr::mutate(
			total_disability_yrs = rowSums(
				dplyr::pick(dplyr::all_of(trt_cols)),
				na.rm = TRUE
			)
		) |>
		# Aggregate to count individuals for each duration
		dplyr::count(total_disability_yrs) |>
		# Calculate proportions and assign descriptive labels for reporting
		dplyr::mutate(
			percentage = (n / sum(n)) * 100,
			label = dplyr::case_when(
				total_disability_yrs == 0 ~ "Never Disabled",
				total_disability_yrs == length(trt_cols) ~ "Always Disabled",
				TRUE ~ paste(total_disability_yrs, "Years Disabled")
			)
		)
}

# Create participant flow table across waves
create_wave_flow_table <- function(data, baseline_wave, final_wave) {
	if (final_wave <= baseline_wave) {
		stop("`final_wave` must be greater than `baseline_wave`.")
	}

	censor_cols <- paste0("C_", baseline_wave:(final_wave - 1))
	missing_censor_cols <- setdiff(censor_cols, names(data))
	if (length(missing_censor_cols) > 0) {
		stop(
			"Missing censoring columns: ",
			paste(missing_censor_cols, collapse = ", ")
		)
	}

	baseline_n <- nrow(data)
	waves <- baseline_wave:final_wave
	n_present <- c(
		baseline_n,
		purrr::map_int(censor_cols, ~sum(data[[.x]] == 1, na.rm = TRUE))
	)
	n_censored <- c(NA_integer_, head(n_present, -1) - tail(n_present, -1))

	tibble::tibble(
		wave = waves,
		n_present = n_present,
		retained_pct = round(100 * n_present / baseline_n, 1),
		n_censored_since_previous_wave = n_censored,
		censored_since_previous_wave_pct = round(100 * n_censored / baseline_n, 1)
	)
}

# Plot Disability Scenarios
plot_disability_scenarios <- function(
	data,
	trt_cols,
	n_sample = 50,
	seed = 123
) {
	# Set seed for reproducible sampling
	set.seed(seed)

	# Take a random sample of individuals for visualization
	df_subset <- data |>
		tidyr::drop_na(dplyr::all_of(trt_cols)) |>
		dplyr::slice_sample(n = n_sample)

	sample_ids <- df_subset$id

	# Prep the 'Natural Course' data for the plot
	natural_plot <- df_subset |>
		dplyr::select(id, dplyr::all_of(trt_cols)) |>
		dplyr::mutate(scenario = "Natural Course")

	# Initialize containers for shifted scenarios
	ipsi_05_plot <- df_subset |> dplyr::select(id, dplyr::all_of(trt_cols))
	ipsi_075_plot <- df_subset |> dplyr::select(id, dplyr::all_of(trt_cols))

	# Apply the IPSI shift functions to each wave
	for (trt_node in trt_cols) {
		ipsi_05_plot[[trt_node]] <- shift_ipsi_05(df_subset, trt_node)
		ipsi_075_plot[[trt_node]] <- shift_ipsi_075(df_subset, trt_node)
	}

	# Label the shifted scenarios
	ipsi_05_plot <- ipsi_05_plot |>
		dplyr::mutate(scenario = "50% reduction in probability of disability")
	ipsi_075_plot <- ipsi_075_plot |>
		dplyr::mutate(scenario = "25% reduction in probability of disability")

	# Combine all three scenarios and pivot to long format for ggplot
	df_combined_plot <- dplyr::bind_rows(
		natural_plot,
		ipsi_05_plot,
		ipsi_075_plot
	) |>
		tidyr::pivot_longer(
			cols = dplyr::all_of(trt_cols),
			names_to = "wave",
			values_to = "status"
		) |>
		# Reformat wave for axis and scenarios for consistent ordering
		dplyr::mutate(
			wave = readr::parse_number(wave),
			scenario = factor(
				scenario,
				levels = c(
					"Natural Course",
					"25% reduction in probability of disability",
					"50% reduction in probability of disability"
				)
			),
			id = factor(id, levels = sample_ids)
		)

	# Generate the faceted tile plot
	ggplot2::ggplot(
		df_combined_plot,
		ggplot2::aes(x = wave, y = id, fill = factor(status))
	) +
		ggplot2::geom_tile(color = "white", linewidth = 0.1) +
		ggplot2::facet_wrap(~scenario) +
		ggplot2::scale_fill_manual(
			values = c("0" = "#E0E0E0", "1" = "#333333"),
			labels = c("No Disability", "Disabled")
		) +
		ggplot2::theme_minimal(base_family = "sans") +
		ggplot2::labs(
			x = "Wave",
			y = "Individual"
		) +
		# Remove Y-axis labels and grid for a cleaner 'barcode' look
		ggplot2::theme(
			axis.text.y = ggplot2::element_blank(),
			panel.grid = ggplot2::element_blank(),
			strip.text = ggplot2::element_text(face = "bold", size = 10),
			legend.position = "bottom",
			legend.title = ggplot2::element_blank()
		)
}

# Clean TMLE Variable Lists
clean_tmle_varlists <- function(
	data,
	waves = 18:21,
	baseline_stems = c("age", "sex", "educ", "country"),
	tv_stems = c(
		"eq_inc_w",
		"emp_status_w"
		,
		"remoteness_area_w",
		"marital_status_w"
	),
	exposure_stem = "disability_w"
) {
	all_vars <- names(data)
	
	# Identify baseline covariates using provided stems
	base <- purrr::keep(
		all_vars,
		~stringr::str_detect(.x, paste0("^", baseline_stems, collapse = "|"))
	)

	# Group time-varying covariates by wave (should exclude the outcome assessment wave)
	tv <- purrr::map(waves, function(wave) {
		combined_pattern <- paste(paste0(tv_stems, wave), collapse = "|")
		purrr::keep(all_vars, ~stringr::str_detect(.x, combined_pattern))
	})

	# Extract specific exposure variable for each wave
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

	# Return structured list for LMTP model consumption
	list(baseline_covs = base, tv_covs = tv, tv_exposure = tv_expo)
}

# Create Weighted Table 1 Stratified by Outcome
create_weighted_table1 <- function(
	data,
	outcome_var,
	vars,
	weight_var = "wt",
	var_labels = NULL,
	include_ci = TRUE,
	missing_group_label = "Censored",
	by_value_labels = NULL
) {
	by_chr <- dplyr::if_else(
		is.na(data[[outcome_var]]),
		missing_group_label,
		as.character(data[[outcome_var]])
	)
	by_levels <- unique(by_chr)
	if (is.null(by_value_labels)) {
		default_levels <- c("0", "1", missing_group_label)
		if (all(by_levels %in% default_levels)) {
			by_levels <- default_levels[default_levels %in% by_levels]
		} else {
			by_levels <- sort(by_levels)
		}
		by_labels <- by_levels
	} else {
		by_levels <- names(by_value_labels)
		by_levels <- by_levels[by_levels %in% by_chr]
		by_labels <- unname(by_value_labels[by_levels])
	}

	# Ensure factors are set and explicitly label missing/censored observations
	data_clean <- data |>
		dplyr::mutate(
			dplyr::across(tidyselect::where(is.character), as.factor),
			!!rlang::sym(outcome_var) := factor(
				by_chr,
				levels = by_levels,
				labels = by_labels
			)
		)

	# Apply descriptive labels for gtsummary output
	if (!is.null(var_labels)) {
		for (v in names(var_labels)) {
			if (v %in% names(data_clean)) {
				attr(data_clean[[v]], "label") <- var_labels[[v]]
			}
		}
	}

	# Filter variables to keep only those present and with non-zero variance in strata
	vars <- intersect(vars, names(data_clean))
	vars_to_keep <- purrr::keep(
		vars,
		~!any(
			tapply(data_clean[[.x]], data_clean[[outcome_var]], function(x) {
				sum(!is.na(x))
			}) ==
				0,
			na.rm = TRUE
		)
	)

	# Initialize survey design for weighted descriptive statistics
	svy_des <- survey::svydesign(
		ids = ~1,
		data = data_clean,
		weights = ~get(weight_var)
	)

	# Construct the summary table using gtsummary
	tb1 <- svy_des |>
		gtsummary::tbl_svysummary(
			by = dplyr::all_of(outcome_var),
			include = dplyr::all_of(vars_to_keep),
			statistic = list(
				gtsummary::all_categorical() ~ "{p}%",
				gtsummary::all_continuous() ~ "{mean} ({sd})"
			),
			digits = list(
				gtsummary::all_categorical() ~ 1
			),
			missing = "no"
		)

	if (isTRUE(include_ci)) {
		tb1 <- tb1 |>
			gtsummary::add_ci(pattern = "{stat} ({ci})")
	}

	tb1 <- tb1 |>
		gtsummary::modify_header(label = "**Variable**") |>
		gtsummary::bold_labels()

	# Convert to tibble and append sample sizes to column headers
	res <- gtsummary::as_tibble(tb1)

	n_by <- purrr::map_int(
		by_labels,
		~sum(data_clean[[outcome_var]] == .x, na.rm = TRUE)
	)

	if (ncol(res) == length(by_labels) + 1) {
		colnames(res) <- c(
			"Variable",
			paste0(
				by_labels,
				" (N=",
				prettyNum(n_by, big.mark = ","),
				")"
			)
		)
	}

	res
}

# Create weighted descriptive table stratified by wave-specific disability.
create_weighted_exposure_table1 <- function(
	data,
	exposure_var,
	vars,
	weight_var = "wt",
	var_labels = NULL
) {
	create_weighted_table1(
		data = data |>
			dplyr::filter(!is.na(.data[[exposure_var]])),
		outcome_var = exposure_var,
		vars = setdiff(vars, exposure_var),
		weight_var = weight_var,
		var_labels = var_labels,
		include_ci = FALSE,
		missing_group_label = "Missing exposure",
		by_value_labels = c(
			"0" = "No disability",
			"1" = "Disability",
			"Missing exposure" = "Missing exposure"
		)
	)
}

create_weighted_exposure_table1_by_wave <- function(
	data,
	waves,
	var_labels = NULL,
	weight_var = "wt"
) {
	wave_tables <- purrr::map(waves, function(wave) {
		exposure_var <- paste0("disability_w", wave)
		wave_vars <- c(
			"age",
			"sex",
			"educ",
			"country",
			"baseline_outcome",
			paste0("eq_inc_w", wave),
			paste0("emp_status_w", wave),
			paste0("remoteness_area_w", wave),
			paste0("marital_status_w", wave)
		)

		wave_table <- create_weighted_exposure_table1(
			data = data,
			exposure_var = exposure_var,
			vars = wave_vars,
			weight_var = weight_var,
			var_labels = var_labels
		)

		no_dis_n <- sub(".*\\(N=([^)]*)\\).*", "\\1", names(wave_table)[2])
		dis_n <- sub(".*\\(N=([^)]*)\\).*", "\\1", names(wave_table)[3])
		names(wave_table)[2:3] <- c("No disability", "Disability")

		dplyr::bind_rows(
			tibble::tibble(
				Variable = "N",
				`No disability` = no_dis_n,
				Disability = dis_n
			),
			wave_table
		) |>
			dplyr::mutate(
				Variable = dplyr::case_when(
					stringr::str_detect(Variable, "Equivalised Income") ~
						"__Equivalised Income__",
					stringr::str_detect(Variable, "Employment Status") ~
						"__Employment Status__",
					stringr::str_detect(Variable, "Remoteness Area") ~
						"__Remoteness Area__",
					stringr::str_detect(Variable, "Marital Status") ~
						"__Marital Status__",
					TRUE ~ Variable
				)
			) |>
			dplyr::rename(
				!!paste0("Wave ", wave, " - No disability") := `No disability`,
				!!paste0("Wave ", wave, " - Disability") := Disability
			)
	})

	purrr::reduce(wave_tables, dplyr::full_join, by = "Variable")
}

create_exposure_table1_flextable <- function(table_data) {
	header_map <- tibble::tibble(
		col_keys = names(table_data),
		wave = dplyr::if_else(
			col_keys == "Variable",
			"",
			sub(" - .*", "", col_keys)
		),
		group = dplyr::if_else(
			col_keys == "Variable",
			"Variable",
			sub(".* - ", "", col_keys)
		)
	)

	flextable::flextable(table_data) |>
		flextable::set_header_df(mapping = header_map, key = "col_keys") |>
		flextable::merge_h(part = "header") |>
		flextable::theme_booktabs() |>
		flextable::fontsize(size = 8, part = "all") |>
		flextable::bold(part = "header") |>
		flextable::align(align = "center", part = "all") |>
		flextable::align(j = 1, align = "left", part = "all") |>
		flextable::autofit()
}

# Impute Missing Values for LMTP Data using MICE
impute_lmtp_data_mice <- function(data, m = 10, maxit = 5, seed = 123) {
	# Separate metadata (IDs, weights, censoring) that should not be imputed
	exclude_vars <- c("id", "psu", "strata", "wt", "svy_wt", "long_wt")
	c_vars <- grep("^C_", names(data), value = TRUE, ignore.case = TRUE)
	obs_vars <- grep("^obs_", names(data), value = TRUE)
	meta_cols <- intersect(c(exclude_vars, c_vars, obs_vars), names(data))

	data_meta <- data |> dplyr::select(dplyr::all_of(meta_cols))
	
	# Prepare subset for imputation, ensuring characters are factors for MICE
	data_imp_subset <- data |>
		dplyr::select(-dplyr::any_of(meta_cols)) |>
		dplyr::mutate(
			dplyr::across(
				tidyselect::where(is.character),
				as.factor
			)
		)

	# Execute multivariate imputation by chained equations
	imp <- mice::mice(
		data_imp_subset,
		m = m,
		maxit = maxit,
		seed = seed,
		printFlag = FALSE
	)

	# Recombine metadata with each imputed dataset
	purrr::map(1:m, function(i) {
		completed <- mice::complete(imp, i)
		dplyr::bind_cols(completed, data_meta)
	})
}


# Compute Risk Ratio or Additive Contrasts for Individual LMTP Targets
compute_rr_contrasts <- function(ref_model, ..., type = "rr") {
	int_list <- list(...)

	# Map over each intervention scenario to calculate contrast relative to reference
	res_list <- purrr::map(int_list, function(int_model) {
		shift_label <- int_model$shift[1]
		M <- nrow(ref_model)

		# Case 1: Single imputation or pointwise estimate
		if (M == 1) {
			contrast_obj <- lmtp::lmtp_contrast(
				obs = int_model$est[[1]],
				ref = ref_model$est[[1]],
				type = type
			)
			est_theta <- contrast_obj$estimates$estimate
			est_se <- contrast_obj$estimates$std.error

			# Calculate 95% CI on the appropriate scale
			if (type == "rr") {
				est_low <- exp(
					log(est_theta) - stats::qnorm(0.975) * (est_se / est_theta)
				)
				est_high <- exp(
					log(est_theta) + stats::qnorm(0.975) * (est_se / est_theta)
				)
			} else {
				est_low <- est_theta - stats::qnorm(0.975) * est_se
				est_high <- est_theta + stats::qnorm(0.975) * est_se
			}
		} else {
			# Case 2: Multiple imputation pooled via Rubin's rules
			contrasts <- purrr::map2(
				int_model$est,
				ref_model$est,
				function(est_int, est_ref) {
					lmtp::lmtp_contrast(
						obs = est_int,
						ref = est_ref,
						type = type
					)
				}
			)

			# Accumulate point estimates and variance
			if (type == "rr") {
				pool_m <- purrr::map_dbl(contrasts, ~log(.x$estimates$estimate))
				se_pool_m <- purrr::map_dbl(
					contrasts,
					~.x$estimates$std.error / .x$estimates$estimate
				)
			} else {
				pool_m <- purrr::map_dbl(contrasts, ~.x$estimates$estimate)
				se_pool_m <- purrr::map_dbl(contrasts, ~.x$estimates$std.error)
			}

			# Apply Rubin's combination rules
			theta_bar <- mean(pool_m)
			W <- mean(se_pool_m^2) # Within-imputation variance
			B <- stats::var(pool_m)  # Between-imputation variance
			V_total <- W + (1 + 1 / M) * B
			se_pooled <- sqrt(V_total)

			# Transform back to final scale (RR or RD)
			if (type == "rr") {
				est_theta <- exp(theta_bar)
				est_low <- exp(theta_bar - stats::qnorm(0.975) * se_pooled)
				est_high <- exp(theta_bar + stats::qnorm(0.975) * se_pooled)
				est_se <- est_theta * se_pooled 
			} else {
				est_theta <- theta_bar
				est_low <- theta_bar - stats::qnorm(0.975) * se_pooled
				est_high <- theta_bar + stats::qnorm(0.975) * se_pooled
				est_se <- se_pooled
			}
		}

		# Format estimates and calculate E-values for Risk Ratios
		if (type == "rr") {
			e_val_res <- EValue::evalues.RR(
				est = est_theta,
				lo = est_low,
				hi = est_high
			)
			e_val_est <- e_val_res[2, "point"]
			e_val_ci <- max(e_val_res[2, c("lower", "upper")], na.rm = TRUE)

			est_format <- sprintf("%.2f", est_theta)
			ci_format <- sprintf("(%.2f, %.2f)", est_low, est_high)
			e_val_format <- sprintf("%.2f (%.2f)", e_val_est, e_val_ci)

			tibble::tibble(
				Intervention = shift_label,
				`Risk Ratio` = round(est_theta, 2),
				`Std. Error` = round(est_se, 2),
				`Formatted RR` = paste(est_format, ci_format),
				`E-value (CI limit)` = e_val_format
			)
		} else {
			est_format <- sprintf("%.3f", est_theta)
			ci_format <- sprintf("(%.3f, %.3f)", est_low, est_high)

			tibble::tibble(
				Intervention = shift_label,
				`Risk Difference` = round(est_theta, 3),
				`Std. Error` = round(est_se, 3),
				`Formatted RD` = paste(est_format, ci_format)
			)
		}
	})

	dplyr::bind_rows(res_list)
}


# Pool a Function of LMTP Estimates Across Imputations
# f receives one lmtp fit per regime for a single imputation and returns an influence-function
# estimate (arithmetic on fit$estimate propagates the delta-method variance); Rubin's rules pool.
pool_ife <- function(f, ...) {
	per_imp <- purrr::pmap(list(...), function(...) {
		fits <- purrr::map(list(...), ~.x$est[[1]])
		ife_est <- f(fits)
		tibble::tibble(est = ife_est@x, var = ife_est@std_error^2)
	}) |>
		dplyr::bind_rows()
	M <- nrow(per_imp)
	theta_bar <- mean(per_imp$est)
	se_pooled <- sqrt(mean(per_imp$var) + (1 + 1 / M) * stats::var(per_imp$est))
	tibble::tibble(
		estimate = theta_bar,
		std_error = se_pooled,
		conf_low = theta_bar - stats::qnorm(0.975) * se_pooled,
		conf_high = theta_bar + stats::qnorm(0.975) * se_pooled
	)
}

# Split a Pooled Model Tibble into Single-Imputation Rows
split_imputations <- function(model) {
	purrr::map(seq_len(nrow(model)), ~model[.x, ])
}
