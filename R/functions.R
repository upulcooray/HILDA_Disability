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
		dplyr::mutate(scenario = "50% reduction in odds of disability")
	ipsi_075_plot <- ipsi_075_plot |>
		dplyr::mutate(scenario = "25% reduction in odds of disability")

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
					"25% reduction in odds of disability",
					"50% reduction in odds of disability"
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
	
	# Identify baseline covariates using provided stems
	base <- purrr::keep(
		all_vars,
		~stringr::str_detect(.x, paste0("^", baseline_stems, collapse = "|"))
	)

	# Group time-varying covariates by wave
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
	var_labels = NULL
) {
	# Ensure factors are set and explicitly label censored observations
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
			missing = "no"
		) |>
		gtsummary::add_ci(pattern = "{stat} ({ci})") |>
		gtsummary::modify_header(label = "**Variable**") |>
		gtsummary::bold_labels()

	# Convert to tibble and append sample sizes to column headers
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

# Impute Missing Values for LMTP Data using MICE
impute_lmtp_data_mice <- function(data, m = 5, maxit = 5, seed = 123) {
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
