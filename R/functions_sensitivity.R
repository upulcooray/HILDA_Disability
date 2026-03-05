#' Impute Missing Values for LMTP Data using MICE
#' @export
impute_lmtp_data_mice <- function(data, m = 5, maxit = 5, seed = 123) {
	# Identify meta columns to exclude from imputation but keep in data
	exclude_vars <- c("id", "psu", "strata", "wt", "svy_wt", "long_wt")
	c_vars <- grep("^C_", names(data), value = TRUE, ignore.case = TRUE)
	obs_vars <- grep("^obs_", names(data), value = TRUE)
	meta_cols <- intersect(c(exclude_vars, c_vars, obs_vars), names(data))

	data_meta <- data |> dplyr::select(dplyr::all_of(meta_cols))
	data_imp_subset <- data |>
		dplyr::select(-dplyr::any_of(meta_cols)) |>
		dplyr::mutate(
			dplyr::across(
				tidyselect::where(is.character),
				as.factor
			)
		)

	imp <- mice::mice(data_imp_subset, m = m, maxit = maxit, seed = seed, printFlag = FALSE)

	# Return a list of completed datasets with meta columns rejoined
	purrr::map(1:m, function(i) {
		completed <- mice::complete(imp, i)
		dplyr::bind_cols(completed, data_meta)
	})
}

#' Process Cohort Data (Dynamic Wave Range)
#' @export
process_cohort_data <- function(
	data,
	base,
	end,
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
			sex = dplyr::if_else(
				!!rlang::sym(paste0("sex_w", base)) == 1,
				"M",
				"F"
			),
			baseline_outcome = !!rlang::sym(paste0(outcome_stem, base)),

			educ = clean_education(!!rlang::sym(paste0("edu_highest_w", base))),
			country = clean_country(!!rlang::sym(paste0("country_w", base))),

			dplyr::across(
				dplyr::starts_with("emp_status"),
				clean_employment_status
			),
			dplyr::across(
				dplyr::starts_with("remoteness_area"),
				clean_remoteness_area
			),
			dplyr::across(
				dplyr::starts_with("marital_status"),
				clean_marital_status
			),

			outcome = !!rlang::sym(paste0(outcome_stem, end)),
			long_wt = !!rlang::sym(paste0("wlr", letters[base], letters[end])),

			# Create backup of observed exposure for reference in MTPs
			dplyr::across(
				dplyr::starts_with(exposure_stem),
				~.x,
				.names = "obs_{.col}"
			)
		)

	# Extract dropout pattern and last wave observed within range
	data_processed$last_wave_obs <- purrr::map_int(data_processed$ivwptn, function(ptn) {
		chars <- strsplit(ptn, "")[[1]]
		len <- length(chars)
		range_end <- min(end, len)
		relevant <- chars[base:range_end]
		obs_idx <- which(relevant == "X")
		if (length(obs_idx) == 0) return(base - 1)
		return(base + max(obs_idx) - 1)
	})

	# Add Censoring indicators C_w
	for (w in base:(end - 1)) {
		data_processed[[paste0("C_", w)]] <- dplyr::if_else(data_processed$last_wave_obs > w, 1, 0)
	}
	data_processed[[paste0("C_", end)]] <- dplyr::if_else(data_processed$last_wave_obs == end, 1, 0)

	data_processed <- data_processed |>
		dplyr::filter(long_wt > 0) |>
		dplyr::mutate(
			is_missing_baseline = dplyr::if_any(
				dplyr::all_of(c(baseline_vars, "baseline_outcome")),
				is.na
			),
			exclude_reason = dplyr::if_else(
				is_missing_baseline,
				"Missing Baseline",
				NA_character_
			),
			exclude_flag = is_missing_baseline
		)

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

	list(
		analytic = analytic_clean,
		all_covariates = c(baseline_vars, unlist(purrr::map(base:end, ~ paste0(tv_var_stems, .x)))),
		long_wts = analytic_clean$wt,
		svy_wts = analytic_clean$svy_wt
	)
}
