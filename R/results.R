library(tidyverse)
library(targets)
# library(table1)
library(ggtext)
library(magrittr)
library(extrafont)
# loadfonts(device = "win") # Disabling for Mac user

source("R/functions.R")

res <- targets::tar_read(res_tmle_sl)

results_overall <- res |>
	dplyr::mutate(
		obs_vs_all_dis = purrr::map2(obs, all_dis_sl, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		}),
		obs_vs_non_dis = purrr::map2(obs, non_dis_sl, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		}),
		obs_vs_dis_75 = purrr::map2(obs, dis_75_or_more_sl, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		}),
		obs_vs_dis_50 = purrr::map2(obs, dis_50_or_more_sl, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		})
		# ,
		# non_vs_all_dis= map2(.x=non_dis_sl, .y=all_dis_sl, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or")),
		# non_vs_dis_75 = map2(.x=non_dis_sl, .y=dis_75_or_more_sl, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or")),
		# non_vs_dis_50 = map2(.x=non_dis_sl, .y=dis_50_or_more_sl, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or")),
		# non_vs_obs = map2(.x=all_dis_sl, .y=obs, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or")),
	) |>
	dplyr::select(imp, dplyr::contains("vs")) |>
	tidyr::pivot_longer(!c(imp), names_to = "contrast", values_to = "results") |>
	dplyr::mutate(results = purrr::map(results, \(x) x$vals)) |>
	tidyr::unnest(cols = c(results)) |>
	dplyr::group_by(contrast, .groups = "keep") |>
	pool_estimates(mi = 10)

res2 <- targets::tar_read(res_tmle_sl_strat)

results_age_stratified <- res2 |>
	dplyr::mutate(
		obs_vs_all_dis = purrr::map2(obs, all_dis, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		}),
		obs_vs_non_dis = purrr::map2(obs, non_dis, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		}),
		obs_vs_dis_75 = purrr::map2(obs, dis_75_or_more, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		}),
		obs_vs_dis_50 = purrr::map2(obs, dis_50_or_more, \(x, y) {
			lmtp::lmtp_contrast(y, ref = x, type = "or")
		})
		# ,
		# non_vs_all_dis= map2(.x=non_dis, .y=all_dis, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or")),
		# non_vs_dis_75 = map2(.x=non_dis, .y=dis_75_or_more, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or")),
		# non_vs_dis_50 = map2(.x=non_dis, .y=dis_50_or_more, ~lmtp::lmtp_contrast(.y,ref = .x, type = "or"))
	) |>
	dplyr::select(imp, age_group, dplyr::contains("vs")) |>
	tidyr::pivot_longer(
		!c(imp, age_group),
		names_to = "contrast",
		values_to = "results"
	) |>
	dplyr::mutate(results = purrr::map(results, \(x) x$vals)) |>
	tidyr::unnest(cols = c(age_group, results)) |>
	dplyr::mutate(
		age_group = dplyr::case_when(
			age_group == 1 ~ ">=65",
			age_group == 2 ~ "45-64",
			age_group == 3 ~ "25-44"
		)
	) |>
	dplyr::mutate(age_group = as.factor(age_group)) |>
	dplyr::group_by(contrast, age_group, .groups = "keep") |>
	pool_group_by(mi = 10)


descriptive_data <- targets::tar_read(imp_data) |>
	dplyr::mutate(
		age_3c = factor(
			age_3c,
			levels = c(1, 2, 3),
			labels = c(">=65", "45-64", "25-44"),
			ordered = TRUE
		),
		Attendance = factor(
			outcome,
			levels = c(0, 1),
			labels = c("Not attended", "Attended")
		),
		Disability = factor(
			dis_9,
			levels = c(0, 1),
			labels = c("No Dissability", "With Dissability")
		),
	) |>
	dplyr::filter(.imp == 1)


# table1::table1(~ Attendance | age_3c * Disability, data = descriptive_data, overall = FALSE)

ggplot2::ggplot(
	results_age_stratified,
	ggplot2::aes(x = theta, y = contrast, color = age_group, vline = 1)
) +
	ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.5)) +
	ggplot2::geom_errorbar(
		ggplot2::aes(xmin = conf.low, xmax = conf.high),
		width = 0.2,
		position = ggplot2::position_dodge(width = 0.5)
	) +
	ggplot2::geom_vline(xintercept = 1, linetype = "dashed") +
	ggplot2::labs(
		title = "Odds Ratio by Age Group and Comparison",
		x = "Comparison",
		y = "Odds Ratio"
	) +
	ggplot2::theme_classic(14) +
	ggplot2::theme(
		axis.title.x = ggplot2::element_text(size = 9),
		# axis.title.y = ggplot2::element_blank(),
		# axis.text.y = ggplot2::element_blank(),
		# axis.line.y = ggplot2::element_blank(),
		# axis.ticks.y = ggplot2::element_blank(),
		text = ggplot2::element_text(family = "serif")
	)


ggplot2::ggplot(
	results_overall,
	ggplot2::aes(x = theta, y = contrast, label = round(theta, 2, ))
) +
	ggplot2::geom_point() +
	ggplot2::geom_text(vjust = 2) +
	ggplot2::geom_errorbar(
		ggplot2::aes(xmin = conf.low, xmax = conf.high),
		width = 0.2
	) +
	ggplot2::geom_vline(xintercept = 1, linetype = "dashed") +
	ggplot2::labs(
		title = "Results for overall pop",
		x = "Comparison",
		y = "Odds Ratio"
	) +
	ggplot2::theme_classic(14) +
	ggplot2::theme(
		axis.title.x = ggplot2::element_text(size = 9),
		# axis.title.y = ggplot2::element_blank(),
		# axis.text.y = ggplot2::element_blank(),
		# axis.line.y = ggplot2::element_blank(),
		# axis.ticks.y = ggplot2::element_blank(),
		text = ggplot2::element_text(family = "serif")
	)


plot_or <- function(df) {
	df_pr <- res_pr |> dplyr::select(contrast, `PR [95% CI]`)

	what_ifs <- c(
		"Reduce absolute poverty by 10%",
		"Reduce absolute poverty by 25%",
		"Reduce absolute poverty by 50%",
		"Reduce relative poverty by 10%",
		"Reduce relative poverty by 25%",
		"Reduce relative poverty by 50%"
	)
	cont <- df_pr$contrast

	v <- purrr::set_names(x = what_ifs, nm = cont)
	options(digits = 4)
	d <- df_pr |>
		# (?s)<- allow matching of dot (.)   //d <- matches number.  //d+ <- matches one or more numbers
		dplyr::mutate(
			col = stringr::str_extract_all(`PR [95% CI]`, "(?s)(\\d\\.\\d+)")
		) |>
		dplyr::select(contrast, col) |>
		tidyr::unnest_wider(
			c(col),
			names_repair = ~ c(
				"contrast",
				"theta",
				"conf.low",
				"conf.high"
			),
			names_sep = ""
		) |>
		# mutate(across(-contrast, as.numeric)) %>%
		# mutate(across(where(is.numeric), ~ num(., digits = 2))) %>%
		dplyr::mutate(
			contrast = dplyr::recode(contrast, !!!v),
			pop_est = res_add$`Population Estimate`
		)

	x_tics <- purrr::set_names(what_ifs, cont)
	xmin <- min(as.numeric(d$conf.low))
	xmax <- max(as.numeric(d$conf.high))
	ymax <- unique(d$contrast) |> length()

	d |>
		dplyr::mutate(
			int = dplyr::case_when(
				stringr::str_detect(
					contrast,
					"absolute"
				) ~ "Absolute poverty interventions",
				stringr::str_detect(
					contrast,
					"relative"
				) ~ "Relative poverty Interventions"
			),
			contrast = dplyr::recode(contrast, !!!x_tics),
			contrast = factor(contrast),
			contrast = fct_reorder(contrast, as.numeric(theta)),
			pop_est = fct_reorder(factor(pop_est), as.numeric(theta))
		) |>
		ggplot2::ggplot(ggplot2::aes(
			x = as.numeric(theta),
			y = contrast,
			xmin = as.numeric(conf.low),
			xmax = as.numeric(conf.high),
			label = round(as.numeric(theta), 2),
			color = int,
			shape = int
		)) +
		ggplot2::geom_errorbar(
			size = 0.5,
			width = 0.15
		) +
		ggplot2::geom_point() +
		ggplot2::geom_text(
			nudge_y = 0.2,
			size = 3,
			show.legend = FALSE,
			color = "black"
		) +
		ggplot2::geom_text(
			ggplot2::aes(x = xmax + 0.1, label = pop_est),
			size = 2.5,
			color = "blue",
			hjust = "left"
		) +
		ggplot2::annotate(
			geom = "text",
			label = "Averted prevalence cases at population level",
			x = xmax + 0.1,
			y = 6.3,
			size = 2.5,
			hjust = "left",
			color = "blue"
		) +
		ggplot2::geom_segment(
			ggplot2::aes(x = 1, y = 0, xend = 1, yend = ymax + 0.3),
			color = "grey60",
			linetype = "dashed"
		) +
		ggplot2::xlab(
			"Prevalence Ratio for Frequent Dental Pain \n(Error bars indicate 95% CI)"
		) +
		ggplot2::theme_classic() +
		ggplot2::guides(color = ggplot2::guide_legend(nrow = 1)) +
		# scale_color_manual(values= c("#030303", "#7A7A7A", "#7A7A7B"))+
		ggplot2::theme(
			axis.text.y = ggplot2::element_text(hjust = 1),
			legend.background = ggplot2::element_blank(),
			legend.justification = "left",
			legend.position = c(-0.01, 1),
			legend.title = ggplot2::element_blank(),
			panel.grid.major.y = ggplot2::element_line(
				color = "grey95",
				linetype = "dashed"
			),
			# legend.direction = "horizontal",
			axis.title.y = ggplot2::element_blank()
		) +
		ggplot2::annotate("text", x = 0.35, y = ymax + 0.4, label = "What if:") +
		ggplot2::coord_cartesian(xlim = c(0.5, 1.57), clip = "off")

	ggplot2::ggsave(
		"figures/rr_plot_R1.pdf",
		device = "pdf",
		width = 6,
		height = 7.5,
		dpi = 900
	)
}


get_or_plot <- function(
	data,
	table_text_size = 3,
	title_test_size = 11,
	add_g = NULL,
	add_t = NULL,
	title_xcord = 0.03,
	title_ycord = 0.2,
	column_space = c(-0.1, 0.05, 0.1)
) {
	# library(magrittr, quietly = T) # Moved to top
	# library(extrafont) # Moved to top
	# loadfonts(device = "win") # Suspicious for Mac user, disabling.

	tmp <- data |>
		dplyr::mutate(
			estimand = forcats::fct_reorder(estimand, dplyr::desc(theta)) |>
				forcats::fct_recode(
					"Observed vs Edentate" = "observed_vs_edentulous",
					"Observed vs 1-9 teeth" = "observed_vs_`1_to_9`",
					"Observed vs 10-19 teeth" = "observed_vs_`10_to_19`",
					"Observed vs <=20 teeth" = "observed_vs_`20_or_more`",
					"Observed vs One step down" = "observed_vs_one_stepdown",
					"Observed vs Two steps down" = "observed_vs_two_stepdown"
				)
		) |>
		dplyr::mutate(size = abs(ref - shift)) |>
		dplyr::mutate(
			or_ci = stringr::str_c(
				"OR=",
				round(theta, 2),
				" [95% CI:",
				format(conf.low, digits = 2),
				"-",
				round(conf.high, digits = 2),
				", p=",
				format(p.value),
				"]"
			)
		)

	g1 <- ggplot2::ggplot(
		tmp,
		ggplot2::aes(
			x = as.numeric(theta),
			xmin = as.numeric(conf.low),
			xmax = as.numeric(conf.high),
			y = estimand
		)
	) +
		ggplot2::geom_point(
			ggplot2::aes(size = size),
			shape = 22,
			fill = "darkblue"
		) +
		ggplot2::geom_errorbarh(height = 0.1, size = 0.1) +
		ggplot2::geom_vline(
			xintercept = 1,
			linetype = "longdash",
			colour = "black"
		) +
		# scale_x_continuous(trans="log10", breaks= breaks)+
		ggplot2::xlab("Odds ratio for social participation in 2016 (95% CI)") +
		ggplot2::theme_classic(14) +
		ggplot2::theme(
			axis.title.x = ggplot2::element_text(size = 9),
			axis.title.y = ggplot2::element_blank(),
			axis.text.y = ggplot2::element_blank(),
			axis.line.y = ggplot2::element_blank(),
			axis.ticks.y = ggplot2::element_blank(),
			text = ggplot2::element_text(family = "serif"),
			legend.position = "none"
		)

	t1 <- ggplot2::ggplot(
		tmp,
		ggplot2::aes(x = as.numeric(theta), y = estimand)
	) +
		ggplot2::annotate(
			"text",
			x = column_space[1],
			y = tmp$estimand,
			label = tmp[, "estimand"],
			hjust = 0,
			size = table_text_size
		) +
		ggplot2::annotate(
			"text",
			x = column_space[2],
			y = tmp$estimand,
			label = tmp[, "or_ci"],
			hjust = 1,
			size = table_text_size
		) +
		# annotate("text", x = column_space[1], y = 6.5,
		#          label="Contrast of estimates", hjust=0, size=7)+
		# annotate("text", x = column_space[3], y = tmp$estimand, label=res[,7],hjust=1, size=table_text_size)+
		ggplot2::theme_classic(14) +
		ggplot2::theme(
			axis.title.x = ggplot2::element_text(colour = "white"),
			axis.text.x = ggplot2::element_text(colour = "white"),
			axis.title.y = ggplot2::element_blank(),
			axis.text.y = ggplot2::element_blank(),
			axis.ticks.y = ggplot2::element_blank(),
			text = ggplot2::element_text(family = "serif"),
			line = ggplot2::element_blank()
		)

	g1 <- g1 + add_g
	t1 <- t1 + add_t

	ge <- gridExtra::grid.arrange(
		t1,
		g1,
		ncol = 2,
		widths = c(3, 2),
		top = grid::textGrob(
			"Contrast of TMLE estimates for social participation in 2016: OR,95% CI, p-value ",
			x = title_xcord,
			y = title_ycord,
			gp = grid::gpar(fontsize = title_test_size),
			just = "left"
		)
	)
	ge
}
