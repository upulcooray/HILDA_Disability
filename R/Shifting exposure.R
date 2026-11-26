# Static Interventions ---------------------------------------------------------

# Natural course
obs <- function(data, trt) {
	data[[trt]]
}

# All disability
all_dis <- function(data, trt) {
	rep(1, nrow(data))
}

# No disability
non_dis <- function(data, trt) {
	rep(0, nrow(data))
}


# Dynamic Interventions (MTPs) -------------------------------------------------

# lmtp::ipsi(): delta is a risk ratio. Delta = 0.5 halves the conditional probability of disability
# (keeps the observed exposure with probability 0.5, otherwise sets no disability); it is not an odds shift
shift_ipsi_05 <- lmtp::ipsi(0.5)

# lmtp::ipsi(): Delta = 0.75 reduces the conditional probability of disability by 25%
shift_ipsi_075 <- lmtp::ipsi(0.75)



# Joint Interventions on Disability and Income ----------------------------------

# Disability-linked income top-up. At wave t, people who reported disability at wave t - 1
# receive up to s dollars of equivalised income, capped at u; incomes are never reduced.
# dis_shift optionally shifts disability at the same time point (e.g. shift_ipsi_05, non_dis).
# Used with a multivariate trt list, where lmtp passes the column names for one time point.
income_regime <- function(s = 0, u = Inf, dis_shift = NULL) {
	function(data, trt) {
		out <- list()
		for (v in trt) {
			if (startsWith(v, "eq_inc_w")) {
				prev <- data[[paste0("disability_w", readr::parse_number(v) - 1)]]
				a <- data[[v]]
				out[[v]] <- ifelse(prev == 1, pmax(a, pmin(a + s, u)), a)
			} else {
				out[[v]] <- if (is.null(dis_shift)) data[[v]] else dis_shift(data, v)
			}
		}
		out
	}
}
