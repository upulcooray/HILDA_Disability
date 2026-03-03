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

#' Smart Reduction of Disability Duration
#'
#' For each individual:
#' - If total disability duration <= n_to_remove: remove all disability.
#' - If total disability duration > n_to_remove: randomly remove n_to_remove years.
#'
#' @param data Dataframe passed by LMTP (contains obs_disability_w* columns)
#' @param trt Character name of current treatment node (e.g., "disability_w17")
#' @param n_to_remove Number of years to remove
shift_reduce_smart <- function(data, trt, n_to_remove) {
	# 1. Identify all observed disability columns
	obs_cols <- names(data)[grepl("^obs_disability_w", names(data))]

	# 2. Extract wave number for the current treatment
	current_wave <- as.numeric(gsub("\\D", "", trt))

	# 3. Perform row-wise calculation
	# We use a matrix for speed, but sampling still requires a loop/apply
	obs_mat <- as.matrix(data[, obs_cols])
	ids <- data$id

	# Result vector
	shifted_trt <- numeric(nrow(data))

	for (i in 1:nrow(data)) {
		# Which waves (full wave numbers) had disability observed?
		dis_waves <- as.numeric(gsub(
			"\\D",
			"",
			obs_cols[which(obs_mat[i, ] == 1)]
		))

		# If the current wave wasn't a disability wave anyway, return 0
		if (!(current_wave %in% dis_waves)) {
			shifted_trt[i] <- 0
			next
		}

		# If the current wave IS a disability wave:
		if (length(dis_waves) <= n_to_remove) {
			# Remove all
			shifted_trt[i] <- 0
		} else {
			# Remove N randomly
			set.seed(ids[i]) # Stable sampling across wave calls
			remove_waves <- sample(dis_waves, size = n_to_remove)

			if (current_wave %in% remove_waves) {
				shifted_trt[i] <- 0
			} else {
				shifted_trt[i] <- 1
			}
		}
	}

	shifted_trt
}

# Modified Treatment Policy 1: Reduce disability by up to 2 years
shift_p2 <- function(data, trt) {
	shift_reduce_smart(data, trt, n_to_remove = 2)
}

# Modified Treatment Policy 2: Reduce disability by up to 3 years
shift_p3 <- function(data, trt) {
	shift_reduce_smart(data, trt, n_to_remove = 3)
}
