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

# IPSI: Delta = 0.5 (Halve the odds of disability)
shift_ipsi_05 <- lmtp::ipsi(0.5)

# IPSI: Delta = 0.75 (Reduce odds of disability by 25%)
shift_ipsi_075 <- lmtp::ipsi(0.75)

