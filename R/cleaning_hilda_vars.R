

#' Clean Education Variable
#'
#' @param x A numeric vector representing highest education level (1-10)
#' @return A character vector with levels: "Bachelor or above", "HS or dip", "Less than HS", or NA
#' @export
clean_education <- function(x) {
  dplyr::case_when(
    is.na(x) | x == 10 ~ NA_character_,
    x < 4 ~ "Bachelor or above",
    x > 3 & x < 9 ~ "HS or dip",
    .default = "Less than HS"
  )
}

#' Clean Country of Birth
#'
#' @param x A numeric vector representing country code
#' @return A character vector: "AU", "NZ", "UK", "Other", or NA
#' @export
clean_country <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x == 1101 ~ "AU",
    x == 1201 ~ "NZ",
    x == 2100 ~ "UK",
    .default = "Other"
  )
}     


#' Clean Employment Status
#'
#' @param x A numeric vector (1=Employed, 2=Unemployed, 3=NILF)
#' @return A character vector: "Employed", "Unemployed", "Not in labor force", or NA
#' @export
clean_employment_status <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x == 1 ~ "Employed",
    x == 2 ~ "Unemployed",
    x == 3 ~ "Not in labor force"
  )
}

#' Clean Remoteness Area
#'
#' @param x A numeric vector (0-4)
#' @return A character vector describing remoteness
#' @export
clean_remoteness_area <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x == 0 ~ "Major City",
    x == 1 ~ "Inner Regional Australia",
    x == 2 ~ "Outer Regional Australia",
    .default = "Remote Australia"
  )
}

#' Clean Marital Status
#'
#' @param x A numeric vector (1-6)
#' @return A character vector: "Married", "De facto", "Separated or widowed", "Never married", or NA
#' @export
clean_marital_status <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x == 1 ~ "Married",
    x == 2 ~ "De facto",
    x == 3 | x == 4 | x == 5 ~ "Seperated or widowed",
    x == 6 ~ "Never married"
  )
}


