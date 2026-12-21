packages <- read.csv("verification/R_versions.csv", colClasses = "character")
libs <- installed.packages()
packages$Installed <- libs[match(packages$Package, rownames(libs)), "Version"]
print(packages, row.names = FALSE)
if (anyNA(packages$Installed)) {
  stop("Missing packages: ", paste(packages$Package[is.na(packages$Installed)], collapse = ", "))
}
if (any(packages$Installed != packages$Version)) warning("Package versions differ from the study environment")
