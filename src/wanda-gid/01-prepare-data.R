# ---- Prepare the data ------------------------------------------------------
# Loads the cleaned German income data, applies the same transformations as in
# the original analysis (see german-income-data/README.rtf) and saves a small
# test subset that the MCMC scripts read from.

raw_data <- readRDS("src/wanda-gid/data/raw/GID_clean.rds")

# Remove observations with "labgrossia" <= 1200
raw_data <- subset(raw_data, labgrossia > 1200)

# Divide "labgrossia" by 10000 to make the scale more reasonable
raw_data$labgrossia <- raw_data$labgrossia / 10000

# Center the continuous covariates
raw_data$age <- raw_data$age - mean(raw_data$age)
raw_data$year <- raw_data$year - 2000
raw_data$expfapt <- raw_data$expfapt - mean(raw_data$expfapt)

# Convert "OW" to dummy encoding (1 = yes, 0 = no)
raw_data$OW <- ifelse(raw_data$OW == 1, 1, 0)

# ! For testing purposes only !
# Keep only the first N observations
#N = 1000
#raw_data <- head(raw_data, N)
# filename <- paste0("data/prepared/GID_", N, ".rds")

# ! For testing purposes only !
# Extract a subset of raw data with m observations per ror.
# There are at least 12 obs per ror.
m = 12
raw_data <- do.call(rbind, lapply(split(raw_data, raw_data$ror), head, m))
filename <- paste0("src/wanda-gid/data/prepared/GID_spatial_subset_", m, ".rds")

# Save the cleaned and prepared data to a new RDS file
saveRDS(raw_data, filename)
