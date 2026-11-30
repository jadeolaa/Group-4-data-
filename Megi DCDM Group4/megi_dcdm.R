# DCDM Group 4 - Data Cleaning
#
# This script checks and cleans five columns:
# allele_symbol
# analysis_id
# lacz_blood
# lacz_heart
# lacz_skeletal_muscle
#
# Section 1: Import and inspect the data


data <- read.csv(file.choose())
dim(data)
names(data)


# Section 2: Initial allele_symbol checks
# Check missing values, allele names and gene identifiers
# Identify possible inconsistencies before cleaning

head(data$allele_symbol, 10)
sum(is.na(data$allele_symbol))
head(data[is.na(data$allele_symbol),
          c("gene_symbol", "allele_symbol")], 10)
unique(data[data$gene_symbol == "Dbn1" &
              !is.na(data$gene_symbol),
            c("gene_symbol", "allele_symbol")])
table(data$allele_symbol[
  data$allele_symbol %in% c(
    "Dbn1<tm1a(KOMP)Wtsi>",
    "Dbn1<tm1b(KOMP)Wtsi>"
  )
])
head(
  data[data$gene_symbol == "Dbn1" & !is.na(data$gene_symbol),
       c("gene_accession_id", "gene_symbol", "allele_symbol")],
  10
)
unique(data$gene_accession_id[
  data$gene_symbol == "Dbn1" &
	    !is.na(data$gene_symbol)
])
length(unique(data$allele_symbol))
class(data$allele_symbol)

# Section 3: Check analysis_id
# Identify missing values and incorrectly formatted IDs
# Check for errors before correcting them

class(data$analysis_id)
sum(is.na(data$analysis_id))
head(data$analysis_id, 10)
sum(
  !grepl("^an[0-9]+$", data$analysis_id) &
    !is.na(data$analysis_id)
)
data[
  !is.na(data$analysis_id) &
    !grepl("^an[0-9]+$", data$analysis_id),
  c("gene_symbol", "analysis_id")
]
sum(data$analysis_id == "an9993905564", na.rm = TRUE)
data[28270, c("gene_symbol", "analysis_id", "file_name", "file_status")]

# Section 4: Clean and validate lacZ tissue expression
# Check blood, heart and skeletal muscle values
# Standardise labels using the permitted SOP categories

table(data$lacz_blood, useNA = "ifany")
sum(is.na(data$lacz_blood))
head(sort(table(data$lacz_blood), decreasing = TRUE), 15)
length(unique(data$lacz_blood))
sop <- read.csv(file.choose())
sop[sop$dataField == "lacz_blood", ]
sop[sop$dataField == "lacz_*", ]
clean_data <- data
valid_lacz <- c(
  "No data",
  "ambiguous",
  "expression",
  "imageOnly",
  "no expression",
  "tissue not available"
)
sum(
  !data$lacz_blood %in% valid_lacz &
    !is.na(data$lacz_blood)
)
invalid_blood <- data$lacz_blood[
  !is.na(data$lacz_blood) &
    !data$lacz_blood %in% valid_lacz
]

head(sort(table(invalid_blood), decreasing = TRUE), 20)

clean_data$lacz_blood[
  tolower(clean_data$lacz_blood) == "no data" &
    !is.na(clean_data$lacz_blood)
] <- "No data"
table(clean_data$lacz_blood[
  tolower(clean_data$lacz_blood) == "no data"
])
sum(
  !is.na(clean_data$lacz_blood) &
    !clean_data$lacz_blood %in% valid_lacz
)
head(
  unique(clean_data$lacz_blood[
    !is.na(clean_data$lacz_blood) &
      !clean_data$lacz_blood %in% valid_lacz
  ]),
  30
)

blood_test <- gsub("[^[:alnum:] ]", "", clean_data$lacz_blood)

blood_test <- trimws(blood_test)
sum(
  !is.na(blood_test) &
    !blood_test %in% valid_lacz
)
table(
  blood_test[
    !is.na(blood_test) &
      !blood_test %in% valid_lacz
  ]
)
blood_test <- tolower(blood_test)
blood_test[blood_test == "no data"] <- "No data"

blood_test[blood_test == "imageonly"] <- "imageOnly"
sum(
  !is.na(blood_test) &
    !blood_test %in% valid_lacz
)
head(sort(table(blood_test), decreasing = TRUE), 10)
sum(
  !is.na(blood_test) &
    !blood_test %in% valid_lacz
)
sum(is.na(data$lacz_blood))
sum(is.na(blood_test))
sum(data$lacz_blood != blood_test, na.rm = TRUE)

clean_data$lacz_blood <- blood_test
table(clean_data$lacz_blood, useNA = "ifany")
changes_blood <- unique(data.frame(
  original = data$lacz_blood,
  cleaned = clean_data$lacz_blood
))

changes_blood <- changes_blood[
  !is.na(changes_blood$original) &
    changes_blood$original != changes_blood$cleaned,
]


sum(is.na(data$lacz_heart))

length(unique(data$lacz_heart))

sum(
  !is.na(data$lacz_heart) &
    !data$lacz_heart %in% valid_lacz
)
heart_test <- gsub("[^[:alnum:] ]", "", data$lacz_heart)

heart_test <- trimws(heart_test)
sum(
  !is.na(heart_test) &
    !heart_test %in% valid_lacz
)

table(
  heart_test[
    !is.na(heart_test) &
      !heart_test %in% valid_lacz
  ]
)
heart_test <- tolower(heart_test)
heart_test[heart_test == "no data"] <- "No data"
heart_test[heart_test == "imageonly"] <- "imageOnly"
sum(
  !is.na(heart_test) &
    !heart_test %in% valid_lacz
)
sum(is.na(data$lacz_heart))
sum(is.na(heart_test))
sum(data$lacz_heart != heart_test, na.rm = TRUE)
changes_heart <- unique(data.frame(
  original = data$lacz_heart,
  cleaned = heart_test
))

changes_heart <- changes_heart[
  !is.na(changes_heart$original) &
    changes_heart$original != changes_heart$cleaned,
]

clean_data$lacz_heart <- heart_test

table(clean_data$lacz_heart, useNA = "ifany")

sum(is.na(data$lacz_skeletal_muscle))

length(unique(data$lacz_skeletal_muscle))

sum(
  !is.na(data$lacz_skeletal_muscle) &
    !data$lacz_skeletal_muscle %in% valid_lacz
)
muscle_test <- gsub(
  "[^[:alnum:] ]",
  "",
  data$lacz_skeletal_muscle
)

muscle_test <- trimws(muscle_test)
sum(
  !is.na(muscle_test) &
    !muscle_test %in% valid_lacz
)
table(
  muscle_test[
    !is.na(muscle_test) &
      !muscle_test %in% valid_lacz
  ]
)

muscle_test <- tolower(muscle_test)

muscle_test[muscle_test == "no data"] <- "No data"
muscle_test[muscle_test == "imageonly"] <- "imageOnly"

sum(!is.na(muscle_test) & !muscle_test %in% valid_lacz)
sum(is.na(data$lacz_skeletal_muscle))
sum(is.na(muscle_test))
sum(data$lacz_skeletal_muscle != muscle_test, na.rm = TRUE)

changes_muscle <- unique(data.frame(
  original = data$lacz_skeletal_muscle,
  cleaned = muscle_test
))

changes_muscle <- changes_muscle[
  !is.na(changes_muscle$original) &
    changes_muscle$original != changes_muscle$cleaned,
]



clean_data$lacz_skeletal_muscle <- muscle_test

table(clean_data$lacz_skeletal_muscle, useNA = "ifany")

clean_data[28270, c("analysis_id", "file_name")]

# Correct the ID only if the filename matches
if (clean_data$file_name[28270] == "an9993905564.csv") {
  clean_data$analysis_id[28270] <- "an9993905564"
}
clean_data[
  is.na(clean_data$analysis_id),
  c("gene_symbol", "analysis_id", "file_name", "file_status")
]

sop[sop$dataField == "allele_symbol", ]
sum(
  !is.na(data$allele_symbol) &
    (
      nchar(data$allele_symbol) < 10 |
        nchar(data$allele_symbol) > 35
    )
)

sum(
  !is.na(data$allele_symbol) &
    !is.na(data$gene_symbol) &
    !startsWith(
      data$allele_symbol,
      paste0(data$gene_symbol, "<")
    )
)

mismatch_alleles <- data[
  !is.na(data$allele_symbol) &
    !is.na(data$gene_symbol) &
    !startsWith(
      data$allele_symbol,
      paste0(data$gene_symbol, "<")
    ),
  c("gene_symbol", "allele_symbol")
]

head(mismatch_alleles, 20)

allele_prefix <- sub("<.*", "", data$allele_symbol)

head(
  data.frame(
    gene_symbol = data$gene_symbol,
    allele_prefix = allele_prefix
  ),
  10
)

sum(
  !is.na(data$gene_symbol) &
    !is.na(allele_prefix) &
    data$gene_symbol != allele_prefix
)

alleles <- data$allele_symbol

opening_angle <- nchar(alleles) -
  nchar(gsub("<", "", alleles, fixed = TRUE))

closing_angle <- nchar(alleles) -
  nchar(gsub(">", "", alleles, fixed = TRUE))
opening_round <- nchar(alleles) -
  nchar(gsub("(", "", alleles, fixed = TRUE))

closing_round <- nchar(alleles) -
  nchar(gsub(")", "", alleles, fixed = TRUE))

sum(
  !is.na(alleles) &
    (opening_angle != closing_angle |
       opening_round != closing_round)
)

bracket_errors <- data[
  !is.na(alleles) &
    (opening_angle != closing_angle |
       opening_round != closing_round),
  c("gene_symbol", "allele_symbol")
]

head(bracket_errors, 20)

unique(
  data$allele_symbol[
    data$gene_symbol == "Dbn1" &
      !is.na(data$allele_symbol) &
      opening_angle == closing_angle &
      opening_round == closing_round
  ]
)[1:20]

sum(data$gene_symbol == "Dbn1", na.rm = TRUE)

sum(
  data$gene_symbol == "Dbn1" &
    is.na(data$allele_symbol),
  na.rm = TRUE
)


data[
  data$gene_symbol == "Dbn1" &
    !is.na(data$gene_symbol) &
    is.na(data$allele_symbol),
  c("gene_accession_id", "analysis_id", "file_name")
]

sum(
  is.na(data$allele_symbol) &
    !is.na(data$gene_symbol)
)
sum(
  grepl("[@#$%!&*^_+]", data$allele_symbol),
  na.rm = TRUE
)

flagged_alleles <-
  !is.na(data$allele_symbol) &
  (
    (!is.na(data$gene_symbol) &
       !startsWith(data$allele_symbol,
                   paste0(data$gene_symbol, "<"))) |
      opening_angle != closing_angle |
      opening_round != closing_round |
      grepl("[@#$%!&*^_+]", data$allele_symbol)
  )

sum(flagged_alleles, na.rm = TRUE)


allele_review <- data[
  !is.na(flagged_alleles) & flagged_alleles,
  c("gene_accession_id", "gene_symbol", "allele_symbol")
]

head(allele_review, 20)

sum(
  !is.na(data$allele_symbol) &
    grepl("[@#$%!&*^_+]", data$allele_symbol) &
    opening_angle == closing_angle &
    opening_round == closing_round,
  na.rm = TRUE
)

sum(
  !is.na(data$allele_symbol) &
    grepl("[@#$%!&*^_+]", data$allele_symbol) &
    !is.na(data$gene_symbol) &
    startsWith(
      data$allele_symbol,
      paste0(data$gene_symbol, "<")
    ) &
    opening_angle == closing_angle &
    opening_round == closing_round,
  na.rm = TRUE
)

head(
  sort(table(data$allele_symbol[
    data$gene_symbol == "Ap4e1"
  ]), decreasing = TRUE),
  15
)

allele_qc <- data.frame(
  analysis_id = data$analysis_id,
  gene_symbol = data$gene_symbol,
  original_allele = data$allele_symbol,
  needs_review = is.na(data$allele_symbol) |
    flagged_alleles
)
table(allele_qc$needs_review)


head(clean_data[, c(
  "allele_symbol",
  "analysis_id",
  "lacz_blood",
  "lacz_heart",
  "lacz_skeletal_muscle"
)])


# Remove suspicious characters from a temporary copy
allele_candidate <- gsub(
  "[@#$%!&*^_+]",
  "",
  data$allele_symbol
)

# Reference values that passed our initial checks
reference <- paste(
  data$gene_accession_id[!flagged_alleles & !is.na(flagged_alleles)],
  data$allele_symbol[!flagged_alleles & !is.na(flagged_alleles)]
)

# Identify corrections supported by those reference values
safe_fix <- !is.na(data$allele_symbol) &
  allele_candidate != data$allele_symbol &
  paste(data$gene_accession_id, allele_candidate) %in% reference

# Apply supported corrections
clean_data$allele_symbol[safe_fix] <- allele_candidate[safe_fix]

# Count corrections
sum(safe_fix, na.rm = TRUE)


head(
  data.frame(
    original = data$allele_symbol[safe_fix],
    corrected = clean_data$allele_symbol[safe_fix]
  ),
  10
)

sum(
  flagged_alleles &
    clean_data$allele_symbol == data$allele_symbol,
  na.rm = TRUE
)

remaining <- which(
  !is.na(flagged_alleles) &
    flagged_alleles &
    clean_data$allele_symbol == data$allele_symbol
)

head(
  data.frame(
    gene = data$gene_symbol[remaining],
    allele = clean_data$allele_symbol[remaining]
  ),
  15
)

allele_qc$corrected_allele <- clean_data$allele_symbol

allele_qc$status <- ifelse(
  is.na(data$allele_symbol),
  "Missing",
  ifelse(
    safe_fix,
    "Corrected",
    ifelse(
      flagged_alleles,
      "Needs review",
      "Not flagged"
    )
  )
)

table(allele_qc$status)

# Save your five assigned columns
write.csv(
  clean_data[, c(
    "allele_symbol",
    "analysis_id",
    "lacz_blood",
    "lacz_heart",
    "lacz_skeletal_muscle"
  )],
  "my_5_cleaned_columns.csv",
  row.names = FALSE
)

# Save the updated allele quality-control table
write.csv(
  allele_qc,
  "allele_quality_review.csv",
  row.names = FALSE
)

# Save the complete working dataset
write.csv(
  clean_data,
  "my_cleaned_data.csv",
  row.names = FALSE
)
