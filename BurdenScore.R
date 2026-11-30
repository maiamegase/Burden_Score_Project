#### Libraries ####
#Assuming all packages are already installed

library(data.table)
library(tidyverse)
library(bigrquery)
library(dplyr)
library(readr)
library(survival)
library(MASS)


select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
mutate  <- dplyr::mutate
arrange <- dplyr::arrange
group_by <- dplyr::group_by
ungroup <- dplyr::ungroup
summarise <- dplyr::summarise
summarize <- dplyr::summarize
distinct <- dplyr::distinct
case_when <- dplyr::case_when
left_join  <- dplyr::left_join
lag <- dplyr::lag
n <- dplyr::n


#### SET PROJECT & WORKSPACE ####
PROJECT <- "your workspace"
DATASET <- "your workspace"  

#### STARTING ANALYTICAL COHORT ####


Sys.setenv(EXPORT_BUCKET = "gs://your workspace")

# Domain person
person_sql = r"(

    SELECT
        st.birth_datetime,
        st.person_id,
        st.sex_at_birth_concept_id,
        dt0.concept_name AS T_DISP_sex_at_birth 
    FROM
        `your workspace`.person AS st 
    LEFT JOIN
        `your workspace`.concept AS dt0 
            ON dt0.concept_id = st.sex_at_birth_concept_id 
    WHERE
        st.person_id IN (SELECT
            id 
        FROM
            `your workspace`.T_ENT_person 
        WHERE
            (has_ehr_data = true) 
            AND (has_whole_genome_variant = true)))"

# Formulate a Cloud Storage destination path for the data exported from BigQuery.
# NOTE: By default data exported multiple times on the same day will overwrite older copies.
#       But data exported on a different days will write to a new location so that historical
#       copies can be kept as the dataset definition is changed.
person_path <- file.path(
  Sys.getenv("EXPORT_BUCKET"),
  "bq_exports",
  "person",
  strftime(lubridate::now(), "%Y%m%d"),  # Comment out this line if you want the export to always overwrite.
  "person",
  "person_*.csv")
message(str_glue('The data will be written to {person_path}. Use this path when reading ',
                 'the data into your notebooks in the future.'))

# Perform the query and export the dataset to Cloud Storage as CSV files.
# NOTE: You only need to run `bq_table_save` once. After that, you can
#       just read data from the CSVs in Cloud Storage.
bq_table_save(
  bq_dataset_query("your-workspace", person_sql, billing = "your-workspace"),
  person_path,
  destination_format = "CSV")

# Read the data directly from Cloud Storage into memory.
# NOTE: Alternatively you can `gsutil -m cp {person_path}` to copy these files
#       to the Jupyter disk.
read_bq_export_from_workspace_bucket <- function(export_path) {
  col_types <- NULL
  bind_rows(
    map(system2('gsutil', args = c('ls', export_path), stdout = TRUE, stderr = TRUE),
        function(csv) {
          message(str_glue('Loading {csv}.'))
          chunk <- read_csv(pipe(str_glue('gsutil cat {csv}')), col_types = col_types, show_col_types = FALSE)
          if (is.null(col_types)) {
            col_types <- spec(chunk)
          }
          chunk
        }))
}

demographics <- read_bq_export_from_workspace_bucket(person_path)





#### PGx PHENOTYPE CLASSIFICATION AND CUMULATIVE PGx BURDEN ####

# Set path
base_path <- Sys.getenv("CDR_STORAGE_PATH")
pgx_high <- paste0(base_path, "/wgs/short_read/snpindel/aux/pgx/high_concordance/")
pgx_low  <- paste0(base_path, "/wgs/short_read/snpindel/aux/pgx/low_concordance/")



system(paste("gsutil -u", PROJECT, "cp", paste0(pgx_high, "cyp2d6_cohort_results.tsv"), "."))
system(paste("gsutil -u", PROJECT, "cp", paste0(pgx_high, "cyp2c9_cohort_results.tsv"), "."))
system(paste("gsutil -u", PROJECT, "cp", paste0(pgx_low,  "cyp2c19_cohort_results.tsv"), "."))
system(paste("gsutil -u", PROJECT, "cp", paste0(pgx_low,  "slco1b1_cohort_results.tsv"), "."))


cyp2d6 <- read.table("cyp2d6_cohort_results.tsv",  header=TRUE, sep="\t", stringsAsFactors=FALSE)
cyp2c9 <- read.table("cyp2c9_cohort_results.tsv",  header=TRUE, sep="\t", stringsAsFactors=FALSE)
cyp2c19 <- read.table("cyp2c19_cohort_results.tsv", header=TRUE, sep="\t", stringsAsFactors=FALSE)
slco1b1 <- read.table("slco1b1_cohort_results.tsv", header=TRUE, sep="\t", stringsAsFactors=FALSE)

cyp2d6_pheno  <- cyp2d6[, c("person_id","gene","phenotype")]
cyp2c9_pheno  <- cyp2c9[, c("person_id","gene","phenotype")]
cyp2c19_pheno <- cyp2c19[, c("person_id","gene","phenotype")]
slco1b1_pheno <- slco1b1[, c("person_id","gene","phenotype")]

cyp2d6_pheno <- rename(cyp2d6_pheno, cyp2d6_phenotype = phenotype)
cyp2c9_pheno <- rename(cyp2c9_pheno, cyp2c9_phenotype = phenotype)
cyp2c19_pheno <- rename(cyp2c19_pheno, cyp2c19_phenotype = phenotype)
slco1b1_pheno <- rename(slco1b1_pheno, slco1b1_phenotype = phenotype)

pgx_all <- left_join(cyp2d6_pheno,
                     cyp2c9_pheno, by = "person_id")

pgx_all <- left_join(pgx_all,
                     cyp2c19_pheno, by = "person_id")

pgx_all <- left_join(pgx_all,
                     slco1b1_pheno, by = "person_id")


pgx_all <- pgx_all %>%
  select(person_id, cyp2c9_phenotype, cyp2c19_phenotype, cyp2d6_phenotype, slco1b1_phenotype)


master_file <- merge(demographics, pgx_all, by = "person_id")

setDT(master_file)

# CYP2D6
master_file[
  ,
  cyp2d6_class := fifelse(
    grepl("Poor|Ultrarapid", cyp2d6_phenotype),
    "Extreme",
    fifelse(
      grepl("Intermediate", cyp2d6_phenotype),
      "Atypical",
      fifelse(
        grepl("Normal", cyp2d6_phenotype),
        "Normal",
        "Indeterminate"
      )
    )
  )
]

# CYP2C19
master_file[
  ,
  cyp2c19_class := fifelse(
    grepl("Poor|Ultrarapid", cyp2c19_phenotype),
    "Extreme",
    fifelse(
      grepl("Intermediate|Rapid", cyp2c19_phenotype),
      "Atypical",
      fifelse(
        grepl("Normal", cyp2c19_phenotype),
        "Normal",
        "Indeterminate"
      )
    )
  )
]

# CYP2C9
master_file[
  ,
  cyp2c9_class := fifelse(
    grepl("Poor", cyp2c9_phenotype),
    "Extreme",
    fifelse(
      grepl("Intermediate", cyp2c9_phenotype),
      "Atypical",
      fifelse(
        grepl("Normal", cyp2c9_phenotype),
        "Normal",
        "Indeterminate"
      )
    )
  )
]

# SLCO1B1
master_file[
  ,
  slco1b1_class := fifelse(
    grepl("Poor", slco1b1_phenotype),
    "Extreme",
    fifelse(
      grepl("Decreased|Increased", slco1b1_phenotype),
      "Atypical",
      fifelse(
        grepl("Normal", slco1b1_phenotype),
        "Normal",
        "Indeterminate"
      )
    )
  )
]

# Cumulative PGx burden: number of genes with an atypical/extreme phenotype
master_file[
  ,
  pgx_burden := rowSums(
    cbind(
      cyp2d6_class %in% c("Atypical", "Extreme"),
      cyp2c19_class %in% c("Atypical", "Extreme"),
      cyp2c9_class %in% c("Atypical", "Extreme"),
      slco1b1_class %in% c("Atypical", "Extreme")
    ),
    na.rm = TRUE
  )
]

#### AGE AT ENROLMENT ####

# Pull consent date 
download_data <- function(query) {
  tb <- bq_project_query(Sys.getenv('GOOGLE_PROJECT'), query = query, default_dataset = Sys.getenv('WORKSPACE_CDR'))
  bq_table_download(tb)
}


enrolment_raw = download_data(str_glue("SELECT DISTINCT
person_id,
MIN(observation_date) AS primary_consent_date
FROM `{DATASET}.concept`
JOIN `{DATASET}.concept_ancestor` on concept_id = ancestor_concept_id
JOIN `{DATASET}.observation` on descendant_concept_id = observation_concept_id
WHERE concept_name = 'Consent PII' AND concept_class_id = 'Module'
GROUP BY 1"))


master_file <- merge(
  master_file,
  enrolment_raw,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

master_file[, birth_datetime := as.Date(birth_datetime)]

setnames(master_file, "birth_datetime", "date_of_birth")

master_file[
  ,
  `:=`(
    date_of_birth = as.Date(date_of_birth),
    primary_consent_date = as.Date(primary_consent_date)
  )
]

master_file[
  ,
  age_at_enrolment :=
    as.numeric(
      primary_consent_date - date_of_birth
    ) / 365.25
]

master_file[
  ,
  age_group := cut(
    age_at_enrolment,
    breaks = c(
      -Inf, 19, 29, 39, 49,
      59, 69, 79, Inf
    ),
    labels = c(
      "<20",
      "20-29",
      "30-39",
      "40-49",
      "50-59",
      "60-69",
      "70-79",
      ">=80"
    ),
    right = TRUE
  )
]


#### SEX AT BIRTH ####

setnames(master_file, "T_DISP_sex_at_birth", "sex_at_birth")


master_file[
  ,
  sex_at_birth_grouped := fifelse(
    sex_at_birth == "Female",
    "Female",
    fifelse(
      sex_at_birth == "Male",
      "Male",
      "Others/Not Reported"
    )
  )
]

#### GENETICALLY PREDICTED ANCESTRY ####

system2("gsutil", c("-u", PROJECT, "cp", "gs://vwb-aou-datasets-controlled/v8/wgs/short_read/snpindel/aux/ancestry/echo_v4_r2.ancestry_preds.tsv", "ancestry_preds.tsv"))

ancestry <- read_tsv("ancestry_preds.tsv")

ancestry <- ancestry %>%
  select("research_id", "ancestry_pred_other")

master_file <- merge(
  master_file,
  ancestry,
  by.x = "person_id",
  by.y = "research_id",
  all.x = TRUE,
  sort = FALSE
)



#### COMORBIDITIES ####
condition_list <- data.table(
  condition = c("Dyslipidaemia", "Hyperlipidaemia", "Depression", "Anxiety", "ADHD", 
                "Breast cancer", "Any cancer", "Hypertension", "Ischaemic heart disease", 
                "Diabetes", "Obesity", "GORD", "Atrial fibrillation", "Venous thrombosis", 
                "Epilepsy", "CKD", "COPD", "Chronic liver disease", "Chronic pain", 
                "Musculoskeletal disorder"),
  concept_id = c(4159131, 432867, 440383, 441542, 438409, 
                 4112853, 443392, 316866, 4185932, 
                 201820, 433736, 318800, 313217, 444247, 
                 380378, 46271022, 255573, 4212540, 436096, 
                 4244662)
)




ids <- paste(condition_list$concept_id, collapse = ",")

system(paste0("bq query --use_legacy_sql=false --destination_table=your-workspace:medications.conditions 
              --replace --project_id=your-workspace 'SELECT co.person_id, co.condition_occurrence_id, 
              co.condition_concept_id, co.condition_start_date, co.condition_end_date, co.condition_type_concept_id, 
              ca.ancestor_concept_id FROM `your-workspace`.condition_occurrence co 
              JOIN `your-workspace`.concept_ancestor ca 
              ON co.condition_concept_id = ca.descendant_concept_id WHERE ca.ancestor_concept_id IN (", ids, ")'"))

# Extract to rw-migration bucket
system("bq extract --destination_format CSV --compression GZIP your-workspace:medications.conditions 
       gs://your/path/conditions_*.csv.gz")

# Copy to local
system("gsutil -u your-workspace -m cp gs://your/path/conditions_*.csv.gz /your/path/")

# Read in
condition_files <- list.files(
  "/your/path/",
  pattern = "conditions_.*\\.csv\\.gz",
  full.names = TRUE
)

condition_df <- rbindlist(lapply(condition_files, fread))
condition_df <- merge(condition_df, condition_list[, .(concept_id, condition)],
                      by.x = "ancestor_concept_id", by.y = "concept_id", all.x = TRUE)



conditions <- condition_df %>%
  select("person_id", "condition")

# One participant-condition combination
conditions <- unique(conditions)

dissertation_conditions <- c(
  "Dyslipidaemia",
  "Hyperlipidaemia",
  "Depression",
  "Anxiety",
  "ADHD",
  "Breast cancer",
  "Any cancer",
  "Hypertension",
  "Ischaemic heart disease",
  "Diabetes",
  "Obesity",
  "GORD",
  "Atrial fibrillation",
  "Venous thrombosis",
  "Epilepsy",
  "CKD",
  "COPD",
  "Chronic liver disease",
  "Chronic pain",
  "Musculoskeletal disorder"
)

conditions_cohort <- conditions[
  person_id %in% master_file$person_id &
    condition %in% dissertation_conditions
]

# Create participant-level binary indicators
condition_indicators <- dcast(
  conditions_cohort[
    ,
    .(
      person_id,
      condition,
      present = 1L
    )
  ],
  person_id ~ condition,
  value.var = "present",
  fill = 0L
)

condition_names <- setdiff(
  names(condition_indicators),
  "person_id"
)

setnames(
  condition_indicators,
  old = condition_names,
  new = paste0(
    "comorbidity_",
    make.names(
      condition_names,
      unique = TRUE
    )
  )
)

master_file <- merge(
  master_file,
  condition_indicators,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

comorbidity_cols <- grep(
  "^comorbidity_",
  names(master_file),
  value = TRUE
)
setDT(master_file)
master_file[
  ,
  (comorbidity_cols) := lapply(
    .SD,
    function(x) fifelse(
      is.na(x),
      0L,
      as.integer(x)
    )
  ),
  .SDcols = comorbidity_cols
]






#### PGx MEDICATION EXPOSURE ####

#Define drugs and concept IDs 

my_drugs <- c("atorvastatin","fluvastatin","lovastatin","pitavastatin","pravastatin","rosuvastatin",
              "simvastatin","amitriptyline","atomoxetine","codeine","nortriptyline","ondansetron",
              "paroxetine","tamoxifen","tramadol","tropisetron","vortioxetine","clomipramine",
              "desipramine","doxepin","fluvoxamine","hydrocodone","imipramine","metoprolol",
              "trimipramine","venlafaxine","citalopram","clopidogrel","escitalopram","lansoprazole",
              "omeprazole","pantoprazole","sertraline","voriconazole","dexlansoprazole","celecoxib",
              "flurbiprofen","ibuprofen","lornoxicam","meloxicam","phenytoin","piroxicam",
              "tenoxicam","warfarin")

drug_pattern <- paste(my_drugs, collapse = "|")

my_drug_concept_ids <- c(778268, 40165636, 798834, 923645, 1000560, 751412,
                         797617, 710062, 743670, 19041220, 1322184, 1174888,
                         738156, 1118084, 1156378, 716968, 715939, 722031,
                         721724, 1201620, 1436678, 1150345, 929887, 1592085,
                         19039926, 740910, 742185, 19049709, 1146810, 1549686,
                         1539403, 1545958, 1310149, 1551860, 1103314, 1177480,
                         19002800, 1510813, 705755, 44507700, 739138, 1307046,
                         1714277, 948078)

ids  <- paste(my_drug_concept_ids, collapse = ",")

name <- "drug_exposure_pgx"  

# Build the concept map 

system(paste0("bq query --use_legacy_sql=false --format=csv --max_rows=99999999 
              --project_id=your-workspace 'SELECT DISTINCT de.drug_concept_id, c.concept_name as drug_name, 
              ca.ancestor_concept_id as ingredient_concept_id FROM `your-workspace`.drug_exposure de 
              JOIN `your-workspace`.concept_ancestor ca ON de.drug_concept_id = ca.descendant_concept_id 
              JOIN `your-workspace`.concept c ON de.drug_concept_id = c.concept_id 
              WHERE ca.ancestor_concept_id IN (", ids, ")' > /your/path/drug_concept_map.csv"))

concept_map <- fread("/your/path/drug_concept_map.csv")


concept_map_dedup <- unique(concept_map[, .(drug_concept_id, drug_name)])

# Pull drug exposures

system(paste0("bq query --use_legacy_sql=false --destination_table=your-workspace:medications.", 
              name, " --replace --project_id=your-workspace 'SELECT de.person_id, de.drug_exposure_id, 
              de.drug_concept_id, de.drug_exposure_start_date, de.drug_exposure_end_date, de.drug_type_concept_id, 
              de.quantity, de.days_supply, de.sig, ca.ancestor_concept_id 
              FROM `your-workspace`.drug_exposure de 
              JOIN `your-workspace`.concept_ancestor ca ON de.drug_concept_id = ca.descendant_concept_id 
              WHERE ca.ancestor_concept_id IN (", ids, ")'"))

system(paste0("bq extract --destination_format CSV --compression GZIP your-workspace:medications.", 
              name, " gs://your/path/", name, "_*.csv.gz"))

system(paste0("gsutil -u your-workspace -m cp gs://your/path/", name, "_*.csv.gz /your/path/"))

files <- list.files(
  "/your/path/",
  pattern = paste0(name, "_.*\\.csv\\.gz"),
  full.names = TRUE
)

drug_df <- rbindlist(lapply(files, fread))

# Add drug names 

drug_df <- merge(drug_df, concept_map_dedup,
                 by = "drug_concept_id", all.x = TRUE)
head(drug_df)

# Map standardised drug name from highest ancestry 
system(paste0("bq query --use_legacy_sql=false --format=csv --max_rows=99999999 
              --project_id=your-workspace 'SELECT concept_id AS ancestor_concept_id, concept_name AS ingredient_name 
              FROM `your-workspace `.concept WHERE concept_id IN (", ids, ")' 
              > /your/path/ingredient_map.csv"))

ingredient_map <- fread("/your/path/ingredient_map.csv")
ingredient_map[, ingredient_name := tolower(ingredient_name)]

drug_df <- merge(drug_df, ingredient_map, by = "ancestor_concept_id", all.x = TRUE)

drug_exposures <- drug_df %>%
  dplyr::select(person_id, drug_name) %>%
  setDT()



drug_exposures <- drug_exposures[
  person_id %in% master_file$person_id
]

pgx_drugs <- c(
  "amitriptyline",
  "atomoxetine",
  "atorvastatin",
  "celecoxib",
  "citalopram",
  "clomipramine",
  "clopidogrel",
  "codeine",
  "desipramine",
  "dexlansoprazole",
  "doxepin",
  "escitalopram",
  "flurbiprofen",
  "fluvastatin",
  "fluvoxamine",
  "hydrocodone",
  "ibuprofen",
  "imipramine",
  "lansoprazole",
  "lovastatin",
  "meloxicam",
  "metoprolol",
  "nortriptyline",
  "omeprazole",
  "ondansetron",
  "pantoprazole",
  "paroxetine",
  "phenytoin",
  "piroxicam",
  "pitavastatin",
  "pravastatin",
  "rosuvastatin",
  "sertraline",
  "simvastatin",
  "tamoxifen",
  "tramadol",
  "trimipramine",
  "tropisetron",
  "venlafaxine",
  "voriconazole",
  "vortioxetine",
  "warfarin"
)

drug_counts_list <- lapply(
  pgx_drugs,
  function(d) {
    
    x <- drug_exposures[
      grepl(
        paste0("\\b", d, "\\b"),
        drug_name,
        ignore.case = TRUE
      )
    ]
    
    # Exclude celecoxib/tramadol combination product
    if (d == "celecoxib") {
      x <- x[
        !grepl(
          "celecoxib 56 MG / tramadol hydrochloride 44 MG",
          drug_name,
          ignore.case = TRUE
        )
      ]
    }
    
    # Exclude hydrocodone/ibuprofen combination products
    if (d == "ibuprofen") {
      x <- x[
        !grepl(
          "hydrocodone.*ibuprofen",
          drug_name,
          ignore.case = TRUE
        )
      ]
    }
    
    x[
      ,
      .(
        n_exposures = .N
      ),
      by = person_id
    ][
      ,
      drug := d
    ]
  }
)

drug_counts_long <- rbindlist(
  drug_counts_list
)

drug_counts_wide <- dcast(
  drug_counts_long,
  person_id ~ drug,
  value.var = "n_exposures",
  fill = 0
)

drug_cols <- setdiff(
  names(drug_counts_wide),
  "person_id"
)

setnames(
  drug_counts_wide,
  old = drug_cols,
  new = paste0(
    drug_cols,
    "_n_exposures"
  )
)

setDT(master_file)
# Restore cohort members with no PGx medication exposure
cohort_ids <- master_file[, .(person_id)]

drug_counts_wide <- merge(
  cohort_ids,
  drug_counts_wide,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

exposure_cols <- grep(
  "_n_exposures$",
  names(drug_counts_wide),
  value = TRUE
)

drug_counts_wide[
  ,
  (exposure_cols) := lapply(
    .SD,
    function(x) fifelse(
      is.na(x),
      0L,
      as.integer(x)
    )
  ),
  .SDcols = exposure_cols
]

# No exposure records were present for these two medications
drug_counts_wide[
  ,
  lornoxicam_n_exposures := 0L
]

drug_counts_wide[
  ,
  tenoxicam_n_exposures := 0L
]

# Add medication exposure variables to analytical cohort
master_file <- merge(
  master_file,
  drug_counts_wide,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)



#### MEDICATION ACTIONABILITY ####


make_actionable <- function(
    data,
    drug,
    gene,
    phenotypes
) {
  
  exposure_col <- paste0(
    drug,
    "_n_exposures"
  )
  
  actionable_col <- paste0(
    drug,
    "_",
    gene,
    "_actionable"
  )
  
  phenotype_col <- paste0(
    gene,
    "_phenotype"
  )
  
  data[
    ,
    (actionable_col) := fifelse(
      is.na(get(exposure_col)) |
        get(exposure_col) == 0,
      NA_integer_,
      fifelse(
        get(phenotype_col) %in% phenotypes,
        1L,
        0L
      )
    )
  ]
}



# SLCO1B1


slco1b1_drugs <- c(
  "atorvastatin",
  "fluvastatin",
  "lovastatin",
  "pitavastatin",
  "pravastatin",
  "rosuvastatin",
  "simvastatin"
)

for (drug in slco1b1_drugs) {
  
  make_actionable(
    master_file,
    drug,
    "slco1b1",
    c(
      "Decreased Function",
      "Possible Decreased Function",
      "Poor Function"
    )
  )
}



# CYP2D6


cyp2d6_rules <- list(
  
  amitriptyline = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  atomoxetine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Normal Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  codeine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  nortriptyline = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  ondansetron =
    "CYP2D6 Ultrarapid Metabolizer",
  
  paroxetine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  tamoxifen = c(
    "CYP2D6 Normal Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  tramadol = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  tropisetron =
    "CYP2D6 Ultrarapid Metabolizer",
  
  vortioxetine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  clomipramine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  desipramine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  doxepin = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  fluvoxamine = c(
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  hydrocodone = c(
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  imipramine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  metoprolol =
    "CYP2D6 Poor Metabolizer",
  
  trimipramine = c(
    "CYP2D6 Ultrarapid Metabolizer",
    "CYP2D6 Intermediate Metabolizer",
    "CYP2D6 Poor Metabolizer"
  ),
  
  venlafaxine =
    "CYP2D6 Poor Metabolizer"
)

for (drug in names(cyp2d6_rules)) {
  
  make_actionable(
    master_file,
    drug,
    "cyp2d6",
    cyp2d6_rules[[drug]]
  )
}



# CYP2C19


cyp2c19_rules <- list(
  
  amitriptyline = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  citalopram = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  clopidogrel = c(
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  escitalopram = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  lansoprazole = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Normal Metabolizer",
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  omeprazole = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Normal Metabolizer",
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  pantoprazole = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Normal Metabolizer",
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  sertraline = c(
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  voriconazole = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Poor Metabolizer"
  ),
  
  clomipramine = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Poor Metabolizer"
  ),
  
  dexlansoprazole = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Normal Metabolizer",
    "Intermediate Metabolizer",
    "Likely Intermediate Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  doxepin = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Poor Metabolizer",
    "Likely Poor Metabolizer"
  ),
  
  imipramine = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Poor Metabolizer"
  ),
  
  trimipramine = c(
    "Ultrarapid Metabolizer",
    "Rapid Metabolizer",
    "Poor Metabolizer"
  )
)

for (drug in names(cyp2c19_rules)) {
  
  make_actionable(
    master_file,
    drug,
    "cyp2c19",
    cyp2c19_rules[[drug]]
  )
}



# CYP2C9


cyp2c9_drugs <- c(
  "celecoxib",
  "flurbiprofen",
  "fluvastatin",
  "ibuprofen",
  "lornoxicam",
  "meloxicam",
  "phenytoin",
  "piroxicam",
  "tenoxicam",
  "warfarin"
)

for (drug in cyp2c9_drugs) {
  
  make_actionable(
    master_file,
    drug,
    "cyp2c9",
    c(
      "Intermediate Metabolizer",
      "Poor Metabolizer"
    )
  )
}



# Collapse multi-gene medication actionability


multi_gene_pairs <- list(
  
  fluvastatin = c(
    "fluvastatin_slco1b1_actionable",
    "fluvastatin_cyp2c9_actionable"
  ),
  
  amitriptyline = c(
    "amitriptyline_cyp2d6_actionable",
    "amitriptyline_cyp2c19_actionable"
  ),
  
  clomipramine = c(
    "clomipramine_cyp2d6_actionable",
    "clomipramine_cyp2c19_actionable"
  ),
  
  doxepin = c(
    "doxepin_cyp2d6_actionable",
    "doxepin_cyp2c19_actionable"
  ),
  
  imipramine = c(
    "imipramine_cyp2d6_actionable",
    "imipramine_cyp2c19_actionable"
  ),
  
  trimipramine = c(
    "trimipramine_cyp2d6_actionable",
    "trimipramine_cyp2c19_actionable"
  )
)

for (drug in names(multi_gene_pairs)) {
  
  gene_cols <- multi_gene_pairs[[drug]]
  
  collapsed_col <- paste0(
    drug,
    "_collapsed_actionable"
  )
  
  master_file[
    ,
    (collapsed_col) := fifelse(
      is.na(get(gene_cols[1])) &
        is.na(get(gene_cols[2])),
      NA_integer_,
      fifelse(
        get(gene_cols[1]) == 1 |
          get(gene_cols[2]) == 1,
        1L,
        0L
      )
    )
  ]
}



# Cumulative actionable PGx medication burden


multi_gene_drugs <- c(
  "fluvastatin",
  "amitriptyline",
  "clomipramine",
  "doxepin",
  "imipramine",
  "trimipramine"
)

gene_specific_cols <- grep(
  "_(slco1b1|cyp2d6|cyp2c19|cyp2c9)_actionable$",
  names(master_file),
  value = TRUE
)

single_gene_cols <- gene_specific_cols[
  !sub(
    "_(slco1b1|cyp2d6|cyp2c19|cyp2c9)_actionable$",
    "",
    gene_specific_cols
  ) %in% multi_gene_drugs
]

collapsed_cols <- paste0(
  multi_gene_drugs,
  "_collapsed_actionable"
)

actionable_med_cols <- c(
  single_gene_cols,
  collapsed_cols
)

# There should be 44 distinct medications
stopifnot(
  length(actionable_med_cols) == 44L
)

master_file[
  ,
  n_actionable_pgx_meds :=
    rowSums(
      .SD == 1,
      na.rm = TRUE
    ),
  .SDcols = actionable_med_cols
]

master_file[
  ,
  actionable_pgx_meds_cat := fifelse(
    n_actionable_pgx_meds > 5,
    ">5",
    as.character(n_actionable_pgx_meds)
  )
]



# Overall medication exposure/actionability groups


exposure_cols <- grep(
  "_n_exposures$",
  names(master_file),
  value = TRUE
)

stopifnot(
  length(exposure_cols) == 44L
)

master_file[
  ,
  any_pgx_med_exposure :=
    rowSums(
      .SD > 0,
      na.rm = TRUE
    ) > 0,
  .SDcols = exposure_cols
]

master_file[
  ,
  any_actionable_pgx_med :=
    n_actionable_pgx_meds > 0
]

master_file[
  ,
  actionability_group := fifelse(
    !any_pgx_med_exposure,
    "No PGx medication exposure",
    fifelse(
      any_actionable_pgx_med,
      "PGx medication exposure + actionable phenotype",
      "PGx medication exposure, no actionable phenotype"
    )
  )
]



#### ACUTE HEALTHCARE UTILISATION ####
# Domain visitOccurrence
visitOccurrence_sql = r"(

    SELECT
        st.visit_occurrence_id,
        st.person_id,
        st.visit_end_datetime,
        st.visit_start_datetime 
    FROM
        `your-workspace `.visit_occurrence AS st 
    WHERE
        st.visit_occurrence_id IN (SELECT
            id 
        FROM
            `your-workspace `.T_ENT_visitOccurrence 
        WHERE
            (person_id IN (SELECT
                id 
            FROM
                `your-workspace `.T_ENT_person 
            WHERE
                (has_ehr_data = true) 
                AND (has_whole_genome_variant = true))) 
            AND (visit_concept_id IN (262, 8717, 8782, 8870, 8971, 9201, 9203, 32037))))"

# Formulate a Cloud Storage destination path for the data exported from BigQuery.
# NOTE: By default data exported multiple times on the same day will overwrite older copies.
#       But data exported on a different days will write to a new location so that historical
#       copies can be kept as the dataset definition is changed.
visitOccurrence_path <- file.path(
  Sys.getenv("EXPORT_BUCKET"),
  "bq_exports",
  "visitOccurrence",
  strftime(lubridate::now(), "%Y%m%d"),  # Comment out this line if you want the export to always overwrite.
  "visitOccurrence",
  "visitOccurrence_*.csv")
message(str_glue('The data will be written to {visitOccurrence_path}. Use this path when reading ',
                 'the data into your notebooks in the future.'))

# Perform the query and export the dataset to Cloud Storage as CSV files.
# NOTE: You only need to run `bq_table_save` once. After that, you can
#       just read data from the CSVs in Cloud Storage.
bq_table_save(
  bq_dataset_query("your-workspace ", visitOccurrence_sql, billing = "your-workspace "),
  visitOccurrence_path,
  destination_format = "CSV")

# Read the data directly from Cloud Storage into memory.
# NOTE: Alternatively you can `gsutil -m cp {visitOccurrence_path}` to copy these files
#       to the Jupyter disk.
read_bq_export_from_workspace_bucket <- function(export_path) {
  col_types <- NULL
  bind_rows(
    map(system2('gsutil', args = c('ls', export_path), stdout = TRUE, stderr = TRUE),
        function(csv) {
          message(str_glue('Loading {csv}.'))
          chunk <- read_csv(pipe(str_glue('gsutil cat {csv}')), col_types = col_types, show_col_types = FALSE)
          if (is.null(col_types)) {
            col_types <- spec(chunk)
          }
          chunk
        }))
}

visitOccurrence_df <- read_bq_export_from_workspace_bucket(visitOccurrence_path)



acute_visits <- visitOccurrence_df %>%
  select("person_id", "visit_start_datetime") %>%
  setDT()

acute_visits[
  ,
  visit_date :=
    as.Date(visit_start_datetime)
]

acute_visits <- acute_visits[
  person_id %in% master_file$person_id
]

# Count a maximum of one acute event-day per participant per calendar day
acute_unique_days <- unique(
  acute_visits[
    ,
    .(
      person_id,
      visit_date
    )
  ]
)

acute_counts <- acute_unique_days[
  ,
  .(
    n_acute_event_days_total = .N
  ),
  by = person_id
]

master_file <- merge(
  master_file,
  acute_counts,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

master_file[
  is.na(n_acute_event_days_total),
  n_acute_event_days_total := 0L
]

# Release large temporary objects before rehospitalisation derivation
rm(
  acute_visits,
  acute_unique_days,
  acute_counts
)

gc()



#### 30-DAY REHOSPITALISATION ####


rh_visits <- visitOccurrence_df %>%
  dplyr::select(
    "person_id",
    "visit_start_datetime",
    "visit_end_datetime") %>%
  setDT()

rh_visits[
  ,
  `:=`(
    visit_start_date =
      as.Date(visit_start_datetime),
    visit_end_date =
      as.Date(visit_end_datetime)
  )
]

rh_visits <- rh_visits[
  person_id %in% master_file$person_id
]

# Collapse multiple records on the same participant/date to one acute
# event-day and retain the latest visit end date as the discharge date.
rh_events <- rh_visits[
  ,
  .(
    event_end_date =
      max(
        visit_end_date,
        na.rm = TRUE
      )
  ),
  by = .(
    person_id,
    event_start_date = visit_start_date
  )
]

setorder(
  rh_events,
  person_id,
  event_start_date
)

rh_events[
  ,
  next_event_start_date :=
    shift(
      event_start_date,
      type = "lead"
    ),
  by = person_id
]

rh_events[
  ,
  days_to_next_event :=
    as.integer(
      next_event_start_date -
        event_end_date
    )
]

# A 30-day rehospitalisation is a subsequent acute event beginning
# 0-30 days after discharge, inclusive. Negative intervals are
# overlapping/nested records and are not counted.
rh_events[
  ,
  rehospitalisation_30d :=
    !is.na(days_to_next_event) &
    days_to_next_event >= 0 &
    days_to_next_event <= 30
]

rh_counts <- rh_events[
  ,
  .(
    rehospitalisation_30d_count =
      sum(rehospitalisation_30d)
  ),
  by = person_id
]



master_file <- merge(
  master_file,
  rh_counts,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

master_file[
  is.na(rehospitalisation_30d_count),
  rehospitalisation_30d_count := 0L
]

master_file[
  ,
  any_30d_rehospitalisation :=
    as.integer(
      rehospitalisation_30d_count > 0
    )
]






#### RECORDED MORTALITY AND FOLLOW-UP ####
download_data <- function(query){
  tb <- bq_project_query(Sys.getenv('GOOGLE_PROJECT'), query = str_glue(query))
  bq_table_download(tb,bigint = "integer64")
}

all_death_data = download_data("
SELECT person_id, death_date, t.concept_name as death_type, c.concept_name as death_cause, primary_death_record
FROM `{DATASET}.aou_death`
LEFT JOIN `{DATASET}.concept` t on t.concept_id = death_type_concept_id
LEFT JOIN `{DATASET}.concept` c on c.concept_id = cause_concept_id
WHERE primary_death_record = TRUE
")


death_raw <- all_death_data %>%
  select(
    "person_id",
    "death_date",
    "primary_death_record") %>%
  setDT()

death_raw[
  ,
  death_date :=
    as.Date(death_date)
]

death_cohort <- death_raw[
  person_id %in% master_file$person_id
]

# Retain participants with a recorded death date.
#
# Where all dated records for a participant contain the same date, retain
# that date. Where conflicting death dates exist, retain the date from the
# record flagged as the primary death record.
death_clean <- death_cohort[
  !is.na(death_date)
][
  ,
  if (uniqueN(death_date) == 1L) {
    
    .(
      death_date =
        death_date[1]
    )
    
  } else {
    
    .(
      death_date =
        death_date[
          primary_death_record == TRUE
        ][1]
    )
  },
  by = person_id
]

master_file <- merge(
  master_file,
  death_clean,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

master_file[
  ,
  recorded_mortality :=
    as.integer(
      !is.na(death_date)
    )
]

# Follow-up begins at primary consent.
#
# Participants with a recorded death are followed to death.
# Participants without a recorded death are censored at 1 October 2023.

master_file[
  ,
  followup_end_date :=
    as.Date("2023-10-01")
]

master_file[
  recorded_mortality == 1L,
  followup_end_date :=
    death_date
]

master_file[
  ,
  followup_days :=
    as.numeric(
      followup_end_date -
        primary_consent_date
    )
]

master_file[
  ,
  followup_years :=
    followup_days / 365.25
]


#### FINAL BASIC CHECKS ####
# One row per participant
stopifnot(
  nrow(master_file) ==
    uniqueN(master_file$person_id)
)

# PGx burden must range from 0 to 4
stopifnot(
  all(
    master_file$pgx_burden %in% 0:4
  )
)

# Descriptive checks
table(
  master_file$pgx_burden,
  useNA = "ifany"
)

table(
  master_file$sex_at_birth_grouped,
  useNA = "ifany"
)

table(
  master_file$ancestry_pred_other,
  useNA = "ifany"
)

table(
  master_file$age_group,
  useNA = "ifany"
)

table(
  master_file$actionability_group,
  useNA = "ifany"
)

summary(
  master_file$n_acute_event_days_total
)

table(
  master_file$any_30d_rehospitalisation,
  useNA = "ifany"
)

table(
  master_file$recorded_mortality,
  useNA = "ifany"
)

summary(
  master_file$followup_years
)


#### ADD INSURANCE ####

# Pull insurance status from cb_review_survey
system("bq query --use_legacy_sql=false --format=csv --max_rows=99999999 
       --project_id=your-workspace 'SELECT person_id, answer 
       FROM `your-workspace`.cb_review_survey WHERE LOWER(question) 
       LIKE \"%insurance%\"' > /your/path/insurance.csv")

#check codes that match the answers
system("bq query --use_legacy_sql=false --project_id=your-workspace 'SELECT DISTINCT c.concept_id, c.concept_name 
       FROM `your-workspace`.concept c 
       WHERE c.concept_name IN (\"Health Insurance: Yes\", \"Health Insurance: No\", \"PMI: Prefer Not To Answer\", \"PMI: Skip\", \"PMI: Dont Know\")'")

# Read in
insurance_df <- fread("/your/path/insurance.csv")

# Keep only the binary yes/no (and skip/unknown) answers
insurance_clean <- insurance_df[answer %in% c("Health Insurance: Yes", "Health Insurance: No",
                                              "PMI: Prefer Not To Answer", "PMI: Skip", "PMI: Dont Know")]

# Recode
insurance_clean[, insurance_status := fcase(
  answer == "Health Insurance: Yes", "Yes",
  answer == "Health Insurance: No",  "No",
  default = "Unknown"
)]

# One row per person
insurance_clean[, rank := fcase(insurance_status == "Yes", 1L,
                                insurance_status == "No",  2L,
                                default = 3L)]
insurance_dedup <- insurance_clean[order(person_id, rank), .SD[1], by = person_id,
                                   .SDcols = "insurance_status"]

# Merge
master_insurance <- merge(master_file, insurance_dedup, by = "person_id", all.x = TRUE)
master_insurance[is.na(insurance_status), insurance_status := "Unknown"]



#### ADD EHR DURATION ####
## Create Duration of Observation column using first EHR date as start date and last record EHR date
## as final date
EHR_date <- "SELECT observation_period_start_date, person_id FROM `your-workspace.observation_period`"
tb  <- bq_project_query(PROJECT, EHR_date)
first_ehr_df  <- bq_table_download(tb) 

first_ehr_df <- first_ehr_df %>%
  dplyr::rename(first_ehr_date = observation_period_start_date)

#merge
master_insurance <- merge(master_insurance, first_ehr_df, by = "person_id")

#prepare censor date, death date and ehr date
master_insurance$study_censor_date <- as.Date("2023-10-01")
master_insurance$first_ehr_date <- as.Date(master_insurance$first_ehr_date)
master_insurance$death_date <- as.Date(master_insurance$death_date)

# Derive follow-up end date (death if died otherwise study_censor_date)
master_insurance$follow_up_end_ehr <- as.Date(ifelse(
  !is.na(master_insurance$death_date),
  as.character(master_insurance$death_date),
  as.character(master_insurance$study_censor_date)
))

# Recalculate follow-up duration
master_insurance$follow_up_days_ehr <- as.numeric(
  master_insurance$follow_up_end_ehr - master_insurance$first_ehr_date
)

master_insurance$follow_up_years_ehr <- master_insurance$follow_up_days_ehr / 365.25

# Check numbers make sense
summary(master_insurance$follow_up_years_ehr)
sum(master_insurance$follow_up_days_ehr < 0, na.rm = TRUE)
sum(is.na(master_insurance$follow_up_years_ehr))


#### ADD NON ACTIONABLE MEDICATION COUNT FOR REGRESSION ####

## create column counting number of pgx med exposure without actionable genotype
# all columns ending in _actionable
all_cols <- grep("_actionable$", names(master_insurance), value = TRUE)

# get collapsed columns
collapsed_cols <- grep("_collapsed_actionable$", all_cols, value = TRUE)

# pull out just the drug name from each collapsed column
drug_prefixes <- sub("_collapsed_actionable$", "", collapsed_cols)

# 
pattern_to_drop <- paste0("^(", paste(drug_prefixes, collapse = "|"), ")_.*_actionable$")

# 
cols_to_drop <- setdiff(grep(pattern_to_drop, all_cols, value = TRUE), collapsed_cols)

# final column list
cols <- setdiff(all_cols, cols_to_drop)

# calculate
if (!"n_zero_actionable" %in% names(master_insurance)) {
  master_insurance[, n_zero_actionable := rowSums(.SD == 0, na.rm = TRUE), .SDcols = cols]
}


# make a total drug column to verify number of actionable and number of non actionable meds = total drug exposure
if (!"n_total_drug" %in% names(master_insurance)) {
  master_insurance[, n_total_drug := rowSums(!is.na(.SD)), .SDcols = cols]
}

#check
master_insurance[, .N, by = .(matches = n_zero_actionable + n_actionable_pgx_meds == n_total_drug)]


#### PRE REGRESSION ADDITIONS ####
# Create collapsed lipid disorder variable
master_insurance$lipid_disorder <- as.integer(
  master_insurance$comorbidity_Dyslipidaemia == 1 | master_insurance$comorbidity_Hyperlipidaemia == 1
)



## run primary analysis
## negative binomial with commorbidities listed seperately
# Ensure correct variable types
master_insurance$sex_at_birth_grouped <- as.factor(master_insurance$sex_at_birth_grouped)
master_insurance$ancestry_pred_other <- as.factor(master_insurance$ancestry_pred_other)
master_insurance$insurance_status <- as.factor(master_insurance$insurance_status)


#### REHOSPITALISATION REGRESSION ####

#filter rehospitalisation dataset so that
# 1: only those that had at least one acute event is present 
# 2: those that died during the 30 day follow-up after their first acute event are filtered out

rehospitalisation_subset <- master_insurance %>%
  filter(n_acute_event_days_total > 0)


combine <- merge(
  rh_events,
  rehospitalisation_subset,
  by = "person_id",
  all.x = TRUE,
  sort = FALSE
)

yes <- combine %>%
  filter(rehospitalisation_30d == TRUE)


no <- combine %>%
  filter(rehospitalisation_30d == FALSE) %>%
  filter(!(person_id) %in% yes$person_id) %>%
  filter(!(is.na(death_date))) %>%
  filter(event_start_date <= death_date) %>%
  group_by(person_id) %>%
  mutate(
    n_rows = n()) %>%
  ungroup() %>%
  filter(n_rows == 1) %>%
  mutate(
    death_days = as.numeric(death_date - event_end_date),
    within = case_when(
      death_days < 30 ~ "Y",
      death_days >= 30 ~ "N",
      TRUE ~ "O"
    )) %>%
  filter(within == "Y") %>%
  distinct(person_id, .keep_all = TRUE)

#filter
rehospitalisation_subset <- rehospitalisation_subset %>%
  filter(!(person_id) %in% no$person_id)

# make EUR ancestry reference level
rehospitalisation_subset$ancestry_pred_other <- as.factor(rehospitalisation_subset$ancestry_pred_other)
rehospitalisation_subset$ancestry_pred_other <- relevel(rehospitalisation_subset$ancestry_pred_other, ref = "eur") 

# run regression
readmission <- glm(
  any_30d_rehospitalisation ~
    pgx_burden * n_actionable_pgx_meds + ancestry_pred_other  +
    age_at_enrolment + sex_at_birth_grouped +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status + n_zero_actionable,
  family = binomial,
  data = rehospitalisation_subset
)

extract_or <- function(model) {
  est <- coef(model)
  ci <- confint(model)  
  pvals <- summary(model)$coefficients[, "Pr(>|z|)"]
  
  data.frame(
    term = names(est),
    OR = exp(est),
    CI_lower = exp(ci[, 1]),
    CI_upper = exp(ci[, 2]),
    p_value = pvals,
    row.names = NULL
  )
}

results_all <- extract_or(readmission)



# semi adjusted
readmission_semi_unadjusted <- glm(
  any_30d_rehospitalisation ~
    pgx_burden * n_actionable_pgx_meds + n_zero_actionable,
  family = binomial,
  data = rehospitalisation_subset
)


results_semi <- extract_or(readmission_semi_unadjusted)

# unadjusted
readmission_unadjusted <- glm(
  any_30d_rehospitalisation ~
    pgx_burden,
  family = binomial,
  data = rehospitalisation_subset
)


results_unj <- extract_or(readmission_unadjusted)


#### ACUTE CARE DAYS REGRESSION ####

# make EUR ancestry reference level
master_insurance$ancestry_pred_other <- as.factor(master_insurance$ancestry_pred_other)
master_insurance$ancestry_pred_other <- relevel(master_insurance$ancestry_pred_other, ref = "eur") 
# function to extract results
extract_nb <- function(model) {
  irr <- exp(coef(model))
  ci  <- exp(confint(model))
  coefs <- summary(model)$coefficients
  data.frame(
    term = rownames(coefs),
    IRR = unname(irr),
    CI_lower = unname(ci[, 1]),
    CI_upper = unname(ci[, 2]),
    p_value  = unname(coefs[, "Pr(>|z|)"]),
    row.names = NULL
  )
}



# Primary model
model_nb <- glm.nb(
  n_acute_event_days_total ~
    pgx_burden * n_actionable_pgx_meds + n_zero_actionable +
    age_at_enrolment + sex_at_birth_grouped + ancestry_pred_other +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status +
    offset(log(follow_up_years_ehr)),
  data = master_insurance
)

results_primary <- extract_nb(model_nb)




# semi adjusted
semi_nb <- glm.nb(
  n_acute_event_days_total ~
    pgx_burden * n_actionable_pgx_meds + n_zero_actionable +
    offset(log(follow_up_years_ehr)),
  data = master_insurance
)

results_semi_nb <- extract_nb(semi_nb)




unadjusted_nb <- glm.nb(
  n_acute_event_days_total ~
    pgx_burden  +
    offset(log(follow_up_years_ehr)),
  data = master_insurance
)

results_unadjusted_nb <- extract_nb(unadjusted_nb)


#### MORTALITY REGRESSION ####

#mortality adjusted 
cox_mortality_adj <- coxph(
  Surv(followup_years, recorded_mortality) ~ pgx_burden * n_actionable_pgx_meds  + #follow up from consent date
    n_zero_actionable + age_at_enrolment + sex_at_birth_grouped + ancestry_pred_other +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status,
  data = master_insurance)


summary <- summary(cox_mortality_adj)

mortality_adj <- data.frame(
  Variable = rownames(summary$conf.int),
  HR    = summary$conf.int[, "exp(coef)"],
  lower = summary$conf.int[, "lower .95"],
  upper = summary$conf.int[, "upper .95"],
  p = summary$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)


# mortality semi adjusted
mortality_semi <- coxph(
  Surv(followup_years, recorded_mortality) ~ pgx_burden * n_actionable_pgx_meds + n_zero_actionable,
  data = master_insurance)


summary_semi <- summary(mortality_semi)

mortality_semi <- data.frame(
  Variable = rownames(summary_semi$conf.int),
  HR    = summary_semi$conf.int[, "exp(coef)"],
  lower = summary_semi$conf.int[, "lower .95"],
  upper = summary_semi$conf.int[, "upper .95"],
  p     = summary_semi$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)

# mortality unadjusted
mortality_unj <- coxph(
  Surv(followup_years, recorded_mortality) ~ pgx_burden,
  data = master_insurance)


summary_unj <- summary(mortality_unj)

mortality_unj <- data.frame(
  Variable = rownames(summary_unj$conf.int),
  HR    = summary_unj$conf.int[, "exp(coef)"],
  lower = summary_unj$conf.int[, "lower .95"],
  upper = summary_unj$conf.int[, "upper .95"],
  p     = summary_unj$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)



#### SENSITIVITY ANALYSIS: REMOVE MISSING PHENOTYPES ####

#REHOSPITALISATION REGRESSION #


rehospitalisation_subset_missing <- rehospitalisation_subset %>%
  filter(cyp2d6_class != "Indeterminate", cyp2c19_class != "Indeterminate",
         cyp2c9_class != "Indeterminate", slco1b1_class != "Indeterminate")

# run regression
readmission <- glm(
  any_30d_rehospitalisation ~
    pgx_burden * n_actionable_pgx_meds + ancestry_pred_other  +
    age_at_enrolment + sex_at_birth_grouped +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status + n_zero_actionable,
  family = binomial,
  data = rehospitalisation_subset_missing
)



results_readmission_missing <- extract_or(readmission)


#ACUTE CARE DAYS REGRESSION #
master_insurance_missing <- master_insurance %>%
  filter(cyp2d6_class != "Indeterminate", cyp2c19_class != "Indeterminate",
         cyp2c9_class != "Indeterminate", slco1b1_class != "Indeterminate")



# Primary model
model_nb_missing <- glm.nb(
  n_acute_event_days_total ~
    pgx_burden * n_actionable_pgx_meds + n_zero_actionable +
    age_at_enrolment + sex_at_birth_grouped + ancestry_pred_other +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status +
    offset(log(follow_up_years_ehr)),
  data = master_insurance_missing
)

results_missing_nb <- extract_nb(model_nb_missing)


# MORTALITY REGRESSION #
cox_mortality_missing <- coxph(
  Surv(followup_years, recorded_mortality) ~ pgx_burden * n_actionable_pgx_meds  +
    n_zero_actionable + age_at_enrolment + sex_at_birth_grouped + ancestry_pred_other +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status,
  data = master_insurance_missing)


summary <- summary(cox_mortality_missing)

mortality_missing <- data.frame(
  Variable = rownames(summary$conf.int),
  HR    = summary$conf.int[, "exp(coef)"],
  lower = summary$conf.int[, "lower .95"],
  upper = summary$conf.int[, "upper .95"],
  p = summary$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)



#### SENSITIVITY ANALYSIS: PGX BURDEN AS FACTOR ####

#REHOSPITALISATION REGRESSION #

# change pgx burden score to a factor variable 
rehospitalisation_subset_factor <- rehospitalisation_subset %>%
  mutate(pgx_burden = relevel(as.factor(pgx_burden), ref = "0"))

# run regression
readmission <- glm(
  any_30d_rehospitalisation ~
    pgx_burden * n_actionable_pgx_meds + ancestry_pred_other  +
    age_at_enrolment + sex_at_birth_grouped +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status + n_zero_actionable,
  family = binomial,
  data = rehospitalisation_subset_factor
)



results_readmission_factor <- extract_or(readmission)


# ACUTE CARE DAYS REGRESSION #
# change pgx burden score to a factor variable 
master_insurance_factor <- master_insurance %>%
  mutate(pgx_burden = relevel(as.factor(pgx_burden), ref = "0"))



# Primary model
model_nb_factor <- glm.nb(
  n_acute_event_days_total ~
    pgx_burden * n_actionable_pgx_meds + n_zero_actionable +
    age_at_enrolment + sex_at_birth_grouped + ancestry_pred_other +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status +
    offset(log(follow_up_years_ehr)),
  data = master_insurance_factor
)

results_factor_nb <- extract_nb(model_nb_factor)


# MORTALITY REGRESSION #

mortality_factor <- coxph(
  Surv(followup_years, recorded_mortality) ~ pgx_burden * n_actionable_pgx_meds  +
    n_zero_actionable + age_at_enrolment + sex_at_birth_grouped + ancestry_pred_other +
    comorbidity_ADHD + comorbidity_Anxiety + comorbidity_Any.cancer + comorbidity_Atrial.fibrillation +
    comorbidity_Breast.cancer + comorbidity_CKD + comorbidity_COPD + comorbidity_Chronic.liver.disease +
    comorbidity_Chronic.pain + comorbidity_Depression + comorbidity_Diabetes + lipid_disorder +
    comorbidity_Epilepsy + comorbidity_GORD + comorbidity_Hypertension + comorbidity_Ischaemic.heart.disease +
    comorbidity_Musculoskeletal.disorder + comorbidity_Obesity + comorbidity_Venous.thrombosis +
    insurance_status,
  data = master_insurance_factor)


summary <- summary(mortality_factor)

mortality_factor <- data.frame(
  Variable = rownames(summary$conf.int),
  HR    = summary$conf.int[, "exp(coef)"],
  lower = summary$conf.int[, "lower .95"],
  upper = summary$conf.int[, "upper .95"],
  p = summary$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)


