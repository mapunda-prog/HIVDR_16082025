# About the script --------------------------------------------------------
#purpose: Summarizing the stanford database HIVDR output
#Author: Lawrence Mapunda
#date: 29/07/2025

#loading and installing packages ------------------------------------------
pacman::p_load(
  rio,    #importing and exporting packages
  here,   #work directory path
  janitor, #cleaning variable names and tabulation
  tidyverse #data manipulation
)

# importing data ----------------------------------------------------------
full_sequences <- import(here("data", "resistance_16082025.csv")) #import full sequences
sequence_summary <- import(here("data", "sequence_QC.csv"))
# data cleaning -----------------------------------------------------------
# for sequences that has results for PR/RT and IN
full_seqs <- full_sequences %>%
 clean_names() %>%
  rename(# renaming the ARVs
    Atazanavir_r = atv_r_score,
    darunavir_r = drv_r_score,
    Fosamprenavir_r = fpv_r_score,
    Indinavir_r = idv_r_score,
    Lopinavir_r = lpv_r_score,
    Nelfinavir = nfv_score,
    saquinavir_r = sqv_r_score,
    tipranavir_r  = tpv_r_score,
    abacavir = abc_score,
    zidovudine = azt_score,
    stavudine = d4t_score,
    didanosine = ddi_score,
    emtricitabine = ftc_score,
    Lamivudine = x3tc_score,
    tenofovir = tdf_score,
    doravirine = dor_score,
    Dapivirine = dpv_score,
    efavirenz = efv_score,
    etravirine = etr_score,
    nevirapine = nvp_score,
    rilpivirine = rpv_score,
    Bictegravir = bic_score,
    Cabotegravir = cab_score,
    Dolutegravir = dtg_score,
    Elvitegravir = evg_score,
    Raltegravir = ral_score
    ) %>%
  select(-ends_with("level"), -algorithm_name, 
         -algorithm_version, -algorithm_date) %>%
  mutate(across(
    .cols = where(is.numeric),
    .fns = ~ case_when(
      .x < 10 ~ "Susceptible",
      .x >= 10 & .x < 14 ~ "Potential low level resistance",
      .x >= 15 & .x <= 29 ~ "Low level resistance",
      .x >= 30 & .x <= 59 ~ "Intermediate resistance",
      .x >= 60 ~ "High level resistance"
    )
  ))
  
#clean sequence summaries
sequence_qc <- sequence_summary %>%
  clean_names() %>%
  select(-na_mixture_rate_percent,-nrti_sdr_ms, 
    -nnrti_sdr_ms, -insti_sdr_ms, 
    -pi_ts_ms, -nrti_ts_ms, -pi_sdr_ms,
    -nnrti_ts_ms, -insti_ts_ms, -permanent_link) %>%
  rename(subtype = subtype_percent,)
  
#join data sets
#combining the resistance and qc summaries
combined_data <- left_join(full_seqs, sequence_qc,
by = "sequence_name") 


# Export resistance and QC scores
export(combined_data, "data/combined_data.csv")














