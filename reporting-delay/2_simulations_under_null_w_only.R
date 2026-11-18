#rm(list=ls())

######################################################
### Bias metrics simulations under null hypothesis ###
######################################################

# basic libraries
library(rstudioapi)
library(geomtextpath)
library(dplyr)  
library(lubridate)
library(data.table)
library(tidyr)
library(effectsize)

###########################
### load and clean data ###
###########################

dir = "./precog/reporting-delay/"
results_dir = paste0(dir, "results/")

### Read in data ###

load(paste0(results_dir, "all_metric_results.RData"))

df <- for_sim

#####################################################
### set up functions prior to running simulations ###
#####################################################

# Cohen's w for chi-square goodness-of-fit
calc_w <- function(Y, n, p_val){
  chisq <- as.numeric(chisq.test(Y, p = p_val, rescale.p = T)[1])
  return(sqrt(chisq/n))
}

# Reconstruct the final count vector from the stored reporting rate and
# validation proportions.  The simulation is stopped if this reconstruction
# does not recover integer counts consistent with p_val.
reconstruct_Y_val <- function(n, r, p_val, tol = 1e-8){
  if(!is.finite(n) || n < 0 || n != round(n)){
    stop("n must be a non-negative integer.")
  }
  if(!is.finite(r) || r <= 0 || r > 100){
    stop("r must be a reporting percentage in (0, 100].")
  }
  if(any(!is.finite(p_val)) || any(p_val < 0) ||
     abs(sum(p_val) - 1) > tol){
    stop("p_val must be a non-negative proportion vector summing to one.")
  }
  
  # r is stored as a percentage: r = 100 * n / N.
  N <- round(100 * n / r)
  if(N < n){
    stop("Inferred final sample size N is smaller than n.")
  }
  
  unrounded_Y_val <- N * p_val
  Y_val <- round(unrounded_Y_val)
  
  if(sum(Y_val) != N || any(abs(unrounded_Y_val - Y_val) > tol)){
    stop(
      "Could not exactly reconstruct final variant counts from n, r, and p_val. ",
      "Use the original final count vector instead of the reconstructed values."
    )
  }
  
  return(as.integer(Y_val))
}

# Draw from a multivariate hypergeometric distribution by drawing each
# category in turn from the remaining finite population.  This samples
# sequences without replacement from Y_val.
rmvhyper <- function(Y_val, size, M){
  K <- length(Y_val)
  Y_sim <- matrix(0L, nrow = K, ncol = M)
  
  for(m in seq_len(M)){
    remaining_counts <- Y_val
    remaining_total <- sum(remaining_counts)
    remaining_draws <- size
    
    for(k in seq_len(K - 1)){
      Y_sim[k, m] <- rhyper(
        nn = 1,
        m = remaining_counts[k],
        n = remaining_total - remaining_counts[k],
        k = remaining_draws
      )
      remaining_total <- remaining_total - remaining_counts[k]
      remaining_draws <- remaining_draws - Y_sim[k, m]
    }
    
    Y_sim[K, m] <- remaining_draws
  }
  
  return(Y_sim)
}

# Run conditional null simulations for the observed n and p_val.  Under the
# null, the n near-real-time sequences are a random subset of the N final
# sequences, conditional on the reconstructed final count vector Y_val.
run_sim <- function(n, r, p_val, true_w, M){
  Y_val <- reconstruct_Y_val(n = n, r = r, p_val = p_val)
  
  set.seed(12)
  Y_sim <- rmvhyper(Y_val = Y_val, size = n, M = M)
  
  # Cohen's w
  w_sim <- apply(Y_sim, 2, calc_w, n = n, p_val = p_val)
  w_pvalue <- sum(true_w <= w_sim, na.rm = T)/M
  w_95 = quantile(w_sim, probs = 0.95, na.rm = T)[[1]]
  
  # create data frames
  pvalue_df <- data.frame(
    w = w_pvalue
  )
  
  q95_df <- data.frame(
    w = w_95
  )
  
  return(list("pvalues" = pvalue_df, "q95" = q95_df))
}

# run simulations for a specific location and delay period
sim_loc_delay <- function(loc, delay, filter_df, M = 1000){
  print(paste(loc, delay, sep = ", "))
  
  pvalues <- data.frame()
  q95 <- data.frame()
  
  for(i in 1:nrow(filter_df)){
    sim_params <- filter_df[i, ]
    n <- sim_params$n
    r <- sim_params$r
    p_val <- sim_params$p_val[[1]]
    K <- sim_params$K
    true_w <- sim_params$w
    
    if(any(is.na(p_val))){
      if(isTRUE(r == 100)){
        new_pvalues <- data.frame(w = 1)
        new_q95 <- data.frame(w = 0)
      } else {
        new_pvalues <- data.frame(w = NA_real_)
        new_q95 <- data.frame(w = NA_real_)
      }
    } else {
      new_vals <- run_sim(n, r, p_val, true_w, M)
      new_pvalues <- new_vals$pvalues
      new_q95 <- new_vals$q95
    }
    
    new_pvalues$Date <- sim_params$Date
    new_q95$Date <- sim_params$Date
    new_pvalues$Location <- sim_params$Location
    new_q95$Location <- sim_params$Location
    new_pvalues$delay_days <- sim_params$delay_days
    new_q95$delay_days <- sim_params$delay_days
    pvalues <- rbind(pvalues, new_pvalues)
    q95 <- rbind(q95, new_q95)
  }
  
  return(list("pvalues" = pvalues, "q95" = q95))
}

####################################
### post-processing organization ###
####################################

### organize results ###
organize_results <- function(pvalue_df, q95_df, file_name){
  df_mod <- df %>%
    select(-c(K, p_nrt, p_val)) %>%
    pivot_longer(cols = c(w), names_to = "Metric",
                 values_to = "True_Value")
  
  pvalues_mod <- pvalue_df %>%
    pivot_longer(cols = c(w), names_to = "Metric",
                 values_to = "pvalue")
  
  q95_mod <- q95_df %>%
    pivot_longer(cols = c(w), names_to = "Metric",
                 values_to = "q95")
  
  metric_comb <- inner_join(df_mod, pvalues_mod) %>%
    inner_join(q95_mod) %>%
    mutate(pvalue_cat = cut(pvalue,
                            breaks = c(-Inf, 0.05, Inf),
                            labels = c("< 0.05", "> 0.05"),
                            right = F),
           n_cat = cut(n,
                       breaks = c(2, 10, 100, 1000, 10000, Inf),
                       labels = c("[0, 10]", "(10, 100]", "(100, 1k]", "(1k, 10k]",
                                  "> 10k"),
                       include.lowest = T),
           r_cat = cut(r, 
                       breaks = seq(0, 100, 10), 
                       labels = c("(0, 10]", "(10, 20]", "(20, 30]", "(30, 40]",
                                  "(40, 50]", "(50, 60]", "(60, 70]", "(70, 80]",
                                  "(80, 90]", "(90, 100)"), 
                       include.lowest = T))
  
  save(metric_comb, file = paste0(results_dir, file_name))
}

#######################
### run simulations ###
#######################

find_pvalues_and_q95 <- function(M, file_name){
  loc_vec <- unique(df$Location) %>% sort()
  delay_vec <- unique(df$delay_days)
  
  pvalue_df <- data.frame()
  q95_df <- data.frame()
  
  for(delay in delay_vec){
    for(loc in loc_vec){
      
      filter_df <- df %>%
        filter(Location == loc,
               delay_days == delay)
      
      if(nrow(filter_df) > 0){
        new_sim <- sim_loc_delay(loc, delay, filter_df, M)
        pvalue_df <- rbind(pvalue_df, new_sim$pvalues)
        q95_df <- rbind(q95_df, new_sim$q95)
      }
    }
  }
  
  organize_results(pvalue_df, q95_df, file_name)
  
}

find_pvalues_and_q95(M = 5000, "all_sim_results_M5000_w_only.RData")

# dk14 <- df %>%
#   filter(Location == "Denmark", delay_days == 14, n > 1, r < 100)
# 
# dk14_sim <- sim_loc_delay("Denmark", 14, dk14, M = 1000)
# 
# mean(dk14_sim$pvalues$w < 0.05, na.rm = TRUE)
