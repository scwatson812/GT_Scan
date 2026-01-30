
#############################################
# 1. LOAD LIBRARIES & DATA
#############################################
library(sf)
library(spdep)
library(tigris)
library(knitr)

st.time <- Sys.time()


set.seed(123)

us_counties <- st_read("cb_2022_us_county_500k.shp")

### Subset only South Carolina:
original_shp <- us_counties[us_counties$STATEFP == "45", ]

neighbors <- poly2nb(original_shp, queen = TRUE)
county_names <- original_shp$NAME
num_zones <- length(county_names)

generate_adjacency_list <- function(neighbors, county_names) {
  adjacency_list <- list()
  for (i in seq_along(neighbors)) {
    adjacency_list[[county_names[i]]] <- county_names[neighbors[[i]]]
  }
  return(adjacency_list)
}
adjacency_list <- generate_adjacency_list(neighbors, county_names)



#############################################
# 2. SIMULATION PARAMETERS
#############################################
prevalence_combinations <- list(
  c(0.1, 0.05),  # Low prevalence cluster
  c(0.3, 0.15),  # High prevalence cluster
  c(0.1, 0.1)    # Null scenario check
)

sample_sizes <- list(
  small = 1380,
  large = 2760
)

pool_size_configurations <- list(
  small   = 3,
  large   = 6,
  varying = NULL
)

alpha   <- 0.05
N_NULL  <- 500  # for null distribution
N_SCEN  <- 500  # for each scenario

#############################################
# 3. HELPER FUNCTIONS (Assignment, Likelihoods, etc.)
#############################################

assign_individuals_to_pools <- function(sample_size, pool_size, county_names, method = "same_county") {
  if (length(pool_size) > 1) {
    num_counties <- length(county_names)
    individuals_per_county <- sample_size / num_counties
    
    all_individuals <- rep(county_names, each = individuals_per_county)
    if (method == "random") {
      all_individuals <- sample(all_individuals)
      pools <- list()
      start_idx <- 1
      for (sz in pool_size) {
        end_idx <- start_idx + sz - 1
        pools <- c(pools, list(all_individuals[start_idx:end_idx]))
        start_idx <- end_idx + 1
      }
    }
    if(method == 'same_county'){
      pools <- list()
      pool.county.list <- sample(x = county_names,size = length(pool_size),replace = T)
      for(i in 1:length(pool.county.list)){
        pools[[i]] <- rep(pool.county.list[i],pool_size[i])
      }
    }

    return(pools)
    
  } else {
    num_counties <- length(county_names)
    individuals_per_county <- sample_size / num_counties
    pools <- list()
    
    if (method == "same_county") {
      #for (i in seq_along(county_names)) {
        #county <- county_names[i]
        #county_individuals <- rep(county, individuals_per_county)
        #pools <- c(pools, split(county_individuals, ceiling(seq_along(county_individuals) / pool_size)))
      #}
      pools.per.county <- sample_size /pool_size / num_counties
      county.pool.list <- rep(county_names, each = pools.per.county)
      county.pool.list <- sample(county.pool.list)
      for(i in 1:length(county.pool.list)){
        pools[[i]] <- rep(county.pool.list[i],pool_size)
      }
      
    } else if (method == "random") {
      all_individuals <- rep(county_names, each = individuals_per_county)
      all_individuals <- sample(all_individuals)
      pools <- split(all_individuals, ceiling(seq_along(all_individuals) / pool_size))
    }
    return(pools)
  }
}

simulate_pooled_data <- function(pools, pZ, q, pool_cluster_status) {
  Z <- numeric(length(pools))
  for (i in seq_along(pools)) {
    inside_count  <- pool_cluster_status[[i]]$inside
    outside_count <- pool_cluster_status[[i]]$outside
    prob_neg <- (1 - pZ)^inside_count * (1 - q)^outside_count
    prob_pos <- 1 - prob_neg
    Z[i] <- rbinom(1, 1, prob_pos)
  }
  return(Z)
}

log_likelihood_null <- function(p, Z, n) {
  if (p <= 0 || p >= 1) return(-Inf)
  logL <- sum(
    Z * log(1 - (1 - p)^n) + 
      (1 - Z) * log((1 - p)^n)
  )
  return(-logL)
}

log_likelihood_alt <- function(params, Z, pool_counts) {
  pZ <- params[1]
  q  <- params[2]
  
  if (pZ <= 0 || pZ >= 1 || q <= 0 || q >= 1) {
    return(-Inf)
  }
  
  logL <- 0
  for (i in seq_along(Z)) {
    n_iZ <- pool_counts[[i]]$inside
    n_i  <- n_iZ + pool_counts[[i]]$outside
    prob_neg <- (1 - pZ)^n_iZ * (1 - q)^(n_i - n_iZ)
    prob_pos <- 1 - prob_neg
    ll_i <- Z[i] * log(prob_pos) + (1 - Z[i]) * log(prob_neg)
    logL <- logL + ll_i
  }
  return(-logL)
}

compute_lrt_statistic <- function(Z, n, pool_cluster_status) {
  fit_null <- optim(
    par = 0.05, 
    fn = log_likelihood_null, 
    Z = Z, 
    n = n,
    method = "L-BFGS-B", 
    lower = 0.0001, 
    upper = 0.9999
  )
  logL_null <- -fit_null$value
  
  fit_alt <- optim(
    par = c(0.1, 0.05), 
    fn = log_likelihood_alt, 
    Z = Z, 
    pool_counts = pool_cluster_status,
    method = "L-BFGS-B", 
    lower = c(0.0001, 0.0001), 
    upper = c(0.9999, 0.9999)
  )
  logL_alt <- -fit_alt$value
  
  lrt_statistic <- -2 * (logL_null - logL_alt)
  list(
    lrt_statistic = lrt_statistic,
    p_null        = fit_null$par,
    pZ            = fit_alt$par[1],
    q             = fit_alt$par[2]
  )
}

scan_for_cluster <- function(Z, pools, adjacency_list, county_names) {
  num_zones <- length(county_names)
  all_lrt_values <- numeric(num_zones)
  
  for (zone_id in seq_len(num_zones)) {
    cluster_counties <- adjacency_list[[ county_names[zone_id] ]]
    cluster_counties <- c(county_names[zone_id], cluster_counties)
    
    pool_cluster_status <- lapply(pools, function(pool) {
      num_inside <- sum(pool %in% cluster_counties)
      num_outside <- length(pool) - num_inside
      list(inside = num_inside, outside = num_outside)
    })
    
    pool_sizes <- sapply(pools, length)
    lrt_result <- compute_lrt_statistic(Z, pool_sizes, pool_cluster_status)
    all_lrt_values[zone_id] <- lrt_result$lrt_statistic
  }
  
  max_lrt <- max(all_lrt_values)
  best_zone <- which.max(all_lrt_values)
  
  list(
    max_lrt = max_lrt,
    best_zone = best_zone
  )
}

count_true_individuals <- function(pools, true_cluster) {
  total_true <- 0
  for (pool in pools) {
    total_true <- total_true + sum(pool %in% true_cluster)
  }
  return(total_true)
}

count_detected_individuals <- function(pools, most_likely_cluster) {
  total_detected <- 0
  for (pool in pools) {
    total_detected <- total_detected + sum(pool %in% most_likely_cluster)
  }
  return(total_detected)
}

count_true_detected_individuals <- function(pools, most_likely_cluster, true_cluster) {
  total_true_detected <- 0
  for (pool in pools) {
    total_true_detected <- total_true_detected + sum(pool %in% intersect(true_cluster, most_likely_cluster))
  }
  return(total_true_detected)
}

#############################################
#  HELPER FUNCTION: MONTE CARLO CHISQUARE THRESHOLD
#############################################
compute_mc_chisq_threshold <- function(n_zones = 46, n_reps = 100, df = 1, quantile_prob = 0.95) {
  mc_max <- replicate(n_reps, max(rchisq(n_zones, df = df)))
  return(as.numeric(quantile(mc_max, probs = quantile_prob, na.rm = TRUE)))
}


#############################################
# 4. GENERATE NULL DISTRIBUTION
#############################################
generate_null_distribution <- function(
    n_runs = 100,
    sample_size,
    pool_size,
    adjacency_list,
    county_names,
    method = "same_county",
    p_null=pZ_true,
    q_null= q_true  
) {
  lrt_values <- numeric(n_runs)
  
  for (i in seq_len(n_runs)) {
    pools <- assign_individuals_to_pools(sample_size, pool_size, county_names,  method)
    
    true_zone_id <- sample(seq_along(county_names), 1)
    cluster_counties <- adjacency_list[[county_names[true_zone_id]]]
    cluster_counties <- c(county_names[true_zone_id], cluster_counties)
    
    pool_cluster_status <- lapply(pools, function(pool) {
      num_inside <- sum(pool %in% cluster_counties)
      num_outside <- length(pool) - num_inside
      list(inside = num_inside, outside = num_outside)
    })
   
     Z_simulated <- simulate_pooled_data(pools, p_null, q_null, pool_cluster_status)
     
     # we break spatial pattern by random reassignment
     pools_randomized <- assign_individuals_to_pools(sample_size, pool_size, county_names, method = method)
     
    
    scan_res <- scan_for_cluster(Z_simulated,pools_randomized, adjacency_list, county_names)
    lrt_values[i] <- scan_res$max_lrt
  }
  
  return(lrt_values)
}



#############################################
# 5. RUN A PREVALENCE SCENARIO, GIVEN THRESHOLD
#############################################
run_scenario <- function(
    n_sims = 100,
    sample_size,
    pool_size,
    adjacency_list,
    county_names,
    method,
    pZ_true,
    q_true,
    threshold
) {
  all_lrt <- numeric(n_sims)
  sens_vals <- numeric(n_sims)
  ppv_vals <- numeric(n_sims)
  zone_ids <- numeric(n_sims)
  
  for (i in seq_len(n_sims)) {
    pools <- assign_individuals_to_pools(sample_size, pool_size, county_names, method)
    
    true_zone_id <- sample(seq_along(county_names), 1)
    cluster_counties <- adjacency_list[[county_names[true_zone_id]]]
    cluster_counties <- c(county_names[true_zone_id], cluster_counties)
    
    pool_cluster_status <- lapply(pools, function(pool) {
      num_inside <- sum(pool %in% cluster_counties)
      num_outside <- length(pool) - num_inside
      list(inside = num_inside, outside = num_outside)
    })
    
    Z_simulated <- simulate_pooled_data(pools, pZ_true, q_true, pool_cluster_status)
    
    scan_res <- scan_for_cluster(Z_simulated, pools, adjacency_list, county_names)
    all_lrt[i] <- scan_res$max_lrt
    zone_ids[i] <- scan_res$best_zone
    
    reject <- (all_lrt[i] > threshold)
    if (reject) {
      most_likely_cluster <- c(county_names[zone_ids[i]], adjacency_list[[county_names[zone_ids[i]]]])
      N_true <- count_true_individuals(pools, cluster_counties)
      N_detected <- count_detected_individuals(pools, most_likely_cluster)
      N_true_detected <- count_true_detected_individuals(pools, most_likely_cluster, cluster_counties)
      sens_vals[i] <- if (N_true > 0) N_true_detected / N_true else NA
      ppv_vals[i] <- if (N_detected > 0) N_true_detected / N_detected else NA
    } else {
      sens_vals[i] <- NA
      ppv_vals[i] <- NA
    }
  }
  
  rejection_rate <- mean(all_lrt > threshold, na.rm = TRUE)
  avg_sens <- mean(sens_vals, na.rm = TRUE)
  avg_ppv <- mean(ppv_vals, na.rm = TRUE)
  last_zone_id <- zone_ids[n_sims]
  
  list(
    all_lrt = all_lrt,
    sensitivities = sens_vals,
    ppvs = ppv_vals,
    rejection_rate = rejection_rate,
    last_zone_id = last_zone_id,
    rejection_threshold = threshold
  )
}


#############################################
# 6. MAIN LOOP
#############################################

final_results <- data.frame()

for (sample_size_name in names(sample_sizes)) {
  sample_size <- sample_sizes[[sample_size_name]]
  
  for (pool_size_name in names(pool_size_configurations)) {
    
    ## Build the pool_size (single integer or "varying" vector ONCE per sample_size)
    if (pool_size_name == "varying") {
      total <- 0
      pool_size_vector <- c()
      while (total < sample_size) {
        next_pool <- sample(seq(3, 6), size = 1)
        if (total + next_pool <= sample_size) {
          pool_size_vector <- c(pool_size_vector, next_pool)
        } else {
          remainder <- sample_size - total
          pool_size_vector <- c(pool_size_vector, remainder)
        }
        total <- sum(pool_size_vector)
      }
      ### Fix pool size vector to use for both methods
      final_pool_size_varying <- pool_size_vector
    }
    
    for (method in c("same_county")) {
      
      ### Choose final_pool_size for this method
      if (pool_size_name == "varying") {
        final_pool_size <- final_pool_size_varying
      } else {
        final_pool_size <- pool_size_configurations[[pool_size_name]]
      }
      

      
      ###############################
      #  For each prevalence scenario
      ###############################
      for (prev in prevalence_combinations) {
        pZ_true <- prev[1]
        q_true <- prev[2]
        
        ###############################
        #  Generating NULL distribution & threshold
        ###############################
        null_lrt_values <- generate_null_distribution(
          n_runs = N_NULL,
          sample_size = sample_size,
          pool_size = final_pool_size,
          adjacency_list = adjacency_list,
          county_names = county_names,
          method = method
        )
        
        rejection_threshold <- quantile(null_lrt_values, probs = 1 - alpha, na.rm = TRUE)
        
        # Printing threshold
        cat("\n\n*** (Sample_Size =", sample_size,
            ", Pool_Size =", if (length(final_pool_size) > 1) {
              paste("vector length", length(final_pool_size))
            } else {
              final_pool_size
            },
            ", Method =", method, ") ***\n")
        cat("Null threshold (95th percentile) =", rejection_threshold, "\n")
        
        ### We Compute Monte Carlo Chi-square threshold
        mc_chisq_threshold <- compute_mc_chisq_threshold(n_zones = num_zones, n_reps = 100, df = 1, quantile_prob = 0.95)
        cat("Monte Carlo Chi-square threshold (95th percentile) =", mc_chisq_threshold, "\n")
        
        scenario_res <- run_scenario(
          n_sims = N_SCEN,
          sample_size = sample_size,
          pool_size = final_pool_size,
          adjacency_list = adjacency_list,
          county_names = county_names,
          method = method,
          pZ_true = pZ_true,
          q_true = q_true,
          threshold = rejection_threshold
        )
        
        mean_lrt <- mean(scenario_res$all_lrt, na.rm = TRUE)
        ### Calculate MC Chi-square based rejection rate:
        mc_rejection_rate <- mean(scenario_res$all_lrt > mc_chisq_threshold, na.rm = TRUE)
        
        # Format Pool_Size
        pool_size_str <- if (length(final_pool_size) > 1) {
          n_pools <- length(final_pool_size)
          min_sz <- min(final_pool_size)
          max_sz <- max(final_pool_size)
          sprintf("Vector of %d pools (min=%d, max=%d)", n_pools, min_sz, max_sz)
        } else {
          final_pool_size
        }
        
        res <- data.frame(
          Prevalence = paste0("(", pZ_true, ", ", q_true, ")"),
          Sample_Size = sample_size,
          Pool_Size = pool_size_str,
          Pool_Assignment_Method = method,
          Zone_ID = paste("Zone", scenario_res$last_zone_id),
          LRT_Statistic = mean_lrt,
          Rejection_Threshold = scenario_res$rejection_threshold,
          MC_ChiSq_Threshold = mc_chisq_threshold,
          Rejection_Rate = scenario_res$rejection_rate,
          MC_ChiSq_Rejection_Rate = mc_rejection_rate,
          Sensitivity = mean(scenario_res$sensitivities, na.rm = TRUE),
          PPV = mean(scenario_res$ppvs, na.rm = TRUE)
        )
        
        final_results <- rbind(final_results, res)
      }
    }
  }
}

final_results
