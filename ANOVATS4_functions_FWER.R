# This code defines functions for ANOVATS using Dynamic Alpha-Recycling

################################################################################
# 1. Subsampling p-value calculation
# Calculates the p-value and optimal block size (b) for the given data.
condition <- function(data, current_alpha) {
  # The block size 'b' is optimized using the dynamically allocated alpha (current_alpha).
  # This ensures the block size is calibrated to the specific significance level being tested.
  b <- minimum_volatility_b(data, rep(dim(data)[3], dim(data)[1]), c_min = 2, c_max = 5, step_b = 1, alpha = current_alpha, k = 1, show_plot = FALSE)$optimal_b
  
  # Calculate the subsampling-based p-value using the optimal block size
  pval <- GALTmethod_subsample(data, rep(dim(data)[3], dim(data)[1]), b) 
  
  return(list(pval=pval, b=b))
}

################################################################################
# 2. Evaluate areas and calculate potential split
# Evaluates the potential split point based on the maximum difference in means.
# Note: This function only computes the split and p-value; it does not threshold them.
divide_areas <- function(data, current_alpha){
  # Calculate the mean for each area across the time series
  area_means <- apply(data, 1, mean)
  
  # Sort the areas in ascending order of their means
  sorted_indices <- order(area_means)
  sorted_means <- area_means[sorted_indices]
  sorted_names <- dimnames(data)[[1]][sorted_indices]
  
  # Reorder the rows of the dataset to match the sorted area means
  data <- data[sorted_indices, , , drop = FALSE]
  
  # Compute the p-value and block size for the sorted data
  cond_result <- condition(data, current_alpha)
  
  # If there is only one area left, no further splitting is possible
  if (length(sorted_names) <= 1) {
    return(list(group1 = sorted_names, data = data, group2 = NULL, 
                pval = cond_result$pval, b = cond_result$b, sorted_names = sorted_names))
  } else {
    # Find the index with the maximum difference between adjacent sorted means
    diff_means <- diff(sorted_means)
    max_diff_index <- which.max(diff_means)
    
    # Split the areas into two distinct groups at the maximum difference index
    group1 <- sorted_names[1:max_diff_index]
    group2 <- sorted_names[(max_diff_index + 1):length(sorted_names)]
    
    # Split the data array accordingly
    data_group1 <- data[1:max_diff_index, , , drop = FALSE]
    data_group2 <- data[(max_diff_index + 1):length(sorted_names), , , drop = FALSE]
    
    return(list(group1 = group1, data_group1 = data_group1,
                group2 = group2, data_group2 = data_group2,
                pval = cond_result$pval, b = cond_result$b,
                sorted_names = sorted_names))
  }
}

################################################################################
# 3. Dynamic Alpha-Recycling Binary Segmentation
# Based on the Closed Testing Procedure, this algorithm controls the FWER
# while reallocating (recycling) surplus alpha.
run_dynamic_segmentation <- function(data, initial_alpha = 0.05) {
  
  # Queue for managing groups waiting to be evaluated (initialized with all data and initial alpha)
  active_list <- list(list(data = data, alpha = initial_alpha, id = "Root"))
  
  # List of paused groups that showed no significant difference, waiting for an alpha increase (alpha-recycling)
  paused_list <- list()
  
  # Pool (accumulator) for surplus alpha collected from terminal nodes (size 1) that cannot be split further
  pool_alpha  <- 0
  
  # List to store the final, determined clusters (groups) of areas
  final_clusters <- list()
  
  # Continue looping as long as there are groups in the evaluation queue (active_list)
  while (length(active_list) > 0) {
    
    # Dequeue the node to be evaluated from the front of the queue
    current_node <- active_list[[1]]
    active_list <- active_list[-1]
    
    # Calculate the potential split point and p-value for the current node.
    # This must be executed dynamically here because the current_alpha determines the optimal block size 'b'.
    res <- divide_areas(current_node$data, current_node$alpha)
    
    # Termination condition: If the group contains 1 or 0 areas, it cannot be split further, so move to the final list
    if (length(res$sorted_names) <= 1) {
      final_clusters[[length(final_clusters) + 1]] <- res$sorted_names
      next
    }
    
    # Output the members of the currently evaluated group and the computed statistics to the console
    current_members <- paste(res$sorted_names, collapse = ", ")
    cat(sprintf("Evaluating %s [%s]: alpha=%.4f, pval=%.4f, b=%d\n", 
                current_node$id, current_members, current_node$alpha, res$pval, res$b))
    
    # If the computed p-value is greater than or equal to the current alpha (No significant difference)
    if (res$pval >= current_node$alpha) {
      cat("  -> No significant split. Moved to Paused list.\n")
      # Stop splitting and move the node to the paused list for potential future alpha-recycling
      paused_list[[length(paused_list) + 1]] <- current_node
      
    } else {
      # If the p-value is less than alpha (Significant difference), execute the split
      g1_members <- paste(res$group1, collapse = ", ")
      g2_members <- paste(res$group2, collapse = ", ")
      cat(sprintf("  -> Split into G1: [%s] and G2: [%s]\n", g1_members, g2_members))
      
      # Get the number of elements (areas) in each group after the split
      len_g1 <- length(res$group1)
      len_g2 <- length(res$group2)
      
      # Dynamic alpha allocation rule based on the number of elements
      if (len_g1 >= 2 && len_g2 >= 2) {
        # If both can be split further, divide the current alpha equally (alpha / 2) and add to the queue
        active_list[[length(active_list) + 1]] <- list(data = res$data_group1, alpha = current_node$alpha / 2, id = paste0(current_node$id, "_1"))
        active_list[[length(active_list) + 1]] <- list(data = res$data_group2, alpha = current_node$alpha / 2, id = paste0(current_node$id, "_2"))
        
      } else if (len_g1 == 1 && len_g2 >= 2) {
        # If G1 cannot be split (size 1), finalize G1, and pass the entire alpha to G2, then add to the queue
        final_clusters[[length(final_clusters) + 1]] <- res$group1
        active_list[[length(active_list) + 1]] <- list(data = res$data_group2, alpha = current_node$alpha, id = paste0(current_node$id, "_2"))
        
      } else if (len_g1 >= 2 && len_g2 == 1) {
        # If G2 cannot be split (size 1), finalize G2, and pass the entire alpha to G1, then add to the queue
        final_clusters[[length(final_clusters) + 1]] <- res$group2
        active_list[[length(active_list) + 1]] <- list(data = res$data_group1, alpha = current_node$alpha, id = paste0(current_node$id, "_1"))
        
      } else if (len_g1 == 1 && len_g2 == 1) {
        # If both cannot be split (size 1), add both to the final list
        final_clusters[[length(final_clusters) + 1]] <- res$group1
        final_clusters[[length(final_clusters) + 1]] <- res$group2
        # Unused alpha is generated here, so collect it into the global pool (pool_alpha)
        pool_alpha <- pool_alpha + current_node$alpha
        cat(sprintf("  -> Terminal nodes reached. %.4f alpha sent to Pool.\n", current_node$alpha))
      }
    }
    
    # [Alpha-Recycling Phase]
    # Triggered when the evaluation queue is empty, there is surplus alpha in the pool, and paused groups exist
    if (length(active_list) == 0 && pool_alpha > 0 && length(paused_list) > 0) {
      
      # Distribute the pooled alpha equally among the paused groups (bonus alpha)
      bonus_alpha <- pool_alpha / length(paused_list)
      pool_alpha <- 0 # Reset the pool
      
      cat(sprintf(">>> Alpha Recycling Triggered! Adding %.4f to %d paused nodes. <<<\n", bonus_alpha, length(paused_list)))
      
      # Add the bonus alpha to all paused groups and return them to the evaluation queue
      for (i in seq_along(paused_list)) {
        revived_node <- paused_list[[i]]
        revived_node$alpha <- revived_node$alpha + bonus_alpha
        active_list[[length(active_list) + 1]] <- revived_node
      }
      # Clear the paused list since all groups have been returned to the evaluation queue
      paused_list <- list() 
    }
  }
  
  # After the evaluation queue is completely empty, any groups remaining in the paused list (unable to be revived) are finalized
  for (node in paused_list) {
    # Retrieve the row names (area names) directly from the node data to add to the final clusters
    final_clusters[[length(final_clusters) + 1]] <- dimnames(node$data)[[1]]
  }
  
  return(final_clusters)
}

################################################################################
# 4. Result display wrappers
final_groups <- function(clusters) {
  return(clusters)
}

final_groups_with_mean <- function(clusters, original_data){
  # Calculate the overall mean for each area to be used in the final display
  area_means <- apply(original_data, 1, mean)
  result <- list()
  
  # Sort the areas within each cluster based on their original means
  for (i in seq_along(clusters)) {
    cluster_names <- clusters[[i]]
    result[[i]] <- sort(area_means[cluster_names])
  }
  
  return(result)
}