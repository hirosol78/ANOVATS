# This code is to define functions for ANOVATS

##############################################################################################################
# a function which returns subsampling based p-value

condition <- function(data) {
  
  b <- minimum_volatility_b(data, rep(dim(data)[3], dim(data)[1]), c_min = 2, c_max = 5, step_b = 1, alpha = 0.05, k = 1, show_plot = TRUE)$optimal_b
  
  pval <- GALTmethod_subsample(data, rep(dim(data)[3], dim(data)[1]), b) 
  return(list(pval=pval, b=b))
}

##############################################################################################################
# a function which divide a group into two groups if p-value <0.05

divide_areas <- function(data){

# mean vector of areas
area_means <- apply(data, 1, mean)

# the indices that sort area_means in ascending order
sorted_indices <- order(area_means)

# sorted area_means in ascending order
  sorted_means <- area_means[sorted_indices]

# reorders the area names based on the ascending order of area_means
  sorted_names <- dimnames(data)[[1]][sorted_indices]
  
# Rearranges the rows of data to match the ascending order of area_means
          data <- data[sorted_indices, , , drop = FALSE]

# calculate p-value and optimal b
          cond_result <- condition(data)
                 pval <- cond_result$pval
                    b <- cond_result$b
          
# if the number of areas is one or p-values>=0.05, return the data without grouping
if (length(sorted_names) <= 1 || !(pval<0.05)) {
  
  return(list(group1 = sorted_names,
                data = data,
              group2 = "NULL",
                pval = pval,
                   b = b))
  
} else{
  
# if both conditions are true, return the data with grouping 

# find the largest difference and its location in the sorted_means
      diff_means <- diff(sorted_means)
  max_diff_index <- which.max(diff_means)

# splits areas into two groups based on the largest difference in the sorted_means
  
  group1 <- sorted_names[1:max_diff_index]
  group2 <- sorted_names[(max_diff_index + 1):length(sorted_names)]
  
  data_group1 <- data[1:max_diff_index, , , drop = FALSE]
  data_group2 <- data[(max_diff_index + 1):length(sorted_names), , , drop = FALSE]
  
  return(list(      group1 = group1,
               data_group1 = data_group1,
                    group2 = group2, 
               data_group2 = data_group2,
                      pval = pval,
                         b = b))
}}

##############################################################################################################
# a function to recursively divide areas based on the function "divide_areas"

recursive_divide_areas <- function(data, depth = 1) {

  result <- list()
  
  # divide the input data
  res <- divide_areas(data)
  
  # store the results
  result$group1   <- res$group1
  result$group2   <- res$group2
  result$pval     <- res$pval
  result$b        <- res$b
  result$depth    <- depth   # save the depth of the hierarchy
  result$children <- list()  # a list to store child nodes.
  
  print_hierarchical_results(result)
  
  # if the conditions are satisfied, divide a group into two subgroups (group 1 and 2)
  # group 1
  if (length(res$group1) > 1 && res$pval < 0.05) {
    child_result1 <- recursive_divide_areas(res$data_group1, depth + 1)  # Recursively divides the data
    result$children[[1]] <- child_result1  # store the results as child nodes
  }
  
  # group 2
  if (length(res$group2) > 1 && res$pval < 0.05) {
    child_result2 <- recursive_divide_areas(res$data_group2, depth + 1)  # Recursively divides the data
    result$children[[2]] <- child_result2  # store the results as child nodes
  }
  
  return(result)

}

##############################################################################################################
# a function to display results hierarchically

print_hierarchical_results <- function(results, indent = "") {
  cat(paste(indent, "Depth:", results$depth, "b:", results$b, "\n"))
  cat(paste(indent, "  Group 1:", paste(results$group1, collapse = ", "), "\n"))
  if (!is.null(results$group2)) {
    cat(paste(indent, "  Group 2:", paste(results$group2, collapse = ", "), "\n"))
  }
  cat(paste(indent, "  p-value:", results$pval, "\n"))
  
# Recursively displays if there are child nodes
  if (length(results$children) > 0) {
    for (i in seq_along(results$children)) {
      cat(paste(indent, "  Children Group", i, ":\n"))
      print_hierarchical_results(results$children[[i]], paste(indent, "    "))
    }
  }
}

##############################################################################################################
# function to return the first element of group2 as a vector if pval is less than 0.05

collect_group2_elements <- function(results) {
  group2_elements <- character(0)
  
  if (!is.null(results$group2) && results$pval < 0.05) {
    group2_elements <- c(group2_elements, results$group2[1])
  }
  
# Recursively collect if there are child nodes
  if (length(results$children) > 0) {
    for (child in results$children) {
      group2_elements <- c(group2_elements, collect_group2_elements(child))
    }
  }
  
  return(group2_elements) 
}

##############################################################################################################
# function to display the results of grouping

final_groups <- function(res){
group2_elements_vector <- collect_group2_elements(res)

area_means <- apply(data, 1, mean)
sorted_indices <- order(area_means)
sorted_means <- area_means[sorted_indices]
sorted_names <- dimnames(data)[[1]][sorted_indices]
indices_in_sorted_names <- match(group2_elements_vector, sorted_names)

# Sort positions of first elements of groups2 in ascending order in the vector of sorted_means
sorted_indices <- sort(indices_in_sorted_names)

split_index <- sorted_indices - 1  # get the position of the last elements of group 1

result <- list()  

if (length(split_index) >= 1) {
  # Add the first group to the result
  result[[1]] <- sorted_names[1:split_index[1]]
  
  if (length(split_index) >= 2) {
    # Add subsequent groups to the result
    for (i in 1:(length(split_index) - 1)) {
        result[[i + 1]] <- sorted_names[(split_index[i] + 1):split_index[i + 1]]
    }
  }
  
  # Add the last group to the result
    result[[length(result) + 1]] <- sorted_names[(split_index[length(split_index)] + 1):A]
  
} else {
  
  # if split_index is empty, return all sorted names
  result[[1]] <- sorted_names[1:A]
  
}

return(result)  
}

##############################################################################################################
# function to display the results of grouping with means

final_groups_with_mean <- function(res){
  group2_elements_vector <- collect_group2_elements(res)
  
  area_means <- apply(data, 1, mean)
  sorted_indices <- order(area_means)
  sorted_means <- area_means[sorted_indices]
  sorted_names <- dimnames(data)[[1]][sorted_indices]
  indices_in_sorted_names <- match(group2_elements_vector, sorted_names)
  
  # Sort positions of first elements of groups2 in ascending order in the vector of sorted_means
  sorted_indices <- sort(indices_in_sorted_names)
  
  split_index <- sorted_indices - 1  # get the position of the last elements of group 1
  
  result <- list()  
if (length(split_index) >= 1) {

    result[[1]] <-sorted_means[1:split_index[1]]
  
  if (length(split_index) >= 2){
    for (i in 1:(length(split_index) - 1)) {
      result[[i + 1]] <- sorted_means[(split_index[i] + 1):split_index[i + 1]]
    }
  }
  
  if (split_index[length(split_index)] < A) {
    result[[length(result) + 1]] <- sorted_means[(split_index[length(split_index)] + 1):A]
  }
  
} else {
  result[[1]] <- sorted_means[1:A]
}
  
  return(result)  
}

##############################################################################################################
