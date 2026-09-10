##############################################################################################################
source("test_function.R")
source("ANOVATS4_functions_Bonferroni.R")

set.seed(120)

A <- 4
T <- 20
n <- rep(T, A)
n_start <- 1000
coef <- coefmat_iid(A)
data <- VMA1_iid(max(n), n_start, coef, A, 1) # normal
means <- c(0,2,2,4)

for (i in 1:length(means)){
  data[,i] <- data[,i] + means[i]
}

data <- array(data, dim=c(T,1,A))
data <- aperm(data, c(3, 2, 1))  
dimnames(data) <- list(paste0("Area", 1:A), NULL, NULL)


res <- run_dynamic_segmentation(data, initial_alpha = 0.05)
print(final_groups_with_mean(res, data)) 


