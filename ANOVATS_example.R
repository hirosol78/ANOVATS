##############################################################################################################
# Note on Input Data Format:
# The core functions such as `recursive_divide_areas()` are designed exclusively for univariate time series. 
# However, the functions require the input data to be formatted as a 3-dimensional array with the specific 
# dimension order: (Area, 1, Time). Therefore, the input dimensions must be strictly formatted as `(A, 1, T)`, 
# where `A` is the number of areas and `T` is the length of the time series. The second dimension is 
# essentially a dummy dimension and must always be 1.
##############################################################################################################


source("test_function.R")
source("ANOVATS4_functions.R")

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

pdf(file = "ex_plot.pdf", width = 10, height = 6.5)
plot(1:T,data[1,1,], type="b", col=1, lty=1, pch=1, cex.main=2, cex.axis=2, ylim=c(-3,8.5), lwd=2,
     ylab="", xlab="time")

for (i in 2:A){
  lines(1:T,data[i,1,], type="b", col=i, lty=i, pch=i, cex.main=2, cex.axis=2, lwd=2)
}

legend("topleft",
       legend = c("Area_1","Area_2","Area_3","Area_4"),
       col = 1:4,
       lty = 1:4,
       pch = 1:4,
       cex = 1.5,
       bg = "transparent")
dev.off()


pdf(file = "ex_boxplot.pdf", width = 10, height = 6.5)
boxplot(data[1,1,],data[2,1,],data[3,1,],data[4,1,],
        names = c("Area_1","Area_2","Area_3","Area_4"), cex.axis = 2,
        main= "boxplot")
dev.off()

res <- recursive_divide_areas(data)
final_groups(res)
final_groups_with_mean(res)



