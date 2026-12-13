# Use the same algebraic ordering as the scMC matrix-vector implementation.
args <- commandArgs(trailingOnly=TRUE)
folder <- args[1]
seed <- as.integer(args[2])
suppressPackageStartupMessages(library(RSpectra))
p <- scan(file.path(folder,"shape.txt"),quiet=TRUE)[2]
mat <- matrix(readBin(file.path(folder,"A.bin"),"double",n=p*p,size=8,endian="little"),nrow=p)
stopifnot(ncol(mat)==p,isSymmetric(mat))
for (limit in c(1000L,5000L)) {
    set.seed(seed)
    result <- eigs_sym(mat,k=40,which="LA",opts=list(maxitr=limit))
    message("Iteration cap ",limit,", returned ",result$nconv," components")
    if (result$nconv==40L) break
}
stopifnot(result$nconv==40L)
writeBin(as.double(result$vectors),file.path(folder,"vectors.bin"),size=8,endian="little")
write.csv(data.frame(seed=seed,maxitr=limit,niter=result$niter,nconv=result$nconv),
          file.path(folder,"solver.csv"),row.names=FALSE)
