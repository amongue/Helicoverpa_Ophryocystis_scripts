library("phytools")
library("phangorn")
library("msa")
library("seqinr")
setwd("C:/Users/andre/Documents/Documents/Documents/OE/ATPases/")

file <- "Monarch-Api_aln_Lehane-Manual_aln_Trimmed_OH.fa"
dat <- read.phyDat(file, type = "AA", format="fasta")


basename <- "Lehane_seqs+Apicomplex"
figW <- 7
figH <- 9


# compute a neighbor joining tree
dm <- dist.ml(dat, model="JTT")
tree <- NJ(dm)
plot(ladderize(tree), cex=0.7)

(mt <- modelTest(dat, model=c("JTT", "LG", "WAG"), multicore=F))
# run all available amino acid models
#(mt <- modelTest(dat, model="all", multicore=TRUE))


# Perform actual ML analysis using best fitting model from model test
set.seed(123) # aiming for reproducibility
# control arg just prevents copious output
fit <- pml_bb(mt, control = pml.control(trace = 0))
print(fit)
#model: LG+G(4)+I 
#loglikelihood: -18295.62 
#unconstrained loglikelihood: -1419.181 
#Proportion of invariant sites: 0.03890439 
#Discrete gamma model
#Number of rate categories: 4 
#Shape parameter: 1.034906 
#Rate matrix: LG 

plot(ladderize(fit$tree, right=T), type = "tidy", cex = .7)

plot(ladderize(fit$tree, right=T), type = "fan", cex = .5)

write.tree(fit$tree, file = "Mongue_OH_ML.nwk")






