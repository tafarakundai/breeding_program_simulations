# Multi-trait selection - Independent exercise

#In this independent exercise, you will simulate long-term selection
# with two positively correlated traits but with opposite selection goals.

# Base population
# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR, simulate founder genomes, set the SP object and define traits
library(AlphaSimR)

founderGenomes = runMacs(nInd = 100,
                         nChr = 10,
                         segSites = 100)

SP = SimParam$new(founderGenomes)

# Define the traits
means = c(100, 100)
vars = c(100, 100)
cors = matrix(data = c( 1.0, 0.5,
                        0.5,  1.0),
              byrow = TRUE, nrow = 2, ncol = 2)
h2s = c(0.5, 0.5)
SP$addTraitA(nQtlPerChr = 50, mean = means, var = vars, corA = cors)

# Base population
basePop = newPop(founderGenomes)

# Phenotype the population
basePop = setPheno(basePop, h2 = h2s)

# Explore genetic relationship between traits by plotting and calculating correlation
plot(x = gv(basePop))
cor(gv(basePop))

# Explore phenotype relationship between traits by plotting and calculating correlation
plot(x = pheno(basePop))
cor(pheno(basePop))

#*** The first period with single-trait selection
# Allocate containers
nGenerations = (15 + 15) + 1 # +1 to store starting generation
meanGAll = vector("list", length = nGenerations)
varGAll = vector("list", length = nGenerations)
corGAll = numeric(nGenerations)

# Save the starting values
meanGAll[[1]] = meanG(basePop)
varGAll[[1]] = varG(basePop)
corGAll[1] = cov2cor(varGAll[[1]])[2, 1]

# Initial selection
nSelected = 25
  newPopSelected = selectInd(pop = basePop,
                             nInd = nSelected,
                             use = "pheno",
                             trait = 1)

# Selection over 15 generations with selection on trait 1 only
for (generation in 1:15) {
  cat("Working on the Generation:", generation, "\n")
  # Cross parents, phenotype progeny, and select new parents
  newPop = randCross(newPopSelected, nCrosses = nInd(basePop))
  newPop = setPheno(newPop, h2 = h2s)
  
  newPopSelected = selectInd(pop = newPop,
                             nInd = nSelected,
                             use = "pheno", 
                             trait = 1)
  
  # Save summaries
  meanGAll[[1 + generation]] = meanG(newPop)
  varGAll[[1 + generation]] = varG(newPop)
  corGAll[1 + generation] = cov2cor(varGAll[[1 + generation]])[2, 1]
}

#Inspect the result of selecting for the first trait on
# Plot results
meanGTrait1 = sapply(meanGAll[1:15], function(x) x[1])
meanGTrait2 = sapply(meanGAll[1:15], function(x) x[2])
meanRanges = range(c(meanGTrait1, meanGTrait2))

varGTrait1 = sapply(varGAll[1:15], function(x) x[1, 1])
varGTrait2 = sapply(varGAll[1:15], function(x) x[2, 2])
varRanges = range(c(varGTrait1, varGTrait2))

# Plot mean of genetic values over time
plot(x = 1:15, y = meanGTrait1, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Mean of genetic values", ylim = meanRanges)
lines(x = 1:15, y = meanGTrait2, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("1", "2"), title = "Trait",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"))

# Plot variance of genetic values over time
plot(x = 1:15, y = varGTrait1, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Variance of genetic values", ylim = varRanges)
lines(x = 1:15, y = varGTrait2, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("1", "2"), title = "Trait",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"))

# Plot correlation between genetic values over time
plot(x = 1:15, y = corGAll[1:15], type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Genetic correlation") 

##########################################################################
# Selection over additional 15 generations with a switch to index-selection
for (generation in 16:30) {
  cat("Working on the Generation:", generation, "\n")
  # Cross parents, phenotype progeny, and select new parents
  newPop = randCross(newPopSelected, nCrosses = nInd(basePop))
  newPop = setPheno(newPop, h2 = h2s)
  
  newPopSelected = selectInd(pop = newPop, 
                             nInd = nSelected, 
                             use = "pheno", 
                             trait = selIndex, b = c(0.5, 0.5), scale = TRUE)
  # Save summaries
  meanGAll[[1 + generation]] = meanG(newPop)
  varGAll[[1 + generation]] = varG(newPop)
  corGAll[1 + generation] = cov2cor(varGAll[[1 + generation]])[2, 1]
}

###################################
# Plot results
meanGTrait1 = sapply(meanGAll, function(x) x[1])
meanGTrait2 = sapply(meanGAll, function(x) x[2])
meanRanges = range(c(meanGTrait1, meanGTrait2))

varGTrait1 = sapply(varGAll, function(x) x[1, 1])
varGTrait2 = sapply(varGAll, function(x) x[2, 2])
varRanges = range(c(varGTrait1, varGTrait2))

# Plot mean of genetic values over time
plot(x = 1:nGenerations, y = meanGTrait1, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Mean of genetic values", ylim = meanRanges)
lines(x = 1:nGenerations, y = meanGTrait2, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("1", "2"), title = "Trait",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"))

# Plot variance of genetic values over time
plot(x = 1:nGenerations, y = varGTrait1, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Variance of genetic values", ylim = varRanges)
lines(x = 1:nGenerations, y = varGTrait2, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("1", "2"), title = "Trait",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"))

# Plot correlation between genetic values over time
plot(x = 1:nGenerations, y = corGAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Genetic correlation")