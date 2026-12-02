# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR, simulate founder genomes, set the SP object and define traits
library(AlphaSimR)
founderGenomes = runMacs(nInd = 100,
                         nChr = 10,
                         segSites = 100,
                         species = "MAIZE")
SP = SimParam$new(founderGenomes)

# Define the traits
means = c(10, 10)
vars = c(1, 2)
cors = matrix(data = c( 1.0, -0.5,
                        -0.5,  1.0),
              byrow = TRUE, nrow = 2, ncol = 2)
h2s = c(0.5, 0.5)
SP$addTraitA(nQtlPerChr = 100, mean = means, var = vars, corA = cors)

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

##################################################################
# Allocate containers
nGenerations = 10 + 1 # +1 to store starting generation
meanGAll = vector("list", length = nGenerations)
varGAll = vector("list", length = nGenerations)
corGAll = numeric(nGenerations)

# Save the starting values
meanGAll[[1]] = meanG(basePop)
varGAll[[1]] = varG(basePop)
corGAll[1] = cov2cor(varGAll[[1]])[2, 1]

# First selection step
nSelected = 20
newPopSelected = selectInd(pop = basePop,
                           nInd = nSelected,
                           use = "pheno",
                           trait = 1)

# Selection over many generations
for (generation in 1:(nGenerations - 1)) {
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
###############################################################################

# Selection on an index of two traits

# Select individuals based on highest phenotypes for the first trait
?selIndex()
?selectInd()
# Allocate containers
nGenerations = 10 + 1
meanGIndexAll = vector("list", length = nGenerations)
varGIndexAll = vector("list", length = nGenerations)
corGIndexAll = numeric(nGenerations)

# Save the starting values
meanGIndexAll[[1]] = meanG(basePop)
varGIndexAll[[1]] = varG(basePop)
corGIndexAll[1] = cov2cor(varGIndexAll[[1]])[2, 1]

# Number of selected individuals
nSelected = 20

# First selection step using an index of two traits
newPopSelected = selectInd(pop = basePop,
                           nInd = nSelected,
                           use = "pheno",
                           trait = selIndex,
                           b = c(0.5, 0.5),
                           scale = TRUE)

# Selection over 10 generations
for (generation in 1:(nGenerations - 1)) {
  
  # Cross parents, phenotype progeny, and select new parents
  newPop = randCross(newPopSelected,
                     nCrosses = nInd(basePop))
  
  newPop = setPheno(newPop, h2 = h2s)
  
  newPopSelected = selectInd(pop = newPop,
                             nInd = nSelected,
                             use = "pheno",
                             trait = selIndex,
                             b = c(0.5, 0.5),
                             scale = TRUE)
  
  # Save summaries
  meanGIndexAll[[1 + generation]] = meanG(newPop)
  varGIndexAll[[1 + generation]] = varG(newPop)
  
  corGIndexAll[1 + generation] =
    cov2cor(varGIndexAll[[1 + generation]])[2, 1]
}

#--------------------------------------------------
# Plot results
#--------------------------------------------------

meanGTrait1 = sapply(meanGIndexAll, function(x) x[1])
meanGTrait2 = sapply(meanGIndexAll, function(x) x[2])

meanRanges = range(c(meanGTrait1, meanGTrait2))

varGTrait1 = sapply(varGIndexAll, function(x) x[1, 1])
varGTrait2 = sapply(varGIndexAll, function(x) x[2, 2])

varRanges = range(c(varGTrait1, varGTrait2))

# Plot mean of genetic values over time
plot(x = 1:nGenerations, y = meanGTrait1,
     type = "l", col = "black", lwd = 3,
     xlab = "Generation",
     ylab = "Mean of genetic values",
     ylim = meanRanges)

lines(x = 1:nGenerations, y = meanGTrait2,
      type = "l", col = "purple", lty = 2, lwd = 3)

legend(x = "topleft",
       legend = c("Trait 1", "Trait 2"),
       title = "Index selection",
       lwd = 3, lty = c(1, 2),
       col = c("black", "purple"))

# Plot variance of genetic values over time
plot(x = 1:nGenerations, y = varGTrait1,
     type = "l", col = "black", lwd = 3,
     xlab = "Generation",
     ylab = "Variance of genetic values",
     ylim = varRanges)

### EXTRA: Repeat this exercise with different genetic parameters

#To gain experience with selection on correlated traits, repeat this exercise 
# with different genetic correlation between traits. For example, try setting 
# genetic correlation to -0.75, 0, and 0.75. Can you predict the outcome 
# of such simulations and later corroborate your predictions with a simulation? 
# You can also change heritability for the trait that you are selecting on.
