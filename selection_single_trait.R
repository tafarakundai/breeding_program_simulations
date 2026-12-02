#Simulating a base population,
#Selecting parents of the next generation,
#Analysing response to selection between generations,
#EXTRA: Comparing the observed response to selection with a prediction from the Breeder's equation,
#EXTRA: Further analysis with the expanded Breeder's equation, and 
#EXTRA: Selection over many generations.

# Clean the working environment
rm(list = ls())
library(AlphaSimR)

# Set the default plot layout
par(mfrow = c(1, 1))

#Base population

founderGenomes = runMacs(nInd = 100,
                         nChr = 10,
                         segSites = 100,
                         species = "MAIZE")

SP = SimParam$new(founderGenomes)

SP$addTraitA(nQtlPerChr = 100, mean = 10, var = 1)

# Base population with phenotypes 
basePop = newPop(founderGenomes)
heritability = 0.5
basePop = setPheno(basePop, h2 = heritability)

# Histogram of phenotype values in the base population
hist(pheno(basePop), xlab = "Phenotype value", main = "")

# Mean of phenotype values in the base population
meanP(basePop)

# Variance of phenotype values in the base population
varP(basePop)

# Parents of the next generation 

# Collect data
basePopData = data.frame(id = basePop@id, pheno = pheno(basePop)[, 1])

# Save the number of selected individuals for later reuse
nSelected = 20

# Show top individuals by phenotype values
basePopData[order(basePopData$pheno, decreasing = TRUE), ][1:nSelected, ]

# a dedicated function for selecting individuals from a population, 
#`selectInd()`

help(selectInd)

# Select the superior individuals
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Histogram of phenotype values in the selected part of the base population
hist(pheno(basePopSelected), xlim = range(pheno(basePop)), col = "purple",
     xlab = "Phenotype value", main = "")

# Mean of phenotype values in the selected part of the base population
meanP(basePopSelected)

# Variance of phenotype values in the selected part of the base population
varP(basePopSelected)

# Create a new population by randomly crossing the selected individuals.
# We will phenotype the progeny and quantify difference between the populations
# to evaluate what response to selection have we achieved.

# Study the randCross function
help(randCross)

# Cross selected individuals
newPop = randCross(pop = basePopSelected, nCrosses = nInd(basePop))

# Phenotype the progeny
newPop = setPheno(newPop, h2 = heritability)

# Histogram of phenotype values in the new population
hist(pheno(newPop), xlab = "Phenotype value", main = "")

# Mean of phenotype values in the new population
meanP(newPop)

# Variance of phenotype values in the new population
varP(newPop)

# Visualise diff between two generations

phenoRange = range(pheno(c(basePop, newPop)))
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))

# Base population
tmp = hist(pheno(basePop), xlim = phenoRange, xlab = "Phenotype value", main = "Base population")
abline(v = mean(pheno(basePop)), col = "purple", lty = 1, lwd = 3)

# Selected individuals
hist(pheno(basePopSelected), add = TRUE, col = "purple", breaks = tmp$breaks)
abline(v = mean(pheno(basePopSelected)), col = "purple", lty = 2, lwd = 3)

# New generation
hist(pheno(newPop), xlim = phenoRange, xlab = "Phenotype value", main = "New population")
abline(v = mean(pheno(basePop)), col = "black", lty = 1, lwd = 3)
abline(v = mean(pheno(newPop)), col = "purple", lty = 1, lwd = 3)


# Analysing response to selection
# analyse mean phenotypes and genetic values in base pop, selected pop and new pop

# Mean of phenotype and genetic values in the base population
c(meanP(basePop), meanG(basePop))

# Mean of phenotype and genetic values in the selected part of the base population
c(meanP(basePopSelected), meanG(basePopSelected))

# Mean of phenotype and genetic values in the new population
c(meanP(newPop), meanG(newPop))

## selected individuals have higher GV than the average of their populayion

#visualise these differences in phenotype and genetic values and their means, 
# for all three groups of individuals in each generation

par(mfrow = c(2, 2),
    mar = c(4, 4, 2, 1))
# Phenotype values in the base population and the selected individuals
tmp = hist(pheno(basePop), xlim = phenoRange, xlab = "Phenotype value", main = "Base population")
abline(v = mean(pheno(basePop)), col = "purple", lty = 1, lwd = 3)
hist(pheno(basePopSelected), col = "purple", breaks = tmp$breaks, add = TRUE)
abline(v = mean(pheno(basePopSelected)), col = "purple", lty = 2, lwd = 3)

# Genetic values in the base population and the selected individuals
tmp = hist(gv(basePop), xlim = phenoRange, xlab = "Genetic value", main = "Base population")
abline(v = mean(gv(basePop)), col = "purple", lty = 1, lwd = 3)
hist(gv(basePopSelected), col = "purple", breaks = tmp$breaks, add = TRUE)
abline(v = mean(gv(basePopSelected)), col = "purple", lty = 2, lwd = 3)

# Phenotype values in the new population
hist(pheno(newPop), xlim = phenoRange, xlab = "Phenotype value", main = "New population")
abline(v = mean(pheno(basePop)), col = "black", lty = 1, lwd = 3)
abline(v = mean(pheno(newPop)), col = "purple", lty = 1, lwd = 3)

# Genetic values in the new population
hist(gv(newPop), xlim = phenoRange, xlab = "Genetic value", main = "New population")
abline(v = mean(gv(basePop)), col = "black", lty = 1, lwd = 3)
abline(v = mean(gv(newPop)), col = "purple", lty = 1, lwd = 3)

#The resulting histograms clearly show the discrepancy in the distribution
# of phenotype values and genetic values for the selected individuals (in purple).

# EXTRA: Breeder's equation
# response G = SD x h2

#Let's test the breeder's equation on our simulated example.

# Selection differential
(selDiff = meanP(basePopSelected) - meanP(basePop))

# Expected change in the mean of genetic values according to the Breeder's equation
(deltaGExpected = selDiff * heritability)

# Observed change in the mean of genetic values from the simulation
(deltaGObserved = meanG(newPop) - meanG(basePop))

#The expected and observed change in mean genetic value due to selection
# did not match perfectly, but the difference isn't too large.

# Variance of phenotype and genetic values in the base population
c(varP(basePop), varG(basePop))

# Variance of phenotype and genetic values in the parents
c(varP(basePopSelected), varG(basePopSelected))

# Variance of phenotype and genetic values in the new population
c(varP(newPop), varG(newPop))

# EXTRA: Expanded breeder's equation
# Breeder's equation can be expanded further to gain insight into
# the driving factors of selection.responseG = i x r x Sg

# Intensity of selection
(i = selDiff / sqrt(varP(basePop)))
# alternatively we can use the AlphaSimR's selInt() function that is parametrised
# with the proportion of selected individuals and assumes a normal distribution
# for phenotype values (so you might get different values!)
selInt(p = nSelected / nInd(basePop))

# Accuracy of selection
(r = cor(gv(basePop), pheno(basePop)))
par(mfrow = c(1, 1))
plot(y = gv(basePop), x = pheno(basePop),
     ylab = "Genetic value", xlab = "Phenotype values")
points(y = gv(basePopSelected), x = pheno(basePopSelected), col = "purple", pch = 19)

# Expected change in the mean of genetic values according to the expanded Breeder's equation
(deltaGExpected = i * r * sqrt(varG(basePop)))

# Observed change in the mean of genetic values from the simulation
(deltaGObserved = meanG(newPop) - meanG(basePop))

# Observed genetic gain
meanG(newPop) - meanG(basePop)

# Basic Breeder's equation with the assumed heritability
selDiff * heritability

# Basic Breeder's equation with a realised heritability
selDiff * varA(basePop) / varP(basePop)

# Expanded Breeder's equation with a realised genetic variance and estimated accuracy
i * r * sqrt(varG(basePop))

# Expanded Breeder's equation with a realised genetic variance and assumed accuracy
i * (sqrt(varG(basePop)) / sqrt(varP(basePop))) * sqrt(varG(basePop))

# EXTRA: Selection over many generations
# Let's perform selection over 10 generations and save mean and variance of 
# phenotype and genetic values for all and selected individuals in each generation.

# Allocate vectors
nGenerations = 10 + 1 # +1 to store the starting generation
meanPAll = numeric(nGenerations)
varPAll = numeric(nGenerations)
meanGAll = numeric(nGenerations)
varGAll = numeric(nGenerations)
meanPSelected = numeric(nGenerations)
varPSelected = numeric(nGenerations)
meanGSelected = numeric(nGenerations)
varGSelected = numeric(nGenerations)

# Save the starting values
meanPAll[1] = meanP(basePop)
varPAll[1] = varP(basePop)
meanGAll[1] = meanG(basePop)
varGAll[1] = varG(basePop)
meanPSelected[1] = meanP(basePopSelected)
varPSelected[1] = varP(basePopSelected)
meanGSelected[1] = meanG(basePopSelected)
varGSelected[1] = varG(basePopSelected)

# Repeat selection and crossing 
# To make the for loop below simpler we will make a copy of the object basePopSelected
newPopSelected = basePopSelected

# Selection over many generations
for (generation in 1:(nGenerations - 1)) {
  # Cross parents, phenotype progeny, and select new parents
  newPop = randCross(pop = newPopSelected, nCrosses = nInd(basePop))
  newPop = setPheno(newPop, h2 = heritability)
  newPopSelected = selectInd(pop = newPop,
                             nInd = nSelected,
                             use = "pheno")
  # Save summaries
  meanPAll[1 + generation] = meanP(newPop)
  varPAll[1 + generation] = varP(newPop)
  meanGAll[1 + generation] = meanG(newPop)
  varGAll[1 + generation] = varG(newPop)
  meanPSelected[1 + generation] = meanP(newPopSelected)
  varPSelected[1 + generation] = varP(newPopSelected)
  meanGSelected[1 + generation] = meanG(newPopSelected)
  varGSelected[1 + generation] = varG(newPopSelected)
}

# Look at mean phenotype values 
meanPAll

#Let's plot how the means and variances change over generations.
meanRanges = range(c(meanPAll, meanPSelected, meanGAll, meanGSelected))
varRanges = range(c(varPAll, varPSelected, varGAll, varGSelected))

par(mfrow = c(2, 2),
    mar = c(4, 4, 1, 1))

# Plot mean of phenotype values over time
plot(x = 1:nGenerations, y = meanPAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Mean of phenotype values", ylim = meanRanges)
lines(x = 1:nGenerations, y = meanPSelected, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("All", "Selected"),
       lwd = 3, lty = c(1, 2), col = c("black", "purple"), bty = "n")

# Plot mean of genetic values over time
plot(x = 1:nGenerations, y = meanGAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Mean of genetic values", ylim = meanRanges)
lines(x = 1:nGenerations, y = meanGSelected, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("All", "Selected"),
       lwd = 3, lty = c(1, 2), col = c("black", "purple"), bty = "n")

# Plot variance of phenotype values over time
plot(x = 1:nGenerations, y = varPAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Variance of phenotype values", ylim = varRanges)
lines(x = 1:nGenerations, y = varPSelected, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topright", legend = c("All", "Selected"),
       lwd = 3, lty = c(1, 2), col = c("black", "purple"), bty = "n")

# Plot variance of genetic values over time
plot(x = 1:nGenerations, y = varGAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation",lab = "Variance of genetic values", ylim = varRanges)
lines(x = 1:nGenerations, y = varGSelected, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topright", legend = c("All", "Selected"),
       lwd = 3, lty = c(1, 2), col = c("black", "purple"), bty = "n")
