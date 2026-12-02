# Multi-trait selection 

# Base population with two correlated traits

#founder maize genomes with 10 chromosomes 
# for 100 founders and capture 100 segregating sites per chromosome.

# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR, simulate founder genomes, and set the SP object
library(AlphaSimR)

# ... this runMacs() call will take quite a bit of time to run ...
founderGenomes = runMacs(nInd = 100,
                         nChr = 10,
                         segSites = 100,
                         species = "MAIZE")
SP = SimParam$new(founderGenomes)

means = c(10, 10)
vars = c(1, 2)
cors = matrix(data = c(1.0, 0.6,
                       0.6, 1.0),
              byrow = TRUE, nrow = 2, ncol = 2)
h2s = c(0.5, 0.5)

# Define the traits
SP$addTraitA(nQtlPerChr = 100, mean = means, var = vars, corA = cors)
str(SP$traits)

# Base population
basePop = newPop(founderGenomes)
basePop

head(gv(basePop))

# Explore genetic relationship between traits
plot(x = gv(basePop),
     xlab = "Genetic value - trait 1", ylab = "Genetic value - trait 2")

# Genetic covariance matrix (variances on diagonal and covariance on off-diagonal elements)
(VarG = varG(basePop))

# Genetic correlation matrix (correlation off-diagonal on off-diagonal elements)
cov2cor(VarG)

# Equivalent to the above
cor(gv(basePop))

# Phenotype the population
basePop = setPheno(basePop, h2 = h2s)
head(pheno(basePop))

# Explore phenotype relationship between traits
plot(x = pheno(basePop),
     xlab = "Phenotype value - trait 1", ylab = "Phenotype value - trait 2")

# Phenotype covariance matrix (variances on diagonal and covariance on off-diagonal elements)
(VarP = varP(basePop))

# Phenotype correlation matrix (correlation off-diagonal on off-diagonal elements)
cov2cor(VarP)


help(setPheno)

# Selection on a single trait and multi-trait response to selection

# Select individuals based on highest phenotypes for the first trait
nSelected = 20
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno",
                            trait = 1)
basePopSelected

# Average phenotype value for all individuals
(meanPAll = meanP(basePop))

# Average phenotype value for selected individuals
(meanPSel = meanP(basePopSelected))

# Selection differential for both traits
(selDiff = meanPSel - meanPAll)

pheno = pheno(basePop)
gv = gv(basePop)
gvSel = gv(basePopSelected)
phenoSel = pheno(basePopSelected)

phenoRange = range(pheno)
gvRange = range(gv)
ranges = range(phenoRange, gvRange)

par(mfrow = c(1, 1))
plot(x = pheno[, 1], y = pheno[, 2],
     xlab = "Phenotype value - trait 1", ylab = "Phenotype value - trait 2",
     xlim = ranges, ylim = ranges, col = "black")
points(x = phenoSel[, 1], y = phenoSel[, 2], pch = 19, col = "purple")
abline(v = meanP(basePop)[1], col = "purple", lwd = 3)
abline(h = meanP(basePop)[2], col = "purple", lwd = 3) 
abline(v = meanP(basePopSelected)[1], col = "purple", lwd = 3, lty =2)
abline(h = meanP(basePopSelected)[2], col = "purple", lwd = 3, lty =2)

plot(x = gv[, 1], y = gv[, 2],
     xlab = "Genetic value - trait 1", ylab = "Genetic value - trait 2",
     xlim = ranges, ylim = ranges, col = "black")
points(x = gvSel[, 1], y = gvSel[, 2], pch = 19, col = "purple")
abline(v = meanG(basePop)[1], col = "purple", lwd = 3)
abline(h = meanG(basePop)[2], col = "purple", lwd = 3) 
abline(v = meanG(basePopSelected)[1], col = "purple", lwd = 3, lty =2)
abline(h = meanG(basePopSelected)[2], col = "purple", lwd = 3, lty =2)

# Genetic covariances and correlation before selection (all individuals)
print("VarGBasePop")
(varGBasePop = varG(basePop))
print("CorGBasePop")
cov2cor(varGBasePop)

# Genetic covariances and correlation after selection (selected individuals)
print("VarGBasePopSelected")
(varGbasePopSelected = varG(basePopSelected))
print("CorGBasePopSelected")
cov2cor(varGbasePopSelected)

# Phenotype covariances and correlation before selection (all individuals)
print("VarPBasePop")
(varPBasePop = varP(basePop))
print("CorPBasePop")
cov2cor(varPBasePop)

# Phenotype covariances and correlation after selection (selected individuals)
print("VarPBasePopSelected")
(varPbasePopSelected = varP(basePopSelected))
print("CorPBasePopSelected")
cov2cor(varPbasePopSelected)


# EXTRA: Genetic change within and between generations
# When traits are correlated, response to selection is a function of genetic and
# phenotype covariance matrices, selection direction, and selection pressure
# we put on the traits.
# response G = Vg*Vp-1S

# Genetic covariance matrix
(Vg = varG(basePop))

# Phenotype covariance matrix
(Vp = varP(basePop))

# Phenotype covariance matrix
(Vp = varP(basePop))

# Expected genetic change (predicted from the multi-trait breeder's equation)
(deltaGExpected = c(Vg %*% solve(Vp) %*% selDiff))

# Observed genetic change
(deltaGObserved = meanG(basePopSelected) - meanG(basePop))


# How accurately the breeder's equation predicts the response to selection will
# depend on how well the assumptions of the equation are met.

# Cross the parents and phenotype progeny
newPop = randCross(basePopSelected, nCrosses = nInd(basePop))
newPop = setPheno(newPop, h2 = h2s)

# Observed genetic change WITHIN a generation
(deltaGWithinGeneration = meanG(basePopSelected) - meanG(basePop))

# Observed genetic change BETWEEN generations
(deltaGBetweenGeneration = meanG(newPop) - meanG(basePop))

# Evaluate trait covariances and correlatons
# ... in the base population
print("VarGBase")
(VgBase = varG(basePop))
print("CorGBase")
cov2cor(VgBase)

# ... in the base population - selected
print("VarGBaseSel")
(VgBaseSel = varG(basePopSelected))
print("CorGBaseSel")
cov2cor(VgBaseSel)

# ... in the new population
print("VarGNew")
(VgNew = varG(newPop))
print("CorGNew")
cov2cor(VgNew)

#Now, let's plot the phenotype and genetic values for both the base and 
# new generation to inspect changes due to selection.

par(mfrow = c(2, 2),
    mar = c(4, 4, 2, 1))

pheno = pheno(basePop)
phenoSel = pheno(basePopSelected)
phenoNew = pheno(newPop)

gv = gv(basePop)
gvSel = gv(basePopSelected)
gvNew = gv(newPop)

phenoRange = range(c(pheno, phenoNew))
gvRange = range(c(gv, gvNew))
ranges = range(phenoRange, gvRange)

plot(x = pheno[, 1], y = pheno[, 2],
     xlab = "Phenotype value - trait 1", ylab = "Phenotype value - trait 2",
     xlim = ranges, ylim = ranges, col = "black",
     main = "Base population")
points(x = phenoSel[, 1], y = phenoSel[, 2], pch = 19, col = "purple")
abline(v = meanP(basePop)[1], col = "purple", lwd = 3)
abline(h = meanP(basePop)[2], col = "purple", lwd = 3) 
abline(v = meanP(basePopSelected)[1], col = "purple", lwd = 3, lty =2)
abline(h = meanP(basePopSelected)[2], col = "purple", lwd = 3, lty =2)

plot(x = gv[, 1], y = gv[, 2],
     xlab = "Genetic value - trait 1", ylab = "Genetic value - trait 2",
     xlim = ranges, ylim = ranges, col = "black",
     main = "Base population")
points(x = gvSel[, 1], y = gvSel[, 2], pch = 19, col = "purple")
abline(v = meanG(basePop)[1], col = "purple", lwd = 3)
abline(h = meanG(basePop)[2], col = "purple", lwd = 3) 
abline(v = meanG(basePopSelected)[1], col = "purple", lwd = 3, lty =2)
abline(h = meanG(basePopSelected)[2], col = "purple", lwd = 3, lty =2)

plot(x = phenoNew[, 1], y = phenoNew[, 2],
     xlab = "Phenotype value - trait 1", ylab = "Phenotype value - trait 2",
     xlim = ranges, ylim = ranges, col = "black",
     main = "New population")
abline(v = meanP(basePop)[1], col = "black", lwd = 3)
abline(h = meanP(basePop)[2], col = "black", lwd = 3)
abline(v = meanP(newPop)[1], col = "purple", lwd = 3)
abline(h = meanP(newPop)[2], col = "purple", lwd = 3)

plot(x = gvNew[, 1], y = gvNew[, 2],
     xlab = "Genetic value - trait 1", ylab = "Genetic value - trait 2",
     xlim = ranges, ylim = ranges, col = "black",
     main = "New population")
abline(v = meanG(basePop)[1], col = "black", lwd = 3)
abline(h = meanG(basePop)[2], col = "black", lwd = 3)
abline(v = meanG(newPop)[1], col = "purple", lwd = 3)
abline(h = meanG(newPop)[2], col = "purple", lwd = 3)

## EXTRA: Selection over many generations

#perform selection on the first trait over many generations and track long-term changes
# in genetic means, variances, and covariances (or correlations) between the two traits.

# Allocate containers
nGenerations = 10 + 1 # +1 to store starting generation
meanGAll = vector("list", length = nGenerations)
varGAll = vector("list", length = nGenerations)
corGAll = numeric(nGenerations)

# Save the starting values
meanGAll[[1]] = meanG(basePop)
varGAll[[1]] = varG(basePop)
corGAll[1] = cov2cor(varGAll[[1]])[2, 1]

#Repeat selection and crossing
# To make the for loop below simpler we will make a copy of the object basePopSelected
newPopSelected = basePopSelected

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

#Let's now plot how the means, variances, and correlations changed over these generations.

meanGTrait1 = sapply(meanGAll, function(x) x[1])
meanGTrait2 = sapply(meanGAll, function(x) x[2])
meanRanges = range(c(meanGTrait1, meanGTrait2))

varGTrait1 = sapply(varGAll, function(x) x[1, 1])
varGTrait2 = sapply(varGAll, function(x) x[2, 2])
varRanges = range(c(varGTrait1, varGTrait2))

par(mfrow = c(1, 1))

# Plot mean of genetic values over generations
plot(x = 1:nGenerations, y = meanGTrait1, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Mean of genetic values", ylim = meanRanges)
lines(x = 1:nGenerations, y = meanGTrait2, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("1", "2"), title = "Trait",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"))

# Plot variance of genetic values over generations
plot(x = 1:nGenerations, y = varGTrait1, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Variance of genetic values", ylim = varRanges)
lines(x = 1:nGenerations, y = varGTrait2, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c("1", "2"), title = "Trait",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"))

# Plot correlation between genetic values over generations
plot(x = 1:nGenerations, y = corGAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Genetic correlation", ylim = c(-1, 1))












