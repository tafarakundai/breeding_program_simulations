# Evaluate response to selection 
# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR, simulate founder genomes, define a trait, and simulate a base population
library(AlphaSimR)

# Base population 
founderGenomes = runMacs(nInd = 100,
                         nChr = 10,
                         segSites = 100,
                         species = "MAIZE")
SP = SimParam$new(founderGenomes)
SP$addTraitA(nQtlPerChr = 100, mean = 10, var = 1)
basePop = newPop(founderGenomes)

# Accuracy of selection (one generation)
# Define parameters for the scenario with trait heritability of 0.5 and 50 selected
heritability = 0.5
nSelected = 50
  
# Phenotype base population
basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Create a new population and phenotype it
newPop = randCross(basePopSelected, nCrosses = nInd(basePop))
newPop = setPheno(newPop, h2 = heritability)

# Evaluate observed response to selection between generations
# (as the difference between the mean of genetic values)
(deltaGObserved_h205 = meanG(newPop) - meanG(basePop))

# Quantify the intensity of selection
# (using the function selInt())

help("selInt")
(selInt_h205 = selInt(p = 50 / 100))

# Quantify the accuracy of selection
# (as the correlation between genetic value and selection criterion)
(selAcc_h205 = cor(gv(basePop), pheno(basePop)))

# Quantify the standard deviation of genetic values
(sdGen_h205 = sqrt(varG(basePop)))

# Predict expected response to selection between generations
(deltaGExpected_h205 = selInt_h205 * selAcc_h205  * sdGen_h205)

############################################################
# Define parameters for the scenario with trait heritability of 0.5 and 50 selected
heritability = 0.1
nSelected = 50

# Phenotype base population

basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Create a new population and phenotype it
newPop = randCross(basePopSelected, nCrosses = nInd(basePop))
newPop = setPheno(newPop, h2 = heritability)

# Evaluate observed response to selection between generations
# (as the difference between the mean of genetic values)
(deltaGObserved_h201 = meanG(newPop) - meanG(basePop))

# Quantify the intensity of selection
# (using the function selInt())
(selInt_h201 = selInt(p = 50 / 100))

# Quantify the accuracy of selection
# (as the correlation between genetic value and selection criterion)
(selAcc_h201 = cor(gv(basePop), pheno(basePop)))

# Quantify the standard deviation of genetic values
(sdGen_h201 = sqrt(varG(basePop)))

# Predict expected response to selection between generations
(deltaGExpected_h201 = selInt_h201 * selAcc_h201  * sdGen_h201)

###################################################
heritability = 0.9
nSelected = 50

# Phenotype base population

basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Create a new population and phenotype it
newPop = randCross(basePopSelected, nCrosses = nInd(basePop))
newPop = setPheno(newPop, h2 = heritability)

# Evaluate observed response to selection between generations
# (as the difference between the mean of genetic values)
(deltaGObserved_h209 = meanG(newPop) - meanG(basePop))

# Quantify the intensity of selection
# (using the function selInt())
(selInt_h209 = selInt(p = 50 / 100))

# Quantify the accuracy of selection
# (as the correlation between genetic value and selection criterion)
(selAcc_h209 = cor(gv(basePop), pheno(basePop)))

# Quantify the standard deviation of genetic values
(sdGen_h209 = sqrt(varG(basePop)))

# Predict expected response to selection between generations
(deltaGExpected_h209 = selInt_h209 * selAcc_h209  * sdGen_h209)

#########################################################################
# Intensity of selection (one generation)
# Define parameters for the scenario with trait heritability of 0.5 and 50 selected
heritability = 0.5
nSelected = 20

# Phenotype base population
basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Create a new population and phenotype it
newPop = randCross(basePopSelected, nCrosses = nInd(basePop))
newPop = setPheno(newPop, h2 = heritability)

# Evaluate observed response to selection between generations
# (as the difference between the mean of genetic values)
(deltaGObserved_n20 = meanG(newPop) - meanG(basePop))

# Quantify the intensity of selection
# (using the function selInt())

help("selInt")
(selInt_n20 = selInt(p = 20 / 100))

# Quantify the accuracy of selection
# (as the correlation between genetic value and selection criterion)
(selAcc_n20 = cor(gv(basePop), pheno(basePop)))

# Quantify the standard deviation of genetic values
(sdGen_n20 = sqrt(varG(basePop)))

# Predict expected response to selection between generations
(deltaGExpected_n20 = selInt_n20 * selAcc_n20  * sdGen_n20)

###########################################################
heritability = 0.5
nSelected = 10

# Phenotype base population
basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Create a new population and phenotype it
newPop = randCross(basePopSelected, nCrosses = nInd(basePop))
newPop = setPheno(newPop, h2 = heritability)

# Evaluate observed response to selection between generations
# (as the difference between the mean of genetic values)
(deltaGObserved_n10 = meanG(newPop) - meanG(basePop))

# Quantify the intensity of selection
# (using the function selInt())

help("selInt")
(selInt_n10 = selInt(p = 10 / 100))

# Quantify the accuracy of selection
# (as the correlation between genetic value and selection criterion)
(selAcc_n10 = cor(gv(basePop), pheno(basePop)))

# Quantify the standard deviation of genetic values
(sdGen_n10 = sqrt(varG(basePop)))

# Predict expected response to selection between generations
(deltaGExpected_n10 = selInt_n10 * selAcc_n10  * sdGen_n10)

# COMBINE ALL RESULTS INTO A DATA FRAME 
results = data.frame(h2 = c(0.5, 0.1, 0.9, 0.5, 0.5),
                     nSelected = c(50, 50, 50, 20, 10),
                     deltaGObserved = c(deltaGObserved_h205, deltaGObserved_h201, deltaGObserved_h209, deltaGObserved_n20, deltaGObserved_n10),
                     deltaGExpected = c(deltaGExpected_h205, deltaGExpected_h201, deltaGExpected_h209, deltaGExpected_n20, deltaGExpected_n10),
                     selInt = c(selInt_h205, selInt_h201, selInt_h209, selInt_n20, selInt_n10),
                     selAcc = c(selAcc_h205, selAcc_h201, selAcc_h209, selAcc_n20, selAcc_n10),
                     sdGen = c(sdGen_h205, sdGen_h201, sdGen_h209, sdGen_n20, sdGen_n10))
print(results)

#########################################################################
# EXTRA:  Intensity of selection (many generations)
# Set simulation parameters for the scenario with trait heritability of 0.5 and 10 selected
heritability = 0.5
nSelected = 10

# Phenotype base population
basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Allocate vectors
nGenerations = 50 + 1 # +1 to store starting generation
meanGAll = numeric(nGenerations)
varGAll = numeric(nGenerations)

# Save the starting values
meanGAll[1] = meanG(basePop)
varGAll[1] = varG(basePop)

# To make the for loop below simpler we will make a copy of the object basePopSelected
newPopSelected = basePopSelected

# Selection over many generations
for (generation in 1:(nGenerations - 1)) {
  # Cross parents, phenotype progeny, and select new parents
  newPop = randCross(newPopSelected, nCrosses = nInd(basePop))
  newPop = setPheno(newPop, h2 = heritability)
  newPopSelected = selectInd(pop = newPop,
                             nInd = nSelected,
                             use = "pheno")
  # Save summaries
  meanGAll[1 + generation] = meanG(newPop)
  varGAll[1 + generation] = varG(newPop)
}

# Now save these outputs by copying the objects
meanGAll_n10 = meanGAll
varGAll_n10 = varGAll


# Set simulation parameters for the scenario with trait heritability of 0.5 and 50 selected

heritability = 0.5
nSelected = 50

# Phenotype base population
basePop = setPheno(basePop, h2 = heritability)

# Select the best performing individuals according to their phenotype
basePopSelected = selectInd(pop = basePop,
                            nInd = nSelected,
                            use = "pheno")

# Allocate vectors
nGenerations = 50 + 1 # +1 to store starting generation
meanGAll = numeric(nGenerations)
varGAll = numeric(nGenerations)

# Save the starting values
meanGAll[1] = meanG(basePop)
varGAll[1] = varG(basePop)

# To make the for loop below simpler we will make a copy of the object basePopSelected
newPopSelected = basePopSelected

# Selection over many generations
for (generation in 1:(nGenerations - 1)) {
  # Cross parents, phenotype progeny, and select new parents
  newPop = randCross(newPopSelected, nCrosses = nInd(basePop))
  newPop = setPheno(newPop, h2 = heritability)
  newPopSelected = selectInd(pop = newPop,
                             nInd = nSelected,
                             use = "pheno")
  # Save summaries
  meanGAll[1 + generation] = meanG(newPop)
  varGAll[1 + generation] = varG(newPop)
}

# Now save these outputs by copying the objects
meanGAll_n50 = meanGAll
varGAll_n50 = varGAll

###PLOT BOTH 
par(mfrow = c(2, 1),
    mar = c(4, 4, 1, 1))

# Plot mean of genetic values over time
meanRanges = range(c(meanGAll_n10, meanGAll_n50))
plot(x = 1:nGenerations, y = meanGAll_n10, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Mean of genetic values", ylim = meanRanges)
lines(x = 1:nGenerations, y = meanGAll_n50, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topleft", legend = c(10, 50), title = "nSelected",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"), bty = "n")

# Plot variance of genetic values over time
varRanges = range(c(varGAll_n10, varGAll_n50))
plot(x = 1:nGenerations, y = varGAll, type = "l", col = "black", lwd = 3,
     xlab = "Generation", ylab = "Variance of genetic values", ylim = varRanges)
lines(x = 1:nGenerations, y = varGAll_n10, type = "l", col = "purple", lty = 2, lwd = 3)
legend(x = "topright", legend = c(10, 50), title = "nSelected",
       lwd = 3, lty = c(1, 2), col = c("black", "purple"), bty = "n")








