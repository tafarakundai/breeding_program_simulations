# Base population
# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR, simulate founder genomes, and set the SP object
library(AlphaSimR)
founderGenomes = runMacs(nInd = 3,
                         nChr = 2,
                         segSites = 10,
                         species = "MAIZE")
SP = SimParam$new(founderGenomes)

# Define the trait
SP$addTraitA(nQtlPerChr = 10, mean = 10, var = 1)

# Founders and their values
# Create base population
basePop = newPop(founderGenomes)

# Phenotype base population individuals
heritability = 0.2
basePop = setPheno(pop = basePop, 
                   h2 = heritability)

# Genetic values
gv(basePop)

#Phenotype values
pheno(basePop)

# Progeny populations
#3 crosses (1,2: 1:3, 2:3)
#100 progeny

# First cross - between founders 1 and 2
cross12 = makeCross(pop = basePop,
                    crossPlan = matrix(c(1, 2), ncol = 2),
                    nProgeny = 100)
cross12 = setPheno(pop = cross12, 
                   h2 = heritability)

# Second cross - between founders 1 and 3
cross13 = makeCross(pop = basePop,
                    crossPlan = matrix(c(1, 3), ncol = 2),
                    nProgeny = 100)
cross13 = setPheno(pop = cross13, 
                   h2 = heritability)

# Third cross - between founders 2 and 3
cross23 = makeCross(pop = basePop,
                    crossPlan = matrix(c(2, 3), ncol = 2),
                    nProgeny = 100)
cross23 = setPheno(pop = cross23, 
                   h2 = heritability)

# Variation in progeny values 

# Save genetic and phenotype values of parents
gvPar = gv(basePop)
gvPar1 = gvPar[1]
gvPar2 = gvPar[2]
gvPar3 = gvPar[3]

phenoPar = pheno(basePop)
phenoPar1 = phenoPar[1]
phenoPar2 = phenoPar[2]
phenoPar3 = phenoPar[3]

# Save genetic and phenotype values of progeny in each cross
gvCross12 = gv(cross12)
gvCross13 = gv(cross13)
gvCross23 = gv(cross23)

phenoCross12 = pheno(cross12)
phenoCross13 = pheno(cross13)
phenoCross23 = pheno(cross23)

#Look at the range of genetic and phenotype values in parents and progeny.

#cross12
c(gvPar1, gvPar2)
range(gvCross12)

c(phenoPar1, phenoPar2)
range(phenoCross12)

#cross13
c(gvPar1, gvPar3)
range(gvCross13)

c(phenoPar1, phenoPar3)
range(phenoCross13)

#cross23
c(gvPar2, gvPar3)
range(gvCross23)

c(phenoPar2, phenoPar3)
range(phenoCross23)

# visualising variation between geno and pheno 
# Total range to set x-axis in the histograms below
rangeGv = range(c(gvPar, gvCross12, gvCross13, gvCross23))
rangePheno = range(c(phenoPar, phenoCross12, phenoCross13, phenoCross23))
rangeVal = range(c(rangeGv, rangePheno))
by = sqrt(SP$varA) / 2
bins = seq(from = floor(rangeVal[1]) - by, to = ceiling(rangeVal[2]) + by, by = by)

# First cross - between founders 1 and 2
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(gvCross12, 
     xlim = rangeVal, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar1, col = "blue", lwd = 3)
abline(v = gvPar2, col = "red", lwd = 3)
abline(v = (gvPar1 + gvPar2) / 2, col = "black", lwd = 3, lty = 2)

hist(phenoCross12, 
     xlim = rangeVal, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar1, col = "blue", lwd = 3)
abline(v = phenoPar2, col = "red", lwd = 3)
abline(v = (phenoPar1 + phenoPar2) / 2, col = "black", lwd = 3, lty = 2)

# Second cross - between founders 1 and 3
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(gvCross13, 
     xlim = rangeVal, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar1, col = "blue", lwd = 3)
abline(v = gvPar3, col = "green", lwd = 3)
abline(v = (gvPar1 + gvPar3) / 2, col = "black", lwd = 3, lty = 2)

hist(phenoCross13, 
     xlim = rangeVal, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar1, col = "blue", lwd = 3)
abline(v = phenoPar3, col = "green", lwd = 3)
abline(v = (phenoPar1 + phenoPar3) / 2, col = "black", lwd = 3, lty = 2)

# Third cross - between founders 2 and 3
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(gvCross23, 
     xlim = rangeVal, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar2, col = "red", lwd = 3)
abline(v = gvPar3, col = "green", lwd = 3)
abline(v = (gvPar2 + gvPar3) / 2, col = "black", lwd = 3, lty = 2)

hist(phenoCross23, 
     xlim = rangeVal, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar2, col = "red", lwd = 3)
abline(v = phenoPar3, col = "green", lwd = 3)
abline(v = (phenoPar2 + phenoPar3) / 2, col = "black", lwd = 3, lty = 2)

# All crosses together
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(c(gvCross12, gvCross13, gvCross23), 
     xlim = rangeVal, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar1, col = "blue", lwd = 3)
abline(v = gvPar2, col = "red", lwd = 3)
abline(v = gvPar3, col = "green", lwd = 3)

hist(c(phenoCross12, phenoCross13, phenoCross23), 
     xlim = rangeVal, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar1, col = "blue", lwd = 3)
abline(v = phenoPar2, col = "red", lwd = 3)
abline(v = phenoPar3, col = "green", lwd = 3)

#Variation of genetic values within each cross is substantial compared to the genetic values of parents.
# This large variation among progeny is caused by the DNA lottery of parental genomes as well as the QTL effects.
# While genetic values are not observable, phenotype values are. 
# As shown in the above histograms, phenotype values vary even more than genetic values 
# because of the additional source of variation from the environment.
