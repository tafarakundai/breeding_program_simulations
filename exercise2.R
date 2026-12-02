# simulate 6 individuals (`nInd = 6`), 2 chromosomes (`nChr = 2`), 
# and capture 100 loci per chromosome (`segSites = 100`). 
# Simulate a general population, so you can omit the `species` argument.

# Base population 
# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR and simulate founder genomes
library(AlphaSimR)
founderGenomes = runMacs(nInd = 6, nChr = 2,
                         segSites = 100)

# Create SP 
SP = SimParam$new(founderGenomes)

SP$addTraitA(nQtlPerChr = 50, mean = 100, var = 100)

# Base population
basePop = newPop(founderGenomes)

# Phenotype base population individuals
heritability = 0.3
basePop = setPheno(pop = basePop, 
              h2 = heritability)

#Founders and their values 
# Genetic values
gv(basePop)

# Phenotype values
pheno(basePop)

# Progeny populations 
# First cross - between founders 1 and 2
cross12 = makeCross(pop = basePop,
                    crossPlan = matrix(c(1, 2), ncol = 2),
                    nProgeny = 100)

cross12 = setPheno(pop = cross12, 
                   h2 = heritability)

# Second cross - between founders 1 and 4
cross14 = makeCross(pop = basePop,
                    crossPlan = matrix(c(1, 4), ncol = 2),
                    nProgeny = 100)
cross14 = setPheno(pop = cross14, 
                   h2 = heritability)

# Third cross - between founders 5 and 6
cross56 = makeCross(pop = basePop,
                    crossPlan = matrix(c(5, 6), ncol = 2),
                    nProgeny = 100)
cross56 = setPheno(pop = cross56, 
                   h2 = heritability)


# Variation in progeny values 
# Save genetic and phenotype values of parents
gvPar = gv(basePop)
gvPar1 = gvPar[1]
gvPar2 = gvPar[2]
gvPar4 = gvPar[4]
gvPar5 = gvPar[5]
gvPar6 = gvPar[6]

phenoPar = pheno(basePop)
phenoPar1 = phenoPar[1]
phenoPar2 = phenoPar[2]
phenoPar4 = phenoPar[4]
phenoPar5 = phenoPar[5]
phenoPar6 = phenoPar[6]

# Save genetic and phenotype values of progeny in each cross
gvCross12 = gv(cross12)
gvCross14 = gv(cross14)
gvCross56 = gv(cross56)

phenoCross12 = pheno(cross12)
phenoCross14 = pheno(cross14)
phenoCross56 = pheno(cross56)

# Total range to set x-axis in the histograms below
(rangeGv = range(c(gvCross12, gvCross14, gvCross56)))

(rangePheno = range(c(phenoCross12, phenoCross14, phenoCross56)))

(rangeVal = range(c(rangeGv, rangePheno)))

#Visualise variation of genetic and phenotypic values
by = sqrt(SP$varA) / 2
bins = seq(from = floor(rangeVal[1]) - by, to = ceiling(rangeVal[2]) + by, by = by)

# First cross - between founders 1 and 2
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(gvCross12, 
     xlim = rangePheno, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar1, col = "blue", lwd = 3)
abline(v = gvPar2, col = "red", lwd = 3)
abline(v = (gvPar1 + gvPar2) / 2, col = "black", lwd = 3, lty = 2)

hist(phenoCross12, 
     xlim = rangePheno, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar1, col = "blue", lwd = 3)
abline(v = phenoPar2, col = "red", lwd = 3)
abline(v = (phenoPar1 + phenoPar2) / 2, col = "black", lwd = 3, lty = 2)

# Second cross - between founders 1 and 4
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(gvCross14, 
     xlim = rangePheno, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar1, col = "blue", lwd = 3)
abline(v = gvPar4, col = "green", lwd = 3)
abline(v = (gvPar1 + gvPar4) / 2, col = "black", lwd = 3, lty = 2)

hist(phenoCross14, 
     xlim = rangePheno, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar1, col = "blue", lwd = 3)
abline(v = phenoPar4, col = "green", lwd = 3)
abline(v = (phenoPar1 + phenoPar4) / 2, col = "black", lwd = 3, lty = 2)

# Third cross - between founders 5 and 6
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(gvCross56, 
     xlim = rangePheno, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar5, col = "orange", lwd = 3)
abline(v = gvPar6, col = "darkgray", lwd = 3)
abline(v = (gvPar5 + gvPar6) / 2, col = "black", lwd = 3, lty = 2)

hist(phenoPar, 
     xlim = rangePheno, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar5, col = "orange", lwd = 3)
abline(v = phenoPar6, col = "darkgray", lwd = 3)
abline(v = (phenoPar5 + phenoPar6) / 2, col = "black", lwd = 3, lty = 2)

# All crosses together
par(mfrow = c(2, 1),
    mar = c(4, 4, 2, 1))
hist(c(gvCross12, gvCross14, gvCross56), 
     xlim = rangePheno, breaks = bins,
     xlab = "Genetic value")
abline(v = gvPar1, col = "blue", lwd = 3)
abline(v = gvPar2, col = "red", lwd = 3)
abline(v = gvPar4, col = "green", lwd = 3)
abline(v = gvPar5, col = "orange", lwd = 3)
abline(v = gvPar6, col = "darkgray", lwd = 3)

hist(c(phenoCross12, phenoCross14, phenoCross56), 
     xlim = rangePheno, breaks = bins,
     xlab = "Phenotype value")
abline(v = phenoPar1, col = "blue", lwd = 3)
abline(v = phenoPar2, col = "red", lwd = 3)
abline(v = phenoPar4, col = "green", lwd = 3)
abline(v = phenoPar5, col = "orange", lwd = 3)
abline(v = phenoPar6, col = "darkgray", lwd = 3)

#Extend the above exercise by increasing the number of chromosomes (say, use 10),
#increasing the number of sites per chromosomes (say, use 1000),
# and trait complexity - simulate a polygenic trait with additive, dominance, 
# and epistatic genetic effects (see the `addTraitADE()` function in the 
#`SimParam()` help page; say, use `SimParam$addTraitADE(nQtlPerChr = 1000, 
# mean = 100, var = 100, meanDD = 0.2, varDD = 0.5, relAA = 0.2)`).
