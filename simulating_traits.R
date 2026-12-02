# Founding genomes and simulation parameters

#We will first simulate a population of individuals and their genomes.
#To speed up this session, we will only simulate founding genomes for 50 cattle,
#with only 2 pairs of chromosomes, and 10 loci (segregating sites) per chromosome.

# Clean the working environment
rm(list = ls())

library(AlphaSimR)

# Set the default plot layout
par(mfrow = c(1, 1))

founderGenomes = runMacs(nInd = 50,
                        nChr = 2,
                        segSites = 10,
                        species = "CATTLE")

# Create the object holding simulation parameters
SP = SimParam$new(founderGenomes)

# Allocate sex at random
SP$setSexes("yes_rand")

# Add (define) a trait with additive genetic effects of QTL
#We add a trait to the simulation via the `SimParam` object (here named `SP`)
# using the `addTraitA()` function (see `help(SimParam)` and scroll to `SimParam$addTraitA()`)
#This function simulates additive effects for the DNA loci that affect the trait

help(SimParam) 

SP$addTraitA(nQtlPerChr = 5,
             mean = 500,
             var = 450)

# Inspect the traits element of the SP object
SP$traits

# Create a base population
basePop = newPop(founderGenomes)
basePop

# Genetic values

# Inspect genetic values of individuals through the gv element
# (just for the first 10 individuals)
basePop@gv[1:10]

# ... or by using the gv() function
gv(basePop)[1:10]

# Plot histogram of all genetic values
hist(gv(basePop), xlab = "Genetic value", main = "")

# Calculate variance of genetic values in this population
# (this is genetic variance in this population)
var(gv(basePop))

# Phenotype values

# To simulate such phenotype values we need to simulate environmental effects
# in addition to the QTL effects. In `AlphaSimR`, we simulate phenotype values
# for individuals in a population with the `setPheno()` function.
# When calling this function, we either have to specify variance of
# environmental effects through the `varE` argument or
# we have to specify the heritability through the `h2` argument. 

help(setPheno)
#example assumption 
# Let's phenotype our population assuming that genetic and environmental variance are equal in size.
# So, $V_G = V_E = 450 kg^2$, 
# $V_P = V_G + V_E = 450 kg^2 + 450 kg^2 = 900 kg^2$
# and $h^2 = V_G / V_P = 1 / 2$.

# Phenotype the basePop
basePop = setPheno(basePop,
                   h2 = 0.5)

# Inspect phenotype values of individuals through the pheno element
# (just for the first 10 individuals)
basePop@pheno[1:10]

# ... or or by using the pheno() function
pheno(basePop)[1:10]

# Plot histogram of phenotype values
hist(pheno(basePop), xlab = "Phenotype value", main = "")

# Calculate variance of phenotype values in this population
# (this is phenotypic variance in this population)
var(pheno(basePop))

# Relationship between genetic values and phenotype values
plot(x = gv(basePop), y = pheno(basePop),
     xlab = "Genetic value", ylab = "Phenotype value")

# Correlation between genetic and phenotype values
cor(gv(basePop), pheno(basePop))

# Note that phenotype values are a function of the genetic value, 
# which is fixed for an individual, and the environment effects, 
# which can vary over time.
# Hence, a repeated call of `setPheno(basePop)` will return different values!

pheno(setPheno(basePop, h2 = 0.5))[1:5]

pheno(setPheno(basePop, h2 = 0.5))[1:5]

# Quantitative genetics 
# AlphaSimR provides basic functionality for quantitative genetic analysis of simulated populations

# Calculate genetic variance using the standard R functionality
var(gv(basePop))

# Calculate phenotype variance using the standard R functionality
var(pheno(basePop))

# Calculate heritability using the standard R functionality
var(gv(basePop)) / var(pheno(basePop))

# ... or using AlphaSimR functions for quantitative genetics
varG(basePop)
varP(basePop)
varG(basePop) / varP(basePop)

# diff in using base var from R and alphaSimR is due to the differences in denominator
# diff in heritability even though we set it at 0.5 is due to nature of stochastic simulator functions

help(meanP)
help(meanG)

help(varP)
help(varG)

# Additional resources for  traits and quantitative genetics 
vignette(package = "AlphaSimR", topic = "traits")

# additive and non-additive effects 
help(genParam)

help(gv)
help(bv)
help(dd)
help(aa)

help(varG)
help(varA)
help(varD)
help(varAA)

help(genicVarG)
help(genicVarA)
help(genicVarD)
help(genicVarAA)

################################################################################
#EXERCISE 

# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

library(AlphaSimR)

# Use the following parameters:
#   * 100 individuals (this simulation will need more time than before)
#   * 10 chromosomes
#   * 100 segregating loci (sites) per chromosomes
#   * MAIZE species
founderGenomes = runMacs(nInd = 100,
                         nChr = 10,
                         segSites = 100,
                         species = "MAIZE")

# Create the simulation parameters object SP from founding genomes
SP = SimParam$new(founderGenomes)

# Define four traits with additive genetic effects where:
#   * Trait 1 has mean 10, genetic variance 1, and is affected by   1 QTL/chromosome
#   * Trait 2 has mean 10, genetic variance 1, and is affected by  10 QTL/chromosome
#   * Trait 3 has mean 10, genetic variance 1, and is affected by 100 QTL/chromosome
#   * Trait 4 has mean 10, genetic variance 3, and is affected by 100 QTL/chromosome

# Add trait 1
SP$addTraitA(mean = 10, var = 1, nQtlPerChr = 1)

# Add trait 2
SP$addTraitA(mean = 10, var = 1, nQtlPerChr = 10)

# Add trait 3
SP$addTraitA(mean = 10, var = 1, nQtlPerChr = 100)

# Add trait 4
SP$addTraitA(mean = 10, var = 3, nQtlPerChr = 100)

# Inspection of traits 

# Number of traits
SP$nTraits

# Distribution of additive QTL effects for each trait
# Replace ??? with trait numbers
par(mfrow = c(2, 2),
    mar = c(4, 4, 1, 1))
hist(SP$traits[[1]]@addEff, xlab = "Additive effects - trait 1", main = "")
hist(SP$traits[[2]]@addEff, xlab = "Additive effects - trait 2", main = "")
hist(SP$traits[[3]]@addEff, xlab = "Additive effects - trait 3", main = "")
hist(SP$traits[[4]]@addEff, xlab = "Additive effects - trait 4", main = "")
par(mfrow = c(1, 1))

# Create a population and phenotype it
# Create a population of individuals from founding genomes
maizePop = newPop(founderGenomes)

# Simulate phenotypes with the following environmental variances:
#   * Trait 1 with varE = 0
#   * Trait 2 with varE = 1
#   * Trait 3 with varE = 1
#   * Trait 4 with varE = 2
maizePop = setPheno(maizePop, varE = c(0, 1, 1, 2))

# Summarise genetic and phenotype values

# Calculate mean and variance of genetic values for individuals in the maizePop
# using meanG() and varG() functions. Since we have multiple traits, these
# functions will return vectors and matrices (variances on diagonal and covariances
# on off-diagonal elements).
meanG(maizePop)
varG(maizePop)

# Calculate mean and variance of phenotype values for individuals in the maizePop
# using meanP() and varP() functions. Since we have multiple traits, these
# functions will return vectors and matrices (variances on diagonal and covariances
# on off-diagonal elements).
meanP(maizePop)
varP(maizePop)

# Calculate heritabilities for simulated phenotypes in the maizePop
# Note the use of diag() function to extract only variances from the matrices
VarG = varG(maizePop)
VarP = varP(maizePop)
diag(VarG) / diag(VarP)

# Plot phenotype values as a function of genetic values in the maizePop
par(mfrow = c(2, 2),
    mar = c(4, 4, 1, 1))
plot(x = gv(maizePop)[, 1], y = pheno(maizePop)[, 1], xlab = "gv1", ylab = "pheno1")
plot(x = gv(maizePop)[, 2], y = pheno(maizePop)[, 2], xlab = "gv2", ylab = "pheno2")
plot(x = gv(maizePop)[, 3], y = pheno(maizePop)[, 3], xlab = "gv3", ylab = "pheno3")
plot(x = gv(maizePop)[, 4], y = pheno(maizePop)[, 4], xlab = "gv4", ylab = "pheno4")
par(mfrow = c(1, 1))






