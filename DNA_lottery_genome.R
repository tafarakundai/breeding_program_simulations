# Base population

#Use the `runMacs()` function to simulate 6 individuals (`nInd = 6`),
# 2 chromosomes (`nChr = 2`), 
#and capture 100 loci per chromosome (`segSites = 100`).
#Simulate a general population, so you can omit the `species` argument.
# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

# Load AlphaSimR and simulate founder genomes
library(AlphaSimR)

founderGenomes = runMacs(nInd = 6,
                         nChr = 2,
                         segSites = 100)

# Create the `SP` object holding simulation parameters
SP = SimParam$new(founderGenomes)

# Base population
basePop = newPop(founderGenomes)

# Extract haplotypes and genotypes
basePopHaplo = pullSegSiteHaplo(basePop)
basePopGeno = pullSegSiteGeno(basePop)
  
# Count the number of mutations per haplotype and genotype
rowSums(basePopHaplo)
rowSums(basePopGeno)

# Variation in progeny genomes 
help("makeCross")

# First cross - between founders 1 and 2
cross12 = makeCross( pop = basePop,
                     crossPlan = matrix(c(1, 2),ncol = 2),
                     nProgeny = 100)

# Second cross - between founders 1 and 4
cross14 = makeCross( pop = basePop,
                     crossPlan = matrix(c(1, 4),ncol = 2),
                     nProgeny = 100)

# Third cross - between founders 5 and 6
cross56 =  makeCross( pop = basePop,
                      crossPlan = matrix(c(5, 6),ncol = 2),
                      nProgeny = 100)

# Extract progeny genotypes
cross12Geno = pullSegSiteGeno(cross12)
cross14Geno = pullSegSiteGeno(cross14)
cross56Geno = pullSegSiteGeno(cross56)
  
# Count the number of mutations in progeny genotypes
nCross12 = rowSums(cross12Geno)
nCross14 = rowSums(cross14Geno)
nCross56 = rowSums(cross56Geno)
  
# Count the number of mutations in parent genotypes
(nPar = rowSums(basePopGeno))
nPar1 = nPar[1]
nPar2 = nPar[2]
nPar4 = nPar[4]
nPar5 = nPar[5]
nPar6 = nPar[6]

# Evaluate the range in the number of mutations in parents and progeny
c(nPar1, nPar2)
range(nCross12)

c(nPar1, nPar4)
range(nCross14)

c(nPar5, nPar6)
range(nCross56)

# PLOT histograms 
# Total range to set x-axis in the histograms below
rangeN = range(c(nPar, nCross12, nCross14, nCross56))

# First cross - between founders 1 and 2
hist(nCross12, 
     xlim = rangeN, breaks = seq(from = rangeN[1], to = rangeN[2]),
     xlab = "Number of mutations")
# Add vertical lines for the number of mutations for their parents
abline(v = nPar1, col = "blue", lwd = 3)
abline(v = nPar2, col = "red", lwd = 3)
abline(v = (nPar1 + nPar2) / 2, col = "black", lwd = 3, lty = 2)

# Second cross - between founders 1 and 4
hist(nCross14, 
     xlim = rangeN, breaks = seq(from = rangeN[1], to = rangeN[2]),
     xlab = "Number of mutations")
# Add vertical lines for the number of mutations for their parents
abline(v = nPar1, col = "blue", lwd = 3)
abline(v = nPar4, col = "green", lwd = 3)
abline(v = (nPar1 + nPar4) / 2, col = "black", lwd = 3, lty = 2)

# Third cross - between founders 5 and 6
hist(nCross56, 
     xlim = rangeN, breaks = seq(from = rangeN[1], to = rangeN[2]),
     xlab = "Number of mutations")
# Add vertical lines for the number of mutations for their parents
abline(v = nPar5, col = "orange", lwd = 3)
abline(v = nPar6, col = "darkgray", lwd = 3)
abline(v = (nPar5 + nPar6) / 2, col = "black", lwd = 3, lty = 2)

# All crosses together
hist(c(nCross12, nCross14, nCross56),
     xlim = rangeN, breaks = seq(from = rangeN[1], to = rangeN[2]),
     xlab = "Number of mutations")
# Add vertical lines for the number of mutations for their parents
abline(v = nPar1, col = "blue", lwd = 3)
abline(v = nPar2, col = "red", lwd = 3)
abline(v = nPar4, col = "green", lwd = 3)
abline(v = nPar5, col = "orange", lwd = 3)
abline(v = nPar6, col = "darkgray", lwd = 3)

# Summarise variation and resemblance by calculating correlations 

# Combine genotypes of all individuals in one object
allGeno = rbind(basePopGeno, cross12Geno, cross14Geno, cross56Geno)

# Calculate correlation between allele dosages of individuals
allGenoT = t(allGeno)
indCor = cor(allGenoT)

# Colour pallete for correlations
corCols = hcl.colors(n = 21, palette = "RdYlBu",rev = TRUE)

# Plot the correlation matrix of allele dosages between individuals
image(indCor, xlab = "Individual", ylab = "Individual", axes = FALSE,
      col = corCols)
# ... designate parents and crosses 
pos = (c(6, 106, 206) - 0.5) / 306
abline(h = pos, v = pos)
pos = c(3, (106 - (106 - 7) / 2), (206 - (206 - 107) / 2), (306 - (303 - 207) / 2)) / 306
axis(side = 1, at = pos, labels = c("Parents", "Cross 1-2", "Cross 1-4", "Cross 5-6"))
axis(side = 2, at = pos, labels = c("Parents", "Cross 1-2", "Cross 1-4", "Cross 5-6"))

# Visualize population structure 
# Recall how many genotypes and loci we are working with
dim(allGeno)

# Prepare colours and symbols
parCol = c("blue", "red", "black", "green", "orange", "darkgray")
crossCol = c("purple", "cyan", "brown3")
indCol = c(parCol, # parents
           rep(crossCol, each = 100)) # progeny
parSym = as.character(1:6)
crossSym = rep("+", each = 300)
indSym = c(parSym, # parents
           crossSym) # progeny

# PCA (its available in base R via the prcomp() function)
resPca = prcomp(x = allGeno)
ranges = range(resPca$x[, 1:2])
plot(x = resPca$x[, 1], y = resPca$x[, 2],
     xlab = "PCA dimension 1", ylab = "PCA dimension 2", 
     col = indCol, pch = indSym,
     xlim = ranges, ylim = ranges)
legend("bottomright", legend = c("Cross 1-2", "Cross 1-4", "Cross 5-6"),
       col = crossCol, pch = "+", bty = "n")
# replot parents so they are clearly visible
points(x = resPca$x[1:6, 1], y = resPca$x[1:6, 2], col = "white", pch = 19, cex = 2)
points(x = resPca$x[1:6, 1], y = resPca$x[1:6, 2], col = parCol, pch = parSym, cex = 2)



# EXTRA: More chromosomes, sites, and progeny

#Extend the above exercise by increasing the number of chromosomes (say, use 10), 
#increasing the number of sites per chromosomes (say, use 1000), 
#and number of progeny per cross (say, use 200).


