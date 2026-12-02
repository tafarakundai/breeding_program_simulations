# Clean the working environment
rm(list = ls())

install.packages("AlphaSimR")

library(AlphaSimR)

help(quickHaplo) #founder haplotype simulation 
help(runMacs) # Uses the MaCS software to produce founder haplotypes 

#Founding genomes for cattle 
# Simulate a founding pool of genomes (this command takes a while to run!)

founderGenomes = runMacs(nInd = 5,
                         nChr = 2,
                         segSites = 4,
                         species = "CATTLE")
# Inspect the founderGenomes object
founderGenomes

#Global simulation parameters 
#1 use simParam() function to create an object that contains global 
#simulation parameters. These simulations will be common to all downstream work 
help("SimParam")

# Create an object holding the simulation parameters
SP = SimParam$new(founderGenomes)

# Set sex of newly created individuals systematically
SP$setSexes("yes_sys") #request sex assignment 

# Base population of individuals 
help("newPop")

# Create a population of individuals from the founderGenomes
basePop = newPop(founderGenomes)

# Inspect the basePop object
basePop

# Inspect the structure of the population object
# (there will be lots of output of which some will be "empty" - we will populate
str(basePop)

# AlphaSimR uses the S4 style for population objects, where elements of an object are accessed via object@element
#(note the @). We will now inspect contents of the basePop object.

# Inspect the number of individuals
basePop@nInd

# Inspect the individuals' identifications (their "name")
basePop@id

# Inspect the individuals' sex
basePop@sex

# Inspect the number of chromosomes simulated
basePop@nChr

# Inspect the number of loci per chromosome
basePop@nLoci

#Genomes of population individuals 
help("pullSegSiteHaplo")

# Extract the haplotypes of individuals
pullSegSiteHaplo(basePop)

# Extract the haplotypes and save them into object hap
hap = pullSegSiteHaplo(basePop)
hap

# Inspect the first haplotype of the first individual
hap[1, ]

# Inspect the second haplotype of the first individual
hap[2, ]

# Add up the haplotypes to get genotype
hap[1, ] + hap[2, ]

# Extract the genotypes of individuals
pullSegSiteGeno(basePop)

#################################################################
#Exercise 
#- Create a population,
#- Access genomic data, and
#- EXTRA: Calculate genome statistics and summarise them.

#Simulate founding genomes 
# Clean the working environment
rm(list = ls())

# Set the default plot layout
par(mfrow = c(1, 1))

library(AlphaSimR)

# Use the following parameters:
#   * 20 individuals
#   * 3 chromosomes
#   * 100 segregating loci (sites) per chromosome
#   * MAIZE species
# Note that maize has 10 chromosome pairs, but to speed up this session
#   we will only simulate 3 chromosome pairs.
# If you get errors or get lost, remember to use help(runMacs)

founderGenomes = runMacs(nInd = 20, 
                         nChr = 3,
                         segSites = 100,
                         species = "MAIZE")

# Set the global simulation parameters object SP from founding genomes
SP = SimParam$new(founderGenomes)

# Skip sex allocation in this example because maize individuals have "male" and "female" reproductive organs).
#Now create a population of individuals from founding genomes
maizePop = newPop(founderGenomes)

# Access haplotypes of maize plants in the maizePop object
maizeHaplo = pullSegSiteHaplo(maizePop)

# Check the first 10 haplotypes at the first 10 loci
maizeHaplo[1:10, 1:10]

# Check the first 5 genotypes at the first 10 loci
maizeGeno = pullSegSiteGeno(maizePop)
maizeGeno[1:5, 1:10]

# Calculate frequency of mutant alleles in the haplotypes at each locus using the
# colMeans() function
alleleFreq = colMeans(maizeHaplo)

# Summarise allele frequencies
print(alleleFreq)
hist(alleleFreq)
# We usually see more loci with lower allele frequencies indicating younger
# mutations or mutations that were selected against.

# Calculate correlations between allele dosages at the haplotype loci
lociCor = cor(maizeGeno)

# Inspect some correlations
str(lociCor) # lociCor is a matrix of correlations
lociCor[1:5, 1:5]

# Summarise the correlations
hist(lociCor)
# Correlations are distributed around zero because most pairs of loci are far
# apart, but there are some pairs of loci with larger correlations

# Plot correlations between the first 100 loci (these span chromosome 1)
lociCorChr1 = lociCor[1:100, 1:100]
image(lociCorChr1,
      xlab = "Relative locus position", ylab = "Relative locus position")
# Focusing on just one chromosome we can see elevated correlations (darker colour)
# around the diagonal of the matrix - this is correlation between nearby loci

# EXTRA: Plot the correlations between loci as a function of genetic distance


# We plot absolute value of correlations to focus only on the magnitude of values.
# Black points show correlations between loci, while the red line shows smoothed
# average correlation. There are too many black points though, so we can't see
# the data clearly.

# EXTRA: A clearer way to present such data is to use smoothScatter()
smoothScatter(x = lociCorChr1Dis, y = abs(lociCorChr1Val),
              xlab = "Distance between loci", ylab = "Correlation")
lines(lowess(x = lociCorChr1Dis, y = abs(lociCorChr1Val)), col = "red")

# Blue colour represents smoothed density of our data points - the darker the
# colour the more data points there are in one area. We use this plotting method
# when we have many data points that overlay each other. See help(smoothScatter)
# for more details.
# 
# Have you expected higher correlation between nearby loci?
# You can repeat the simulation with a larger number of segregating loci, say
# at least 1000 per chromosome, to capture more nearby loci. Also, you should
# revisit this analysis with a population under selection.














