# breeding_program_simulations

Random number generators to simulate DNA, select which DNA sites affect the trait, \
and simulate genetic effects at these DNA sites & simulate environmental effects (possibly GxE)\
Substitution effects to sites multiply by haplotype and genotype allele dosages.

Mean 10 \
Site effects +1 +2 -1 +1 \
Haplotype 1  0 1 1 1 -> 0 +2 -1 1 -> 1 \
Haplotype 2  1 1 1 1 -> 1 +2 -1 1 -> 3 \
Genotype     1 2 2 1 -> 1 +4 -2 1 -> 4 

P = G+E+ (GXE) (lets consider no GxE, and a positive environment of 2)\
  = mean + genotype + environment -> 10 + 4 + 2=  16 
  
# AlphaSimR
- simulates DNA for a founding pool of genomes based on 

# Simulating traits 
AlphaSimR simulates traits by defining the type of trait genetic effects, number of DNA sites controlling trait\
mean, genetic variance and environmental variance

Response to selection = h2 x S\
Heritability = VA/VP\
Selection differential = Xs - Xp\
Next gen mean = Xcurrent + R
