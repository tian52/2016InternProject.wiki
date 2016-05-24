# Development of hierarchical models for proteomics data analysis
A summer project for Yuan Tian @ PNNL with Vlad Petyuk. May - August, 2016.
Briefly, the objective is to develop hierarchical models that integrate the proteomics 
data from the bottom (spectra or peptides) to the top level (proteins, proteoforms or pathways).
Additionally the fully integrated model would allow for effective leveraging the 
information across the measured analytes and shrink the estimates of the within-group variance
and effect sizes. Comprehensive fully integrated models would allow for the most 
accurate statistical analysis of complex proteomics data. The flow of summer project will 
start with the simplest case and ramp up complexity.

## Models
1. [One protein, two groups](/tian52/2016InternProject/wiki/Model-1)
2. [Multiple proteins, two groups (one sigma for all proteins)](/tian52/2016InternProject/wiki/Model-2)
3. [Multiple proteins, two groups (varying sigma)](/tian52/2016InternProject/wiki/Model-3)
4. [Multiple proteins, two groups (varying sigma with shrinkage on the variance estimates)](/tian52/2016InternProject/wiki/Model-4)
5. [Multiple proteins, two groups (varying sigma with shrinkage on the variance estimates and the effect size)](/tian52/2016InternProject/wiki/Model-5)

## Checking the models
**Simulate the dataset of 1000 proteins to test our model. Vary amount of proteins showing differential expression. Does the model agree with frequentists approach.**

* [Simulate the dataset of 1000 proteins under model 2.](https://github.com/tian52/2016InternProject/wiki/Simulation-under-model-2) 
* [Simulate the dataset of 1000 proteins under model 3.](https://github.com/tian52/2016InternProject/wiki/Simulation-under-model-3) 
* [Simulate the dataset of 1000 proteins under model 4.](https://github.com/tian52/2016InternProject/wiki/Simulation-under-model-4) 

**Check if the inferred parameters agree with the values used as input for simulation.**

## Resources
* <http://doingbayesiandataanalysis.blogspot.com/>
* <http://www.indiana.edu/~kruschke/DoingBayesianDataAnalysis/Programs/>
* [list of exemplary github wikis](https://github.com/showcases/projects-with-great-wikis)
