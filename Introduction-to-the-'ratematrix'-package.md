Here we are going to setup prior distributions, choose the starting state of the chain and run a Bayesian estimate using Markov-chain Monte Carlo for the multivariate Brownian-motion model. The objective of the model is to understand the patterns of evolutionary integration among traits. This model has two parameters, the evolutionary rate matrix (R) and a vector of root values for the traits. The evolutionary rate matrix (R) is a variance-covariance matrix that describes the evolutionary rate for each trait in the diagonal and the evolutionary covariance among each pair of traits in the off-diagonals.

With the R matrix we can simultaneously estimate the rate of evolution for each trait and the pattern of evolutionary correlation among traits. Furthermore, our Bayesian implementation also make it possible to incorporate uncertainty related to phylogenetic reconstruction and stochastic mapping of the rate regimes. This tutorial will also cover this topics.

**Package installation**

Before moving forward with the examples, make sure that you have the 'ratematrix' R package installed. You need the package 'devtools' for that.
```{r,R.options=list(max.print=20)}
devtools::install_github("Caetanods/ratematrix")
```

**Working example: Morphology of _Anolis_ lizards**

In this example we will explore the evolution of head length and tail length among species of _Anolis_ lizards distributed in the mainland and in the Caribbean islands.

First we load the package and the data.
```{r,R.options=list(max.print=20)}
library(ratematrix)
data(anoles)
```

In order to plot the phylogenetic tree and see the distribution of the mainland and island anole species we need to load the `'phytools'` package.
```{r,R.options=list(max.print=20)}
library(phytools)
cols <- setNames(c("tan3","aquamarine3"),c("mainland","island"))
plotSimmap(tree=anoles$phy, colors=cols, fsize=0.6, lwd=3)
```
![](https://github.com/Caetanods/ratematrix/raw/master/wiki_images/phy_map_anoles.png)
**Figure 1:** Phylogeny of the anole species. Island lineages showed in green and mainland lineages in brown.

Notice that although we are fitting two different regimes to the tree, those are not monophyletic. The biogeographic history of anole diversification comprise of multiple transition events between the mainland and the Caribbean islands. This is not a problem for the model. We can assign regimes to any portion of the tree. The method is flexible and allows for the same branch length to be divided among different rate regimes.

**Setup and run the MCMC chain**

Now we will setup and run a MCMC chain to estimate two independent evolutionary rate matrices to this tree, one for each regime, and an unique vector of root values. This analysis will use a marginally uniform prior for the evolutionary rate matrices. This prior assumes that every correlation structure among traits has the same probability. We are going to use an uniform prior on the vector of standard deviations, which assumes equal probability for any value within the interval (and 0 outside). In contrast, we are setting a normally distributed prior for the root value with mean equal to the mean of the species trait data. This prior is indeed informative. We recommend using an informative prior with the single objective of facilitating the convergence of the MCMC chain. The issue is that there is not enough information in the observed data to properly estimate the root value of a Brownian-motion model, because a fast degradation of information happens as we traverse the tree from the tips of the phylogeny towards the root. The estimated root value under a Brownian-motion model is generally around the mean of the species traits. Thus, a normally distributed prior around the species mean is a good approximation of the estimate and will facilitate significantly the convergence of the chain.

First we can check how much time it will take to run the MCMC chain. The time to run is influenced by both the number of species and traits. Use the `estimateTimeMCMC` function to make a time estimate:
```{r,R.options=list(max.print=20)}
estimateTimeMCMC(data=anoles$data[,2:3], phy=anoles$phy, gen=100000)
## My computer estimated 0.4 hours (~24 min).
``` 

Now we can run the MCMC. The `ratematrixMCMC` is the main function of the package. Read the help page for more information. Note that the starting state is the MLE estimate. This is an option to make the MCMC chain shorter, because the starting state is already in a good region of the likelihood.
```{r,R.options=list(max.print=20)}
handle <- ratematrixMCMC(data=anoles$data[,2:3], phy=anoles$phy, prior="empirical_mean", start="mle"
                         , gen=100000, outname="anoles_example")
```

Note that in the command line above the function is returning the output to an object named 'handle'. This object is a list that stores all the information needed to run the MCMC chain. However, the samples from the posterior distribution are written to two files in your current working directory. You will see something like this (the series of numbers are unique identifiers and will change every time):

![](https://github.com/Caetanods/ratematrix/raw/master/wiki_images/working_directory.png)<br/>
**Figure 2:** Example of working directory with output files.

The 'handle' object will be key to a series of functions downstream. The '.rds' file in your working directory is another copy of the 'handle'. You can load the 'handle' from file (using `readRDS`) to continue your analysis. Now let's load the posterior distribution, make a couple of plots and check for convergence.
```{r,R.options=list(max.print=20)}
## An example of how to read the 'handle' from file.
## handle <- readRDS("anoles_example.68292.mcmc.handle.rds")
post <- readMCMC(handle=handle, burn=0.25, thin=100)
checkConvergence(post)
## $heidel
##       root island mainland
## stest TRUE   TRUE     TRUE
## htest TRUE   TRUE     TRUE
## 
## $ess
##           root   island mainland
## var1  80.50166 77.42727 155.4125
## var2 105.57700 61.58601 136.2030
## var3        NA 61.58601 136.2030
## var4        NA 53.09398 143.3942
```

The `readMCMC` function reads the MCMC file from the directory. `checkConvergence` makes a convergence test (see help page) and computes the effective sample size (ESS) of the posterior. This convergence test uses only a single chain, however we strongly recommend users to make convergence tests with at least two independent MCMC chains (see **CONVERGENCE TUTORIAL**).
```{r,R.options=list(max.print=20)}
logAnalizer(handle=handle, burn=0.25, thin=100)
## Acceptance ratio for the MCMC and parameters:
##         All correlation          sd        root 
##  0.29427430  0.76165113  0.73102530  0.02396804
```
![](https://github.com/Caetanods/ratematrix/raw/master/wiki_images/log_analyzer_plot.png)<br/>
**Figure 3:** Trace plot for the log-likelihood and acceptance ration of the model.

`logAnalizer` makes a trace plot of the likelihood of the model and of the acceptance ratio for the parameters of the model. In this example the acceptance ratio for the parameters of the evolutionary rate matrix ('correlation' and 'sd') are too high. We could make the MCMC sampler more efficient by tunning the proposal parameters (see **TUNNING MCMC PROPOSAL TUTORIAL**). We also see that the ESS for the posterior is not that great. Well, in this case we need to run the MCMC chain for longer.
```{r,R.options=list(max.print=20)}
plotRatematrix(chain=post, colors=c("aquamarine3","tan3"), l.cex=1, set.xlim=c(0, 0.02))
plotRootValue(chain=post)
```
![](https://github.com/Caetanods/ratematrix/raw/master/wiki_images/plotRatematrix.png)<br/>
**Figure 4:** Posterior distribution for the evolutionary rate matrix. See `plotRatematrix` for more details.<br/>
![](https://github.com/Caetanods/ratematrix/raw/master/wiki_images/plotRoot.png)<br/>
**Figure 5:** Posterior distribution for the root values.

`plotRatematrix` and `plotRootValue` will make plots of the posterior distribution for the evolutionary rate matrix and for the vector of root values. Note that the plots for the rate matrix have histograms that are not very smooth. This is a effect of the low effective sample size. We ran the chain for 100000 generations, maybe we need more steps.

**Adding steps to an existing MCMC chain**

We know that the results of the MCMC chain are ok, but they are not great yet. Maybe we want to run the MCMC for longer, so that we can get higher ESS, more robust convergence, or better looking plots. Since Bayesian analyses do take time to run, we implemented an easy way to continue or add generations to an existing MCMC chain.

To do this we need the 'handle' object for the chain and the files showed on **Figure 2**:
```{r,R.options=list(max.print=20)}
handle <- continueMCMC(handle=handle, add.gen=100000)
```

This function will start another MCMC from where the last MCMC stopped. It will append the new samples to the same files and use all the setup from the previous MCMC run. Note that the 'handle' object was replaced by the output of `continueMCMC`, this is important to keep the information about the MCMC coherent for downstream analysis. Here we are adding another 100000 generations to the MCMC, such that we will have a total of 200000 generations at the end.

Try to check the plots, convergence, and log information for this updated MCMC chain.